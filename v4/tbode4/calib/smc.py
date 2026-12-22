"""
Sequential Monte Carlo for the calibration (CONVENTIONS.md 8).

`smc_staged()` is Starsim's `ss.fitting.smc()` copied step for step, with a checkpoint after the prior's draws and after every stage, so a stopped
run resumes from its last finished stage and gives the same result as an unbroken one. `run_smc()` wraps it: a pool of single-threaded workers
replaced after every draw, a memory guard, each batch of likelihoods saved so a run stopped mid-stage replays them, and an optional store (a folder,
or az://<container>/<prefix>) that the checkpoints are mirrored to and refilled from, so a run moves between machines.

`score(z)` is one SMC point: the draw at that point of the unit cube, its log-likelihood, and a compact array of targets and outputs to keep.
"""
import os
import sys
import hashlib
import resource
import multiprocessing as mp
import numpy as np
import sciris as sc
import starsim as ss

from .. import save_versions, versions
from .pars import Space, SpaceCalibrated
from .targets import targets, target_keys, loglik, adjust, targets_used, _set_used
from . import model as md

__all__ = ['output_keys', 'keys', 'Space', 'score', 'smc_staged', 'run_smc', 'set_arm', 'set_space', 'set_targets', 'use_calibrated_inputs',
           'use_adopted', 'arm', 'space']

# Reported alongside the targets for every point
output_keys = ['prev_pt', 'odds_ratio', 'eta_run', 'unnotified_share_2019', 'notifications_2015', 'notifications_2019', 'notifications_2024',
               'od_2019', 'back_share_2020', 'prevalence_15plus_1995', 'prevalence_all_2020', 'notif_pt_model', 'reported_per_start_2019']
keys = target_keys + output_keys

arm = int(os.environ.get('TBODE_ARM', 3)) # The arm `score()` runs; a pool forked after set_arm() inherits it
space = Space(arm)


def set_arm(a):
    """ Set the arm `score()` runs. Call it before a pool is forked: its workers inherit the arm at import """
    global arm, space
    arm, space = a, Space(a)
    return space


def set_space(sp):
    """ Set the parameter space `score()` draws from, for an experiment that adds parameters. Call it before a pool is forked """
    global space
    space = sp
    return space


def use_calibrated_inputs(arm=3, n=None, extra=None, targets=None):
    """
    Install the adopted model (user, 2026-12-19; exp 53's arm 2): the treatment inputs that used to be solved or fixed become parameters, and
    WHO's recorded outcomes enter as a Dirichlet plus three lost-share targets. Call it before a pool is forked, so its workers inherit it.

    An experiment adds its own parameters through `extra`, as it would to `Space`, and its own target changes through `targets`, a set the
    adopted outcome targets are then added to. Returns the space and the keys `score()` keeps.
    """
    sp = set_space(SpaceCalibrated(arm=arm, extra=extra))
    kept = set_targets(md.targets_calibrated(n=n if n is not None else md.n_eff, base=targets))
    return sc.objdict(space=sp, kept=kept)


def use_adopted(arm=3, n=None, extra=None, drop=None, targets=None, window=None):
    """
    Install the adopted model (user, 2026-12-21; exp 54's arm 3): `use_calibrated_inputs()` with the untreated TB death rate falling
    exponentially rather than linearly between its two calibrated levels, and Mort_to_Prev in place of Mort_to_Inc. 37 parameters, 20 targets.
    Call it before a pool is forked, so its workers inherit it.

    An experiment adds its own parameters through `extra` and leaves some out through `drop`, as it would to `Space`, and changes targets
    through `targets`, a set the adopted mortality and outcome targets are then added to. Returns the space and the keys `score()` keeps.
    """
    sp = set_space(SpaceCalibrated(arm=arm, extra=extra, drop=drop, shape='exponential'))
    kept = set_targets(md.targets_adopted(n=n if n is not None else md.n_eff, base=targets, window=window or md.mort_to_prev_window))
    return sc.objdict(space=sp, kept=kept)


def set_targets(tg):
    """
    Replace the targets every draw and SMC point is scored against, for an experiment that changes them, and return the keys `score()` keeps.
    A Dirichlet target is kept as its component values, since each point holds one number per key. Call it at import, before a pool is forked,
    so its workers inherit the change
    """
    global keys
    _set_used(tg)
    kept = [kk for k, tt in tg.items() for kk in (list(tt['keys']) if tt['kind'] == 'dirichlet' else [k])]
    keys = kept + [k for k in output_keys if k not in kept]
    return keys


def score(z):
    """ One SMC point (a pool task): the draw's log-likelihood on the targets, and what to keep with it """
    x = space.from_unit(z)
    r = md.draw(x)
    sol = r.get('solves', None)
    t = adjust(r.targets, x) if r.status == 'ok' else {}
    kept = dict(values=np.array([float(t.get(k, np.nan)) for k in keys]), status=r.status, reasons=r.reasons, error=r.error[:200],
                rule=np.array([sol.rule.get(y, np.nan) for y in md.knots]) if sol else np.full(len(md.knots), np.nan),
                mu_f=np.array([sol.mu_f.get(y, np.nan) for y in md.knots]) if sol else np.full(len(md.knots), np.nan),
                reruns=int(r.get('reruns', 0)), foi_h=float(r.foi_h), secs=float(r.secs + r.get('secs_first', 0.0)),
                maxrss_mb=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/(1024**2 if sys.platform == 'darwin' else 1024)) # Bytes on macOS, kB on Linux
    ll = loglik(t) if r.status == 'ok' and np.isfinite(r.loglik) else -np.inf
    return ll, kept


#%% Starsim's SMC, checkpointed after every stage

def smc_staged(evaluate, logprior, prior, samples=1000, ess=0.5, moved=0.95, max_moves=20, final_moves=3, max_runs=None, rand_seed=None, verbose=True,
               ckpt=None, on_checkpoint=None, stop_after=None):
    """
    Starsim's ss.fitting.smc() (starsim 784457c8, starsim/internals/fitting.py), copied step for step, with a checkpoint after the prior's draws and
    after every stage, so a stopped run resumes from its last finished stage and gives the same result as an unbroken one.

    The checkpoint (ckpt/state.obj) holds everything the next stage depends on: the population (z, ll, lp, kept), beta, the log evidence, the step's
    scale, the points run, the stages so far, and the random generator's state. on_checkpoint(k) is called before each is written (here: saving the
    stage's evaluated points to their own file). stop_after: stop once k stages are done (for the unit test only).
    """
    import scipy.special as spsp
    rng = np.random.default_rng(rand_seed)
    max_runs = sc.ifelse(max_runs, np.inf)
    T = sc.timer()

    def run(Z):
        out = evaluate(Z, rng)
        ll, kept = out if isinstance(out, tuple) else (out, None)
        return np.asarray(ll, dtype=float), kept

    def normalized(logw):
        w = np.zeros(len(logw))
        ok = np.isfinite(logw)
        if ok.any():
            w[ok] = np.exp(logw[ok] - logw[ok].max())
            w /= w.sum()
        return w

    def eff(logw):
        w = normalized(logw)
        return 1/np.sum(w**2) if w.any() else 0.0

    def next_beta(ll, beta):
        alive = np.isfinite(ll)
        target = ess*alive.sum()
        if eff(np.where(alive, (1 - beta)*ll, -np.inf)) >= target:
            return 1.0
        lo, hi = beta, 1.0
        for _ in range(60):
            mid = (lo + hi)/2
            lo, hi = (mid, hi) if eff(np.where(alive, (mid - beta)*ll, -np.inf)) >= target else (lo, mid)
        return max(lo, beta + 1e-12)

    def save_state(k):
        if ckpt is None:
            return
        if on_checkpoint is not None:
            on_checkpoint(k)
        state = sc.objdict(k=k, z=z, ll=ll, lp=lp, kept=kept, beta=beta, log_evidence=log_evidence, scale=scale, runs=runs, stages=stages,
                           rng=rng.bit_generator.state, n=n, d=d, secs=T.toc(output=True) + secs0)
        tmp = ckpt / 'state.tmp'
        sc.save(tmp, state)
        os.replace(tmp, ckpt / 'state.obj') # Atomic: a crash mid-write leaves the previous checkpoint

    secs0 = 0.0
    if ckpt is not None and (ckpt / 'state.obj').exists():
        S = sc.load(ckpt / 'state.obj')
        z, ll, lp, kept, beta, log_evidence, scale, runs, stages, n, d, secs0 = S.z, S.ll, S.lp, S.kept, S.beta, S.log_evidence, S.scale, S.runs, S.stages, S.n, S.d, S.secs
        rng.bit_generator.state = S.rng
        k = S.k
        if verbose:
            print(f'SMC: resumed after {k} stage{"s" if k != 1 else ""} (β = {beta:.4g}, {runs} runs)', flush=True)
    else:
        z = np.atleast_2d(prior(samples, rng))
        n, d = z.shape
        ll, kept = run(z)
        lp = logprior(z)
        runs = n
        if not np.isfinite(ll).any():
            errormsg = f'None of the {n} draws from the prior has a finite log-likelihood, so SMC cannot start; check the bounds and priors, and the data'
            raise ValueError(errormsg)
        beta, log_evidence = 0.0, 0.0
        scale = 2.38/np.sqrt(d)
        stages = []
        k = 0
        save_state(k)
    finished = k >= 1 and (beta == 1 or runs + n > max_runs) # Starsim's own stopping rule, as checked at the end of the last stage done
    if not finished and not (stop_after is not None and k >= stop_after):
        while True:
            if beta < 1:
                new = next_beta(ll, beta)
                inc = np.where(np.isfinite(ll), (new - beta)*ll, -np.inf)
                log_evidence += spsp.logsumexp(inc) - np.log(n)
                w = normalized(inc)
                idx = np.minimum(np.searchsorted(np.cumsum(w), (rng.random() + np.arange(n))/n), n - 1)
                z, ll, lp = z[idx], ll[idx], lp[idx]
                kept = [kept[i] for i in idx] if kept is not None else None
                beta = new
            chol = np.linalg.cholesky(np.atleast_2d(np.cov(z.T)) + 1e-10*np.eye(d))
            stay, moves, accepted = 1.0, 0, []
            while moves < max_moves and (stay > 1 - moved or (beta == 1 and moves < final_moves)) and runs + n <= max_runs:
                prop = z + scale*rng.standard_normal((n, d)) @ chol.T
                ll_prop, kept_prop = run(prop)
                lp_prop = logprior(prop)
                runs += n
                with np.errstate(invalid='ignore'):
                    log_a = np.where(np.isfinite(ll_prop) & np.isfinite(lp_prop), beta*(ll_prop - ll) + lp_prop - lp, -np.inf)
                acc = np.log(rng.random(n)) < log_a
                z[acc], ll[acc], lp[acc] = prop[acc], ll_prop[acc], lp_prop[acc]
                if kept is not None:
                    kept = [kp if a else kk for kk, kp, a in zip(kept, kept_prop, acc)]
                rate = acc.mean()
                accepted.append(rate)
                stay *= 1 - rate
                scale *= np.exp(rate - 0.234)
                moves += 1
            stages.append(dict(beta=beta, moves=moves, acceptance=float(np.mean(accepted)) if accepted else np.nan, runs=runs))
            k += 1
            if verbose:
                print(f'SMC: β = {beta:.4g}, {moves} step{"s" if moves != 1 else ""} of the population, {stages[-1]["acceptance"]:.0%} of proposals accepted, {runs} runs, {T.toc(output=True) + secs0:.1f} s', flush=True)
            save_state(k)
            if beta == 1 or runs + n > max_runs or (stop_after is not None and k >= stop_after):
                break
    return sc.objdict(z=z, loglik=ll, kept=kept, beta=beta, log_evidence=log_evidence, runs=runs, stages=stages, secs=T.toc(output=True) + secs0)


#%% One SMC run, checkpointed and resumable

_log = []      # Points evaluated since the last checkpoint: (z, log-likelihood, inside the cube, kept)
_counted = [0] # Points saved at earlier checkpoints


def run_smc(folder, tag, rand_seed, arm=None, samples=1000, moved=0.9999, max_moves=100, max_runs=None, ncpus=4, store=None, versions_dir=None):
    """
    One SMC run, checkpointed after every stage in <folder>/checkpoints/<tag>/ and resumed from there; the result is saved to
    <folder>/smc_<tag>.obj and returned.

    - **folder:** where the checkpoints and the result go (an experiment's folder).
    - **tag:** names this run, e.g. 'arm3_seed1'.
    - **rand_seed:** SMC's seed. Runs with the same seed and unchanged code repeat.
    - **arm:** the arm to run (default: the one already set); set before the pool is forked.
    - **store:** a folder, or az://<container>/<prefix>, mirrored to as the checkpoints are written and refilled from before the run starts.
      Needs a `Store` class with `pull`, `push` and `delete`, given as an object (not a path) by the caller's launcher.
    - **versions_dir:** where to write versions.json (default: folder).
    """
    if arm is not None:
        set_arm(arm)
    folder = sc.path(folder)
    ckpt = folder / 'checkpoints' / tag
    batches = ckpt / 'batches' # Each batch of likelihoods of the stage in progress, so a run stopped mid-stage replays them
    batches.mkdir(parents=True, exist_ok=True)
    if store is not None:
        n_ckpt, n_batch = store.pull(f'{tag}/ckpt', ckpt), store.pull(f'{tag}/batches', batches)
        print(f'Store {store.root}: {n_ckpt} checkpoint files and {n_batch} batches pulled for {tag}', flush=True)
    push = (lambda path, rel: store.push(path, rel)) if store else (lambda path, rel: None)
    drop = (lambda rel: store.delete(rel)) if store else (lambda rel: None)
    state = ckpt / 'state.obj'
    done = sc.load(state).k if state.exists() else -1
    for fn in ckpt.glob('points_*.obj'): # Points of a stage whose checkpoint wasn't written are run again on resuming
        if int(fn.stem.split('_')[1]) > done:
            fn.unlink()
            drop(f'{tag}/ckpt/{fn.name}')
    for fn in batches.glob('s*_b*.obj'): # Batches of finished stages
        if int(fn.stem[1:4]) <= done:
            fn.unlink()
            drop(f'{tag}/batches/{fn.name}')
    log, counted = _log, _counted
    log.clear()
    counted[0] = sum(len(sc.load(fn)) for fn in ckpt.glob('points_*.obj'))
    cur = sc.objdict(stage=done + 1, batch=0, state_mtime=state.stat().st_mtime if state.exists() else None, replayed=0, computed=0)

    def sync_state():
        """ Push state.obj once smc_staged() has rewritten it, then drop the finished stage's batches """
        if state.exists() and state.stat().st_mtime != cur.state_mtime:
            push(state, f'{tag}/ckpt/state.obj')
            cur.state_mtime = state.stat().st_mtime
            k = sc.load(state).k
            for fn in batches.glob('s*_b*.obj'):
                if int(fn.stem[1:4]) <= k:
                    fn.unlink()
                    drop(f'{tag}/batches/{fn.name}')

    def on_checkpoint(k):
        fn = ckpt / f'points_{k:03d}.obj'
        sc.save(fn, list(log))
        push(fn, f'{tag}/ckpt/{fn.name}')
        counted[0] += len(log)
        log.clear()
        cur.stage, cur.batch = k + 1, 0

    def evaluate(Z, rng):
        sync_state()
        Z = np.atleast_2d(Z)
        key = hashlib.sha1(np.ascontiguousarray(Z).tobytes()).hexdigest()
        fn = batches / f's{cur.stage:03d}_b{cur.batch:04d}.obj'
        cur.batch += 1
        cached = sc.load(fn) if fn.exists() else None
        if cached is not None and cached.key == key:
            ll, kept, inside = cached.ll, cached.kept, cached.inside
            cur.replayed += 1
        else:
            if cached is not None:
                print(f'  [replay] {fn.name} was saved for other points; computing it again', flush=True)
            inside = np.all((Z >= 0) & (Z <= 1), axis=1)
            ll = np.full(len(Z), -np.inf)
            kept = [None]*len(Z)
            idx = np.flatnonzero(inside)
            if len(idx):
                for j, (l, k) in zip(idx, pool.map(score, [Z[j] for j in idx], chunksize=1)):
                    ll[j], kept[j] = l, k
            tmp = fn.with_name(fn.name + '.tmp')
            sc.save(tmp, sc.objdict(key=key, ll=ll, kept=kept, inside=inside))
            os.replace(tmp, fn)
            push(fn, f'{tag}/batches/{fn.name}')
            cur.computed += 1
        for j in range(len(Z)):
            log.append((Z[j].copy(), ll[j], bool(inside[j]), kept[j]))
        return ll, kept

    d = len(space.names)
    logprior = lambda Z: np.where(np.all((np.atleast_2d(Z) >= 0) & (np.atleast_2d(Z) <= 1), axis=1), 0.0, -np.inf)
    prior = lambda n, rng: rng.random((n, d))
    save_versions(versions_dir or folder, 'v4')
    ss.compile(verbose=False)
    md.population_by_age() # Once, in the parent, before forking
    T = sc.timer()
    with mp.get_context('fork').Pool(ncpus, maxtasksperchild=1) as pool: # A fresh worker for every draw
        guard = md.memory_guard(pool, report=60, counted=lambda: counted[0] + len(log))
        try:
            res = smc_staged(evaluate, logprior, prior, samples=samples, rand_seed=rand_seed, verbose=True, max_runs=max_runs, moved=moved,
                             max_moves=max_moves, ckpt=ckpt, on_checkpoint=on_checkpoint)
        finally:
            guard.set()
    sync_state()
    pts = sum((sc.load(fn) for fn in sorted(ckpt.glob('points_*.obj'))), [])
    res.wall_secs_this_session = T.toc(output=True)
    res.arm, res.tag, res.rand_seed, res.samples, res.ncpus, res.moved, res.max_moves, res.max_runs = space.arm, tag, rand_seed, samples, ncpus, moved, max_moves, max_runs
    res.names, res.out_keys, res.knots, res.target_keys = list(space.names), list(keys), list(md.knots), list(targets_used())
    res.theta = [space.from_unit(z) for z in np.atleast_2d(res.z)]
    res.versions = versions('v4')
    res.host = os.uname().nodename
    ks = [k for _, _, _, k in pts]
    nan = lambda n: np.full(n, np.nan)
    res.points = sc.objdict(
        z=np.array([p[0] for p in pts]), loglik=np.array([p[1] for p in pts]), inside=np.array([p[2] for p in pts]),
        status=np.array([k['status'] if k else 'outside' for k in ks]), reasons=np.array([k['reasons'] if k else '' for k in ks]),
        outs=np.array([k['values'] if k else nan(len(keys)) for k in ks]), rule=np.array([k['rule'] if k else nan(len(md.knots)) for k in ks]),
        mu_f=np.array([k['mu_f'] if k else nan(len(md.knots)) for k in ks]), reruns=np.array([k['reruns'] if k else 0 for k in ks]),
        foi_h=np.array([k['foi_h'] if k else np.nan for k in ks]), secs=np.array([k['secs'] if k else np.nan for k in ks]),
        maxrss_mb=np.array([k['maxrss_mb'] if k else np.nan for k in ks]), error=np.array([k['error'] if k else '' for k in ks]))
    res.model_runs = int(res.points.inside.sum())
    assert len(pts) == res.runs, f'{len(pts)} logged points against {res.runs} runs'
    res.batches_replayed, res.batches_computed = cur.replayed, cur.computed
    sc.save(folder / f'smc_{tag}.obj', res)
    push(folder / f'smc_{tag}.obj', f'results/smc_{tag}.obj')
    P = res.points
    st = {s: int((P.status == s).sum()) for s in np.unique(P.status)}
    print(f'SMC {tag}: beta = {res.beta}, {res.runs:,} points ({res.model_runs:,} run; by status {st}; {P.reruns.sum():,} rerun at 4 substeps), '
          f'{len(res.stages)} stages, log evidence {res.log_evidence:.3f}, {res.secs/60:.1f} min on {ncpus} workers (this session {res.wall_secs_this_session/60:.1f} min)', flush=True)
    return res
