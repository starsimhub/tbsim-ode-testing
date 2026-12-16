"""
Experiment 49: v14's treatment model (split returns, tau from f; exp 48's arm 2) calibrated with Starsim's SMC (README). From the repo root:

    PYTHONPATH=v4 v4/.venv/bin/python experiments/49_smc_v14/run.py check              # stage 0.1: exp 48's best point, against the laptop's saved values
    PYTHONPATH=v4 v4/.venv/bin/python experiments/49_smc_v14/run.py smc 1 [max_runs]   # stage 1: SMC seed 1 (max_runs: a short test run, stage 0.2)

EXP49_NCPUS sets the worker count (default 4); EXP49_SAMPLES the sample size (default 1000; smaller only to test the plumbing); EXP49_MOVED and EXP49_MAX_MOVES the moves (default 0.999 and 50; the fallback is 0.9999 and 100).
Workers are replaced after every draw, and a guard stops the job below 30% free memory (CLAUDE.md, Environment).
"""
import os
os.environ.setdefault('NUMBA_NUM_THREADS', '1')
import sys
import time
import resource
import threading
import importlib.util
import multiprocessing as mp
import numpy as np
import sciris as sc
import starsim as ss

here = sc.thispath(__file__)
RUN = os.environ.get('EXP49_RUN', '') # Which SMC runs summary(), outcomes() and the figures read and write: '' for the first runs, '_moved0.9999_max100' for the longer moves
root = here.parents[1]
sys.path.insert(0, str(root / 'v4'))
import tbode4 # noqa: E402

e48 = root / 'experiments' / '48_true_tb_share_from_f'
ncpus = int(os.environ.get('EXP49_NCPUS', 4))


def load_module(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    sys.modules[name] = mod
    spec.loader.exec_module(mod)
    return mod


r48 = load_module('run48', e48 / 'run.py')
r46 = r48.r46
space = r48.Space(2) # Exp 48's arm 2: split returns, tau(f) = 1 - 0.92 f, u_pre ~ Beta(29.7, 23.1)
names = space.names
d = len(names) # 29
target_keys = list(r46.targets)
output_keys = ['prev_pt', 'odds_ratio', 'eta_run', 'unnotified_share_2019', 'notifications_2015', 'notifications_2019', 'notifications_2024', 'od_2019',
               'back_share_2020', 'prevalence_15plus_1995', 'prevalence_all_2020']
keys = target_keys + output_keys
knots = list(r46.knots)


#%% One point

def score(z):
    """ One SMC point (a pool task): the whole draw's log-likelihood, and what to keep with it (a compact array of targets and outputs) """
    x = space.from_unit(z)
    r = r46.draw(x)
    sol = r.get('solves', None)
    kept = dict(values=np.array([float(r.targets.get(k, np.nan)) for k in keys]), status=r.status, reasons=r.reasons, error=r.error[:200],
                rule=np.array([sol.rule.get(y, np.nan) for y in knots]) if sol else np.full(len(knots), np.nan),
                mu_f=np.array([sol.mu_f.get(y, np.nan) for y in knots]) if sol else np.full(len(knots), np.nan),
                reruns=int(r.get('reruns', 0)), foi_h=float(r.foi_h), secs=float(r.secs + r.get('secs_first', 0.0)),
                maxrss_mb=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/(1024**2 if sys.platform == 'darwin' else 1024)) # Bytes on macOS, kB on Linux
    ll = float(r.loglik) if r.status == 'ok' and np.isfinite(r.loglik) else -np.inf
    return ll, kept


#%% Stage 0.1: exp 48's best point

def check():
    """ Exp 48's arm 2 best point on this machine, against the values saved on the laptop """
    tbode4.save_versions(here, 'v4')
    ss.compile(verbose=False)
    F = sc.load(e48 / 'fit_tau_f.obj')
    z = F.best[F.best_start]['z']
    saved = F.check[('best', 1/6)]
    ll, kept = score(z)
    got = dict(zip(keys, kept['values']))
    rel = {k: abs(got[k]/saved.targets[k] - 1) for k in keys if saved.targets.get(k) and np.isfinite(got[k])}
    worst = max(rel, key=rel.get)
    lines = [f'Stage 0.1: exp 48\'s arm 2 best point on {sc.getplatform()} ({os.uname().nodename})',
             f'  log-likelihood: here {ll:.10f}, saved {saved.loglik:.10f}, difference {ll - saved.loglik:.2e}',
             f'  largest relative difference over {len(rel)} targets and outputs: {rel[worst]:.2e} ({worst})',
             f'  status {kept["status"]}, deaths rule margin {np.nanmax(kept["rule"]):.4f}, reruns {kept["reruns"]}, {kept["secs"]:.2f} s, peak memory {kept["maxrss_mb"]:.0f} MB']
    text = '\n'.join(lines)
    sc.savetext(here / 'stage0_check.out', text)
    print(text)


#%% Stage 1: SMC

_pool = None
_log = [] # Points evaluated since the last checkpoint: (z, log-likelihood, inside the cube, kept)
_counted = [0] # Points saved at earlier checkpoints


def smc_evaluate(Z, rng):
    """ SMC's evaluate(): log-likelihoods at unit-cube points; points outside the cube aren't run (their prior density is 0) """
    Z = np.atleast_2d(Z)
    inside = np.all((Z >= 0) & (Z <= 1), axis=1)
    ll = np.full(len(Z), -np.inf)
    kept = [None]*len(Z)
    idx = np.flatnonzero(inside)
    if len(idx):
        outs = _pool.map(score, [Z[j] for j in idx], chunksize=1)
        for j, (l, k) in zip(idx, outs):
            ll[j], kept[j] = l, k
    for j in range(len(Z)):
        _log.append((Z[j].copy(), ll[j], bool(inside[j]), kept[j]))
    return ll, kept


def smc_logprior(Z):
    Z = np.atleast_2d(Z)
    return np.where(np.all((Z >= 0) & (Z <= 1), axis=1), 0.0, -np.inf) # Uniform on the unit cube, mapped to the priors by Space(2)


def smc_prior(n, rng):
    return rng.random((n, d))


def memory_guard(pool, min_free=0.30, every=5, report=60):
    """ Stops the job if free memory falls below min_free (exp 46's free_memory()); prints free memory every `report` seconds """
    stop = threading.Event()
    T = sc.timer()

    def watch():
        last = -report
        while not stop.wait(every):
            free = r46.free_memory()
            if T.toc(output=True) - last >= report:
                last = T.toc(output=True)
                print(f'  [memory] {free:.0%} free at {last/60:.1f} min; {_counted[0] + len(_log):,} points so far', flush=True)
            if free < min_free:
                print(f'Memory guard: free memory {free:.0%} < {min_free:.0%}; stopping', flush=True)
                pool.terminate()
                os._exit(3)

    threading.Thread(target=watch, daemon=True).start()
    return stop


def smc_staged(evaluate, logprior, prior, samples=1000, ess=0.5, moved=0.95, max_moves=20, final_moves=3, max_runs=None, rand_seed=None, verbose=True,
               ckpt=None, on_checkpoint=None, stop_after=None):
    """
    Starsim's ss.fitting.smc() (starsim 784457c8, starsim/internals/fitting.py), copied step for step, with a checkpoint after the prior's draws and
    after every stage, so a stopped run resumes from its last finished stage and gives the same result as an unbroken one (test_staged()).

    The checkpoint (ckpt/state.obj) holds everything the next stage depends on: the population (z, ll, lp, kept), β, the log evidence, the step's
    scale, the points run, the stages so far, and the random generator's state. on_checkpoint(k) is called before each is written (here: saving the
    stage's evaluated points to their own file). stop_after: stop once k stages are done (for test_staged() only).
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


def test_staged(d_test=5, samples=200, seed=7):
    """ smc_staged() against ss.fitting.smc() with a fast synthetic likelihood (a correlated Gaussian on the unit cube, with some points given no
    likelihood): unbroken, and stopped after 1 and after 3 stages then resumed. Every result must be identical, and the logged points must add up """
    import shutil
    rng0 = np.random.default_rng(1)
    A = rng0.normal(size=(d_test, d_test))
    prec = A @ A.T*40 + np.eye(d_test)*20
    mu = rng0.uniform(0.3, 0.7, d_test)
    calls = []

    def evaluate(Z, rng):
        Z = np.atleast_2d(Z)
        dz = Z - mu
        ll = -0.5*np.einsum('ij,jk,ik->i', dz, prec, dz)
        ll[Z[:, 0] > 0.9] = -np.inf # Points with no likelihood, as with no equilibrium
        inside = np.all((Z >= 0) & (Z <= 1), axis=1)
        ll[~inside] = -np.inf
        calls.extend(list(Z))
        return ll, [dict(v=float(x)) for x in ll]
    logprior = lambda Z: np.where(np.all((np.atleast_2d(Z) >= 0) & (np.atleast_2d(Z) <= 1), axis=1), 0.0, -np.inf)
    prior = lambda n, rng: rng.random((n, d_test))
    kw = dict(samples=samples, moved=0.999, max_moves=50, rand_seed=seed, verbose=False)
    ref = ss.fitting.smc(evaluate, logprior, prior, **kw)
    n_ref = len(calls)
    out = [f'Reference (ss.fitting.smc): {len(ref.stages)} stages, {ref.runs} points, β = {ref.beta}, log evidence {ref.log_evidence:.6f}']
    tmp = here / 'checkpoints' / '_test'
    cases = [('unbroken, no checkpoints', None, [None]), ('unbroken, with checkpoints', tmp, [None]), ('stopped after 1 stage, resumed', tmp, [1, None]),
             ('stopped after 3 stages, resumed', tmp, [3, None])]
    ok = True
    capped = dict(kw, max_runs=ref.stages[1]['runs'] + 3*samples) # Ends by max_runs partway through the third stage
    calls.clear()
    ref_cap = ss.fitting.smc(evaluate, logprior, prior, **capped)
    for label, stops in [('capped by max_runs, unbroken', [None]), ('capped by max_runs, stopped after 1 stage, resumed', [1, None]),
                         ('capped by max_runs, finished, then resumed again', [None, None])]:
        shutil.rmtree(tmp, ignore_errors=True)
        tmp.mkdir(parents=True)
        for st in stops:
            res = smc_staged(evaluate, logprior, prior, ckpt=tmp, stop_after=st, **capped)
        same = np.array_equal(res.z, ref_cap.z) and res.beta == ref_cap.beta and res.log_evidence == ref_cap.log_evidence and res.stages == ref_cap.stages
        ok &= same
        out.append(f'  {label}: {"identical" if same else "DIFFERENT"} (β = {res.beta:.4g}, {len(res.stages)} stages, against {len(ref_cap.stages)})')
    for label, ck, stops in cases:
        if ck is not None:
            shutil.rmtree(ck, ignore_errors=True)
            ck.mkdir(parents=True)
        calls.clear()
        for st in stops:
            res = smc_staged(evaluate, logprior, prior, ckpt=ck, stop_after=st, **kw)
        same = (np.array_equal(res.z, ref.z) and np.array_equal(res.loglik, ref.loglik) and res.beta == ref.beta and res.log_evidence == ref.log_evidence
                and res.runs == ref.runs and res.stages == ref.stages and [k['v'] for k in res.kept] == [k['v'] for k in ref.kept] and len(calls) == n_ref)
        ok &= same
        out.append(f'  {label}: {"identical" if same else "DIFFERENT"} (points evaluated {len(calls)} against {n_ref})')
    shutil.rmtree(tmp, ignore_errors=True)
    text = '\n'.join(out) + f'\n{"PASS" if ok else "FAIL"}'
    print(text)
    return ok


def run_smc(seed, max_runs=None, samples=1000, moved=0.999, max_moves=50):
    """ Starsim's SMC with CONVENTIONS.md 8's settings, through smc_staged(): checkpointed after every stage in checkpoints/<tag>/, and resumed from
    there if a checkpoint exists. Saved to smc_<tag>.obj, tag seed{seed}[_moved..._max...][_test] """
    global _pool
    tag = f'seed{seed}' + ('' if moved == 0.999 and max_moves == 50 else f'_moved{moved}_max{max_moves}') + ('' if max_runs is None and samples == 1000 else '_test')
    ckpt = here / 'checkpoints' / tag
    ckpt.mkdir(parents=True, exist_ok=True)
    state = ckpt / 'state.obj'
    done = sc.load(state).k if state.exists() else -1
    for fn in ckpt.glob('points_*.obj'): # Points of a stage whose checkpoint wasn't written (stopped mid-save) are run again on resuming
        if int(fn.stem.split('_')[1]) > done:
            fn.unlink()
    _log.clear()
    _counted[0] = sum(len(sc.load(fn)) for fn in ckpt.glob('points_*.obj'))

    def on_checkpoint(k):
        sc.save(ckpt / f'points_{k:03d}.obj', list(_log)) # The points evaluated since the last checkpoint
        _counted[0] += len(_log)
        _log.clear()

    tbode4.save_versions(here, 'v4')
    ss.compile(verbose=False)
    r46.population_by_age() # Once, in the parent, before forking
    T = sc.timer()
    with mp.get_context('fork').Pool(ncpus, maxtasksperchild=1) as pool: # A fresh worker for every draw (each Starsim draw leaves ~150 MB behind)
        _pool = pool
        guard = memory_guard(pool)
        try:
            res = smc_staged(smc_evaluate, smc_logprior, smc_prior, samples=samples, rand_seed=seed, verbose=True, max_runs=max_runs, moved=moved, max_moves=max_moves,
                             ckpt=ckpt, on_checkpoint=on_checkpoint)
        finally:
            guard.set()
    _pool = None
    log = sum((sc.load(fn) for fn in sorted(ckpt.glob('points_*.obj'))), [])
    res.wall_secs_this_session = T.toc(output=True)
    res.seed, res.samples, res.ncpus, res.moved, res.max_moves, res.max_runs = seed, samples, ncpus, moved, max_moves, max_runs
    res.names, res.out_keys, res.knots = list(names), list(keys), knots
    res.theta = [space.from_unit(z) for z in np.atleast_2d(res.z)]
    res.versions = tbode4.versions('v4')
    res.host = os.uname().nodename
    ks = [k for _, _, _, k in log]
    nan = lambda n: np.full(n, np.nan)
    res.points = sc.objdict(
        z=np.array([p[0] for p in log]), loglik=np.array([p[1] for p in log]), inside=np.array([p[2] for p in log]),
        status=np.array([k['status'] if k else 'outside' for k in ks]), reasons=np.array([k['reasons'] if k else '' for k in ks]),
        outs=np.array([k["values"] if k else nan(len(keys)) for k in ks]), rule=np.array([k['rule'] if k else nan(len(knots)) for k in ks]),
        mu_f=np.array([k['mu_f'] if k else nan(len(knots)) for k in ks]), reruns=np.array([k['reruns'] if k else 0 for k in ks]),
        foi_h=np.array([k['foi_h'] if k else np.nan for k in ks]), secs=np.array([k['secs'] if k else np.nan for k in ks]),
        maxrss_mb=np.array([k['maxrss_mb'] if k else np.nan for k in ks]), error=np.array([k['error'] if k else '' for k in ks]))
    res.model_runs = int(res.points.inside.sum())
    assert len(log) == res.runs, f'{len(log)} logged points against {res.runs} runs'
    sc.save(here / f'smc_{tag}.obj', res)
    P = res.points
    st = {s: int((P.status == s).sum()) for s in np.unique(P.status)}
    print(f'SMC seed {seed}: beta = {res.beta}, {res.runs:,} points ({res.model_runs:,} run; by status {st}; {P.reruns.sum():,} rerun at 4 substeps), '
          f'{len(res.stages)} stages, log evidence {res.log_evidence:.3f}, {res.secs/60:.1f} min on {ncpus} workers (this session {res.wall_secs_this_session/60:.1f} min)', flush=True)
    ok = P.status == 'ok'
    if ok.any():
        print(f'  seconds per usable draw: median {np.median(P.secs[ok]):.2f}; peak memory per worker: median {np.nanmedian(P.maxrss_mb):.0f} MB, largest {np.nanmax(P.maxrss_mb):.0f} MB; '
              f'best log-likelihood {np.max(P.loglik):.2f}', flush=True)
    return res


#%% Stage 2: checks at posterior draws (laptop)

def check_sets(n=10, seed=49):
    """ Seed 1's posterior draw nearest the medians (unit cube) and n - 1 at random """
    r = sc.load(here / f'smc_seed1{RUN}.obj')
    z = np.atleast_2d(r.z)
    near = int(np.argmin(np.sum((z - np.median(z, axis=0))**2, axis=1)))
    rest = np.random.default_rng(seed).choice([i for i in range(len(z)) if i != near], n - 1, replace=False)
    return [int(near)] + [int(i) for i in rest], r


def checks():
    """ Step halving (monthly against 2-month steps) and the solves done twice, at 10 of seed 1's posterior draws """
    idx, r = check_sets()
    jobs = []
    for i in idx:
        x = space.from_unit(r.z[i])
        jobs += [((i, 'base'), x, dict()), ((i, 'monthly'), x, dict(h=1/12)), ((i, 'passes2'), x, dict(passes=2))]
    res = {q.i: q for q in r46.run_jobs(jobs, n=4, log_every=6)} # Monthly runs peak at about 2.4 GB (exp 46)
    sc.save(here / f'checks{RUN}.obj', res)
    rows = []
    for i in idx:
        b = res[(i, 'base')]
        for arm in ['monthly', 'passes2']:
            a = res[(i, arm)]
            d = {k: a.targets[k]/b.targets[k] - 1 for k in target_keys if b.targets.get(k)}
            worst = max(d, key=lambda k: abs(d[k]))
            rows.append(dict(draw=i, arm=arm, status=a.status, largest=100*d[worst], target=worst, loglik_base=b.loglik, loglik_arm=a.loglik))
    import pandas as pd
    df = pd.DataFrame(rows)
    df.to_csv(here / f'checks{RUN}.csv', index=False)
    lines = [f'Stage 2: checks at 10 of seed 1\'s posterior draws (the first is the draw nearest the medians)',
             'Largest relative difference over the 15 targets (%), against the run at 2-month steps with the solves done once', df.to_string(index=False, float_format=lambda v: f'{v:.4f}'),
             f'\nLargest over the draws: monthly {df[df.arm == "monthly"].largest.abs().max():.3f}% (standard 0.1%), solves twice {df[df.arm == "passes2"].largest.abs().max():.3f}% (standard 0.3%)']
    text = '\n'.join(lines)
    sc.savetext(here / f'checks{RUN}.out', text)
    print(text)


#%% Treatment outcomes: true against recorded (WHO)

outcome_parts = [ # (key, label, WHO's category); shares of courses started, from tbode4.outcome_shares_v12()
    ('complete_cure', 'Cured by completing', 'success'),
    ('relapse', 'Relapse after apparent cure', 'success'),
    ('hidden', 'Hidden failure (recorded as success)', 'success'),
    ('recorded_failure', 'Recorded failure', 'failed'),
    ('died_tb', 'Died of TB', 'died'),
    ('died_bg', 'Died of other causes', 'died'),
    ('lost_cured', 'Lost to follow-up, cured', 'lost'),
    ('lost_not_cured', 'Lost to follow-up, not cured', 'lost')]


def who_outcomes(years=r46.window, yearly=False):
    """ WHO's outcomes of evaluated new and relapse cases, India, as yearly shares (exp 35's outcomes_all_new.csv): averaged over the cohort years,
    or with yearly=True a DataFrame by year """
    import pandas as pd
    df = pd.read_csv(root / 'experiments' / '35_treatment_outcomes' / 'outcomes_all_new.csv').set_index('year').loc[list(years), ['died', 'lost', 'failed']]
    df['success'] = 1 - df.sum(axis=1)
    if yearly:
        return df
    return {k: float(df[k].mean()) for k in ['died', 'lost', 'failed', 'success']}


def outcomes(n=100, suffix=None, seed=49):
    """ Each course's true outcomes over courses started in 2019–2023 (exp 46's solve()'s window), at n draws from each seed's posterior.
    Reruns the draws (the solved h and mu_f and the background death rate weren't kept); saved to outcomes{suffix}.obj """
    suffix = RUN if suffix is None else suffix
    from tbode4.treat import outcome_shares_v12
    rng = np.random.default_rng(seed)
    jobs = []
    for s in [1, 2]:
        r = sc.load(here / f'smc_seed{s}{suffix}.obj')
        for i in rng.choice(len(r.z), n, replace=False):
            jobs.append(((s, int(i)), space.from_unit(r.z[i]), dict()))
    res = r46.run_jobs(jobs, n=4, log_every=25)
    rows = []
    for q in res:
        if q.status != 'ok':
            continue
        sol, x = q.solves, q.x
        nat, trend, tx = r46.to_pars(x)
        widths = tbode4.phase_lengths(0.5, 1/6, r46.h0)
        qk = tbode4.q_phases(tx.psi, widths)
        kx = np.array(r46.knots, dtype=float)
        at = lambda kn, y: float(np.interp(y, kx, [kn[k] for k in r46.knots]))
        o = [outcome_shares_v12(tx.c, tx.mu0, at(sol.mu_f, y), at(sol.h, y), qk, widths, tx.sigma, tx.kappa, bg=sol.bg[y]) for y in r46.window]
        row = {k: float(np.mean([v[k] for v in o])) for k in ['complete_cure', 'relapse', 'hidden', 'recorded_failure', 'died_tb', 'died_bg', 'lost', 'lost_cured', 'success']}
        row['lost_not_cured'] = row['lost'] - row['lost_cured']
        # Unnotified private courses of people with TB (CONVENTIONS.md 9; exp 46's solve()): outcome at once, no death; a share r_u = r_n + zeta (1 − r_n)
        # returns to TB, of which notified courses' relapse share as relapses and the rest staying ill; the others are cured
        r_n = float(np.mean([tbode4.returns_notified(v) for v in o]))
        row.update(r_n=r_n, zeta=x['zeta'], tau=1 - r48.x_u*x['f'], unn_cured=(1 - r_n)*(1 - x['zeta']), unn_relapse=row['relapse'],
                   unn_stay=r_n - row['relapse'], unn_stay_zeta=x['zeta']*(1 - r_n))
        row.update(seed=q.i[0], draw=q.i[1], c=tx.c)
        rows.append(row)
    import pandas as pd
    df = pd.DataFrame(rows)
    out = sc.objdict(draws=df, who=who_outcomes(), schedule=dict(died=r46.d_share, lost=float(np.mean([r46.ell(y) for y in r46.window]))), suffix=suffix)
    sc.save(here / f'outcomes{suffix}.obj', out)
    fig_outcomes(suffix)
    return out


def fig_outcomes(suffix=None):
    """ True outcomes of a course against WHO's recorded outcomes, 2019–2023 starts: two panels (success; failed, died and lost), from outcomes{suffix}.obj """
    suffix = RUN if suffix is None else suffix
    import pandas as pd
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    O = sc.load(here / f'outcomes{suffix}.obj')
    df, who = O.draws, O.who
    mean = {k: float(df[k].mean()) for k, _, _ in outcome_parts}
    ci = {k: np.percentile(df[k], [2.5, 97.5]) for k, _, _ in outcome_parts}
    rec = {cat: df[[k for k, _, c in outcome_parts if c == cat]].sum(axis=1) for cat in ['success', 'failed', 'died', 'lost']}
    colours = dict(complete_cure='#2ca02c', relapse='#98df8a', hidden='#ff7f0e', recorded_failure='#7f7f7f', died_tb='#d62728', died_bg='#ff9896',
                   lost_cured='#1f77b4', lost_not_cured='#aec7e8')
    private = 'unn_cured' in df
    fig, axs = plt.subplots(1, 3 if private else 2, figsize=(20 if private else 14, 7.5), gridspec_kw=dict(width_ratios=[1, 2.2, 1.3] if private else [1, 2.2]))
    panels = [(axs[0], ['success']), (axs[1], ['failed', 'died', 'lost'])]
    names_cat = dict(success='Recorded as success', failed='Recorded as failed', died='Recorded as died', lost='Recorded as lost to follow-up')
    for ax, cats in panels:
        ticks, labels = [], []
        wy = who_outcomes(yearly=True)
        bw = 0.17 # WHO's yearly bars: five, side by side, in [x0 - 0.45, x0 + 0.45]
        for j, cat in enumerate(cats):
            x0 = 3*j
            for i, y in enumerate(wy.index):
                xi = x0 - 0.34 + i*bw
                ax.bar(xi, wy.loc[y, cat]*100, width=bw*0.9, color='white', edgecolor='k', hatch='//', label='WHO, reported, by cohort year' if (j == 0 and i == 0) else None)
                ticks.append(xi)
                labels.append(str(y))
            if cat in O.schedule: # The share the model's h and mu_f are solved to (exp 35's schedule: died the 1999–2023 mean, lost a fitted trend)
                ax.plot([x0 - 0.5, x0 + 1.5], [O.schedule[cat]*100]*2, color='k', ls='--', lw=1.2,
                        label='The model\'s input (solved to; died: the 1999–2023 mean)' if cat == 'died' else None)
            bottom = 0.0
            for k, lab, c in outcome_parts:
                if c != cat:
                    continue
                ax.bar(x0 + 1, mean[k]*100, width=0.8, bottom=bottom, color=colours[k], edgecolor='k', label=lab)
                bottom += mean[k]*100
            lo, hi = np.percentile(rec[cat], [2.5, 97.5])*100
            ax.errorbar(x0 + 1, bottom, yerr=[[bottom - lo], [hi - bottom]], color='k', capsize=4, lw=1)
            ticks.append(x0 + 1)
            labels.append('Model\n2019–23')
            ax.text(x0 + 0.5, -0.2, names_cat[cat], transform=ax.get_xaxis_transform(), ha='center', va='top', fontsize=10)
        ax.set_xticks(ticks, labels, fontsize=7.5, rotation=90)
        ax.set_ylabel('Share of courses started (%)')
        ax.grid(axis='y', alpha=0.3)
    axs[0].set_ylim(0, 100)
    if private: # True outcomes of a notified course against an unnotified private course of someone with TB
        ax = axs[2]
        groups = [('Notified course', [('Cured', df.complete_cure + df.lost_cured, '#2ca02c'), ('Relapse after cure', df.relapse, '#98df8a'),
                                       ('Failure or loss, not cured', df.hidden + df.recorded_failure + df.lost_not_cured, '#ff7f0e'), ('Died', df.died_tb + df.died_bg, '#d62728')]),
                  ('Unnotified private\ncourse (TB only)', [('Cured', df.unn_cured, '#2ca02c'), ('Relapse after cure', df.unn_relapse, '#98df8a'),
                                       ('Failure or loss, not cured', df.unn_stay, '#ff7f0e'), ('Extra return to TB (ζ)', df.unn_stay_zeta, '#9467bd')])]
        seen = set()
        for j, (name, parts) in enumerate(groups):
            bottom = 0.0
            for lab, v, c in parts:
                m = float(v.mean())*100
                ax.bar(j, m, width=0.6, bottom=bottom, color=c, edgecolor='k', label=lab if lab not in seen else None)
                seen.add(lab)
                if m > 2.5:
                    ax.text(j, bottom + m/2, f'{m:.1f}%', ha='center', va='center', fontsize=8)
                bottom += m
            cured = parts[0][1]*100
            ax.errorbar(j, float(cured.mean()), yerr=[[float(cured.mean() - np.percentile(cured, 2.5))], [float(np.percentile(cured, 97.5) - cured.mean())]], color='k', capsize=4, lw=1)
        ax.set_xticks([0, 1], [g[0] for g in groups], fontsize=9)
        ax.set_ylim(0, 100)
        ax.set_ylabel('Share of courses started by people with TB (%)')
        ax.grid(axis='y', alpha=0.3)
        tau = df.tau*100
        ax.set_title(f'True outcomes, notified against unnotified private treatment\n(error bars: 95% interval of the share cured). Only τ = {tau.median():.0f}% '
                     f'({np.percentile(tau, 2.5):.0f}–{np.percentile(tau, 97.5):.0f}%)\nof unnotified private courses are for TB; the model counts only those', fontsize=9)
    for ax, ncol in [(axs[0], 1), (axs[1], 2)] + ([(axs[2], 1)] if private else []):
        ax.legend(loc='upper center', bbox_to_anchor=(0.5, -0.27), ncol=ncol, fontsize=9, frameon=False)
    true_cure = (df.complete_cure + df.lost_cured)*100
    fig.suptitle(f'Exp 49: what happens to people starting notified treatment (2019–2023 starts), against what WHO records\n'
                 f'Model: posterior means of {len(df)} draws, error bars the 95% interval of each recorded category. Truly cured: {true_cure.mean():.1f}% '
                 f'({np.percentile(true_cure, 2.5):.1f}–{np.percentile(true_cure, 97.5):.1f}%); recorded success {rec["success"].mean()*100:.1f}%, WHO {who["success"]*100:.1f}% (2019–2023 mean)', fontsize=10)
    fig.tight_layout()
    fig.savefig(here / f'fig_outcomes{suffix}.png', dpi=120)
    plt.close(fig)
    tab = pd.DataFrame([dict(outcome=lab, who_category=c, mean=mean[k], lo=ci[k][0], hi=ci[k][1]) for k, lab, c in outcome_parts])
    tab.to_csv(here / f'outcomes{suffix}.csv', index=False)
    print(tab.to_string(index=False, float_format=lambda v: f'{100*v:.2f}%'))
    if private:
        for k, lab in [('unn_cured', 'unnotified, cured'), ('unn_relapse', 'unnotified, relapse'), ('unn_stay', 'unnotified, failure or loss not cured'), ('unn_stay_zeta', 'unnotified, extra return (zeta)')]:
            print(f'  {lab}: {100*df[k].mean():.2f}% ({100*np.percentile(df[k], 2.5):.2f}–{100*np.percentile(df[k], 97.5):.2f}%)')
    print('WHO, 2019–2023 mean:', {k: f'{100*v:.2f}%' for k, v in who.items()}, '; the model\'s solved inputs: died', f'{100*O.schedule["died"]:.2f}%, lost', f'{100*O.schedule["lost"]:.2f}%')


#%% Summary

def wquantile(x, w, q):
    i = np.argsort(x)
    c = np.cumsum(w[i])
    c = (c - 0.5*w[i])/c[-1]
    return np.interp(q, c, x[i])


def target_ll(k, x):
    """ One target's log-likelihood term (exp 46's loglik(), term by term) """
    t = r46.targets[k]
    from scipy import stats
    if not np.isfinite(x) or x <= 0:
        return -np.inf
    if t['kind'] == 'binomial':
        return stats.binom.logpmf(t['x'], t['n'], min(x, 1 - 1e-12))
    if t['kind'] == 'beta':
        return stats.beta.logpdf(x, t['a'], t['b'])
    return -0.5*((np.log(t['mean']) - np.log(x))/t['sigma'])**2 - np.log(t['sigma']*np.sqrt(2*np.pi))


def effective_prior():
    """ Exp 46's prior-arm draws that reached the solves and passed them (status 'ok'), on this experiment's unit cube; with their deaths rule margins and
    smallest mu_f. u_pre's column is replaced by its nominal prior (uniform on the cube), since u_pre plays no part in the rejections (README) """
    R = sc.load(root / 'experiments' / '46_treatment_v14' / 'stage2_prior.obj')
    solved = [q for q in R if 'solves' in q and q.solves is not None and q.status in ('ok', 'rejected')]
    ok = [q for q in solved if q.status == 'ok']
    z = np.array([space.to_unit(q.x) for q in ok])
    z[:, names.index('u_pre')] = np.random.default_rng(46).random(len(ok))
    rule = np.array([max(q.solves.rule.values()) for q in ok])
    muf = np.array([min(q.solves.mu_f.values()) for q in ok])
    return sc.objdict(z=z, rule=rule, mu_f=muf, n_ok=len(ok), n_solved=len(solved))


def posterior(seed):
    r = sc.load(here / f'smc_seed{seed}{RUN}.obj')
    K = r.kept
    return sc.objdict(res=r, z=np.atleast_2d(r.z), theta={k: np.array([t[k] for t in r.theta]) for k in names}, ll=np.asarray(r.loglik),
                      outs=np.array([k['values'] for k in K]), rule=np.array([np.nanmax(k['rule']) for k in K]), mu_f=np.array([np.nanmin(k['mu_f']) for k in K]),
                      reruns=np.array([k['reruns'] for k in K]))


def summary(seeds=(1, 2)):
    import pandas as pd
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from scipy import stats
    P = {s: posterior(s) for s in seeds if (here / f'smc_seed{s}{RUN}.obj').exists()}
    seeds = list(P)
    E = effective_prior()
    L = [f'Experiment 49: SMC on v14\'s treatment model (split returns, tau from f), seeds {seeds}; 1,000 draws each, moved={P[seeds[0]].res.moved}, max_moves={P[seeds[0]].res.max_moves}']

    # Convergence, within each run
    rows = []
    for s, p in P.items():
        r, st, pts = p.res, pd.DataFrame(p.res.stages), p.res.points
        status = {k: int((pts.status == k).sum()) for k in ['ok', 'no_equilibrium', 'rejected', 'extinct', 'error', 'outside']}
        rows.append(dict(seed=s, stages=len(st), max_steps=int(st.moves.max()), capped_stages=int((st.moves >= r.max_moves).sum()), median_acceptance=float(st.acceptance.median()),
                         points=r.runs, model_runs=r.model_runs, **status, reruns=int(pts.reruns.sum()), distinct=len(np.unique(p.z, axis=0)), log_evidence=r.log_evidence,
                         minutes=r.secs/60, workers=r.ncpus, host=r.host, best_loglik_any_point=float(np.max(pts.loglik)), best_loglik_posterior=float(p.ll.max())))
    conv = pd.DataFrame(rows).set_index('seed')
    conv.to_csv(here / f'summary_convergence{RUN}.csv')
    L += ['\n1. Each run', conv.T.to_string()]

    # Agreement between seeds
    if len(seeds) == 2:
        a, b = P[seeds[0]], P[seeds[1]]
        ag = []
        for nm in names:
            qa, qb = np.percentile(a.theta[nm], [25, 50, 75]), np.percentile(b.theta[nm], [25, 50, 75])
            sd = np.sqrt(0.5*(a.theta[nm].var() + b.theta[nm].var()))
            ag.append(dict(parameter=nm, agree=bool(qb[0] <= qa[1] <= qb[2] and qa[0] <= qb[1] <= qa[2]), gap_sd=abs(qa[1] - qb[1])/sd, median_1=qa[1], median_2=qb[1]))
        ag = pd.DataFrame(ag)
        ag.to_csv(here / f'summary_agreement{RUN}.csv', index=False)
        L += [f'\n2. Agreement between seeds (each median inside the other seed\'s central 50%): {int(ag.agree.sum())} of {len(ag)}; gap between medians in posterior SDs: '
              f'median {ag.gap_sd.median():.2f}, largest {ag.gap_sd.max():.2f} ({ag.parameter[ag.gap_sd.idxmax()]})', ag.to_string(index=False, float_format=lambda v: f'{v:.4g}')]

    # Pooled posterior (equal weight per seed)
    z = np.vstack([p.z for p in P.values()])
    theta = {k: np.concatenate([p.theta[k] for p in P.values()]) for k in names}
    outs = np.vstack([p.outs for p in P.values()])
    rule = np.concatenate([p.rule for p in P.values()])
    muf = np.concatenate([p.mu_f for p in P.values()])
    ll = np.concatenate([p.ll for p in P.values()])
    best = max(conv.best_loglik_any_point)

    # Fit
    fit = []
    for j, k in enumerate(target_keys):
        lo, hi = r46.interval(r46.targets[k])
        row = dict(target=k, data=r46.centre(r46.targets[k]), data_lo=lo, data_hi=hi)
        for s, p in P.items():
            v = p.outs[:, keys.index(k)]
            m, l2, h2 = np.percentile(v, [50, 2.5, 97.5])
            row.update({f'median_{s}': m, f'lo_{s}': l2, f'hi_{s}': h2, f'inside_{s}': bool(lo <= m <= hi), f'mean_ll_{s}': float(np.mean([target_ll(k, x) for x in v]))})
        fit.append(row)
    fit = pd.DataFrame(fit)
    fit.to_csv(here / f'summary_fit{RUN}.csv', index=False)
    L += [f'\n3. Fit: posterior predictive median and 95% interval of each target, against the data\'s 95% interval; mean log-likelihood term',
          fit.to_string(index=False, float_format=lambda v: f'{v:.4g}'),
          f'Best log-likelihood of any point evaluated: {best:.2f} (exp 48\'s point fits: 18.7–18.9). Posterior draws: median {np.median(ll):.2f}, '
          f'5–95% {np.percentile(ll, 5):.2f} to {np.percentile(ll, 95):.2f}; share more than 20 below the best {np.mean(ll < best - 20):.4f}']

    # Deaths rule and mu_f, against the effective prior
    dr = pd.DataFrame({'posterior': [np.median(rule), np.mean(rule > 0.9), np.mean(rule > 0.95), np.median(muf), np.percentile(muf, 2.5)],
                       'effective prior': [np.median(E.rule), np.mean(E.rule > 0.9), np.mean(E.rule > 0.95), np.median(E.mu_f), np.percentile(E.mu_f, 2.5)]},
                      index=['deaths rule margin, median', 'share above 0.9', 'share above 0.95', 'smallest mu_f over the knots, median', 'smallest mu_f, 2.5th percentile'])
    rej = []
    for s, p in P.items():
        pts, ends = p.res.points, [0] + [st['runs'] for st in p.res.stages]
        for g in range(len(ends) - 1):
            sl = slice(ends[g], ends[g + 1])
            inside = pts.inside[sl]
            rs = pts.reasons[sl]
            rej.append(dict(seed=s, stage=g + 1, beta=p.res.stages[g]['beta'], run=int(inside.sum()), deaths_rule=int(sum('deaths rule' in x for x in rs)),
                            other_rejections=int(sum((x != '') and ('deaths rule' not in x) for x in rs))))
    rej = pd.DataFrame(rej)
    rej['deaths_rule_share'] = rej.deaths_rule/rej.run
    rej.to_csv(here / f'summary_rejections{RUN}.csv', index=False)
    reasons = pd.Series(np.concatenate([p.res.points.reasons for p in P.values()])).loc[lambda x: x != ''].value_counts()
    L += [f'\n4. The deaths rule (largest TB death hazard on treatment ÷ sym_dead, over the knots) and mu_f: pooled posterior against the effective prior '
          f'(exp 46\'s prior draws passing the solves, {E.n_ok:,} of {E.n_solved:,})', dr.to_string(float_format=lambda v: f'{v:.3f}'),
          'Rejected proposals by stage (counts among points run)', rej.to_string(index=False, float_format=lambda v: f'{v:.4g}'),
          'Rejection reasons, all points', reasons.to_string()]

    # Parameters against their priors
    par = []
    ez = E.z
    for j, nm in enumerate(names):
        q = np.percentile(theta[nm], [2.5, 50, 97.5])
        zm = np.median(z[:, j])
        zw = np.diff(np.percentile(z[:, j], [2.5, 97.5]))[0]
        ew = np.diff(np.percentile(ez[:, j], [2.5, 97.5]))[0]
        par.append(dict(parameter=nm, median=q[1], lo=q[0], hi=q[2], pct_nominal=100*zm, pct_effective=100*np.mean(ez[:, j] < zm), width_vs_nominal=zw/0.95, width_vs_effective=zw/ew,
                        near_bound=float(np.mean((z[:, j] < 0.02) | (z[:, j] > 0.98))), effective_prior_median=float(np.median(ez[:, j]))))
    par = pd.DataFrame(par)
    par.to_csv(here / f'summary_parameters{RUN}.csv', index=False)
    L += ['\n5. Each parameter: posterior median and 95% interval; the median\'s percentile in the nominal and effective priors; 95% width ÷ the prior\'s (unit cube); '
          'share of draws within 2% of a bound', par.to_string(index=False, float_format=lambda v: f'{v:.4g}')]

    # Exp 37's posterior, for the shared parameters
    e37 = root / 'experiments' / '37_notif2019_coverage_bound'
    th37, w37 = [], []
    for fn in ['real.obj', 'real_seed2.obj']:
        r = sc.load(e37 / fn)
        keep = r.weights > 0
        th37.append(r.theta[keep]); w37.append(0.5*r.weights[keep]/r.weights[keep].sum())
    th37, w37 = np.vstack(th37), np.concatenate(w37)
    shared = [k for k in names if k in r46.cb.names]
    c37 = pd.DataFrame([dict(parameter=k, exp37=wquantile(th37[:, r46.cb.names.index(k)], w37, 0.5), exp49=np.median(theta[k])) for k in shared])
    c37.to_csv(here / f'summary_exp37{RUN}.csv', index=False)
    L += ['\n6. Medians against exp 37\'s posterior (both IMIS seeds)', c37.to_string(index=False, float_format=lambda v: f'{v:.4g}')]

    # Outputs that aren't targets
    from tbode4 import private
    tau = 1 - r48.x_u*theta['f']
    p_pre = tau/0.45*np.array([private.p_t(np.array([2010.0]), u, a, b)[0] for u, a, b in zip(theta['u_pre'], theta['r2019'], theta['r2024'])])
    out = {k: outs[:, keys.index(k)] for k in output_keys}
    out.update(tau=tau, P_2010=p_pre)
    ot = pd.DataFrame([dict(output=k, median=np.median(v), lo=np.percentile(v, 2.5), hi=np.percentile(v, 97.5)) for k, v in out.items()])
    ot.to_csv(here / f'summary_outputs{RUN}.csv', index=False)
    L += ['\n7. Outputs that aren\'t targets: median and 95% interval (prev_pt: previously treated share of prevalent TB, 15+, 2020; odds_ratio: its odds ÷ those of the '
          'notifications share; back_share_2020: returns after unnotified treatment ÷ incidence; P_2010: unnotified true-TB courses per notification)',
          ot.to_string(index=False, float_format=lambda v: f'{v:.4g}'), f'\nPosterior draws rerun at four substeps: {int(sum(p.reruns.sum() for p in P.values()))}']
    text = '\n'.join(L)
    sc.savetext(here / f'summary{RUN}.out', text)
    print(text)

    # Figures (from the saved runs and summary_*.csv)
    sc.save(here / f'summary_figdata{RUN}.obj', sc.objdict(z=z, theta=theta, outs=outs, out_keys=keys, rule=rule, mu_f=muf, seeds=seeds, n_per_seed=[len(p.z) for p in P.values()],
                                                     eff_z=E.z, eff_rule=E.rule, eff_mu_f=E.mu_f, names=names))
    fig_parameters()

    fig_targets()

    fig, axs = plt.subplots(1, 2, figsize=(11, 4))
    axs[0].hist(E.rule, bins=np.linspace(0, 1, 41), density=True, color='0.8', label='effective prior')
    axs[0].hist(rule, bins=np.linspace(0, 1, 41), density=True, histtype='step', lw=1.5, label='posterior')
    axs[0].set_xlabel('Largest TB death hazard on treatment ÷ sym_dead (limit 1)')
    axs[1].hist(E.mu_f, bins=40, density=True, color='0.8', label='effective prior')
    axs[1].hist(muf, bins=40, density=True, histtype='step', lw=1.5, label='posterior')
    axs[1].set_xlabel('Smallest μ_f over the knots (per year; limit 0)')
    for ax in axs:
        ax.legend(fontsize=8)
        ax.set_yticks([])
    fig.suptitle('Exp 49: the deaths rule and μ_f ≥ 0, posterior against the effective prior')
    fig.tight_layout()
    fig.savefig(here / f'fig_deaths_rule{RUN}.png', dpi=120)
    plt.close(fig)


log_scale = [k for k in names if k in r46.cb.priors and r46.cb.priors[k][2]] # Log-uniform priors: beta, inf_cle, inf_asy


target_titles = dict( # Plain titles for fig_targets(), with each target's years (exp 46's run_targets(); treatment targets over courses started 2019–2023)
    prevalence='Prevalence, 15+, 2020',
    prop_asymptomatic='Asymptomatic share of prevalent TB, 15+, 2020',
    prev_to_inc='Prevalence 15+ 2020 ÷ incidence 2020 (years)',
    mort_to_inc='TB deaths 2024 ÷ incidence 2024',
    prev_to_notif='Prevalence 15+ 2020 ÷ notifications 2019 (years)',
    inc_ratio='Incidence ratio, 2024 ÷ 2015',
    mort_ratio='TB deaths ratio, 2024 ÷ 2015',
    prev_2040_ratio='Prevalence ratio, 15+, 2040 ÷ 2020',
    ProgressionY1='Share of a latent cohort progressing within 1 year',
    ProgressionRatio='Progression within 1 year ÷ within 10 years',
    notif_ratio='Notifications ratio, 2024 ÷ 2015',
    recorded_failure='Recorded treatment failure, share of courses',
    relapse_12='Relapse within 12 months of cure, share of cures',
    eta='Hidden failure: true failures among recorded successes',
    notif_pt='Previously treated share of notifications, 2019')


def fig_targets():
    """ Each target's posterior predictive distribution (both seeds) against the data's 95% interval, from summary_figdata.obj """
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    D = sc.load(here / f'summary_figdata{RUN}.obj')
    edges = np.cumsum([0] + D.n_per_seed)
    fig, axs = plt.subplots(3, 5, figsize=(19, 10.5))
    for k, ax in zip(target_keys, axs.flat):
        lo, hi = r46.interval(r46.targets[k])
        ax.axvspan(lo, hi, color='0.85', label='data 95% interval')
        ax.axvline(r46.centre(r46.targets[k]), color='0.4', lw=1, label='data centre')
        for i, s in enumerate(D.seeds):
            ax.hist(D.outs[edges[i]:edges[i+1], D.out_keys.index(k)], bins=30, histtype='step', lw=1.5, density=True, color=f'C{i}', label=f'seed {s}')
        ax.set_title(f'{target_titles[k]}\n({k})', fontsize=9)
        ax.set_yticks([])
        ax.tick_params(labelsize=8)
    axs.flat[0].legend(fontsize=7)
    fig.suptitle('Exp 49: each target\'s posterior predictive distribution (both seeds) against the data\'s 95% interval\n'
                 '(treatment targets: courses started in 2019–2023; ratios of a year\'s flow to another\'s, or of a stock on 1 January to a year\'s flow)')
    fig.tight_layout()
    fig.savefig(here / f'fig_targets{RUN}.png', dpi=120)
    plt.close(fig)


def natural(k, u):
    """ Unit-cube values of parameter k → its own scale, a whole column at once (the same maps as Space(2).from_unit()) """
    from scipy import stats
    if k == 'u_pre':
        return stats.beta(*r48.u_pre_prior).ppf(u)
    if k in r46.cb.priors:
        lo, hi, log = r46.cb.priors[k]
        return np.exp(np.log(lo) + u*(np.log(hi) - np.log(lo))) if log else lo + u*(hi - lo)
    kind, a, b = r46.tx_prior[k]
    if kind == 'uniform':
        return a + u*(b - a)
    if kind == 'beta':
        return stats.beta(a, b).ppf(u)
    return stats.truncnorm(-a/b, np.inf, loc=a, scale=b).ppf(u)


param_titles = dict( # Plain titles for fig_parameters() (exp 37's calib.py; v14's treatment parameters, exps 46–48). Rates are per year
    beta='Transmission rate',
    trans_asymp='Infectiousness, asymptomatic ÷ symptomatic',
    pi='Reinfection risk ÷ first infection (π)',
    inf_cle='Clearance of recent infection (rate)',
    inf_non='Recent infection → non-infectious TB (rate)',
    inf_asy='Recent infection → asymptomatic TB (rate)',
    k_latent='Recent → remote latent infection (rate)',
    phi='Remote ÷ recent progression (φ)',
    non_rec='Non-infectious TB → recovery (rate)',
    non_asy='Non-infectious → asymptomatic TB (rate)',
    asy_non='Asymptomatic → non-infectious TB (rate)',
    asy_sym='Asymptomatic → symptomatic TB (rate)',
    sym_asy='Symptomatic → asymptomatic TB (rate)',
    sym_dead_1995='TB death rate, symptomatic, 1995',
    sym_dead_frac='Fall in TB death rate by 2024\n(share of the way from 1995 to 0.05)',
    tx_covg_2024='Notified coverage, 2024\n(share starting treatment within a year)',
    tx_covg_2010_frac='Coverage 2010 ÷ coverage 2024',
    alpha='Adherence (α): cure-track share\n= α × 0.95 trial efficacy',
    sigma='Fail-track completers: share\nrelapsing after apparent cure (σ)',
    kappa='Failures at the end of a course:\nshare recorded as successes (κ)',
    psi='Partial cure after loss to\nfollow-up: curve steepness (ψ)',
    half_life='Relapse half-life (months)',
    omega='Reinfection risk after cure, between\nπ (0) and first infection (1) (ω)',
    u_mu='Cure-track TB death on treatment\n÷ TB death rate 2024 (u_μ)',
    f='Share of clinical diagnoses\nthat aren\'t TB (f)',
    u_pre='Unnotified share of private\ncourses before 2015 (u_pre)',
    r2019='Unnotified share, 2019 ÷ before 2015',
    r2024='Unnotified share, 2024 ÷ 2019',
    zeta='Extra return to TB after\nunnotified treatment (ζ)')


def fig_parameters(n_prior=20000, seed=49):
    """ Each parameter's posterior (both seeds) against its nominal and effective priors, on the parameter's own scale, from summary_figdata.obj.
    The nominal prior is a sample of the unit cube mapped through Space(2); the effective prior is exp 46's accepted draws mapped the same way """
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    D = sc.load(here / f'summary_figdata{RUN}.obj')
    to_x = lambda Z: {k: natural(k, np.asarray(Z)[:, j]) for j, k in enumerate(names)}
    fn = here / 'summary_prior_sample.obj' # The nominal prior's sample, saved so the figure redraws quickly
    if fn.exists():
        nominal = sc.load(fn)
    else:
        nominal = to_x(np.random.default_rng(seed).random((n_prior, d)))
        sc.save(fn, nominal)
    eff = to_x(D.eff_z)
    edges = np.cumsum([0] + D.n_per_seed)
    nc = 6
    fig, axs = plt.subplots(int(np.ceil(d/nc)), nc, figsize=(19, 16))
    for j, (nm, ax) in enumerate(zip(names, axs.flat)):
        lo, hi = np.percentile(nominal[nm], [0.05, 99.95])
        log = nm in log_scale
        bins = np.geomspace(lo, hi, 26) if log else np.linspace(lo, hi, 26)
        # Density per unit of the parameter, or of its log on a log axis (so a log-uniform prior is flat)
        dens = lambda v: np.histogram(np.log(v) if log else v, bins=np.log(bins) if log else bins, density=True)[0]
        ax.stairs(dens(eff[nm]), bins, fill=True, color='0.8', label='effective prior')
        ax.stairs(dens(nominal[nm]), bins, color='0.3', ls='--', lw=1, label='nominal prior')
        for i, s in enumerate(D.seeds):
            ax.stairs(dens(D.theta[nm][edges[i]:edges[i+1]]), bins, lw=1.5, color=f'C{i}', label=f'seed {s}')
        if log:
            ax.set_xscale('log')
        ax.set_title(f'{param_titles[nm]}\n({nm}: median {np.median(D.theta[nm]):.3g}' + (', log axis)' if log else ')'), fontsize=8)
        ax.set_yticks([])
        ax.tick_params(labelsize=8)
    for ax in list(axs.flat)[d:]:
        ax.axis('off')
    axs.flat[0].legend(fontsize=7)
    fig.suptitle('Exp 49: each parameter\'s posterior (both seeds) against its nominal and effective priors, on the parameter\'s own scale\n(second line: code name and pooled posterior median; rates per year; on log axes, density per unit of the log, so a log-uniform prior is flat)')
    fig.tight_layout()
    fig.savefig(here / f'fig_parameters{RUN}.png', dpi=120)
    plt.close(fig)



#%% Trajectories against the data over time

def notification_data():
    """ WHO's notifications for India per 100,000, from WHO's files in ../data (laptop only; cached in data_notifications.csv): every form, new and
    relapse (c_newinc); pulmonary new and relapse (exp 37's Prev_to_Notif series); and that plus other previously treated cases scaled to pulmonary,
    ret_nrel × (1 − the relapses' extrapulmonary share), the count v14's Prev_to_Notif and Notif_Ratio use (exp 46). The extrapulmonary share isn't
    reported before 2016, so ret_nrel is unscaled there, as Notif_Ratio's 2015 value is """
    import pandas as pd
    fn = here / 'data_notifications.csv'
    if fn.exists():
        return pd.read_csv(fn, index_col='year')
    datadir = r46.root.parent / 'data'
    b = pd.read_csv(datadir / 'TB_burden_countries_2026-03-26.csv')
    b = b[b.iso3 == 'IND'].set_index('year')
    n = pd.read_csv(datadir / 'TB_notifications_2026-03-26.csv', low_memory=False)
    n = n[n.iso3 == 'IND'].set_index('year')
    pop = b.e_pop_num/1e5
    pulm = n[['new_labconf', 'new_clindx', 'ret_rel_labconf', 'ret_rel_clindx']].sum(axis=1, min_count=4)
    ep = (n.ret_rel_ep/n[['ret_rel_labconf', 'ret_rel_clindx', 'ret_rel_ep']].sum(axis=1)).fillna(0)
    df = pd.DataFrame(dict(notifications_all=n.c_newinc/pop, notifications_pulm=pulm/pop, notifications_pulm_ret=(pulm + n.ret_nrel*(1 - ep))/pop)).loc[2000:2024]
    df.index.name = 'year'
    df.to_csv(fn)
    return df


def yearly_series(sr, years=range(1950, 2041)):
    """ One run's series by calendar year, per 100,000: stocks on 1 January, a year's flow as the rate over its steps × 1 year (exp 37), reported
    notifications = (1 + od(t)) × notified starts (run_targets()) """
    year, dt = sr.year, sr.dt
    rows = []
    for y in years:
        i = int(np.argmin(np.abs(year - y)))
        inside = (year >= y - 1e-9) & (year < y + 1 - 1e-9)
        total = lambda x: float(x[inside].sum()/(inside.sum()*dt))
        rows.append(dict(year=y, prev_15=1e5*sr.prev_15[i], prevalence=1e5*sr.prevalence[i], incidence=1e5*total(sr.first), notifications=1e5*total((1 + sr.od)*sr.tx_start),
                         notified_starts=1e5*total(sr.tx_start), mortality=1e5*total(sr.deaths), alive=float(sr.alive[i])))
    return rows


def trajectories(n=100, seed=49):
    """ Yearly trajectories at n draws from each seed's posterior (the same draws as outcomes()), saved to trajectories{RUN}.csv, then the figures """
    import pandas as pd
    rng = np.random.default_rng(seed)
    jobs = []
    for s in [1, 2]:
        r = sc.load(here / f'smc_seed{s}{RUN}.obj')
        for i in rng.choice(len(r.z), n, replace=False):
            jobs.append(((s, int(i)), space.from_unit(r.z[i]), dict(keep=True)))
    res = r46.run_jobs(jobs, n=4, log_every=25)
    rows = []
    for q in res:
        if q.status == 'ok':
            rows += [dict(seed=q.i[0], draw=q.i[1], **row) for row in yearly_series(q.series)]
    df = pd.DataFrame(rows)
    df.to_csv(here / f'trajectories{RUN}.csv', index=False)
    print(f'{df.groupby(["seed", "draw"]).ngroups} of {len(jobs)} draws ok')
    fig_trajectories()
    return df


def fig_trajectories():
    """ Posterior trajectories (median and 95%) against the data, as exp 37's figure with WHO's bounds: the whole run, and 2005–2041 """
    import pandas as pd
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    tr = pd.read_csv(here / f'trajectories{RUN}.csv')
    e37 = r46.e37
    d = pd.read_csv(e37 / 'data.csv', index_col='year').loc[2000:2024] # The targets use only 2015, 2019, 2020 and 2024; the rest is shown as data
    wb = pd.read_csv(e37 / 'who_bounds.csv', index_col='year').loc[2000:2024]
    nd = notification_data()
    p_pulm = float((d.pulmonary_scaled_incidence_hivneg/d.incidence_hivneg).dropna().iloc[0])
    prev15 = 310.296 # The survey's 15+ prevalence, 2020
    iv = lambda k: (r46.centre(r46.targets[k]), *r46.interval(r46.targets[k]))
    m, lo, hi = iv('prevalence')
    r40 = iv('prev_2040_ratio')
    pn = iv('prev_to_notif')
    nr = iv('notif_ratio')
    n15 = nd.notifications_pulm_ret[2015]
    bars = {'prev_15': [(2020, prev15, lo*1e5, hi*1e5, 'Prevalence, 95%', 's'),
                        (2040, r40[0]*prev15, r40[1]*prev15, r40[2]*prev15, 'Prevalence 2040 ÷ 2020 (an anchor, not data), 95%, × 2020\'s survey value', 'D')],
            'notifications': [(2019, prev15/pn[0], prev15/pn[2], prev15/pn[1], 'Prev_to_Notif, 95%: survey prevalence ÷ the ratio (2019)', 's'),
                              (2024.4, nr[0]*n15, nr[1]*n15, nr[2]*n15, 'Notif_Ratio 2024 ÷ 2015, 95%: × 2015\'s notifications', 'D')]}
    panels = {'prev_15': 'Prevalence 15+ (1 Jan)', 'prevalence': 'Prevalence, all ages (1 Jan)', 'incidence': 'Incidence', 'notifications': 'Reported notifications',
              'mortality': 'TB mortality', 'alive': 'Population ÷ 1950'}
    who_series = dict(incidence=[(d.incidence_all, 'incidence_all', '0.5', 'none', 'Data, every form and HIV status: WHO estimate, 95% bounds'),
                                 (d.pulmonary_scaled_incidence_hivneg, 'incidence_hivneg_pulm', 'k', 'k', 'Data: pulmonary-scaled, HIV-negative (Inc_Ratio, Mort_to_Inc): WHO estimate, 95% bounds')],
                      mortality=[(d.mortality_all, 'mortality_all', '0.5', 'none', 'Data, every form and HIV status: WHO estimate, 95% bounds'),
                                 (d.pulmonary_scaled_mortality_hivneg, 'mortality_hivneg_pulm', 'k', 'k', 'Data: pulmonary-scaled, HIV-negative (Mort_to_Inc, Mort_Ratio): WHO estimate, 95% bounds')])
    for xlim, name in [(None, ''), ((1995, 2041), '_zoom')]:
        t = tr if xlim is None else tr[(tr.year >= xlim[0]) & (tr.year <= xlim[1])]
        fig, axes = plt.subplots(2, 3, figsize=(18, 10.5))
        for ax, (key, title) in zip(axes.flat, panels.items()):
            g = t.groupby('year')[key]
            q1, md, q2 = g.quantile(0.025), g.median(), g.quantile(0.975)
            ax.fill_between(q1.index, q1, q2, color='#3b6ea8', alpha=0.25, lw=0, label='Posterior 95%')
            ax.plot(md.index, md, color='#1f4e8c', lw=1.5, label='Posterior median')
            if key == 'prev_15':
                ax.plot([2020], [prev15], 'o', color='k', ms=4, label='Data: national survey, 15+ (Prevalence)')
            if key in who_series:
                for j, (y, col, c, mfc, lab) in enumerate(who_series[key]):
                    y = y.dropna()
                    ax.errorbar(y.index + (-0.15 if j == 0 else 0.15), y.values, yerr=[y.values - wb[f'{col}_lo'][y.index].values, wb[f'{col}_hi'][y.index].values - y.values],
                                fmt='o', color=c, mfc=mfc, ms=4, capsize=2, lw=0.9, label=lab)
            if key == 'incidence':
                v = p_pulm*d.incidence_all[2020]
                ax.errorbar([2020.45], [v], yerr=[[v - wb.incidence_all_pulm_lo[2020]], [wb.incidence_all_pulm_hi[2020] - v]], fmt='o', color='#7b3294', ms=5, capsize=2, lw=0.9,
                            label='Data: pulmonary-scaled, HIV included (Prev_to_Inc), 2020: WHO 95% bounds')
            if key == 'notifications':
                ax.plot(nd.index, nd.notifications_all, 'o', mfc='none', color='0.5', ms=4, label='Data: every form, new and relapse')
                ax.plot(nd.index, nd.notifications_pulm, 'o', mfc='none', color='k', ms=4, label='Data: pulmonary, new and relapse (exp 37\'s Prev_to_Notif)')
                ax.plot(nd.index, nd.notifications_pulm_ret, 'o', color='k', ms=4, label='Data: pulmonary, with other previously treated (Prev_to_Notif, Notif_Ratio)')
            for x, y, blo, bhi, lab, mk in bars.get(key, []):
                ax.errorbar([x], [y], yerr=[[y - blo], [bhi - y]], fmt=mk, color='#c0392b', mfc='none', ms=7, mew=1.3, capsize=4, lw=1.3, label=lab)
            ax.set_title(title + ('' if key == 'alive' else ' per 100,000'), fontsize=10)
            ax.set_xlabel('Year')
            ax.set_ylim(bottom=0)
            if xlim is not None:
                ax.set_xlim(*xlim)
            if key != 'alive':
                ax.legend(fontsize=7, frameon=False, loc='upper left', bbox_to_anchor=(0, -0.13), ncol=1)
        nd_ = t.groupby(['seed', 'draw']).ngroups
        fig.suptitle(f'Exp 49: trajectories of {nd_} posterior draws (both seeds) by calendar year{"" if xlim is None else f", {xlim[0]}–{xlim[1]}"}\n'
                     'Incidence and mortality: WHO\'s 95% uncertainty bounds on every year. Red: the targets\' 95% intervals on one data point; for a ratio, '
                     'the interval it implies with its other term at the data value', fontsize=10)
        fig.tight_layout()
        fig.savefig(here / f'fig_trajectories{RUN}{name}.png', dpi=120)
        plt.close(fig)

if __name__ == '__main__':
    cmd = sys.argv[1]
    if cmd == 'check':
        check()
    elif cmd == 'checks':
        checks()
    elif cmd == 'summary':
        summary()
    elif cmd == 'fig_parameters':
        fig_parameters()
    elif cmd == 'fig_targets':
        fig_targets()
    elif cmd == 'test_staged':
        sys.exit(0 if test_staged() else 1)
    elif cmd == 'outcomes':
        outcomes()
    elif cmd == 'fig_outcomes':
        fig_outcomes()
    elif cmd == 'trajectories':
        trajectories()
    elif cmd == 'fig_trajectories':
        fig_trajectories()
    elif cmd == 'smc':
        run_smc(int(sys.argv[2]), max_runs=int(sys.argv[3]) if len(sys.argv) > 3 else None, samples=int(os.environ.get('EXP49_SAMPLES', 1000)),
                moved=float(os.environ.get('EXP49_MOVED', 0.999)), max_moves=int(os.environ.get('EXP49_MAX_MOVES', 50)))
    else:
        raise ValueError(cmd)
