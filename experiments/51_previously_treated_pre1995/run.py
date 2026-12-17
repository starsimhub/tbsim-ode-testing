"""
Experiment 51: the previously treated share and treatment before 1995 (README). Four arms of exp 50's model with deaths on unnotified treatment, the
previously treated target broadened and six priors widened, each calibrated with Starsim's SMC through exp 49's smc_staged(). From the repo root:

    PYTHONPATH=v4 v4/.venv/bin/python experiments/51_previously_treated_pre1995/run.py stage0              # laptop: stage 0's checks 2–4
    PYTHONPATH=v4 v4/.venv/bin/python experiments/51_previously_treated_pre1995/run.py coverage ARM [n]    # laptop: stage 1, n prior draws (default 2000)
    PYTHONPATH=v4 v4/.venv/bin/python experiments/51_previously_treated_pre1995/run.py smc ARM SEED [max_runs]   # Coiled (coiled/README.md)

EXP51_ARM must match the arm for `smc` (the pool forks with it set); EXP51_NCPUS sets the worker count (default 4); EXP51_SAMPLES the SMC sample size
(default 1000; smaller only to test the plumbing). EXP51_STORE (a folder, or az://<container>/<prefix> on Coiled) mirrors a run's checkpoints there and
fills its local checkpoint folder from there before it starts (exp 50's coiled/README.md). Workers are replaced after every draw, and a guard stops the
job below 30% free memory (CLAUDE.md, Environment).
"""
import os
os.environ.setdefault('NUMBA_NUM_THREADS', '1')
import sys
import hashlib
import resource
import importlib.util
import multiprocessing as mp
import numpy as np
import sciris as sc
import starsim as ss
from scipy import stats

here = sc.thispath(__file__)
root = here.parents[1]
sys.path.insert(0, str(root / 'v4'))
import tbode4 # noqa: E402

e50 = root / 'experiments' / '50_private_treatment'
ncpus = int(os.environ.get('EXP51_NCPUS', 4))


def load_module(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    sys.modules[name] = mod
    spec.loader.exec_module(mod)
    return mod


r50 = load_module('run50', e50 / 'run.py')
r49, r48, r46 = r50.r49, r50.r48, r50.r46
arms = [0, 1, 2, 3]
best50 = e50 / 'smc_arm1_seed1.obj' # Stage 0's common point: exp 50's arm 1 (deaths on unnotified treatment), its highest log-likelihood


#%% Parameters (README, "Common to every arm" and "Arms")

widened = sc.objdict( # (low, high) on the natural scale, uniform; README's table (user, 2026-12-17)
    pi=(0.1, 1.0), sym_dead_1995=(0.1, 1.0), zeta=(0.2, 1.0), r2019=(0.1, 0.7), half_life=(2.5, 10.0))
beta_prior = (2.0, 60.0) # Log-uniform (CONVENTIONS.md 8)
u_pre_wide = (2.0, 2.0, 0.7) # u_pre ~ 0.7 × Beta(2, 2) (exp 50's arm 3)
arm_pars = {1: ('r', 0.0, 2.0), 2: ('q', 0.5, 1.0), 3: ('rho94', 0.0, 0.5)} # Each arm's added parameter, uniform (low, high)


class Space:
    """ An arm's parameters on the unit cube: exp 49's 29 (exp 48's Space(2)) with the widened priors, deaths on unnotified treatment, and the arm's
    added parameter """

    def __init__(self, arm):
        self.arm = arm
        self.base = r48.Space(2)
        self.names = list(self.base.names) + ([arm_pars[arm][0]] if arm in arm_pars else [])

    def from_unit(self, z):
        z = np.asarray(z, dtype=float)
        u = dict(zip(self.names, z))
        x = self.base.from_unit(z[:len(self.base.names)])
        x['beta'] = float(np.exp(np.log(beta_prior[0]) + u['beta']*(np.log(beta_prior[1]) - np.log(beta_prior[0]))))
        for k, (lo, hi) in widened.items():
            x[k] = float(lo + u[k]*(hi - lo))
        a, b, top = u_pre_wide
        x['u_pre'] = float(top*stats.beta(a, b).ppf(u['u_pre']))
        x['unn_death'] = True
        if self.arm in arm_pars:
            k, lo, hi = arm_pars[self.arm]
            x[k] = float(lo + u[k]*(hi - lo))
        return x


#%% Targets: exp 50's 17, the previously treated share broadened (README)

targets = sc.objdict({k: dict(v) for k, v in r50.targets.items()})
targets.notif_pt = dict(kind='beta', a=15.5, b=59.5) # WHO's 15.5% and the survey's 26.5% (median 0.204, 95% 0.124–0.305)
target_keys = list(targets)
keys = target_keys + r49.output_keys + ['notif_pt_model', 'reported_per_start_2019']
knots = list(r46.knots)


def adjust(t, x):
    """ The previously treated share as compared with the target (README, Arms): arm 1 counts over-detected notifications, a share g = r × pt of them
    previously treated, (PT + g (N_rep − N)) ÷ N_rep; arm 2 records a share q of previous treatment. Keeps the model's own share as notif_pt_model """
    t = dict(t)
    pt = t.get('notif_pt', np.nan)
    t['notif_pt_model'] = pt
    if 'r' in x:
        rps = t['reported_per_start_2019'] # N_rep ÷ N
        t['notif_pt'] = (pt + x['r']*pt*(rps - 1))/rps
    if 'q' in x:
        t['notif_pt'] = x['q']*pt
    return t


def loglik(t):
    return r46.loglik(t, targets)


#%% One point (a pool task)

ARM = int(os.environ.get('EXP51_ARM', 0))
space = Space(ARM)


def score(z):
    """ One SMC point: the whole draw's log-likelihood on exp 51's targets, and what to keep with it (exp 50's score()) """
    x = space.from_unit(z)
    r = r46.draw(x)
    sol = r.get('solves', None)
    t = adjust(r.targets, x) if r.status == 'ok' else {}
    kept = dict(values=np.array([float(t.get(k, np.nan)) for k in keys]), status=r.status, reasons=r.reasons, error=r.error[:200],
                rule=np.array([sol.rule.get(y, np.nan) for y in knots]) if sol else np.full(len(knots), np.nan),
                mu_f=np.array([sol.mu_f.get(y, np.nan) for y in knots]) if sol else np.full(len(knots), np.nan),
                reruns=int(r.get('reruns', 0)), foi_h=float(r.foi_h), secs=float(r.secs + r.get('secs_first', 0.0)),
                maxrss_mb=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/(1024**2 if sys.platform == 'darwin' else 1024))
    ll = loglik(t) if r.status == 'ok' and np.isfinite(r.loglik) else -np.inf
    return ll, kept


#%% Stage 0: checks 2–4 (laptop; check 1 is v4/tests/test_treat_v14.py)

def best_point():
    """ Exp 50's arm 1 best point (the highest log-likelihood its seed 1 evaluated), with its saved targets """
    r = sc.load(best50)
    P = r.points
    i = int(np.nanargmax(np.where(np.isfinite(P.loglik), P.loglik, -np.inf)))
    return r50.Space(1).from_unit(P.z[i]), dict(zip(r.out_keys, P.outs[i])), r


def counted_share(q, x):
    """ Arm 1's adjusted share from the kept series: previously treated true starts, true starts and reported notifications over 2019, as counts """
    s = q.series
    inside = (s.year >= 2019 - 1e-9) & (s.year < 2020 - 1e-9)
    PT, N = float((s.tx_start_pt*s.alive)[inside].sum()), float((s.tx_start*s.alive)[inside].sum())
    Nrep = float(((1 + s.od)*s.tx_start*s.alive)[inside].sum())
    return (PT + x['r']*(PT/N)*(Nrep - N))/Nrep


def stage0():
    tbode4.save_versions(here, 'v4')
    x0, saved, r = best_point()
    rng = np.random.default_rng(51)
    others = [r50.Space(1).from_unit(r.z[i]) for i in rng.choice(len(r.z), 2, replace=False)] # Two of exp 50's arm 1 posterior draws
    x0 = dict(x0, unn_death=True)
    jobs = [(('best', 0), x0, dict(keep=True)), (('best', 1), dict(x0, r=1.0), dict(keep=True)), (('best', '1_r0.5'), dict(x0, r=0.5), dict(keep=True)),
            (('best', 2), dict(x0, q=1.0), dict()), (('best', 3), dict(x0, rho94=0.0), dict()), (('best', '3_rho0.25'), dict(x0, rho94=0.25), dict(keep=True))]
    for k, x in enumerate([x0] + others):
        xa = dict(x, unn_death=True, rho94=0.25)
        jobs += [(('halving', k, 'base'), xa, dict()), (('halving', k, 'monthly'), xa, dict(h=1/12))]
    jobs = [(str(i), x, kw) for i, x, kw in jobs]
    res = {eval(q.i): q for q in r46.run_jobs(jobs, n=4, log_every=10)}
    sc.save(here / 'stage0.obj', res)
    bad = {k: (q.status, q.reasons, q.error[:300]) for k, q in res.items() if q.status != 'ok'}
    if bad:
        print('Not ok:', bad)
    T = {k: adjust(q.targets, q.x) for k, q in res.items() if q.status == 'ok'}
    L = ['Stage 0 (README): checks 2–4', '', '2. Each arm at exp 50\'s arm 1 best point (seed 1\'s highest log-likelihood)']
    d0 = {k: abs(T[('best', 0)][k]/saved[k] - 1) for k in r50.keys if saved.get(k) and np.isfinite(saved[k])}
    L.append(f'  arm 0 against exp 50\'s saved values: largest relative difference {max(d0.values()):.1e} over {len(d0)} targets and outputs')
    for lab, key in [('arm 1 at r = 1', ('best', 1)), ('arm 2 at q = 1', ('best', 2)), ('arm 3 at rho94 = 0', ('best', 3))]:
        d = max(abs(T[key][k] - T[('best', 0)][k])/max(abs(T[('best', 0)][k]), 1e-300) for k in keys if np.isfinite(T[('best', 0)].get(k, np.nan)))
        L.append(f'  {lab}: largest relative difference from arm 0 over {len(keys)} targets and outputs {d:.1e}')
    L.append(f'  {"target":<20} {"data":>8} {"arm 0":>8} {"arm 1 r=.5":>10} {"arm 3 rho=.25":>13}')
    for k in target_keys + ['notif_pt_model', 'prev_pt', 'prevalence_15plus_1995']:
        c = r46.centre(targets[k]) if k in targets else np.nan
        L.append(f'  {k:<20} {c:>8.4f} {T[("best", 0)][k]:>8.4f} {T[("best", "1_r0.5")][k]:>10.4f} {T[("best", "3_rho0.25")][k]:>13.4f}')
    L.append(f'  {"log-likelihood (17)":<20} {"":>8} {loglik(T[("best", 0)]):>8.3f} {loglik(T[("best", "1_r0.5")]):>10.3f} {loglik(T[("best", "3_rho0.25")]):>13.3f}')
    L += ['', '3. Arm 1\'s adjusted share against counts from the series (2019)']
    for key in [('best', 1), ('best', '1_r0.5')]:
        q = res[key]
        L.append(f'  r = {q.x["r"]}: from targets {T[key]["notif_pt"]:.8f}, from counts {counted_share(q, q.x):.8f} (model\'s own share {T[key]["notif_pt_model"]:.6f}, '
                 f'reported per true start {T[key]["reported_per_start_2019"]:.4f})')
    L += ['', f'   Arm 3 at rho94 = 0.25 against arm 0: prevalence 15+ in 1995 {T[("best", "3_rho0.25")]["prevalence_15plus_1995"]:.5f} against arm 0\'s {T[("best", 0)]["prevalence_15plus_1995"]:.5f}']
    L += ['', '4. Step halving for arm 3 (rho94 = 0.25): monthly against 2-month steps, largest relative difference over the 17 targets (standard 0.1%)']
    worst = 0.0
    parts = []
    for k in range(3):
        b, m = res[('halving', k, 'base')], res[('halving', k, 'monthly')]
        if b.status != 'ok' or m.status != 'ok':
            parts.append(f'point {k}: {b.status}/{m.status} {b.reasons} {m.reasons}')
            continue
        d = {t: m.targets[t]/b.targets[t] - 1 for t in target_keys if b.targets.get(t)}
        t = max(d, key=lambda v: abs(d[v]))
        worst = max(worst, abs(d[t]))
        parts.append(f'point {k}: {100*d[t]:+.3f}% ({t})')
    L.append('  ' + '; '.join(parts))
    L.append(f'  largest: {100*worst:.3f}%')
    text = '\n'.join(L)
    sc.savetext(here / 'stage0.out', text)
    print(text)


#%% Stage 1: coverage check (laptop)

def coverage(arm, n=2000, seed=50):
    """ n prior draws of an arm (README, stage 1): each target's data interval against the prior predictive spread, and draws meeting every target """
    import pandas as pd
    sp = Space(arm)
    rng = np.random.default_rng(51000 + seed + arm)
    Z = rng.random((n, len(sp.names)))
    jobs = [((arm, i), sp.from_unit(Z[i]), dict()) for i in range(n)]
    tbode4.save_versions(here, 'v4')
    res = r46.run_jobs(jobs, n=ncpus, log_every=250)
    rows = []
    for q in res:
        row = dict(i=q.i[1], status=q.status, reasons=q.reasons, loglik=loglik(adjust(q.targets, q.x)) if q.status == 'ok' else -np.inf, secs=q.secs)
        row.update({k: adjust(q.targets, q.x).get(k, np.nan) if q.status == 'ok' else np.nan for k in keys})
        rows.append(row)
    df = pd.DataFrame(rows)
    df.to_csv(here / f'coverage_arm{arm}.csv', index=False)
    sc.save(here / f'coverage_arm{arm}.obj', sc.objdict(z=Z, df=df, names=sp.names))
    ok = df[df.status == 'ok']
    L = [f'Coverage check, arm {arm}: {n} prior draws; by status {df.status.value_counts().to_dict()}',
         f'  {"target":<20} {"data 95%":>17}  {"prior predictive 2.5–97.5%":>27}  {"share inside":>12}  inside the spread']
    inside_all = np.ones(len(ok), dtype=bool)
    fails = []
    for k in target_keys:
        lo, hi = r46.interval(targets[k])
        hi = min(hi, targets[k].get('max', np.inf))
        v = ok[k].to_numpy(dtype=float)
        ins = (v >= lo) & (v <= hi)
        inside_all &= ins
        plo, phi = np.nanquantile(v, [0.025, 0.975])
        covered = plo <= lo and phi >= hi
        partly = phi >= lo and plo <= hi
        if not partly:
            fails.append(k)
        L.append(f'  {k:<20} {lo:>8.4f}–{hi:<8.4f}  {plo:>13.4f}–{phi:<13.4f}  {ins.mean():>11.1%}  {"yes" if covered else ("partly" if partly else "NO")}')
    L.append(f'  draws meeting all {len(target_keys)} targets at once: {int(inside_all.sum())} of {len(ok)} usable (for information; CONVENTIONS.md 8)')
    L.append(f'  {"PASS" if not fails else "FAIL"}' + (f': no draw in the interval of {fails}' if fails else '') + ' (each target\'s own coverage)')
    text = '\n'.join(L)
    sc.savetext(here / f'coverage_arm{arm}.out', text)
    print(text)
    return not fails


#%% Stage 2: SMC (Coiled; exp 50's run_smc())

def tag_of(arm, seed, max_runs=None, samples=1000):
    return f'arm{arm}_seed{seed}' + ('' if max_runs is None and samples == 1000 else '_test')


def run_smc(arm, seed, max_runs=None, samples=1000, moved=0.9999, max_moves=100):
    """ Exp 49's run_smc() for one arm: checkpointed after every stage in checkpoints/<tag>/ and resumed from there; saved to smc_<tag>.obj """
    tag = tag_of(arm, seed, max_runs, samples)
    ckpt = here / 'checkpoints' / tag
    batches = ckpt / 'batches' # Each batch of likelihoods of the stage in progress, so a run stopped mid-stage replays them (coiled/README.md)
    batches.mkdir(parents=True, exist_ok=True)
    store = None
    if os.environ.get('EXP51_STORE'):
        sys.path.insert(0, str(here / 'coiled'))
        from store import Store
        store = Store(os.environ['EXP51_STORE'])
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
    log, counted = r49._log, r49._counted # Exp 49's lists, which its memory guard reports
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
    tbode4.save_versions(here, 'v4')
    ss.compile(verbose=False)
    r46.population_by_age() # Once, in the parent, before forking
    T = sc.timer()
    with mp.get_context('fork').Pool(ncpus, maxtasksperchild=1) as pool: # A fresh worker for every draw
        guard = r49.memory_guard(pool)
        try:
            res = r49.smc_staged(evaluate, logprior, prior, samples=samples, rand_seed=51000 + 1000*arm + seed, verbose=True, max_runs=max_runs, moved=moved,
                                 max_moves=max_moves, ckpt=ckpt, on_checkpoint=on_checkpoint)
        finally:
            guard.set()
    sync_state()
    pts = sum((sc.load(fn) for fn in sorted(ckpt.glob('points_*.obj'))), [])
    res.wall_secs_this_session = T.toc(output=True)
    res.arm, res.seed, res.samples, res.ncpus, res.moved, res.max_moves, res.max_runs = arm, seed, samples, ncpus, moved, max_moves, max_runs
    res.names, res.out_keys, res.knots = list(space.names), list(keys), knots
    res.theta = [space.from_unit(z) for z in np.atleast_2d(res.z)]
    res.versions = tbode4.versions('v4')
    res.host = os.uname().nodename
    ks = [k for _, _, _, k in pts]
    nan = lambda n: np.full(n, np.nan)
    res.points = sc.objdict(
        z=np.array([p[0] for p in pts]), loglik=np.array([p[1] for p in pts]), inside=np.array([p[2] for p in pts]),
        status=np.array([k['status'] if k else 'outside' for k in ks]), reasons=np.array([k['reasons'] if k else '' for k in ks]),
        outs=np.array([k['values'] if k else nan(len(keys)) for k in ks]), rule=np.array([k['rule'] if k else nan(len(knots)) for k in ks]),
        mu_f=np.array([k['mu_f'] if k else nan(len(knots)) for k in ks]), reruns=np.array([k['reruns'] if k else 0 for k in ks]),
        foi_h=np.array([k['foi_h'] if k else np.nan for k in ks]), secs=np.array([k['secs'] if k else np.nan for k in ks]),
        maxrss_mb=np.array([k['maxrss_mb'] if k else np.nan for k in ks]), error=np.array([k['error'] if k else '' for k in ks]))
    res.model_runs = int(res.points.inside.sum())
    assert len(pts) == res.runs, f'{len(pts)} logged points against {res.runs} runs'
    res.batches_replayed, res.batches_computed = cur.replayed, cur.computed
    sc.save(here / f'smc_{tag}.obj', res)
    push(here / f'smc_{tag}.obj', f'results/smc_{tag}.obj')
    P = res.points
    st = {s: int((P.status == s).sum()) for s in np.unique(P.status)}
    print(f'SMC arm {arm} seed {seed}: beta = {res.beta}, {res.runs:,} points ({res.model_runs:,} run; by status {st}; {P.reruns.sum():,} rerun at 4 substeps), '
          f'{len(res.stages)} stages, log evidence {res.log_evidence:.3f}, {res.secs/60:.1f} min on {ncpus} workers (this session {res.wall_secs_this_session/60:.1f} min)', flush=True)
    return res



if __name__ == '__main__':
    cmd = sys.argv[1]
    if cmd == 'stage0':
        stage0()
    elif cmd == 'coverage':
        coverage(int(sys.argv[2]), int(sys.argv[3]) if len(sys.argv) > 3 else 2000)
    elif cmd == 'smc':
        arm = int(sys.argv[2])
        assert arm == ARM, f'Set EXP51_ARM={arm} (the pool forks with the arm set at import)'
        run_smc(arm, int(sys.argv[3]), max_runs=int(sys.argv[4]) if len(sys.argv) > 4 else None, samples=int(os.environ.get('EXP51_SAMPLES', 1000)))
