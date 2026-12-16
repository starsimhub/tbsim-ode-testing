"""
Experiment 50: weaker unnotified private treatment and targets for 2005 (README). Five arms of exp 49's model, each calibrated with Starsim's SMC
through exp 49's smc_staged(). From the repo root:

    PYTHONPATH=v4 v4/.venv/bin/python experiments/50_private_treatment/run.py stage0              # laptop: stage 0's checks
    PYTHONPATH=v4 v4/.venv/bin/python experiments/50_private_treatment/run.py coverage ARM [n]    # zebra: stage 1, n prior draws (default 2000)
    PYTHONPATH=v4 v4/.venv/bin/python experiments/50_private_treatment/run.py smc ARM SEED [max_runs]
    PYTHONPATH=v4 v4/.venv/bin/python experiments/50_private_treatment/run.py queue               # zebra: stage 2's eight runs, two at a time, pausable

EXP50_NCPUS sets the worker count (default 4); EXP50_SAMPLES the SMC sample size (default 1000; smaller only to test the plumbing).
EXP50_STORE (a folder, or az://<container>/<prefix> on Coiled; coiled/store.py) mirrors a run's checkpoints there as they're written, and
fills its local checkpoint folder from there before it starts, so a run moves between machines (coiled/README.md).
Workers are replaced after every draw, and a guard stops the job below 30% free memory (CLAUDE.md, Environment).

The queue checks for a file named PAUSE in this folder before starting each pair of runs, and waits while it exists. Stopping its tmux session stops
everything; rerunning `queue` resumes each unfinished run from its last finished stage and skips finished runs. Events go to queue.log.
"""
import os
os.environ.setdefault('NUMBA_NUM_THREADS', '1')
import sys
import time
import hashlib
import resource
import subprocess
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

e49 = root / 'experiments' / '49_smc_v14'
ncpus = int(os.environ.get('EXP50_NCPUS', 4))


def load_module(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    sys.modules[name] = mod
    spec.loader.exec_module(mod)
    return mod


r49 = load_module('run49', e49 / 'run.py')
r48, r46 = r49.r48, r49.r46
arms = [0, 1, 2, 3, 4]
beta_prior = (2.0, 60.0) # Log-uniform (CONVENTIONS.md 8, after exp 49)
zeta_floor = 0.2 # Arms 1 and 4: zeta ~ U(0.2, 1) (user, 2026-12-16)
u_pre_wide = (2.0, 2.0, 0.7) # Arms 3 and 4: u_pre ~ Beta(2, 2) on (0, 0.7) (user, 2026-12-16)
best49 = e49 / 'smc_seed1_moved0.9999_max100.obj' # Exp 49's posterior (the longer moves)


#%% Parameters

class Space:
    """ An arm's parameters on the unit cube: exp 49's (exp 48's Space(2)) with beta log-uniform 2–60, and the arm's changes (README, Arms) """

    def __init__(self, arm):
        self.arm = arm
        self.base = r48.Space(2)
        self.names = list(self.base.names) + (['delta'] if arm == 2 else [])

    def from_unit(self, z):
        z = np.asarray(z, dtype=float)
        u = dict(zip(self.names, z))
        x = self.base.from_unit(z[:len(self.base.names)])
        x['beta'] = float(np.exp(np.log(beta_prior[0]) + u['beta']*(np.log(beta_prior[1]) - np.log(beta_prior[0]))))
        if self.arm in [1, 4]:
            x['zeta'] = zeta_floor + u['zeta']*(1 - zeta_floor)
        if self.arm in [3, 4]:
            a, b, top = u_pre_wide
            x['u_pre'] = float(top*stats.beta(a, b).ppf(u['u_pre']))
        if self.arm == 2:
            x['delta'] = float(u['delta'])
        if self.arm >= 1:
            x['unn_death'] = True
        return x


def with_arm(x, arm, delta=0.0):
    """ A parameter dict from exp 49 as the arm would run it (for the checks: the same point, the arm's model) """
    x = dict(x)
    x.pop('unn_death', None)
    x.pop('delta', None)
    if arm >= 1:
        x['unn_death'] = True
    if arm == 2:
        x['delta'] = delta
    return x


#%% Targets: exp 46's 15 and two for 2005 (README, Targets)

targets = sc.objdict({k: dict(v) for k, v in r46.targets.items()})
targets.inc_ratio_2005 = dict(kind='lognormal', mean=170.3/215.6, sigma=0.137, max=1.0) # Incidence 2015 ÷ 2005; zero likelihood above 1
targets.mort_ratio_2005 = dict(kind='lognormal', mean=21.2/38.8, sigma=0.137) # TB mortality 2015 ÷ 2005
target_keys = list(targets)
keys = target_keys + r49.output_keys
knots = list(r46.knots)


def loglik(t):
    return r46.loglik(t, targets)


#%% One point (a pool task)

ARM = int(os.environ.get('EXP50_ARM', 0)) # Set by the smc and coverage commands before the pool forks
space = Space(ARM)


def score(z):
    """ One SMC point: the whole draw's log-likelihood on exp 50's targets, and what to keep with it (exp 49's score(), these targets) """
    x = space.from_unit(z)
    r = r46.draw(x)
    sol = r.get('solves', None)
    kept = dict(values=np.array([float(r.targets.get(k, np.nan)) for k in keys]), status=r.status, reasons=r.reasons, error=r.error[:200],
                rule=np.array([sol.rule.get(y, np.nan) for y in knots]) if sol else np.full(len(knots), np.nan),
                mu_f=np.array([sol.mu_f.get(y, np.nan) for y in knots]) if sol else np.full(len(knots), np.nan),
                reruns=int(r.get('reruns', 0)), foi_h=float(r.foi_h), secs=float(r.secs + r.get('secs_first', 0.0)),
                maxrss_mb=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/(1024**2 if sys.platform == 'darwin' else 1024))
    ll = loglik(r.targets) if r.status == 'ok' and np.isfinite(r.loglik) else -np.inf
    return ll, kept


#%% Stage 0: checks (laptop)

def best_point():
    """ Exp 49's best point (the highest log-likelihood its seed 1 evaluated) as a parameter dict, with its saved targets """
    r = sc.load(best49)
    P = r.points
    i = int(np.nanargmax(np.where(np.isfinite(P.loglik), P.loglik, -np.inf)))
    return r49.space.from_unit(P.z[i]), dict(zip(r.out_keys, P.outs[i])), float(P.loglik[i]), r


def stage0():
    """ README, stage 0, checks 2–4 (check 1 is v4/tests/): each arm at exp 49's best point; the new targets against the yearly trajectories; step
    halving at three points per arm """
    tbode4.save_versions(here, 'v4')
    x0, saved, ll0, r = best_point()
    rng = np.random.default_rng(50)
    others = [r49.space.from_unit(r.z[i]) for i in rng.choice(len(r.z), 2, replace=False)] # Two of exp 49's posterior draws
    jobs = [(('best', a), with_arm(x0, a), dict(keep=True)) for a in arms]
    jobs += [(('best', '2_delta0.5'), with_arm(x0, 2, 0.5), dict(keep=True))] # Arm 2's phase-in switched on, to see it act
    for a in arms:
        for k, x in enumerate([x0] + others):
            xa = with_arm(x, a, 0.5 if a == 2 else 0.0)
            jobs += [(('halving', a, k, 'base'), xa, dict()), (('halving', a, k, 'monthly'), xa, dict(h=1/12))]
    jobs = [(str(i), x, kw) for i, x, kw in jobs] # Labels as strings, so run_jobs() can sort them
    res = {eval(q.i): q for q in r46.run_jobs(jobs, n=4, log_every=10)}
    sc.save(here / 'stage0.obj', res)
    bad = {k: (q.status, q.reasons, q.error[:300]) for k, q in res.items() if q.status != 'ok'}
    if bad:
        print('Not ok:', bad)
    L = ['Stage 0 (README): checks 2–4', '', '2. Each arm at exp 49\'s best point (seed 1\'s highest log-likelihood, the longer moves)']
    b0 = res[('best', 0)]
    d0 = {k: abs(b0.targets[k]/saved[k] - 1) for k in r49.keys if saved.get(k) and np.isfinite(saved[k])}
    L.append(f'  arm 0 against exp 49\'s saved values: largest relative difference {max(d0.values()):.1e} over {len(d0)} targets and outputs; '
             f'exp 46 log-likelihood {b0.loglik:.6f} against {ll0:.6f}')
    L.append(f'  {"target":<20} {"data":>8} {"arm 0":>8} ' + ' '.join(f'{"arm " + str(a):>8}' for a in arms[1:]) + f' {"arm 2, δ=.5":>11}')
    for k in target_keys:
        row = [res[('best', a)].targets.get(k, np.nan) for a in arms] + [res[('best', '2_delta0.5')].targets.get(k, np.nan)]
        L.append(f'  {k:<20} {r46.centre(targets[k]):>8.4f} ' + ' '.join(f'{v:>8.4f}' for v in row[:-1]) + f' {row[-1]:>11.4f}')
    L.append(f'  {"log-likelihood (17)":<20} {"":>8} ' + ' '.join(f'{loglik(res[("best", a)].targets):>8.3f}' for a in arms) + f' {loglik(res[("best", "2_delta0.5")].targets):>11.3f}')
    for a in arms[1:]:
        s = res[('best', a)].solves
        L.append(f'  arm {a}: d_u (TB deaths per unnotified true-TB start) {min(s.d_u.values()):.4f}–{max(s.d_u.values()):.4f}; '
                 f'r_u among those not dying in 2005 {s.r_u[2005]:.4f} against arm 0\'s {b0.solves.r_u[2005]:.4f}')
    L += ['', '3. The new targets against the yearly trajectories (exp 49\'s yearly_series, per 100,000)']
    for a in arms:
        q = res[('best', a)]
        Y = {row['year']: row for row in r49.yearly_series(q.series, years=[2005, 2015])}
        inc = Y[2015]['incidence']/Y[2005]['incidence'] # yearly_series counts every return after unnotified treatment (w = 1), as the draw does when w = 1
        mort = Y[2015]['mortality']/Y[2005]['mortality']
        w = q.x.get('w', 1.0)
        L.append(f'  arm {a}: incidence ratio {q.targets["inc_ratio_2005"]:.6f} (yearly {inc:.6f}, w = {w}), mortality ratio {q.targets["mort_ratio_2005"]:.6f} '
                 f'(yearly {mort:.6f}); incidence 2005 {Y[2005]["incidence"]:.1f}, 2015 {Y[2015]["incidence"]:.1f}; mortality 2005 {Y[2005]["mortality"]:.1f}, 2015 {Y[2015]["mortality"]:.1f}')
    L += ['', '4. Step halving: monthly against 2-month steps, largest relative difference over the 17 targets (standard 0.1%)']
    worst_all = 0.0
    for a in arms:
        parts = []
        for k in range(3):
            b, m = res[('halving', a, k, 'base')], res[('halving', a, k, 'monthly')]
            if b.status != 'ok' or m.status != 'ok':
                parts.append(f'point {k}: {b.status}/{m.status} {b.reasons} {m.reasons}')
                continue
            d = {t: m.targets[t]/b.targets[t] - 1 for t in target_keys if b.targets.get(t)}
            t = max(d, key=lambda v: abs(d[v]))
            worst_all = max(worst_all, abs(d[t]))
            parts.append(f'point {k}: {100*d[t]:+.3f}% ({t})')
        L.append(f'  arm {a}: ' + '; '.join(parts))
    L.append(f'  largest over arms and points: {100*worst_all:.3f}%')
    text = '\n'.join(L)
    sc.savetext(here / 'stage0.out', text)
    print(text)


#%% Stage 1: coverage check (zebra)

def coverage(arm, n=2000, seed=50):
    """ n prior draws of an arm (README, stage 1): each target's data interval against the prior predictive spread, and draws meeting every target """
    import pandas as pd
    sp = Space(arm)
    rng = np.random.default_rng(seed + arm)
    Z = rng.random((n, len(sp.names)))
    jobs = [((arm, i), sp.from_unit(Z[i]), dict()) for i in range(n)]
    tbode4.save_versions(here, 'v4')
    res = r46.run_jobs(jobs, n=ncpus, log_every=250)
    rows = []
    for q in res:
        row = dict(i=q.i[1], status=q.status, reasons=q.reasons, loglik=loglik(q.targets) if q.status == 'ok' else -np.inf, secs=q.secs)
        row.update({k: q.targets.get(k, np.nan) for k in keys})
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


#%% Stage 2: SMC (zebra)

def tag_of(arm, seed, max_runs=None, samples=1000):
    return f'arm{arm}_seed{seed}' + ('' if max_runs is None and samples == 1000 else '_test')


def run_smc(arm, seed, max_runs=None, samples=1000, moved=0.9999, max_moves=100):
    """ Exp 49's run_smc() for one arm: checkpointed after every stage in checkpoints/<tag>/ and resumed from there; saved to smc_<tag>.obj """
    tag = tag_of(arm, seed, max_runs, samples)
    ckpt = here / 'checkpoints' / tag
    batches = ckpt / 'batches' # Each batch of likelihoods of the stage in progress, so a run stopped mid-stage replays them (coiled/README.md)
    batches.mkdir(parents=True, exist_ok=True)
    store = None
    if os.environ.get('EXP50_STORE'):
        sys.path.insert(0, str(here / 'coiled'))
        from store import Store
        store = Store(os.environ['EXP50_STORE'])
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
            res = r49.smc_staged(evaluate, logprior, prior, samples=samples, rand_seed=1000*arm + seed, verbose=True, max_runs=max_runs, moved=moved,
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


#%% Stage 2's queue: pairs of runs, pausable between pairs

pairs = [[(1, 1), (1, 2)], [(3, 1), (3, 2)], [(4, 1), (4, 2)], [(0, 1), (2, 1)]] # README, stage 2 (user, 2026-12-16)
pause_file = here / 'PAUSE'


def machine():
    """ Load and free memory, for the queue's log """
    try:
        load = os.getloadavg()[0]
    except OSError:
        load = np.nan
    return f'load {load:.0f}, {r46.free_memory():.0%} memory free'


def qlog(msg):
    line = f'{time.strftime("%Y-%m-%d %H:%M:%S")} {msg} ({machine()})'
    print(line, flush=True)
    with open(here / 'queue.log', 'a') as f:
        f.write(line + '\n')


def launch(runs, workers):
    """ Runs (arm, seed) at once, each on `workers` workers, as subprocesses; returns their return codes and the wall time """
    T = sc.timer()
    procs = []
    for arm, seed in runs:
        env = dict(os.environ, EXP50_ARM=str(arm), EXP50_NCPUS=str(workers))
        out = open(here / f'smc_{tag_of(arm, seed)}.log', 'a')
        procs.append(((arm, seed), subprocess.Popen([sys.executable, str(here / 'run.py'), 'smc', str(arm), str(seed)], env=env, stdout=out, stderr=subprocess.STDOUT)))
        qlog(f'started arm {arm} seed {seed} on {workers} workers (pid {procs[-1][1].pid})')
    codes = {}
    for key, p in procs:
        codes[key] = p.wait()
        qlog(f'finished arm {key[0]} seed {key[1]}: return code {codes[key]}')
    return codes, T.toc(output=True)


def throughput(runs, wall):
    """ Model runs per minute of wall time over `runs` """
    n = sum(int(sc.load(here / f'smc_{tag_of(a, s)}.obj').model_runs) for a, s in runs)
    return n/(wall/60)


def queue(workers_pair=75, workers_one=150):
    """ README, stage 2: the pairs in order, each pair two runs at once on 75 workers; finished runs skipped; waits while PAUSE exists. After the first
    pair, its model runs per minute are compared with exp 49's seed 1 (150 workers, one run): if not at least 10% faster, the rest run one at a time """
    qlog('queue started')
    r = sc.load(best49)
    ref = r.model_runs/(r.secs/60) # Exp 49's seed 1: model runs per minute, one run on 150 workers
    together = True
    for k, pair in enumerate(pairs):
        todo = [(a, s) for a, s in pair if not (here / f'smc_{tag_of(a, s)}.obj').exists()]
        if not todo:
            qlog(f'pair {k + 1}: {pair} already done')
            continue
        if pause_file.exists():
            qlog(f'paused before pair {k + 1} (PAUSE file present)')
            while pause_file.exists():
                time.sleep(30)
            qlog(f'resumed before pair {k + 1}')
        if together and len(todo) == 2:
            codes, wall = launch(todo, workers_pair)
        else:
            codes, wall = {}, 0.0
            for run in todo:
                if pause_file.exists(): # Between single runs too
                    qlog(f'paused before arm {run[0]} seed {run[1]} (PAUSE file present)')
                    while pause_file.exists():
                        time.sleep(30)
                    qlog(f'resumed before arm {run[0]} seed {run[1]}')
                c, w = launch([run], workers_one)
                codes.update(c)
                wall += w
        if any(c != 0 for c in codes.values()):
            qlog(f'stopping the queue: a run ended with an error or was stopped by a guard ({codes}); rerun `queue` to resume')
            return
        if k == 0 and len(todo) == 2 and together:
            tp = throughput(todo, wall)
            together = tp >= 1.1*ref
            qlog(f'first pair: {tp:,.0f} model runs per minute against exp 49\'s {ref:,.0f} on one run; '
                 + ('running the rest two at a time' if together else 'running the rest one at a time on 150 workers'))
    qlog('queue finished')


if __name__ == '__main__':
    cmd = sys.argv[1]
    if cmd == 'stage0':
        stage0()
    elif cmd == 'coverage':
        coverage(int(sys.argv[2]), int(sys.argv[3]) if len(sys.argv) > 3 else 2000)
    elif cmd == 'smc':
        arm = int(sys.argv[2])
        assert arm == ARM, f'Set EXP50_ARM={arm} (the pool forks with the arm set at import)'
        run_smc(arm, int(sys.argv[3]), max_runs=int(sys.argv[4]) if len(sys.argv) > 4 else None, samples=int(os.environ.get('EXP50_SAMPLES', 1000)))
    elif cmd == 'queue':
        queue()
    else:
        raise ValueError(f'Unknown command {cmd}')
