"""
Experiment 47: a point fit of v14's model to all 15 targets, with v14's returns after unnotified treatment (arm A) and with them split (arm B):
the relapse share through relapsing_unnotified, failures and losses not cured staying in symptomatic TB (README).

Each draw is exp 46's whole draw (frozen start, solves, deaths rule, 1950–2041 on the cohort ODE at 2-month steps); arm B sets split=True.

    PYTHONPATH=v4 v4/.venv/bin/python experiments/47_point_fit_v14/run.py stage1
    PYTHONPATH=v4 v4/.venv/bin/python experiments/47_point_fit_v14/run.py fit A|B
    PYTHONPATH=v4 v4/.venv/bin/python experiments/47_point_fit_v14/run.py summary
"""
import os
os.environ.setdefault('NUMBA_NUM_THREADS', '1')
import sys
import importlib.util
import numpy as np
import pandas as pd
import sciris as sc
from scipy import stats

here = sc.thispath(__file__)
root = here.parents[1]
sys.path.insert(0, str(root / 'v4'))
import tbode4 # noqa: E402


def load_module(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    sys.modules[name] = mod
    spec.loader.exec_module(mod)
    return mod


r46 = load_module('run46', root / 'experiments' / '46_treatment_v14' / 'run.py')
e46 = root / 'experiments' / '46_treatment_v14'
names = {'A': list(r46.names), 'B': [k for k in r46.names if k != 'w']}
max_gen, patience, min_gain, sigma0 = 150, 20, 0.1, 0.1
penalty = 1e6 # Minimised value for draws with no likelihood (no equilibrium, rejected, extinct, error)
seed = 47


#%% Parameters on the unit cube

def to_unit(x, arm):
    """ A parameter dict → the unit cube (the inverse of exp 46's from_unit(), prior by prior) """
    z = []
    for k in names[arm]:
        v = x[k]
        if k in r46.cb.priors:
            lo, hi, log = r46.cb.priors[k]
            z.append((np.log(v) - np.log(lo))/(np.log(hi) - np.log(lo)) if log else (v - lo)/(hi - lo))
        else:
            kind, a, b = r46.tx_prior[k]
            if kind == 'uniform':
                z.append((v - a)/(b - a))
            elif kind == 'beta':
                z.append(stats.beta(a, b).cdf(v))
            else:
                z.append(stats.truncnorm(-a/b, np.inf, loc=a, scale=b).cdf(v))
    return np.clip(np.array(z, dtype=float), 1e-6, 1 - 1e-6)


def from_unit(z, arm):
    """ The unit cube → a parameter dict for the arm (arm B: no w, split returns) """
    if arm == 'A':
        return r46.from_unit(z)[0]
    full = np.insert(np.asarray(z, dtype=float), r46.names.index('w'), 0.5)
    x = r46.from_unit(full)[0]
    x.pop('w')
    x['split'] = True
    return x


def starts():
    """ Exp 46's three best anchored draws and its best prior draw, by log-likelihood """
    out = []
    for kind, n in [('anchored', 3), ('prior', 1)]:
        res = [r for r in sc.load(e46 / f'stage2_{kind}.obj') if r.status == 'ok']
        res = sorted(res, key=lambda r: -r.loglik)[:n]
        out += [dict(kind=kind, i=int(r.i), loglik=float(r.loglik), x={k: v for k, v in r.x.items() if k in r46.names}) for r in res]
    return out


#%% Stage 1: arm B's checks in the whole model

def stage1():
    tbode4.save_versions(here, 'v4')
    sets = r46.stage1_sets()
    jobs = []
    for i, x in enumerate(sets):
        jobs += [((i, 'B', h), dict(x, split=True), dict(h=h, substeps=1, keep=True)) for h in [1/6, 1/12]]
        jobs += [((i, 'B_equiv', 1/6), dict(x, split='equiv'), dict(h=1/6, substeps=1, keep=True))]
    res = r46.run_jobs(jobs, n=2, log_every=3) # Monthly runs peak at about 2.4 GB (exp 46)
    sc.save(here / 'stage1_runs.obj', res)
    times = [r46.draw(dict(sets[1], split=True), h=1/6, substeps=1).secs for _ in range(5)]
    summary1(res, times)


def summary1(res=None, times=None):
    res = res or sc.load(here / 'stage1_runs.obj')
    get = {r.i: r for r in res}
    ref = {r.i: r for r in sc.load(e46 / 'stage1_runs.obj')} # Exp 46's v14 runs, all returns counted (w = 1)
    keys = [k for k in r46.targets] + ['prev_pt', 'notif_pt']
    keys = list(dict.fromkeys(keys))
    L = ['Stage 1: arm B (split returns) at exp 46\'s stage 1 sets (exp 41\'s sets 0–2, v14\'s new parameters at their prior centres)']
    for k, r in get.items():
        if r.status != 'ok':
            L.append(f'  {k}: {r.status} {r.reasons} {r.error}')
    L.append('\n1. Nobody staying (every return through relapsing_unnotified) against exp 46\'s v14 runs with all returns counted: largest |relative difference|')
    for i in range(3):
        a, b = get[(i, 'B_equiv', 1/6)], ref[(i, 'v14', 1/6)]
        dt = max(abs(a.targets[k]/b.targets[k] - 1) for k in keys if b.targets.get(k))
        dp = float(np.max(np.abs(a.series.prevalence/b.series.prevalence - 1)))
        L.append(f'  set {i}: targets {dt:.1e}, prevalence {dp:.1e}')
    L.append('\n2. Flows step by step (2-month steps, 1995–2040): shares of unnotified courses to relapsing_unnotified and staying, against r_rel and r_u − r_rel at mid-step')
    for i in range(3):
        r = get[(i, 'B', 1/6)]
        s = r.series
        mid = s.year + s.dt/2
        on = (s.year >= 1995) & (s.year < 2040)
        yrs = list(r.solves.r_u)
        rel = np.interp(mid[on], yrs, [r.solves.r_rel[y] for y in yrs])
        stay = np.interp(mid[on], yrs, [r.solves.r_u[y] - r.solves.r_rel[y] for y in yrs])
        e1 = float(np.max(np.abs(s.unnotified_relapse[on]/s.unnotified[on]/rel - 1)))
        e2 = float(np.max(np.abs(s.unnotified_stay[on]/s.unnotified[on]/stay - 1)))
        L.append(f'  set {i}: relapse share {e1:.1e}, staying share {e2:.1e}; 2019: r_u {r.solves.r_u[2019]:.3f}, r_rel {r.solves.r_rel[2019]:.3f}, '
                 f'staying {r.solves.r_u[2019] - r.solves.r_rel[2019]:.3f}')
    L.append('\n3. Step halving: each target at 2-month ÷ monthly steps − 1 (%)')
    df = pd.DataFrame({f'set {i}': {k: 100*(get[(i, 'B', 1/6)].targets[k]/get[(i, 'B', 1/12)].targets[k] - 1) for k in keys} for i in range(3)})
    df.to_csv(here / 'stage1_step_halving.csv')
    L.append(df.to_string(float_format=lambda v: f'{v:.3f}'))
    L.append('\n4. Arm B against arm A (exp 46\'s v14 runs, w = 1) at the same sets: B ÷ A − 1 (%)')
    eff = pd.DataFrame({f'set {i}': {k: 100*(get[(i, 'B', 1/6)].targets[k]/ref[(i, 'v14', 1/6)].targets[k] - 1) for k in keys} for i in range(3)})
    L.append(eff.to_string(float_format=lambda v: f'{v:+.2f}'))
    tab = pd.DataFrame({f'set {i}': pd.Series(get[(i, 'B', 1/6)].targets) for i in range(3)}).reindex(keys)
    tab['data_lo'] = [r46.interval(r46.targets[k])[0] if k in r46.targets else np.nan for k in keys]
    tab['data_hi'] = [r46.interval(r46.targets[k])[1] if k in r46.targets else np.nan for k in keys]
    L.append('\nArm B\'s targets at these sets, with the data\'s 95% interval')
    L.append(tab.to_string(float_format=lambda v: f'{v:.4g}'))
    if times:
        L.append(f'\n5. Seconds per whole draw, arm B, set 1: median {np.median(times):.2f} (' + ', '.join(f'{t:.2f}' for t in times) + ')')
    text = '\n'.join(L)
    sc.savetext(here / 'stage1_summary.out', text)
    print(text)


#%% Stage 2: the point fit

def fit(arm):
    """ CMA-ES from each start, the starts' generations evaluated together, 4 draws at once (exp 46's pool: a fresh worker per draw, memory guard) """
    from cmaes import CMA
    tbode4.save_versions(here, 'v4')
    S = starts()
    d = len(names[arm])
    opts = [CMA(mean=to_unit(s['x'], arm), sigma=sigma0, bounds=np.tile([0.0, 1.0], (d, 1)), seed=seed + k) for k, s in enumerate(S)]
    best = [dict(value=np.inf, z=None, gen=-1) for _ in S]
    hist = [[] for _ in S] # Best value after each generation
    active = [True]*len(S)
    log = []
    T = sc.timer()
    for gen in range(max_gen):
        if not any(active):
            break
        jobs, zs = [], {}
        for k, opt in enumerate(opts):
            if not active[k]:
                continue
            for j in range(opt.population_size):
                z = opt.ask()
                zs[(k, j)] = z
                jobs.append(((k, j), from_unit(z, arm), dict()))
        res = r46.run_jobs(jobs, log_every=10**6)
        by = {r.i: r for r in res}
        for k, opt in enumerate(opts):
            if not active[k]:
                continue
            sols = []
            for j in range(opt.population_size):
                r = by[(k, j)]
                v = -r.loglik if (r.status == 'ok' and np.isfinite(r.loglik)) else penalty
                sols.append((zs[(k, j)], v))
                log.append(dict(arm=arm, start=k, gen=gen, j=j, value=v, status=r.status, reasons=r.reasons, z=zs[(k, j)], x=r.x, targets=r.targets,
                                rule=max(r.solves.rule.values()) if 'solves' in r else np.nan, reruns=r.get('reruns', 0)))
                if v < best[k]['value']:
                    best[k] = dict(value=v, z=zs[(k, j)], gen=gen)
            opt.tell(sols)
            hist[k].append(best[k]['value'])
            if len(hist[k]) > patience and hist[k][-patience - 1] - hist[k][-1] < min_gain or opt.should_stop():
                active[k] = False
        print(f'{arm} generation {gen + 1}: best log-likelihood by start ' + ', '.join(f'{-b["value"]:.2f}' for b in best)
              + f'; active {sum(active)}; {T.toc(output=True)/60:.1f} min', flush=True)
        if (gen + 1) % 5 == 0 or not any(active):
            sc.save(here / f'fit_{arm}.obj', sc.objdict(log=log, best=best, hist=hist, starts=S, names=names[arm]))
    sc.save(here / f'fit_{arm}.obj', sc.objdict(log=log, best=best, hist=hist, starts=S, names=names[arm]))
    check_best(arm)


def check_best(arm):
    """ The arm's best point at 2-month steps (kept) and monthly steps; arm B's best also as arm A (w = 1), for the split's effect """
    F = sc.load(here / f'fit_{arm}.obj')
    k = int(np.argmin([b['value'] for b in F.best]))
    x = from_unit(F.best[k]['z'], arm)
    jobs = [(('best', 1/6), x, dict(h=1/6, keep=True)), (('best', 1/12), x, dict(h=1/12))]
    if arm == 'B':
        xa = {kk: v for kk, v in x.items() if kk != 'split'}
        jobs.append((('as_A', 1/6), dict(xa, w=1.0), dict(h=1/6)))
    res = r46.run_jobs(jobs, n=2, log_every=10**6)
    for r in res:
        r.pop('series', None) if r.i[1] == 1/12 else None
    F.check = {r.i: r for r in res}
    F.best_start = k
    sc.save(here / f'fit_{arm}.obj', F)


#%% Summary

def summary():
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    keys = list(r46.targets)
    L = ['Stage 2: the point fit (CMA-ES on the unit cube, 4 starts per arm; README)']
    rows, best_t = [], {}
    for arm in ['A', 'B']:
        p = here / f'fit_{arm}.obj'
        if not p.exists():
            continue
        F = sc.load(p)
        df = pd.DataFrame(F.log)
        L.append(f'\nArm {arm}: {len(df)} draws; statuses ' + ', '.join(f'{s} {n}' for s, n in df.status.value_counts().items()))
        for k, s in enumerate(F.starts):
            g = df[df.start == k]
            L.append(f'  start {k} (exp 46 {s["kind"]} draw {s["i"]}, log-likelihood {s["loglik"]:.2f}): best {-F.best[k]["value"]:.2f} at generation '
                     f'{F.best[k]["gen"] + 1} of {g.gen.max() + 1}')
        b = F.check[('best', 1/6)]
        m = F.check[('best', 1/12)]
        best_t[arm] = b.targets
        inside = {kk: r46.interval(r46.targets[kk])[0] <= b.targets[kk] <= r46.interval(r46.targets[kk])[1] for kk in keys}
        L.append(f'  Best point (start {F.best_start}): log-likelihood {b.loglik:.2f}; inside {sum(inside.values())} of {len(keys)} targets\' 95% intervals'
                 + ('' if all(inside.values()) else ': outside ' + ', '.join(kk for kk in keys if not inside[kk])))
        L.append(f'    deaths rule margin (largest TB death hazard on treatment ÷ sym_dead) {max(b.solves.rule.values()):.3f}; force of infection × step '
                 f'{b.foi_h:.3f}; reruns {b.get("reruns", 0)}')
        L.append('    monthly ÷ 2-month steps − 1, largest over the targets: '
                 + f'{100*max(abs(m.targets[kk]/b.targets[kk] - 1) for kk in keys):.3f}%')
        z = np.asarray(F.best[F.best_start]['z'])
        edge = [f'{n} ({v:.3f})' for n, v in zip(F.names, z) if v < 0.01 or v > 0.99]
        L.append('    parameters within 1% of a prior bound (unit cube): ' + (', '.join(edge) if edge else 'none'))
        x = from_unit(z, arm)
        L.append('    parameters: ' + ', '.join(f'{n} {x[n]:.4g}' for n in F.names))
        if arm == 'B':
            a = F.check[('as_A', 1/6)]
            L.append('    the same point as arm A (w = 1): ' + ', '.join(f'{kk} B÷A {b.targets[kk]/a.targets[kk]:.3f}' for kk in ['prevalence', 'prev_to_inc', 'prev_to_notif', 'notif_ratio', 'notif_pt'])
                     + f'; arm A log-likelihood there {a.loglik:.2f}')
            s = b.series
            sel = (s.year >= 2019 - 1e-9) & (s.year < 2020 - 1e-9)
            L.append(f'    unnotified courses staying in symptomatic TB, 2019: {100*s.unnotified_stay[sel].sum()/s.unnotified[sel].sum():.1f}%')
        for kk in keys:
            lo, hi = r46.interval(r46.targets[kk])
            rows.append(dict(arm=arm, target=kk, value=b.targets[kk], data=r46.centre(r46.targets[kk]), lo=lo, hi=hi, inside=inside[kk]))
    tab = pd.DataFrame(rows)
    tab.to_csv(here / 'fit_best.csv', index=False)
    if len(tab):
        L.append('\nTargets at each arm\'s best point, with the data\'s 95% interval')
        L.append(tab.pivot(index='target', columns='arm', values='value').join(tab.drop_duplicates('target').set_index('target')[['data', 'lo', 'hi']]).reindex(keys)
                 .to_string(float_format=lambda v: f'{v:.4g}'))
        fig, ax = plt.subplots(figsize=(8, 6))
        for j, kk in enumerate(keys):
            t = tab[tab.target == kk].iloc[0]
            ax.plot([t.lo/t.data, t.hi/t.data], [j, j], color='0.7', lw=6, solid_capstyle='butt')
            for arm, mk in [('A', 'o'), ('B', 's')]:
                v = tab[(tab.target == kk) & (tab.arm == arm)]
                if len(v):
                    ax.plot(v.value.iloc[0]/t.data, j + (0.12 if arm == 'B' else -0.12), mk, label=f'arm {arm}' if j == 0 else None)
        ax.axvline(1, color='k', lw=0.5)
        ax.set_yticks(range(len(keys)), keys)
        ax.set_xlabel('Value ÷ data (grey: the data\'s 95% interval)')
        ax.legend()
        fig.tight_layout()
        fig.savefig(here / 'fit_targets.png', dpi=110)
    text = '\n'.join(L)
    sc.savetext(here / 'fit_summary.out', text)
    print(text)


if __name__ == '__main__':
    cmd = sys.argv[1] if len(sys.argv) > 1 else 'stage1'
    if cmd == 'stage1':
        stage1()
    elif cmd == 'summary1':
        summary1()
    elif cmd == 'fit':
        fit(sys.argv[2])
    elif cmd == 'check':
        check_best(sys.argv[2])
    elif cmd == 'summary':
        summary()
