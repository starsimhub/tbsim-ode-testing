"""
Experiment 48: unnotified private treatment's true-TB share from over-detection (README).

Arm 1 (tau from the review) is exp 47's arm B. Arm 2 (tau from f) takes the true-TB share of unnotified courses as tau(f) = 1 - x_u f, x_u = 0.92,
scaling P by tau(f)/0.45, with u_pre's prior re-derived without tau (u_prior.py). Each draw is exp 46's whole draw with exp 47's split returns.

    PYTHONPATH=v4 v4/.venv/bin/python experiments/48_true_tb_share_from_f/run.py stage0
    PYTHONPATH=v4 v4/.venv/bin/python experiments/48_true_tb_share_from_f/run.py fit
    PYTHONPATH=v4 v4/.venv/bin/python experiments/48_true_tb_share_from_f/run.py profile
    PYTHONPATH=v4 v4/.venv/bin/python experiments/48_true_tb_share_from_f/run.py summary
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


r47 = load_module('run47', root / 'experiments' / '47_point_fit_v14' / 'run.py')
r46 = r47.r46
e47 = root / 'experiments' / '47_point_fit_v14'
x_u = 0.92 # The clinically diagnosed share of unnotified private courses (README; user, 2026-12-14)
u_pre_prior = (29.7, 23.1) # Beta: u_pre with tau held at 0.45 (u_prior.py)
f_profile = [0.3, 0.45, 0.6, 0.75, 0.9]
max_gen, patience, min_gain, sigma0 = 150, 20, 0.1, 0.1 # Stage 1 (exp 47's)
profile_gen, profile_patience, profile_sigma0 = 80, 30, 0.02 # Stage 2: fits starting near their optimum (README)
penalty = 1e6
seed = 48


#%% Parameter spaces

def tau(f):
    return 1 - x_u*f


class Space:
    """ An arm's parameters on the unit cube: arm 1 is exp 47's arm B; arm 2 adds tau from f and u_pre's re-derived prior; f_fixed drops f """

    def __init__(self, arm, f_fixed=None):
        self.arm, self.f_fixed = arm, f_fixed
        self.names = [k for k in r47.names['B'] if not (f_fixed is not None and k == 'f')]

    def to_unit(self, x):
        z = []
        for k in self.names:
            if self.arm == 2 and k == 'u_pre':
                z.append(stats.beta(*u_pre_prior).cdf(x[k]))
            else:
                z.append(self._one(k, x[k]))
        return np.clip(np.array(z, dtype=float), 1e-6, 1 - 1e-6)

    def _one(self, k, v):
        if k in r46.cb.priors:
            lo, hi, log = r46.cb.priors[k]
            return (np.log(v) - np.log(lo))/(np.log(hi) - np.log(lo)) if log else (v - lo)/(hi - lo)
        kind, a, b = r46.tx_prior[k]
        if kind == 'uniform':
            return (v - a)/(b - a)
        if kind == 'beta':
            return stats.beta(a, b).cdf(v)
        return stats.truncnorm(-a/b, np.inf, loc=a, scale=b).cdf(v)

    def from_unit(self, z):
        z = list(np.asarray(z, dtype=float))
        full = {k: v for k, v in zip(self.names, z)}
        full.setdefault('f', 0.5) # Placeholder when f is fixed; replaced below
        full['w'] = 0.5
        x = r46.from_unit(np.array([full[k] for k in r46.names]))[0]
        x.pop('w')
        x['split'] = True
        if self.f_fixed is not None:
            x['f'] = float(self.f_fixed)
        if self.arm == 2:
            x['u_pre'] = float(stats.beta(*u_pre_prior).ppf(full['u_pre']))
            x['x_u'] = x_u
        return x


#%% Stage 0: arm 2 equals arm 1 where tau(f) = 0.45

def stage0():
    tbode4.save_versions(here, 'v4')
    sets = r46.stage1_sets()
    f0 = 0.55/x_u
    jobs = []
    for i, x in enumerate(sets):
        x = dict(x, f=f0, split=True)
        jobs += [((i, 1), x, dict(keep=True)), ((i, 2), dict(x, x_u=x_u), dict(keep=True))]
    res = {r.i: r for r in r46.run_jobs(jobs, n=2, log_every=10**6)}
    keys = list(dict.fromkeys(list(r46.targets) + ['prev_pt', 'notif_pt']))
    L = [f'Stage 0: arm 2 (tau from f) against arm 1 (tau from the review) at f = 0.55/{x_u} = {f0:.4f}, where tau(f) = 0.45 (exp 46\'s stage 1 sets, split returns)']
    for i in range(len(sets)):
        a, b = res[(i, 1)], res[(i, 2)]
        if a.status != 'ok' or b.status != 'ok':
            L.append(f'  set {i}: {a.status} / {b.status} {a.reasons} {b.reasons} {a.error} {b.error}')
            continue
        dt = max(abs(b.targets[k]/a.targets[k] - 1) for k in keys if a.targets.get(k))
        dp = float(np.max(np.abs(b.series.prevalence/a.series.prevalence - 1)))
        L.append(f'  set {i}: largest |relative difference| over the targets {dt:.1e}, per-step prevalence {dp:.1e}; log-likelihood {a.loglik:.4f} / {b.loglik:.4f}')
    text = '\n'.join(L)
    sc.savetext(here / 'stage0_check.out', text)
    print(text)


#%% The point fit (exp 47's method)

def starts():
    return r47.starts()


def cmaes_fit(space, start_points, gens, label, out, sigma=sigma0, wait=patience, eval_start=False):
    """ CMA-ES from each start point (parameter dicts), the starts' generations evaluated together, 4 draws at once (exp 46's pool: a fresh worker per
    draw, memory guard). With eval_start, each start point's own value is the fit's first best. Saves log, best and history to `out` """
    from cmaes import CMA
    d = len(space.names)
    opts = [CMA(mean=space.to_unit(x), sigma=sigma, bounds=np.tile([0.0, 1.0], (d, 1)), seed=seed + k) for k, x in enumerate(start_points)]
    best = [dict(value=np.inf, z=None, gen=-1) for _ in opts]
    hist = [[] for _ in opts]
    active = [True]*len(opts)
    log = []
    T = sc.timer()
    save = lambda: sc.save(out, sc.objdict(log=log, best=best, hist=hist, names=space.names, arm=space.arm, f_fixed=space.f_fixed, start_values=start_values))
    start_values = []
    if eval_start:
        z0 = [space.to_unit(x) for x in start_points]
        by = {r.i: r for r in r46.run_jobs([(k, space.from_unit(z), dict()) for k, z in enumerate(z0)], log_every=10**6)}
        for k, z in enumerate(z0):
            r = by[k]
            v = -r.loglik if (r.status == 'ok' and np.isfinite(r.loglik)) else penalty
            start_values.append(v)
            best[k] = dict(value=v, z=z, gen=-1)
            log.append(dict(start=k, gen=-1, j=-1, value=v, status=r.status, reasons=r.reasons, z=z, x=r.x, targets=r.targets,
                            rule=max(r.solves.rule.values()) if 'solves' in r else np.nan, reruns=r.get('reruns', 0)))
    for gen in range(gens):
        if not any(active):
            break
        jobs, zs = [], {}
        for k, opt in enumerate(opts):
            if active[k]:
                for j in range(opt.population_size):
                    z = opt.ask()
                    zs[(k, j)] = z
                    jobs.append(((k, j), space.from_unit(z), dict()))
        by = {r.i: r for r in r46.run_jobs(jobs, log_every=10**6)}
        for k, opt in enumerate(opts):
            if not active[k]:
                continue
            sols = []
            for j in range(opt.population_size):
                r = by[(k, j)]
                v = -r.loglik if (r.status == 'ok' and np.isfinite(r.loglik)) else penalty
                sols.append((zs[(k, j)], v))
                log.append(dict(start=k, gen=gen, j=j, value=v, status=r.status, reasons=r.reasons, z=zs[(k, j)], x=r.x, targets=r.targets,
                                rule=max(r.solves.rule.values()) if 'solves' in r else np.nan, reruns=r.get('reruns', 0)))
                if v < best[k]['value']:
                    best[k] = dict(value=v, z=zs[(k, j)], gen=gen)
            opt.tell(sols)
            hist[k].append(best[k]['value'])
            if len(hist[k]) > wait and hist[k][-wait - 1] - hist[k][-1] < min_gain or opt.should_stop():
                active[k] = False
        print(f'{label} generation {gen + 1}: best log-likelihood by start ' + ', '.join(f'{-b["value"]:.2f}' for b in best)
              + f'; active {sum(active)}; {T.toc(output=True)/60:.1f} min', flush=True)
        if (gen + 1) % 5 == 0:
            save()
    save()
    return sc.load(out)


def best_x(F, space):
    k = int(np.argmin([b['value'] for b in F.best]))
    return k, space.from_unit(F.best[k]['z'])


def fit():
    """ Stage 1: arm 2's point fit from exp 47's four starts, then its best point at 2-month (kept) and monthly steps """
    tbode4.save_versions(here, 'v4')
    space = Space(2)
    S = starts()
    F = cmaes_fit(space, [s['x'] for s in S], max_gen, 'arm 2', here / 'fit_tau_f.obj')
    k, x = best_x(F, space)
    res = {r.i: r for r in r46.run_jobs([(('best', 1/6), x, dict(h=1/6, keep=True)), (('best', 1/12), x, dict(h=1/12))], n=2, log_every=10**6)}
    res[('best', 1/12)].pop('series', None)
    F.check, F.best_start, F.starts = res, k, S
    sc.save(here / 'fit_tau_f.obj', F)


def arm_best(arm):
    """ An arm's best point (parameter dict) and its fit object: arm 1 from exp 47's arm B, arm 2 from stage 1 """
    if arm == 1:
        F = sc.load(e47 / 'fit_B.obj')
        return r47.from_unit(F.best[F.best_start]['z'], 'B'), F
    F = sc.load(here / 'fit_tau_f.obj')
    return Space(2).from_unit(F.best[F.best_start]['z']), F


def profile():
    """ Stage 2: for f fixed at each value, the point fit from the arm's best point (one start, at most profile_gen generations), both arms """
    tbode4.save_versions(here, 'v4')
    for arm in [1, 2]:
        x0, _ = arm_best(arm)
        for f in f_profile:
            out = here / f'profile_{arm}_f{f:.2f}.obj'
            if out.exists():
                continue
            space = Space(arm, f_fixed=f)
            cmaes_fit(space, [dict(x0, f=f)], profile_gen, f'profile arm {arm}, f = {f}', out, sigma=profile_sigma0, wait=profile_patience, eval_start=True)


#%% Summary

def describe(label, x, r, F=None, space=None):
    keys = list(r46.targets)
    L = [f'\n{label}: log-likelihood {r.loglik:.2f}']
    inside = {k: r46.interval(r46.targets[k])[0] <= r.targets[k] <= r46.interval(r46.targets[k])[1] for k in keys}
    L.append(f'  inside {sum(inside.values())} of {len(keys)} targets\' 95% intervals' + ('' if all(inside.values()) else ': outside ' + ', '.join(k for k in keys if not inside[k])))
    t = tau(x['f']) if 'x_u' in x else np.nan
    p_scale = t/0.45 if 'x_u' in x else 1.0
    L.append(f'  f {x["f"]:.3f}; tau(f) {t:.3f}; P before 2015 {p_scale*tbode4.p_t(2000.0, x["u_pre"], x["r2019"], x["r2024"]):.3f}, in 2019 '
             f'{p_scale*tbode4.p_t(2019.5, x["u_pre"], x["r2019"], x["r2024"]):.3f}; u_pre {x["u_pre"]:.3f}, u_2019/u_pre {x["r2019"]:.3f}, '
             f'u_2024/u_2019 {x["r2024"]:.3f}')
    L.append(f'  deaths rule margin {max(r.solves.rule.values()):.3f}; force of infection × step {r.foi_h:.3f}; reruns {r.get("reruns", 0)}')
    if space is not None and F is not None:
        z = np.asarray(F.best[F.best_start]['z'])
        edge = [f'{n} ({v:.3f})' for n, v in zip(space.names, z) if v < 0.01 or v > 0.99]
        L.append('  parameters within 1% of a prior bound (unit cube): ' + (', '.join(edge) if edge else 'none'))
    L.append('  parameters: ' + ', '.join(f'{n} {x[n]:.4g}' for n in r47.names['B']))
    return L, inside


def summary():
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    keys = list(r46.targets)
    L = ['Exp 48: tau from the review (arm 1, exp 47\'s arm B) against tau from f (arm 2), point fits (README)']
    rows = []
    best = {}
    # Arm 1
    x1, F1 = arm_best(1)
    r1 = F1.check[('best', 1/6)]
    best[1] = (x1, r1)
    l, ins1 = describe('Arm 1, tau from the review (exp 47 arm B best point)', x1, r1)
    L += l
    # Arm 2
    p2 = here / 'fit_tau_f.obj'
    if p2.exists():
        F2 = sc.load(p2)
        df = pd.DataFrame(F2.log)
        L.append(f'\nArm 2, tau from f: {len(df)} draws; statuses ' + ', '.join(f'{s} {n}' for s, n in df.status.value_counts().items()))
        for k, s in enumerate(F2.starts):
            g = df[df.start == k]
            L.append(f'  start {k} (exp 46 {s["kind"]} draw {s["i"]}): best {-F2.best[k]["value"]:.2f} at generation {F2.best[k]["gen"] + 1} of {g.gen.max() + 1}')
        x2, _ = arm_best(2)
        r2 = F2.check[('best', 1/6)]
        m2 = F2.check[('best', 1/12)]
        best[2] = (x2, r2)
        l, ins2 = describe('Arm 2 best point', x2, r2, F2, Space(2))
        L += l
        L.append(f'  monthly ÷ 2-month steps − 1, largest over the targets: {100*max(abs(m2.targets[k]/r2.targets[k] - 1) for k in keys):.3f}%')
        good = df[(df.status == 'ok') & (-df.value > 10)]
        if len(good):
            fs = np.array([x['f'] for x in good.x])
            L.append(f'  draws with log-likelihood above 10: {len(good)}; f median {np.median(fs):.3f} (5–95% {np.percentile(fs, 5):.3f}–{np.percentile(fs, 95):.3f}); '
                     f'deaths rule margin above 0.9 in {100*np.mean(good.rule > 0.9):.0f}%')
        inside_all = df[(df.status == 'ok')].targets.apply(lambda t: all(r46.interval(r46.targets[k])[0] <= t[k] <= r46.interval(r46.targets[k])[1] for k in keys))
        L.append(f'  draws inside all {len(keys)} targets\' 95% intervals: {int(inside_all.sum())}')
    for arm, (x, r) in best.items():
        for k in keys:
            lo, hi = r46.interval(r46.targets[k])
            rows.append(dict(arm=arm, target=k, value=r.targets[k], data=r46.centre(r46.targets[k]), lo=lo, hi=hi, inside=lo <= r.targets[k] <= hi))
    tab = pd.DataFrame(rows)
    tab.to_csv(here / 'fit_best.csv', index=False)
    L.append('\nTargets at each arm\'s best point, with the data\'s 95% interval')
    L.append(tab.pivot(index='target', columns='arm', values='value').join(tab.drop_duplicates('target').set_index('target')[['data', 'lo', 'hi']]).reindex(keys)
             .to_string(float_format=lambda v: f'{v:.4g}'))
    fig, ax = plt.subplots(figsize=(8, 6))
    for j, k in enumerate(keys):
        t = tab[tab.target == k].iloc[0]
        ax.plot([t.lo/t.data, t.hi/t.data], [j, j], color='0.7', lw=6, solid_capstyle='butt')
        for arm, mk, lab in [(1, 'o', 'arm 1: τ from the review'), (2, 's', 'arm 2: τ from f')]:
            v = tab[(tab.target == k) & (tab.arm == arm)]
            if len(v):
                ax.plot(v.value.iloc[0]/t.data, j + (0.12 if arm == 2 else -0.12), mk, label=lab if j == 0 else None)
    ax.axvline(1, color='k', lw=0.5)
    ax.set_yticks(range(len(keys)), keys)
    ax.set_xlabel('Value ÷ data (grey: the data\'s 95% interval)')
    ax.legend()
    fig.tight_layout()
    fig.savefig(here / 'fit_targets.png', dpi=110)
    plt.close(fig)
    # Profile
    prow = []
    for arm in [1, 2]:
        for f in f_profile:
            p = here / f'profile_{arm}_f{f:.2f}.obj'
            if p.exists():
                P = sc.load(p)
                k = int(np.argmin([b['value'] for b in P.best]))
                x = Space(arm, f_fixed=f).from_unit(P.best[k]['z'])
                prow.append(dict(arm=arm, f=f, loglik=-P.best[k]['value'], start=-P.start_values[k] if P.get('start_values') else np.nan, gens=len(P.hist[k]), draws=len(P.log), u_pre=x['u_pre'], beta=x['beta'],
                                 P_pre=(tau(f)/0.45 if arm == 2 else 1.0)*tbode4.p_t(2000.0, x['u_pre'], x['r2019'], x['r2024'])))
    if prow:
        pf = pd.DataFrame(prow)
        pf.to_csv(here / 'profile.csv', index=False)
        L.append('\nStage 2: profile over f (best log-likelihood with f fixed, every other parameter free; one start from the arm\'s best point, spread 0.02; start: the start\'s own log-likelihood)')
        L.append(pf.to_string(index=False, float_format=lambda v: f'{v:.3f}'))
        fig, ax = plt.subplots(figsize=(6, 4))
        for arm, mk, lab in [(1, 'o-', 'arm 1: τ from the review'), (2, 's-', 'arm 2: τ from f')]:
            g = pf[pf.arm == arm]
            if len(g):
                ax.plot(g.f, g.loglik, mk, label=lab)
                xb, rb = best.get(arm, (None, None))
                if xb is not None:
                    ax.plot(xb['f'], rb.loglik, '*', ms=12, color=ax.lines[-1].get_color())
        ax.set_xlabel('f, the share of clinical diagnoses that aren\'t TB')
        ax.set_ylabel('Best log-likelihood')
        ax.legend()
        fig.tight_layout()
        fig.savefig(here / 'profile.png', dpi=110)
        plt.close(fig)
    text = '\n'.join(L)
    sc.savetext(here / 'fit_summary.out', text)
    print(text)


if __name__ == '__main__':
    cmd = sys.argv[1] if len(sys.argv) > 1 else 'stage0'
    {'stage0': stage0, 'fit': fit, 'profile': profile, 'summary': summary}[cmd]()
