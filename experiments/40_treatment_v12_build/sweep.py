"""
Exp 40, stage 2: the solves across the prior. Natural history, coverage and over-detection are fixed at exp 37's posterior (its 200 resampled
draws, real_draws.csv); the treatment parameters are drawn from their priors (README, Parameters), each draw paired with a posterior draw.

1. Each posterior draw's run with exp 37's model (exp 23's treatment): the background death rate of people with symptomatic TB by year
   (age-weighted, fastode_age's bg_sym), and its main outputs, for comparison with the same draw under v12.
2. 10,000 prior draws of (alpha, sigma, eta, u): h and mu_f solved at the knots 1999, 2003, 2014 and 2023 (WHO's d and lost shares; exp 35's
   schedule), kappa from eta over 2019–2023; feasibility, the deaths rule, recorded failure and relapse by 12 months against their targets.
3. Full fastode_age runs with the v12 course for 1,000 feasible draws: the previously treated shares of notifications (2019) and of prevalent
   TB at 15+ (1 January 2020), and their odds ratio.

    v4/.venv/bin/python experiments/40_treatment_v12_build/sweep.py [posterior|solves|runs|all]
"""
import os
for _k in ['NUMBA_NUM_THREADS', 'OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS']:
    os.environ.setdefault(_k, '1')
import sys
import importlib.util
import multiprocessing as mp
import warnings
import numpy as np
import pandas as pd
import sciris as sc
from scipy import stats
import tbode4
from tbode4 import fastode_age as fa

here = sc.thispath(__file__)
root = here.parents[1]
_spec = importlib.util.spec_from_file_location('calib37', root / 'experiments' / '37_notif2019_coverage_bound' / 'calib.py')
cb37 = importlib.util.module_from_spec(_spec)
sys.modules['calib37'] = cb37
_spec.loader.exec_module(cb37)
cb32 = cb37.cb32

h = 1/12 # Monthly steps, as the calibration
widths = tbode4.phase_lengths(0.5, 1/6, h)
psi, half_life, e = 2.5, 3.5/12, 0.95 # Fixed here (README, Parameters)
q = tbode4.q_phases(psi, widths)
knots = [1999, 2003, 2014, 2023] # WHO's lost share's knots (v12, section B)
target_years = [2019, 2020, 2021, 2022, 2023] # Recorded failure's window
n_draws, n_runs, seed = 10_000, 1_000, 40
prior = dict(alpha=(0.6, 0.95), sigma=(0.5, 0.9), eta=(0.0, 0.1), u=(0.0, 1.0))
sched = pd.read_csv(root / 'experiments' / '35_treatment_outcomes' / 'outcome_schedule.csv').set_index('year') # WHO's died (constant) and lost shares
d = float(sched.died.iloc[0])
ell = lambda y: float(np.interp(y, sched.index.values, sched.lost.values))
tgt = sc.objdict(recorded_failure=stats.beta(11, 2034), relapse_12=stats.beta(6, 78), notif_pt=stats.beta(84, 460), prev_pt=(114.5, 431.5)) # Prev: binomial, design effect 2


def pool():
    fa.Demography(fa.cohort_grid(h), cohort=True) # Warm WPP's data before forking
    return mp.get_context('fork').Pool(tbode4.ncpus)


#%% 1. The posterior draws under exp 37's model

def posterior_run(i_theta):
    i, theta = i_theta
    out = cb37.run_draw(theta)
    if out is None:
        return None
    nat, trend = cb37.to_pars(theta)
    year = np.asarray(out.year, dtype=float)
    bg = {y: float(np.nanmean(out.bg_sym[(year >= y) & (year < y + 1)])) for y in range(1995, 2025)}
    o = cb37.outputs(out)
    return sc.objdict(i=i, bg=bg, sym_dead_1995=trend.sym_dead_1995, sym_dead_2024=trend.sym_dead_2024, outputs=o)


def posterior():
    draws = pd.read_csv(here.parents[0] / '37_notif2019_coverage_bound' / 'real_draws.csv')
    theta = draws[cb37.names].values
    with pool() as p:
        res = p.map(posterior_run, list(enumerate(theta)))
    sc.save(here / 'sweep_posterior.obj', sc.objdict(theta=theta, index=draws['index'].values, runs=res))
    return theta, res


#%% 2. The solves

def sym_dead_at(r, y):
    return float(np.interp(y, [1995.0, 2024.0], [r.sym_dead_1995, r.sym_dead_2024]))


def solve_draw(args):
    """ One prior draw's solves: h and mu_f at each knot, kappa from eta over 2019–2023, the deaths rule, and the target outputs """
    k, x, j, post = args
    c, mu0 = x['alpha']*e, x['u']*post.sym_dead_2024
    row = sc.objdict(draw=k, post=j, **x, c=c, mu0=mu0)
    reasons = set()
    sol = {}
    for y in knots:
        r = tbode4.solve_v12(c, mu0, d, ell(y), 0.0, x['sigma'], widths, q, bg=post.bg[y]) # eta = 0: kappa is solved below, over the target years
        sol[y] = r
        row[f'h_{y}'], row[f'mu_f_{y}'] = r.h, r.mu_f
        if r.residual > 1e-9:
            reasons.add('no solution')
        if r.mu_f < 0:
            reasons.add('mu_f < 0')
        row[f'rule_{y}'] = bool(mu0 <= sym_dead_at(post, y) and mu0 + r.mu_f <= sym_dead_at(post, y))
    hk = np.array([sol[y].h for y in knots]); mk = np.array([sol[y].mu_f for y in knots])
    at = lambda y: (float(np.interp(y, knots, hk)), float(np.interp(y, knots, mk)))
    shares = lambda y, kappa: tbode4.outcome_shares_v12(c, mu0, at(y)[1], at(y)[0], q, widths, x['sigma'], kappa, bg=post.bg[y], half_life=half_life)
    base = [shares(y, 0.0) for y in target_years]
    F = np.mean([o.F for o in base]); died = np.mean([o.died for o in base]); lost = np.mean([o.lost for o in base])
    kappa = x['eta']*(1 - died - lost - F)/((1 - x['eta'])*F) if F > 0 else np.inf
    row.kappa = float(kappa)
    if kappa > 1:
        reasons.add('kappa > 1')
    row.reason = ', '.join(sorted(reasons))
    row.feasible = not reasons
    kp = min(kappa, 1.0)
    final = [shares(y, kp) for y in target_years]
    row.recorded_failure = float(np.mean([o.recorded_failure for o in final]))
    row.relapse_12 = float(np.mean([o.relapse_12 for o in final]))
    for y in [1999, 2014, 2023]: # eta as given by the one kappa, in other years
        o = shares(y, kp)
        row[f'eta_{y}'] = o.hidden/o.success
    row.deaths_rule = all(row[f'rule_{y}'] for y in knots)
    return row


def solves(post_runs):
    rng = np.random.default_rng(seed)
    ok = [r for r in post_runs if r is not None]
    X = {k: rng.uniform(lo, hi, n_draws) for k, (lo, hi) in prior.items()}
    J = rng.integers(0, len(ok), n_draws)
    args = [(k, {p: float(X[p][k]) for p in prior}, int(ok[J[k]].i), ok[J[k]]) for k in range(n_draws)]
    with mp.get_context('fork').Pool(tbode4.ncpus) as p:
        rows = p.map(solve_draw, args, chunksize=50)
    df = pd.DataFrame(rows)
    df.to_csv(here / 'sweep_solves.csv', index=False)
    return df


#%% 3. Full runs with the v12 course

def full_run(args):
    k, theta, row = args
    nat, trend = cb37.to_pars(theta)
    init, flagged = cb32.untreated_equilibrium(nat)
    p = cb32.model_pars(nat, trend)
    st = fa.settle(p, h, init, flagged, years=cb32.settle_years, start=cb32.start)
    table, flagged = fa.start_table(st)
    hk = [row[f'h_{y}'] for y in knots]; mk = [row[f'mu_f_{y}'] for y in knots]
    tx = fa.tx_options_v12(h, c=row['c'], sigma=row['sigma'], kappa=row['kappa'], half_life=half_life, mu0=row['mu0'],
                           mu_f=lambda y: float(np.interp(y, knots, mk)), ltfu=lambda y: float(np.interp(y, knots, hk)), ltfu_cure=q)
    with warnings.catch_warnings():
        warnings.simplefilter('ignore')
        out = fa.run_cohort(p, h, cb32.start, cb32.stop, table=table, share_flagged=flagged, tx=tx)
    out.trend = trend
    year = np.asarray(out.year, dtype=float) # Flows at index i are the step from year[i]
    sel = (year >= 2019 - 1e-9) & (year < 2020 - 1e-9)
    pop = np.asarray(out.population, dtype=float)
    starts, starts_pt = (out.tx_start[sel]*pop[sel]).sum(), (out.tx_start_pt[sel]*pop[sel]).sum()
    i20 = int(np.argmin(np.abs(np.asarray(out.year) - 2020)))
    o = cb37.outputs(out)
    res = sc.objdict(draw=row['draw'], post=row['post'], notif_pt=float(starts_pt/starts), prev_pt=float(out['prev_pt_15+'][i20]), **{f'v12_{k}': v for k, v in o.items()})
    res.odds_ratio = (res.prev_pt/(1 - res.prev_pt))/(res.notif_pt/(1 - res.notif_pt))
    return res


def runs(df, post):
    theta, idx = post.theta, None
    feas = df[df.feasible].sample(n=min(n_runs, int(df.feasible.sum())), random_state=seed)
    args = [(int(r.draw), theta[int(r.post)], r.to_dict()) for _, r in feas.iterrows()]
    with pool() as p:
        res = p.map(full_run, args, chunksize=4)
    out = pd.DataFrame(res)
    out.to_csv(here / 'sweep_runs.csv', index=False)
    return out


if __name__ == '__main__':
    what = sys.argv[1] if len(sys.argv) > 1 else 'all'
    T = sc.timer()
    tbode4.save_versions(here, 'v4')
    if what in ['posterior', 'all']:
        posterior()
        print(f'Posterior runs done, {T.toc(output=True):.0f} s', flush=True)
    post = sc.load(here / 'sweep_posterior.obj')
    if what in ['solves', 'all']:
        solves(post.runs)
        print(f'Solves done, {T.toc(output=True):.0f} s', flush=True)
    if what in ['runs', 'all']:
        runs(pd.read_csv(here / 'sweep_solves.csv'), post)
        print(f'Full runs done, {T.toc(output=True):.0f} s', flush=True)
