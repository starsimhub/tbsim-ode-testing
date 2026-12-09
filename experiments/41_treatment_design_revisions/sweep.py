"""
Exp 41, stage 1: exp 40's solves across the prior (its stage 2) with v13's changes: kappa drawn, U(0, 1), and eta an output with a weak target
(change 1); the deaths rule judged for the person starting treatment, averaged over the tracks (rule A, change 2); one broadened target on the
previously treated share of notifications (change 3); relapse timing drawn over a wider prior (change 4); the risk of new disease after cure
drawn between π and 1 (change 5).

Natural history, coverage and over-detection are fixed at exp 37's posterior, as exp 40: its posterior runs (exp 40's sweep_posterior.obj, from
exp 37's model, which v13 doesn't change) are reused. The prior draws use exp 40's seed, with kappa where exp 40 had eta, so alpha, sigma, u and
the pairing with posterior draws are the same draw by draw. The relapse half-life and omega are drawn after the pairing, so they don't
disturb it.

1. 10,000 prior draws of (alpha, sigma, kappa, u, half-life, omega): h and mu_f solved at the knots 1999, 2003, 2014 and 2023 (solve_v13()); the deaths rule at each
   knot (tb_death_on_treatment() against sym_dead in the knot's year); recorded failure, relapse by 12 months and eta over 2019–2023.
2. Full fastode_age runs with the course for 1,000 draws that are feasible and meet the deaths rule: the previously treated shares of
   notifications (2019) and of prevalent TB at 15+ (1 January 2020), their odds ratio, and eta from the run (tx_targets_v13()).

    v4/.venv/bin/python experiments/41_treatment_design_revisions/sweep.py [solves|runs|all]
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
import tbode4
from tbode4 import fastode_age as fa

here = sc.thispath(__file__)
root = here.parents[1]
exp40 = root / 'experiments' / '40_treatment_v12_build'
_spec = importlib.util.spec_from_file_location('sweep40', exp40 / 'sweep.py')
sw40 = importlib.util.module_from_spec(_spec)
sys.modules['sweep40'] = sw40
_spec.loader.exec_module(sw40)
cb37, cb32 = sw40.cb37, sw40.cb32
h, widths, half_life, e, q, knots, target_years = sw40.h, sw40.widths, sw40.half_life, sw40.e, sw40.q, sw40.knots, sw40.target_years
d, ell, sym_dead_at = sw40.d, sw40.ell, sw40.sym_dead_at
n_draws, n_runs, seed = sw40.n_draws, sw40.n_runs, sw40.seed
prior = dict(alpha=(0.6, 0.95), sigma=(0.5, 0.9), kappa=(0.0, 1.0), u=(0.0, 1.0)) # kappa in exp 40's eta's place in the stream
prior_after = dict(half_life=(2.5, 7.5), omega=(0.0, 1.0)) # Drawn after the pairing. half_life: months to relapse; omega: rr_reinfection_treat = π + omega (1 − π)


#%% 1. The solves

def solve_draw(args):
    """ One prior draw: h and mu_f at each knot, the deaths rule (rule A) at each, and the target outputs over 2019–2023 """
    k, x, j, post = args
    c, mu0 = x['alpha']*e, x['u']*post.sym_dead_2024
    row = sc.objdict(draw=k, post=j, **x, c=c, mu0=mu0)
    reasons = set()
    hl = x['half_life']/12 # Years
    for y in knots:
        r = tbode4.solve_v13(c, mu0, d, ell(y), x['sigma'], x['kappa'], widths, q, bg=post.bg[y])
        row[f'h_{y}'], row[f'mu_f_{y}'] = r.h, r.mu_f
        reasons.update(s for s in r.reason.split(', ') if s)
        s = sym_dead_at(post, y)
        m = tbode4.tb_death_on_treatment(c, mu0, r.mu_f, r.h, widths, post.bg[y])
        row[f'sym_dead_{y}'] = s
        row[f'rule_ratio_{y}'] = float(m.max()/s) # The worst phase's averaged hazard ÷ sym_dead
        row[f'rule_{y}'] = bool(m.max() <= s)
        row[f'muf_ratio_{y}'] = float(r.mu_f/s) # The fail track alone, an output
    row.reason = ', '.join(sorted(reasons))
    row.feasible = not reasons
    row.deaths_rule = all(row[f'rule_{y}'] for y in knots)
    row.usable = row.feasible and row.deaths_rule
    hk = np.array([row[f'h_{y}'] for y in knots]); mk = np.array([row[f'mu_f_{y}'] for y in knots])
    shares = lambda y: tbode4.outcome_shares_v12(c, mu0, float(np.interp(y, knots, mk)), float(np.interp(y, knots, hk)), q, widths, x['sigma'],
                                                 x['kappa'], bg=post.bg[y], half_life=hl)
    o = [shares(y) for y in target_years]
    row.recorded_failure = float(np.mean([v.recorded_failure for v in o]))
    row.relapse_12 = float(np.mean([v.relapse_12 for v in o]))
    row.eta = float(np.sum([v.hidden for v in o])/np.sum([v.success for v in o])) # Hidden ÷ recorded successes over the window
    row.F = float(np.mean([v.F for v in o]))
    for y in [1999, 2014, 2023]:
        row[f'eta_{y}'] = float(shares(y).eta)
    return row


def solves(post_runs):
    rng = np.random.default_rng(seed)
    ok = [r for r in post_runs if r is not None]
    X = {k: rng.uniform(lo, hi, n_draws) for k, (lo, hi) in prior.items()}
    J = rng.integers(0, len(ok), n_draws)
    X.update({k: rng.uniform(lo, hi, n_draws) for k, (lo, hi) in prior_after.items()})
    args = [(k, {p: float(X[p][k]) for p in X}, int(ok[J[k]].i), ok[J[k]]) for k in range(n_draws)]
    with mp.get_context('fork').Pool(tbode4.ncpus) as p:
        rows = p.map(solve_draw, args, chunksize=50)
    df = pd.DataFrame(rows)
    df.to_csv(here / 'sweep_solves.csv', index=False)
    return df


#%% 2. Full runs

def full_run(args):
    k, theta, row = args
    nat, trend = cb37.to_pars(theta)
    init, flagged = cb32.untreated_equilibrium(nat)
    p = cb32.model_pars(nat, trend)
    pi = p['rr_reinfection_treat'] # π, as every other reinfection in exp 37's model
    p['rr_reinfection_treat'] = pi + row['omega']*(1 - pi) # Changes nothing before 1995, when `treated` is empty
    st = fa.settle(p, h, init, flagged, years=cb32.settle_years, start=cb32.start)
    table, flagged = fa.start_table(st)
    hk = [row[f'h_{y}'] for y in knots]; mk = [row[f'mu_f_{y}'] for y in knots]
    tx = fa.tx_options_v12(h, c=row['c'], sigma=row['sigma'], kappa=row['kappa'], half_life=row['half_life']/12, mu0=row['mu0'],
                           mu_f=lambda y: float(np.interp(y, knots, mk)), ltfu=lambda y: float(np.interp(y, knots, hk)), ltfu_cure=q)
    with warnings.catch_warnings():
        warnings.simplefilter('ignore')
        out = fa.run_cohort(p, h, cb32.start, cb32.stop, table=table, share_flagged=flagged, tx=tx)
    out.trend = trend
    t = fa.tx_targets_v13(out)
    o = cb37.outputs(out)
    return sc.objdict(draw=row['draw'], post=row['post'], pi=pi, rr_treat=p['rr_reinfection_treat'], **{f'run_{k}': v for k, v in t.items()}, **{f'v13_{k}': v for k, v in o.items()})


def runs(df, post):
    use = df[df.usable].sample(n=min(n_runs, int(df.usable.sum())), random_state=seed)
    args = [(int(r.draw), post.theta[int(r.post)], r.to_dict()) for _, r in use.iterrows()]
    with sw40.pool() as p:
        res = p.map(full_run, args, chunksize=4)
    out = pd.DataFrame(res)
    out.to_csv(here / 'sweep_runs.csv', index=False)
    return out


if __name__ == '__main__':
    what = sys.argv[1] if len(sys.argv) > 1 else 'all'
    T = sc.timer()
    tbode4.save_versions(here, 'v4')
    post = sc.load(exp40 / 'sweep_posterior.obj')
    if what in ['solves', 'all']:
        solves(post.runs)
        print(f'Solves done, {T.toc(output=True):.0f} s', flush=True)
    if what in ['runs', 'all']:
        runs(pd.read_csv(here / 'sweep_solves.csv'), post)
        print(f'Full runs done, {T.toc(output=True):.0f} s', flush=True)
