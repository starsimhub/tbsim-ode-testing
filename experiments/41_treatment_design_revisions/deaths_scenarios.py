"""
Exp 41, stage 1b: under the deaths rule as agreed (rule A), do more coverage, less loss to follow-up and higher adherence each lower TB deaths?
Scenarios from 2026, each against no change: coverage raised by a fifth (cov × 1.2); the loss-to-follow-up hazard h halved; alpha + 0.05.
The hazards on treatment (mu0, mu_f) are held at their solved values: a scenario changes behaviour, not the regimen's death rates.

1. Cohorts, at every usable stage 1 draw (vectorised over draws). A deterministic model of individuals, steps of 1/360 year (2-month phases
   are 60 whole steps), followed 3 years with 2026's rates: natural history of active TB without transmission (non-infectious, asymptomatic,
   symptomatic; recovery absorbing, no reinfection), treatment from symptomatic TB at the coverage rate, the v13 course (two tracks, three
   phases, q_k after loss, relapse, hidden and recorded failures, restarts), background death. Three cohorts, each of one person:
   - `start`: starting treatment (cure track with probability c);
   - `fail`: starting treatment on the fail track (later courses drawn as usual);
   - `sym`: untreated symptomatic TB.
   Output: TB deaths per person over 3 years, by cohort and scenario. The requirement: no scenario raises TB deaths per start or per person with
   symptomatic TB, and halving h doesn't raise them per fail-track start.
   Check: with no starts but the first and no natural history, a course's died share (TB + background) is WHO's d, as solved.
2. Full runs (fastode_age, monthly), at 5 draws meeting all three treatment targets spanning mu_f ÷ sym_dead (2023): run to 2026, then from the
   2026 state to 2036 in each scenario (the cure-track share c can't change within a run). Output: TB deaths 2026–2035 ÷ no change.
   Check: the split run with no change reproduces a continuous run.

    v4/.venv/bin/python experiments/41_treatment_design_revisions/deaths_scenarios.py > experiments/41_treatment_design_revisions/deaths_scenarios.out
"""
import os
for _k in ['NUMBA_NUM_THREADS', 'OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS']:
    os.environ.setdefault(_k, '1')
import sys
import importlib.util
import warnings
import numpy as np
import pandas as pd
import sciris as sc
from scipy import stats
import tbode4
from tbode4 import fastode_age as fa

here = sc.thispath(__file__)
_spec = importlib.util.spec_from_file_location('sweep41', here / 'sweep.py')
sw = importlib.util.module_from_spec(_spec)
sys.modules['sweep41'] = sw
_spec.loader.exec_module(sw)
tgt = dict(recorded_failure=stats.beta(11, 2034), relapse_12=stats.beta(6, 78), eta=stats.beta(2.5, 60))
ci = lambda dist: dist.ppf([0.025, 0.975])
t_scn, t_end = 2026, 2036
scenarios = ['none', 'coverage', 'ltfu_half', 'alpha']
dt = 1/360
n_slot = 180 # 6 months
phase = np.arange(n_slot)//60
years = 3


def draw_pars(df, post):
    """ Per-draw rates in 2026 (arrays over draws): natural history, coverage, sym_dead, background death, and the course """
    runs = {r.i: r for r in post.runs if r is not None}
    P = sc.objdict({k: [] for k in ['non_rec', 'non_asy', 'asy_non', 'asy_sym', 'sym_asy', 'sym_dead', 'theta', 'bg']})
    for _, r in df.iterrows():
        nat, trend = sw.cb37.to_pars(post.theta[int(r.post)])
        p = sw.cb32.model_pars(nat, trend)
        for k in ['non_rec', 'non_asy', 'asy_non', 'asy_sym', 'sym_asy']:
            P[k].append(p[k])
        P.sym_dead.append(p['sym_dead'](t_scn + 0.5))
        P.theta.append(p['tx_rate'](t_scn + 0.5))
        P.bg.append(runs[int(r.post)].bg[2023])
    P = sc.objdict({k: np.array(v) for k, v in P.items()})
    P.update(c=df.c.values, alpha=df.alpha.values, mu0=df.mu0.values, mu_f=df.mu_f_2023.values, h=df.h_2023.values, sigma=df.sigma.values,
             kappa=df.kappa.values, relapse=np.log(2)/(df.half_life.values/12))
    return P


def scenario(P, name):
    """ The parameters with a scenario applied """
    Q = sc.objdict(P.copy())
    if name == 'coverage':
        cov = 1 - np.exp(-P.theta)
        Q.theta = -np.log1p(-np.minimum(1.2*cov, 0.99))
    elif name == 'ltfu_half':
        Q.h = P.h/2
    elif name == 'alpha':
        Q.c = np.minimum(P.alpha + 0.05, 1.0)*sw.e
    return Q


def cohort(P, start, steps=int(round(years/dt)), only_first=False, natural=True):
    """
    TB deaths (and other totals) per person from one starting compartment ('start', 'fail' or 'sym'), arrays over draws. only_first: no starts
    after the first course and no restarts (the closed-form check); natural=False: no natural history
    """
    D = len(P.c)
    Y, A, N, RL = (np.zeros(D) for _ in range(4))
    Sc, Sf = np.zeros((D, n_slot)), np.zeros((D, n_slot))
    tot = sc.objdict({k: np.zeros(D) for k in ['tb', 'bg', 'starts', 'lost', 'complete']})
    if start == 'start':
        Sc[:, 0], Sf[:, 0] = P.c, 1 - P.c
    elif start == 'fail':
        Sf[:, 0] = 1.0
    else:
        Y[:] = 1.0
    tot.starts += Sc[:, 0] + Sf[:, 0]
    f = lambda x: 1 - np.exp(-x*dt) # Share leaving in a step at total hazard x
    nat = 1.0 if natural else 0.0
    th = 0.0 if only_first else P.theta
    q = np.asarray(sw.q)[phase]
    mu0_k = np.where(phase == 0, 1.0, 0.0)[None, :]*P.mu0[:, None]
    hz_c = mu0_k + (P.h + P.bg)[:, None]
    hz_f = mu0_k + (P.mu_f + P.h + P.bg)[:, None]
    for _ in range(steps):
        # Untreated states: competing hazards, shares by rate
        lamY = nat*(P.sym_dead + P.sym_asy) + th + P.bg; oY = Y*f(lamY)
        lamA = nat*(P.asy_non + P.asy_sym) + P.bg; oA = A*f(lamA)
        lamN = nat*(P.non_rec + P.non_asy) + P.bg; oN = N*f(lamN)
        lamR = P.relapse + P.bg; oR = RL*f(lamR)
        y_tb, y_asy, y_start = oY*nat*P.sym_dead/lamY, oY*nat*P.sym_asy/lamY, oY*th/lamY
        a_non, a_sym = oA*nat*P.asy_non/lamA, oA*nat*P.asy_sym/lamA
        n_asy = oN*nat*P.non_asy/lamN
        r_back = oR*P.relapse/lamR
        tot.bg += oY*P.bg/lamY + oA*P.bg/lamA + oN*P.bg/lamN + oR*P.bg/lamR
        # On treatment
        oc, of = Sc*f(hz_c), Sf*f(hz_f)
        c_tb, f_tb = (oc*mu0_k/hz_c).sum(1), (of*(mu0_k + P.mu_f[:, None])/hz_f).sum(1)
        c_lost, f_lost = oc*(P.h[:, None]/hz_c), (of*(P.h[:, None]/hz_f)).sum(1)
        c_back = (c_lost*(1 - q)).sum(1)
        tot.bg += (oc*(P.bg[:, None]/hz_c)).sum(1) + (of*(P.bg[:, None]/hz_f)).sum(1)
        tot.tb += y_tb + c_tb + f_tb
        tot.lost += c_lost.sum(1) + f_lost
        Sc, Sf = Sc - oc, Sf - of
        # Completion and the conveyor
        done_c, done_f = Sc[:, -1].copy(), Sf[:, -1].copy()
        tot.complete += done_c + done_f
        Sc[:, 1:], Sf[:, 1:] = Sc[:, :-1].copy(), Sf[:, :-1].copy()
        rec = 0.0 if only_first else (1 - P.sigma)*(1 - P.kappa)*done_f
        new = y_start + rec
        Sc[:, 0], Sf[:, 0] = P.c*new, (1 - P.c)*new
        tot.starts += new
        Y = Y - oY + a_sym + r_back + c_back + f_lost + (1 - P.sigma)*P.kappa*done_f
        A = A - oA + y_asy + n_asy
        N = N - oN + a_non
        RL = RL - oR + P.sigma*done_f
    return tot


def full_run(args):
    theta, row = args
    nat, trend = sw.cb37.to_pars(theta)
    init, flagged = sw.cb32.untreated_equilibrium(nat)
    p = sw.cb32.model_pars(nat, trend)
    pi = p['rr_reinfection_treat']
    p['rr_reinfection_treat'] = pi + row['omega']*(1 - pi)
    st = fa.settle(p, sw.h, init, flagged, years=sw.cb32.settle_years, start=sw.cb32.start)
    table, flagged = fa.start_table(st)
    hk = [row[f'h_{y}'] for y in sw.knots]; mk = [row[f'mu_f_{y}'] for y in sw.knots]
    def tx(c=row['c'], hscale=1.0):
        return fa.tx_options_v12(sw.h, c=c, sigma=row['sigma'], kappa=row['kappa'], half_life=row['half_life']/12, mu0=row['mu0'],
                                 mu_f=lambda y: float(np.interp(y, sw.knots, mk)), ltfu=lambda y: hscale*float(np.interp(y, sw.knots, hk)), ltfu_cure=sw.q)
    deaths = lambda out: float((out.deaths*out.population)[(out.year >= t_scn - 1e-9) & (out.year < t_end - 1e-9)].sum())
    with warnings.catch_warnings():
        warnings.simplefilter('ignore')
        full = fa.run_cohort(p, sw.h, sw.cb32.start, t_end, table=table, share_flagged=flagged, tx=tx())
        first = fa.run_cohort(p, sw.h, sw.cb32.start, t_scn, table=table, share_flagged=flagged, tx=tx(), keep_final=True)
        res = dict(draw=int(row['draw']), continuous=deaths(full))
        for name in scenarios:
            p2, kw = dict(p), {}
            if name == 'coverage':
                rate = p['tx_rate']
                p2['tx_rate'] = lambda y: float(-np.log1p(-min(1.2*(1 - np.exp(-rate(y))), 0.99)))
            elif name == 'ltfu_half':
                kw = dict(hscale=0.5)
            elif name == 'alpha':
                kw = dict(c=min(row['alpha'] + 0.05, 1.0)*sw.e)
            out = fa.run_cohort(p2, sw.h, t_scn, t_end, X0=first.X, tx=tx(**kw))
            res[name] = deaths(out)
    return res


if __name__ == '__main__':
    T = sc.timer()
    tbode4.save_versions(here, 'v4') # Same pins as sweep.py's run
    df = pd.read_csv(here / 'sweep_solves.csv')
    u = df[df.usable].reset_index(drop=True)
    fits = np.logical_and.reduce([u[k].between(*ci(d)) for k, d in tgt.items()])
    post = sc.load(sw.exp40 / 'sweep_posterior.obj')
    P = draw_pars(u, post)
    pct = lambda x: f'{100*x:.1f}%'
    say = print

    # The closed-form check: one course, no natural history or later starts; died share = d at 2023's h and mu_f
    chk = cohort(P, 'start', only_first=True, natural=False, steps=n_slot + 1)
    say(f'Check, one course (no natural history, no later starts): died share (TB + background) − WHO\'s d: largest |difference| '
        f'{np.abs(chk.tb + chk.bg - sw.d).max():.1e}; lost share − WHO\'s 2023 share: {np.abs(chk.lost - sw.ell(2023)).max():.1e}')

    res = {(s, k): cohort(scenario(P, s), k) for s in scenarios for k in ['start', 'fail', 'sym']}
    rows = []
    say(f'\n1. Cohorts, {len(u):,} usable draws ({fits.sum()} meeting all three treatment targets), 3 years with 2026\'s rates. TB deaths per person:')
    say(f'{"cohort":>6} {"scenario":>10} {"median TB deaths":>17} {"change vs none, median (min – max)":>38} {"draws raised":>13} {"raised, fitting":>16}')
    for k in ['start', 'fail', 'sym']:
        base = res[('none', k)].tb
        for s in scenarios:
            x = res[(s, k)].tb
            dlt = x - base
            raised = dlt > 1e-9
            say(f'{k:>6} {s:>10} {np.median(x):>17.4f} {np.median(dlt):>+12.4f} ({dlt.min():+.4f} – {dlt.max():+.4f}) {pct(raised.mean()):>13} {pct(raised[fits].mean()):>16}')
            rows += [dict(draw=int(u.draw[i]), cohort=k, scenario=s, tb_deaths=float(x[i]), change=float(dlt[i]), fits=bool(fits[i])) for i in range(len(u))]
    pd.DataFrame(rows).to_csv(here / 'deaths_scenarios_cohorts.csv', index=False)
    r = res[('ltfu_half', 'fail')].tb - res[('none', 'fail')].tb
    say(f'\n  Halving h, fail-track starts: change in TB deaths by fifth of mu_f ÷ sym_dead (2023), median (max):')
    b = pd.qcut(u.muf_ratio_2023, 5, labels=False)
    for q_ in range(5):
        sel = b == q_
        say(f'    mu_f ÷ sym_dead {u.muf_ratio_2023[sel].min():.2f}–{u.muf_ratio_2023[sel].max():.2f}: {np.median(r[sel]):+.4f} ({r[sel].max():+.4f})')

    # Full runs at 5 draws meeting the targets, spanning mu_f ÷ sym_dead
    f = u[fits].sort_values('muf_ratio_2023').reset_index(drop=True)
    pick = f.iloc[[int(round(x*(len(f) - 1))) for x in [0, 0.25, 0.5, 0.75, 1]]]
    with sw.sw40.pool() as pool:
        full = pd.DataFrame(pool.map(full_run, [(post.theta[int(r_.post)], r_.to_dict()) for _, r_ in pick.iterrows()]))
    full = full.merge(pick[['draw', 'muf_ratio_2023', 'alpha', 'u', 'rule_ratio_2023']].rename(columns={'alpha': 'alpha_draw'}), on='draw')
    full.to_csv(here / 'deaths_scenarios_runs.csv', index=False)
    say(f'\n2. Full runs (fastode_age, monthly) at 5 draws meeting all three treatment targets: TB deaths 2026–2035 ÷ no change')
    say(f'   Check, split run with no change ÷ continuous run: {(full.none/full.continuous).min():.6f}–{(full.none/full.continuous).max():.6f}')
    say(f'{"draw":>6} {"mu_f÷sym_dead":>14} {"rule A ratio":>13} {"alpha":>6} {"u":>5} ' + ' '.join(f'{s:>10}' for s in scenarios[1:]))
    for _, r_ in full.iterrows():
        say(f'{int(r_.draw):>6} {r_.muf_ratio_2023:>14.2f} {r_.rule_ratio_2023:>13.2f} {r_.alpha_draw:>6.3f} {r_.u:>5.2f} ' + ' '.join(f'{r_[s]/r_.none:>10.4f}' for s in scenarios[1:]))
    say(f'\n{T.toc(output=True):.0f} s')
