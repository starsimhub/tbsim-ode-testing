"""
Exp 41: would more relapse after 12 months let the relapse target and the previously treated share of notifications fit together? A quick
test on stage 1's usable draws, before choosing how to parameterise relapse timing.

With one exponential delay, relapse by 12 months among true cures scales with 1 − 2^(−12 / half-life), and eventual relapse ÷ relapse by 12 months
is M = 1 ÷ (1 − 2^(−12 / half-life)). Recorded failure and eta don't depend on the half-life. So for each half-life, the draws meeting all three
treatment targets are re-selected from stage 1's closed-form outputs (sweep_solves.csv), and up to 150 of them are rerun with that half-life to
get the previously treated share of notifications in 2019. The single exponential is a stand-in for whatever shape is chosen: what matters here
is M, how much relapse comes after 12 months. rr_reinfection_treat stays at π here (stage 1's omega is ignored).

Second part: the risk of new disease after cure. Cured people go to `treated`, reinfected at rr_reinfection_treat (π in exp 37's model, so
protected). The same draws (half-lives 3.5 and 6 months) are rerun with rr_reinfection_treat at 1, 2 and 4, everything else unchanged (not
recalibrated: prevalence moves too, reported against the run at π). `treated` is empty until treatment starts in 1995, so the start is unaffected.

    v4/.venv/bin/python experiments/41_treatment_design_revisions/relapse_tail_check.py > experiments/41_treatment_design_revisions/relapse_tail_check.out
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
half_lives = [3.5, 6, 9, 12, 18] # Months; 3.5 is stage 1's
rr_treat = [None, 1.0, 2.0, 4.0] # None: π, as calibrated
n_max = 150
ci = lambda dist: dist.ppf([0.025, 0.975])
tgt = dict(recorded_failure=stats.beta(11, 2034), relapse_12=stats.beta(6, 78), eta=stats.beta(2.5, 60))
who, broad = stats.beta(84, 460), stats.beta(15.5, 59.5)
share_12 = lambda hl: 1 - 2**(-12/hl)


def run(args):
    theta, row, hl, rr = args
    nat, trend = sw.cb37.to_pars(theta)
    init, flagged = sw.cb32.untreated_equilibrium(nat)
    p = sw.cb32.model_pars(nat, trend)
    pi = p['rr_reinfection_treat']
    if rr is not None:
        p['rr_reinfection_treat'] = rr
    st = fa.settle(p, sw.h, init, flagged, years=sw.cb32.settle_years, start=sw.cb32.start)
    table, flagged = fa.start_table(st)
    hk = [row[f'h_{y}'] for y in sw.knots]; mk = [row[f'mu_f_{y}'] for y in sw.knots]
    tx = fa.tx_options_v12(sw.h, c=row['c'], sigma=row['sigma'], kappa=row['kappa'], half_life=hl/12, mu0=row['mu0'],
                           mu_f=lambda y: float(np.interp(y, sw.knots, mk)), ltfu=lambda y: float(np.interp(y, sw.knots, hk)), ltfu_cure=sw.q)
    with warnings.catch_warnings():
        warnings.simplefilter('ignore')
        out = fa.run_cohort(p, sw.h, sw.cb32.start, sw.cb32.stop, table=table, share_flagged=flagged, tx=tx)
    t = fa.tx_targets_v13(out)
    i20 = int(np.argmin(np.abs(out.year - 2020)))
    return dict(draw=int(row['draw']), half_life=hl, rr_treat=('pi' if rr is None else rr), pi=pi, prevalence_2020=float(out['prev_15+'][i20]), notif_pt=t['notif_pt'], prev_pt=t['prev_pt'], relapse_per_start=float((out.relapse_enter*out.population).sum()/(out.tx_start*out.population).sum()))


if __name__ == '__main__':
    df = pd.read_csv(here / 'sweep_solves.csv')
    u = df[df.usable].copy()
    post = sc.load(sw.exp40 / 'sweep_posterior.obj')
    base = u.recorded_failure.between(*ci(tgt['recorded_failure'])) & u.eta.between(*ci(tgt['eta']))
    args, sel = [], {}
    for hl in half_lives:
        r12 = u.relapse_12*share_12(hl)/share_12(u.half_life) # Relapse by 12 months at the draw's own half-life, rescaled
        ok = base & r12.between(*ci(tgt['relapse_12']))
        s = u[ok].sample(n=min(n_max, int(ok.sum())), random_state=sw.seed)
        sel[hl] = (int(ok.sum()), s)
        args += [(post.theta[int(r.post)], r.to_dict(), hl, rr) for _, r in s.iterrows() for rr in (rr_treat if hl in [3.5, 6] else [None])]
    with sw.sw40.pool() as p:
        res = pd.DataFrame(p.map(run, args, chunksize=2))
    res.to_csv(here / 'relapse_tail_check.csv', index=False)
    pct = lambda x: f'{100*x:.1f}%'
    print('Draws meeting all three treatment targets (95% intervals) with relapse by 12 months rescaled to each half-life, and the previously')
    print('treated share of notifications, 2019, from full runs at that half-life (up to 150 draws each). M = eventual ÷ 12-month relapse.\n')
    print(f'{"half-life":>10} {"M":>5} {"draws":>6} {"alpha median (5–95%)":>22} {"notif share median (5–95%)":>28} {"in broadened":>13} {"in WHO":>7} {"prev share":>10}')
    for hl in half_lives:
        n, s = sel[hl]
        rr = res[(res.half_life == hl) & (res.rr_treat == 'pi')]
        a = s.alpha
        x = rr.notif_pt
        print(f'{hl:>8.1f} m {1/share_12(hl):>5.2f} {n:>6d} {a.median():>8.3f} ({a.quantile(0.05):.3f}–{a.quantile(0.95):.3f}) '
              f'{pct(x.median()):>12} ({pct(x.quantile(0.05))}–{pct(x.quantile(0.95))}) {pct(x.between(*ci(broad)).mean()):>13} '
              f'{pct(x.between(*ci(who)).mean()):>7} {pct(rr.prev_pt.median()):>10}')

    print('\nWith rr_reinfection_treat raised (π as calibrated: median ' + f"{res.pi.median():.2f}" + '), at the same draws; prevalence 15+ 2020 ÷ the run at π')
    print(f'{"half-life":>10} {"rr_treat":>8} {"notif share median (5–95%)":>28} {"in broadened":>13} {"in WHO":>7} {"prev share":>10} {"prevalence ÷ at π":>18}')
    ref = res[res.rr_treat == 'pi'].set_index(['draw', 'half_life']).prevalence_2020
    for hl in [3.5, 6]:
        for rr in rr_treat:
            key = 'pi' if rr is None else rr
            x = res[(res.half_life == hl) & (res.rr_treat.astype(str) == str(key))]
            ratio = x.prevalence_2020.values/ref.loc[list(zip(x.draw, x.half_life))].values
            print(f'{hl:>8.1f} m {str(key):>8} {pct(x.notif_pt.median()):>12} ({pct(x.notif_pt.quantile(0.05))}–{pct(x.notif_pt.quantile(0.95))}) '
                  f'{pct(x.notif_pt.between(*ci(broad)).mean()):>13} {pct(x.notif_pt.between(*ci(who)).mean()):>7} {pct(x.prev_pt.median()):>10} '
                  f'{np.median(ratio):>10.3f} ({np.quantile(ratio, 0.05):.3f}–{np.quantile(ratio, 0.95):.3f})')
