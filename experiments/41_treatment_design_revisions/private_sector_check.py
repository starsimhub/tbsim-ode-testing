"""
Exp 41: could unnotified private-sector treatment close the gap in the previously treated share of notifications? The model's side of a
back-of-envelope check, before building anything.

If P unnotified courses happen per notified course, a fraction r_priv of them return to TB, and a fraction g of returns are later notified (as
previously treated), the share rises by about P × r_priv × g, with notifications held at the data. This script gives, from full runs at the
stage 1 draws meeting all three treatment targets:

- r: returns to TB per notified start (relapse, hidden failure, loss to follow-up not cured, recorded failure), the public sector's r_priv;
- g: previously treated starts other than immediate restarts after recorded failure ÷ returns other than recorded failure, the chance a return
  is notified again (new disease after cure and repeated returns included, as they would be for private returns).

Both over 2015–2019, when treatment has run for 20 years. The evidence on P and private outcomes is in methods/treatment/private_sector_notes.md.

    v4/.venv/bin/python experiments/41_treatment_design_revisions/private_sector_check.py > experiments/41_treatment_design_revisions/private_sector_check.out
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
window = (2015, 2019)


def run(args):
    theta, row = args
    nat, trend = sw.cb37.to_pars(theta)
    init, flagged = sw.cb32.untreated_equilibrium(nat)
    p = sw.cb32.model_pars(nat, trend)
    pi = p['rr_reinfection_treat']
    p['rr_reinfection_treat'] = pi + row['omega']*(1 - pi)
    st = fa.settle(p, sw.h, init, flagged, years=sw.cb32.settle_years, start=sw.cb32.start)
    table, flagged = fa.start_table(st)
    hk = [row[f'h_{y}'] for y in sw.knots]; mk = [row[f'mu_f_{y}'] for y in sw.knots]
    tx = fa.tx_options_v12(sw.h, c=row['c'], sigma=row['sigma'], kappa=row['kappa'], half_life=row['half_life']/12, mu0=row['mu0'],
                           mu_f=lambda y: float(np.interp(y, sw.knots, mk)), ltfu=lambda y: float(np.interp(y, sw.knots, hk)), ltfu_cure=sw.q)
    with warnings.catch_warnings():
        warnings.simplefilter('ignore')
        out = fa.run_cohort(p, sw.h, sw.cb32.start, sw.cb32.stop, table=table, share_flagged=flagged, tx=tx)
    sel = (out.year >= window[0] - 1e-9) & (out.year < window[1] + 1 - 1e-9)
    n = lambda x: float((x[sel]*out.population[sel]).sum()) # Counts (shares of the starting population) over the window
    dt = sw.h
    starts, starts_pt = n(out.tx_start), n(out.tx_start_pt)
    rec, hid = n(out.tx_fail_rec), n(out.tx_fail_hidden)
    relapse, lost_back = n(out.relapse*dt), n((out.ltfu - out.ltfu_cured)*dt)
    returns = relapse + hid + lost_back # Back to TB, not restarted at once
    t = fa.tx_targets_v13(out)
    return dict(draw=int(row['draw']), notif_pt=t['notif_pt'], r=(returns + rec)/starts, r_relapse=relapse/starts, r_hidden=hid/starts,
                r_lost=lost_back/starts, r_recorded=rec/starts, g=(starts_pt - rec)/returns)


if __name__ == '__main__':
    df = pd.read_csv(here / 'sweep_solves.csv')
    u = df[df.usable]
    ok = np.logical_and.reduce([u[k].between(*ci(d)) for k, d in tgt.items()])
    rows = u[ok]
    runs = set(pd.read_csv(here / 'sweep_runs.csv').draw)
    rows = rows[rows.draw.isin(runs)] # The draws meeting all three targets among stage 1's full runs
    post = sc.load(sw.exp40 / 'sweep_posterior.obj')
    with sw.sw40.pool() as pool:
        res = pd.DataFrame(pool.map(run, [(post.theta[int(r.post)], r.to_dict()) for _, r in rows.iterrows()], chunksize=2))
    res.to_csv(here / 'private_sector_check.csv', index=False)
    q = lambda s: f'{s.median():.3f} ({s.quantile(0.05):.3f}–{s.quantile(0.95):.3f})'
    print(f'{len(res)} full runs at stage 1 draws meeting all three treatment targets; 2015–2019; median (5–95%)')
    for k in ['notif_pt', 'r', 'r_relapse', 'r_hidden', 'r_lost', 'r_recorded', 'g']:
        print(f'  {k:11s} {q(res[k])}')
