"""
Experiment 49, diagnostic: why exp 49's posterior has 2–3 times exp 37's TB burden before 2010 (SUMMARY.md, "Trajectories"). Compares the two
posteriors over 1995–2015:

1. Which parameters go with a high 15+ prevalence in 1995, in each posterior (no new runs).
2. Treatment per prevalent case, 1995–2015: true-TB starts (notified, and unnotified in exp 49) per person with TB, and the share cured by a start.
3. At the 200 draws of exp 49's trajectories, the same draws with unnotified treatment switched off from 1995 (exp 46's draw(unnotified=False)):
   how far unnotified treatment lowers prevalence by 2015 and 2020, with everything before 1995 unchanged.

Run from the repo root (laptop, 4 workers; about 2 minutes):

    EXP49_RUN=_moved0.9999_max100 PYTHONPATH=v4 v4/.venv/bin/python experiments/49_smc_v14/compare37.py
"""
import os
import importlib.util
import numpy as np
import pandas as pd
import sciris as sc

here = sc.thispath(__file__)
spec = importlib.util.spec_from_file_location('r49', here / 'run.py')
r49 = importlib.util.module_from_spec(spec)
spec.loader.exec_module(r49)
r46, RUN = r49.r46, r49.RUN
e37 = r46.e37
years = [1995, 2000, 2005, 2010, 2015, 2020]


def lg(v):
    v = np.asarray(v, dtype=float)
    return np.log(v) if (v > 0).all() else v


def wcorr(x, y, w):
    """ Weighted correlation """
    w = w/w.sum()
    mx, my = (w*x).sum(), (w*y).sum()
    return float((w*(x - mx)*(y - my)).sum()/np.sqrt((w*(x - mx)**2).sum()*(w*(y - my)**2).sum()))


def correlates():
    """ Correlation of log 15+ prevalence in 1995 with each parameter (log where positive), in each posterior """
    from tbode4 import private
    D = sc.load(here / f'summary_figdata{RUN}.obj')
    th = pd.DataFrame(D.theta)
    O = pd.DataFrame(D.outs, columns=list(D.out_keys))
    tau = 1 - r49.r48.x_u*th.f
    th['P_true'] = tau/0.45*np.array([private.p_t(np.array([2010.0]), u, a, b)[0] for u, a, b in zip(th.u_pre, th.r2019, th.r2024)]) # Unnotified true-TB courses per notification, 2010
    y = np.log(O.prevalence_15plus_1995.values)
    c49 = pd.Series({k: wcorr(lg(th[k]), y, np.ones(len(y))) for k in th.columns})
    rows = []
    th37, w37, p37 = [], [], []
    for part in ['real', 'real_seed2']:
        r = sc.load(e37 / f'{part}.obj')
        ok = np.isfinite(r.outs[:, list(r.out_keys).index('prevalence_15plus_1995')]) & (r.weights > 0)
        th37.append(r.theta[ok]); w37.append(r.weights[ok]/r.weights[ok].sum()); p37.append(r.outs[ok, list(r.out_keys).index('prevalence_15plus_1995')])
    th37 = pd.DataFrame(np.vstack(th37), columns=r46.cb.names)
    w37, p37 = np.concatenate(w37), np.concatenate(p37)
    th37['efficacy_2010'] = th37.efficacy_1995 + (2010 - 1995)/(2024 - 1995)*th37.efficacy_frac*(0.95 - th37.efficacy_1995)
    c37 = pd.Series({k: wcorr(lg(th37[k]), np.log(p37), w37) for k in th37.columns})
    for k in sorted(set(c49.index) | set(c37.index), key=lambda k: -max(abs(c49.get(k, 0)), abs(c37.get(k, 0)))):
        rows.append(dict(parameter=k, exp49=c49.get(k, np.nan), exp37=c37.get(k, np.nan)))
    med = dict(prev15_1995_exp49=1e5*np.median(O.prevalence_15plus_1995), prev15_1995_exp37=1e5*r49.wquantile(p37, w37, 0.5),
               efficacy_2010_exp37=r49.wquantile(th37.efficacy_2010.values, w37, 0.5), efficacy_1995_exp37=r49.wquantile(th37.efficacy_1995.values, w37, 0.5),
               c_exp49=float(np.median(th.alpha*0.95)), P_true_exp49=float(np.median(th.P_true)))
    return pd.DataFrame(rows), med


def yearly_tx(sr, years=range(1995, 2041)):
    """ Exp 49: true-TB starts per person with TB (all ages) by calendar year, notified and unnotified, and 15+ prevalence """
    year, dt = sr.year, sr.dt
    prev = np.asarray(sr.prevalence, dtype=float)
    rows = []
    for y in years:
        i = int(np.argmin(np.abs(year - y)))
        ins = (year >= y - 1e-9) & (year < y + 1 - 1e-9)
        tot = lambda x: float(x[ins].sum()/(ins.sum()*dt))
        p = float(prev[ins].mean())
        rows.append(dict(year=y, prev_15=1e5*sr.prev_15[i], prevalence=1e5*prev[i], notified_per_case=tot(sr.tx_start)/p, unnotified_per_case=tot(sr.unnotified)/p,
                         incidence=1e5*tot(sr.first), mortality=1e5*tot(sr.deaths)))
    return rows


def counterfactual(n=100, seed=49):
    """ The trajectories' 200 draws (same selection as run.py's trajectories()), with and without unnotified treatment """
    rng = np.random.default_rng(seed)
    jobs = []
    for s in [1, 2]:
        r = sc.load(here / f'smc_seed{s}{RUN}.obj')
        for i in rng.choice(len(r.z), n, replace=False):
            x = r49.space.from_unit(r.z[i])
            jobs += [((s, int(i), 'base'), x, dict(keep=True)), ((s, int(i), 'no_unnotified'), x, dict(keep=True, unnotified=False))]
    res = r46.run_jobs(jobs, n=4, log_every=50)
    rows = []
    for q in res:
        if q.status == 'ok':
            rows += [dict(seed=q.i[0], draw=q.i[1], arm=q.i[2], **row) for row in yearly_tx(q.series)]
    return pd.DataFrame(rows), {q.i: q.status for q in res}


def exp37_tx():
    """ Exp 37's trajectories (200 weighted draws per seed): true treatment starts per person with TB, and efficacy, at each draw """
    out = []
    for part in ['real', 'real_seed2']:
        t = pd.read_csv(e37 / f'{part}_trajectories.csv')
        d = pd.read_csv(e37 / f'{part}_draws.csv')
        t = t.merge(d[['index', 'over_detection', 'efficacy_1995', 'efficacy_frac']].drop_duplicates('index'), on='index')
        t['part'] = part
        out.append(t)
    t = pd.concat(out, ignore_index=True)
    t['notified_per_case'] = t.notifications/(1 + t.over_detection)/t.prevalence # Its trajectories' notifications are reported, × (1 + over-detection) (exp 32's trajectory())
    t['efficacy'] = t.efficacy_1995 + np.clip((t.year - 1995)/(2024 - 1995), 0, 1)*t.efficacy_frac*(0.95 - t.efficacy_1995)
    return t


def main():
    q = lambda v: f'{np.median(v):.3g} ({np.percentile(v, 2.5):.3g}–{np.percentile(v, 97.5):.3g})'
    L = ['Exp 49 diagnostic: exp 49 against exp 37 over 1995–2015 (compare37.py)']
    cor, med = correlates()
    L += ['\n1. 15+ prevalence in 1995, per 100,000: exp 49 median %.0f, exp 37 %.0f (IMIS-weighted)' % (med['prev15_1995_exp49'], med['prev15_1995_exp37']),
          'Correlation with log prevalence in 1995 (parameters on a log scale where positive; exp 37 weighted). P_true: exp 49\'s unnotified true-TB courses per notification, 2010',
          cor.head(14).to_string(index=False, float_format=lambda v: f'{v:.2f}'),
          f"Cure-track share of a notified course: exp 49 c = α × 0.95, median {med['c_exp49']:.2f}; exp 37's efficacy, median {med['efficacy_1995_exp37']:.2f} in 1995 and {med['efficacy_2010_exp37']:.2f} in 2010"]
    cf, status = counterfactual()
    cf.to_csv(here / f'compare37_counterfactual{RUN}.csv', index=False)
    t37 = exp37_tx()
    L += [f'\n2. True-TB treatment starts per person with TB (all ages) per year: median (95%) over draws; exp 49 at {cf[cf.arm == "base"].groupby(["seed", "draw"]).ngroups} draws, exp 37 at 400']
    rows = []
    for y in years[1:]:
        b = cf[(cf.arm == 'base') & (cf.year == y)]
        e = t37[t37.year == y]
        rows.append(dict(year=y, exp49_notified=q(b.notified_per_case), exp49_unnotified=q(b.unnotified_per_case), exp49_total=q(b.notified_per_case + b.unnotified_per_case),
                         exp37_notified=q(e.notified_per_case), exp37_efficacy=q(e.efficacy)))
    L += [pd.DataFrame(rows).to_string(index=False)]
    L += ['\n3. Unnotified treatment switched off from 1995 at the same draws: 15+ prevalence per 100,000, median (95%), and the ratio without ÷ with']
    rows = []
    piv = cf.pivot_table(index=['seed', 'draw', 'year'], columns='arm', values='prev_15').dropna().reset_index()
    for y in years:
        p = piv[piv.year == y]
        rows.append(dict(year=y, with_unnotified=q(p.base), without=q(p.no_unnotified), ratio=q(p.no_unnotified/p.base),
                         exp37=q(t37[t37.year == y]['prev_15+'])))
    L += [pd.DataFrame(rows).to_string(index=False)]
    b = piv[piv.year == 1995]
    L += [f'Fall in 15+ prevalence, 1995 → 2020, as 2020 ÷ 1995: exp 49 {q(piv[piv.year == 2020].base.values/b.base.values)}; '
          f'exp 49 without unnotified treatment {q(piv[piv.year == 2020].no_unnotified.values/b.no_unnotified.values)}; '
          f'exp 37 {q(t37[t37.year == 2020].sort_values(["part", "index"])["prev_15+"].values/t37[t37.year == 1995].sort_values(["part", "index"])["prev_15+"].values)}',
          f'Runs not ok: {sum(v != "ok" for v in status.values())} of {len(status)}']
    text = '\n'.join(L)
    sc.savetext(here / f'compare37{RUN}.out', text)
    print(text)


if __name__ == '__main__':
    main()
