"""
Exp 50 follow-up: what counting over-detected notifications (false positives) in the previously treated share's denominator would do.

The model's share is previously treated starts ÷ true notified starts (2019); the data's is of reported notifications, which the model puts at
true starts × (1 + od). If a share g of false positives is reported as previously treated, the comparable model share is
(pt + g od) ÷ (1 + od). This recomputes the notif_pt target term that way, with no rerun, and
1. reweights each arm's posterior by the change in that term (importance weights; ESS = effective draws left);
2. re-scores the lever runs from arm 0's best point (f held at the best point's value).
od is od(f, 2019.5), the mid-year value; g = pt gives no change.
"""
import sys
import numpy as np
import pandas as pd
import sciris as sc
import importlib.util

here = sc.thispath(__file__)
spec = importlib.util.spec_from_file_location('a50', here / 'analysis.py')
a50 = importlib.util.module_from_spec(spec)
spec.loader.exec_module(a50)
import tbode4

gs = [0.0, 0.05, 0.10, 0.20]
show_theta = ['alpha', 'sigma', 'kappa', 'half_life', 'tx_covg_2024', 'tx_covg_2010_frac', 'f', 'u_pre', 'zeta']
show_out = ['notif_pt', 'relapse_12', 'prev_to_notif', 'inc_ratio_2005', 'mort_ratio_2005', 'notif_ratio']


def adjusted(pt, od, g):
    return (pt + g*od)/(1 + od)


def wq(x, w, q=0.5):
    o = np.argsort(x)
    c = np.cumsum(w[o])/w.sum()
    return float(x[o][np.searchsorted(c, q)])


def posteriors():
    rows = []
    for arm in a50.m.arms:
        P = a50.posterior(arm)
        od = tbode4.od_t(P.theta['f'], 2019.5)
        base = P.terms['notif_pt']
        for g in [None] + gs:
            if g is None:
                lw, adj = np.zeros(len(base)), P.out['notif_pt']
            else:
                adj = adjusted(P.out['notif_pt'], od, g)
                lw = np.array([a50.target_ll('notif_pt', v) for v in adj]) - base
            w = np.exp(lw - lw.max())
            row = dict(arm=arm, g='model as run' if g is None else g, ess=round(float(w.sum()**2/(w**2).sum())), od_2019=wq(od, w),
                       adj_notif_pt=wq(adj, w))
            row.update({k: wq(P.theta[k], w) for k in show_theta if k in P.theta})
            row.update({k: wq(P.out[k], w) for k in show_out})
            rows.append(row)
    return pd.DataFrame(rows)


def levers():
    df = pd.read_csv(here / 'levers.csv')
    x0, _ = a50.best_point(0)
    od = float(tbode4.od_t(x0['f'], 2019.5))
    rows = []
    for g in [None] + gs:
        d = df[df.lever.isin(['best', 'alpha', 'sigma', 'kappa', 'zeta', 'tx_covg_2024', 'combo'])].copy() if 'combo' in set(df.lever) else df[df.lever.isin(['best', 'alpha', 'sigma', 'kappa', 'zeta', 'tx_covg_2024'])].copy()
        if g is None:
            d['adj_notif_pt'] = d.notif_pt
            d['ll_adj'] = d.loglik
        else:
            d['adj_notif_pt'] = adjusted(d.notif_pt, od, g)
            d['ll_adj'] = d.loglik - d.ll_notif_pt + np.array([a50.target_ll('notif_pt', v) for v in d.adj_notif_pt])
        d['dll'] = d.ll_adj - float(d.ll_adj[d.lever == 'best'].iloc[0])
        d['g'] = 'model as run' if g is None else g
        rows.append(d[['g', 'lever', 'value', 'notif_pt', 'adj_notif_pt', 'relapse_12', 'inc_ratio_2005', 'mort_ratio_2005', 'prev_to_notif', 'dll']])
    return pd.concat(rows), od, x0['f']


if __name__ == '__main__':
    pd.set_option('display.width', 250)
    pd.set_option('display.max_rows', 500)
    fmt = '{:.3g}'.format
    rw = posteriors()
    rw.to_csv(here / 'false_positives_posteriors.csv', index=False)
    lv, od0, f0 = levers()
    lv.to_csv(here / 'false_positives_levers.csv', index=False)
    with pd.option_context('display.float_format', fmt):
        out = ['Previously treated share with false positives in the denominator: (pt + g od) ÷ (1 + od), od at mid-2019; data 0.154 (0.125–0.186)',
               '\n1. Posteriors reweighted by the change in the notif_pt term (weighted medians; ESS of ~2000 draws)', rw.to_string(index=False),
               f'\n2. Lever runs from arm 0\'s best point (f = {f0:.3f}, od 2019 = {od0:.3f}); dll = log-likelihood change against the best point under the same g',
               lv.to_string(index=False)]
    txt = '\n'.join(out)
    (here / 'false_positives.out').write_text(txt)
    print(txt)
