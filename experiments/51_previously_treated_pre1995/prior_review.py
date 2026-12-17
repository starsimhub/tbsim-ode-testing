"""
Exp 51, prior review: each calibrated parameter's prior (median and 95% interval), and where exp 50's posteriors sit against its bounds.
"Against a bound": the posterior's share in the outermost 5% of the prior's mass at each end (5% = no pull). From exp 50's saved SMC runs; no model runs.
"""
import numpy as np
import pandas as pd
import sciris as sc
import importlib.util
from scipy import stats

here = sc.thispath(__file__)
e50 = here.parent / '50_private_treatment'
spec = importlib.util.spec_from_file_location('a50', e50 / 'analysis.py')
a50 = importlib.util.module_from_spec(spec)
spec.loader.exec_module(a50)
m = a50.m

arms = [0, 1, 3, 4]
sp0 = m.Space(0)
names = sp0.names


def prior_q(name, arm, q):
    """ Prior quantile q of a parameter in an arm (through the arm's unit-cube map) """
    sp = m.Space(arm)
    z = np.full(len(sp.names), 0.5)
    z[sp.names.index(name)] = q
    return sp.from_unit(z)[name]


rows = []
for arm in arms:
    P = a50.posterior(arm)
    Z = P.z
    for j, k in enumerate(P.names):
        if k == 'delta':
            continue
        z = Z[:, j]
        rows.append(dict(arm=arm, name=k, prior_med=prior_q(k, arm, 0.5), prior_lo=prior_q(k, arm, 0.025), prior_hi=prior_q(k, arm, 0.975),
                         bound_lo=prior_q(k, arm, 0.0), bound_hi=prior_q(k, arm, 1.0),
                         post_med=float(np.median(P.theta[k])), post_lo=float(np.percentile(P.theta[k], 2.5)), post_hi=float(np.percentile(P.theta[k], 97.5)),
                         at_lo=float(np.mean(z < 0.05)), at_hi=float(np.mean(z > 0.95)), z_med=float(np.median(z))))
df = pd.DataFrame(rows)
df.to_csv(here / 'prior_review.csv', index=False)
with pd.option_context('display.float_format', '{:.3g}'.format, 'display.width', 250, 'display.max_rows', 500):
    txt = df.to_string(index=False)
(here / 'prior_review.out').write_text(txt)
print(txt)
