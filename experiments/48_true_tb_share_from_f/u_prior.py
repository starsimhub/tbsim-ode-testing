"""
Exp 48: u_pre's prior with the true-TB share of private diagnoses taken out.

Reruns the private-sector review's drug-sales Monte Carlo for 2010-2015 (methods/treatment/claude_science/private_sector_review.md,
Tables A-B and "From yearly estimates to the prior"): first as the review ran it, with the true-TB share tau ~ U(0.3, 0.6), to check it
reproduces u_pre's prior (median 0.55, 95% 0.39-0.72); then with tau held at its midpoint, 0.45, since the proposed model takes tau from f (exp 48, arm 2).
u_pre is summarised as the review does (mean of the yearly medians and of the yearly 2.5th and 97.5th percentiles) and matched by a Beta.
"""
import numpy as np
import scipy.stats as st
import scipy.optimize as so
import sciris as sc

n = 400_000
years = { # year: (private sales, millions of patient-months, or None for Wells 2011's 2008-09 volume; private notifications; all notifications)
    2010: (None, 35_025, 1_522_147),
    2011: (None, 3_970, 1_515_872),
    2012: (None, 3_533, 1_467_585),
    2013: (18.1, 85_439, 1_415_617),
    2014: (17.8, 194_992, 1_683_915),
    2015: (17.6, 184_802, 1_740_435),
}


def u_pre_summary(tau=None, seed=1):
    """ The review's summary of u_pre: mean over 2010-2015 of the yearly median and 95% interval; tau=None draws it from U(0.3, 0.6) """
    rng = np.random.default_rng(seed)
    course = rng.uniform(2, 6, n) # Course length (months), common to every year
    tau = rng.uniform(0.3, 0.6, n) if tau is None else np.full(n, tau)
    q = []
    for sales, priv, total in years.values():
        months = rng.uniform(13.9, 18.6, n) if sales is None else sales*np.exp(rng.normal(0, 0.07, n))
        used = priv*rng.uniform(4, 6, n)/1e6 # Patient-months of notified private patients buying their own drugs (all, to 2015)
        p = tau*(months - used)/course*1e6/total
        q.append(np.percentile(p/(1 + p), [50, 2.5, 97.5]))
    return np.mean(q, axis=0)


def beta_match(med, lo, hi):
    """ The Beta whose median and 95% interval are closest to the given ones (least squares), as for v14's Beta(18.5, 15) """
    def loss(lab):
        d = st.beta(*np.exp(lab))
        return (d.median() - med)**2 + (d.ppf(0.025) - lo)**2 + (d.ppf(0.975) - hi)**2
    return np.exp(so.minimize(loss, np.log([18, 15]), method='Nelder-Mead').x)


if __name__ == '__main__':
    out = sc.objdict()
    lines = []
    for label, tau in [('review, tau ~ U(0.3, 0.6)', None), ('tau from f, held at 0.45', 0.45)]:
        med, lo, hi = u_pre_summary(tau)
        a, b = beta_match(med, lo, hi)
        d = st.beta(a, b)
        out[label] = dict(median=med, lo=lo, hi=hi, a=a, b=b)
        lines.append(f'{label}: u_pre median {med:.3f}, 95% {lo:.3f}-{hi:.3f}; Beta({a:.1f}, {b:.1f}): median {d.median():.3f}, 95% {d.ppf(0.025):.3f}-{d.ppf(0.975):.3f}')
    d = st.beta(18.5, 15)
    lines.append(f'v14 prior Beta(18.5, 15): median {d.median():.3f}, 95% {d.ppf(0.025):.3f}-{d.ppf(0.975):.3f}')
    text = '\n'.join(lines)
    print(text)
    sc.savetext('u_prior.out', text)
    sc.save('u_prior.obj', out)
