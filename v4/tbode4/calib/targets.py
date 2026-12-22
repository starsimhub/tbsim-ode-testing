"""
The calibration's 17 targets, their likelihood and their intervals.

Each target is a dict with a `kind`: 'binomial' (x successes of n, the survey's counts), 'beta' (Beta(a, b)) or 'lognormal' (a central value and a
log-scale sigma). A 'max' makes values above it impossible. The targets are for pulmonary, HIV-negative TB in India (CONVENTIONS.md 11):

- **eight from tb_LAI_TPT's set,** restricted to that disease (exps 36-37), with Prev_to_Notif read against 2019's pulmonary notifications;
- **two progression targets** from the cohort data (ProgressionY1, ProgressionRatio);
- **Notif_Ratio,** notifications 2024 / 2015 (v14, decision 16);
- **four on treatment:** recorded failure, relapse within 12 months, eta (hidden failure among apparent successes), and the previously treated
  share of notifications, broadened to span WHO's 15.5% of notifications and the survey's 26.5% of prevalent TB (exp 51);
- **two on the fall in burden from 2005 to 2015** (exp 50).
"""
import numpy as np
import sciris as sc
from scipy import stats

__all__ = ['targets', 'target_keys', 'interval', 'centre', 'loglik', 'target_ll', 'dirichlet_marginals', 'target_titles', 'adjust', 'targets_used']

# Means and data sigmas are tb_LAI_TPT's (hm_common.calibration_sigmas, real_targets.csv); the five means marked below are exp 37's recomputed
# values for pulmonary, HIV-negative TB (experiments/37_notif2019_coverage_bound/targets.csv)
targets = sc.objdict(
    prevalence        = dict(kind='binomial', x=77, n=24815),                       # 2020 survey, 15+ (point)
    prop_asymptomatic = dict(kind='binomial', x=123, n=188),                        # 2020 survey
    prev_to_inc       = dict(kind='lognormal', mean=2.095139344614857, sigma=0.1356),    # Prevalence 2020 / incidence 2020 (exp 37)
    mort_to_inc       = dict(kind='lognormal', mean=0.11223344556677892, sigma=0.1271),  # Mortality 2024 / incidence 2024 (exp 37)
    # Prevalence 2020 / notifications 2019: pulmonary new and relapse (exp 37), rescaled to include previously treated cases (v14, decision 9)
    prev_to_notif     = dict(kind='lognormal', mean=2.5618639388349806*1_682_410/1_911_812, sigma=0.1247),
    inc_ratio         = dict(kind='lognormal', mean=0.8114645227142936, sigma=0.1119),   # Incidence 2024 / 2015 (exp 37)
    mort_ratio        = dict(kind='lognormal', mean=0.7322306130889923, sigma=0.1204),   # Mortality 2024 / 2015 (exp 37)
    prev_2040_ratio   = dict(kind='lognormal', mean=0.8064319874724902, sigma=0.1901),   # Prevalence 2040 / 2020 (tb_LAI_TPT's anchor)
    ProgressionY1     = dict(kind='lognormal', mean=0.0523, sigma=0.094),
    ProgressionRatio  = dict(kind='lognormal', mean=0.663, sigma=0.071),
    notif_ratio       = dict(kind='lognormal', mean=1.42, sigma=0.10),              # Notifications 2024 / 2015 (v14, decision 16)
    recorded_failure  = dict(kind='beta', a=11, b=2034),                            # Recorded failures of courses started 2019-2023 (WHO)
    relapse_12        = dict(kind='beta', a=6, b=78),                               # Relapse within 12 months of an apparent cure
    eta               = dict(kind='beta', a=2.5, b=60),                             # Hidden failure among apparent successes
    notif_pt          = dict(kind='beta', a=15.5, b=59.5),                          # Previously treated share of notifications, 2019; broadened (exp 51): median 20.4%, 95% 12.4-30.5%
    inc_ratio_2005    = dict(kind='lognormal', mean=170.3/215.6, sigma=0.137, max=1.0), # Incidence 2015 / 2005; zero likelihood above 1 (exp 50)
    mort_ratio_2005   = dict(kind='lognormal', mean=21.2/38.8, sigma=0.137),        # TB mortality 2015 / 2005 (exp 50)
)
target_keys = list(targets)

target_titles = dict( # Plain titles for figures, with each target's years; treatment targets are over courses started 2019-2023
    prevalence='Prevalence, 15+, 2020', prop_asymptomatic='Asymptomatic share of prevalent TB, 15+, 2020',
    prev_to_inc='Prevalence 2020 / incidence 2020', mort_to_inc='TB mortality 2024 / incidence 2024',
    mort_to_prev='TB mortality 2019-2021 / prevalence 15+ 2020',
    prev_to_notif='Prevalence 2020 / notifications 2019', inc_ratio='Incidence 2024 / 2015', mort_ratio='TB mortality 2024 / 2015',
    prev_2040_ratio='Prevalence 2040 / 2020', ProgressionY1='Progression within 1 year', ProgressionRatio='Progression 1 year / 10 years',
    notif_ratio='Notifications 2024 / 2015', recorded_failure='Recorded failure, share of courses', relapse_12='Relapse within 12 months of cure',
    eta='Hidden failure among apparent successes', notif_pt='Previously treated share of notifications, 2019',
    inc_ratio_2005='Incidence 2015 / 2005', mort_ratio_2005='TB mortality 2015 / 2005')


def interval(t, p=0.95):
    """ A target's central interval, by default 95% """
    lo, hi = (1 - p)/2, (1 + p)/2
    if t['kind'] == 'dirichlet': # Per key, from the Beta marginals
        return {k: interval(m, p) for k, m in dirichlet_marginals(t).items()}
    if t['kind'] == 'binomial':
        dist = stats.beta(t['x'] + 1, t['n'] - t['x'] + 1)
    elif t['kind'] == 'beta':
        dist = stats.beta(t['a'], t['b'])
    else:
        return t['mean']*np.exp(stats.norm.ppf(lo)*t['sigma']), t['mean']*np.exp(stats.norm.ppf(hi)*t['sigma'])
    return float(dist.ppf(lo)), float(dist.ppf(hi))


def centre(t):
    """ A target's central value: the observed share, the Beta median, or the lognormal's mean; for a Dirichlet, one per key """
    if t['kind'] == 'dirichlet':
        a = np.asarray(t['alpha'], dtype=float)
        return dict(zip(t['keys'], a/a.sum()))
    if t['kind'] == 'binomial':
        return t['x']/t['n']
    if t['kind'] == 'beta':
        return float(stats.beta(t['a'], t['b']).median())
    return t['mean']


def _dirichlet_ll(t, xv):
    """
    A Dirichlet target's log-likelihood at the model's shares `xv`, in the order of t['keys'] (exp 53). The shares are renormalised to sum to 1,
    which they do already up to rounding, since SciPy requires it exactly. alpha = (effective cohort) x (the observed shares).
    """
    xv = np.asarray(xv, dtype=float)
    if not np.all(np.isfinite(xv)) or np.any(xv <= 0):
        return -np.inf
    return float(stats.dirichlet.logpdf(xv/xv.sum(), t['alpha']))


def dirichlet_marginals(t):
    """ A Dirichlet target's Beta marginals, one per key: Beta(alpha_k, alpha_0 - alpha_k) """
    a = np.asarray(t['alpha'], dtype=float)
    return {k: dict(kind='beta', a=float(ak), b=float(a.sum() - ak)) for k, ak in zip(t['keys'], a)}


def target_ll(t, x):
    """ One target's log-likelihood term at the model's value x (a sequence over t['keys'] for a Dirichlet target) """
    if t['kind'] == 'dirichlet':
        return _dirichlet_ll(t, x)
    if not np.isfinite(x) or x <= 0 or ('max' in t and x > t['max']):
        return -np.inf
    if t['kind'] == 'binomial':
        return float(stats.binom.logpmf(t['x'], t['n'], min(x, 1 - 1e-12)))
    if t['kind'] == 'beta':
        return float(stats.beta.logpdf(x, t['a'], t['b']))
    return float(-0.5*((np.log(t['mean']) - np.log(x))/t['sigma'])**2 - np.log(t['sigma']*np.sqrt(2*np.pi)))


_used = [targets] # The targets in use: `targets` unless an experiment replaces them with calib.set_targets()


def targets_used():
    """ The targets in use, which `loglik()` and so every draw and SMC point take (`calib.set_targets()` replaces them) """
    return _used[0]


def _set_used(tg):
    """ Replace them; `calib.set_targets()` is the way in, since it also updates the keys each point keeps """
    _used[0] = tg


def loglik(v, tg=None):
    """ The log-likelihood of a draw's target values (-inf if any is missing or impossible). tg: the targets to use (default: those in use) """
    total = 0.0
    for k, t in (_used[0] if tg is None else tg).items():
        if t['kind'] == 'dirichlet': # Exp 53: several of the draw's values at once, named by t['keys']
            ll = _dirichlet_ll(t, [v.get(kk, np.nan) for kk in t['keys']])
            if not np.isfinite(ll):
                return -np.inf
            total += ll
            continue
        x = v.get(k, np.nan)
        if not np.isfinite(x) or x <= 0 or ('max' in t and x > t['max']):
            return -np.inf
        if t['kind'] == 'binomial':
            total += stats.binom.logpmf(t['x'], t['n'], min(x, 1 - 1e-12))
        elif t['kind'] == 'beta':
            total += stats.beta.logpdf(x, t['a'], t['b'])
        else:
            total += -0.5*((np.log(t['mean']) - np.log(x))/t['sigma'])**2 - np.log(t['sigma']*np.sqrt(2*np.pi))
    return float(total)


def adjust(t, x):
    """
    The previously treated share of notifications as compared with its target, for the arms that change how it is counted (exp 51); the model's own
    share is kept as `notif_pt_model`. Arm 3 and arm 0 leave it unchanged.

    - **Arm 1 (r):** over-detected notifications are counted, a share g = r x pt of them previously treated: (PT + g (N_rep - N)) / N_rep.
    - **Arm 2 (q):** notifications record a share q of previous treatment.
    """
    t = dict(t)
    pt = t.get('notif_pt', np.nan)
    t['notif_pt_model'] = pt
    if 'r' in x:
        rps = t['reported_per_start_2019'] # Reported notifications / true notified starts
        t['notif_pt'] = (pt + x['r']*pt*(rps - 1))/rps
    if 'q' in x:
        t['notif_pt'] = x['q']*pt
    return t
