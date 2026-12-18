"""
Exp 53's own changes to `tbode4.calib`: the parameters it adds, and the likelihood on WHO's recorded treatment outcomes that replaces the
`recorded_failure` target.

- `Space53(arm)`: exp 51's arm 3 (30 parameters) plus mu_f as a fraction v of the deaths rule's limit and h at four knot years (arm 1, 35);
  arm 2 adds the sectors' clinically diagnosed odds ratio and x_u (37).
- `targets53()`: the 16 targets that stay, a Dirichlet on WHO's four recorded outcome shares over cohorts started 2019-2023, and Beta targets
  on the lost share in 1999, 2003 and 2014, all at an effective cohort of 2,000.
- `set_up(arm)` installs both, and must run before a pool is forked.
"""
import numpy as np
import pandas as pd
import sciris as sc
from tbode4 import calib

__all__ = ['n_eff', 'x_pub', 'new_prior', 'arm2_prior', 'x_priv_from_or', 'or_from_x_priv', 'Space53', 'who_shares', 'who_lost',
           'targets53', 'titles53', 'set_up']

n_eff = 2000.0  # The effective cohort behind every outcome target: what `recorded_failure`, Beta(11, 2034), already assumed
x_pub = 0.30    # The public sector's clinically diagnosed share, held fixed; only the sectors' ratio is identified (f absorbs the level)

# The parameters exp 53 adds, as (kind, lo, hi) with kind 'uniform' or 'log'
new_prior = sc.objdict(
    v_mu  = ('uniform', 0.0, 1.0),  # mu_f = v x its deaths-rule limit, so the rule holds by construction (calib.mu_f_limit)
    h1999 = ('log', 0.158, 1.42),   # Loss to follow-up at the knot years, the solved values divided and multiplied by 3. Log scales: they
    h2003 = ('log', 0.049, 0.44),   # span more than an order of magnitude. Deliberately generous: the lost-share targets set h, and the
    h2014 = ('log', 0.039, 0.35),   # priors only have to avoid binding. No monotonicity is imposed, since the targets impose the fall
    h2023 = ('log', 0.013, 0.12),
)
arm2_prior = sc.objdict(
    or_sector = ('uniform', 3.5, 6.8),  # The clinically diagnosed odds ratio between sectors (the review's range; 4.33 at v14's fixed shares)
    x_u       = ('uniform', 0.84, 1.0), # The clinically diagnosed share of unnotified private courses (the review's 0-16% confirmed)
)
h_knot_years = [1999, 2003, 2014, 2023]


def x_priv_from_or(r, pub=x_pub):
    """ The private sector's clinically diagnosed share from its odds ratio against the public sector's """
    o = r*pub/(1 - pub)
    return float(o/(1 + o))


def or_from_x_priv(priv, pub=x_pub):
    """ The odds ratio the two shares give (4.33 at v14's 0.30 and 0.65) """
    return float((priv/(1 - priv))/(pub/(1 - pub)))


class Space53(calib.Space):
    """ Exp 51's arm 3 plus exp 53's parameters: arm 1 adds mu_f and h's four knots, arm 2 the sectors' odds ratio and x_u """

    def __init__(self, arm=1):
        if arm not in [1, 2]:
            errormsg = f"Exp 53's arm must be 1 or 2, not {arm}"
            raise ValueError(errormsg)
        extra = sc.objdict(new_prior)
        if arm == 2:
            extra.update(arm2_prior)
        super().__init__(arm=3, extra=extra) # Exp 51's adopted arm: unnotified private treatment before 1995 (rho94)
        self.exp_arm = arm

    def __repr__(self):
        return f'Space53(arm={self.exp_arm}): {len(self.names)} parameters'

    def finalise(self, x):
        """ h as a dict over its knot years, and the private sector's share from the calibrated odds ratio """
        x['h_knots'] = {y: x[f'h{y}'] for y in h_knot_years}
        if 'or_sector' in x:
            x['x_priv'] = x_priv_from_or(x['or_sector'])
        return x


def _who():
    """ WHO's recorded outcomes for India, adjusted as exp 35 extracted them (shares of evaluated new and relapse cases) """
    return pd.read_csv(calib.model.datadir / 'outcomes_all_new.csv').set_index('year')


def who_shares(years=None):
    """ The four recorded shares averaged over cohorts started in `years` (default: exp 53's window, 2019-2023), in the model's key order """
    s = _who().loc[list(years if years is not None else calib.model.window), ['died_adj', 'lost_adj', 'failed_adj']].mean()
    return dict(recorded_success=float(1 - s.sum()), recorded_failure=float(s.failed_adj), recorded_died=float(s.died_adj),
                recorded_lost=float(s.lost_adj))


def who_lost(year):
    """ The recorded lost share of cohorts started in `year` """
    return float(_who().loc[year, 'lost_adj'])


def targets53(n=n_eff):
    """
    Exp 53's targets: exp 51's 16 that stay, a Dirichlet on the four recorded shares over 2019-2023, and a Beta on the lost share at each of
    h's three earlier knots. `recorded_failure` goes, since the Dirichlet's failed component replaces it: Beta(11, 2034) against a marginal of
    Beta(10.8, 1989.2), the same target to three decimal places
    """
    tg = {k: v for k, v in calib.targets.items() if k != 'recorded_failure'}
    sh = who_shares()
    keys = ('recorded_success', 'recorded_failure', 'recorded_died', 'recorded_lost')
    tg['recorded_outcomes'] = dict(kind='dirichlet', keys=keys, alpha=tuple(n*sh[k] for k in keys))
    for y in calib.model.lost_knots:
        p = who_lost(y)
        tg[f'lost_{y}'] = dict(kind='beta', a=n*p, b=n*(1 - p))
    return tg


def titles53():
    """ Titles for the targets, for tables and figures """
    t = dict(calib.target_titles)
    t.pop('recorded_failure', None)
    t['recorded_outcomes'] = 'Recorded outcomes of courses started 2019-2023'
    t.update({f'lost_{y}': f'Lost to follow-up, courses started {y}' for y in calib.model.lost_knots})
    t.update(recorded_success='Recorded success, share of courses', recorded_failure='Recorded failure, share of courses',
             recorded_died='Recorded died, share of courses', recorded_lost='Recorded lost, share of courses')
    return t


def set_up(arm=1, n=n_eff):
    """ Install exp 53's space and targets. Call it at import, before a pool is forked, so its workers inherit them """
    sp = calib.set_space(Space53(arm))
    kept = calib.set_targets(targets53(n))
    return sc.objdict(space=sp, kept=kept)
