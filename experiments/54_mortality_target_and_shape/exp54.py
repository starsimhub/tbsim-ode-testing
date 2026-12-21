"""
Exp 54's own changes to the adopted model (`tbode4.calib.use_calibrated_inputs`, exp 53's arm 2): a mortality / prevalence target in place of
Mort_to_Inc, and an exponential rather than linear fall in the untreated TB death rate. Neither adds a parameter.

- `mort_to_prev()`: the new target, WHO's HIV-negative pulmonary-scaled TB deaths averaged over the survey's field period, divided by the
  survey's 15+ prevalence. log-Normal, sigma covering WHO's bounds and the survey's sampling error.
- `Space54(shape)`: the adopted space, with `sym_dead_shape` carried as a fixed value rather than a parameter.
- `set_up(arm)`: installs the space and targets for one of exp 54's arms. Run it before a pool is forked.

Arms (README): 1 = the new target, linear fall; 2 = Mort_to_Inc, exponential fall; 3 = both. Exp 53's arm 2 is the fourth cell, already run.
"""
import numpy as np
import pandas as pd
import sciris as sc
from tbode4 import calib

__all__ = ['p_pulm', 'prev15', 'survey_years', 'who_mortality', 'mort_to_prev', 'arms', 'Space54', 'targets54', 'titles54', 'set_up']

datadir = sc.thispath(__file__).parents[2] / 'data' # ../../data, next to the repo: WHO's files
prev15 = 310.296       # The survey's 15+ prevalence, 2020, per 100,000 (CONVENTIONS.md 11)
survey_years = [2019, 2020, 2021] # The survey's field period, which the mortality level is averaged over
p_years = [2021, 2022, 2023, 2024] # The pulmonary share p: mean over these years (exp 36)
pulmonary = ['new_labconf', 'new_clindx', 'ret_rel_labconf', 'ret_rel_clindx']

# Each arm as (the mortality target it uses, the path of sym_dead's fall)
arms = {1: ('mort_to_prev', 'linear'), 2: ('mort_to_inc', 'exponential'), 3: ('mort_to_prev', 'exponential')}


def _india():
    """ WHO's burden and notification files for India, indexed by year, with the population per 100,000 """
    b = pd.read_csv(datadir / 'TB_burden_countries_2026-03-26.csv')
    b = b[b.iso3 == 'IND'].set_index('year')
    n = pd.read_csv(datadir / 'TB_notifications_2026-03-26.csv', low_memory=False)
    n = n[n.iso3 == 'IND'].set_index('year')
    return b, n, b.e_pop_num/1e5


def p_pulm():
    """ p, the pulmonary share of new and relapse notifications, as exp 36 defines it (0.750) """
    b, n, pop = _india()
    share = (n[pulmonary].sum(axis=1, min_count=len(pulmonary))/pop)/(n.c_newinc/pop)
    return float(share.loc[p_years].mean())


def who_mortality(years=None, p=None):
    """ WHO's HIV-negative TB mortality per 100,000, pulmonary-scaled, as (central, lo, hi) averaged over `years` """
    b, _, pop = _india()
    years = list(years if years is not None else survey_years)
    p = p_pulm() if p is None else p
    cols = ['e_mort_exc_tbhiv_num', 'e_mort_exc_tbhiv_num_lo', 'e_mort_exc_tbhiv_num_hi']
    return tuple(float(p*(b[c]/pop).loc[years].mean()) for c in cols)


def mort_to_prev(years=None, prev=prev15, survey_n=77):
    """
    The new target: WHO's pulmonary-scaled HIV-negative TB deaths, averaged over the survey's field period, per prevalent case aged 15+ per
    year. Its sigma covers both terms of the ratio - WHO's own bounds on the averaged mortality, and the survey's sampling error on `survey_n`
    cases - since the pulmonary share p does not cancel here, unlike in Mort_to_Inc and the two mortality ratios (README).
    """
    m, lo, hi = who_mortality(years)
    s_who = np.log(hi/lo)/(2*1.96)
    s = float(np.hypot(s_who, 1/np.sqrt(survey_n)))
    return dict(kind='lognormal', mean=float(m/prev), sigma=round(s, 4)), sc.objdict(mortality=m, lo=lo, hi=hi, sigma_who=float(s_who))


class Space54(calib.SpaceCalibrated):
    """ The adopted 37 parameters, with the path of sym_dead's fall fixed rather than calibrated """

    def __init__(self, arm=1, extra=None):
        if arm not in arms:
            errormsg = f"Exp 54's arm must be 1, 2 or 3, not {arm}"
            raise ValueError(errormsg)
        super().__init__(arm=3, extra=extra)
        self.exp_arm = arm
        self.shape = arms[arm][1]

    def __repr__(self):
        return f'Space54(arm={self.exp_arm}, {self.shape}): {len(self.names)} parameters'

    def finalise(self, x):
        x = super().finalise(x)
        x['sym_dead_shape'] = self.shape
        return x


def targets54(arm=1):
    """ The adopted 20 targets, with Mort_to_Prev in place of Mort_to_Inc in the arms that use it """
    tg = dict(calib.targets)
    if arms[arm][0] == 'mort_to_prev':
        tg.pop('mort_to_inc')
        tg['mort_to_prev'] = mort_to_prev()[0]
    return calib.model.targets_calibrated(base=tg)


def titles54():
    """ Titles for the targets, for tables and figures """
    t = dict(calib.target_titles)
    t.pop('recorded_failure', None)
    t['mort_to_prev'] = 'TB mortality 2019-2021 / prevalence 15+ 2020'
    t['recorded_outcomes'] = 'Recorded outcomes of courses started 2019-2023'
    t.update({f'lost_{y}': f'Lost to follow-up, courses started {y}' for y in calib.model.lost_knots})
    t.update(recorded_success='Recorded success, share of courses', recorded_failure='Recorded failure, share of courses',
             recorded_died='Recorded died, share of courses', recorded_lost='Recorded lost, share of courses')
    return t


def set_up(arm=1):
    """ Install exp 54's space and targets for one arm. Call it at import, before a pool is forked, so its workers inherit them """
    sp = calib.set_space(Space54(arm))
    kept = calib.set_targets(targets54(arm))
    return sc.objdict(space=sp, kept=kept, shape=arms[arm][1], mortality_target=arms[arm][0])
