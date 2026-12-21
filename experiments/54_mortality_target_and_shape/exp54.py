"""
Exp 54's own changes to the adopted model (`tbode4.calib.use_calibrated_inputs`, exp 53's arm 2): a mortality / prevalence target in place of
Mort_to_Inc, and an exponential rather than linear fall in the untreated TB death rate. Neither adds a parameter.

- `mort_to_prev()`: the new target, read from `targets.csv`, which `targets.py` derives from WHO's files.
- `Space54(arm)`: the adopted space, with `sym_dead_shape` carried as a fixed value rather than a parameter.
- `set_up(arm)`: installs the space and targets for one of exp 54's arms. Run it before a pool is forked.

Arms (README): 1 = the new target, linear fall; 2 = Mort_to_Inc, exponential fall; 3 = both. Exp 53's arm 2 is the fourth cell, already run.
"""
import pandas as pd
import sciris as sc
from tbode4 import calib

__all__ = ['stored', 'mort_to_prev', 'survey_years', 'arms', 'Space54', 'targets54', 'titles54', 'set_up']

here = sc.thispath(__file__)
survey_years = [2019, 2020, 2021] # The survey's field period, which the mortality level is averaged over
default_window = '2019-2021'      # The adopted window (README); targets.py also stores 2019, 2020 and 2024

# Each arm as (the mortality target it uses, the path of sym_dead's fall)
arms = {1: ('mort_to_prev', 'linear'), 2: ('mort_to_inc', 'exponential'), 3: ('mort_to_prev', 'exponential')}


def stored():
    """
    Mort_to_Prev by window, as `targets.py` derived it from WHO's files. Those files sit in ../data, next to the repo, so they do not travel
    to Coiled or zebra; this small table does, as exps 36 and 37 store their target means. Rerun targets.py if WHO's files change.
    """
    return pd.read_csv(here / 'targets.csv').set_index('window')


def mort_to_prev(window=default_window):
    """
    The new target: WHO's pulmonary-scaled HIV-negative TB deaths, averaged over the survey's field period, per prevalent case aged 15+ per
    year. Its sigma covers both terms of the ratio - WHO's own bounds on the averaged mortality, and the survey's sampling error - since the
    pulmonary share p does not cancel here, unlike in Mort_to_Inc and the two mortality ratios (README).
    """
    r = stored().loc[window]
    return dict(kind='lognormal', mean=float(r.central), sigma=float(r.sigma)), sc.objdict(r.to_dict())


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
