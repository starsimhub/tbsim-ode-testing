"""
Experiment 37: exp 36's model per draw and IMIS (experiments/36_pulmonary_hivneg_targets/calib.py, itself exp 32's with pulmonary,
HIV-negative targets and over_detection's prior U(0, 0.5)), with two changes (README.md):

- Prev_to_Notif: 15+ prevalence on 1 January 2020 ÷ reported notifications over calendar 2019 (the data: ÷ WHO's 2019 pulmonary notifications);
- tx_covg_2024's prior U(0.30, 0.95).

Exp 36's module is loaded by path and registered as `calib36` (it registers exp 32's as `calib32`), so the pool's workers, forked on first use,
inherit every change. The changes are made in place: the shared targets and priors dicts, exp 32's `outputs()` (replaced in its module, where
`simulate` looks it up), and its `extra` and `out_keys` lists (with notifications over 2019 added).
"""
import os
import sys
import importlib.util
import numpy as np
import pandas as pd
import sciris as sc

here = sc.thispath(__file__)
if 'EXP37_NCPUS' in os.environ:
    os.environ['EXP36_NCPUS'] = os.environ['EXP37_NCPUS'] # Passed on to exp 32's module, which reads its worker count at import
_spec = importlib.util.spec_from_file_location('calib36', here.parents[0] / '36_pulmonary_hivneg_targets' / 'calib.py')
cb36 = importlib.util.module_from_spec(_spec)
sys.modules['calib36'] = cb36
_spec.loader.exec_module(cb36)
cb32 = cb36.cb32

notif_year = 2019
exp36_targets = sc.dcp(cb32.targets)
for k, v in pd.read_csv(here / 'targets.csv', index_col='target')['new'].items():
    cb32.targets[k]['mean'] = float(v) # Exp 36's log-scale sigma
cb32.cb24.priors['tx_covg_2024'] = (0.30, 0.95, False) # User, 2026-12-02

_outputs32 = cb32.outputs


def outputs(out):
    """ Exp 32's outputs, with Prev_to_Notif's notifications over calendar 2019 and those notifications reported """
    o = _outputs32(out)
    year = out.year
    sel = (year >= notif_year - 1e-9) & (year < notif_year + 1 - 1e-9)
    notif = (1 + out.trend.over_detection)*out['tx_start'][sel].sum() # Per person over the calendar year, as exp 32's total()
    prev15 = out['prev_15+'][int(np.argmin(np.abs(year - 2020)))]
    o['prev_to_notif'] = prev15/notif if notif > 0 else np.nan
    o['notifications_2019'] = notif
    return o


cb32.outputs = outputs
cb32.extra.insert(cb32.extra.index('notifications_2020'), 'notifications_2019')
cb32.out_keys.insert(cb32.out_keys.index('error'), 'notifications_2019')

# Exp 32's interface, as run.py uses it
cb24 = cb32.cb24
root, names, priors, d, targets, extra, out_keys = cb32.root, cb32.names, cb32.priors, cb32.d, cb32.targets, cb32.extra, cb32.out_keys
from_unit, to_pars, loglik, simulate, run_draw, trajectory, evaluate, imis, pool = (cb32.from_unit, cb32.to_pars, cb32.loglik, cb32.simulate,
    cb32.run_draw, cb32.trajectory, cb32.evaluate, cb32.imis, cb32.pool)
untreated_equilibrium, model_pars = cb32.untreated_equilibrium, cb32.model_pars # For agents.py's sets
ncpus = cb32.ncpus
assert priors is cb24.priors and targets is cb24.targets and priors['tx_covg_2024'] == (0.30, 0.95, False) and priors['over_detection'] == (0.0, 0.5, False)
