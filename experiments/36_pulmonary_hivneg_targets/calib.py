"""
Experiment 36: exp 32's model per draw and IMIS (experiments/32_demography_calibration/calib.py), with the targets for pulmonary,
HIV-negative TB (targets.csv, from targets.py) and over_detection's prior U(0, 0.5). See README.md.

Exp 32's module is loaded by path and registered as `calib32`, so its pool's workers (forked after loading) can unpickle its functions.
The changes are made in place in the shared targets and priors dicts (exp 24's, which exp 32 imports), so every default in exp 32's code
(simulate, evaluate, loglik, imis) uses them. `old_targets` keeps exp 32's.
"""
import os
import sys
import importlib.util
import pandas as pd
import sciris as sc

here = sc.thispath(__file__)
if 'EXP36_NCPUS' in os.environ:
    os.environ['EXP32_NCPUS'] = os.environ['EXP36_NCPUS'] # Exp 32's module reads its worker count at import
_spec = importlib.util.spec_from_file_location('calib32', here.parents[0] / '32_demography_calibration' / 'calib.py')
cb32 = importlib.util.module_from_spec(_spec)
sys.modules['calib32'] = cb32
_spec.loader.exec_module(cb32)

old_targets = sc.dcp(cb32.targets)
new_means = pd.read_csv(here / 'targets.csv', index_col='target')['new']
for k, v in new_means.items():
    cb32.targets[k]['mean'] = float(v) # The same log-scale sigma as exp 32's (README)
cb32.cb24.priors['over_detection'] = (0.0, 0.5, False) # User, 2026-12-01

# Exp 32's interface, as run.py uses it
cb24 = cb32.cb24
root, names, priors, d, targets, extra, out_keys = cb32.root, cb32.names, cb32.priors, cb32.d, cb32.targets, cb32.extra, cb32.out_keys
from_unit, to_pars, loglik, simulate, run_draw, trajectory, evaluate, imis, pool = (cb32.from_unit, cb32.to_pars, cb32.loglik, cb32.simulate,
    cb32.run_draw, cb32.trajectory, cb32.evaluate, cb32.imis, cb32.pool)
ncpus = cb32.ncpus
assert priors is cb24.priors and targets is cb24.targets and priors['over_detection'] == (0.0, 0.5, False)
