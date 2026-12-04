"""
Experiment 39: exp 24's calibration (tbode4.fastode with treatment, 21 parameters, 10 targets, about 0.1 s per draw) as a Target for the samplers.
"""
import os
for _k in ['NUMBA_NUM_THREADS', 'OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS']:
    os.environ.setdefault(_k, '1') # One thread per worker; before importing numpy
import importlib.util
import multiprocessing as mp
import numpy as np
import sciris as sc

here = sc.thispath(__file__)
root = here.parents[1]
_spec = importlib.util.spec_from_file_location('calib24', root / 'experiments' / '24_treatment_calibration' / 'calib.py')
cb = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(cb)

d = cb.d
names = cb.names
ncpus = int(os.environ.get('EXP39_NCPUS', 8)) # Half this machine's 20 cores at most (more than tbode4.ncpus's 4: the machine was quiet)
_pool = None


def _one(z):
    o = cb.simulate(cb.from_unit(z)[0])
    return cb.loglik(o), [o[k] for k in out_keys]


out_keys = list(cb.targets) + cb.extra


def pool():
    global _pool
    if _pool is None:
        _pool = mp.get_context('fork').Pool(ncpus)
    return _pool


def evaluate(Z):
    """ Log-likelihoods and outputs at unit-cube points Z (rows) """
    Z = np.atleast_2d(Z)
    res = pool().map(_one, list(Z), chunksize=max(1, len(Z)//(8*ncpus)))
    return np.array([r[0] for r in res]), np.array([r[1] for r in res])


def loglik(Z):
    return evaluate(Z)[0]
