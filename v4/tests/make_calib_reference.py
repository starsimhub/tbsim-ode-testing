"""
Build the reference for test_calib.py: a few points of the unit cube, their parameter values, and the targets, outputs and log-likelihood
`tbode4.calib` gives at them. The points are taken from experiment 51's arm 3 SMC run, one of each status, and the values were checked against
exp 51's own code (experiments/52_calibration_code/checks.py). From the repo root:

    PYTHONPATH=v4 v4/.venv/bin/python v4/tests/make_calib_reference.py
"""
import os
os.environ.setdefault('NUMBA_NUM_THREADS', '1')
import numpy as np
import sciris as sc
import starsim as ss
import tbode4
from tbode4 import calib

here = sc.thispath(__file__)
root = here.parents[1] # The repo root (here is v4/tests)
e51 = root / 'experiments' / '51_previously_treated_pre1995'
arm = 3


def main(seed=52):
    calib.set_arm(arm)
    ss.compile(verbose=False)
    P = sc.load(e51 / f'smc_arm{arm}_seed1.obj').points
    rng = np.random.default_rng(seed)
    Z, labels = [], []
    for status in ['ok', 'rejected', 'no_equilibrium']:
        idx = np.flatnonzero(P.status == status)
        if status == 'ok': # The best-fitting point, and one drawn at random
            idx = [int(idx[np.argmax(P.loglik[idx])]), int(rng.choice(idx))]
        else:
            idx = [int(rng.choice(idx))]
        for i in idx:
            Z.append(P.z[i])
            labels.append(status)
    Z = np.array(Z)
    out = [calib.score(z) for z in Z]
    np.savez(here / 'data' / 'calib_reference.npz', z=Z, labels=np.array(labels), names=np.array(calib.space.names), keys=np.array(calib.smc.keys),
             theta=np.array([[calib.space.from_unit(z)[k] for k in calib.space.names] for z in Z]),
             loglik=np.array([ll for ll, _ in out]), values=np.array([k['values'] for _, k in out]),
             status=np.array([k['status'] for _, k in out]), reasons=np.array([k['reasons'] for _, k in out]),
             versions=np.array([f'{k}={v}' for k, v in tbode4.versions('v4').items()]))
    print(f'Wrote {len(Z)} reference points ({labels}) to v4/tests/data/calib_reference.npz')
    for lab, (ll, k) in zip(labels, out):
        print(f'  {lab:<16} log-likelihood {ll:+.10f}, status {k["status"]}, reasons "{k["reasons"]}"')


if __name__ == '__main__':
    main()
