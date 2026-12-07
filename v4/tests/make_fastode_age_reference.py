"""
The reference run behind test_treat_v12.py's regression test: fastode_age's run_cohort with exp 35's treatment options (phases, death on both tracks,
loss to follow-up with partial cure), made with the code before exp 40's changes (commit 2afe5b0), so the test checks those changes leave exp 35's
model exactly as it was. Rerun only to regenerate the reference deliberately (from a checkout of 2afe5b0):

    PYTHONPATH=v4 v4/.venv/bin/python v4/tests/make_fastode_age_reference.py
"""
import numpy as np
import sciris as sc
import tbode4
from tbode4 import fastode_age as fa
from test_fastode_age import pars, init

h = 1/12


def run():
    tx = fa.tx_options(h, tx_dur=0.5, phase_dur=1/6, death_fail=lambda y: 0.2 + 0.001*(y - 1995), death_cure=[0.3, 0, 0], ltfu=lambda y: 0.1 + 0.002*(2024 - y),
                       ltfu_cure=lambda f: f)
    return fa.run_cohort(pars(), h, 1950, 2030, table=init, tx=tx)


def results(out):
    return {k: out[k] for k in out if isinstance(out[k], np.ndarray) and out[k].ndim == 1 and len(out[k]) == len(out.year)}


if __name__ == '__main__':
    np.savez(sc.thispath(__file__) / 'data' / 'fastode_age_tx35_reference.npz', **results(run()))
