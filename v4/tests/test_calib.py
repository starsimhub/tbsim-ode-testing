"""
The treatment calibration (tbode4.calib): the parameter space, the targets and the likelihood, one whole draw against stored reference values, and
Starsim's SMC checkpointed after every stage. Rerun after bumping the v4 pins; if a pin bump changes the model, rebuild the reference with
make_calib_reference.py and say in the experiment what moved.

    PYTHONPATH=v4 v4/.venv/bin/python -m pytest v4/tests/test_calib.py
"""
import shutil
import numpy as np
import sciris as sc
import starsim as ss
from tbode4 import calib

here = sc.thispath(__file__)
ref = np.load(here / 'data' / 'calib_reference.npz', allow_pickle=False)


def test_space():
    """ Each arm names its parameters in order, and from_unit and to_unit are inverses """
    assert list(calib.Space(0).names) == list(calib.pars.names) and len(calib.Space(0).names) == 29
    for arm, extra in [(1, 'r'), (2, 'q'), (3, 'rho94')]:
        sp = calib.Space(arm)
        assert sp.names[:29] == list(calib.pars.names) and sp.names[29] == extra and len(sp.names) == 30
    sp = calib.Space(3)
    rng = np.random.default_rng(1)
    for z in rng.random((20, len(sp.names))):
        assert np.allclose(sp.to_unit(sp.from_unit(z)), z, atol=1e-6), 'to_unit should invert from_unit'
    x = sp.from_unit(np.full(len(sp.names), 0.5))
    assert x['split'] is True and x['unn_death'] is True and x['x_u'] == calib.x_u, 'the adopted model\'s fixed choices'


def test_pars_reference():
    """ The reference points map to the stored parameter values, and on to the model's parameters """
    sp = calib.Space(3)
    assert list(sp.names) == list(ref['names'])
    for z, theta in zip(ref['z'], ref['theta']):
        x = sp.from_unit(z)
        assert np.allclose([x[k] for k in sp.names], theta, rtol=0, atol=0)
    nat, trend, tx = calib.to_pars(sp.from_unit(ref['z'][0]))
    assert nat['rr_reinfection_inf'] == nat['rr_reinfection_treat'], 'every reinfection risk is pi'
    assert trend.sym_dead_2024 <= trend.sym_dead_1995 and trend.tx_covg_2010 <= trend.tx_covg_2024
    assert 0 < tx.c <= 0.95 and tx.mu0 >= 0


def test_targets():
    """ The 17 targets, their intervals, and the likelihood at the reference values """
    assert len(calib.targets) == 17 and list(calib.targets) == list(ref['keys'])[:17]
    for k, t in calib.targets.items():
        lo, hi = calib.interval(t)
        c = calib.centre(t)
        assert lo < c < hi, f'{k}: the centre should be inside the 95% interval'
    for keys, values, ll, status in zip([ref['keys']]*len(ref['z']), ref['values'], ref['loglik'], ref['status']):
        v = dict(zip(keys, values))
        got = calib.loglik(v)
        if status == 'ok':
            assert abs(got - ll) < 1e-9, f'{got} against {ll}'
        else:
            assert not np.isfinite(got)
    bad = dict(zip(ref['keys'], ref['values'][0]))
    bad['inc_ratio_2005'] = 1.01
    assert calib.loglik(bad) == -np.inf, 'a target with a max rules out values above it'


def test_draw():
    """ A whole draw at each reference point: the same status, targets, outputs and log-likelihood """
    calib.set_arm(3)
    ss.compile(verbose=False)
    for z, lab, ll0, v0, st0, rs0 in zip(ref['z'], ref['labels'], ref['loglik'], ref['values'], ref['status'], ref['reasons']):
        ll, kept = calib.score(z)
        assert kept['status'] == st0 and kept['reasons'] == rs0, f'{lab}: status {kept["status"]} "{kept["reasons"]}" against {st0} "{rs0}"'
        if st0 == 'ok':
            assert abs(ll - ll0) < 1e-9, f'{lab}: log-likelihood {ll} against {ll0}'
            assert np.allclose(kept['values'], v0, rtol=1e-10, atol=0), f'{lab}: largest relative difference {np.nanmax(np.abs(kept["values"]/v0 - 1)):.2e}'
        else:
            assert not np.isfinite(ll)


def test_smc_staged(d=5, samples=200, seed=7, tmp=None):
    """
    smc_staged() against Starsim's ss.fitting.smc() on a fast synthetic likelihood (a correlated Gaussian on the unit cube, with some points given
    no likelihood): unbroken, and stopped after 1 and after 3 stages then resumed, with and without a cap on the points run. Every result must be
    identical to Starsim's, and the points evaluated must add up
    """
    tmp = sc.path(tmp or here / '_smc_test')
    rng0 = np.random.default_rng(1)
    A = rng0.normal(size=(d, d))
    prec = A @ A.T*40 + np.eye(d)*20
    mu = rng0.uniform(0.3, 0.7, d)
    calls = []

    def evaluate(Z, rng):
        Z = np.atleast_2d(Z)
        dz = Z - mu
        ll = -0.5*np.einsum('ij,jk,ik->i', dz, prec, dz)
        ll[Z[:, 0] > 0.9] = -np.inf # Points with no likelihood, as with no equilibrium
        ll[~np.all((Z >= 0) & (Z <= 1), axis=1)] = -np.inf
        calls.extend(list(Z))
        return ll, [dict(v=float(x)) for x in ll]

    logprior = lambda Z: np.where(np.all((np.atleast_2d(Z) >= 0) & (np.atleast_2d(Z) <= 1), axis=1), 0.0, -np.inf)
    prior = lambda n, rng: rng.random((n, d))
    kw = dict(samples=samples, moved=0.999, max_moves=50, rand_seed=seed, verbose=False)
    try:
        reference = ss.fitting.smc(evaluate, logprior, prior, **kw)
        n_ref = len(calls)
        capped = dict(kw, max_runs=reference.stages[1]['runs'] + 3*samples) # Ends by max_runs partway through the third stage
        calls.clear()
        ref_cap = ss.fitting.smc(evaluate, logprior, prior, **capped)
        for label, stops in [('capped, unbroken', [None]), ('capped, stopped after 1 stage', [1, None]), ('capped, finished then resumed', [None, None])]:
            shutil.rmtree(tmp, ignore_errors=True)
            tmp.mkdir(parents=True)
            for st in stops:
                res = calib.smc_staged(evaluate, logprior, prior, ckpt=tmp, stop_after=st, **capped)
            assert np.array_equal(res.z, ref_cap.z) and res.beta == ref_cap.beta and res.log_evidence == ref_cap.log_evidence and res.stages == ref_cap.stages, label
        for label, ck, stops in [('unbroken, no checkpoints', None, [None]), ('unbroken, checkpointed', tmp, [None]),
                                 ('stopped after 1 stage', tmp, [1, None]), ('stopped after 3 stages', tmp, [3, None])]:
            if ck is not None:
                shutil.rmtree(ck, ignore_errors=True)
                ck.mkdir(parents=True)
            calls.clear()
            for st in stops:
                res = calib.smc_staged(evaluate, logprior, prior, ckpt=ck, stop_after=st, **kw)
            assert np.array_equal(res.z, reference.z) and np.array_equal(res.loglik, reference.loglik) and res.beta == reference.beta, label
            assert res.log_evidence == reference.log_evidence and res.runs == reference.runs and res.stages == reference.stages, label
            assert [k['v'] for k in res.kept] == [k['v'] for k in reference.kept] and len(calls) == n_ref, label
    finally:
        shutil.rmtree(tmp, ignore_errors=True)


if __name__ == '__main__':
    test_space()
    test_pars_reference()
    test_targets()
    test_draw()
    test_smc_staged()
    print('All tests passed')
