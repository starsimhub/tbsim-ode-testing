"""
The treatment calibration (tbode4.calib): the parameter space, the targets and the likelihood, one whole draw against stored reference values, and
Starsim's SMC checkpointed after every stage. Rerun after bumping the v4 pins; if a pin bump changes the model, rebuild the reference with
make_calib_reference.py and say in the experiment what moved.

    PYTHONPATH=v4 v4/.venv/bin/python -m pytest v4/tests/test_calib.py
"""
import shutil
import numpy as np
import pytest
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


def test_space_extra():
    """ An experiment's extra parameters are appended, invert, and reach finalise() (exp 53) """

    class Sub(calib.Space):
        def __init__(self):
            super().__init__(arm=3, extra=dict(v=('uniform', 0.0, 1.0), g=('log', 0.01, 1.0)))

        def finalise(self, x):
            x['derived'] = 2*x['v']
            return x

    sp = Sub()
    assert sp.names[:30] == list(calib.Space(3).names) and sp.names[30:] == ['v', 'g'] and len(sp.names) == 32
    rng = np.random.default_rng(2)
    for z in rng.random((20, len(sp.names))):
        x = sp.from_unit(z)
        assert np.allclose(sp.to_unit(x), z, atol=1e-6), 'to_unit should invert from_unit with extra parameters'
        assert x['derived'] == 2*x['v'], 'finalise() should run'
        assert 0.01 <= x['g'] <= 1.0
    mid = sp.from_unit(np.full(len(sp.names), 0.5))
    assert np.isclose(mid['g'], np.sqrt(0.01*1.0)), 'a log parameter should be geometric at the midpoint'
    assert calib.Space(3).extra == {} and 'derived' not in calib.Space(3).from_unit(np.full(30, 0.5)), 'the base class is unchanged'


def test_mu_f_limit():
    """ mu_f drawn below its limit never breaks the deaths rule, and the limit is exactly binding (exp 53) """
    import tbode4
    sp = calib.Space(3)
    w = tbode4.phase_lengths(0.5, 1/6, calib.model.h0)
    rng = np.random.default_rng(3)
    for z in rng.random((200, len(sp.names))):
        x = sp.from_unit(z)
        nat, trend, tx = calib.to_pars(x)
        lim = calib.mu_f_limit(trend, tx.c, x['u_mu'])
        for v, expected in [(0.5, True), (1.0, True), (1.02, False)]:
            m = max(float(tbode4.tb_death_on_treatment(tx.c, tx.mu0, v*lim, h, w, 0.005).max()/calib.sym_dead_at(trend, y))
                    for y in calib.model.knots for h in [0.05, 0.5])
            assert (m <= 1 + 1e-9) == expected, f'the rule at v = {v} should {"hold" if expected else "break"}'
        assert abs(max(float(tbode4.tb_death_on_treatment(tx.c, tx.mu0, lim, 0.05, w, 0.005).max()/calib.sym_dead_at(trend, y))
                       for y in calib.model.knots) - 1) < 1e-9, 'the limit should be exactly binding'


def test_given_values():
    """ Giving solve() mu_f and h reproduces solving for them, to the last bit (exp 53) """
    sp = calib.Space(3)
    bg = {int(y): 0.0045 for y in calib.model.years}
    for z in np.random.default_rng(4).random((5, len(sp.names))):
        x = sp.from_unit(z)
        nat, trend, tx = calib.to_pars(x)
        a = calib.model.solve(nat, trend, tx, bg, calib.model.h0)
        if a.reasons:
            continue
        tx2 = sc.objdict(tx); tx2.mu_f, tx2.h_knots = dict(a.mu_f), dict(a.h)
        b = calib.model.solve(nat, trend, tx2, bg, calib.model.h0)
        assert a.closed == b.closed and a.r_u == b.r_u and a.r_rel == b.r_rel, 'given values should change nothing'


def test_dirichlet():
    """ The Dirichlet kind: the density, its marginals, and set_targets keeping one value per component (exp 53) """
    from scipy.special import gammaln
    alpha = (1846.6, 10.8, 88.2, 54.4)
    keys = ('recorded_success', 'recorded_failure', 'recorded_died', 'recorded_lost')
    t = dict(kind='dirichlet', keys=keys, alpha=alpha)
    rng = np.random.default_rng(5)
    for x in rng.dirichlet(np.ones(4), size=50):
        closed = gammaln(sum(alpha)) - sum(gammaln(a) for a in alpha) + sum((a - 1)*np.log(xi) for a, xi in zip(alpha, x))
        assert np.isclose(calib.target_ll(t, x), closed, atol=1e-8), 'the density should match the closed form'
    assert calib.target_ll(t, [0.4]*4) == calib.target_ll(t, [0.25]*4), 'the value should be renormalised'
    assert not np.isfinite(calib.target_ll(t, [0.5, 0.5, 0.0, 0.0])), 'a zero share should be impossible'
    m = calib.dirichlet_marginals(t)['recorded_failure']
    assert np.isclose(m['a'], alpha[1]) and np.isclose(m['b'], sum(alpha) - alpha[1])
    v = dict(zip(keys, [0.92, 0.01, 0.04, 0.03]))
    assert np.isclose(calib.loglik(v, {'o': t}), calib.target_ll(t, [v[k] for k in keys])), 'loglik should assemble the keys'
    try:
        kept = calib.set_targets({'o': t, 'prevalence': calib.targets['prevalence']})
        assert kept[:5] == list(keys) + ['prevalence'], 'a Dirichlet is kept as its components'
    finally:
        calib.set_targets(calib.targets)


def test_calibrated_inputs():
    """ The adopted model (exp 53's arm 2): 37 parameters, the four outcome targets, and the deaths rule holding by construction """
    sp = calib.SpaceCalibrated(3)
    assert len(sp.names) == 37, 'arm 3 plus the seven calibrated treatment inputs'
    assert sp.names[-7:] == ['v_mu', 'h1999', 'h2003', 'h2014', 'h2023', 'or_sector', 'x_u'], 'the added parameters, in order'
    rng = np.random.default_rng(3)
    for _ in range(20):
        x = sp.from_unit(rng.random(len(sp.names)))
        assert set(x['h_knots']) == {1999, 2003, 2014, 2023}, 'h is finalised as a dict over its knot years'
        assert 0.6 < x['x_priv'] < 0.75, "the private sector's share follows from the odds ratio"
        nat, trend, tx = calib.to_pars(x)
        limit = calib.mu_f_limit(trend, tx.c, x['u_mu'])
        assert np.isclose(tx.mu_f, x['v_mu']*limit), 'mu_f is its fraction of the deaths rule limit'
        assert tx.mu_f <= limit + 1e-12, 'the deaths rule holds by construction'
    assert np.isclose(calib.or_from_x_priv(0.65), 4.3333333333333330), "v14's fixed shares give the review's 4.33"
    assert np.isclose(calib.x_priv_from_or(calib.or_from_x_priv(0.65)), 0.65), 'the two maps are inverses'


def test_adopted():
    """ The adopted model (exp 54's arm 3): exp 53's arm 2 with an exponential fall in the TB death rate and Mort_to_Prev for Mort_to_Inc """
    sp = calib.SpaceCalibrated(3, shape='exponential')
    assert len(sp.names) == 37 and sp.shape == 'exponential'
    x = sp.from_unit(np.full(len(sp.names), 0.5))
    nat, trend, tx = calib.to_pars(x)
    assert trend.sym_dead_shape == 'exponential' and trend.total is None, 'the shape is fixed, and the single coverage schedule is off'
    k = calib.sym_dead_knots(trend)
    lam = np.log(trend.sym_dead_1995/trend.sym_dead_2024)/29
    assert np.allclose([k[float(y)] for y in range(1995, 2025)], trend.sym_dead_1995*np.exp(-lam*(np.arange(1995, 2025) - 1995)))
    assert calib.SpaceCalibrated(3).from_unit(np.full(37, 0.5))['sym_dead_shape'] == 'linear', 'exp 53 keeps the linear fall'
    t, row = calib.model.mort_to_prev()
    assert t['kind'] == 'lognormal' and 0.04 < t['mean'] < 0.07 and 0.1 < t['sigma'] < 0.25 and row.years
    tg = calib.model.targets_adopted()
    assert len(tg) == 20 and 'mort_to_inc' not in tg and tg['mort_to_prev'] == t
    try:
        got = calib.use_adopted()
        assert len(got.space.names) == 37 and got.space.shape == 'exponential' and 'mort_to_prev' in calib.targets_used()
    finally:
        calib.set_space(calib.Space(3))
        calib.set_targets(calib.targets)


def test_drop_and_total_coverage():
    """ Exp 55: dropping six parameters for the five of the single coverage schedule, and the schedule's own shape """
    import tbode4
    extra = dict(tx_total_2024=('uniform', 0.30, 0.95), tx_total_2010_frac=('uniform', 0.0, 1.0), tx_total_1994_frac=('uniform', 0.0, 1.0),
                 u2004=('scaled_beta', 2.0, 2.0), u2024_frac=('uniform', 0.0, 0.7))
    sp = calib.SpaceCalibrated(3, extra=extra, drop=calib.pars.total_replaces, shape='exponential')
    assert len(sp.names) == 36 and sp.names[-5:] == list(extra), 'five parameters in place of six'
    assert not set(calib.pars.total_replaces) & set(sp.names), 'the six they replace are gone'
    rng = np.random.default_rng(6)
    for z in rng.random((20, len(sp.names))):
        x = sp.from_unit(z)
        assert np.allclose(sp.to_unit(x), z, atol=1e-6), 'to_unit should invert from_unit with parameters dropped'
        assert 0 <= x['u2004'] <= calib.pars.u_pre_top, "u2004 keeps u_pre's prior"
        tt = calib.total_coverage(x)
        assert 0 <= tt.t1994 <= tt.t2010 <= tt.t2024 <= 1 and 0 <= tt.u2024 <= tt.u2004, 'coverage cannot fall, and the unnotified share cannot rise'
        nat, trend, tx = calib.to_pars(x)
        assert trend.total == tt and not np.isnan(tx.mu_f), 'the schedule reaches the trend, and the rest of the model still builds'
        # The schedule itself: the knots, and v14's relations between notified and unnotified courses
        t = np.array([1980.0, 1990.0, 1994.0, 2000.0, 2004.0, 2010.0, 2015.0, 2019.0, 2024.0, 2041.0])
        T, u = tbode4.coverage_total_t(t, tt.t1994, tt.t2010, tt.t2024), tbode4.u_single_t(t, tt.u2004, tt.u2024)
        assert T[0] == 0 and np.isclose(T[2], tt.t1994) and np.isclose(T[5], tt.t2010) and np.isclose(T[8], tt.t2024) and T[9] == T[8]
        assert u[0] == 1 and np.isclose(u[4], tt.u2004) and np.isclose(u[6], tt.u2004) and np.isclose(u[8], tt.u2024) and u[9] == u[8]
        assert np.all(np.diff(T) >= -1e-12) and np.all(np.diff(u) <= 1e-12), 'total coverage never falls and the unnotified share never rises'
        s = tbode4.v14_schedules(f=x['f'], r_u={1995: 0.2}, p_scale=0.8, x_priv=x['x_priv'], total=tt)
        th, un, od = s.theta(t), s.unnotified(t), s.od(t)
        assert np.allclose(th[:3], 0), 'nothing is notified before 1995'
        R = -np.log1p(-T)
        assert np.allclose((1 + od)*th, (1 - u)*R) and np.allclose(un, 0.8*u*R), "v14's relations hold under the single schedule"
    assert calib.total_coverage(calib.SpaceCalibrated(3).from_unit(np.full(37, 0.5))) is None, 'the option is off without its parameters'


def test_true_coverage():
    """ Exp 55 arm 2: the two coverage knots name total coverage, and the notified rate is derived from it """
    import tbode4
    extra = dict(tx_true_2024=('uniform', 0.30, 0.95), tx_true_2010_frac=('uniform', 0.0, 1.0))
    sp = calib.SpaceCalibrated(3, extra=extra, drop=calib.pars.true_replaces, shape='exponential')
    assert len(sp.names) == 37 and sp.names[-2:] == list(extra), 'two parameters in place of two'
    assert not set(calib.pars.true_replaces) & set(sp.names), 'the two they replace are gone'
    t = np.array([1990.0, 2005.0, 2010.0, 2015.0, 2019.0, 2024.0, 2041.0])
    rng = np.random.default_rng(7)
    for z in rng.random((20, len(sp.names))):
        x = sp.from_unit(z)
        assert np.allclose(sp.to_unit(x), z, atol=1e-6), 'to_unit should invert from_unit with parameters dropped'
        tr = calib.true_coverage(x)
        assert 0 <= tr.t2010 <= tr.t2024 <= 1, 'total coverage cannot fall between the knots'
        nat, trend, tx = calib.to_pars(x)
        assert trend.true == tr and trend.total is None and not np.isnan(tx.mu_f), 'arm 2 reaches the trend, and arm 1 stays off'
        p_scale = 0.8
        s = tbode4.v14_schedules(f=x['f'], r_u={1995: 0.2}, p_scale=p_scale, x_priv=x['x_priv'], u_pre=x['u_pre'], r2019=x['r2019'],
                                 r2024=x['r2024'], total_true=tr)
        th, un, u, od = s.theta(t), s.unnotified(t), s.u(t), s.od(t)
        assert th[0] == 0 and un[0] == 0, 'nothing is treated before 1995 without a pre-1995 rate'
        assert np.allclose(th + un, -np.log1p(-tbode4.private.coverage_t(t, tr.t2010, tr.t2024))), 'the knots name the total'
        assert np.allclose(un, p_scale*(u/(1 - u))*(1 + od)*th), "v14's relation between the two rates is untouched"
        assert np.all(th[1:] > 0) and np.all(th <= th + un), 'from 1995 the derived notified rate is positive and never exceeds the total'
        grid = np.round(np.arange(1995, 2041.001, 1/24), 9)
        tot = s.theta(grid) + s.unnotified(grid)
        assert np.all(np.diff(tot) >= -1e-12), 'total coverage never falls, whatever the unnotified share does'
    assert calib.true_coverage(calib.SpaceCalibrated(3).from_unit(np.full(37, 0.5))) is None, 'the option is off without its parameters'
    with pytest.raises(ValueError):
        tbode4.v14_schedules(f=0.5, r_u={1995: 0.2}, total=dict(t1994=0.1, t2010=0.3, t2024=0.5, u2004=0.4, u2024=0.1),
                             total_true=dict(t2010=0.3, t2024=0.5))


def test_calibrated_targets():
    """ The adopted target set: 20 targets, with the Dirichlet's failed marginal reproducing the `recorded_failure` it replaces """
    tg = calib.model.targets_calibrated()
    assert len(tg) == 20 and 'recorded_failure' not in tg, 'recorded_failure gives way to the Dirichlet and three lost-share targets'
    assert [k for k in tg if k.startswith('lost_')] == ['lost_1999', 'lost_2003', 'lost_2014']
    d = tg['recorded_outcomes']
    assert d['kind'] == 'dirichlet' and np.isclose(sum(d['alpha']), calib.model.n_eff), 'the alphas sum to the effective cohort'
    m = calib.dirichlet_marginals(d)['recorded_failure']
    old = calib.targets['recorded_failure']
    lo, hi = calib.interval(m)
    lo0, hi0 = calib.interval(old)
    assert abs(lo - lo0) < 5e-4 and abs(hi - hi0) < 5e-4, 'the failed marginal matches Beta(11, 2034) to three decimals'
    try:
        got = calib.use_calibrated_inputs()
        assert len(got.space.names) == 37 and 'recorded_died' in got.kept, 'the installer sets both the space and the targets'
    finally:
        calib.set_space(calib.Space(3))
        calib.set_targets(calib.targets)


if __name__ == '__main__':
    test_space()
    test_calibrated_inputs()
    test_adopted()
    test_drop_and_total_coverage()
    test_true_coverage()
    test_calibrated_targets()
    test_space_extra()
    test_mu_f_limit()
    test_given_values()
    test_dirichlet()
    test_pars_reference()
    test_targets()
    test_draw()
    test_smc_staged()
    print('All tests passed')
