"""
The reparameterised treatment model (treatment_parameters_v12.docx, exp 40; v13's changes, exp 41) in tbode4: its closed form, solves and
deaths rule (treat.py), and fastode_age's course (tx_options_v12()): a cohort reproduces the closed form, every starting state returns to where
it started, and exp 35's model is unchanged.

    PYTHONPATH=v4 v4/.venv/bin/python -m pytest v4/tests/test_treat_v12.py
"""
import warnings
import numpy as np
import sciris as sc
import tbode4
from tbode4 import fastode as fo, fastode_age as fa
import make_fastode_age_reference as ref35

zero = dict(beta=0, trans_asymp=0, inf_cle=0, inf_non=0, inf_asy=0, k_latent=0, inf_non_remote=0, inf_asy_remote=0, non_rec=0, non_asy=0, asy_non=0,
            asy_sym=0, sym_asy=0, sym_dead=0.0, mu=0) # Only treatment moves people
course = dict(c=0.76, sigma=0.7, kappa=0.3, half_life=3.5/12, mu0=0.1, mu_f=0.4, ltfu=0.5)
steady = lambda y: 0.3 if y < 2015 else 0.0 # Starts spread evenly over steps, then none, so every course ends by 2020


def cohort(h, origin='symptomatic', table=None, **kwargs):
    """ A cohort with nothing but treatment from `origin`, every course the same, so totals ÷ starts are one course's outcome shares """
    w = tbode4.phase_lengths(0.5, 1/6, h)
    kw = sc.mergedicts(course, kwargs)
    tx = fa.tx_options_v12(h, ltfu_cure=tbode4.q_phases(2.5, w), tx_from={origin: steady}, **kw)
    with warnings.catch_warnings():
        warnings.simplefilter('ignore') # Empty age groups as the cohort ages
        out = fa.run_cohort(fo.make_pars(**zero, tx_rate=0.0), h, 2000, 2020, table=table or {origin: 1.0}, demog=fa.ConstantDemography(fa.cohort_grid(h)), tx=tx,
                            foi='start', keep_final=True)
    return out, w, kw


def total(out, k):
    return float((out[k]*out.population).sum())


def test_q_phases():
    """ q_k at psi = 2.5 in three 2-month phases: 0.22 / 0.79 / 0.97 (v12) """
    assert np.allclose(tbode4.q_phases(2.5, [1/6]*3), [0.223, 0.791, 0.968], atol=1e-3)


def test_solve_round_trip():
    """ solve_v12() finds mu_f and h that give the died and lost shares, and kappa that makes hidden failures a share eta of recorded successes """
    w = tbode4.phase_lengths(0.5, 1/6, 1/12)
    q = tbode4.q_phases(2.5, w)
    r = tbode4.solve_v12(0.76, 0.05, 0.039, 0.019, 0.05, 0.7, w, q, bg=0.01)
    o = r.shares
    assert r.feasible and r.residual < 1e-12
    assert abs(o.died - 0.039) < 1e-12 and abs(o.lost - 0.019) < 1e-12 and abs(o.hidden/o.success - 0.05) < 1e-12
    assert abs(o.died + o.lost + o.recorded_failure + o.success - 1) < 1e-12
    assert not tbode4.solve_v12(0.76, 0.5, 0.039, 0.019, 0.05, 0.7, w, q).feasible # Early deaths alone exceed d: mu_f < 0
    assert 'kappa > 1' in tbode4.solve_v12(0.99, 0.0, 0.039, 0.019, 0.09, 0.9, w, q).reason # Too few failures for the hidden share


def test_solve_v13():
    """ solve_v13(): kappa drawn, eta an output. The same mu_f and h as solve_v12(), and the inverse of its kappa: solve_v12's kappa for an eta
    gives that eta back. A kappa that solve_v12() rejects (kappa > 1 for eta) is feasible; only mu_f < 0 is rejected """
    w = tbode4.phase_lengths(0.5, 1/6, 1/12)
    q = tbode4.q_phases(2.5, w)
    a = tbode4.solve_v12(0.76, 0.05, 0.039, 0.019, 0.05, 0.7, w, q, bg=0.01)
    b = tbode4.solve_v13(0.76, 0.05, 0.039, 0.019, 0.7, a.kappa, w, q, bg=0.01, half_life=3.5/12)
    assert b.feasible and b.mu_f == a.mu_f and b.h == a.h
    assert abs(b.eta - 0.05) < 1e-12 and abs(b.shares.eta - b.shares.hidden/b.shares.success) < 1e-15
    o = b.shares
    assert abs(o.eta - o.hidden/(o.complete_cure + o.relapse + o.hidden)) < 1e-12 # Recorded successes: true cures and hidden failures
    assert abs(o.recorded_failure - (1 - b.kappa)*o.F) < 1e-15 and 'relapse_12' in o
    assert tbode4.solve_v12(0.9, 0.1, 0.039, 0.019, 0.09, 0.9, w, q).reason == 'kappa > 1'
    etas = []
    for kappa in [0.0, 0.5, 1.0]:
        r = tbode4.solve_v13(0.9, 0.1, 0.039, 0.019, 0.9, kappa, w, q)
        assert r.feasible, kappa
        etas.append(r.eta)
    assert etas[0] == 0 and etas[2] < 0.09 and np.all(np.diff(etas) > 0) # eta rises with kappa, and can't reach 0.09 here
    assert tbode4.solve_v13(0.9, 0.1, 0.039, 0.019, 0.9, 1.0, w, q).shares.recorded_failure == 0
    assert tbode4.solve_v13(0.76, 0.5, 0.039, 0.019, 0.7, 0.5, w, q).reason == 'mu_f < 0'


def test_tb_death_on_treatment():
    """ Rule A's averaged hazard (v13, decision 10): m_1 = mu0 + (1 − c) mu_f; after, the fail track's share of those on treatment × mu_f, from
    survival in closed form; the same by brute force, people followed in small steps; and the start of a phase is its largest value """
    w = [1/6]*3
    c, mu0, mu_f, h, bg = 0.8, 0.1, 0.6, 0.4, 0.01
    m = tbode4.tb_death_on_treatment(c, mu0, mu_f, h, w, bg)
    assert abs(m[0] - (mu0 + (1 - c)*mu_f)) < 1e-15
    Sc = np.exp(-(mu0 + h + bg)/6); Sf = np.exp(-(mu0 + mu_f + h + bg)/6)
    assert abs(m[1] - (1 - c)*Sf/(c*Sc + (1 - c)*Sf)*mu_f) < 1e-15
    Sc2, Sf2 = Sc*np.exp(-(h + bg)/6), Sf*np.exp(-(mu_f + h + bg)/6)
    assert abs(m[2] - (1 - c)*Sf2/(c*Sc2 + (1 - c)*Sf2)*mu_f) < 1e-15
    n = 60_000 # Small steps through the course: the average hazard among those on treatment, at each phase's start and over it
    t = (np.arange(3*n) + 0.5)/(6*n)
    k = np.minimum((t*6).astype(int), 2)
    hc = np.where(k == 0, mu0, 0.0); hf = hc + mu_f
    Sc_t = np.exp(-np.concatenate([[0], np.cumsum((hc + h + bg)/(6*n))]))[:-1]; Sf_t = np.exp(-np.concatenate([[0], np.cumsum((hf + h + bg)/(6*n))]))[:-1]
    avg = (c*Sc_t*hc + (1 - c)*Sf_t*hf)/(c*Sc_t + (1 - c)*Sf_t)
    for j in range(3):
        seg = avg[j*n:(j + 1)*n]
        assert abs(seg[0] - m[j]) < 1e-4 and seg.max() <= m[j] + 1e-12 and np.all(np.diff(seg) <= 1e-15), j
    assert np.allclose(tbode4.tb_death_on_treatment(c, mu0, [mu_f]*3, h, w, bg), m) # mu_f by phase
    assert np.allclose(tbode4.tb_death_on_treatment(1.0, mu0, mu_f, h, w, bg), [mu0, 0, 0]) # The cure track alone


def test_cohort_matches_closed_form():
    """ fastode_age: a cohort's outcome shares from symptomatic TB against outcome_shares_v12(), within 2e-5 at weekly steps and 5e-4 at monthly """
    for h, tol in [(1/52, 2e-5), (1/12, 5e-4)]:
        out, w, kw = cohort(h)
        starts = total(out, 'tx_start')
        want = tbode4.outcome_shares_v12(kw['c'], kw['mu0'], kw['mu_f'], kw['ltfu'], tbode4.q_phases(2.5, w), w, kw['sigma'], kw['kappa'])
        got = dict(died_tb=total(out, 'deaths')/starts, lost=total(out, 'ltfu')*h/starts, complete_cure=total(out, 'cure_complete')/starts,
                   relapse=total(out, 'relapse_enter')/starts, hidden=total(out, 'tx_fail_hidden')/starts, recorded_failure=total(out, 'tx_fail_rec')/starts)
        for k, v in got.items():
            assert abs(v - want[k]) < tol, (h, k, v, want[k])
        hid = total(out, 'tx_fail_hidden') # eta from the run's completions (tx_targets_v13(), over every year)
        eta = hid/(total(out, 'cure_complete') + total(out, 'relapse_enter') + hid)
        assert abs(eta - want.eta) < tol*10, (h, eta, want.eta)
        assert abs(fa.tx_targets_v13(out, eta_years=(2000, 2019))['eta'] - eta) < 1e-12
        assert out.on_treatment[-1] < 1e-12 # Every course has ended
        assert abs(total(out, 'tx_start_pt') - (starts - (1 - out.X[fa.Y].sum()))) < 1e-9 # Every start after the first is by someone previously treated


def test_starting_states():
    """ Every starting state (v12's table; exp 40's README): courses end in treated or back in the starting state, never worse; only two-track
    states fail or relapse; without TB disease, nobody is cured and nobody is recorded as failed """
    allowed = dict(asymptomatic={'asymptomatic', 'asymptomatic_pt', 'treated', 'relapsing_asymptomatic'}, non_infectious={'non0', 'non0_pt', 'treated'},
                   infection={'infection', 'infection_pt', 'treated'}, susceptible={'susceptible', 'susceptible_pt'}, treated={'treated'})
    for origin, ok in allowed.items():
        out, _, _ = cohort(1/52, origin=origin, table={} if origin == 'susceptible' else None)
        lay = out.layout
        X = out.X[:lay.ns].sum(axis=(1, 2))
        where = {lay.names[i] for i, v in enumerate(X) if v > 1e-12}
        assert where <= ok, (origin, where - ok)
        assert total(out, 'deaths') < 1e-12, origin # No TB death on treatment unless given (symptomatic TB only)
        if origin != 'asymptomatic':
            for k in ['tx_fail_rec', 'tx_fail_hidden', 'relapse_enter', 'cure_complete']:
                assert total(out, k) < 1e-12, (origin, k)
        else:
            assert total(out, 'tx_fail_rec') > 0 and total(out, 'relapse_enter') > 0


def test_exp35_unchanged():
    """ fastode_age with exp 35's options reproduces its run from before exp 40's changes exactly (make_fastode_age_reference.py) """
    ref = np.load(sc.thispath(__file__) / 'data' / 'fastode_age_tx35_reference.npz')
    got = ref35.results(ref35.run())
    assert set(ref.files) == set(got)
    for k in ref.files:
        assert np.array_equal(np.nan_to_num(got[k], nan=-1), np.nan_to_num(ref[k], nan=-1)), k


#%% TBTreatV12: the same course in v4's ODE and as agents

wk = 7/365 # Starsim's weekly step, in years (not 1/52), so the phases are whole steps
nat0 = {k: v for k, v in zero.items() if k not in ['k_latent', 'inf_non_remote', 'inf_asy_remote']} # tbsim.TB without remote latent infection


def v4_cohort(solver='ode', origin='symptomatic', n_agents=None, **kwargs):
    """ TBTreatV12's cohort with nothing but treatment from `origin` (as cohort()): starts at 0.3 per year until year 15, run to 20 """
    import starsim as ss
    w = tbode4.phase_lengths(0.5, 1/6, wk)
    kw = sc.mergedicts(course, kwargs)
    rate = ss.peryear(ss.timeseries({0.0: 0.3, 15.0 - 1e-6: 0.3, 15.0: 0.0}, interpolation='linear'))
    tb = tbode4.TBTreatV12(tx_from={origin: rate}, init={origin: 1.0}, ltfu_cure=tbode4.q_phases(2.5, w), tx_phase_dur=w, **kw, **nat0)
    size = dict(total_pop=1) if solver == 'ode' else dict(n_agents=n_agents)
    sim = ss.Sim(tb, solver=solver, start=0, stop=20, dt=ss.days(7), verbose=0, **size).run()
    return sim, w, kw


def v4_shares(sim):
    """ Per course: totals of TBTreatV12's flows ÷ every start (restarts included) """
    tb, r = sim.diseases.tb, sim.results.tb
    I = tb.tx_info
    tot = lambda names: sum(float(np.sum(r[n].values)) for n in names)
    starts = tot(I.start) + tot(I.restart)
    return starts, dict(died_tb=tot(I.deaths)/starts, lost=(tot(I.ltfu_cure) + tot(I.ltfu_back))/starts, lost_cured=tot(I.ltfu_cure)/starts,
                        complete_cure=tot(I.tx_cure)/starts, relapse=tot(I.relapse_enter)/starts, hidden=tot(I.hidden)/starts,
                        recorded_failure=tot(I.restart)/starts, eta=tot(I.hidden)/(tot(I.tx_cure) + tot(I.relapse_enter) + tot(I.hidden)))


def test_tbtreat_v12_cohort():
    """ TBTreatV12 in v4's ODE at weekly steps: a cohort's outcome shares per course equal outcome_shares_v12() to 1e-5; every start after the
    first is by someone previously treated (the tx_history stratification) """
    sim, w, kw = v4_cohort()
    starts, got = v4_shares(sim)
    want = tbode4.outcome_shares_v12(kw['c'], kw['mu0'], kw['mu_f'], kw['ltfu'], tbode4.q_phases(2.5, w), w, kw['sigma'], kw['kappa'])
    for k, v in got.items():
        assert abs(v - want[k]) < 1e-5, (k, v, want[k])
    r, tb = sim.results.tb, sim.diseases.tb
    by = np.asarray(r[tb.tx_info.start[0]].by('tx_history').values, dtype=float).sum(axis=0) # Starts by never and ever treated
    never_left = float(np.asarray(r.symptomatic.by('tx_history').values, dtype=float)[-1, 0])
    assert abs(by[0] - (1 - never_left)) < 1e-9 # Each person's first start, from the never treated
    assert abs(by[1] + sum(float(np.sum(r[n].values)) for n in tb.tx_info.restart) - (starts - by[0])) < 1e-9


def test_tbtreat_v12_agents():
    """ TBTreatV12 as agents (200,000, weekly): the same shares within 4 standard errors """
    sim, w, kw = v4_cohort(solver='abm', n_agents=200_000)
    starts, got = v4_shares(sim)
    want = tbode4.outcome_shares_v12(kw['c'], kw['mu0'], kw['mu_f'], kw['ltfu'], tbode4.q_phases(2.5, w), w, kw['sigma'], kw['kappa'])
    for k, v in got.items():
        se = np.sqrt(want[k]*(1 - want[k])/starts)
        assert abs(v - want[k]) < 4*se, (k, v, want[k], se)


def test_tbtreat_v12_starting_states():
    """ TBTreatV12 from every kind of starting state (exp 40's table), in v4's ODE: courses end in treated or back where they started; only
    two-track states fail or relapse; without TB disease, nobody is cured """
    allowed = dict(asymptomatic={'asymptomatic', 'treated', 'relapsing_asymptomatic'}, non_infectious={'non_infectious', 'treated'},
                   infection={'infection', 'treated'}, susceptible={'susceptible'}, treated={'treated'})
    for origin, ok in allowed.items():
        sim, _, _ = v4_cohort(origin=origin)
        tb, r = sim.diseases.tb, sim.results.tb
        where = {k for k in tb.states if k in r and float(r[k].values[-1]) > 1e-9}
        assert where <= ok, (origin, where - ok)
        I = tb.tx_info
        tot = lambda names: sum(float(np.sum(r[n].values)) for n in names)
        assert tot(I.deaths) == 0, origin # No TB death on treatment unless given (symptomatic TB only)
        if origin == 'asymptomatic':
            assert tot(I.restart) > 0 and tot(I.relapse_enter) > 0
        else:
            assert not I.restart and not I.relapse_enter, origin
        if origin in ['susceptible', 'treated']:
            assert not I.tx_cure and not I.ltfu_cure, origin # Nothing to cure


def test_tbtreat_v12_matches_fastode_age():
    """ The whole model (transmission, natural history, the v12 course) in v4's ODE against fastode_age (mid-step force of infection), weekly,
    without ages or demography: prevalence and notifications within 5e-5 (relative), and the previously treated shares of notifications and prevalent TB within 5e-5, over 10 years """
    import starsim as ss
    pi = 0.3518
    nat = dict(beta=22.10, trans_asymp=0.7488, rr_reinfection_cleared=pi, rr_reinfection_rec=pi, rr_reinfection_treat=pi, rr_reinfection_inf=pi, inf_cle=0.6638,
               inf_non=0.3153, inf_asy=0.3735, k_latent=7.517, inf_non_remote=0.0038, inf_asy_remote=0.0045, non_rec=0.2207, non_asy=0.2776, asy_non=1.612,
               asy_sym=0.7560, sym_asy=0.7593)
    init = dict(infection=0.012, infection_remote=0.25, cleared=0.2, recovered=0.03, non_infectious=0.003, asymptomatic=0.002, symptomatic=0.001)
    w = tbode4.phase_lengths(0.5, 1/6, wk)
    q = tbode4.q_phases(2.5, w)
    kw = dict(c=0.76, sigma=0.3, kappa=0.4, half_life=3.5/12, mu0=0.1, mu_f=0.4, ltfu=0.3)
    tb = tbode4.TBTreatV12(tx_rate=0.8, init=init, ltfu_cure=q, tx_phase_dur=w, sym_dead=0.3, mu=0, **kw, **nat)
    o = tbode4.tx_outputs(ss.Sim(tb, solver='ode', start=0, stop=10, dt=ss.days(7), total_pop=1, verbose=0).run())
    with warnings.catch_warnings():
        warnings.simplefilter('ignore')
        f = fa.run_cohort(fo.make_pars(**nat, mu=0, sym_dead=0.3, tx_rate=0.8), wk, 0, 10, table=init, demog=fa.ConstantDemography(fa.cohort_grid(wk)),
                          tx=fa.tx_options_v12(wk, ltfu_cure=q, **kw), foi='mid')
    pairs = dict(prevalence=(o.prevalence, f.prevalence), notifications=(o.notifications, f.notifications),
                 share_notif_pt=(o.share_notif_pt, f.tx_start_pt/f.tx_start), share_prev_pt=(o.share_prev_pt, f.prev_pt))
    n = min(len(o.prevalence), len(f.prevalence)) - 1
    for k, (a, b) in pairs.items():
        a, b = np.asarray(a[1:n]), np.asarray(b[1:n])
        dev = np.nanmax(np.abs(a - b)) if k.startswith('share') else np.nanmax(np.abs(a/b - 1)) # The shares start at 0: compared absolutely
        assert dev < 5e-5, (k, dev)
