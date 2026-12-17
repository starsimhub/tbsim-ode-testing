"""
v14's additions to the treatment model (treatment_parameters_v14.docx, decisions 13–14; exp 46): over-detection by sector (private.py), r_n from the
course's closed form, and unnotified private treatment as TBTreatV12's option, in v4's ODE and as agents.

    PYTHONPATH=v4 v4/.venv/bin/python -m pytest v4/tests/test_treat_v14.py
"""
import numpy as np
import sciris as sc
import starsim as ss
import tbode4

wk = 7/365
zero = dict(beta=0, trans_asymp=0, inf_cle=0, inf_non=0, inf_asy=0, non_rec=0, non_asy=0, asy_non=0, asy_sym=0, sym_asy=0, sym_dead=0.0, mu=0)
course = dict(c=0.76, sigma=0.7, kappa=0.3, half_life=3.5/12, mu0=0.1, mu_f=0.4, ltfu=0.5)
ratio, r_u = 1.5, 0.3 # Unnotified starts per notified start, and their share to relapsing


def annual_mean(fn, y, n=1000):
    return float(np.mean(fn(y + (np.arange(n) + 0.5)/n)))


def test_over_detection():
    """ s(t) and od(t) as annual means reproduce private_sector_notes.md: s 0.004 / 0.107 / 0.283 / 0.327 in 2012 / 2015 / 2019 / 2024, 0 before
    2012; at f = 0.6, od_pub 0.22, od_priv 0.64, od 0.22 / 0.25 / 0.32 / 0.33 in 2010 / 2015 / 2019 / 2024; od(2019) 0.47 / 0.56 / 0.66 at f = 0.8 / 0.9 / 1 """
    s = [annual_mean(tbode4.s_private, y) for y in [2011, 2012, 2015, 2019, 2024]]
    assert s[0] == 0 and np.allclose(s[1:], [0.004, 0.107, 0.283, 0.327], atol=6e-4), s
    assert abs(tbode4.od_sector(0.6, tbode4.x_pub) - 0.22) < 5e-3 and abs(tbode4.od_sector(0.6, tbode4.x_priv) - 0.64) < 5e-3
    od = [annual_mean(lambda t: tbode4.od_t(0.6, t), y) for y in [2010, 2015, 2019, 2024]]
    assert np.allclose(od, [0.22, 0.25, 0.32, 0.33], atol=6e-3), od
    assert np.allclose([annual_mean(lambda t: tbode4.od_t(f, t), 2019) for f in [0.8, 0.9, 1.0]], [0.47, 0.56, 0.66], atol=6e-3)
    assert tbode4.od_t(0.0, 2019) == 0


def test_schedules_death_split():
    """ v14_schedules(d_u=...) splits the unnotified rate into a dying share d_u (linear between knots) and the rest, summing to the rate without it """
    args = (0.6, 0.8, 0.7, 0.55, 0.5, 0.4, {1995: 0.2, 2024: 0.3})
    d_u = {1995: 0.03, 2024: 0.05}
    a, b = tbode4.v14_schedules(*args, end=2030), tbode4.v14_schedules(*args, end=2030, d_u=d_u)
    assert a.tx_unnotified_death is None
    vals = lambda ts: np.array([float(v.value) for v in ts.values]) # The grid's rates (per year)
    tot, die, live = vals(a.tx_unnotified), vals(b.tx_unnotified_death), vals(b.tx_unnotified)
    assert np.array_equal(a.tx_unnotified.times, b.tx_unnotified_death.times)
    d = np.interp(b.tx_unnotified.times, [1995, 2024], [0.03, 0.05])
    on = tot > 0
    assert np.allclose(die + live, tot, rtol=1e-14, atol=0) and np.max(np.abs(die[on]/tot[on] - d[on])) < 1e-12


def test_u_and_p():
    """ u(t): u_pre to 2015, linear to 2019 and 2024, constant after; P = u ÷ (1 − u) """
    u = tbode4.u_t([2000, 2015, 2017, 2019, 2024, 2030], 0.55, 0.5, 0.4)
    assert np.allclose(u, [0.55, 0.55, 0.4125, 0.275, 0.11, 0.11])
    assert np.allclose(tbode4.p_t(2000, 0.5, 0.5, 0.5), 1.0)



def test_schedules_pre1995():
    """ v14_schedules(pre1995=...) (exp 51): 0 to 1980, linear to ρ₉₄ in 1994, held to 1995, P (1 + od) θ + (1 − s) ρ₉₄ to 2005, unchanged after;
    θ, P and the other functions are unchanged, and pre1995=None reproduces the default exactly """
    args = (0.6, 0.8, 0.7, 0.55, 0.5, 0.4, {1995: 0.2, 2024: 0.3})
    a, b = tbode4.v14_schedules(*args, end=2030, p_scale=0.8), tbode4.v14_schedules(*args, end=2030, p_scale=0.8, pre1995=dict(start=1980, rate=0.2, fade_end=2005))
    c = tbode4.v14_schedules(*args, end=2030, p_scale=0.8, pre1995=None)
    assert np.array_equal(a.times, c.times) and np.array_equal(a.unnotified(a.times), c.unnotified(c.times))
    t = np.array([1975, 1980, 1987, 1994, 1994.5, 1995, 2000, 2005, 2010, 2025])
    base = a.unnotified(t)
    assert np.allclose(b.unnotified(t[:5]), [0, 0, 0.1, 0.2, 0.2], rtol=0, atol=1e-12)
    assert np.allclose(b.unnotified(t[5:7]), [0.2 + base[5], 0.5*0.2 + base[6]], rtol=1e-12, atol=0)
    z = tbode4.v14_schedules(*args, end=2030, p_scale=0.8, pre1995=dict(rate=0.0)) # ρ₉₄ = 0: the default's rates on a longer grid
    assert np.allclose(z.unnotified(t), base, rtol=0, atol=0)
    assert np.allclose(b.unnotified(t[7:]), base[7:], rtol=1e-12, atol=0)
    vals = lambda ts: np.array([float(v.value) for v in ts.values])
    g = np.array(b.tx_unnotified.times, dtype=float)
    assert g[0] == 1980 and np.allclose(vals(b.tx_unnotified), b.unnotified(g), rtol=1e-12, atol=0)
    tt = np.linspace(1995, 2030, 141)
    for k in ['theta', 'od', 'p', 'u', 'coverage']:
        assert np.array_equal(getattr(a, k)(tt), getattr(b, k)(tt)), k
    d = tbode4.v14_schedules(*args, end=2030, pre1995=dict(rate=0.2), d_u={1995: 0.03, 2024: 0.05})
    assert np.allclose(vals(d.tx_unnotified_death)/(vals(d.tx_unnotified) + vals(d.tx_unnotified_death) + 1e-300), np.interp(np.array(d.tx_unnotified.times, dtype=float), [1995, 2024], [0.03, 0.05])*(vals(d.tx_unnotified) > 0), atol=1e-12)


def test_p_scale():
    """ v14_schedules(p_scale=k) multiplies the unnotified rate and P by k, and leaves θ, od, u and coverage unchanged (exp 48; r_u is passed through as given) """
    args = (0.6, 0.8, 0.7, 0.55, 0.5, 0.4, {1995: 0.2, 2024: 0.3})
    a, b = tbode4.v14_schedules(*args, end=2030), tbode4.v14_schedules(*args, end=2030, p_scale=0.48)
    t = np.linspace(1995, 2030, 141)
    assert np.allclose(b.unnotified(t), 0.48*a.unnotified(t), rtol=1e-14, atol=0) and np.allclose(b.p(t), 0.48*a.p(t), rtol=1e-14, atol=0)
    for k in ['theta', 'od', 'u', 'coverage']:
        assert np.array_equal(getattr(a, k)(t), getattr(b, k)(t)), k


def cohort(solver='ode', n_agents=None, unnotified=True, analyzers=None, split=None, death=None, **kwargs):
    """ A cohort in symptomatic TB with nothing but treatment: notified at 0.3 per year and (optionally) unnotified at `ratio` × that, until year 15 """
    w = tbode4.phase_lengths(0.5, 1/6, wk)
    kw = sc.mergedicts(course, kwargs)
    step = lambda v: ss.peryear(ss.timeseries({0.0: v, 15.0 - 1e-6: v, 15.0: 0.0}, interpolation='linear'))
    extra = dict(tx_unnotified=step(ratio*0.3), r_unnotified=r_u) if unnotified else {}
    if split is not None: # Split returns (exp 47): (relapse share, share staying in symptomatic TB)
        extra.update(r_unnotified=split[0], r_unnotified_stay=split[1])
    if death is not None: # TB deaths on unnotified treatment (exp 50): a share `death` of unnotified starts die, the rest as above
        extra.update(tx_unnotified=step(ratio*0.3*(1 - death)), tx_unnotified_death=step(ratio*0.3*death))
    tb = tbode4.TBTreatV12(tx_rate=step(0.3), init={'symptomatic': 1.0}, ltfu_cure=tbode4.q_phases(2.5, w), tx_phase_dur=w, **extra, **kw, **zero)
    size = dict(total_pop=1) if solver == 'ode' else dict(n_agents=n_agents)
    sim = ss.Sim(tb, solver=solver, start=0, stop=20, dt=ss.days(7), analyzers=analyzers, verbose=0, **size).run()
    return sim, w, kw


def flows(sim):
    tb, r = sim.diseases.tb, sim.results.tb
    I = tb.tx_info
    f = lambda names: sum((np.asarray(r[n].values, dtype=float) for n in names), np.zeros(len(r.symptomatic.values)))
    return I, f


def test_returns_notified():
    """ r_n from the closed form equals the share of notified courses returning to TB in v4's ODE (fail-track completions and losses not cured,
    per start), to 1e-5 """
    sim, w, kw = cohort(unnotified=False)
    I, f = flows(sim)
    starts = f(I.start).sum() + f(I.restart).sum()
    got = (f(I.tx_done_fail).sum() + f(I.ltfu_back).sum())/starts
    want = tbode4.returns_notified(tbode4.outcome_shares_v12(kw['c'], kw['mu0'], kw['mu_f'], kw['ltfu'], tbode4.q_phases(2.5, w), w, kw['sigma'], kw['kappa']))
    assert abs(got - want) < 1e-5, (got, want)


def test_unnotified_ode():
    """ In v4's ODE: unnotified starts ÷ notified first starts = the rates' ratio in every step; its share to relapsing = r_u; everyone it moves is
    previously treated; notifications leave it out """
    sim, w, kw = cohort()
    I, f = flows(sim)
    assert I.unnotified == ['tx_unnotified_symptomatic']
    unn, start = f(I.unnotified), f(I.start)
    on = start > 1e-12
    assert np.max(np.abs(unn[on]/start[on] - ratio)) < 1e-9
    assert abs(f(I.unnotified_relapse).sum()/unn.sum() - r_u) < 1e-12
    assert abs(f(I.unnotified_relapse).sum() + f(I.unnotified_cure).sum() - unn.sum()) < 1e-12
    by = np.asarray(sim.results.tb[I.unnotified[0]].by('tx_history').values, dtype=float).sum(axis=0) # Counted at the level people leave
    never_left = float(np.asarray(sim.results.tb.symptomatic.by('tx_history').values, dtype=float)[-1, 0])
    for state in ['treated', 'relapsing', 'relapsing_unnotified']: # Never-treated people in the states only treatment leads to: none
        assert float(np.asarray(sim.results.tb[state].by('tx_history').values, dtype=float)[:, 0].max()) < 1e-12
    first_starts = by[0] + float(np.asarray(sim.results.tb[I.start[0]].by('tx_history').values, dtype=float).sum(axis=0)[0])
    assert abs(first_starts - (1 - never_left)) < 1e-9 # Each person leaves never-treated once, by a notified or an unnotified start
    o = tbode4.tx_outputs(sim)
    assert np.allclose(o.notifications, (f(I.start) + f(I.restart))/np.asarray(sim.results.alive.values)/sim.t.dt_year)
    assert np.allclose(o.unnotified, unn/np.asarray(sim.results.alive.values)/sim.t.dt_year)


def test_unnotified_returns():
    """ Returns after unnotified treatment go through their own state, relapsing_unnotified: entered only from unnotified treatment, left only
    to symptomatic TB at the relapse rate, every entrant returning; counted apart from notified relapses (tx_outputs, ode_incidence) """
    sim, w, kw = cohort()
    I, f = flows(sim)
    r, tb = sim.results.tb, sim.diseases.tb
    assert I.relapse_unnotified == ['relapse_unnotified'] and 'relapse_unnotified' not in I.relapse
    back, enter = f(I.relapse_unnotified), f(I.unnotified_relapse)
    assert abs(back.sum() - enter.sum()) < 1e-6*enter.sum() # By year 20 everyone has returned (half-life 3.5 months, treatment to year 15)
    year = np.asarray(sim.t.yearvec, dtype=float)
    a = np.asarray(r.relapsing_unnotified.values, dtype=float)[(year > 15.1) & (year < 17)] # No entries after year 15: the relapse rate alone
    assert np.max(np.abs(a[1:]/a[:-1] - np.exp(-np.log(2)/kw['half_life']*sim.t.dt_year))) < 1e-8 # One step of exact decay (RK4)
    notified = f(I.relapse_enter).sum()
    assert abs(f(I.relapse).sum() - notified) < 1e-6*notified # Notified relapses alone through relapsing
    o = tbode4.tx_outputs(sim)
    alive = np.asarray(sim.results.alive.values, dtype=float)
    assert np.allclose(o.relapse_unnotified, back/alive/sim.t.dt_year) and np.allclose(o.relapse, f(I.relapse)/alive/sim.t.dt_year)
    inc = tbode4.ode_incidence(sim, 0.0)
    assert np.allclose(inc.unnotified_returns, back) # (Its `first` is undefined here: the cohort's non-infectious exit rate is 0)


def test_unnotified_off_by_default():
    """ Without tx_unnotified, TBTreatV12 has no unnotified transition or state (the rest of v4/tests/ checks v13's model is unchanged) """
    sim, _, _ = cohort(unnotified=False)
    I, f = flows(sim)
    tb = sim.diseases.tb
    assert not I.unnotified and not I.relapse_unnotified and 'tx_unnotified_symptomatic' not in tb.transitions and 'relapsing_unnotified' not in tb.states


def test_unnotified_agents():
    """ As agents (200,000, weekly): unnotified ÷ notified first starts and the share to relapsing within 4 standard errors; the Incidence
    analyzer counts returns after unnotified treatment apart, as the transition does """
    sim, w, kw = cohort(solver='abm', n_agents=200_000, analyzers=[tbode4.Incidence()])
    I, f = flows(sim)
    unn, start, rel = f(I.unnotified).sum(), f(I.start).sum(), f(I.unnotified_relapse).sum()
    p = ratio/(1 + ratio) # Each exit from symptomatic TB to treatment is unnotified with this chance
    se = np.sqrt(p*(1 - p)/(unn + start))
    assert abs(unn/(unn + start) - p) < 4*se, (unn/(unn + start), p, se)
    se = np.sqrt(r_u*(1 - r_u)/unn)
    assert abs(rel/unn - r_u) < 4*se, (rel/unn, r_u, se)
    an = [a for a in sim.analyzers.values() if isinstance(a, tbode4.Incidence)][0]
    back = f(I.relapse_unnotified)
    assert back.sum() > 1000 and np.array_equal(an.unnotified_returns, back) # The same agents, step by step
    assert np.array_equal(an.relapses, f(I.relapse) + back)


r_rel, r_stay = 0.1, 0.2 # Split returns: relapse share and share staying, together r_u


def test_split_ode():
    """ Split returns (exp 47) in v4's ODE: unnotified courses go to relapsing_unnotified, stay in symptomatic TB, or are cured, in the shares given;
    those staying move to previously treated; with nobody staying, the model equals the unsplit one """
    sim, w, kw = cohort(split=(r_rel, r_stay))
    I, f = flows(sim)
    r = sim.results.tb
    name = I.unnotified[0]
    assert I.unnotified_stay == [f'{name}.symptomatic']
    unn = f(I.unnotified).sum()
    for key, share in [(f'{name}.relapsing_unnotified', r_rel), (f'{name}.symptomatic', r_stay), (f'{name}.treated', 1 - r_rel - r_stay)]:
        assert abs(f([key]).sum()/unn - share) < 1e-9, (key, f([key]).sum()/unn, share)
    never_left = float(np.asarray(r.symptomatic.by('tx_history').values, dtype=float)[-1, 0])
    by = np.asarray(r[name].by('tx_history').values, dtype=float).sum(axis=0)
    first_starts = by[0] + float(np.asarray(r[I.start[0]].by('tx_history').values, dtype=float).sum(axis=0)[0])
    assert abs(first_starts - (1 - never_left)) < 1e-9 # Staying counts as leaving never-treated, once
    o = tbode4.tx_outputs(sim)
    assert np.allclose(o.unnotified_stay, f(I.unnotified_stay)/np.asarray(sim.results.alive.values)/sim.t.dt_year)
    a, b = cohort(split=(r_u, 0.0))[0], cohort()[0] # Nobody staying: the unsplit model
    for k in ['symptomatic', 'treated', 'relapsing', 'relapsing_unnotified']:
        assert np.max(np.abs(np.asarray(a.results.tb[k].values) - np.asarray(b.results.tb[k].values))) < 1e-12, k


def test_split_agents():
    """ Split returns as agents (200,000, weekly): the three shares within 4 standard errors; the Incidence analyzer keeps the episode open for
    those staying (everyone symptomatic at the end is flagged, since all started symptomatic and nobody worsens from non-infectious TB here) """
    sim, w, kw = cohort(solver='abm', n_agents=200_000, analyzers=[tbode4.Incidence()], split=(r_rel, r_stay))
    I, f = flows(sim)
    name = I.unnotified[0]
    unn = f(I.unnotified).sum()
    for key, share in [(f'{name}.relapsing_unnotified', r_rel), (f'{name}.symptomatic', r_stay), (f'{name}.treated', 1 - r_rel - r_stay)]:
        se = np.sqrt(share*(1 - share)/unn)
        assert abs(f([key]).sum()/unn - share) < 4*se, (key, f([key]).sum()/unn, share, se)
    an = [a for a in sim.analyzers.values() if isinstance(a, tbode4.Incidence)][0]
    sym = np.asarray(sim.diseases.tb.symptomatic.uids)
    assert f([f'{name}.symptomatic']).sum() > 1000 and an.flag[sym].all()


d_die = 0.05 # TB deaths on unnotified treatment: share of unnotified starts (exp 50)


def test_unnotified_death_ode():
    """ TB deaths on unnotified treatment (exp 50) in v4's ODE: a share d_die of unnotified starts die (from symptomatic TB, as TB deaths); the rest
    split into relapsing, staying and cured in the shares given; the deaths are in tx_outputs' mortality and mortality_unnotified """
    sim, w, kw = cohort(split=(r_rel, r_stay), death=d_die)
    I, f = flows(sim)
    assert I.tb_death_unnotified == ['tb_death_unnotified']
    unn, die = f(I.unnotified), f(I.tb_death_unnotified)
    on = unn > 1e-12
    assert np.max(np.abs(die[on]/(unn[on] + die[on]) - d_die)) < 1e-9
    name = I.unnotified[0]
    for key, share in [(f'{name}.relapsing_unnotified', r_rel), (f'{name}.symptomatic', r_stay), (f'{name}.treated', 1 - r_rel - r_stay)]:
        assert abs(f([key]).sum()/unn.sum() - share) < 1e-9, key
    o = tbode4.tx_outputs(sim)
    alive, dt = np.asarray(sim.results.alive.values, dtype=float), sim.t.dt_year
    assert np.allclose(o.mortality_unnotified, die/alive/dt)
    a = tbode4.tx_outputs(cohort(split=(r_rel, r_stay))[0])
    unn0 = (a.unnotified*alive).sum() # Unnotified exits from symptomatic TB without deaths: about the same total, now split with the dying
    assert abs((unn.sum() + die.sum())/dt - unn0) < 0.02*unn0
    assert np.all(o.mortality - o.mortality_unnotified >= -1e-12) and o.mortality_unnotified.sum() > 0


def test_unnotified_death_needs_unnotified():
    """ tx_unnotified_death without tx_unnotified is refused """
    try:
        tbode4.TBTreatV12(tx_rate=ss.peryear(0.3), tx_unnotified_death=ss.peryear(0.01), init={'symptomatic': 1.0}, **course, **zero)
    except ValueError:
        return
    raise AssertionError('tx_unnotified_death without tx_unnotified was accepted')


def test_unnotified_death_agents():
    """ TB deaths on unnotified treatment as agents (200,000, weekly): the dying share of unnotified exits within 4 standard errors, and the agents die """
    sim, w, kw = cohort(solver='abm', n_agents=200_000, split=(r_rel, r_stay), death=d_die)
    I, f = flows(sim)
    unn, die = f(I.unnotified).sum(), f(I.tb_death_unnotified).sum()
    se = np.sqrt(d_die*(1 - d_die)/(unn + die))
    assert die > 1000 and abs(die/(unn + die) - d_die) < 4*se, (die/(unn + die), d_die, se)
    alive = np.asarray(sim.results.alive.values, dtype=float)
    assert alive[0] - alive[-1] >= die # They leave the population (other TB deaths on treatment add to the fall)
