"""
One calibration draw: parameters in, every target out.

`draw(x)` runs the whole chain for one parameter dict (exp 46's design):

1. **Parameters:** `to_pars()` maps the dict to the natural history, the trend (the TB death rate and notified coverage over time) and v14's
   treatment values.
2. **A start:** the untreated endemic equilibrium without ages (`untreated_equilibrium()`, from tbode4.fastode), then 100 frozen years in
   Starsim's cohort ODE at 1950's demography, with the TB death rate at its 1995 value and no treatment (`frozen_sim()`). Its state by single
   year of age and sex is the run's starting table.
3. **The solves:** the loss-to-follow-up rate h and the TB death rate on a failing course mu_f at five knot years, chosen to reproduce WHO's
   died and lost shares of recorded outcomes, given the background death rate of people with symptomatic TB (`solve()`). A draw is rejected if
   TB death on treatment would exceed TB death from untreated symptomatic TB (the deaths rule).
4. **The run:** `main_sim()`, 1950-2041 as `tbode4.TBTreatV12`, with v14's schedules of notified and unnotified private treatment - or, where a
   draw carries exp 55's parameters (`tbode4.calib.total_coverage`), its single curve of total coverage and unnotified share - on India's
   WPP demography, single-year age groups aged by cohort, 2-month steps and one RK4 substep (CONVENTIONS.md 8 and 10).
5. **The outputs:** per-step series (`series()`), then every target and reported output (`run_targets()`).

A draw whose force of infection x step exceeded 0.5 is rerun at four RK4 substeps (CONVENTIONS.md 8).
"""
import os
import sys
import time
import warnings
import numpy as np
import sciris as sc
import starsim as ss

from .. import (WPP, age_edges, sexes, tb_states, wpp_edges, ode_demographics, settled_start, progression_targets, TBTreat, TBTreatV12,
                phase_lengths, q_phases, solve_v13, tb_death_on_treatment, outcome_shares_v12, returns_notified, v14_schedules, tx_outputs, treat)
from .. import fastode as fo
from .pars import to_pars, zeta_at, sym_dead_at, sym_dead_knots
from .targets import loglik, targets

__all__ = ['start', 'stop', 'h0', 'knots', 'window', 'years', 'draw', 'series', 'run_targets', 'solve', 'frozen_sim', 'main_sim', 'incidence',
           'population_by_age', 'untreated_equilibrium', 'progression', 'yearly_series', 'who_outcomes', 'notification_data', 'outcome_parts',
           'run_jobs', 'free_memory', 'memory_guard', 'n_eff', 'who_shares', 'who_lost', 'targets_calibrated', 'mort_to_prev',
           'mort_to_prev_window', 'targets_adopted']

here = sc.thispath(__file__)
datadir = here / 'data'

start, stop = 1950, 2041
h0 = 1/6                 # The calibration's step: 2 months (exp 43)
settle_years = 100       # The frozen start
width = 1.0              # Age groups: single years
foi_h_max, substeps_fast = 0.5, 4 # Rerun at four RK4 substeps above this force of infection x step (CONVENTIONS.md 8)
beta_max = 200           # tbsim bounds beta at 50 (proposal 08)
knots = [1999, 2003, 2014, 2023, 2024] # h and mu_f are solved here: WHO's lost-share knots, and the TB death rate's last
window = [2019, 2020, 2021, 2022, 2023] # Recorded failure, relapse by 12 months and eta: courses started in these years
lost_knots = [1999, 2003, 2014]          # Exp 53: the lost share is a target in these cohort years, pinning h's three earlier knots
years = np.arange(1995, 2042)
ss.solvers.Engine.group_bytes = 2e9

wpp = WPP()


def _outcome_schedule():
    """ WHO's died (constant) and lost shares of recorded outcomes by year (exp 35's outcome_schedule.csv) """
    import pandas as pd
    return pd.read_csv(datadir / 'outcome_schedule.csv').set_index('year')


_sched = _outcome_schedule()
d_share = float(_sched.died.iloc[0]) # WHO's died share, 1999-2023 (constant)
ell = lambda y: float(np.interp(y, _sched.index.values, _sched.lost.values)) # WHO's lost share in year y


#%% The start without ages, and the progression targets

def untreated_equilibrium(nat):
    """ The start without ages (tbode4.fastode's untreated equilibrium, births replacing deaths at 1/70): state shares, and the share of
    non-infectious TB already asymptomatic once """
    x = fo.equilibrium(fo.make_pars(**nat))
    if x is None:
        return None, None
    s = dict(zip(fo.names(fo.make_pars(**nat)), x))
    init = {k: s[k] for k in fo.state_names if k not in ['non0', 'non1']}
    init['non_infectious'] = s['non0'] + s['non1']
    return init, s['non1']/(s['non0'] + s['non1'])


def progression(nat):
    """ The progression targets (ProgressionY1, ProgressionRatio) from tbode4.latent's exact chain """
    chain = {k: nat[k] for k in ['inf_cle', 'inf_non', 'inf_asy', 'k_latent', 'inf_non_remote', 'inf_asy_remote', 'non_rec', 'non_asy']}
    return progression_targets(chain, 'two-state')


#%% Demography helpers

def by_age(res, **select):
    """ A result by single year of age: its values and the groups' lower edges """
    x = res.select(**select) if select else res
    b = x.by('age')
    return np.asarray(b.values, dtype=float), np.array(ss.data.age_edges(b.columns), dtype=float)


def mx_by_group(lows, y):
    """ WPP's death rates in year y for the groups with these lower edges, [sex, group] """
    idx = np.clip(np.digitize(lows, wpp_edges) - 1, 0, len(wpp_edges) - 1)
    return wpp.mx_at(y)[:, idx]


def bg_from(sym, lows, y):
    """ The background death rate of people with symptomatic TB, from their counts by [sex, group] in year y """
    return float((sym*mx_by_group(lows, y)).sum()/sym.sum())


_pop = None


def population_by_age():
    """
    People alive by sex and single year of age at mid-year, 1995-2041, from India's WPP demography without TB (Starsim's ODE, 2-month steps,
    aged by cohort): {year: [sex, group]}. The same for every draw, so it is computed once and cached in data/demography_pop.obj
    """
    global _pop
    if _pop is not None:
        return _pop
    fn = datadir / 'demography_pop.obj'
    if fn.exists():
        _pop = sc.load(fn)
        return _pop
    tb = TBTreat(init={'infection': 1e-12}, course='fixed', mu=0, beta=0)
    sim = ss.Sim(tb, demographics=ode_demographics(wpp), people=ss.population('India', year=start), total_pop=1.0, start=start, stop=stop,
                 dt=ss.years(h0), aging='cohort', solver=ss.solvers.ode(substeps=1), verbose=0)
    sim.stratify(age=age_edges(width), sex=sexes)
    with warnings.catch_warnings():
        warnings.simplefilter('ignore')
        sim.run()
    r = sim.results.tb
    names = [k for k in tb_states if k in r]
    yv = np.asarray(sim.t.yearvec, dtype=float)
    pop = np.stack([sum(by_age(r[k], sex=sx)[0] for k in names) for sx in sexes], axis=1)
    _pop = {int(y): pop[int(np.argmin(np.abs(yv - (y + 0.5))))] for y in years}
    sc.save(fn, _pop)
    return _pop


#%% The two runs

def frozen_sim(nat, trend, eq, h, substeps):
    """ The frozen start: 100 years of 1950's demography, no treatment, the TB death rate at its 1995 value, from the untreated equilibrium """
    nat = {k: v for k, v in nat.items() if k not in ['sym_dead', 'mu']}
    tb = TBTreat(init=eq, course='fixed', sym_dead=trend.sym_dead_1995, mu=0, **nat)
    sim = ss.Sim(tb, demographics=ode_demographics(wpp, frozen=True), people=ss.population('India', year=start), total_pop=1.0, start=start,
                 stop=start + settle_years, dt=ss.years(h), aging='cohort', solver=ss.solvers.ode(substeps=substeps), verbose=0)
    sim.stratify(age=age_edges(width), sex=sexes)
    return sim


def solve(nat, trend, tx, bg, h):
    """
    h (loss to follow-up) and mu_f (TB death on a failing course) at the knot years, the deaths rule, the shares of notified and unnotified
    courses that return to TB by year (r_n, r_u, r_rel), and the closed-form treatment targets. bg: the background death rate of people with
    symptomatic TB, {year: rate}

    With `tx.mu_f` and `tx.h_knots` given (exp 53), h and mu_f are those values rather than solved from WHO's died and lost shares, and the
    deaths rule is checked but should never fire, since mu_f is drawn below its limit (`mu_f_limit`).
    """
    widths = phase_lengths(0.5, 1/6, h)
    q = q_phases(tx.psi, widths)
    sol = sc.objdict(widths=widths, q=q, h={}, mu_f={}, reasons=set(), rule={})
    given = 'mu_f' in tx and 'h_knots' in tx
    for y in knots:
        if given: # Exp 53: calibrated, with h linear between its knots and held outside them
            interp = lambda d: float(np.interp(y, sorted(d), [d[k] for k in sorted(d)]))
            sol.h[y] = interp(tx.h_knots)
            sol.mu_f[y] = interp(tx.mu_f) if isinstance(tx.mu_f, dict) else float(tx.mu_f)
        else:
            r = solve_v13(tx.c, tx.mu0, d_share, ell(y), tx.sigma, tx.kappa, widths, q, bg=bg[y])
            sol.h[y], sol.mu_f[y] = r.h, r.mu_f
            sol.reasons.update(s for s in r.reason.split(', ') if s)
        m = tb_death_on_treatment(tx.c, tx.mu0, sol.mu_f[y], sol.h[y], widths, bg[y])
        sol.rule[y] = float(m.max()/sym_dead_at(trend, y))
        if sol.rule[y] > 1:
            sol.reasons.add('deaths rule')
    kx = np.array(knots, dtype=float)
    at = lambda kn, y: float(np.interp(y, kx, [kn[k] for k in knots]))
    shares = {y: outcome_shares_v12(tx.c, tx.mu0, at(sol.mu_f, y), at(sol.h, y), q, widths, tx.sigma, tx.kappa, bg=bg[y], half_life=tx.half_life) for y in years}
    sol.r_n = {int(y): returns_notified(shares[y]) for y in years}
    sol.r_rel = {int(y): float(shares[y].relapse) for y in years} # Relapse share of notified courses; unnotified courses' too, with split returns (exp 47)
    if not tx.get('unn_death', False) and not tx.get('delta', 0.0): # Exps 46-49
        sol.r_u = {int(y): sol.r_n[y] + tx.zeta*(1 - sol.r_n[y]) for y in years}
    else: # Exp 50: a share d_u (the notified course's TB deaths) dies; of the rest, zeta(y) returns; shares among those not dying
        d = {int(y): float(shares[y].died_tb) if tx.get('unn_death', False) else 0.0 for y in years}
        sol.r_u_all = {y: sol.r_n[y] + zeta_at(tx, y)*(1 - sol.r_n[y] - d[y]) for y in d} # Of all unnotified true-TB starts
        sol.r_u = {y: sol.r_u_all[y]/(1 - d[y]) for y in d}
        sol.r_rel = {y: sol.r_rel[y]/(1 - d[y]) for y in d}
        sol.d_u = d if tx.get('unn_death', False) else None
    o = [shares[y] for y in window]
    sol.closed = dict(recorded_failure=float(np.mean([v.recorded_failure for v in o])), relapse_12=float(np.mean([v.relapse_12 for v in o])),
                      eta=float(np.sum([v.hidden for v in o])/np.sum([v.success for v in o])), F=float(np.mean([v.F for v in o])),
                      died_solved=float(np.mean([v.died for v in o])))
    # Exp 53: the rest of WHO's four recorded shares over the window (they sum to 1 with recorded_failure), and the lost share at the early knots
    sol.closed.update({f'recorded_{k}': float(np.mean([v[k] for v in o])) for k in ('success', 'died', 'lost')})
    sol.closed.update({f'lost_{y}': float(shares[y].lost) for y in lost_knots})
    sol.shares = shares
    return sol


def main_sim(nat, trend, tx, sol, sched, init, h, substeps, unnotified=True, split=False):
    """
    1950-2041 as TBTreatV12 with v14's schedules (no unnotified private treatment if unnotified=False). split: returns after unnotified
    treatment split into relapse (the share r_rel(t)) and staying symptomatic (r_u(t) - r_rel(t)), both yearly and linear between (exp 47)
    """
    nat = {k: v for k, v in nat.items() if k not in ['sym_dead', 'mu']}
    nat['rr_reinfection_treat'] = tx.rr_treat
    sym_dead = ss.peryear(ss.timeseries(sym_dead_knots(trend), interpolation='linear')) # Exp 54: yearly knots when the fall is exponential
    extra = dict(tx_unnotified=sched.tx_unnotified, r_unnotified=sched.r_unnotified) if unnotified else {}
    if unnotified and sched.get('tx_unnotified_death', None) is not None: # Exp 50
        extra['tx_unnotified_death'] = sched.tx_unnotified_death
    if unnotified and split:
        yearly = lambda d: ss.timeseries({float(y): float(d[y]) for y in sorted(d)}, interpolation='linear')
        rel = sol.r_u if split == 'equiv' else sol.r_rel # 'equiv': every return through relapsing_unnotified, nobody staying (exp 47's check)
        extra.update(r_unnotified=yearly(rel), r_unnotified_stay=yearly({y: sol.r_u[y] - rel[y] for y in sol.r_u}))
    tb = TBTreatV12(init=init, tx_rate=sched.tx_rate, c=tx.c, sigma=tx.sigma, kappa=tx.kappa, half_life=tx.half_life, mu0=tx.mu0, mu_f=dict(sol.mu_f),
                    ltfu=dict(sol.h), ltfu_cure=sol.q, tx_phase_dur=sol.widths, sym_dead=sym_dead, mu=0, **extra, **nat)
    sim = ss.Sim(tb, demographics=ode_demographics(wpp), people=ss.population('India', year=start), total_pop=1.0, start=start, stop=stop,
                 dt=ss.years(h), aging='cohort', solver=ss.solvers.ode(substeps=substeps), verbose=0)
    sim.stratify(age=age_edges(width), sex=sexes)
    return sim


#%% Outputs

def incidence(sim, share_flagged):
    """
    First entries to asymptomatic TB per step plus relapses (people), as exp 43's starsim_incidence(): the never-asymptomatic part of
    non-infectious TB is carried forward with the exit rate non_rec + non_asy + the background death rate by age and sex. Relapses include
    returns after unnotified private treatment, also returned on their own so run_targets() can weight them by w
    """
    r, tb = sim.results.tb, sim.diseases.tb
    n = len(r['symptomatic'].values)
    get = lambda k: np.asarray(r[k].values, dtype=float) if k in r else np.zeros(n)
    rate = lambda name: float(getattr(tb, name).rate.raw.value)
    non_rec, non_asy = rate('recovery'), rate('worsening')
    yv = np.asarray(sim.t.yearvec, dtype=float)
    non = np.stack([by_age(r.non_infectious, sex=sx)[0] for sx in sexes], axis=1)
    lows = by_age(r.non_infectious, sex=sexes[0])[1]
    mxt = np.array([mx_by_group(lows, y) for y in yv])
    tot = non.sum(axis=(1, 2))
    mu = np.divide((non*mxt).sum(axis=(1, 2)), tot, out=np.zeros(n), where=tot > 0)
    dt = sim.t.dt_year
    inflow = get('latent_non') + get('remote_non')
    n0 = np.zeros(n); first_non = np.zeros(n)
    n0[0] = (1 - share_flagged)*get('non_infectious')[0]
    for i in range(n):
        rr = non_rec + non_asy + mu[i]
        decay = np.exp(-rr*dt)
        a = (1 - decay)/rr
        b = (dt - a)/(rr*dt)
        first_non[i] = non_asy*(n0[i]*a + inflow[i]*b)
        if i + 1 < n:
            n0[i+1] = n0[i]*decay + inflow[i]*(1 - decay)/(rr*dt)
    back = sum((get(k) for k in treat._tx(tb, 'relapse_unnotified', [])), np.zeros(n))
    relapse = sum((get(k) for k in treat._tx(tb, 'relapse', ['relapse'])), np.zeros(n)) + back
    return get('latent_asy') + get('remote_asy') + first_non + relapse, back


def series(sim, share_flagged, sched):
    """ Per-step series: stocks at t_i, flows over the step from t_i, as counts per person alive at t_i """
    r, tb = sim.results.tb, sim.diseases.tb
    alive = np.asarray(sim.results.alive.values, dtype=float)
    dt = sim.t.dt_year
    year = np.asarray(sim.t.yearvec, dtype=float)
    o = tx_outputs(sim)
    per = lambda x: np.asarray(x, dtype=float)*dt
    names = [k for k in tb.states if k in r and k not in set(getattr(tb, 'derived_state_names', []) or [])]
    pop_age, lows = by_age(r.susceptible)
    pop_age = sum(by_age(r[k])[0] for k in names)
    asy, sym = by_age(r.asymptomatic)[0], by_age(r.symptomatic)[0]
    asy_pt, sym_pt = by_age(r.asymptomatic, tx_history='ever')[0], by_age(r.symptomatic, tx_history='ever')[0]
    adult = lows >= 15 - 1e-9
    act15 = (asy + sym)[:, adult].sum(axis=1)
    sym_s = np.stack([by_age(r.symptomatic, sex=sx)[0] for sx in sexes], axis=1) # [time, sex, group]: the run's background death on treatment
    mid = year + dt/2
    first, back = incidence(sim, share_flagged)
    return sc.objdict(
        year=year, dt=dt, alive=alive/alive[0], prevalence=o.prevalence, prev_15=act15/pop_age[:, adult].sum(axis=1), prop_asy_15=asy[:, adult].sum(axis=1)/act15,
        prev_pt_15=(asy_pt + sym_pt)[:, adult].sum(axis=1)/act15, sym=sym.sum(axis=1)/alive, first=first/alive, back=back/alive, deaths=per(o.mortality), tx_start=per(o.notifications),
        tx_start_first=sum((np.asarray(r[k].values, dtype=float) for k in tb.tx_info.start), np.zeros(len(alive)))/alive,
        tx_start_pt=per(o.notifications_pt), hidden=per(o.hidden_failure), relapse_enter=per(o.relapse_enter), cure2=per(o.completed) - per(o.hidden_failure)
        - per(o.relapse_enter) - per(o.recorded_failure), unnotified=per(o.get('unnotified', np.zeros(len(alive)))),
        unnotified_relapse=per(o.get('unnotified_relapse', np.zeros(len(alive)))), unnotified_stay=per(o.get('unnotified_stay', np.zeros(len(alive)))), od=sched.od(mid), sym_s=sym_s, lows=lows,
        pop_check=float(np.max(np.abs(pop_age.sum(axis=1)/alive - 1))), min_comp=float(min(np.min(by_age(r[k])[0]) for k in names)))


def run_targets(s, prog, closed, w=1.0):
    """
    Every target and reported output from the series: point values at the step nearest 1 January; a year's flow as the rate over its steps x
    1 year (exp 37); reported notifications = (1 + od(t)) x notified starts, step by step; incidence counts a share w of returns after
    unnotified private treatment
    """
    year, dt = s.year, s.dt
    at = lambda y: int(np.argmin(np.abs(year - y)))
    inside = lambda y: (year >= y - 1e-9) & (year < y + 1 - 1e-9)
    total = lambda x, y: x[inside(y)].sum()/(inside(y).sum()*dt)
    count = lambda x, a, b: float((x*s.alive)[(year >= a - 1e-9) & (year < b + 1 - 1e-9)].sum())
    reported = (1 + s.od)*s.tx_start
    counted = s.first - (1 - w)*s.back
    inc = {y: total(counted, y) for y in [2005, 2015, 2020, 2024]}
    deaths = {y: total(s.deaths, y) for y in [2005, 2015, 2019, 2020, 2021, 2024]}
    notif = {y: total(reported, y) for y in [2015, 2019, 2024]}
    p15 = lambda y: s.prev_15[at(y)]
    hid = count(s.hidden, 2019, 2023)
    notif_pt = count(s.tx_start_pt, 2019, 2019)/count(s.tx_start, 2019, 2019)
    prev_pt = s.prev_pt_15[at(2020)]
    odds = lambda x: x/(1 - x)
    unn19, start19 = count(s.unnotified, 2019, 2019), count(s.tx_start, 2019, 2019)
    v = dict(prevalence=p15(2020), prop_asymptomatic=s.prop_asy_15[at(2020)], prev_to_inc=p15(2020)/inc[2020], mort_to_inc=deaths[2024]/inc[2024],
             # Exp 54: TB deaths per prevalent case per year, over the survey's field period. Always computed; a target only where an
             # experiment makes it one, and reported alongside mort_to_inc otherwise
             mort_to_prev=np.mean([deaths[y] for y in [2019, 2020, 2021]])/p15(2020),
             prev_to_notif=p15(2020)/notif[2019] if notif[2019] > 0 else np.nan, inc_ratio=inc[2024]/inc[2015], mort_ratio=deaths[2024]/deaths[2015],
             prev_2040_ratio=p15(2040)/p15(2020), notif_ratio=notif[2024]/notif[2015] if notif[2015] > 0 else np.nan,
             inc_ratio_2005=inc[2015]/inc[2005], mort_ratio_2005=deaths[2015]/deaths[2005],
             recorded_failure=closed['recorded_failure'], relapse_12=closed['relapse_12'], eta=closed['eta'], notif_pt=notif_pt,
             **{k: closed[k] for k in closed if k.startswith('recorded_') and k != 'recorded_failure' or k.startswith('lost_')}, # Exp 53
             # Outputs
             prev_pt=prev_pt, odds_ratio=odds(prev_pt)/odds(notif_pt), eta_run=hid/(count(s.cure2, 2019, 2023) + count(s.relapse_enter, 2019, 2023) + hid),
             unnotified_share_2019=unn19/(unn19 + start19), notifications_2019=notif[2019], notifications_2015=notif[2015], notifications_2024=notif[2024],
             od_2019=float(np.mean(s.od[inside(2019)])), reported_per_start_2019=count(reported, 2019, 2019)/start19 if start19 > 0 else np.nan,
             back_share_2020=total(s.back, 2020)/total(s.first, 2020), prevalence_15plus_1995=p15(1995), prevalence_all_2020=s.prevalence[at(2020)])
    return v | prog


def foi_h(sim, nat):
    """ The largest force of infection x step over a run (CONVENTIONS.md 8) """
    r = sim.results.tb
    v = lambda k: np.asarray(r[k].values, dtype=float)
    alive = np.asarray(sim.results.alive.values, dtype=float)
    return float(np.max(nat['beta']*(nat['trans_asymp']*v('asymptomatic') + v('symptomatic'))/alive)*sim.t.dt_year)


#%% One draw

def draw(x, h=h0, substeps=None, keep=False, unnotified=True, passes=1):
    """
    One whole draw. substeps=None: one RK4 substep, rerun at four if the force of infection x step exceeded 0.5. passes=2: solve again with the
    run's own background death rate of people with symptomatic TB, and rerun. Returns an objdict with `status` ('ok', 'rejected',
    'no_equilibrium', 'extinct', 'error'), `reasons`, `targets`, `loglik`, `solves`, `checks` and `secs`; with keep, the series too
    """
    if substeps is None:
        res = draw(x, h, 1, keep, unnotified, passes)
        res.reruns = 0
        if res.status == 'ok' and res.foi_h > foi_h_max:
            secs = res.secs
            res = draw(x, h, substeps_fast, keep, unnotified, passes)
            res.reruns, res.secs_first = 1, secs
        return res
    if passes == 2:
        first = draw(x, h, substeps, False, unnotified, 1)
        if first.status != 'ok':
            return first
        res = _draw(x, h, substeps, keep, unnotified, bg_given=first.checks.bg_run)
        res.secs += first.secs
        res.first_targets = first.targets
        return res
    return _draw(x, h, substeps, keep, unnotified)


def _draw(x, h, substeps, keep, unnotified, bg_given=None):
    res = sc.objdict(status='ok', reasons='', targets={}, loglik=-np.inf, substeps=substeps, foi_h=np.nan, secs=0.0, error='', x=dict(x))
    t0 = time.perf_counter()
    nat, trend, tx = to_pars(x)
    prog = progression(nat)
    nat = dict(nat, beta=ss.par(ss.peryear(nat['beta']), bounds=[0, beta_max]))
    try:
        eq, flagged = untreated_equilibrium({**nat, 'beta': float(x['beta'])})
        if eq is None:
            res.status = 'no_equilibrium'
            return res
        eq = {k: v for k, v in eq.items() if v > 0}
        with warnings.catch_warnings():
            warnings.simplefilter('ignore')
            sim1 = frozen_sim(nat, trend, eq, h, substeps).run()
        r1 = sim1.results.tb
        if float(np.asarray(r1.asymptomatic.values)[-1] + np.asarray(r1.symptomatic.values)[-1])/float(np.asarray(sim1.results.alive.values)[-1]) < 1e-9:
            res.status = 'extinct'
            return res
        st = settled_start(sim1)
        # The background death rate of people with symptomatic TB by year: the frozen start's symptomatic rate by sex and age, weighted by that
        # year's population (demography without TB) and WPP's death rates
        sym0 = np.stack([by_age(r1.symptomatic, sex=sx)[0][-1] for sx in sexes]) # [sex, group] at the end of the frozen run
        lows = by_age(r1.symptomatic, sex=sexes[0])[1]
        pop0 = np.stack([sum(by_age(r1[k], sex=sx)[0][-1] for k in tb_states if k in r1) for sx in sexes])
        rate0 = np.divide(sym0, pop0, out=np.zeros_like(sym0), where=pop0 > 0)
        pops = population_by_age()
        bg = {int(y): bg_from(rate0*pops[int(y)], lows, y) for y in years} if bg_given is None else dict(bg_given)
        sol = solve(nat, trend, tx, bg, h)
        res.solves = sc.objdict(h=sol.h, mu_f=sol.mu_f, rule=sol.rule, r_n=sol.r_n, r_u=sol.r_u, r_rel=sol.r_rel, bg=bg, closed=sol.closed, c=tx.c, mu0=tx.mu0,
                                d_u=sol.get('d_u', None), r_u_all=sol.get('r_u_all', None))
        if sol.reasons:
            res.status, res.reasons = 'rejected', ', '.join(sorted(sol.reasons))
            res.secs = time.perf_counter() - t0
            return res
        p_scale = (1 - x['x_u']*tx.f)/0.45 if 'x_u' in x else 1.0 # The true-TB share of unnotified courses from f, tau(f) = 1 - x_u f, against the review's 0.45 (exp 48)
        xp = dict(x_priv=tx.x_priv) if 'x_priv' in tx else {} # Exp 53, arm 2: the sectors' odds ratio calibrated
        if trend.get('total') is not None: # Exp 55 arm 1: one total-coverage curve and one unnotified share, in place of all three schedules
            cov = dict(total=trend.total)
        else: # v14's two schedules with arm 3's pre-1995 rate; under exp 55 arm 2 the two knots name total coverage, and nothing else changes
            cov = dict(u_pre=tx.u_pre, r2019=tx.r2019, r2024=tx.r2024, pre1995=dict(rate=x['rho94']) if 'rho94' in x else None)
            cov.update(dict(total_true=trend.true) if trend.get('true') is not None else dict(cov2010=trend.tx_covg_2010, cov2024=trend.tx_covg_2024))
        sched = v14_schedules(f=tx.f, r_u=sol.r_u, end=stop, p_scale=p_scale, d_u=sol.get('d_u', None), **cov, **xp)
        with warnings.catch_warnings():
            warnings.simplefilter('ignore')
            sim2 = main_sim(nat, trend, tx, sol, sched, st.init, h, substeps, unnotified, split=x.get('split', False)).run()
        s = series(sim2, flagged, sched)
        res.foi_h = max(foi_h(sim1, x), foi_h(sim2, x))
        res.targets = run_targets(s, prog, sol.closed, x.get('w', 1.0))
        res.loglik = loglik(res.targets)
        # The run's own background death rate of people with symptomatic TB, and the died share it gives over the window
        bg_run = {}
        for y in years:
            sel = (s.year >= y - 1e-9) & (s.year < y + 1 - 1e-9)
            w = s.sym_s[sel]
            bg_run[int(y)] = float(sum((w[i]*mx_by_group(s.lows, y)).sum() for i in range(len(w)))/w.sum())
        kx = np.array(knots, dtype=float)
        at = lambda kn, y: float(np.interp(y, kx, [kn[k] for k in knots]))
        died = [outcome_shares_v12(tx.c, tx.mu0, at(sol.mu_f, y), at(sol.h, y), sol.q, sol.widths, tx.sigma, tx.kappa, bg=bg_run[y]).died for y in window]
        res.checks = sc.objdict(bg_run=bg_run, died_run=float(np.mean(died)), died_solved=sol.closed['died_solved'], pop_check=s.pop_check, min_comp=s.min_comp,
                                drift=max(st.drift.values()))
        if keep:
            res.series = s
            mid = s.year + s.dt/2
            res.sched = sc.objdict(times=sched.times, unn_grid=sched.unnotified(sched.times), theta_grid=sched.theta(sched.times), mid=mid, p_mid=sched.p(mid),
                                   od_mid=sched.od(mid)) # Arrays, not functions, so a pool can return them
    except Exception as err:
        res.status, res.error = 'error', repr(err)
    res.secs = time.perf_counter() - t0
    return res


#%% A run by calendar year, and the data it is compared with

def yearly_series(sr, years=range(1950, 2041)):
    """ One run's series by calendar year, per 100,000: stocks on 1 January, a year's flow as the rate over its steps x 1 year (exp 37),
    reported notifications = (1 + od(t)) x notified starts (run_targets()) """
    year, dt = sr.year, sr.dt
    rows = []
    for y in years:
        i = int(np.argmin(np.abs(year - y)))
        inside = (year >= y - 1e-9) & (year < y + 1 - 1e-9)
        total = lambda x: float(x[inside].sum()/(inside.sum()*dt))
        rows.append(dict(year=y, prev_15=1e5*sr.prev_15[i], prevalence=1e5*sr.prevalence[i], incidence=1e5*total(sr.first), notifications=1e5*total((1 + sr.od)*sr.tx_start),
                         notified_starts=1e5*total(sr.tx_start), mortality=1e5*total(sr.deaths), alive=float(sr.alive[i])))
    return rows


def notification_data():
    """
    WHO's notifications for India per 100,000 (data/notifications.csv, extracted in exp 49): every form, new and relapse (c_newinc); pulmonary
    new and relapse (Prev_to_Notif's series); and that plus other previously treated cases scaled to pulmonary, the count Prev_to_Notif and
    Notif_Ratio use
    """
    import pandas as pd
    return pd.read_csv(datadir / 'notifications.csv', index_col='year')


outcome_parts = [ # (key, label, WHO's category); shares of courses started, from tbode4.outcome_shares_v12()
    ('complete_cure', 'Cured by completing', 'success'),
    ('relapse', 'Relapse after apparent cure', 'success'),
    ('hidden', 'Hidden failure (recorded as success)', 'success'),
    ('recorded_failure', 'Recorded failure', 'failed'),
    ('died_tb', 'Died of TB', 'died'),
    ('died_bg', 'Died of other causes', 'died'),
    ('lost_cured', 'Lost to follow-up, cured', 'lost'),
    ('lost_not_cured', 'Lost to follow-up, not cured', 'lost')]


def who_outcomes(years=window, yearly=False):
    """ WHO's recorded outcomes of evaluated new and relapse cases, India (data/outcomes_all_new.csv, from exp 35): averaged over the cohort
    years, or with yearly=True a DataFrame by year """
    import pandas as pd
    df = pd.read_csv(datadir / 'outcomes_all_new.csv').set_index('year').loc[list(years), ['died', 'lost', 'failed']]
    df['success'] = 1 - df.sum(axis=1)
    if yearly:
        return df
    return {k: float(df[k].mean()) for k in ['died', 'lost', 'failed', 'success']}


#%% The likelihood on WHO's recorded outcomes (adopted from exp 53)

n_eff = 2000.0 # The effective cohort behind every outcome target: what `recorded_failure`, Beta(11, 2034), already assumed


def who_shares(years=window):
    """ WHO's four recorded shares averaged over cohorts started in `years`, adjusted to the all-new-case basis (exp 35), in the model's keys """
    import pandas as pd
    s = pd.read_csv(datadir / 'outcomes_all_new.csv').set_index('year').loc[list(years), ['died_adj', 'lost_adj', 'failed_adj']].mean()
    return dict(recorded_success=float(1 - s.sum()), recorded_failure=float(s.failed_adj), recorded_died=float(s.died_adj),
                recorded_lost=float(s.lost_adj))


def who_lost(year):
    """ WHO's recorded lost share of cohorts started in `year`, on the same basis """
    import pandas as pd
    return float(pd.read_csv(datadir / 'outcomes_all_new.csv').set_index('year').loc[year, 'lost_adj'])


mort_to_prev_window = '2019-2021' # The survey's field period, which the adopted target averages TB mortality over (exp 54)


def mort_to_prev(window=mort_to_prev_window):
    """
    The adopted mortality target (user, 2026-12-21; exp 54): WHO's pulmonary-scaled HIV-negative TB deaths, averaged over the prevalence
    survey's field period, per prevalent case aged 15+ per year. Its sigma covers both terms of the ratio - WHO's own bounds on the averaged
    mortality, and the survey's sampling error - since the pulmonary share does not cancel here, unlike in Mort_to_Inc.

    The values are read from data/mort_to_prev.csv, which exp 54's `targets.py` derives from WHO's files; those sit outside the repo, so the
    derived table is what travels. Returns the target and the row it came from.
    """
    import pandas as pd
    r = pd.read_csv(datadir / 'mort_to_prev.csv').set_index('window').loc[window]
    return dict(kind='lognormal', mean=float(r.central), sigma=float(r.sigma)), sc.objdict(r.to_dict())


def targets_adopted(n=n_eff, base=None, window=mort_to_prev_window):
    """ The adopted 20 targets (exp 54's arm 3): `targets_calibrated()` with Mort_to_Prev in place of Mort_to_Inc """
    tg = dict(base if base is not None else targets)
    tg.pop('mort_to_inc')
    tg['mort_to_prev'] = mort_to_prev(window)[0]
    return targets_calibrated(n=n, base=tg)


def targets_calibrated(n=n_eff, base=None):
    """
    The adopted target set (user, 2026-12-19; exp 53): the 16 of `targets` that stay, a Dirichlet on WHO's four recorded shares over cohorts
    started 2019-2023, and a Beta on the lost share at each of h's three earlier knots, all at an effective cohort of `n`.

    `recorded_failure` goes, since the Dirichlet's failed component replaces it: Beta(11, 2034) against a marginal of Beta(10.8, 1989.2), the
    same target to three decimal places. `base` overrides the set the 16 come from, for an experiment that also changes one of them.
    """
    tg = {k: v for k, v in (base if base is not None else targets).items() if k != 'recorded_failure'}
    sh = who_shares()
    keys = ('recorded_success', 'recorded_failure', 'recorded_died', 'recorded_lost')
    tg['recorded_outcomes'] = dict(kind='dirichlet', keys=keys, alpha=tuple(n*sh[k] for k in keys))
    for y in lost_knots:
        q = who_lost(y)
        tg[f'lost_{y}'] = dict(kind='beta', a=n*q, b=n*(1 - q))
    return tg


#%% Running draws in a pool

def free_memory():
    """ The share of memory free: on macOS, the system's own measure (memory_pressure), since psutil's `available` leaves out memory macOS can
    reclaim (about 30% at idle on the laptop, against memory_pressure's 50%); elsewhere psutil's available / total """
    if sys.platform == 'darwin':
        import subprocess
        out = subprocess.run(['memory_pressure'], capture_output=True, text=True).stdout
        return float(out.strip().splitlines()[-1].split()[-1].rstrip('%'))/100
    import psutil
    vm = psutil.virtual_memory()
    return vm.available/vm.total


def memory_guard(pool, min_free=0.30, every=5, report=None, counted=None):
    """ Stops the job if free memory falls below min_free (CLAUDE.md, Environment). report: print free memory every this many seconds;
    counted: a callable giving the number of points so far, for that message """
    import threading
    stop = threading.Event()
    T = sc.timer()

    def watch():
        last = -(report or 0)
        while not stop.wait(every):
            free = free_memory()
            if report is not None and T.toc(output=True) - last >= report:
                last = T.toc(output=True)
                extra = f'; {counted():,} points so far' if counted is not None else ''
                print(f'  [memory] {free:.0%} free at {last/60:.1f} min{extra}', flush=True)
            if free < min_free:
                print(f'Memory guard: free memory {free:.0%} < {min_free:.0%}; stopping', flush=True)
                pool.terminate()
                os._exit(3)

    threading.Thread(target=watch, daemon=True).start()
    return stop


def _task(job):
    i, x, kw = job
    r = draw(x, **kw)
    r.i = i
    if 'series' not in r: # Keep the saved draws small
        r.pop('sched', None)
    return r


def run_jobs(jobs, n=4, log_every=50):
    """ Run (label, parameter dict, draw keywords) jobs on n worker processes, replacing each worker after every draw; returns them in label order """
    import multiprocessing as mp
    ss.compile(verbose=False)
    population_by_age() # Once, in the parent, before forking
    out = []
    T = sc.timer()
    with mp.get_context('fork').Pool(n, maxtasksperchild=1) as pool:
        guard = memory_guard(pool)
        for k, r in enumerate(pool.imap_unordered(_task, jobs)):
            out.append(r)
            if (k + 1) % log_every == 0 or k + 1 == len(jobs):
                print(f'  {k + 1}/{len(jobs)} draws, {T.toc(output=True):.0f} s', flush=True)
        guard.set()
    return sorted(out, key=lambda r: r.i)
