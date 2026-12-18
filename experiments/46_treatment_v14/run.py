"""
Experiment 46: v14's treatment model (unnotified private treatment, over-detection by sector) on the cohort ODE, its checks, and a prior coverage
check against every target. See README.md. From the repo root:

    PYTHONPATH=v4 v4/.venv/bin/python experiments/46_treatment_v14/run.py stage1    # checks at exp 41's three sets
    PYTHONPATH=v4 v4/.venv/bin/python experiments/46_treatment_v14/run.py stage2 prior     # 4,000 draws from the joint prior (EXP46_N; EXP46_NCPUS workers, default 4)
    PYTHONPATH=v4 v4/.venv/bin/python experiments/46_treatment_v14/run.py stage2 anchored  # 2,000: exp 37's posterior × v14's treatment prior
    PYTHONPATH=v4 v4/.venv/bin/python experiments/46_treatment_v14/run.py summary2 prior   # stage 2's tables and figures from the saved draws

The draw (draw()) is the one the calibration will use: the 29 parameters → exp 37's natural history and coverage (calib.py's to_pars()), the
untreated equilibrium without ages, 100 frozen years in Starsim's ODE (single-year groups by sex aged by cohort, as exp 45), the solves of h and
mu_f at the knots with the background death rate of people with symptomatic TB from the frozen start (README, "Background death"), the
deaths rule, v14's schedules, then 1950–2041 as TBTreatV12 with unnotified treatment, and every target.
"""
import os
os.environ.setdefault('NUMBA_NUM_THREADS', '1')
import sys
import time
import warnings
import importlib.util
import multiprocessing as mp
import numpy as np
import pandas as pd
import sciris as sc
import starsim as ss
from scipy import stats

here = sc.thispath(__file__)
root = here.parents[1]
sys.path.insert(0, str(root / 'v4'))
import tbode4 # noqa: E402

e37 = root / 'experiments' / '37_notif2019_coverage_bound'
e41 = root / 'experiments' / '41_treatment_design_revisions'
ncpus = int(os.environ.get('EXP46_NCPUS', 4))
start, stop = 1950, 2041
h0 = 1/6 # The calibration's step: 2 months (exp 43)
settle_years = 100
width = 1.0
foi_h_max, substeps_fast = 0.5, 4 # CONVENTIONS.md 8
beta_max = 200 # tbsim bounds beta at 50 (proposal 08)
e = 0.95 # Trial efficacy (v14, fixed)
knots = [1999, 2003, 2014, 2023, 2024] # h and mu_f solved here: WHO's lost-share knots, and sym_dead's last
window = [2019, 2020, 2021, 2022, 2023] # Recorded failure, relapse by 12 months and eta: courses started in these years
years = np.arange(1995, 2042)
seed = 46
ss.solvers.Engine.group_bytes = 2e9


def load_module(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    sys.modules[name] = mod
    spec.loader.exec_module(mod)
    return mod


ag37 = load_module('agents37', e37 / 'agents.py') # calib(), by_age_sex()
cb = ag37.calib()
wpp = ag37.wpp
sched35 = pd.read_csv(root / 'experiments' / '35_treatment_outcomes' / 'outcome_schedule.csv').set_index('year') # WHO's died (constant) and lost shares
d_share = float(sched35.died.iloc[0])
ell = lambda y: float(np.interp(y, sched35.index.values, sched35.lost.values))


#%% Parameters and prior

nat_names = [k for k in cb.names if k not in ['efficacy_1995', 'efficacy_frac', 'p_relapse', 'over_detection']] # Exp 37's, 17
tx_prior = sc.objdict( # v14, section A: (kind, a, b)
    alpha=('uniform', 0.6, 0.95), sigma=('uniform', 0.5, 0.9), kappa=('uniform', 0.0, 1.0), psi=('truncnorm', 2.5, 0.3), half_life=('uniform', 2.5, 7.5),
    omega=('uniform', 0.0, 1.0), u_mu=('uniform', 0.0, 1.0), f=('uniform', 0.0, 0.9), u_pre=('beta', 18.5, 15), r2019=('uniform', 0.25, 0.7),
    r2024=('uniform', 0.0, 1.0), zeta=('beta', 2.5, 15), w=('uniform', 0.0, 1.0)) # w: the share of returns after unnotified treatment counted as incidence (user, 2026-12-14)
names = nat_names + list(tx_prior)
central = dict(alpha=0.775, sigma=0.7, kappa=0.5, psi=2.5, half_life=5.0, omega=0.5, u_mu=0.5, f=0.6, u_pre=0.55, r2019=0.475, r2024=0.5, zeta=0.13, w=0.5)


def from_unit(z):
    """ Points on the unit cube → parameter dicts (exp 37's priors, log-uniform where it has them; v14's) """
    out = []
    for row in np.atleast_2d(z):
        x = {}
        for k, v in zip(names, row):
            if k in cb.priors:
                lo, hi, log = cb.priors[k]
                x[k] = float(np.exp(np.log(lo) + v*(np.log(hi) - np.log(lo))) if log else lo + v*(hi - lo))
            else:
                kind, a, b = tx_prior[k]
                if kind == 'uniform':
                    x[k] = a + v*(b - a)
                elif kind == 'beta':
                    x[k] = float(stats.beta(a, b).ppf(v))
                else: # Normal(a, b) truncated at 0
                    x[k] = float(stats.truncnorm(-a/b, np.inf, loc=a, scale=b).ppf(v))
        out.append(x)
    return out


def to_pars(x):
    """ A parameter dict → exp 37's natural history and trend (efficacy, p_relapse and over_detection unused) and v14's treatment """
    theta = [x[k] if k in x else {'efficacy_1995': 0.5, 'efficacy_frac': 0.0, 'p_relapse': 0.05, 'over_detection': 0.0}[k] for k in cb.names]
    nat, trend = cb.to_pars(theta)
    pi = nat['rr_reinfection_treat']
    tx = sc.objdict(c=x['alpha']*e, sigma=x['sigma'], kappa=x['kappa'], psi=x['psi'], half_life=x['half_life']/12, mu0=x['u_mu']*trend.sym_dead_2024,
                    rr_treat=pi + x['omega']*(1 - pi), f=x['f'], u_pre=x['u_pre'], r2019=x['r2019'], r2024=x['r2024'], zeta=x['zeta'],
                    unn_death=bool(x.get('unn_death', False)), delta=float(x.get('delta', 0.0))) # Exp 50: TB deaths on unnotified treatment; zeta's phase-in
    return nat, trend, tx


def zeta_at(tx, y):
    """ Exp 50's phase-in: zeta + delta (1 − zeta) before 2015, linear to zeta by 2019 (delta = 0: zeta in every year) """
    pre = tx.zeta + tx.delta*(1 - tx.zeta)
    return float(np.interp(y, [2015.0, 2019.0], [pre, tx.zeta]))


def sym_dead_at(trend, y):
    return float(np.interp(y, [1995.0, 2024.0], [trend.sym_dead_1995, trend.sym_dead_2024]))


#%% Data intervals

targets = sc.objdict(cb.targets) # Exp 37's ten (copied, so exp 37's own dict is untouched)
targets = sc.objdict({k: dict(v) for k, v in targets.items()})
targets.prev_to_notif = dict(kind='lognormal', mean=float(cb.targets['prev_to_notif']['mean'])*1_682_410/1_911_812, sigma=cb.targets['prev_to_notif']['sigma']) # Decision 9
targets.notif_ratio = dict(kind='lognormal', mean=1.42, sigma=0.10) # Decision 16
targets.recorded_failure = dict(kind='beta', a=11, b=2034)
targets.relapse_12 = dict(kind='beta', a=6, b=78)
targets.eta = dict(kind='beta', a=2.5, b=60)
targets.notif_pt = dict(kind='beta', a=84, b=460) # README's plan (user, 2026-12-08)
extra_targets = sc.objdict(notif_pt_broad=dict(kind='beta', a=15.5, b=59.5)) # v14 document's section D, for comparison


def interval(t, p=0.95):
    lo, hi = (1 - p)/2, (1 + p)/2
    if t['kind'] == 'binomial':
        dist = stats.beta(t['x'] + 1, t['n'] - t['x'] + 1)
    elif t['kind'] == 'beta':
        dist = stats.beta(t['a'], t['b'])
    else:
        return t['mean']*np.exp(stats.norm.ppf(lo)*t['sigma']), t['mean']*np.exp(stats.norm.ppf(hi)*t['sigma'])
    return float(dist.ppf(lo)), float(dist.ppf(hi))


def centre(t):
    if t['kind'] == 'binomial':
        return t['x']/t['n']
    if t['kind'] == 'beta':
        return float(stats.beta(t['a'], t['b']).median())
    return t['mean']


def loglik(v, tg=None):
    """ The log-likelihood of a draw's targets (-inf if any is missing): exp 37's forms, and the Beta density for the Beta targets. tg: the targets
    (default exp 46's); a target's 'max' makes values above it impossible (exp 50's incidence ratio) """
    total = 0.0
    for k, t in (targets if tg is None else tg).items():
        x = v.get(k, np.nan)
        if not np.isfinite(x) or x <= 0 or ('max' in t and x > t['max']):
            return -np.inf
        if t['kind'] == 'binomial':
            total += stats.binom.logpmf(t['x'], t['n'], min(x, 1 - 1e-12))
        elif t['kind'] == 'beta':
            total += stats.beta.logpdf(x, t['a'], t['b'])
        else:
            total += -0.5*((np.log(t['mean']) - np.log(x))/t['sigma'])**2 - np.log(t['sigma']*np.sqrt(2*np.pi))
    return float(total)


#%% Model pieces

def by_age(res, **select):
    x = res.select(**select) if select else res
    b = x.by('age')
    return np.asarray(b.values, dtype=float), np.array(ss.data.age_edges(b.columns), dtype=float)


def mx_by_group(lows, y):
    """ WPP's death rates in year y for the groups with these lower edges, [sex, group] """
    idx = np.clip(np.digitize(lows, tbode4.wpp_edges) - 1, 0, len(tbode4.wpp_edges) - 1)
    return wpp.mx_at(y)[:, idx]


def bg_from(sym, lows, y):
    """ The background death rate of people with symptomatic TB, [sex, group] counts, in year y """
    return float((sym*mx_by_group(lows, y)).sum()/sym.sum())


_pop = None


def population_by_age():
    """ People alive by sex and single year of age at mid-year, 1995–2041, from India's WPP demography without TB (Starsim's ODE, 2-month steps, aged
    by cohort): {year: [sex, group]}. The same for every draw, so computed once and saved (demography_pop.obj) """
    global _pop
    if _pop is not None:
        return _pop
    fn = here / 'demography_pop.obj'
    if fn.exists():
        _pop = sc.load(fn)
        return _pop
    tb = tbode4.TBTreat(init={'infection': 1e-12}, course='fixed', mu=0, beta=0)
    sim = ss.Sim(tb, demographics=tbode4.ode_demographics(wpp), people=ss.population('India', year=start), total_pop=1.0, start=start, stop=stop, dt=ss.years(h0),
                 aging='cohort', solver=ss.solvers.ode(substeps=1), verbose=0)
    sim.stratify(age=tbode4.age_edges(width), sex=tbode4.sexes)
    with warnings.catch_warnings():
        warnings.simplefilter('ignore')
        sim.run()
    r = sim.results.tb
    names = [k for k in tbode4.tb_states if k in r]
    yv = np.asarray(sim.t.yearvec, dtype=float)
    pop = np.stack([sum(by_age(r[k], sex=sx)[0] for k in names) for sx in tbode4.sexes], axis=1)
    _pop = {int(y): pop[int(np.argmin(np.abs(yv - (y + 0.5))))] for y in years}
    sc.save(fn, _pop)
    return _pop


def frozen_sim(nat, trend, eq, h, substeps):
    """ The frozen start (exp 45): 100 years of 1950's demography, no treatment, sym_dead at its 1995 value, from the untreated equilibrium """
    nat = {k: v for k, v in nat.items() if k not in ['sym_dead', 'mu']}
    tb = tbode4.TBTreat(init=eq, course='fixed', sym_dead=trend.sym_dead_1995, mu=0, **nat)
    sim = ss.Sim(tb, demographics=tbode4.ode_demographics(wpp, frozen=True), people=ss.population('India', year=start), total_pop=1.0, start=start,
                 stop=start + settle_years, dt=ss.years(h), aging='cohort', solver=ss.solvers.ode(substeps=substeps), verbose=0)
    sim.stratify(age=tbode4.age_edges(width), sex=tbode4.sexes)
    return sim


def solve(nat, trend, tx, bg, h):
    """ h and mu_f at the knots (solve_v13), the deaths rule, r_n and r_u by year, and the closed-form treatment targets. bg: {year: rate} """
    widths = tbode4.phase_lengths(0.5, 1/6, h)
    q = tbode4.q_phases(tx.psi, widths)
    sol = sc.objdict(widths=widths, q=q, h={}, mu_f={}, reasons=set(), rule={})
    for y in knots:
        r = tbode4.solve_v13(tx.c, tx.mu0, d_share, ell(y), tx.sigma, tx.kappa, widths, q, bg=bg[y])
        sol.h[y], sol.mu_f[y] = r.h, r.mu_f
        sol.reasons.update(s for s in r.reason.split(', ') if s)
        m = tbode4.tb_death_on_treatment(tx.c, tx.mu0, r.mu_f, r.h, widths, bg[y])
        sol.rule[y] = float(m.max()/sym_dead_at(trend, y))
        if sol.rule[y] > 1:
            sol.reasons.add('deaths rule')
    kx = np.array(knots, dtype=float)
    at = lambda kn, y: float(np.interp(y, kx, [kn[k] for k in knots]))
    shares = {y: tbode4.outcome_shares_v12(tx.c, tx.mu0, at(sol.mu_f, y), at(sol.h, y), q, widths, tx.sigma, tx.kappa, bg=bg[y], half_life=tx.half_life) for y in years}
    sol.r_n = {int(y): tbode4.returns_notified(shares[y]) for y in years}
    sol.r_rel = {int(y): float(shares[y].relapse) for y in years} # Relapse share of notified courses: unnotified courses' relapse share with split returns (exp 47)
    if not tx.get('unn_death', False) and not tx.get('delta', 0.0): # Exps 46–49
        sol.r_u = {int(y): sol.r_n[y] + tx.zeta*(1 - sol.r_n[y]) for y in years}
    else: # Exp 50: a share d_u (the notified course's TB deaths) dies; of the rest k = 1 − r_n − d_u, zeta(y) returns; shares among those not dying
        d = {int(y): float(shares[y].died_tb) if tx.get('unn_death', False) else 0.0 for y in years}
        sol.r_u_all = {y: sol.r_n[y] + zeta_at(tx, y)*(1 - sol.r_n[y] - d[y]) for y in d} # Of all unnotified true-TB starts
        sol.r_u = {y: sol.r_u_all[y]/(1 - d[y]) for y in d}
        sol.r_rel = {y: sol.r_rel[y]/(1 - d[y]) for y in d}
        sol.d_u = d if tx.get('unn_death', False) else None
    o = [shares[y] for y in window]
    sol.closed = dict(recorded_failure=float(np.mean([v.recorded_failure for v in o])), relapse_12=float(np.mean([v.relapse_12 for v in o])),
                      eta=float(np.sum([v.hidden for v in o])/np.sum([v.success for v in o])), F=float(np.mean([v.F for v in o])),
                      died_solved=float(np.mean([v.died for v in o])))
    sol.shares = shares
    return sol


def main_sim(nat, trend, tx, sol, sched, init, h, substeps, unnotified=True, split=False):
    """ 1950–2041: TBTreatV12 with v14's schedules (unnotified treatment unless unnotified=False). split: exp 47's split returns, the relapse share
    r_rel(t) to relapsing_unnotified and r_u(t) − r_rel(t) staying in symptomatic TB (yearly, linear between, constant outside, as r_u) """
    nat = {k: v for k, v in nat.items() if k not in ['sym_dead', 'mu']}
    nat['rr_reinfection_treat'] = tx.rr_treat
    sym_dead = ss.peryear(ss.timeseries({1995.0: trend.sym_dead_1995, 2024.0: trend.sym_dead_2024}, interpolation='linear'))
    extra = dict(tx_unnotified=sched.tx_unnotified, r_unnotified=sched.r_unnotified) if unnotified else {}
    if unnotified and sched.get('tx_unnotified_death', None) is not None: # Exp 50
        extra['tx_unnotified_death'] = sched.tx_unnotified_death
    if unnotified and split:
        yearly = lambda d: ss.timeseries({float(y): float(d[y]) for y in sorted(d)}, interpolation='linear')
        rel = sol.r_u if split == 'equiv' else sol.r_rel # 'equiv': every return through relapsing_unnotified, nobody staying (exp 47's check)
        extra.update(r_unnotified=yearly(rel), r_unnotified_stay=yearly({y: sol.r_u[y] - rel[y] for y in sol.r_u}))
    tb = tbode4.TBTreatV12(init=init, tx_rate=sched.tx_rate, c=tx.c, sigma=tx.sigma, kappa=tx.kappa, half_life=tx.half_life, mu0=tx.mu0, mu_f=dict(sol.mu_f),
                           ltfu=dict(sol.h), ltfu_cure=sol.q, tx_phase_dur=sol.widths, sym_dead=sym_dead, mu=0, **extra, **nat)
    sim = ss.Sim(tb, demographics=tbode4.ode_demographics(wpp), people=ss.population('India', year=start), total_pop=1.0, start=start, stop=stop,
                 dt=ss.years(h), aging='cohort', solver=ss.solvers.ode(substeps=substeps), verbose=0)
    sim.stratify(age=tbode4.age_edges(width), sex=tbode4.sexes)
    return sim


def incidence(sim, share_flagged):
    """ First entries to asymptomatic TB per step plus relapses (people), as exp 43's starsim_incidence(): NON0 carried forward with the exit rate
    non_rec + non_asy + the background death rate of non-infectious people by age and sex. Relapses include returns after unnotified treatment,
    also returned on their own (people per step), so that run_targets() can weight them by w """
    r, tb = sim.results.tb, sim.diseases.tb
    n = len(r['symptomatic'].values)
    get = lambda k: np.asarray(r[k].values, dtype=float) if k in r else np.zeros(n)
    rate = lambda name: float(getattr(tb, name).rate.raw.value)
    non_rec, non_asy = rate('recovery'), rate('worsening')
    yv = np.asarray(sim.t.yearvec, dtype=float)
    non = np.stack([by_age(r.non_infectious, sex=sx)[0] for sx in tbode4.sexes], axis=1)
    lows = by_age(r.non_infectious, sex=tbode4.sexes[0])[1]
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
    back = sum((get(k) for k in tbode4.treat._tx(tb, 'relapse_unnotified', [])), np.zeros(n))
    relapse = sum((get(k) for k in tbode4.treat._tx(tb, 'relapse', ['relapse'])), np.zeros(n)) + back
    return get('latent_asy') + get('remote_asy') + first_non + relapse, back


def series(sim, share_flagged, sched):
    """ Per-step series: stocks at t_i, flows over the step from t_i, as counts per person alive at t_i """
    r, tb = sim.results.tb, sim.diseases.tb
    alive = np.asarray(sim.results.alive.values, dtype=float)
    dt = sim.t.dt_year
    year = np.asarray(sim.t.yearvec, dtype=float)
    o = tbode4.tx_outputs(sim)
    per = lambda x: np.asarray(x, dtype=float)*dt
    names = [k for k in tb.states if k in r and k not in set(getattr(tb, 'derived_state_names', []) or [])]
    pop_age, lows = by_age(r.susceptible)
    pop_age = sum(by_age(r[k])[0] for k in names)
    asy, sym = by_age(r.asymptomatic)[0], by_age(r.symptomatic)[0]
    asy_pt, sym_pt = by_age(r.asymptomatic, tx_history='ever')[0], by_age(r.symptomatic, tx_history='ever')[0]
    adult = lows >= 15 - 1e-9
    act15 = (asy + sym)[:, adult].sum(axis=1)
    sym_s = np.stack([by_age(r.symptomatic, sex=sx)[0] for sx in tbode4.sexes], axis=1) # [time, sex, group]: the run's background death on treatment
    mid = year + dt/2
    first, back = incidence(sim, share_flagged)
    # sym (the symptomatic share of the population) was added by exp 51 for its coverage figure; it adds an output only
    return sc.objdict(
        year=year, dt=dt, alive=alive/alive[0], prevalence=o.prevalence, prev_15=act15/pop_age[:, adult].sum(axis=1), prop_asy_15=asy[:, adult].sum(axis=1)/act15,
        prev_pt_15=(asy_pt + sym_pt)[:, adult].sum(axis=1)/act15, sym=sym.sum(axis=1)/alive, first=first/alive, back=back/alive, deaths=per(o.mortality), tx_start=per(o.notifications),
        tx_start_first=sum((np.asarray(r[k].values, dtype=float) for k in tb.tx_info.start), np.zeros(len(alive)))/alive,
        tx_start_pt=per(o.notifications_pt), hidden=per(o.hidden_failure), relapse_enter=per(o.relapse_enter), cure2=per(o.completed) - per(o.hidden_failure)
        - per(o.relapse_enter) - per(o.recorded_failure), unnotified=per(o.get('unnotified', np.zeros(len(alive)))),
        unnotified_relapse=per(o.get('unnotified_relapse', np.zeros(len(alive)))), unnotified_stay=per(o.get('unnotified_stay', np.zeros(len(alive)))), od=sched.od(mid), sym_s=sym_s, lows=lows,
        pop_check=float(np.max(np.abs(pop_age.sum(axis=1)/alive - 1))), min_comp=float(min(np.min(by_age(r[k])[0]) for k in names)))


def run_targets(s, prog, closed, w=1.0):
    """ Every target from the series: point values at the step nearest 1 January; a year's flow as the rate over its steps × 1 year (exp 37);
    reported notifications = (1 + od(t)) × notified starts, step by step; incidence counts a share w of returns after unnotified treatment """
    year, dt = s.year, s.dt
    at = lambda y: int(np.argmin(np.abs(year - y)))
    inside = lambda y: (year >= y - 1e-9) & (year < y + 1 - 1e-9)
    total = lambda x, y: x[inside(y)].sum()/(inside(y).sum()*dt)
    count = lambda x, a, b: float((x*s.alive)[(year >= a - 1e-9) & (year < b + 1 - 1e-9)].sum())
    reported = (1 + s.od)*s.tx_start
    counted = s.first - (1 - w)*s.back
    inc = {y: total(counted, y) for y in [2005, 2015, 2020, 2024]}
    deaths = {y: total(s.deaths, y) for y in [2005, 2015, 2024]}
    notif = {y: total(reported, y) for y in [2015, 2019, 2024]}
    p15 = lambda y: s.prev_15[at(y)]
    hid = count(s.hidden, 2019, 2023)
    notif_pt = count(s.tx_start_pt, 2019, 2019)/count(s.tx_start, 2019, 2019)
    prev_pt = s.prev_pt_15[at(2020)]
    odds = lambda x: x/(1 - x)
    unn19, start19 = count(s.unnotified, 2019, 2019), count(s.tx_start, 2019, 2019)
    v = dict(prevalence=p15(2020), prop_asymptomatic=s.prop_asy_15[at(2020)], prev_to_inc=p15(2020)/inc[2020], mort_to_inc=deaths[2024]/inc[2024],
             prev_to_notif=p15(2020)/notif[2019] if notif[2019] > 0 else np.nan, inc_ratio=inc[2024]/inc[2015], mort_ratio=deaths[2024]/deaths[2015],
             prev_2040_ratio=p15(2040)/p15(2020), notif_ratio=notif[2024]/notif[2015] if notif[2015] > 0 else np.nan,
             inc_ratio_2005=inc[2015]/inc[2005], mort_ratio_2005=deaths[2015]/deaths[2005], # Exp 50's targets (outputs in exps 46–49)
             recorded_failure=closed['recorded_failure'], relapse_12=closed['relapse_12'], eta=closed['eta'], notif_pt=notif_pt,
             # Outputs
             prev_pt=prev_pt, odds_ratio=odds(prev_pt)/odds(notif_pt), eta_run=hid/(count(s.cure2, 2019, 2023) + count(s.relapse_enter, 2019, 2023) + hid),
             unnotified_share_2019=unn19/(unn19 + start19), notifications_2019=notif[2019], notifications_2015=notif[2015], notifications_2024=notif[2024],
             od_2019=float(np.mean(s.od[inside(2019)])), reported_per_start_2019=count(reported, 2019, 2019)/start19 if start19 > 0 else np.nan,
             back_share_2020=total(s.back, 2020)/total(s.first, 2020), prevalence_15plus_1995=p15(1995), prevalence_all_2020=s.prevalence[at(2020)])
    return v | prog


def foi_h(sim, nat):
    r = sim.results.tb
    v = lambda k: np.asarray(r[k].values, dtype=float)
    alive = np.asarray(sim.results.alive.values, dtype=float)
    return float(np.max(nat['beta']*(nat['trans_asymp']*v('asymptomatic') + v('symptomatic'))/alive)*sim.t.dt_year)


def draw(x, h=h0, substeps=None, keep=False, unnotified=True, passes=1):
    """ One whole draw (README, Design). substeps=None: one RK4 substep, rerun at four if the force of infection × step exceeded 0.5. passes=2: solve
    again with the run's background death rate of people with symptomatic TB, and rerun. Returns an objdict: status ('ok', 'rejected',
    'no_equilibrium', 'extinct', 'error'), reasons, targets, loglik, solves, checks, seconds; with keep, the series """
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
    prog = cb.cb32.progression(nat)
    nat = dict(nat, beta=ss.par(ss.peryear(nat['beta']), bounds=[0, beta_max]))
    try:
        eq, flagged = cb.untreated_equilibrium({**nat, 'beta': float(x['beta'])})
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
        st = tbode4.settled_start(sim1)
        # Background death of people with symptomatic TB by year: the frozen start's symptomatic rate by sex and age, weighted by that year's
        # population (demography without TB) and WPP's death rates (README, "Background death")
        sym0 = np.stack([by_age(r1.symptomatic, sex=sx)[0][-1] for sx in tbode4.sexes]) # [sex, group] at the end of the frozen run
        lows = by_age(r1.symptomatic, sex=tbode4.sexes[0])[1]
        pop0 = np.stack([sum(by_age(r1[k], sex=sx)[0][-1] for k in tbode4.tb_states if k in r1) for sx in tbode4.sexes])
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
        p_scale = (1 - x['x_u']*tx.f)/0.45 if 'x_u' in x else 1.0 # Exp 48: the true-TB share of unnotified courses from f, τ(f) = 1 − x_u f, against the review's 0.45
        sched = tbode4.v14_schedules(trend.tx_covg_2010, trend.tx_covg_2024, tx.f, tx.u_pre, tx.r2019, tx.r2024, sol.r_u, end=stop, p_scale=p_scale,
                                     d_u=sol.get('d_u', None), pre1995=dict(rate=x['rho94']) if 'rho94' in x else None) # Exp 51 arm 3: unnotified treatment from 1980
        with warnings.catch_warnings():
            warnings.simplefilter('ignore')
            sim2 = main_sim(nat, trend, tx, sol, sched, st.init, h, substeps, unnotified, split=x.get('split', False)).run()
        s = series(sim2, flagged, sched)
        res.foi_h = max(foi_h(sim1, x), foi_h(sim2, x))
        res.targets = run_targets(s, prog, sol.closed, x.get('w', 1.0))
        res.loglik = loglik(res.targets)
        # The run's background death of people with symptomatic TB, and the died share it gives over the window (README, "Background death")
        bg_run = {}
        for y in years:
            sel = (s.year >= y - 1e-9) & (s.year < y + 1 - 1e-9)
            w = s.sym_s[sel]
            bg_run[int(y)] = float(sum((w[i]*mx_by_group(s.lows, y)).sum() for i in range(len(w)))/w.sum())
        kx = np.array(knots, dtype=float)
        at = lambda kn, y: float(np.interp(y, kx, [kn[k] for k in knots]))
        died = [tbode4.outcome_shares_v12(tx.c, tx.mu0, at(sol.mu_f, y), at(sol.h, y), sol.q, sol.widths, tx.sigma, tx.kappa, bg=bg_run[y]).died for y in window]
        res.checks = sc.objdict(bg_run=bg_run, died_run=float(np.mean(died)), died_solved=sol.closed['died_solved'], pop_check=s.pop_check, min_comp=s.min_comp,
                                drift=max(st.drift.values()))
        if keep:
            res.series = s
            mid = s.year + s.dt/2
            res.sched = sc.objdict(times=sched.times, unn_grid=sched.unnotified(sched.times), theta_grid=sched.theta(sched.times), mid=mid, p_mid=sched.p(mid),
                                   od_mid=sched.od(mid)) # Arrays, not functions, so the pool can return them
    except Exception as err:
        res.status, res.error = 'error', repr(err)
    res.secs = time.perf_counter() - t0
    return res


#%% Pool

def free_memory():
    """ The share of memory free: on macOS, the system's own measure (memory_pressure), since psutil's `available` leaves out memory macOS can
    reclaim (about 30% at idle on the laptop, against memory_pressure's 50%); elsewhere psutil's available ÷ total, as exp 45 """
    if sys.platform == 'darwin':
        import subprocess
        out = subprocess.run(['memory_pressure'], capture_output=True, text=True).stdout
        return float(out.strip().splitlines()[-1].split()[-1].rstrip('%'))/100
    import psutil
    vm = psutil.virtual_memory()
    return vm.available/vm.total


def memory_guard(pool, min_free=0.30, every=5):
    """ Stops the job if free memory falls below min_free (exp 45's guard, with free_memory()) """
    import threading
    stop = threading.Event()

    def watch():
        while not stop.wait(every):
            free = free_memory()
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


def run_jobs(jobs, n=None, log_every=50):
    ss.compile(verbose=False)
    population_by_age() # Once, in the parent, before forking
    n = n or ncpus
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


#%% Stage 1

def stage1_sets():
    """ Exp 41's stage 2 sets 0–2 as parameter dicts: their natural history and coverage (exp 37's posterior draw), v13 treatment parameters,
    psi 2.5 (exp 41 fixed it), f 0.6 in place of over_detection, and the new parameters at their prior centres """
    sets = sc.load(e41 / 'agent_sets.obj')
    post = sc.load(root / 'experiments' / '40_treatment_v12_build' / 'sweep_posterior.obj')
    out = []
    for s in sets:
        theta = dict(zip(cb.names, post.theta[s.post]))
        pi = s.nat['rr_reinfection_treat']
        x = {k: float(theta[k]) for k in nat_names}
        x.update(alpha=s.alpha, sigma=s.sigma, kappa=s.kappa, psi=2.5, half_life=12*s.half_life, omega=(s.rr_treat - pi)/(1 - pi),
                 u_mu=s.mu0/s.trend.sym_dead_2024, f=central['f'], u_pre=central['u_pre'], r2019=central['r2019'], r2024=central['r2024'], zeta=central['zeta'])
        out.append(x)
    return out


def stage1():
    """ Stage 1's checks: v13 unchanged at u_pre = 0, flows step by step, step halving, background death, run time """
    ss.compile(verbose=False)
    tbode4.save_versions(here, 'v4')
    sets = stage1_sets()
    jobs = []
    for i, x in enumerate(sets):
        jobs += [((i, 'v14', h), x, dict(h=h, substeps=1, keep=True)) for h in [1/6, 1/12]]
        jobs += [((i, 'v14_2pass', 1/6), x, dict(h=1/6, substeps=1, keep=True, passes=2))]
        x0 = dict(x, u_pre=0.0)
        jobs += [((i, 'u0', 1/6), x0, dict(h=1/6, substeps=1, keep=True)), ((i, 'v13', 1/6), x0, dict(h=1/6, substeps=1, keep=True, unnotified=False))]
    jobs = [(k, x, kw) for k, x, kw in jobs]
    res = run_jobs(jobs, n=2, log_every=3) # Monthly runs peak at 2.4 GB; half-month runs (4 GB) tripped the memory guard and were dropped
    sc.save(here / 'stage1_runs.obj', res)
    times = []
    for _ in range(5):
        r = draw(sets[1], h=1/6, substeps=1)
        times.append(r.secs)
    summary1(res, times)


def summary1(res=None, times=None):
    res = res or sc.load(here / 'stage1_runs.obj')
    get = {r.i: r for r in res}
    keys = list(targets) + ['prev_pt', 'odds_ratio', 'eta_run', 'unnotified_share_2019', 'od_2019']
    lines = ['Stage 1: checks at exp 41\'s three sets (v14\'s new parameters at their prior centres; f = 0.6)']
    for (i, arm, h), r in get.items():
        if r.status != 'ok':
            lines.append(f'  set {i} {arm} h={h:.4f}: {r.status} {r.reasons} {r.error}')
    # 1. v13 unchanged at u_pre = 0
    lines.append('\n1. u_pre = 0 with the option against the option absent (v13\'s model): largest |difference| over the targets and per-step prevalence')
    for i in range(3):
        a, b = get[(i, 'u0', 1/6)], get[(i, 'v13', 1/6)]
        dt = max(abs(a.targets[k] - b.targets[k]) for k in keys if k in a.targets)
        dp = float(np.max(np.abs(a.series.prevalence - b.series.prevalence)))
        lines.append(f'  set {i}: targets {dt:.1e}, prevalence {dp:.1e}')
    # 2. Flows step by step
    lines.append('\n2. Flows step by step (2-month steps, 1995–2040): unnotified ÷ notified first starts against P(1 + od)θ ÷ θ at mid-step, and the share to relapsing against r_u')
    recs = []
    x_ = stage1_sets()
    for i in range(3):
        r = get[(i, 'v14', 1/6)]
        s, sc_ = r.series, r.sched
        mid = s.year + s.dt/2
        on = (s.year >= 1995) & (s.year < 2040)
        grid_ratio = np.interp(mid, sc_.times, sc_.unn_grid)/np.interp(mid, sc_.times, sc_.theta_grid)
        exact = sc_.p_mid*(1 + sc_.od_mid)
        got = s.unnotified[on]/s.tx_start_first[on]
        ru = np.interp(mid[on], list(r.solves.r_u), list(r.solves.r_u.values()))
        share = s.unnotified_relapse[on]/s.unnotified[on]
        recs.append(dict(set=i, vs_grid=float(np.max(np.abs(got/grid_ratio[on] - 1))), vs_exact=float(np.max(np.abs(got/exact[on] - 1))),
                         relapsing_vs_r_u=float(np.max(np.abs(share/ru - 1))), P_1995=float(tbode4.p_t(1995.5, x_[i]['u_pre'], x_[i]['r2019'], x_[i]['r2024'])),
                         P_2019=float(tbode4.p_t(2019.5, x_[i]['u_pre'], x_[i]['r2019'], x_[i]['r2024'])), P_2024=float(tbode4.p_t(2024.5, x_[i]['u_pre'], x_[i]['r2019'], x_[i]['r2024'])),
                         r_u_2000=r.solves.r_u[2000], r_u_2019=r.solves.r_u[2019], r_n_2019=r.solves.r_n[2019]))
    lines.append(pd.DataFrame(recs).to_string(index=False, float_format=lambda v: f'{v:.3g}'))
    # 3. Step halving
    lines.append('\n3. Step halving: each target at 2-month ÷ monthly steps − 1 (%), by set (an error first-order in the step puts 2-month steps about twice this from exact)')
    rows = {}
    for i in range(3):
        a, b = get[(i, 'v14', 1/6)].targets, get[(i, 'v14', 1/12)].targets
        rows[f'set {i}'] = {k: 100*(a[k]/b[k] - 1) for k in keys}
    df = pd.DataFrame(rows)
    df.to_csv(here / 'stage1_step_halving.csv')
    lines.append(df.to_string(float_format=lambda v: f'{v:.3f}'))
    # 4. Background death
    lines.append('\n4. Background death of people with symptomatic TB (per year): the estimate before the run (frozen start\'s rate by age × that year\'s population) against the run\'s; died share over 2019–2023')
    for i in range(3):
        r = get[(i, 'v14', 1/6)]
        b0, b1 = r.solves.bg, r.checks.bg_run
        rel = [b0[y]/b1[y] - 1 for y in [1999, 2014, 2023, 2024]]
        lines.append(f'  set {i}: ratio − 1 at 1999/2014/2023/2024: ' + ', '.join(f'{v:+.3f}' for v in rel)
                     + f'; died share solved {100*r.checks.died_solved:.3f}%, given by the run\'s background deaths {100*r.checks.died_run:.3f}%')
    lines.append('  Two passes (solved again with the run\'s background death, rerun) ÷ one pass − 1, largest over the targets, and the died share then:')
    for i in range(3):
        a, b = get[(i, 'v14_2pass', 1/6)], get[(i, 'v14', 1/6)]
        dev = {k: a.targets[k]/b.targets[k] - 1 for k in keys}
        worst = max(dev, key=lambda k: abs(dev[k]))
        lines.append(f'  set {i}: {100*dev[worst]:+.3f}% ({worst}); died share given by the run {100*a.checks.died_run:.3f}%')
    # 6. Returns after unnotified treatment through their own state: the dynamics unchanged, and w's reach
    ref = here / 'stage1_runs_one_state.obj'
    if ref.exists():
        lines.append('\n6. Returns after unnotified treatment in their own state (relapsing_unnotified) against the same runs with one relapsing state'
                     ' (stage1_runs_one_state.obj), counting all returns (w = 1): largest |relative difference| over the targets and per-step prevalence')
        old = {r.i: r for r in sc.load(ref)}
        for i in range(3):
            for arm, h in [('v14', 1/6), ('v14', 1/12), ('u0', 1/6), ('v13', 1/6)]:
                a, b = get[(i, arm, h)], old[(i, arm, h)]
                t1 = run_targets(a.series, {}, a.solves.closed, 1.0)
                dt = max(abs(t1[k]/b.targets[k] - 1) for k in keys if k in t1 and k in b.targets and b.targets[k] != 0)
                dp = float(np.max(np.abs(a.series.prevalence/b.series.prevalence - 1)))
                lines.append(f'  set {i} {arm} h={h:.4f}: targets {dt:.1e}, prevalence {dp:.1e}')
    lines.append('  Returns after unnotified treatment ÷ incidence counting them all, 2020, and the incidence targets at w = 0 ÷ w = 1 − 1 (%):')
    for i in range(3):
        a = get[(i, 'v14', 1/6)]
        t0, t1 = run_targets(a.series, {}, a.solves.closed, 0.0), run_targets(a.series, {}, a.solves.closed, 1.0)
        lines.append(f'  set {i}: {100*t1["back_share_2020"]:.2f}%; ' + ', '.join(f'{k} {100*(t0[k]/t1[k] - 1):+.2f}' for k in ['prev_to_inc', 'mort_to_inc', 'inc_ratio']))
    # Targets at the 2-month step
    lines.append('\nTargets at 2-month steps (v14, central new parameters), with the data\'s 95% interval')
    tab = pd.DataFrame({f'set {i}': pd.Series(get[(i, 'v14', 1/6)].targets) for i in range(3)}).reindex(keys)
    tab['data_lo'] = [interval(targets[k])[0] if k in targets else np.nan for k in keys]
    tab['data_hi'] = [interval(targets[k])[1] if k in targets else np.nan for k in keys]
    lines.append(tab.to_string(float_format=lambda v: f'{v:.4g}'))
    if times:
        lines.append(f'\n5. Seconds per whole draw at set 1 (2-month steps, one substep): median {np.median(times):.2f} (of {len(times)}: ' + ', '.join(f'{t:.2f}' for t in times) + ')')
    text = '\n'.join(lines)
    sc.savetext(here / 'stage1_summary.out', text)
    print(text)


#%% Stage 2

def stage2(kind='prior', n=None):
    """ Stage 2's draws: 'prior', the joint prior (uniform on the unit cube); 'anchored', exp 37's posterior draws (both seeds' resampled 400) for the
    natural history and coverage, each with draws of v14's treatment parameters from their prior """
    n = n or int(os.environ.get('EXP46_N', 4000 if kind == 'prior' else 2000))
    tbode4.save_versions(here, 'v4')
    rng = np.random.default_rng(seed if kind == 'prior' else seed + 1)
    Z = rng.random((n, len(names)))
    X = from_unit(Z)
    if kind == 'anchored':
        post = pd.concat([pd.read_csv(e37 / f) for f in ['real_draws.csv', 'real_seed2_draws.csv']], ignore_index=True)
        J = rng.integers(0, len(post), n)
        for x, j in zip(X, J):
            x.update({k: float(post.loc[j, k]) for k in nat_names})
            x['post'] = int(j)
    res = run_jobs([(k, x, dict()) for k, x in enumerate(X)])
    sc.save(here / f'stage2_{kind}.obj', res)
    summary2(kind, res)


def summary2(kind='prior', res=None):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    res = res or sc.load(here / f'stage2_{kind}.obj')
    n = len(res)
    status = pd.Series([r.status for r in res]).value_counts()
    reasons = pd.Series([r.reasons for r in res if r.status == 'rejected']).value_counts()
    ok = [r for r in res if r.status == 'ok']
    P = pd.DataFrame([{k: v for k, v in r.x.items() if k != 'post'} for r in ok])
    T = pd.DataFrame([r.targets for r in ok])
    T.insert(0, 'i', [r.i for r in ok])
    T['loglik'] = [r.loglik for r in ok]
    T['reruns'] = [r.reruns for r in ok]
    T['died_run'] = [r.checks.died_run for r in ok]
    T['secs'] = [r.secs for r in ok]
    pd.concat([P.add_prefix('par_'), T], axis=1).to_csv(here / f'stage2_{kind}_draws.csv', index=False)
    allx = pd.DataFrame([dict(i=r.i, status=r.status, reasons=r.reasons, **{k: v for k, v in r.x.items() if k != 'post'}) for r in res])
    allx.to_csv(here / f'stage2_{kind}_status.csv', index=False)
    lines = [f'Stage 2 ({kind}): {n} draws. Status: ' + ', '.join(f'{k} {v} ({100*v/n:.1f}%)' for k, v in status.items())]
    if len(reasons):
        lines.append('  Rejected, by reason: ' + ', '.join(f'{k}: {v}' for k, v in reasons.items()))
    lines.append(f'  Reruns at four substeps: {int(T.reruns.sum())}; errors: ' + '; '.join(sorted({r.error for r in res if r.status == "error"})[:3]))
    lines.append(f'  Seconds per usable draw: median {T.secs.median():.2f}; died share given by the run\'s background deaths: median {100*T.died_run.median():.3f}% '
                 f'(5–95% {100*T.died_run.quantile(0.05):.3f}–{100*T.died_run.quantile(0.95):.3f}%) against {100*d_share:.2f}%')
    # Rejection by parameter (which parameters the solves and the deaths rule cut)
    rej = allx[allx.status.isin(['ok', 'rejected'])]
    lines.append('\nShare of draws rejected by the solves or the deaths rule, by quintile of each treatment parameter (with its prior range)')
    q = {k: pd.qcut(rej[k], 5, labels=False, duplicates='drop') for k in list(tx_prior) + ['sym_dead_1995', 'sym_dead_frac']}
    lines.append(pd.DataFrame({k: rej.groupby(v).status.apply(lambda s: (s == 'rejected').mean()) for k, v in q.items()}).T.to_string(float_format=lambda v: f'{v:.2f}'))
    # Coverage by target
    rows = []
    allt = sc.mergedicts(targets, extra_targets)
    for k, t in allt.items():
        col = 'notif_pt' if k == 'notif_pt_broad' else k
        v = T[col].replace([np.inf, -np.inf], np.nan).dropna()
        lo, hi = interval(t)
        c = centre(t)
        rows.append(dict(target=k, data=c, data_lo=lo, data_hi=hi, p5=v.quantile(0.05), p25=v.quantile(0.25), p50=v.median(), p75=v.quantile(0.75), p95=v.quantile(0.95),
                         data_pct=100*(v < c).mean(), in_interval=100*v.between(lo, hi).mean()))
    cov = pd.DataFrame(rows).set_index('target')
    cov.to_csv(here / f'stage2_{kind}_coverage.csv')
    lines.append(f'\nCoverage by target ({len(T)} usable draws): the prior predictive distribution\'s percentiles, the data\'s position in it (% of draws below '
                 'the data\'s centre), and the % of draws inside the data\'s 95% interval')
    lines.append(cov.to_string(float_format=lambda v: f'{v:.4g}'))
    # Joint coverage
    inside = pd.DataFrame({k: T[k].between(*interval(t)) for k, t in targets.items()})
    k_in = inside.sum(axis=1)
    m = len(targets)
    lines.append(f'\nJoint: draws inside all {m} targets\' 95% intervals: {int((k_in == m).sum())} ({100*(k_in == m).mean():.2f}%); all but one: {int((k_in >= m - 1).sum())} '
                 f'({100*(k_in >= m - 1).mean():.1f}%); all but two: {int((k_in >= m - 2).sum())}')
    if (k_in == m - 1).any():
        miss1 = pd.Series([r.index[~r.values][0] for _, r in inside[k_in == m - 1].iterrows()]).value_counts()
        lines.append('  The one missed, among draws missing one: ' + ', '.join(f'{k} {v}' for k, v in miss1.items()))
    groups = sc.objdict(burden=['prevalence', 'prop_asymptomatic', 'prev_to_inc', 'mort_to_inc', 'inc_ratio', 'mort_ratio', 'prev_2040_ratio'],
                        notifications=['prev_to_notif', 'notif_ratio'], treatment=['recorded_failure', 'relapse_12', 'eta'], progression=['ProgressionY1', 'ProgressionRatio'])
    for g, ks in groups.items():
        lines.append(f'  inside every {g} target ({", ".join(ks)}): {100*inside[ks].all(axis=1).mean():.1f}%')
    # Which parameters the hard targets pull on: among draws inside each target's interval, each parameter's median as a quantile of the prior's
    lines.append('\nAmong draws inside each target\'s interval: each parameter\'s median, as a percentile of its distribution over all usable draws (50 = no pull)')
    pr = {}
    for k in list(targets) + ['all_burden_notif']:
        sel = inside[groups.burden + groups.notifications].all(axis=1) if k == 'all_burden_notif' else inside[k]
        if sel.sum() < 10:
            continue
        pr[k] = {p: 100*(P[p] < P[p][sel.values].median()).mean() for p in names if P[p].nunique() > 1}
    lines.append(pd.DataFrame(pr).round(0).to_string())
    # The previously treated share of notifications: against u_pre, zeta, omega; raw and × q
    tr = inside[groups.treatment].all(axis=1)
    lines.append(f'\nPreviously treated share of notifications (2019), data 15.5% (95% interval 12.5–18.6%): all usable draws median {100*T.notif_pt.median():.1f}% '
                 f'(5–95% {100*T.notif_pt.quantile(0.05):.1f}–{100*T.notif_pt.quantile(0.95):.1f}%); where the three treatment targets fit ({int(tr.sum())}): '
                 f'{100*T.notif_pt[tr].median():.1f}% ({100*T.notif_pt[tr].quantile(0.05):.1f}–{100*T.notif_pt[tr].quantile(0.95):.1f}%)')
    for qq in [0.4, 0.6, 0.9]:
        lines.append(f'  × q = {qq}: median {100*qq*T.notif_pt[tr].median():.1f}% where the treatment targets fit')
    for p in ['u_pre', 'zeta', 'omega', 'r2019', 'half_life', 'sigma'] if tr.sum() >= 20 else []:
        b = pd.qcut(P[p][tr.values], 4, labels=['Q1', 'Q2', 'Q3', 'Q4'])
        med = T.notif_pt[tr].groupby(b.values).median()
        lines.append(f'  by quartile of {p} (where treatment targets fit): ' + ', '.join(f'{k} {100*v:.1f}%' for k, v in med.items()))
    rho = {p: stats.spearmanr(P[p][tr.values], T.notif_pt[tr]).statistic for p in names if P[p].nunique() > 1} if tr.sum() >= 20 else {}
    top = sorted(rho.items(), key=lambda kv: -abs(kv[1]))[:8]
    lines.append('  Rank correlations with the share, where treatment targets fit: ' + ', '.join(f'{k} {v:+.2f}' for k, v in top))
    lines.append(f'  Previously treated share of prevalent TB (15+, 2020; data 26.5%): median {100*T.prev_pt.median():.1f}% (5–95% {100*T.prev_pt.quantile(0.05):.1f}–'
                 f'{100*T.prev_pt.quantile(0.95):.1f}%); odds ratio against the notifications share {T.odds_ratio.median():.2f} (data 2.0)')
    lines.append(f'  Unnotified share of courses for people with TB, 2019: median {100*T.unnotified_share_2019.median():.1f}%; od(2019) median {T.od_2019.median():.3f}')
    lines.append(f'\nLog-likelihood of usable draws: max {T.loglik.max():.1f}, 99th percentile {T.loglik.quantile(0.99):.1f}, median {T.loglik.median():.1f}')
    text = '\n'.join(lines)
    sc.savetext(here / f'stage2_{kind}_summary.out', text)
    print(text)

    # Figures: each target's prior predictive distribution against the data
    allk = list(targets) + ['prev_pt', 'odds_ratio']
    fig, axs = plt.subplots(4, 5, figsize=(17, 12))
    for ax, k in zip(axs.flat, allk):
        v = T[k].replace([np.inf, -np.inf], np.nan).dropna()
        logx = k not in ['prevalence', 'prop_asymptomatic', 'recorded_failure', 'relapse_12', 'eta', 'notif_pt', 'prev_pt']
        vv = np.log10(v[v > 0]) if logx else v
        ax.hist(vv, bins=50, color='0.6')
        t = targets.get(k)
        if t is None:
            c, lo, hi = {'prev_pt': (0.265, 0.237, 0.296), 'odds_ratio': (2.0, 2.0, 2.0)}[k]
        else:
            c, lo, hi = centre(t), *interval(t)
        tf = (lambda z: np.log10(z)) if logx else (lambda z: z)
        ax.axvspan(tf(lo), tf(hi), color='tab:red', alpha=0.25)
        ax.axvline(tf(c), color='tab:red')
        ax.set_title(k + (' (log10)' if logx else ''), fontsize=9)
    for ax in axs.flat[len(allk):]:
        ax.axis('off')
    fig.suptitle(f'Exp 46 ({kind} draws): prior predictive distributions ({len(T)} usable draws of {n}) against the data (red: centre and 95% interval)')
    fig.tight_layout()
    fig.savefig(here / f'stage2_{kind}_coverage.png', dpi=110)
    fig, axs = plt.subplots(1, 3, figsize=(14, 4.2))
    for ax, p in zip(axs, ['u_pre', 'zeta', 'omega']):
        ax.scatter(P[p], 100*T.notif_pt, s=4, color='0.75', label='all usable draws')
        ax.scatter(P[p][tr.values], 100*T.notif_pt[tr], s=8, color='tab:blue', label='treatment targets fit')
        ax.axhspan(12.6, 18.7, color='tab:red', alpha=0.2)
        ax.axhline(15.5, color='tab:red')
        ax.set_xlabel(p)
        ax.set_ylabel('Previously treated share of notifications, 2019 (%)')
    axs[0].legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(here / f'stage2_{kind}_notif_pt.png', dpi=110)


if __name__ == '__main__':
    what = sys.argv[1] if len(sys.argv) > 1 else 'stage1'
    T = sc.timer()
    kind = sys.argv[2] if len(sys.argv) > 2 else 'prior'
    if what in ['stage2', 'summary2']:
        dict(stage2=stage2, summary2=summary2)[what](kind)
    else:
        dict(stage1=stage1, summary1=summary1)[what]()
    print(f'Done, {T.toc(output=True):.0f} s', flush=True)
