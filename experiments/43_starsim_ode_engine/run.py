"""
Experiment 43: Starsim's own ODE as the calibration engine, with aging by cohort and v13's course. See README.md. From the repo root:

    v4/.venv/bin/python experiments/43_starsim_ode_engine/run.py stage0    # exp 38's run.py at the pins (outputs to stage0/)
    v4/.venv/bin/python experiments/43_starsim_ode_engine/run.py stage1    # accuracy at exp 41's three sets (EXP43_NCPUS workers, default 3)
    v4/.venv/bin/python experiments/43_starsim_ode_engine/run.py summary1  # stage 1's tables from the saved runs

Stage 1 runs TBTreatV12 (exp 41's stage 2 sets 0–2, arm A) from each set's start table, 1950–2041, in each arm of the README's table, and
computes every target with one function (targets()) from per-step series that each engine gives in the same form: stocks at t_i, and flows
over the step from t_i, as counts per person alive at t_i.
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
import tbode4
from tbode4 import fastode_age as fa

here = sc.thispath(__file__)
root = here.parents[1]
e41 = root / 'experiments' / '41_treatment_design_revisions'
parts = here / 'runs'
start, stop = 1950, 2041
wk = 7/365
ncpus = int(os.environ.get('EXP43_NCPUS', 3))
ss.solvers.Engine.group_bytes = 3e10 # Results by group at every step (by age, sex and previous treatment)


def load_module(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    sys.modules[name] = mod
    spec.loader.exec_module(mod)
    return mod


ag = load_module('agents41', e41 / 'agents.py') # Exp 41's sets, interp(), fa_pars() and table_lows
wpp = tbode4.WPP()

# Arms: engine, age-group width (years; None for fastode_age), aging, step (years), RK4 substeps (0: Starsim's choice)
arms = sc.objdict(
    Xq  = ('starsim', 0.25, True, 1/12, 0), # aging=True: at a rate (Starsim's default)
    Xe  = ('starsim', 0.125, True, 1/12, 0), # With Xq, exact aging = 2 × Xe − Xq
    C1  = ('starsim', 1.0, 'cohort', 1/12, 0),
    C1s = ('starsim', 1.0, 'cohort', 1/12, 1),
    C2s = ('starsim', 1.0, 'cohort', 1/6, 1),
    F   = ('fastode_age', None, None, 1/12, None),
    Fw  = ('fastode_age', None, None, wk, None),
)
dts = {1/12: ss.months(1), 1/6: ss.months(2), wk: ss.weeks(1)}


#%% Stage 0

def stage0():
    """ Exp 38's run.py at the pins, its outputs written to stage0/ rather than exp 38's folder """
    out = here / 'stage0'
    out.mkdir(exist_ok=True)
    os.environ.setdefault('TIME_REPS', '5')
    r38 = load_module('run38', root / 'experiments' / '38_starsim_cohort_aging' / 'run.py')
    r38.here = out
    r38.reps = int(os.environ['TIME_REPS'])
    for k, v in r38.setups.items(): # Starsim 4.0.0rc7 takes aging=True for aging at a rate ('rate' at exp 38's version)
        if v[1] == 'rate':
            r38.setups[k] = (v[0], True) + tuple(v[2:])
    tbode4.save_versions(out, 'v4')
    r38.main()


#%% Stage 1: the runs

def starsim_sim(s, width, aging, h, substeps, init=None):
    """ TBTreatV12 as Starsim's ODE, from the set's start table or `init` (as exp 42's v13_ode(), with the arm's groups, aging and step) """
    t = s.trend
    tx = tbode4.lai_tpt_treatment(row=dict(tx_covg_2010=t.tx_covg_2010, tx_covg_2024=t.tx_covg_2024, efficacy_1995=t.efficacy_1995,
                                           efficacy_2024=t.efficacy_2024, p_relapse=t.p_relapse), step=h, end=stop)
    sym_dead = ss.peryear(ss.timeseries({1995.0: t.sym_dead_1995, 2024.0: t.sym_dead_2024}, interpolation='linear'))
    nat = {k: v for k, v in s.nat.items() if k not in ['sym_dead', 'mu']}
    nat['rr_reinfection_treat'] = s.rr_treat
    tb = tbode4.TBTreatV12(init=tbode4.init_table(s.table, ag.table_lows) if init is None else init, tx_rate=tx.tx_rate, c=s.c, sigma=s.sigma, kappa=s.kappa, half_life=s.half_life,
                           mu0=s.mu0, mu_f=dict(s.mu_f), ltfu=dict(s.h), ltfu_cure=s.q, tx_phase_dur=tbode4.phase_lengths(0.5, 1/6, h), sym_dead=sym_dead, mu=0, **nat)
    kw = dict(solver=ss.solvers.ode(substeps=substeps)) if substeps else dict(solver='ode')
    sim = ss.Sim(tb, demographics=tbode4.ode_demographics(wpp), people=ss.population('India', year=start), total_pop=1.0, start=start, stop=stop,
                 dt=dts[h], aging=aging, verbose=0, **kw)
    sim.stratify(age=tbode4.age_edges(width), sex=tbode4.sexes)
    return sim


def by_age(res, **select):
    x = res.select(**select) if select else res
    b = x.by('age')
    return np.asarray(b.values, dtype=float), np.array(ss.data.age_edges(b.columns), dtype=float)


def starsim_incidence(sim, share_flagged):
    """ First entries to asymptomatic TB per step (plus relapses), as exp 37's ode_incidence() (NON0 carried forward with the exit rate
    non_rec + non_asy + the background death rate of non-infectious people by age and sex), with TBTreatV12's relapse flows """
    r, tb = sim.results.tb, sim.diseases.tb
    n = len(r['symptomatic'].values)
    get = lambda k: np.asarray(r[k].values, dtype=float) if k in r else np.zeros(n)
    rate = lambda name: float(getattr(tb, name).rate.raw.value)
    non_rec, non_asy = rate('recovery'), rate('worsening')
    yv = np.asarray(sim.t.yearvec, dtype=float)
    non = np.stack([by_age(r.non_infectious, sex=sx)[0] for sx in tbode4.sexes], axis=1) # [time, sex, age group]
    lows = by_age(r.non_infectious, sex=tbode4.sexes[0])[1]
    idx = np.clip(np.digitize(lows, tbode4.wpp_edges) - 1, 0, len(tbode4.wpp_edges) - 1)
    mxt = np.array([wpp.mx_at(y)[:, idx] for y in yv])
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
    relapse = sum((get(k) for k in tbode4.treat._tx(tb, 'relapse', ['relapse'])), np.zeros(n))
    return get('latent_asy') + get('remote_asy') + first_non + relapse


def starsim_series(sim, s):
    """ The common per-step series from a Starsim run """
    r, tb = sim.results.tb, sim.diseases.tb
    alive = np.asarray(sim.results.alive.values, dtype=float)
    dt = sim.t.dt_year
    o = tbode4.tx_outputs(sim)
    per = lambda rate: np.asarray(rate, dtype=float)*dt # Rates per person per year → counts per person per step
    cure2 = sum((np.asarray(r[k].values, dtype=float) for k in tb.tx_info.tx_cure if k.endswith('_symptomatic') or k.endswith('_asymptomatic')), np.zeros(len(alive)))
    pop_age, lows = by_age(r.susceptible)
    derived = set(getattr(tb, 'derived_state_names', []) or [])
    names = [getattr(x, "name", x) for x in tb.states]
    names = [k for k in names if k not in derived and k in r] # Every compartment, treatment's included
    pop_age = sum(by_age(r[k])[0] for k in names)
    asy, sym = by_age(r.asymptomatic)[0], by_age(r.symptomatic)[0]
    asy_pt, sym_pt = by_age(r.asymptomatic, tx_history='ever')[0], by_age(r.symptomatic, tx_history='ever')[0]
    adult = lows >= 15 - 1e-9
    act15 = (asy + sym)[:, adult].sum(axis=1)
    return sc.objdict(
        year=np.asarray(sim.t.yearvec, dtype=float), dt=dt, alive=alive/alive[0], prevalence=o.prevalence,
        prev_15=act15/pop_age[:, adult].sum(axis=1), prop_asy_15=asy[:, adult].sum(axis=1)/act15, prev_pt_15=(asy_pt + sym_pt)[:, adult].sum(axis=1)/act15,
        share_prev_pt=o.share_prev_pt,
        first=starsim_incidence(sim, s.share_flagged)/alive, deaths=per(o.mortality), tx_start=per(o.notifications), tx_start_pt=per(o.notifications_pt),
        hidden=per(o.hidden_failure), cure2=cure2/alive, relapse_enter=per(o.relapse_enter),
        pop_check=float(np.max(np.abs(pop_age.sum(axis=1)/alive - 1))))


def fa_series(s, h, table=None, share_flagged=None):
    """ The common per-step series from fastode_age (run_cohort(), the calibration's model) at step h, from the set's start table or `table` """
    p = ag.fa_pars(s)
    tx = fa.tx_options_v12(h, c=s.c, sigma=s.sigma, kappa=s.kappa, half_life=s.half_life, mu0=s.mu0, mu_f=ag.interp(s.mu_f), ltfu=ag.interp(s.h), ltfu_cure=s.q,
                           phase_dur=1/6)
    with warnings.catch_warnings():
        warnings.simplefilter('ignore')
        out = fa.run_cohort(p, h, start, stop, table=s.table if table is None else table, share_flagged=s.share_flagged if share_flagged is None else share_flagged, tx=tx)
    f = lambda k: np.asarray(out[k], dtype=float)
    return sc.objdict(year=f('year'), dt=h, alive=f('population')/f('population')[0], prevalence=f('prevalence'), prev_15=f('prev_15+'),
                      prop_asy_15=f('prop_asymptomatic_15+'), prev_pt_15=f('prev_pt_15+'), share_prev_pt=f('prev_pt'), first=f('first'), deaths=f('deaths'),
                      tx_start=f('tx_start'), tx_start_pt=f('tx_start_pt'), hidden=f('tx_fail_hidden'), cure2=f('cure_complete'), relapse_enter=f('relapse_enter'),
                      pop_check=0.0)


def run_one(job):
    i, arm = job
    part = parts / f'set{i}_{arm}.obj'
    if part.exists():
        return str(part)
    s = next(x for x in sc.load(e41 / 'agent_sets.obj') if x.set == i)
    engine, width, aging, h, substeps = arms[arm]
    T = sc.timer()
    if engine == 'starsim':
        sim = starsim_sim(s, width, aging, h, substeps)
        sim.init()
        t_init = T.toc(output=True)
        compiled = ss.solvers.why_not(sim, 'compiled') # None if the run is taken whole in compiled kernels
        with warnings.catch_warnings():
            warnings.simplefilter('ignore')
            sim.run()
        out = starsim_series(sim, s)
        out.secs_init, out.secs_run = t_init, T.toc(output=True) - t_init
        out.compiled = compiled
    else:
        out = fa_series(s, h)
        out.secs_init, out.secs_run = 0.0, T.toc(output=True)
    out.update(set=i, arm=arm, over_detection=float(s.trend.over_detection))
    sc.save(part, out)
    print(f'set {i} {arm}: {out.secs_init + out.secs_run:.1f} s', flush=True)
    return str(part)


def stage1():
    parts.mkdir(exist_ok=True)
    tbode4.save_versions(here, 'v4')
    ss.compile(verbose=False)
    order = ['Xe', 'Xq', 'C1', 'C1s', 'C2s', 'F', 'Fw'] # The slowest first
    jobs = [(i, a) for a in order for i in range(3)]
    with mp.get_context('fork').Pool(ncpus) as pool:
        for p in pool.imap_unordered(run_one, jobs):
            pass
    summary1()


#%% Stage 2: whole draws

def frozen_sim(s, width, aging, h, substeps, eq):
    """ The frozen start in Starsim: 100 years of 1950's demography, no treatment, sym_dead at its 1995 value, from the untreated equilibrium
    without ages (as methods/speed/time_starsim_ode.py), in the arm's groups, aging and step """
    nat = {k: v for k, v in s.nat.items() if k not in ['sym_dead', 'mu']}
    nat['rr_reinfection_treat'] = s.rr_treat
    tb = tbode4.TBTreat(init=eq, course='fixed', sym_dead=s.trend.sym_dead_1995, mu=0, **nat)
    kw = dict(solver=ss.solvers.ode(substeps=substeps)) if substeps else dict(solver='ode')
    sim = ss.Sim(tb, demographics=tbode4.ode_demographics(wpp, frozen=True), people=ss.population('India', year=start), total_pop=1.0, start=start,
                 stop=start + settle_years, dt=dts[h], aging=aging, verbose=0, **kw)
    sim.stratify(age=tbode4.age_edges(width), sex=tbode4.sexes)
    return sim


def whole_draw(s, arm, eq):
    """ One whole draw: the frozen start, its table, then 1950–2041; returns the series and the seconds of each part """
    engine, width, aging, h, substeps = arms[arm]
    t0 = time.perf_counter()
    if engine == 'starsim':
        with warnings.catch_warnings():
            warnings.simplefilter('ignore')
            sim1 = frozen_sim(s, width, aging, h, substeps, eq).run()
            st = tbode4.settled_start(sim1)
            t1 = time.perf_counter()
            sim2 = starsim_sim(s, width, aging, h, substeps, init=st.init).run()
        t2 = time.perf_counter()
        out = starsim_series(sim2, s) # NON0's start from fastode_age's share_flagged (Starsim's model has one non-infectious state)
        out.drift = max(st.drift.values())
    else:
        with warnings.catch_warnings():
            warnings.simplefilter('ignore')
            st = fa.settle(ag.fa_pars(s), h, eq, eq_flagged(s), years=settle_years, start=start)
            table, flagged = fa.start_table(st)
        t1 = time.perf_counter()
        out = fa_series(s, h, table, flagged)
        t2 = time.perf_counter()
        out.drift = st.drift
    out.update(over_detection=float(s.trend.over_detection), secs_start=t1 - t0, secs_run=t2 - t1)
    return out


settle_years = 100
_cb32 = None


def cb32():
    global _cb32
    if _cb32 is None:
        _cb32 = load_module('calib32', root / 'experiments' / '32_demography_calibration' / 'calib.py')
    return _cb32


def untreated_eq(s):
    """ The set's untreated equilibrium without ages (exp 32's, as exp 41's make_sets() used): shares by state, and the flagged share """
    init, flagged = cb32().untreated_equilibrium(s.nat)
    return init, flagged


def eq_flagged(s):
    return untreated_eq(s)[1]


def stage2(reps=5, i=1):
    """ Whole draws at set i, one at a time on one core: seconds per part (median of reps), and the targets from each engine's own start against
    stage 1's run of the same arm from the shared table """
    ss.compile(verbose=False)
    s = next(x for x in sc.load(e41 / 'agent_sets.obj') if x.set == i)
    eq, _ = untreated_eq(s)
    eq_st = {k: v for k, v in eq.items() if v > 0}
    rows, tg = [], []
    for arm in ['F', 'C2s', 'C1s', 'C1', 'Xq']:
        res = [whole_draw(s, arm, eq if arms[arm][0] == 'fastode_age' else eq_st) for _ in range(reps)]
        o = res[-1]
        rows.append(dict(arm=arm, frozen_start=np.median([r.secs_start for r in res]), run_1950_2041=np.median([r.secs_run for r in res]),
                         whole_draw=np.median([r.secs_start + r.secs_run for r in res]), drift=o.get('drift', np.nan)))
        shared = sc.load(parts / f'set{i}_{arm}.obj')
        a, b = targets(o), targets(shared)
        tg.append(dict(arm=arm, **{k: 100*(a[k]/b[k] - 1) for k in a}))
        print(f'{arm}: whole draw {rows[-1]["whole_draw"]:.2f} s', flush=True)
    t, d = pd.DataFrame(rows).set_index('arm'), pd.DataFrame(tg).set_index('arm')
    t.to_csv(here / 'stage2_times.csv')
    d.to_csv(here / 'stage2_own_start.csv')
    lines = [f'Stage 2: whole draws at set {i}, median of {reps} reps, seconds, one at a time on one core (NUMBA_NUM_THREADS={os.environ["NUMBA_NUM_THREADS"]})',
             t.round(3).to_string(), '',
             "Targets with each arm's own frozen start ÷ the same arm from stage 1's shared table, % difference:", d.T.round(3).to_string()]
    sc.savetext(here / 'stage2_summary.out', '\n'.join(lines))
    print('\n'.join(lines))
    return


#%% Stage 3: Starsim's ODE at weekly steps, for exp 41's agents summary

def prev_15_completed(sim):
    """
    Prevalence at completed ages 15+ at every step, with single-year groups aged by cohort. Starsim moves everyone up a group at the start of
    each year, so between moves group a holds the cohort reaching age a that year (ages a − 1 + f to a + f, f the years since the move): a cut
    at group 15 counts people still 14 (a step function, exact only just before each move). Here a share f of group 15 counts as 15+.
    """
    r = sim.results.tb
    names = [getattr(x, 'name', x) for x in sim.diseases.tb.states]
    names = [k for k in names if k in r]
    pop, lows = by_age(r.susceptible)
    pop = sum(by_age(r[k])[0] for k in names)
    act = by_age(r.asymptomatic)[0] + by_age(r.symptomatic)[0]
    yr = np.asarray(sim.t.yearvec, dtype=float)
    moved = np.r_[False, pop[1:, 0] < 0.5*pop[:-1, 0]] # The youngest group is emptied by each move
    last = np.maximum.accumulate(np.where(moved, np.arange(len(yr)), 0))
    f = np.clip(yr - yr[last] + sim.t.dt_year, 0, 1) # Aging since the move, counting the step it is applied in
    j = int(np.argmin(np.abs(lows - 15)))
    num, den = act[:, j+1:].sum(axis=1) + f*act[:, j], pop[:, j+1:].sum(axis=1) + f*pop[:, j]
    raw = act[:, j:].sum(axis=1)/pop[:, j:].sum(axis=1)
    return np.where(np.cumsum(moved) > 0, num/den, raw), int(moved.sum())


def stage3_ode(i=1):
    """ Starsim's ODE at weekly steps (single years by cohort, one RK4 substep) at set i, arm A, written as exp 41's agent_ode.obj (fastode_age's
    per-step DataFrame, the same columns), so that exp 41's summary compares exp 42's agent runs with it """
    ss.compile(verbose=False)
    s = next(x for x in sc.load(e41 / 'agent_sets.obj') if x.set == i)
    T = sc.timer()
    sim = starsim_sim(s, 1.0, 'cohort', wk, 1)
    with warnings.catch_warnings():
        warnings.simplefilter('ignore')
        sim.run()
    secs = T.toc(output=True)
    first = starsim_incidence(sim, s.share_flagged)
    o = tbode4.tx_outputs(sim, first)
    c = starsim_series(sim, s)
    p15, n_moves = prev_15_completed(sim)
    df = pd.DataFrame(dict(year=o.year, prevalence=o.prevalence, prev_15=p15, notifications=o.notifications, notifications_pt=o.notifications_pt,
                           mortality=o.mortality, mortality_tx=o.mortality_tx, ltfu=o.ltfu, ltfu_cured=o.ltfu_cured, relapse=o.relapse,
                           relapse_enter=o.relapse_enter, hidden_failure=o.hidden_failure, recorded_failure=o.recorded_failure, cure_complete=c.cure2/c.dt,
                           incidence=o.incidence, prev_pt=o.share_prev_pt))
    outdir = here / 'agents_vs_starsim'
    outdir.mkdir(exist_ok=True)
    sc.save(outdir / 'agent_ode.obj', {(i, 'A'): sc.objdict(set=i, arm='A', steps=df, secs=secs, prev_15_by_group=c.prev_15, moves=n_moves)})
    print(f'Starsim ODE weekly at set {i}: {secs:.1f} s; written to {outdir / "agent_ode.obj"}', flush=True)
    return


#%% Stage 1: targets and tables

def targets(o):
    """ Exp 37's eight run-based targets and v13's run-based ones, the same way for every arm: point values at the step nearest 1 January;
    a year's flow as the rate over the steps starting in it × 1 year (exp 37); v13's ratios from counts weighted by the population """
    year, dt = o.year, o.dt
    at = lambda y: int(np.argmin(np.abs(year - y)))
    inside = lambda a, b: (year >= a - 1e-9) & (year < b + 1 - 1e-9)
    total = lambda k, y: o[k][inside(y, y)].sum()/(inside(y, y).sum()*dt)
    count = lambda k, a, b: float((o[k]*o.alive)[inside(a, b)].sum())
    inc = {y: total('first', y) for y in [2015, 2020, 2024]}
    deaths = {y: total('deaths', y) for y in [2015, 2024]}
    notif = (1 + o.over_detection)*total('tx_start', 2019)
    hid = count('hidden', 2019, 2023)
    eta = hid/(count('cure2', 2019, 2023) + count('relapse_enter', 2019, 2023) + hid)
    notif_pt = count('tx_start_pt', 2019, 2019)/count('tx_start', 2019, 2019)
    prev_pt = o.prev_pt_15[at(2020)]
    odds = lambda x: x/(1 - x)
    p15 = lambda y: o.prev_15[at(y)]
    return dict(prevalence=p15(2020), prop_asymptomatic=o.prop_asy_15[at(2020)], prev_to_inc=p15(2020)/inc[2020], mort_to_inc=deaths[2024]/inc[2024],
                prev_to_notif=p15(2020)/notif, inc_ratio=inc[2024]/inc[2015], mort_ratio=deaths[2024]/deaths[2015], prev_2040_ratio=p15(2040)/p15(2020),
                eta=eta, notif_pt=notif_pt, prev_pt=prev_pt, odds_ratio=odds(prev_pt)/odds(notif_pt))


def yearly(o):
    """ By calendar year 1950–2041: prevalence and the population on 1 January; notifications and TB deaths per person over the year """
    rows = []
    for y in range(start, stop):
        i = int(np.argmin(np.abs(o.year - y)))
        sel = (o.year >= y - 1e-9) & (o.year < y + 1 - 1e-9)
        rows.append(dict(year=y, prevalence=o.prevalence[i], population=o.alive[i], notifications=o.tx_start[sel].sum()/(sel.sum()*o.dt),
                         mortality=o.deaths[sel].sum()/(sel.sum()*o.dt), share_prev_pt=o.share_prev_pt[i]))
    return pd.DataFrame(rows).set_index('year')


def summary1():
    runs = {(r.set, r.arm): r for r in (sc.load(f) for f in sorted(parts.glob('set*.obj')))}
    rows, years = [], {}
    for (i, arm), o in runs.items():
        rows.append(dict(set=i, arm=arm, **targets(o)))
        years[(i, arm)] = yearly(o)
    df = pd.DataFrame(rows)
    keys = [c for c in df.columns if c not in ['set', 'arm']]
    for i in sorted(df.set.unique()): # Exact aging, extrapolated
        q, e = df[(df.set == i) & (df.arm == 'Xq')], df[(df.set == i) & (df.arm == 'Xe')]
        if len(q) and len(e):
            rows.append(dict(set=i, arm='X', **{k: 2*e[k].iloc[0] - q[k].iloc[0] for k in keys}))
            years[(i, 'X')] = 2*years[(i, 'Xe')] - years[(i, 'Xq')]
    df = pd.DataFrame(rows)
    df.to_csv(here / 'stage1_targets.csv', index=False)
    lines = ['Stage 1: each target in each arm ÷ the reference, as % difference (0 = match), by set (0, 1, 2), and the largest |difference| over sets', '']
    w = df.set_index(['set', 'arm'])
    for ref in ['X', 'F', 'Fw']:
        if ref not in w.index.get_level_values('arm'):
            continue
        lines.append(f'Against {ref}:')
        tab = {}
        for arm in ['C1', 'C1s', 'C2s', 'F', 'Fw', 'Xq']:
            if arm == ref or arm not in w.index.get_level_values('arm'):
                continue
            pct = 100*(w.xs(arm, level='arm')[keys]/w.xs(ref, level='arm')[keys] - 1)
            tab[arm] = pct.abs().max()
        lines += [pd.DataFrame(tab).round(3).to_string(), '']
    yr = []
    for (i, arm), y in years.items():
        if arm in ['C1', 'C1s', 'C2s', 'F', 'Xq'] and (i, 'X') in years:
            d = (y/years[(i, 'X')] - 1).loc[1951:2040].abs().max()
            yr.append(dict(set=i, arm=arm, **{k: 100*v for k, v in d.items()}))
    if yr:
        lines += ['By calendar year 1951–2040, largest |% difference| from X:', pd.DataFrame(yr).groupby('arm').max().drop(columns='set').round(3).to_string(), '']
    t = pd.DataFrame([dict(set=r.set, arm=r.arm, init=r.secs_init, run=r.secs_run, pop_check=r.pop_check, compiled=r.get('compiled')) for r in runs.values()])
    lines += ['Seconds per 1950–2041 run (init + run; up to ' + str(ncpus) + ' runs at once, so only indicative; stage 2 times draws alone), median over sets:',
              t.groupby('arm')[['init', 'run']].median().round(2).to_string(), '',
              f'Checks: largest |sum over age groups ÷ everyone alive − 1| {t.pop_check.max():.1e}; runs not compiled whole: '
              f'{sorted(set(t.loc[t.compiled.notna(), "arm"]))}']
    sc.savetext(here / 'stage1_summary.out', '\n'.join(lines))
    print('\n'.join(lines))
    return df


if __name__ == '__main__':
    which = sys.argv[1] if len(sys.argv) > 1 else 'summary1'
    dict(stage0=stage0, stage1=stage1, summary1=summary1, stage2=stage2, stage3_ode=stage3_ode)[which]()
