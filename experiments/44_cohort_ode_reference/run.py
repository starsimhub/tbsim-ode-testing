"""
Experiment 44: single-year groups aged by cohort as the ODE reference for agents. See README.md. Run from the repo root:

    PYTHONPATH=v4 v4/.venv/bin/python experiments/44_cohort_ode_reference/run.py sets       # the 12 sets (exp 41's 3, and 9 more from the same pool)
    PYTHONPATH=v4 v4/.venv/bin/python experiments/44_cohort_ode_reference/run.py stage1     # every set and ODE arm (EXP44_NCPUS workers, default 3)
    PYTHONPATH=v4 v4/.venv/bin/python experiments/44_cohort_ode_reference/run.py times      # run time per arm, one at a time
    PYTHONPATH=v4 v4/.venv/bin/python experiments/44_cohort_ode_reference/run.py summary1   # stage 1's tables

Stage 2 (agents, on zebra; EXP44_NCPUS workers, EXP44_REPS reps per set and step, default 80):

    PYTHONPATH=v4 v4/.venv/bin/python experiments/44_cohort_ode_reference/run.py stage2
    PYTHONPATH=v4 v4/.venv/bin/python experiments/44_cohort_ode_reference/run.py summary2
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
e43 = root / 'experiments' / '43_starsim_ode_engine'
parts = here / 'ode_runs'
start, stop = 1950, 2041
wk, mo = 7/365, 1/12
ncpus = int(os.environ.get('EXP44_NCPUS', 2)) # A weekly Starsim run peaks at about 10 GB; each worker is replaced after every run (maxtasksperchild=1), as long-lived workers ran the laptop out of memory
n_extra, extra_seed = 9, 44


def load_module(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    sys.modules[name] = mod
    spec.loader.exec_module(mod)
    return mod


r43 = load_module('run43', e43 / 'run.py') # Exp 43's starsim_sim(), starsim_incidence(), starsim_series() and by_age(); loads exp 41's agents.py as r43.ag
ag = r43.ag
ss.solvers.Engine.group_bytes = 3e10 # Every step's results by group

# Arms: engine, age-group width (years; None for fastode_age), aging, step (years), RK4 substeps (0: Starsim's choice)
arms = sc.objdict(
    Cw=('starsim', 1.0, 'cohort', wk, 1),
    Cm=('starsim', 1.0, 'cohort', mo, 1),
    Qw=('starsim', 0.25, True, wk, 1),
    Qm=('starsim', 0.25, True, mo, 1),
    Fw=('fastode_age', None, None, 1/52, None), # 1/52 year: WPP's age edges on its grid (CONVENTIONS.md 8); Starsim's 7/365 doesn't put them there
    Fm=('fastode_age', None, None, mo, None),
)
extra_arms = sc.objdict(
    Qw_auto=('starsim', 0.25, True, wk, 0), # Set 0 only: the quarter-year reference as it has run so far
    Fw365=('fastode_age', None, None, wk, None), # fastode_age at Starsim's weekly step, as exps 41–43 compared agents with it
)
reference = dict(Cw='Fw', Qw='Fw', Qw_auto='Fw', Fw365='Fw', Cm='Fm', Qm='Fm')
groups5 = fa.groups5 # Exp 28's five age groups
glows = np.array([g[0] for g in groups5.values()], dtype=float)
stocks = ['prevalence', 'alive', 'prev_15', 'prev_pt'] + [f'prev_{g}' for g in groups5] + [f'share_{g}' for g in groups5]


#%% The sets

def make_sets():
    """ Exp 41's stage 2 sets 0–2, and 9 more drawn at random from the same pool (stage 1's usable draws meeting all three treatment targets),
    each with its settled start by single year of age and sex (as exp 41's make_sets()) """
    sw = load_module('sweep41', e41 / 'sweep.py')
    base = sc.load(e41 / 'agent_sets.obj')
    df = pd.read_csv(e41 / 'sweep_solves.csv')
    u = df[df.usable]
    fits = u[np.logical_and.reduce([u[k].between(*ag.ci(d)) for k, d in ag.tgt.items()])]
    pool = fits[~fits.draw.isin([s.draw for s in base])]
    pick = pool.sample(n=n_extra, random_state=extra_seed)
    post = sc.load(sw.exp40 / 'sweep_posterior.obj')
    sets = list(base)
    for k, (_, r) in enumerate(pick.iterrows(), start=len(base)):
        nat, trend = sw.cb37.to_pars(post.theta[int(r.post)])
        init, flagged = sw.cb32.untreated_equilibrium(nat)
        p = sw.cb32.model_pars(nat, trend)
        pi = p['rr_reinfection_treat']
        rr_treat = pi + r.omega*(1 - pi)
        p['rr_reinfection_treat'] = rr_treat
        st = fa.settle(p, sw.h, init, flagged, years=sw.cb32.settle_years, start=sw.cb32.start)
        table, share_flagged = fa.start_table(st)
        s = sc.objdict(set=k, draw=int(r.draw), post=int(r.post), nat=nat, trend=trend, rr_treat=rr_treat, table=table, share_flagged=share_flagged,
                       c=float(r.c), alpha=float(r.alpha), sigma=float(r.sigma), kappa=float(r.kappa), half_life=float(r.half_life)/12, mu0=float(r.mu0),
                       mu_f={y: float(r[f'mu_f_{y}']) for y in ag.knots}, h={y: float(r[f'h_{y}']) for y in ag.knots}, q=list(sw.q), eta=float(r.eta),
                       recorded_failure=float(r.recorded_failure), relapse_12=float(r.relapse_12))
        sets.append(s)
        print(f'Set {k}: draw {s.draw} (posterior {s.post}); alpha {s.alpha:.3f}, eta {s.eta:.4f}, start drift {st.drift:.1e}', flush=True)
    sc.save(here / 'sets.obj', sets)
    tbode4.save_versions(here, 'v4')
    return sets


def get_sets():
    return sc.load(here / 'sets.obj')


#%% Outputs by age

def move_fraction(pop, yr, dt):
    """ With aging by cohort, the years f since the last yearly move at each step (1 before the first: the start table's groups are completed ages) """
    moved = np.r_[False, pop[1:, 0] < 0.5*pop[:-1, 0]] # The youngest group is emptied by each move
    last = np.maximum.accumulate(np.where(moved, np.arange(len(yr)), 0))
    f = np.clip(yr - yr[last] + dt, 0, 1) # Aging since the move, counting the step it is applied in
    return np.where(np.cumsum(moved) > 0, f, 1.0), int(moved.sum())


def broad(x, lows, f=None):
    """ Values by fine age group → exp 28's five groups. With f (aging by cohort), the group for age a holds ages a − 1 + f to a + f, so a share
    1 − f of it is counted in the group of age a − 1 (exact for completed ages if ages are spread evenly within the group) """
    g = np.clip(np.digitize(lows + 1e-9, glows) - 1, 0, len(glows) - 1)
    out = np.zeros((x.shape[0], len(glows)))
    if f is None:
        for k in range(len(glows)):
            out[:, k] = x[:, g == k].sum(axis=1)
        return out
    gb = np.clip(np.digitize(lows - 1 + 1e-9, glows) - 1, 0, len(glows) - 1) # The group of age a − 1
    for k in range(len(glows)):
        out[:, k] = (f[:, None]*x[:, g == k]).sum(axis=1) + ((1 - f)[:, None]*x[:, gb == k]*(lows[gb == k] >= 1)).sum(axis=1)
    out[:, 0] += ((1 - f)[:, None]*x[:, lows < 1]).sum(axis=1) # The youngest group's people are all in the first broad group
    return out


def adult(x, lows, f=None):
    """ Values at 15+ by fine age group, split as broad() """
    if f is None:
        return x[:, lows >= 15 - 1e-9].sum(axis=1)
    j = int(np.argmin(np.abs(lows - 15)))
    return x[:, j+1:].sum(axis=1) + f*x[:, j]


#%% Runs

def starsim_steps(s, arm):
    """ Starsim's ODE in an arm: exp 41's per-step DataFrame (rates per person per year, shares), with prevalence and population share by age group """
    engine, width, aging, h, substeps = {**arms, **extra_arms}[arm]
    T = sc.timer()
    sim = r43.starsim_sim(s, width, aging, h, substeps)
    with warnings.catch_warnings():
        warnings.simplefilter('ignore')
        sim.run()
    secs = T.toc(output=True)
    r, tb = sim.results.tb, sim.diseases.tb
    o = tbode4.tx_outputs(sim, r43.starsim_incidence(sim, s.share_flagged))
    c = r43.starsim_series(sim, s)
    names = [getattr(x, 'name', x) for x in tb.states]
    names = [k for k in names if k in r]
    pop, lows = r43.by_age(r.susceptible)
    pop = sum(r43.by_age(r[k])[0] for k in names)
    act = r43.by_age(r.asymptomatic)[0] + r43.by_age(r.symptomatic)[0]
    yr = np.asarray(sim.t.yearvec, dtype=float)
    df = pd.DataFrame(dict(year=o.year, prevalence=o.prevalence, alive=c.alive, notifications=o.notifications, notifications_pt=o.notifications_pt,
                           mortality=o.mortality, mortality_tx=o.mortality_tx, ltfu=o.ltfu, ltfu_cured=o.ltfu_cured, relapse=o.relapse,
                           relapse_enter=o.relapse_enter, hidden_failure=o.hidden_failure, recorded_failure=o.recorded_failure, cure_complete=c.cure2/c.dt,
                           incidence=o.incidence, prev_pt=o.share_prev_pt))
    moves = 0
    if aging == 'cohort':
        f, moves = move_fraction(pop, yr, sim.t.dt_year)
        variants = dict(split=f, raw=None)
    else:
        variants = dict(split=None)
    for v, fv in variants.items():
        sfx = '' if v == 'split' else '_raw'
        P, A = broad(pop, lows, fv), broad(act, lows, fv)
        for k, g in enumerate(groups5):
            df[f'prev_{g}{sfx}'] = A[:, k]/P[:, k]
            df[f'share_{g}{sfx}'] = P[:, k]/P.sum(axis=1)
        df[f'prev_15{sfx}'] = adult(act, lows, fv)/adult(pop, lows, fv)
    return sc.objdict(set=s.set, arm=arm, steps=df, secs=secs, moves=moves, pop_check=c.pop_check)


def fastode_steps(s, arm):
    """ fastode_age (exact aging) at the arm's step: the same DataFrame (as exp 41's run_fa(), arm A) """
    h = {**arms, **extra_arms}[arm][3]
    p = ag.fa_pars(s)
    tx = fa.tx_options_v12(h, c=s.c, sigma=s.sigma, kappa=s.kappa, half_life=s.half_life, mu0=s.mu0, mu_f=ag.interp(s.mu_f), ltfu=ag.interp(s.h), ltfu_cure=s.q,
                           phase_dur=ag.phase_dur)
    T = sc.timer()
    with warnings.catch_warnings():
        warnings.simplefilter('ignore')
        out = fa.run_cohort(p, h, start, stop, table=s.table, share_flagged=s.share_flagged, tx=tx)
    secs = T.toc(output=True)
    per = lambda k: np.asarray(out[k], dtype=float)/h # Per-step counters (per person) as rates per person per year
    pop = np.asarray(out.population, dtype=float)
    df = pd.DataFrame(dict(year=out.year, prevalence=out.prevalence, alive=pop/pop[0], notifications=out.notifications, notifications_pt=per('tx_start_pt'),
                           mortality=out.mortality, mortality_tx=out.mortality_tx, ltfu=out.ltfu, ltfu_cured=out.ltfu_cured, relapse=out.relapse,
                           relapse_enter=per('relapse_enter'), hidden_failure=per('tx_fail_hidden'), recorded_failure=per('tx_fail_rec'),
                           cure_complete=per('cure_complete'), incidence=out.incidence, prev_pt=out.prev_pt, prev_15=out['prev_15+']))
    for g in groups5:
        df[f'prev_{g}'] = out[f'prev_{g}']
        df[f'share_{g}'] = out[f'share_{g}']
    return sc.objdict(set=s.set, arm=arm, steps=df, secs=secs, moves=0, pop_check=0.0)


def run_one(job):
    i, arm = job
    fn = parts / f'set{i:02d}_{arm}.obj'
    if fn.exists():
        return str(fn)
    s = next(x for x in get_sets() if x.set == i)
    engine = {**arms, **extra_arms}[arm][0]
    res = starsim_steps(s, arm) if engine == 'starsim' else fastode_steps(s, arm)
    sc.save(fn, res)
    print(f'set {i} {arm}: {res.secs:.1f} s', flush=True)
    return str(fn)


def stage1():
    ss.compile(verbose=False)
    parts.mkdir(exist_ok=True)
    order = ['Qw', 'Fw', 'Qm', 'Cw', 'Cm', 'Fm'] # Longest first
    jobs = [(i, arm) for arm in order + ['Fw365'] for i in range(len(get_sets()))] + [(0, 'Qw_auto')]
    with mp.get_context('fork').Pool(ncpus, maxtasksperchild=1) as pool:
        for _ in pool.imap_unordered(run_one, jobs):
            pass
    tbode4.save_versions(here, 'v4')
    print('STAGE1_DONE', flush=True)
    return


def times(reps=3, i=0):
    """ Seconds per run (sim built and run, or run_cohort()), one at a time on one core, median of reps at set i """
    ss.compile(verbose=False)
    s = next(x for x in get_sets() if x.set == i)
    rows = []
    for arm in arms:
        secs = [(starsim_steps(s, arm) if arms[arm][0] == 'starsim' else fastode_steps(s, arm)).secs for _ in range(reps)]
        rows.append(dict(arm=arm, secs=float(np.median(secs))))
        print(rows[-1], flush=True)
    df = pd.DataFrame(rows).set_index('arm')
    df.to_csv(here / 'stage1_times.csv')
    return df


#%% Stage 2: agents

agent_parts = here / 'agent_runs'
agent_sets, n_agents = [0, 1, 2], 100_000
agent_steps = sc.objdict(w=wk, m=mo)
agent_refs = sc.objdict(w=['Cw', 'Qw', 'Fw'], m=['Cm', 'Qm', 'Fm'])
tol = 1e-3


class AgeCounts(ss.Analyzer):
    """ Agents alive and with active TB in each of exp 28's five age groups, with `tol` added to ages, leaving out those dying in the step
    (exp 34's). Index i is the state at t_i """
    def init_post(self):
        super().init_post()
        self.alive = np.zeros((self.sim.t.npts, len(glows)))
        self.active = np.zeros_like(self.alive)
        self._count(0)
        return

    def _count(self, i):
        ppl, tb = self.sim.people, self.sim.diseases.tb
        if i >= len(self.alive):
            return
        g = lambda u: np.clip(np.digitize(np.asarray(ppl.age.raw[u], dtype=float) + tol, glows) - 1, 0, len(glows) - 1)
        def living(u): # Analyzers run before People.step_die() removes the dead
            u = np.asarray(u).astype(int)
            return u[~((ppl.ti_dead.raw[u] <= self.ti) | (ppl.ti_removed.raw[u] <= self.ti))] if i > 0 else u
        n = len(glows)
        self.alive[i] = np.bincount(g(living(ppl.auids)), minlength=n)
        self.active[i] = np.bincount(g(living(tb.asymptomatic.uids)), minlength=n) + np.bincount(g(living(tb.symptomatic.uids)), minlength=n)
        return

    def step(self):
        self._count(self.ti + 1)
        return


def make_agent_sim(s, h, seed):
    """ Exp 41's agents (arm A), at step h """
    wpp = tbode4.WPP()
    t = s.trend
    tx = tbode4.lai_tpt_treatment(row=dict(tx_covg_2010=t.tx_covg_2010, tx_covg_2024=t.tx_covg_2024, efficacy_1995=t.efficacy_1995,
                                           efficacy_2024=t.efficacy_2024, p_relapse=t.p_relapse), step=h, end=stop)
    sym_dead = ss.peryear(ss.timeseries({1995.0: t.sym_dead_1995, 2024.0: t.sym_dead_2024}, interpolation='linear'))
    nat = {k: v for k, v in s.nat.items() if k not in ['sym_dead', 'mu']}
    nat['rr_reinfection_treat'] = s.rr_treat
    tb = tbode4.TBTreatV12(init=tbode4.init_table(s.table, ag.table_lows), tx_rate=tx.tx_rate, c=s.c, sigma=s.sigma, kappa=s.kappa, half_life=s.half_life,
                           mu0=s.mu0, mu_f=dict(s.mu_f), ltfu=dict(s.h), ltfu_cure=s.q, tx_phase_dur=tbode4.phase_lengths(ag.tx_dur, ag.phase_dur, h),
                           sym_dead=sym_dead, mu=0, **nat)
    demog = [ss.Pregnancy(fertility_rate=ag.annual_asfr(wpp), rate_per=1000, min_age=10, max_age=55, name='pregnancy'), tbode4.death_rate(wpp)]
    sim = ss.Sim(tb, demographics=demog, people=ss.population('India', year=start, n_agents=n_agents), total_pop=n_agents, start=start, stop=stop,
                 dt=r43.dts[h], solver='abm', rand_seed=seed, verbose=0, analyzers=[tbode4.Incidence(share_flagged=s.share_flagged), tbode4.TxChecks(), AgeCounts()])
    sim.stratify(age=tbode4.age_edges(1.0), sex=tbode4.sexes) # The start table's groups (CLAUDE.md, exp 30)
    return sim


def run_agent(job):
    i, step, rep = job
    fn = agent_parts / f'set{i}_{step}_rep{rep:02d}.obj'
    if fn.exists():
        return str(fn)
    T = sc.timer()
    s = next(x for x in get_sets() if x.set == i)
    h = agent_steps[step]
    seed = 440_000 + 10_000*i + 1_000*list(agent_steps.keys()).index(step) + rep
    sim = make_agent_sim(s, h, seed)
    with warnings.catch_warnings():
        warnings.simplefilter('ignore')
        sim.run()
    I = sim.diseases.tb.tx_info
    o = tbode4.tx_outputs(sim, sim.analyzers.incidence)
    r = sim.results.tb
    alive = np.asarray(sim.results.alive.values, dtype=float)
    cure2 = sum(np.asarray(r[k].values, dtype=float) for k in I.tx_cure if k.endswith('_symptomatic') or k.endswith('_asymptomatic'))/alive/h
    a = sim.analyzers.agecounts
    df = pd.DataFrame(dict(year=o.year, prevalence=o.prevalence, alive=alive/alive[0], notifications=o.notifications, notifications_pt=o.notifications_pt,
                           mortality=o.mortality, mortality_tx=o.mortality_tx, ltfu=o.ltfu, ltfu_cured=o.ltfu_cured, relapse=o.relapse, relapse_enter=o.relapse_enter,
                           hidden_failure=o.hidden_failure, recorded_failure=o.recorded_failure, cure_complete=cure2, incidence=o.incidence, prev_pt=o.share_prev_pt,
                           prev_15=a.active[:, 1:].sum(axis=1)/a.alive[:, 1:].sum(axis=1)))
    for k, g in enumerate(groups5):
        df[f'prev_{g}'] = a.active[:, k]/a.alive[:, k]
        df[f'share_{g}'] = a.alive[:, k]/a.alive.sum(axis=1)
    checks = dict(sim.analyzers.txchecks.c)
    res = sc.objdict(set=i, step=step, rep=rep, seed=seed, steps=df, checks=checks, secs=T.toc(output=True))
    sc.save(fn, res)
    return str(fn)


def stage2():
    ss.compile(verbose=False)
    tbode4.use_drawn_start()
    agent_parts.mkdir(exist_ok=True)
    reps = int(os.environ.get('EXP44_REPS', 80))
    jobs = [(i, step, rep) for step in ['w', 'm'] for i in agent_sets for rep in range(reps)] # Weekly (longest) first
    with mp.get_context('fork').Pool(ncpus, maxtasksperchild=1) as pool:
        for k, _ in enumerate(pool.imap_unordered(run_agent, jobs)):
            if k % 20 == 0:
                print(f'{k + 1} of {len(jobs)} agent runs', flush=True)
    tbode4.save_versions(agent_parts, 'v4') # The machine's versions (zebra's checkout)
    print('STAGE2_DONE', flush=True)
    return


def summary2():
    """ Agents ÷ each ODE arm at the same step: mean ± SE over reps, by set and window (from 1995) """
    odes = {(r.set, r.arm): r.steps for r in (sc.load(f) for f in sorted(parts.glob('set*.obj')))}
    runs = [sc.load(f) for f in sorted(agent_parts.glob('*.obj'))]
    rows = []
    for i in agent_sets:
        for step in agent_steps:
            rs = [r for r in runs if r.set == i and r.step == step]
            if not rs:
                continue
            for w in ['early', 'late', 'const']:
                va = pd.DataFrame([windowed(r.steps, w) for r in rs])
                for arm in agent_refs[step]:
                    vo = windowed(odes[(i, arm)], w)
                    for k in vo:
                        if k in va and np.isfinite(vo[k]) and vo[k] != 0 and not k.endswith('_raw'):
                            x = va[k].values/vo[k]
                            rows.append(dict(set=i, step=step, window=w, ode=arm, output=k, ratio=x.mean(), se=x.std(ddof=1)/np.sqrt(len(x)), reps=len(x)))
    df = pd.DataFrame(rows)
    df.to_csv(here / 'stage2_by_set.csv', index=False)
    keys = ['prevalence', 'alive', 'prev_15'] + [f'prev_{g}' for g in groups5] + [f'share_{g}' for g in groups5] + \
           ['notifications_per_case', 'mortality_per_case', 'incidence_per_case', 'relapse_per_case', 'eta', 'share_notif_pt', 'prev_pt']
    lines = [f'Stage 2: agents ({n_agents:,} at the start) ÷ each ODE at the same step, mean ± SE over reps, by window (1.00 = match)']
    for step in agent_steps:
        for i in agent_sets:
            d = df[(df.set == i) & (df.step == step)]
            if not len(d):
                continue
            lines += ['', f'{"Weekly" if step == "w" else "Monthly"}, set {i} ({int(d.reps.iloc[0])} reps): 1995–2010 | 2010–2025 | 2025–2041']
            for k in keys:
                cells = []
                for arm in agent_refs[step]:
                    x = d[(d.output == k) & (d.ode == arm)].set_index('window')
                    if len(x):
                        cells.append(f'{arm} ' + ' | '.join(f'{x.ratio[w]:.3f}±{x.se[w]:.3f}' for w in ['early', 'late', 'const']))
                lines.append(f'  {k:24s} ' + '   '.join(cells))
    ck = pd.DataFrame([dict(set=r.set, step=r.step, **r.checks) for r in runs]).groupby(['step']).sum(numeric_only=True).drop(columns=['set'])
    lines += ['', 'Pitfall checks summed over runs (TxChecks; see exp 41):', ck.T.to_string(),
              '', f'Run time per agent run, median: ' + ', '.join(f'{st} {np.median([r.secs for r in runs if r.step == st]):.0f} s' for st in agent_steps if any(r.step == st for r in runs))]
    text = '\n'.join(lines)
    sc.savetext(here / 'stage2_summary.out', text)
    print(text)
    return df


#%% Summary

def windowed(df, w):
    """ Exp 41's windowed outputs, plus means of the outputs by age (and the unsplit ones, where present) and of the population """
    out = ag.windowed(df, w)
    lo, hi = ag.windows[w]
    x = df[(df.year >= lo - 1e-9) & (df.year < hi - 1e-9)]
    for k in [c for c in df.columns if c.startswith('prev_') or c.startswith('share_') or c == 'alive']:
        if k not in out:
            out[k] = x[k].mean()
    return out


def jan1(df):
    """ Stocks on 1 January, 1951–2040 (the step nearest each 1 January) """
    idx = [int(np.argmin(np.abs(df.year.values - y))) for y in range(start + 1, stop)]
    return df.iloc[idx].reset_index(drop=True)


def compare(a, b):
    """ An arm's run against its reference at the same step: % difference by window, on 1 January (largest), and at any step (largest) """
    rows = []
    for w in ag.windows:
        wa, wb = windowed(a, w), windowed(b, w)
        for k in wb:
            if k in wa and np.isfinite(wb[k]) and wb[k] != 0:
                rows.append(dict(metric=w, output=k, pct=100*(wa[k]/wb[k] - 1)))
    ja, jb = jan1(a), jan1(b)
    for k in stocks:
        rows.append(dict(metric='jan1_max', output=k, pct=100*np.nanmax(np.abs(ja[k].values/jb[k].values - 1))))
        bk = b[k].values if len(a) == len(b) else np.interp(a.year.values, b.year.values, b[k].values) # The reference's stocks on the arm's steps
        ok = bk != 0
        rows.append(dict(metric='step_max', output=k, pct=100*np.nanmax(np.abs(a[k].values[ok]/bk[ok] - 1))))
        if f'{k}_raw' in a:
            rows.append(dict(metric='jan1_max_raw', output=k, pct=100*np.nanmax(np.abs(ja[f'{k}_raw'].values/jb[k].values - 1))))
            rows.append(dict(metric='step_max_raw', output=k, pct=100*np.nanmax(np.abs(a[f'{k}_raw'].values[ok]/bk[ok] - 1))))
            for w in ag.windows:
                lo, hi = ag.windows[w]
                xa, xb = a[(a.year >= lo - 1e-9) & (a.year < hi - 1e-9)], b[(b.year >= lo - 1e-9) & (b.year < hi - 1e-9)]
                rows.append(dict(metric=f'{w}_raw', output=k, pct=100*(xa[f'{k}_raw'].mean()/xb[k].mean() - 1)))
    return pd.DataFrame(rows)


def summary1():
    runs = {(r.set, r.arm): r for r in (sc.load(f) for f in sorted(parts.glob('set*.obj')))}
    rows = []
    for (i, arm), r in runs.items():
        if arm in reference:
            d = compare(r.steps, runs[(i, reference[arm])].steps)
            d.insert(0, 'arm', arm)
            d.insert(0, 'set', i)
            rows.append(d)
        for x, y in [('Cm', 'Cw'), ('Qm', 'Qw'), ('Fm', 'Fw')]: # The step's effect within each engine (windows only)
            if arm == x and (i, y) in runs:
                d = compare(r.steps, runs[(i, y)].steps)
                d = d[d.metric.isin(list(ag.windows))]
                d.insert(0, 'arm', f'{x}÷{y}')
                d.insert(0, 'set', i)
                rows.append(d)
    df = pd.concat(rows)
    df.to_csv(here / 'stage1_compare.csv', index=False)
    windows1995 = ['early', 'late', 'const']
    big = lambda d: d.pct.abs().max()
    lines = [f'Stage 1: largest |% difference| over {df.set.nunique()} sets (0 = match). Starsim arms ÷ fastode_age at the same step; Cm÷Cw etc. the step\'s effect. Fw is fastode_age at 1/52-year steps; Fw365 at Starsim\'s 7/365.']
    groups = sc.objdict(
        all_ages=[k for k in df.output.unique() if not (k.startswith('prev_') and k[5:] in groups5) and not k.startswith('share_') and k not in ['prev_15']],
        by_age=[f'prev_{g}' for g in groups5] + [f'share_{g}' for g in groups5] + ['prev_15'],
    )
    with pd.option_context('display.width', 250, 'display.max_rows', 500):
        for metric_set, label in [(['pre'], '1950–1995 window'), (windows1995, 'windows from 1995'), (['jan1_max'], '1 January, any year'), (['step_max'], 'any step'),
                                  (['pre_raw', 'early_raw', 'late_raw', 'const_raw'], 'windows, unsplit (cohort arms)'), (['jan1_max_raw'], '1 January, unsplit'),
                                  (['step_max_raw'], 'any step, unsplit')]:
            d = df[df.metric.isin(metric_set)]
            if not len(d):
                continue
            t = d.groupby(['output', 'arm']).pct.apply(lambda x: x.abs().max()).unstack('arm')
            lines += ['', f'{label}:', t.round(3).to_string()]
        flag = df[(df.arm.isin(['Cw', 'Cm'])) & (~df.metric.str.contains('raw')) & (df.pct.abs() > 0.5)]
        lines += ['', f'Cohort arms (split) beyond 0.5%: {len(flag)} rows' + ('' if not len(flag) else '\n' + flag.sort_values('pct', key=abs, ascending=False).head(30).to_string(index=False))]
    t = pd.DataFrame([dict(set=i, arm=arm, secs=r.secs, moves=r.moves, pop_check=r.pop_check) for (i, arm), r in runs.items()])
    lines += ['', 'Seconds per run (up to 3 at once; `times` gives runs alone), median over sets; yearly moves; largest |group sum ÷ alive − 1|:',
              t.groupby('arm').agg(secs=('secs', 'median'), moves=('moves', 'max'), pop_check=('pop_check', 'max')).to_string()]
    if (here / 'stage1_times.csv').exists():
        lines += ['', 'Seconds per run, one at a time on one core (median of 3, set 0):', pd.read_csv(here / 'stage1_times.csv').round(2).to_string(index=False)]
    text = '\n'.join(lines)
    sc.savetext(here / 'stage1_summary.out', text)
    print(text)
    return df


if __name__ == '__main__':
    which = sys.argv[1] if len(sys.argv) > 1 else 'stage1'
    dict(sets=make_sets, stage1=stage1, times=times, summary1=summary1, stage2=stage2, summary2=summary2)[which]()
