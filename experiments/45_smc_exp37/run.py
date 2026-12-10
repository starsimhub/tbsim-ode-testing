"""
Experiment 45: Starsim's SMC on exp 37's calibration, run on Starsim's ODE (single-year groups aged by cohort). See README.md. From the repo root:

    PYTHONPATH=v4 v4/.venv/bin/python experiments/45_smc_exp37/run.py check      # stage 0.1: both engines at 3 posterior draws, output by output
    PYTHONPATH=v4 v4/.venv/bin/python experiments/45_smc_exp37/run.py posterior  # stage 0.2: targets and log-likelihoods at 20 posterior draws
    PYTHONPATH=v4 v4/.venv/bin/python experiments/45_smc_exp37/run.py prior      # stage 0.3: 500 prior draws, corners included
    PYTHONPATH=v4 v4/.venv/bin/python experiments/45_smc_exp37/run.py times      # stage 0.5: seconds per whole draw, and worker start-up
    PYTHONPATH=v4 v4/.venv/bin/python experiments/45_smc_exp37/run.py summary0   # stage 0's tables from the saved runs

EXP45_NCPUS sets the worker count (default 4 on the laptop). Workers are replaced after every task (CLAUDE.md, Environment).

The Starsim draw (starsim_draw()) is exp 37's model as its agents.py builds it for both solvers (tb_model(): TBTreat(course='fixed'), exp 24's
schedules, mu = 0 with WPP's deaths), here as Starsim's ODE with single-year groups by sex aged by cohort, 2-month steps and one RK4 substep. Each
draw starts from its untreated equilibrium without ages (exp 32's untreated_equilibrium()), settles for 100 years in the same setup with 1950's
demography frozen and no treatment (as exp 43's frozen_sim()), and runs 1950–2041 from that settled start. Its targets use exp 37's definitions
(agents.py's target_values()); its log-likelihood is exp 37's (exp 24's loglik(), with the progression targets from tbode4.latent's chain).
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

here = sc.thispath(__file__)
root = here.parents[1]
sys.path.insert(0, str(root / 'v4'))
import tbode4 # noqa: E402
from tbode4 import fastode_age as fa # noqa: E402

e37 = root / 'experiments' / '37_notif2019_coverage_bound'
ncpus = int(os.environ.get('EXP45_NCPUS', 4))
start, stop = 1950, 2041
h = 1/6 # Starsim's step: 2 months, so the 6-month course is 3 steps and the relapse delay 9
settle_years = 100
width = 1.0 # Single-year groups (100+ open), aged by cohort
substeps = 1
foi_h_max, substeps_fast = 0.5, 4 # Rerun with 4 substeps if the force of infection × step exceeds 0.5 (stage 0.4; CONVENTIONS.md 8)
bad_ll = 20 # Draws more than this below the best log-likelihood (CONVENTIONS.md 8)
draw_seed = 45
beta_max = 200 # Bounds on beta in Starsim's model (tbsim's [0, 50] excludes part of the prior, 2–100)
ss.solvers.Engine.group_bytes = 1e9


def load_module(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    sys.modules[name] = mod
    spec.loader.exec_module(mod)
    return mod


ag37 = load_module('agents37', e37 / 'agents.py') # tb_model(), ode_incidence(), ode_by_age(), per_step(), target_values()
ag37.dts['bimonth'] = ss.months(2)
cb = ag37.calib() # Exp 37's calib.py: to_pars, untreated_equilibrium, model_pars, run_draw, outputs, progression, loglik, priors, names
wpp = ag37.wpp
run_targets = list(cb.targets) # The 10 targets in the likelihood (8 from the run, 2 progression)


#%% The Starsim draw

def frozen_sim(nat, trend, eq, substeps=substeps):
    """ The frozen start: 100 years of 1950's demography, no treatment, sym_dead at its 1995 value, from the untreated equilibrium without ages """
    nat = {k: v for k, v in nat.items() if k not in ['sym_dead', 'mu']}
    tb = tbode4.TBTreat(init=eq, course='fixed', sym_dead=trend.sym_dead_1995, mu=0, **nat)
    sim = ss.Sim(tb, demographics=tbode4.ode_demographics(wpp, frozen=True), people=ss.population('India', year=start), total_pop=1.0, start=start,
                 stop=start + settle_years, dt=ss.months(2), aging='cohort', solver=ss.solvers.ode(substeps=substeps), verbose=0)
    sim.stratify(age=tbode4.age_edges(width), sex=tbode4.sexes)
    return sim


def main_sim(s, substeps=substeps):
    """ 1950–2041 from the settled start: exp 37's tb_model() as Starsim's ODE """
    tb = ag37.tb_model(s, 'bimonth')
    sim = ss.Sim(tb, demographics=tbode4.ode_demographics(wpp), people=ss.population('India', year=start), total_pop=1.0, start=start, stop=stop,
                 dt=ss.months(2), aging='cohort', solver=ss.solvers.ode(substeps=substeps), verbose=0)
    sim.stratify(age=tbode4.age_edges(width), sex=tbode4.sexes)
    return sim


def health(sim):
    """ The smallest compartment (any state, age group and sex, any step) and the largest relative gap between the states' sum and people alive """
    r = sim.results.tb
    names = [k for k in tbode4.tb_states if k in r]
    lo = min(float(np.min(ag37.by_age_sex(r[k])[0])) for k in names)
    tot = sum(np.asarray(r[k].values, dtype=float) for k in names)
    alive = np.asarray(sim.results.alive.values, dtype=float)
    finite = all(np.all(np.isfinite(np.asarray(r[k].values, dtype=float))) for k in names)
    return lo, float(np.max(np.abs(tot/alive - 1))), finite


def foi_h(sim, nat):
    """ The largest force of infection on susceptibles over the run × the step: beta × (trans_asymp × asymptomatic + symptomatic) ÷ alive × h """
    r = sim.results.tb
    v = lambda k: np.asarray(r[k].values, dtype=float)
    alive = np.asarray(sim.results.alive.values, dtype=float)
    return float(np.max(nat['beta']*(nat['trans_asymp']*v('asymptomatic') + v('symptomatic'))/alive)*sim.t.dt_year)


def split_adult(sim):
    """ 15+ prevalence and asymptomatic share at each step, with the boundary group split by the time since the yearly move (exp 44's adult()) """
    r = sim.results.tb
    names = [k for k in tbode4.tb_states if k in r]
    pop = sum(ag37.by_age_sex(r[k])[0] for k in names)
    lows = ag37.by_age_sex(r.susceptible)[1]
    asy = ag37.by_age_sex(r.asymptomatic)[0]
    act = asy + ag37.by_age_sex(r.symptomatic)[0]
    yr = np.asarray(sim.t.yearvec, dtype=float)
    moved = np.r_[False, pop[1:, 0] < 0.5*pop[:-1, 0]]
    last = np.maximum.accumulate(np.where(moved, np.arange(len(yr)), 0))
    f = np.where(np.cumsum(moved) > 0, np.clip(yr - yr[last] + sim.t.dt_year, 0, 1), 1.0)
    j = int(np.argmin(np.abs(lows - 15)))
    a = lambda x: x[:, j+1:].sum(axis=1) + f*x[:, j]
    return a(act)/a(pop), a(asy)/a(act), f


def starsim_draw(theta, keep=False, substeps=None):
    """ One draw on Starsim's ODE: with substeps=None, one RK4 substep, rerun with substeps_fast if the force of infection × step exceeded foi_h_max
    (CONVENTIONS.md 8); with substeps given, that number only. Returns as starsim_draw_fixed(), with reruns = 1 if it was rerun """
    if substeps is not None:
        return starsim_draw_fixed(theta, keep, substeps)
    res = starsim_draw_fixed(theta, keep, globals()['substeps'])
    res.reruns = 0
    if res.status == 'ok' and res.foi_h > foi_h_max:
        secs = res.secs_start + res.secs_run
        res = starsim_draw_fixed(theta, keep, substeps_fast)
        res.reruns, res.secs_first = 1, secs
    return res


def starsim_draw_fixed(theta, keep=False, substeps=1):
    """
    One draw on Starsim's ODE. Returns an objdict: status ('ok', 'no_equilibrium', 'extinct', 'error'), targets (exp 37's outputs), loglik, health
    checks, seconds per part; with keep, the per-step outputs too
    """
    res = sc.objdict(status='ok', targets={}, loglik=-np.inf, min_comp=np.nan, pop_gap=np.nan, finite=True, warnings=0, secs_start=0.0, secs_run=0.0, error='',
                     substeps=substeps, foi_h=np.nan)
    theta = np.asarray(theta, dtype=float)
    nat, trend = cb.to_pars(theta)
    prog = cb.cb32.progression(nat)
    nat_ss = dict(nat, beta=ss.par(ss.peryear(nat['beta']), bounds=[0, beta_max])) # tbsim's TB bounds beta at 50, below the prior's 100
    t0 = time.perf_counter()
    try:
        eq, flagged = cb.untreated_equilibrium(nat)
        if eq is None:
            res.status = 'no_equilibrium'
            res.targets = {k: np.nan for k in cb.out_keys} | prog
            return res
        eq = {k: v for k, v in eq.items() if v > 0}
        with warnings.catch_warnings(record=True) as w:
            warnings.simplefilter('always')
            sim1 = frozen_sim(nat_ss, trend, eq, substeps).run()
            st = tbode4.settled_start(sim1)
            lo1, gap1, fin1 = health(sim1)
            res.secs_start = time.perf_counter() - t0
            r1 = sim1.results.tb
            act = float(np.asarray(r1.asymptomatic.values)[-1] + np.asarray(r1.symptomatic.values)[-1])
            if act/float(np.asarray(sim1.results.alive.values)[-1]) < 1e-9:
                res.status = 'extinct'
                res.targets = {k: np.nan for k in cb.out_keys} | prog
                return res
            s = sc.objdict(nat=nat_ss, trend=trend, table=st.table, share_flagged=flagged)
            t1 = time.perf_counter()
            sim2 = main_sim(s, substeps)
            sim2.run()
            res.secs_run = time.perf_counter() - t1
            res.warnings = len(w)
        lo2, gap2, fin2 = health(sim2)
        res.foi_h = max(foi_h(sim1, nat), foi_h(sim2, nat)) # The largest force of infection × step
        res.min_comp, res.pop_gap, res.finite = min(lo1, lo2), max(gap1, gap2), fin1 and fin2
        out = ag37.per_step(sim2, ag37.ode_incidence(sim2, flagged), *ag37.ode_by_age(sim2))
        tv = ag37.target_values(out, trend.over_detection)
        p15s, asy15s, f = split_adult(sim2)
        at = lambda y: int(np.argmin(np.abs(out.year - y)))
        tv['prevalence_split'] = p15s[at(2020)] # With the split: should equal the unsplit value on 1 January
        tv['move_fraction_2020'] = f[at(2020)]
        res.targets = tv | prog
        res.loglik = float(cb.loglik(res.targets))
        res.drift = max(st.drift.values())
        if keep:
            res.steps = pd.DataFrame(dict(year=out.year, prevalence=out.prevalence, prev15=out['prev_15+'], prev15_split=p15s, asy15=out['prop_asymptomatic_15+'],
                                          asy15_split=asy15s, first=out.first, tx_start=out.tx_start, deaths=out.deaths, alive=out.alive))
    except Exception as e:
        res.status, res.error = 'error', repr(e)
        res.targets = {k: np.nan for k in cb.out_keys} | prog
    return res


def fastode_draw(theta, keep=False):
    """ The same draw on fastode_age, as exp 37 ran it (exp 32's run_draw(): monthly, exact aging) """
    res = sc.objdict(status='ok', targets={}, loglik=-np.inf, secs=0.0, error='')
    theta = np.asarray(theta, dtype=float)
    nat, trend = cb.to_pars(theta)
    t0 = time.perf_counter()
    try:
        with warnings.catch_warnings():
            warnings.simplefilter('ignore')
            out = cb.run_draw(theta)
        if out is None:
            res.status = 'none'
            res.targets = {k: np.nan for k in cb.out_keys} | cb.cb32.progression(nat)
        else:
            res.targets = cb.outputs(out) | cb.cb32.progression(nat)
            res.loglik = float(cb.loglik(res.targets))
            if keep:
                res.steps = pd.DataFrame(dict(year=out.year, prevalence=out.prevalence, prev15=out['prev_15+'], asy15=out['prop_asymptomatic_15+'],
                                              first=out['first'], tx_start=out['tx_start'], deaths=out['deaths'], alive=out.alive))
    except Exception as e:
        res.status, res.error = 'error', repr(e)
    res.secs = time.perf_counter() - t0
    return res


def both(job):
    """ One draw on both engines (a pool task) """
    i, theta, kind, keep = job
    a = starsim_draw(theta, keep=keep)
    b = fastode_draw(theta, keep=keep)
    return sc.objdict(i=i, kind=kind, theta=np.asarray(theta, dtype=float), starsim=a, fastode=b)


def run_jobs(jobs, n=None):
    """ Jobs over a fork pool, each worker replaced after every task; the parent warms WPP's data and Starsim's kernels first """
    fa.Demography(fa.cohort_grid(1/12), cohort=True)
    ss.compile(verbose=False)
    n = n or ncpus
    out = []
    T = sc.timer()
    with mp.get_context('fork').Pool(n, maxtasksperchild=1) as pool:
        for k, r in enumerate(pool.imap_unordered(both, jobs)):
            out.append(r)
            if (k + 1) % 20 == 0 or k + 1 == len(jobs):
                print(f'  {k + 1}/{len(jobs)} draws, {T.toc(output=True):.0f} s', flush=True)
    return sorted(out, key=lambda r: r.i)


#%% Draws

def posterior_draws(n, seed=draw_seed):
    """ n distinct draws from exp 37's two IMIS seeds (half from each; weighted resampling without replacement, badly fitting points left out) """
    rng = np.random.default_rng(seed)
    rows = []
    for name in ['real', 'real_seed2']:
        r = sc.load(e37 / f'{name}.obj')
        w = np.where(r.ll >= np.max(r.ll) - bad_ll, r.weights, 0.0)
        idx = rng.choice(len(w), size=n//2, replace=False, p=w/w.sum())
        rows += [dict(source=name, index=int(i), theta=np.asarray(r.theta[i], dtype=float), ll37=float(r.ll[i]),
                      outs37=dict(zip(r.out_keys, map(float, r.outs[i])))) for i in idx]
    return rows


def prior_draws(n_uniform=400, n_corner=100, seed=draw_seed):
    """ Draws from exp 37's prior: uniform on the unit cube, and corner draws (each coordinate at 0.005 or 0.995 with probability 0.6, else uniform) """
    rng = np.random.default_rng(seed + 1)
    Z = rng.random((n_uniform, cb.d))
    C = rng.random((n_corner, cb.d))
    pick = rng.random((n_corner, cb.d)) < 0.6
    C = np.where(pick, np.where(rng.random((n_corner, cb.d)) < 0.5, 0.005, 0.995), C)
    kinds = ['uniform']*n_uniform + ['corner']*n_corner
    return cb.from_unit(np.vstack([Z, C])), kinds


def fastest_rate(theta):
    """ The draw's fastest per-year rate among the natural history (the RK4 step's stiffness): k_latent·(inf_non + inf_asy)/k is the recent
    latent exit at the start; the others are constant """
    nat, _ = cb.to_pars(theta)
    keys = ['inf_cle', 'inf_non', 'inf_asy', 'k_latent', 'non_rec', 'non_asy', 'asy_non', 'asy_sym', 'sym_asy', 'sym_dead']
    return max(nat[k] for k in keys if k in nat), nat['inf_cle'] + nat['inf_non'] + nat['inf_asy'] + nat['k_latent']


#%% Stages

def check(n=3):
    """ Stage 0.1: both engines at n posterior draws, output by output on 1 January, and every target """
    rows = posterior_draws(2*((n + 1)//2), seed=draw_seed + 10)[:n]
    res = run_jobs([(k, r['theta'], 'posterior', True) for k, r in enumerate(rows)], n=min(n, ncpus))
    sc.save(here / 'stage0_check.obj', res)
    lines = ['Stage 0.1: Starsim\'s ODE (single years by cohort, 2-month steps, one substep) ÷ fastode_age (exp 37\'s engine, monthly, exact aging)']
    for r in res:
        a, b = r.starsim, r.fastode
        lines.append(f'\nDraw {r.i}: status {a.status}/{b.status} {a.error}{b.error}; log-likelihood {a.loglik:.4f} vs {b.loglik:.4f}; '
                     f'min compartment {a.min_comp:.2e}; population gap {a.pop_gap:.1e}; warnings {a.warnings}; drift {a.get("drift", np.nan):.1e}')
        if a.status != 'ok' or b.status != 'ok':
            continue
        sa, sb = a.steps.set_index('year'), b.steps.set_index('year')
        years = np.arange(1951, 2041)
        pick = lambda df: df.iloc[[int(np.argmin(np.abs(df.index.values - y))) for y in years]].set_index(years)
        pa, pb = pick(sa), pick(sb)
        stocks = ['prevalence', 'prev15', 'asy15', 'alive']
        ratio = (pa[stocks]/pb[stocks] - 1).abs().max()
        lines.append('  Largest |ratio − 1| on 1 January 1951–2040: ' + ', '.join(f'{k} {v:.2e}' for k, v in ratio.items())
                     + f'; 15+ prevalence split vs unsplit on 1 January: {np.max(np.abs(pa.prev15_split/pa.prev15 - 1)):.1e}')
        tg = pd.DataFrame(dict(starsim=pd.Series(a.targets), fastode=pd.Series(b.targets))).reindex(run_targets)
        tg['ratio'] = tg.starsim/tg.fastode
        lines.append(tg.to_string(float_format=lambda x: f'{x:.6g}'))
    text = '\n'.join(lines)
    sc.savetext(here / 'stage0_check.out', text)
    print(text)
    tbode4.save_versions(here, 'v4')


def posterior(n=20):
    """ Stage 0.2: n posterior draws on both engines, and fastode_age at these pins against exp 37's saved values """
    rows = posterior_draws(n)
    res = run_jobs([(k, r['theta'], 'posterior', False) for k, r in enumerate(rows)])
    for r, row in zip(res, rows):
        r.update(source=row['source'], index=row['index'], ll37=row['ll37'], outs37=row['outs37'])
    sc.save(here / 'stage0_posterior.obj', res)
    summary_posterior(res)


def summary_posterior(res=None):
    res = res or sc.load(here / 'stage0_posterior.obj')
    recs = []
    for r in res:
        rec = dict(draw=r.i, source=r.source, status=f'{r.starsim.status}/{r.fastode.status}', ll_starsim=r.starsim.loglik, ll_fastode=r.fastode.loglik,
                   ll_exp37=r.ll37, min_comp=r.starsim.min_comp, pop_gap=r.starsim.pop_gap)
        for k in run_targets[:8]:
            rec[k] = r.starsim.targets[k]/r.fastode.targets[k]
            rec[f'{k}_37'] = r.fastode.targets[k]/r.outs37[k]
        recs.append(rec)
    df = pd.DataFrame(recs)
    df.to_csv(here / 'stage0_posterior.csv', index=False)
    t8 = run_targets[:8]
    lines = ['Stage 0.2: 20 of exp 37\'s posterior draws (10 per IMIS seed, weighted, badly fitting points left out)',
             f'\nLog-likelihood, Starsim − fastode_age: median {np.median(df.ll_starsim - df.ll_fastode):+.4f}, largest |gap| {np.max(np.abs(df.ll_starsim - df.ll_fastode)):.4f}',
             f'Log-likelihood, fastode_age at these pins − exp 37\'s saved: largest |gap| {np.max(np.abs(df.ll_fastode - df.ll_exp37)):.2e}',
             '\nTargets, Starsim ÷ fastode_age − 1 (largest |·| over draws):',
             '  ' + ', '.join(f'{k} {np.max(np.abs(df[k] - 1)):.2e}' for k in t8),
             'Targets, fastode_age at these pins ÷ exp 37\'s saved − 1 (largest |·|):',
             '  ' + ', '.join(f'{k} {np.max(np.abs(df[k + "_37"] - 1)):.1e}' for k in t8),
             f'\nSmallest compartment {df.min_comp.min():.2e}; largest population gap {df.pop_gap.max():.1e}; statuses {df.status.value_counts().to_dict()}']
    with pd.option_context('display.width', 250, 'display.max_columns', 30):
        lines += ['\nBy draw (targets as Starsim ÷ fastode_age):', df[['draw', 'source', 'status', 'll_starsim', 'll_fastode', 'll_exp37'] + t8].round(5).to_string(index=False)]
    text = '\n'.join(lines)
    sc.savetext(here / 'stage0_posterior.out', text)
    print(text)


def prior():
    """ Stage 0.3: prior draws on both engines; saved in parts of 50 so a stopped run resumes """
    theta, kinds = prior_draws()
    parts = here / 'prior_parts'
    parts.mkdir(exist_ok=True)
    for p0 in range(0, len(theta), 50):
        fn = parts / f'part{p0:04d}.obj'
        if fn.exists():
            continue
        print(f'Prior draws {p0}–{p0 + 49}', flush=True)
        res = run_jobs([(k, theta[k], kinds[k], False) for k in range(p0, min(p0 + 50, len(theta)))])
        sc.save(fn, res)
    summary_prior()


def summary_prior():
    res = sum((sc.load(f) for f in sorted((here / 'prior_parts').glob('part*.obj'))), [])
    recs = []
    for r in res:
        fr, exit_rate = fastest_rate(r.theta)
        a, b = r.starsim, r.fastode
        recs.append(dict(draw=r.i, kind=r.kind, starsim=a.status, fastode=b.status, error=a.error[:80], ll_starsim=a.loglik, ll_fastode=b.loglik,
                         min_comp=a.min_comp, pop_gap=a.pop_gap, finite=a.finite, warnings=a.warnings, fastest_rate=fr, latent_exit=exit_rate,
                         prev_ratio=a.targets.get('prevalence', np.nan)/b.targets.get('prevalence', np.nan), secs_starsim=a.secs_start + a.secs_run, secs_fastode=b.secs))
    df = pd.DataFrame(recs)
    df.to_csv(here / 'stage0_prior.csv', index=False)
    both_ok = (df.starsim == 'ok') & (df.fastode == 'ok')
    gap = (df.ll_starsim - df.ll_fastode)[both_ok]
    best = max(df.ll_fastode.max(), df.ll_starsim.max())
    lines = [f'Stage 0.3: {len(df)} prior draws ({(df.kind == "uniform").sum()} uniform on the unit cube, {(df.kind == "corner").sum()} corner draws)',
             '\nStatus (Starsim / fastode_age):', pd.crosstab(df.starsim, df.fastode).to_string(),
             f'\nBoth ran: {both_ok.sum()}. Log-likelihood gap, Starsim − fastode_age: median {gap.median():+.4f}, 95th percentile of |gap| {gap.abs().quantile(0.95):.4f}, '
             f'largest {gap.abs().max():.3f}',
             f'Smallest compartment {df.min_comp.min():.2e} (draws below −1e-9: {(df.min_comp < -1e-9).sum()}); largest population gap {df.pop_gap.max():.1e}; '
             f'non-finite: {(~df.finite).sum()}; draws with warnings: {(df.warnings > 0).sum()}',
             f'Best log-likelihood among the prior draws {best:.2f}; draws within 20 of the best on either engine: '
             f'{((df.ll_fastode >= best - 20) | (df.ll_starsim >= best - 20)).sum()}']
    df['gap'] = np.where(both_ok, df.ll_starsim - df.ll_fastode, np.nan)
    df['abs_gap'] = df.gap.abs()
    df['rate_bin'] = pd.cut(df.latent_exit, [0, 5, 10, 15, 20, 30])
    lines += ['\n|Log-likelihood gap| by the recent latent exit rate (inf_cle + inf_non + inf_asy + k_latent, per year):',
              df.groupby('rate_bin', observed=True).abs_gap.describe()[['count', '50%', 'max']].round(4).to_string()]
    lines += ['\nThe 10 largest gaps:', df.sort_values('abs_gap', ascending=False).head(10)[['draw', 'kind', 'll_starsim', 'll_fastode', 'gap', 'latent_exit', 'fastest_rate', 'prev_ratio']].round(4).to_string(index=False)]
    if (df.starsim == 'error').any() or (df.fastode == 'error').any():
        lines += ['\nErrors:', df[(df.starsim == 'error') | (df.fastode == 'error')][['draw', 'kind', 'starsim', 'fastode', 'error', 'll_fastode']].to_string(index=False)]
    lines += [f'\nSeconds per whole draw (in the pool): Starsim median {df.secs_starsim.median():.2f}, fastode_age median {df.secs_fastode.median():.2f}']
    text = '\n'.join(lines)
    sc.savetext(here / 'stage0_prior.out', text)
    print(text)


def starsim_job(job):
    i, theta, sub = job
    return sc.objdict(i=i, substeps=sub, starsim=starsim_draw(theta, substeps=sub))


def substep_check(subs=(1, 2, 4)):
    """ Stage 0.4: Starsim's ODE on the prior draws with 1, 2 and 4 RK4 substeps, against fastode_age's saved runs (stage 0.3) """
    fn = here / 'stage0_substeps.obj'
    theta, kinds = prior_draws()
    if not fn.exists():
        prior_res = {r.i: r for r in sum((sc.load(f) for f in sorted((here / 'prior_parts').glob('part*.obj'))), [])}
        jobs = [(i, theta[i], sub) for sub in subs for i in range(len(theta)) if prior_res[i].fastode.status == 'ok']
        ss.compile(verbose=False)
        with mp.get_context('fork').Pool(ncpus, maxtasksperchild=20) as pool:
            out = list(pool.imap(starsim_job, jobs, chunksize=4))
        sc.save(fn, out)
    out = sc.load(fn)
    prior_res = {r.i: r for r in sum((sc.load(f) for f in sorted((here / 'prior_parts').glob('part*.obj'))), [])}
    recs = []
    for o in out:
        b = prior_res[o.i].fastode
        a = o.starsim
        recs.append(dict(draw=o.i, kind=kinds[o.i], substeps=o.substeps, status=a.status, foi_h=a.foi_h, secs=a.secs_start + a.secs_run, ll=a.loglik, ll_fastode=b.loglik,
                         prev_ratio=a.targets.get('prevalence', np.nan)/b.targets.get('prevalence', np.nan)))
    df = pd.DataFrame(recs)
    df['gap'] = df.ll - df.ll_fastode
    df['err'] = (df.prev_ratio - 1).abs()
    df.to_csv(here / 'stage0_substeps.csv', index=False)
    one = df[df.substeps == 1].set_index('draw')
    lines = [f'Stage 0.4: Starsim\'s ODE with 1, 2 and 4 RK4 substeps per 2-month step, at the {len(one)} prior draws where fastode_age runs']
    g = df.groupby('substeps')
    lines += ['\nBy substeps: |prevalence ratio − 1| and |log-likelihood gap| against fastode_age (median, 99th percentile, largest); seconds per draw (median, in a pool of 4)',
              pd.DataFrame({'err_median': g.err.median(), 'err_q99': g.err.quantile(0.99), 'err_max': g.err.max(), 'gap_median': g.gap.median(),
                            'gap_absmax': g.gap.apply(lambda x: x.abs().max()), 'over_1pct': g.err.apply(lambda x: (x > 0.01).sum()), 'secs': g.secs.median()}).to_string(float_format=lambda x: f'{x:.4g}')]
    one['foi_bin'] = pd.cut(one.foi_h, [0, 0.25, 0.5, 1, 2, 5, 100])
    lines += ['\nOne substep, by the largest force of infection × step (per susceptible): draws, |prevalence ratio − 1| (largest), best fastode_age log-likelihood',
              one.groupby('foi_bin', observed=True).agg(draws=('err', 'size'), err_max=('err', 'max'), ll_fastode_best=('ll_fastode', 'max')).to_string(float_format=lambda x: f'{x:.4g}')]
    text = '\n'.join(lines)
    sc.savetext(here / 'stage0_substeps.out', text)
    print(text)


def times(reps=5):
    """ Stage 0.5: seconds per whole draw on one core (median of reps at 3 posterior draws), and a fresh worker's start-up """
    ss.compile(verbose=False)
    rows = posterior_draws(4, seed=draw_seed + 20)[:3]
    recs = []
    for k, r in enumerate(rows):
        for rep in range(reps):
            a = starsim_draw(r['theta'])
            b = fastode_draw(r['theta'])
            recs.append(dict(draw=k, rep=rep, starsim_start=a.secs_start, starsim_run=a.secs_run, starsim=a.secs_start + a.secs_run, fastode=b.secs))
    df = pd.DataFrame(recs)
    T = sc.timer()
    code = ('import os; os.environ["NUMBA_NUM_THREADS"]="1"; import starsim as ss; import sys; sys.path.insert(0, "v4"); import tbode4; '
            'ss.compile(verbose=False)')
    starts = []
    for _ in range(3):
        t0 = time.perf_counter()
        os.system(f'cd {root} && {sys.executable} -c \'{code}\' 2>/dev/null')
        starts.append(time.perf_counter() - t0)
    med = df.groupby('draw')[['starsim_start', 'starsim_run', 'starsim', 'fastode']].median()
    text = ('Stage 0.5: seconds per whole draw on one core (median of 5 reps at each of 3 posterior draws), alone\n' + med.round(3).to_string()
            + f'\n\nOverall medians: Starsim {df.starsim.median():.2f} s (frozen start {df.starsim_start.median():.2f}, run {df.starsim_run.median():.2f}), '
            f'fastode_age {df.fastode.median():.2f} s\nA fresh process importing Starsim and tbode4 and loading the compiled kernels: '
            + ', '.join(f'{x:.1f}' for x in starts) + f' s ({T.toc(output=True):.0f} s in all)')
    sc.savetext(here / 'stage0_times.out', text)
    df.to_csv(here / 'stage0_times.csv', index=False)
    print(text)


#%% Stage 1: SMC

_pool = None
_log = [] # Every point evaluated in this process: (unit-cube point, log-likelihood, model run?, rerun?)


def score(theta):
    """ One SMC point (a pool task): the Starsim draw's log-likelihood and what to keep with it """
    r = starsim_draw(theta)
    keep = {k: float(r.targets.get(k, np.nan)) for k in cb.out_keys if k != 'error'} | {k: float(r.targets.get(k, np.nan)) for k in ['ProgressionY1', 'ProgressionRatio']}
    return float(r.loglik), dict(targets=keep, status=r.status, reruns=r.get('reruns', 0), secs=r.secs_start + r.secs_run + r.get('secs_first', 0.0), error=r.error[:200])


def smc_evaluate(Z, rng):
    """ SMC's evaluate(): log-likelihoods at unit-cube points; points outside the cube aren't run (their prior density is 0) """
    Z = np.atleast_2d(Z)
    inside = np.all((Z >= 0) & (Z <= 1), axis=1)
    ll = np.full(len(Z), -np.inf)
    kept = [None]*len(Z)
    idx = np.flatnonzero(inside)
    if len(idx):
        outs = _pool.map(score, list(cb.from_unit(Z[idx])), chunksize=1)
        for j, (l, k) in zip(idx, outs):
            ll[j], kept[j] = l, k
    for j in range(len(Z)):
        _log.append((Z[j].copy(), ll[j], bool(inside[j]), kept[j]['reruns'] if kept[j] else 0, kept[j]['status'] if kept[j] else 'outside'))
    return ll, kept


def smc_logprior(Z):
    Z = np.atleast_2d(Z)
    return np.where(np.all((Z >= 0) & (Z <= 1), axis=1), 0.0, -np.inf) # Uniform on the unit cube, mapped to the priors by exp 37's transform


def smc_prior(n, rng):
    return rng.random((n, cb.d))


def memory_guard(pool, min_free=0.30, every=5):
    """ A thread that stops the job (terminates the pool and exits) if available memory falls below min_free of the total; returns an Event that stops the thread """
    import threading
    import psutil
    stop = threading.Event()

    def watch():
        while not stop.wait(every):
            vm = psutil.virtual_memory()
            if vm.available/vm.total < min_free:
                print(f'Memory guard: available memory {vm.available/vm.total:.0%} < {min_free:.0%}; stopping', flush=True)
                pool.terminate()
                os._exit(3)

    threading.Thread(target=watch, daemon=True).start()
    return stop


def stage1(seed, samples=1000, max_runs=None, moved=0.95, max_moves=20):
    """ Starsim's SMC (exp 39's settings: max_moves=20, no max_runs) on exp 37's calibration, on Starsim's ODE; saved to stage1_seed{seed}.obj """
    global _pool
    _log.clear()
    fa.Demography(fa.cohort_grid(1/12), cohort=True)
    ss.compile(verbose=False)
    T = sc.timer()
    # A fresh worker for every draw: each Starsim draw leaves about 150 MB behind in its process (CLAUDE.md, Environment)
    with mp.get_context('fork').Pool(ncpus, maxtasksperchild=1) as pool:
        _pool = pool
        guard = memory_guard(pool)
        try:
            res = ss.fitting.smc(smc_evaluate, smc_logprior, smc_prior, samples=samples, rand_seed=seed, verbose=True, max_runs=max_runs, moved=moved, max_moves=max_moves)
        finally:
            guard.set()
    _pool = None
    res.secs = T.toc(output=True)
    res.seed, res.samples, res.ncpus, res.moved, res.max_moves = seed, samples, ncpus, moved, max_moves
    res.theta = cb.from_unit(res.z)
    res.names = list(cb.names)
    res.versions = tbode4.versions('v4')
    res.points = sc.objdict(z=np.array([x[0] for x in _log]), loglik=np.array([x[1] for x in _log]), inside=np.array([x[2] for x in _log]),
                            reruns=np.array([x[3] for x in _log]), status=np.array([x[4] for x in _log]))
    res.model_runs = int(res.points.inside.sum())
    tag = f'seed{seed}' + ('' if samples == 1000 else f'_n{samples}') + ('' if moved == 0.95 else f'_moved{moved}') + ('' if max_runs is None else '_test')
    sc.save(here / f'stage1_{tag}.obj', res)
    print(f'SMC seed {seed}, {samples} samples: β = {res.beta}, {res.runs:,} points ({res.model_runs:,} run, {res.points.reruns.sum():,} rerun with 4 substeps), '
          f'{len(res.stages)} stages, log evidence {res.log_evidence:.3f}, {res.secs/60:.1f} min on {ncpus} workers', flush=True)
    return res


#%% Stage 1: summary

def wquantile(x, w, q):
    """ Weighted quantiles of x """
    i = np.argsort(x)
    c = np.cumsum(w[i])
    c = (c - 0.5*w[i])/c[-1]
    return np.interp(q, c, x[i])


def posteriors(sfx=''):
    """ The four posteriors as (theta, weights, per-point targets dict of arrays, log-likelihood): SMC's two seeds and exp 37's two IMIS seeds """
    out = sc.objdict()
    for sd in [1, 2]:
        r = sc.load(here / f'stage1_seed{sd}{sfx}.obj')
        tg = {k: np.array([kp['targets'].get(k, np.nan) if kp else np.nan for kp in r.kept]) for k in run_targets}
        out[f'SMC {sd}'] = sc.objdict(theta=r.theta, w=np.full(len(r.theta), 1/len(r.theta)), targets=tg, ll=np.asarray(r.loglik), res=r)
    for name, label in [('real', 'IMIS 1'), ('real_seed2', 'IMIS 2')]:
        r = sc.load(e37 / f'{name}.obj')
        keep = r.weights > 0
        tg = {k: r.outs[keep, r.out_keys.index(k)] for k in run_targets}
        out[label] = sc.objdict(theta=r.theta[keep], w=r.weights[keep]/r.weights[keep].sum(), targets=tg, ll=r.ll[keep], res=r)
    return out


def target_ll(v, k):
    """ One target's log-likelihood at values v (exp 24's loglik() term by term) """
    return np.array([cb.loglik({k: x}, {k: cb.targets[k]}) if np.isfinite(x) else -np.inf for x in v])


def agreement(a, b):
    """ Exp 37's test: each parameter agrees if each seed's median lies inside the other's central 50%; also the median gap in posterior SDs """
    rows = []
    for j, nm in enumerate(cb.names):
        qa = wquantile(a.theta[:, j], a.w, [0.25, 0.5, 0.75])
        qb = wquantile(b.theta[:, j], b.w, [0.25, 0.5, 0.75])
        sd = np.sqrt(0.5*(np.cov(a.theta[:, j], aweights=a.w) + np.cov(b.theta[:, j], aweights=b.w)))
        rows.append(dict(parameter=nm, agree=bool(qb[0] <= qa[1] <= qb[2] and qa[0] <= qb[1] <= qa[2]), gap_sd=abs(qa[1] - qb[1])/sd,
                         median_a=qa[1], median_b=qb[1]))
    return pd.DataFrame(rows)


def summary1(sfx=''):
    """ Stage 1's comparison with IMIS, for the SMC seeds saved with suffix sfx ('' for stage 1, '_moved0.999' for stage 2b) """
    P = posteriors(sfx)
    best = max(float(np.max(p.ll[np.isfinite(p.ll)])) for p in P.values())
    lines = [f'Starsim\'s SMC (1,000 samples, {"moved=0.999, max_moves=50" if sfx else "exp 39\'s settings"}) on exp 37\'s calibration, on Starsim\'s cohort ODE, against exp 37\'s IMIS (fastode_age)']
    # Speed and diagnostics
    rows = []
    for sd in [1, 2]:
        r = P[f'SMC {sd}'].res
        st = pd.DataFrame(r.stages)
        rows.append(dict(seed=sd, points=r.runs, model_runs=r.model_runs, reruns=int(r.points.reruns.sum()), stages=len(st), capped_stages=int((st.moves >= r.get('max_moves', 20)).sum()),
                         median_acceptance=float(st.acceptance.median()), minutes=r.secs/60, workers=r.ncpus, log_evidence=r.log_evidence,
                         distinct=len(np.unique(r.z, axis=0))))
    lines += ['\nSpeed and diagnostics (points = everything SMC proposed, comparable with IMIS\'s 310,000 per seed; model runs = those inside the prior\'s cube):',
              pd.DataFrame(rows).to_string(index=False, float_format=lambda x: f'{x:.4g}')]
    for sd in [1, 2]:
        st = pd.DataFrame(P[f'SMC {sd}'].res.stages)
        lines += [f'\nSMC seed {sd} by stage:', st.to_string(index=False, float_format=lambda x: f'{x:.4g}')]
    # Agreement
    ag_smc, ag_imis = agreement(P['SMC 1'], P['SMC 2']), agreement(P['IMIS 1'], P['IMIS 2'])
    tab = pd.DataFrame(dict(parameter=cb.names, SMC_agree=ag_smc.agree, SMC_gap_sd=ag_smc.gap_sd, IMIS_agree=ag_imis.agree, IMIS_gap_sd=ag_imis.gap_sd))
    lines += [f'\nAgreement between seeds (each median inside the other seed\'s central 50%): SMC {ag_smc.agree.sum()} of {len(ag_smc)}, IMIS {ag_imis.agree.sum()} of {len(ag_imis)}; '
              f'gap = difference of medians in posterior SDs', tab.to_string(index=False, float_format=lambda x: f'{x:.3f}')]
    # Marginals
    mrows = []
    for nm_j, nm in enumerate(cb.names):
        rec = dict(parameter=nm)
        for lab, p in P.items():
            q = wquantile(p.theta[:, nm_j], p.w, [0.025, 0.5, 0.975])
            rec[lab] = f'{q[1]:.4g} ({q[0]:.4g}–{q[2]:.4g})'
        mrows.append(rec)
    lines += ['\nMarginals, median (95% interval):', pd.DataFrame(mrows).to_string(index=False)]
    # Fit: criterion 1
    frows = []
    for k in run_targets:
        t = cb.targets[k]
        rec = dict(target=k)
        for lab, p in P.items():
            v = p.targets[k]
            ll_k = target_ll(v, k)
            trim = p.ll >= best - bad_ll
            w_t = np.where(trim, p.w, 0.0)
            w_t = w_t/w_t.sum()
            fin = np.isfinite(v)
            rec[f'{lab} median'] = wquantile(v[fin], p.w[fin], 0.5)
            rec[f'{lab} mean ll trimmed'] = float(np.sum(w_t*np.where(np.isfinite(ll_k), ll_k, 0)))
            rec[f'{lab} mean ll as run'] = float(np.sum(p.w*np.where(np.isfinite(ll_k), ll_k, 0)))
        if t['kind'] == 'binomial':
            from scipy.stats import beta as betad
            lo, hi = betad.ppf([0.025, 0.975], t['x'] + 0.5, t['n'] - t['x'] + 0.5)
        else:
            lo, hi = t['mean']*np.exp(-1.96*t['sigma']), t['mean']*np.exp(1.96*t['sigma'])
        rec['data 95%'] = f'{lo:.4g}–{hi:.4g}'
        frows.append(rec)
    fit = pd.DataFrame(frows)
    fit.to_csv(here / f'stage1{sfx}_fit.csv', index=False)
    with pd.option_context('display.width', 400, 'display.max_columns', 40):
        lines += [f'\nFit (criterion 1): posterior predictive median per target, and posterior mean log-likelihood per target with draws more than {bad_ll} below the best '
                  f'log-likelihood found by any of the four ({best:.2f}) left out and the rest reweighted ("trimmed"), and as run',
                  fit[['target', 'data 95%'] + [f'{l} median' for l in P]].to_string(index=False, float_format=lambda x: f'{x:.4g}'),
                  '', fit[['target'] + [f'{l} mean ll trimmed' for l in P]].to_string(index=False, float_format=lambda x: f'{x:.4f}'),
                  '', fit[['target'] + [f'{l} mean ll as run' for l in P]].to_string(index=False, float_format=lambda x: f'{x:.4f}')]
    # Tail weight
    trows = []
    for lab, p in P.items():
        tail = p.ll < best - bad_ll
        wt = p.w[tail]
        trows.append(dict(posterior=lab, tail_weight=float(wt.sum()), tail_draws=int(tail.sum()), tail_ess=float(wt.sum()**2/np.sum(wt**2)) if wt.sum() > 0 else 0.0,
                          best_ll=float(np.max(p.ll)), ess=float(1/np.sum(p.w**2))))
    lines += [f'\nWeight more than {bad_ll} below the best log-likelihood, how many draws carry it (effective number), and each posterior\'s effective sample size:',
              pd.DataFrame(trows).to_string(index=False, float_format=lambda x: f'{x:.4g}')]
    # Bounds
    brows = []
    for lab, p in P.items():
        z = cb.to_unit(p.theta) if hasattr(cb, 'to_unit') else cb.cb32.to_unit(p.theta)
        near = [(nm, float(np.sum(p.w*((z[:, j] < 0.02) | (z[:, j] > 0.98))))) for j, nm in enumerate(cb.names)]
        brows.append(dict(posterior=lab, **{nm: v for nm, v in near}))
    bt = pd.DataFrame(brows).set_index('posterior').T
    lines += ['\nPosterior weight within 2% of either prior bound (on the unit cube), parameters with more than 5% in any posterior:',
              bt[(bt > 0.05).any(axis=1)].to_string(float_format=lambda x: f'{x:.3f}')]
    text = '\n'.join(lines)
    sc.savetext(here / f'stage1{sfx}_summary.out', text)
    print(text)


#%% Stage 2: larger samples

def summary2():
    """ SMC at 1,000, 2,000 and 4,000 samples: marginals against the 4,000-sample run, agreement between seeds at each size, log evidence, moves """
    runs = sc.objdict()
    for tag, fn in [('1000 s1', 'stage1_seed1'), ('1000 s2', 'stage1_seed2'), ('2000 s1', 'stage1_seed1_n2000'), ('2000 s2', 'stage1_seed2_n2000'), ('4000 s1', 'stage1_seed1_n4000'), ('1000 s1 m.999', 'stage1_seed1_moved0.999'), ('1000 s2 m.999', 'stage1_seed2_moved0.999')]:
        f = here / f'{fn}.obj'
        if f.exists():
            r = sc.load(f)
            runs[tag] = sc.objdict(theta=r.theta, w=np.full(len(r.theta), 1/len(r.theta)), res=r)
    lines = ['Stage 2: SMC with 1,000, 2,000 and 4,000 samples (seeds 1 and 2), on Starsim\'s cohort ODE']
    rows = []
    for tag, p in runs.items():
        r, st = p.res, pd.DataFrame(p.res.stages)
        rows.append(dict(run=tag, points=r.runs, model_runs=r.model_runs, stages=len(st), capped_stages=int((st.moves >= r.get('max_moves', 20)).sum()), max_moves=int(st.moves.max()),
                         median_acceptance=float(st.acceptance.median()), log_evidence=r.log_evidence, minutes=r.secs/60, distinct=len(np.unique(r.z, axis=0))))
    lines += ['\nCost and diagnostics:', pd.DataFrame(rows).to_string(index=False, float_format=lambda x: f'{x:.4g}')]
    qs = [0.025, 0.25, 0.5, 0.75, 0.975]
    if '4000 s1' in runs:
        ref = runs['4000 s1']
        sd = ref.theta.std(axis=0)
        err = {}
        for tag, p in runs.items():
            if tag == '4000 s1':
                continue
            e = np.array([[abs(wquantile(p.theta[:, j], p.w, q) - wquantile(ref.theta[:, j], ref.w, q)) for q in qs] for j in range(cb.d)])/sd[:, None]
            err[tag] = e.max(axis=1)
        et = pd.DataFrame(err, index=cb.names)
        lines += ['\nEach run against the 4,000-sample run: the largest difference over the 2.5, 25, 50, 75 and 97.5% quantiles, in the 4,000-sample run\'s posterior SDs',
                  et.to_string(float_format=lambda x: f'{x:.3f}'),
                  '\nMean and largest over parameters:', pd.DataFrame(dict(mean=et.mean(), largest=et.max())).T.to_string(float_format=lambda x: f'{x:.3f}')]
    for n, sfx in [('1000', ''), ('2000', ''), ('1000', ' m.999')]:
        a, b = runs.get(f'{n} s1{sfx}'), runs.get(f'{n} s2{sfx}')
        if a is not None and b is not None:
            ag = agreement(a, b)
            lines += [f'\nAgreement between seeds at {n} samples{sfx}: {ag.agree.sum()} of {len(ag)}; median gap {ag.gap_sd.median():.3f} SD, largest {ag.gap_sd.max():.3f} SD '
                      f'({ag.parameter[ag.gap_sd.idxmax()]})']
    mrows = []
    for j, nm in enumerate(cb.names):
        rec = dict(parameter=nm)
        for tag, p in runs.items():
            q = wquantile(p.theta[:, j], p.w, [0.025, 0.5, 0.975])
            rec[tag] = f'{q[1]:.4g} ({q[0]:.4g}–{q[2]:.4g})'
        mrows.append(rec)
    with pd.option_context('display.width', 300, 'display.max_columns', 20):
        lines += ['\nMarginals, median (95% interval):', pd.DataFrame(mrows).to_string(index=False)]
    text = '\n'.join(lines)
    sc.savetext(here / 'stage2_summary.out', text)
    print(text)


if __name__ == '__main__':
    stage = sys.argv[1] if len(sys.argv) > 1 else 'check'
    if stage == 'stage1':
        for sd in [int(x) for x in sys.argv[2:]] or [1, 2]:
            stage1(sd, samples=int(os.environ.get('EXP45_SAMPLES', 1000)), max_runs=int(os.environ['EXP45_MAX_RUNS']) if 'EXP45_MAX_RUNS' in os.environ else None,
                   moved=float(os.environ.get('EXP45_MOVED', 0.95)), max_moves=int(os.environ.get('EXP45_MAX_MOVES', 20)))
        sys.exit()
    dict(check=check, posterior=posterior, prior=prior, substeps=substep_check, times=times, summary1=summary1, summary2=summary2, summary2b=lambda: summary1('_moved0.999'), summary0=lambda: (summary_posterior(), summary_prior()))[stage]()
