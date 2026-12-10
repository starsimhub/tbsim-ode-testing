"""
Exp 41, stage 2: agents (TBTreatV12) against fastode_age with v13's course, both at weekly steps, with India's demography from 1950 and each
set's settled start by single year of age and sex (exp 34 and 35's setup).

Sets: 3 of stage 1's usable draws meeting all three treatment targets, at the 10th, 50th and 90th percentiles of eta (hidden failure), each with
its exp 37 posterior draw (natural history, coverage, sym_dead) and its treatment parameters (c, sigma, kappa, half-life, mu0, mu_f and h at the
knots, omega). Arms:

- A: the model as specified;
- B, a stress test: sigma 0.5 and kappa 0.98 (most fail-track completers hidden failures) and h × 3, so restarts, hidden failures and cures after
  loss to follow-up are frequent;
- C, other starting states: as A, with treatment also from asymptomatic and non-infectious TB (each a tenth of symptomatic TB's rate), recent
  latent infection (0.01 per year) and susceptible (0.001 per year), from 1995. Placeholder rates to check the return paths.

Parts:

    v4/.venv/bin/python experiments/41_treatment_design_revisions/agents.py sets     # laptop: the sets, and fastode_age at weekly steps per set and arm
    v4/.venv/bin/python experiments/41_treatment_design_revisions/agents.py agents   # zebra: 20 reps per set and arm (EXP41_NCPUS workers)
    v4/.venv/bin/python experiments/41_treatment_design_revisions/agents.py summary  # tables, from the saved runs

EXP41_QUICK=1: a small test of every part (1 set, 10,000 agents, 2 reps), written to quick/.
"""
import os
for _k in ['NUMBA_NUM_THREADS', 'OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS']:
    os.environ.setdefault(_k, '1')
import sys
import importlib.util
import multiprocessing as mp
import warnings
import numpy as np
import pandas as pd
import sciris as sc
import starsim as ss
from scipy import stats
import tbode4
from tbode4 import fastode_age as fa

here = sc.thispath(__file__)
root = here.parents[1]
quick = os.environ.get('EXP41_QUICK') == '1'
ncpus = int(os.environ.get('EXP41_NCPUS', tbode4.ncpus))
outdir = sc.path(os.environ['EXP41_OUTDIR']) if os.environ.get('EXP41_OUTDIR') else here / 'quick' if quick else here # EXP41_OUTDIR: e.g. exp 42's rerun at new pins
parts = outdir / 'agent_runs'
fn = sc.objdict(sets=outdir / 'agent_sets.obj', ode=outdir / 'agent_ode.obj')
start, stop = 1950, 2041
wk = 7/365 # Starsim's weekly step (years)
n_agents, reps = (10_000, 2) if quick else (100_000, int(os.environ.get('EXP41_REPS', 20)))
rep0 = int(os.environ.get('EXP41_REP0', 0)) # EXP41_REP0 / EXP41_REPS: extra reps with new seeds (exp 42)
tx_dur, phase_dur = 0.5, 1/6
knots = [1999, 2003, 2014, 2023]
table_lows = np.arange(101, dtype=float)
tol = 1e-3
arms = os.environ.get('EXP41_ARMS', 'A,B,C').split(',') # EXP41_ARMS / EXP41_SETS: a subset of the agent runs (exp 42)
run_sets = [int(x) for x in os.environ['EXP41_SETS'].split(',')] if os.environ.get('EXP41_SETS') else None
stress = dict(sigma=0.5, kappa=0.98, h_scale=3.0) # Arm B
other_share, latent_rate, susc_rate = 0.1, 0.01, 0.001 # Arm C, from 1995
windows = sc.objdict(pre=(1950, 1995), early=(1995, 2010), late=(2010, 2025), const=(2025, 2041))
tgt = dict(recorded_failure=stats.beta(11, 2034), relapse_12=stats.beta(6, 78), eta=stats.beta(2.5, 60))
ci = lambda dist: dist.ppf([0.025, 0.975])
widths_wk = tbode4.phase_lengths(tx_dur, phase_dur, wk) # Phases of whole weekly steps, in both solvers
tbode4.use_drawn_start()
ss.solvers.Engine.group_bytes = 3e10 # Results by group at every step (by age, sex and previous treatment), as exp 35


def load_module(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    sys.modules[name] = mod
    spec.loader.exec_module(mod)
    return mod


#%% The sets, and fastode_age

def make_sets():
    """ 3 usable stage 1 draws meeting all three treatment targets, at eta's 10th, 50th and 90th percentiles, with their settled starts """
    sw = load_module('sweep41', here / 'sweep.py')
    df = pd.read_csv(here / 'sweep_solves.csv')
    u = df[df.usable]
    fits = u[np.logical_and.reduce([u[k].between(*ci(d)) for k, d in tgt.items()])].sort_values('eta').reset_index(drop=True)
    qs = [0.5] if quick else [0.1, 0.5, 0.9]
    pick = fits.iloc[[int(round(q*(len(fits) - 1))) for q in qs]]
    post = sc.load(sw.exp40 / 'sweep_posterior.obj')
    sets = []
    for k, (_, r) in enumerate(pick.iterrows()):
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
                       mu_f={y: float(r[f'mu_f_{y}']) for y in knots}, h={y: float(r[f'h_{y}']) for y in knots}, q=list(sw.q), eta=float(r.eta),
                       recorded_failure=float(r.recorded_failure), relapse_12=float(r.relapse_12))
        sets.append(s)
        print(f'Set {k}: draw {s.draw} (posterior {s.post}); alpha {s.alpha:.3f}, sigma {s.sigma:.3f}, kappa {s.kappa:.3f}, half-life {12*s.half_life:.1f} months, '
              f'u {r.u:.2f}, omega {r.omega:.2f}; eta {s.eta:.4f}, recorded failure {s.recorded_failure:.4f}, relapse by 12 months {s.relapse_12:.3f}', flush=True)
    return sets


def arm_pars(s, arm):
    """ The course's parameters in an arm """
    a = sc.objdict(c=s.c, sigma=s.sigma, kappa=s.kappa, h=dict(s.h))
    if arm == 'B':
        a.update(sigma=stress['sigma'], kappa=stress['kappa'], h={y: stress['h_scale']*v for y, v in s.h.items()})
    return a


def interp(kn):
    x = np.array(sorted(kn), dtype=float)
    v = np.array([kn[k] for k in sorted(kn)], dtype=float)
    return lambda t: float(np.interp(t, x, v))


def fa_pars(s):
    cb32 = load_module('calib32', root / 'experiments' / '32_demography_calibration' / 'calib.py')
    p = cb32.model_pars(s.nat, s.trend)
    p['rr_reinfection_treat'] = s.rr_treat
    return p


def run_fa(s, arm):
    """ fastode_age at weekly steps (weekly age groups), with the arm's course """
    p = fa_pars(s)
    a = arm_pars(s, arm)
    tx_from = None
    if arm == 'C':
        rate = p['tx_rate']
        other = lambda y: other_share*rate(y)
        tx_from = {'symptomatic': None, 'asymptomatic': other, 'non_infectious': other, 'infection': lambda y: latent_rate if y >= 1995 else 0.0,
                   'susceptible': lambda y: susc_rate if y >= 1995 else 0.0}
    tx = fa.tx_options_v12(wk, c=a.c, sigma=a.sigma, kappa=a.kappa, half_life=s.half_life, mu0=s.mu0, mu_f=interp(s.mu_f), ltfu=interp(a.h), ltfu_cure=s.q,
                           tx_from=tx_from, phase_dur=phase_dur)
    T = sc.timer()
    with warnings.catch_warnings():
        warnings.simplefilter('ignore')
        out = fa.run_cohort(p, wk, start, stop, table=s.table, share_flagged=s.share_flagged, tx=tx)
    per = lambda k: np.asarray(out[k], dtype=float)/wk # Per-step counters (per person) as rates per person per year
    df = pd.DataFrame(dict(year=out.year, prevalence=out.prevalence, prev_15=out['prev_15+'], notifications=out.notifications, notifications_pt=per('tx_start_pt'),
                           mortality=out.mortality, mortality_tx=out.mortality_tx, ltfu=out.ltfu, ltfu_cured=out.ltfu_cured, relapse=out.relapse,
                           relapse_enter=per('relapse_enter'), hidden_failure=per('tx_fail_hidden'), recorded_failure=per('tx_fail_rec'),
                           cure_complete=per('cure_complete'), incidence=out.incidence, prev_pt=out.prev_pt))
    return sc.objdict(set=s.set, arm=arm, steps=df, secs=T.toc(output=True))


#%% Agents

def annual_asfr(wpp):
    years = np.arange(1950, 2101)
    return pd.DataFrame([dict(Time=y, AgeGrp=a, ASFR=1000*v) for y in years for a, v in zip(wpp.fert_ages, wpp.asfr_at(y))])


class Adults(ss.Analyzer):
    """ Agents alive and with active TB at 15+ (ages + tol), leaving out those dying in the step (exp 34's AgeCounts, one group) """
    def init_post(self):
        super().init_post()
        self.alive = np.zeros(self.sim.t.npts)
        self.active = np.zeros(self.sim.t.npts)
        self._count(0)
        return

    def _count(self, i):
        ppl, tb = self.sim.people, self.sim.diseases.tb
        if i >= len(self.alive):
            return
        def living(u):
            u = np.asarray(u).astype(int)
            return u[~((ppl.ti_dead.raw[u] <= self.ti) | (ppl.ti_removed.raw[u] <= self.ti))] if i > 0 else u
        adult = lambda u: int((np.asarray(ppl.age.raw[u], dtype=float) + tol >= 15).sum())
        self.alive[i] = adult(living(ppl.auids))
        self.active[i] = adult(living(tb.asymptomatic.uids)) + adult(living(tb.symptomatic.uids))
        return

    def step(self):
        self._count(self.ti + 1)
        return


def make_sim(s, arm, seed):
    wpp = tbode4.WPP()
    a = arm_pars(s, arm)
    t = s.trend
    tx = tbode4.lai_tpt_treatment(row=dict(tx_covg_2010=t.tx_covg_2010, tx_covg_2024=t.tx_covg_2024, efficacy_1995=t.efficacy_1995,
                                           efficacy_2024=t.efficacy_2024, p_relapse=t.p_relapse), step=wk, end=stop)
    sym_dead = ss.peryear(ss.timeseries({1995.0: t.sym_dead_1995, 2024.0: t.sym_dead_2024}, interpolation='linear'))
    tx_from = None
    if arm == 'C':
        times = np.round(np.arange(1995, stop + wk/2, wk), 6)
        other = ss.timeseries({float(y): ss.peryear(other_share*float(tbode4.theta_from_coverage(tx.coverage(y)))) for y in times}, interpolation='linear')
        tx_from = {'symptomatic': tx.tx_rate, 'asymptomatic': other, 'non_infectious': other, 'infection': {1994.99: 0.0, 1995.0: latent_rate},
                   'susceptible': {1994.99: 0.0, 1995.0: susc_rate}}
    nat = {k: v for k, v in s.nat.items() if k not in ['sym_dead', 'mu']}
    nat['rr_reinfection_treat'] = s.rr_treat
    tb = tbode4.TBTreatV12(init=tbode4.init_table(s.table, table_lows), tx_rate=tx.tx_rate, tx_from=tx_from, c=a.c, sigma=a.sigma, kappa=a.kappa,
                           half_life=s.half_life, mu0=s.mu0, mu_f=dict(s.mu_f), ltfu=dict(a.h), ltfu_cure=s.q, tx_phase_dur=widths_wk, sym_dead=sym_dead, mu=0, **nat)
    demog = [ss.Pregnancy(fertility_rate=annual_asfr(wpp), rate_per=1000, min_age=10, max_age=55, name='pregnancy'), tbode4.death_rate(wpp)]
    sim = ss.Sim(tb, demographics=demog, people=ss.population('India', year=start, n_agents=n_agents), total_pop=n_agents, start=start, stop=stop,
                 dt=ss.weeks(1), solver='abm', rand_seed=seed, verbose=0,
                 analyzers=[tbode4.Incidence(share_flagged=s.share_flagged), tbode4.TxChecks(), Adults()])
    sim.stratify(age=tbode4.age_edges(1.0), sex=tbode4.sexes) # The start table's groups: agents' starting shares by group need them (CLAUDE.md, exp 30)
    return sim


def never_in_treated_states(sim):
    """ The largest number of never-treated people in a state only treatment leads to (should be 0) """
    r, tb = sim.results.tb, sim.diseases.tb
    never = list(tb.strats.tx_history.labels).index('never')
    names = ['treated'] + list(tb.tx_info.relapsing) + list(tb.tx_info.states)
    return float(max(np.max(np.asarray(r[k].by('tx_history').values, dtype=float)[:, never]) for k in names if k in r))


def run_agents(job):
    i, arm, rep = job
    part = parts / f'set{i}_{arm}_rep{rep:02d}.obj'
    if part.exists():
        return str(part)
    T = sc.timer()
    s = next(x for x in sc.load(fn.sets) if x.set == i)
    seed = 10_000*(i + 1) + 1_000*arms.index(arm) + rep
    sim = make_sim(s, arm, seed)
    with warnings.catch_warnings():
        warnings.simplefilter('ignore')
        sim.run()
    tb, I = sim.diseases.tb, sim.diseases.tb.tx_info
    o = tbode4.tx_outputs(sim, sim.analyzers.incidence)
    r = sim.results.tb
    alive = np.asarray(sim.results.alive.values, dtype=float)
    two_track_cures = [k for k in I.tx_cure if k.endswith('_symptomatic') or k.endswith('_asymptomatic')]
    cure2 = sum(np.asarray(r[k].values, dtype=float) for k in two_track_cures)/alive/wk
    ad = sim.analyzers.adults
    df = pd.DataFrame(dict(year=o.year, prevalence=o.prevalence, prev_15=ad.active/ad.alive, notifications=o.notifications, notifications_pt=o.notifications_pt,
                           mortality=o.mortality, mortality_tx=o.mortality_tx, ltfu=o.ltfu, ltfu_cured=o.ltfu_cured, relapse=o.relapse, relapse_enter=o.relapse_enter,
                           hidden_failure=o.hidden_failure, recorded_failure=o.recorded_failure, cure_complete=cure2, incidence=o.incidence, prev_pt=o.share_prev_pt))
    checks = dict(sim.analyzers.txchecks.c)
    checks['never_in_treated_states'] = never_in_treated_states(sim)
    restart_origins = sorted({k.split('.')[0].replace('tx_done_fail_', '') for k in I.restart})
    checks['restart_other_origins'] = int(any(o_ not in ['symptomatic', 'asymptomatic'] for o_ in restart_origins))
    res = sc.objdict(set=i, arm=arm, rep=rep, seed=seed, steps=df, checks=checks, secs=T.toc(output=True))
    sc.save(part, res)
    return str(part)


#%% Summary

def windowed(df, w):
    """ Means of rates and shares over a window's steps; eta and the previously treated share of notifications as ratios of totals """
    lo, hi = windows[w]
    x = df[(df.year >= lo - 1e-9) & (df.year < hi - 1e-9)]
    m = x.mean(numeric_only=True)
    out = dict(prevalence=m.prevalence, prev_15=m.prev_15, prev_pt=m.prev_pt)
    for k in ['notifications', 'notifications_pt', 'mortality', 'mortality_tx', 'ltfu', 'ltfu_cured', 'relapse', 'relapse_enter', 'hidden_failure',
              'recorded_failure', 'cure_complete', 'incidence']:
        out[f'{k}_per_case'] = m[k]/m.prevalence # Per prevalent case
    den = x.cure_complete.sum() + x.relapse_enter.sum() + x.hidden_failure.sum()
    out['eta'] = x.hidden_failure.sum()/den if den > 0 else np.nan
    out['share_notif_pt'] = x.notifications_pt.sum()/x.notifications.sum() if x.notifications.sum() > 0 else np.nan
    return out


def summary():
    ode = sc.load(fn.ode)
    runs = [sc.load(f) for f in sorted(parts.glob('*.obj'))]
    rows = []
    for (i, arm), od in ode.items():
        rs = [r for r in runs if r.set == i and r.arm == arm]
        if not rs:
            continue
        for w in windows:
            ref = windowed(od.steps, w)
            vals = pd.DataFrame([windowed(r.steps, w) for r in rs])
            for k, v in ref.items():
                ratio = vals[k]/v if v and np.isfinite(v) and v != 0 else vals[k]*np.nan
                rows.append(dict(set=i, arm=arm, window=w, output=k, ode=v, agents=vals[k].mean(), ratio=ratio.mean(), se=ratio.std(ddof=1)/np.sqrt(len(ratio)), reps=len(rs)))
    df = pd.DataFrame(rows)
    df.to_csv(outdir / 'agents_by_set.csv', index=False)
    checks = pd.DataFrame([dict(set=r.set, arm=r.arm, rep=r.rep, **r.checks) for r in runs])
    checks.to_csv(outdir / 'agents_checks.csv', index=False)
    lines = []
    say = lambda *x: lines.append(' '.join(str(v) for v in x))
    say(f'Agents (weekly, {n_agents:,} at the start, {reps} reps) ÷ fastode_age (weekly), by set, arm and window: mean ± SE over reps (1.00 = match)')
    keys = ['prevalence', 'prev_15', 'notifications_per_case', 'mortality_per_case', 'mortality_tx_per_case', 'ltfu_per_case', 'ltfu_cured_per_case', 'relapse_per_case',
            'relapse_enter_per_case', 'hidden_failure_per_case', 'recorded_failure_per_case', 'cure_complete_per_case', 'notifications_pt_per_case', 'incidence_per_case',
            'eta', 'share_notif_pt', 'prev_pt']
    for arm in arms:
        say(f'\nArm {arm}')
        for k in keys:
            cells = []
            for w in ['early', 'late', 'const']:
                x = df[(df.arm == arm) & (df.window == w) & (df.output == k)]
                cells.append(' '.join(f'{v:.3f}±{e:.3f}' for v, e in zip(x.ratio, x.se)))
            say(f'  {k:26s} ' + ' | '.join(cells))
    say('\nPooled over sets, arms and windows from 1995 (rep-weighted mean of set-level ratios): ' + ', '.join(
        f'{k} {df[(df.window != "pre") & (df.output == k)].ratio.mean():.4f}' for k in keys))
    say('\nPitfall checks, summed over all runs (each should be 0 unless noted; TxChecks\' relapse_not_from_success is left out: it is for TBTreat, where relapse follows cure, not the fail track):')
    for k in ['start_while_on_tx', 'start_not_symptomatic', 'tb_death_from_success', 'notb_cured', 'tb_death_notb', 'tb_death_latent',
              'latent_to_relapsing', 'left_elsewhere', 'never_in_treated_states', 'restart_other_origins']:
        if k in checks:
            say(f'  {k:26s} {checks[k].sum():.0f}' + (f' (of {checks.left_to_origin.sum():.0f} leaving to their starting state)' if k == 'left_elsewhere' else ''))
    say(f'\nRun time per agent run: median {np.median([r.secs for r in runs]):.0f} s')
    text = '\n'.join(lines)
    print(text)
    sc.savetext(outdir / 'agents_summary.out', text)
    return df


if __name__ == '__main__':
    what = sys.argv[1] if len(sys.argv) > 1 else 'summary'
    outdir.mkdir(exist_ok=True)
    T = sc.timer()
    if what == 'sets':
        tbode4.save_versions(outdir, 'v4')
        sets = make_sets()
        sc.save(fn.sets, sets)
        jobs = [(s, arm) for s in sets for arm in arms]
        with mp.get_context('fork').Pool(min(ncpus, len(jobs))) as pool:
            res = pool.starmap(run_fa, jobs)
        sc.save(fn.ode, {(r.set, r.arm): r for r in res})
        print(f'fastode_age weekly: {np.median([r.secs for r in res]):.0f} s per run; sets done in {T.toc(output=True):.0f} s', flush=True)
    elif what == 'agents':
        parts.mkdir(exist_ok=True)
        sets = sc.load(fn.sets)
        jobs = [(s.set, arm, rep) for s in sets if run_sets is None or s.set in run_sets for arm in arms for rep in range(rep0, rep0 + reps)]
        tbode4.WPP() # Warm the data before forking
        with mp.get_context('fork').Pool(min(ncpus, len(jobs))) as pool:
            for k, p in enumerate(pool.imap_unordered(run_agents, jobs)):
                print(f'{k + 1}/{len(jobs)} {p} ({T.toc(output=True):.0f} s)', flush=True)
    elif what == 'summary':
        summary()
