"""
Exp 38: a whole calibration draw through Starsim's ODE, with aging by cohort and branch probabilities that vary in time compiled.

The draw is methods/speed/time_starsim_ode.py's (exp 34's set 1): a 100-year frozen start without treatment, its settled shares by single year of
age and sex, then 1950–2041 with treatment. It is timed (init + run, the median of TIME_REPS reps) in each setup below, and its targets are
compared with exact aging, taken as 2 × eighth-year groups − quarter-year groups aged at a rate at monthly steps (exp 37's mapping check).
fastode_age's draw is timed too, on the same parameters.

Needs the Starsim worktree with aging by cohort (see README.md). From the repo root:

    PYTHONPATH=<starsim> python experiments/38_starsim_cohort_aging/run.py
"""
import os
os.environ.setdefault('NUMBA_NUM_THREADS', '1') # Before starsim is imported
import sys
import time
import importlib.util
import numpy as np
import pandas as pd
import sciris as sc
import starsim as ss

here = sc.thispath(__file__)
root = here.parent.parent
sys.path.insert(0, str(root / 'v4'))
import tbode4 # noqa: E402
from tbode4 import fastode as fo, fastode_age as fa # noqa: E402
spec = importlib.util.spec_from_file_location('time_starsim_ode', root / 'methods/speed/time_starsim_ode.py')
tso = importlib.util.module_from_spec(spec)
spec.loader.exec_module(tso)

reps = int(os.environ.get('TIME_REPS', 3))
start, stop = tso.start, tso.stop

setups = sc.objdict( # name: (age group width, aging, step in months, RK4 substeps per step, or 0 for Starsim's choice)
    quarter_rate_monthly = (0.25, 'rate', 1, 0), # fastode_age.md's setup for Starsim (CONVENTIONS.md 10)
    year_cohort_monthly  = (1.0, 'cohort', 1, 0),
    year_cohort_quarter  = (1.0, 'cohort', 3, 0),
    year_cohort_quarter1 = (1.0, 'cohort', 3, 1), # One RK4 step per quarter
    eighth_rate_monthly  = (0.125, 'rate', 1, 0), # For exact aging only (with quarter_rate_monthly)
)
timed_setups = ['quarter_rate_monthly', 'year_cohort_monthly', 'year_cohort_quarter', 'year_cohort_quarter1']


def make(setup, init, treat, frozen, years):
    """ time_starsim_ode.make_sim() for a setup """
    tso.width, aging, months, substeps = setups[setup]
    tso.dt = ss.months(months)
    sim = tso.make_sim(init, treat, frozen, years)
    sim.pars.aging = aging
    if substeps:
        sim.pars.solver = ss.solvers.ode(substeps=substeps)
    return sim


def draw(setup, eq):
    """ One whole draw; returns the 1950–2041 sim and the seconds for the frozen start and for 1950–2041 (init + run) """
    t0 = time.perf_counter()
    sim1 = make(setup, eq, treat=False, frozen=True, years=(start, start + tso.settle_years)).run()
    t1 = time.perf_counter()
    st = tbode4.settled_start(sim1)
    t2 = time.perf_counter()
    sim2 = make(setup, st.init, treat=True, frozen=False, years=(start, stop)).run()
    t3 = time.perf_counter()
    return sim2, t1 - t0, t3 - t2


def targets(sim):
    """ The calibration's outputs from a 1950–2041 run (point values on 1 January, rates as means over calendar years) """
    out = tbode4.tx_outputs(sim)
    year = out.year
    at = lambda y: int(np.argmin(np.abs(year - y)))
    mean = lambda k, y: out[k][(year >= y - 1e-9) & (year < y + 1 - 1e-9)].mean()
    r = sim.results.tb
    lows = np.array(ss.data.age_edges(r.symptomatic.by('age').columns), dtype=float)
    by_age = lambda k: np.asarray(r[k].by('age').values, dtype=float)
    pop = sum(by_age(k) for k in tbode4.tb_states if k in r)
    act = by_age('asymptomatic') + by_age('symptomatic')
    adult = lows >= 15 - 1e-9
    i = at(2020)
    alive = np.asarray(sim.results.alive.values, dtype=float)
    return dict(prevalence_2020=out.prevalence[i], prevalence_15plus_2020=act[i, adult].sum()/pop[i, adult].sum(), notifications_2020=mean('notifications', 2020),
                mortality_2020=mean('mortality', 2020), mort_ratio=mean('mortality', 2024)/mean('mortality', 2015), prev_2040_ratio=out.prevalence[at(2040)]/out.prevalence[i],
                population_2040=alive[at(2040)]/alive[0])


def fastode_draw(eq):
    """ fastode_age's draw on the same parameters (monthly, exact aging by cohort): its seconds and its all-ages prevalence in 2020 """
    nat = {k: v for k, v in tso.nat.items() if k not in ['sym_dead', 'mu']}
    p = fo.make_pars(**nat, mu=0, **fa.schedules(tso.trend))
    h = 1/12
    t0 = time.perf_counter()
    st = fa.settle(p, h, eq, 0.0, years=tso.settle_years, start=start)
    table, flagged = fa.start_table(st)
    out = fa.run_cohort(p, h, start, stop, table=table, share_flagged=flagged)
    el = time.perf_counter() - t0
    return el, float(out.prevalence[int(np.argmin(np.abs(out.year - 2020)))])


def main():
    t0 = time.perf_counter()
    ss.compile(verbose=False)
    print(f'Kernels compiled or loaded in {time.perf_counter() - t0:.0f} s (untimed)', flush=True)
    eq = tso.untreated_equilibrium()
    rows, tg = [], {}
    for setup in setups:
        times = []
        for rep in range(reps if setup in timed_setups else 1):
            sim, a, b = draw(setup, eq)
            times.append((a, b))
        a, b = np.median(np.array(times), axis=0)
        tg[setup] = targets(sim)
        rows.append(dict(setup=setup, frozen_start=a, run_1950_2041=b, whole_draw=a + b))
        print(f'{setup}: frozen start {a:.2f} s, 1950–{stop} {b:.2f} s, whole draw {a + b:.2f} s; prevalence 2020 {1e5*tg[setup]["prevalence_2020"]:.1f} per 100,000', flush=True)
        why = ss.solvers.why_not(make(setup, eq, True, False, (start, stop)).init(), 'compiled')
        print(f'  1950–{stop} run whole and compiled: {why is None}' + ('' if why is None else f' ({why})'), flush=True)
    fast = [fastode_draw(eq) for _ in range(reps)]
    rows.append(dict(setup='fastode_age_monthly', whole_draw=float(np.median([f[0] for f in fast]))))
    print(f'fastode_age: whole draw {rows[-1]["whole_draw"]:.2f} s; prevalence 2020 {1e5*fast[0][1]:.1f} per 100,000', flush=True)

    df = pd.DataFrame(tg)
    df['exact'] = 2*df['eighth_rate_monthly'] - df['quarter_rate_monthly']
    ratio = df[timed_setups].div(df['exact'], axis=0)
    times = pd.DataFrame(rows).set_index('setup')
    times.to_csv(here / 'times.csv')
    df.to_csv(here / 'targets.csv')
    lines = [f'Exp 38: a whole draw (exp 34\'s set 1), median of {reps} rep(s), seconds (init + run), on one core (NUMBA_NUM_THREADS={os.environ["NUMBA_NUM_THREADS"]})',
             times.round(3).to_string(), '', 'Targets ÷ exact aging (2 × eighth − quarter, aged at a rate, monthly):', ratio.round(5).to_string(), '',
             f'Largest difference from exact aging: ' + ', '.join(f'{k} {np.max(np.abs(ratio[k] - 1)):.2%}' for k in timed_setups),
             f'Machine: {os.cpu_count()} cores; starsim {ss.__version__} ({sc.thispath(ss.__file__).parent}); backend {ss.options.backend}']
    sc.savetext(here / 'summary.out', '\n'.join(lines))
    print('\n' + '\n'.join(lines))
    return


if __name__ == '__main__':
    main()
