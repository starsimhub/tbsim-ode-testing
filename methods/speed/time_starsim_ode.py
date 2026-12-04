"""
Times Starsim's ODE on one calibration draw with ages and India's demography: the two runs that fastode_age.md compares with fastode_age.

1. The starting state: 100 years with 1950's demography held fixed and no treatment, from the untreated equilibrium without ages, until TB's
   shares by age and sex settle. Its shares at the end, by single year of age and sex, are the next run's starting table (as exp 30 made it).
2. 1950–2041 from that table, with treatment, falling sym_dead and WPP's demography over time (as exp 34's ODE runs).

Both at monthly steps, with quarter-year age groups by sex (CONVENTIONS.md 10), at the current pins and Starsim's own demography defaults
(exp 33). The parameter set is set 1 of exp 34 (a draw from exp 32's calibrated posterior), with exp 27's treatment (efficacy and p_relapse).
The model is tbode4.TBTreat, so run it inside this repo, in the v4 environment, from the repo root:

    v4/.venv/bin/python methods/speed/time_starsim_ode.py

Starsim compiles its kernels once per install (a few minutes); the script does that first, untimed. It uses one numba thread (as every run here),
which is about 2× faster per run than numba's default of every core (exp 23). Set TIME_REPS for more than one timed rep of each run.
"""
import os
os.environ.setdefault('NUMBA_NUM_THREADS', '1') # Before starsim is imported
import sys
import time
import numpy as np
import sciris as sc
import starsim as ss

root = sc.thispath(__file__).parent.parent
sys.path.insert(0, str(root / 'v4'))
import tbode4 # noqa: E402
from tbode4 import fastode as fo # noqa: E402

reps = int(os.environ.get('TIME_REPS', 1))
start, stop = 1950, 2041
settle_years = 100 # fastode_age's frozen start (exp 31: within 0.002% of 200 years on the targets)
dt = ss.months(1)
width = 0.25 # Quarter-year age groups
ss.solvers.Engine.group_bytes = 4e9 # Keep results by age group at every step, as exps 30 and 34 did (the starting table reads them at the end)

# Exp 34's set 1: TB natural history (per year) and the trends over time
nat = dict(beta=15.810260027646432, trans_asymp=0.7937588951562592, rr_reinfection_cleared=0.3786963860725696, rr_reinfection_rec=0.3786963860725696,
           rr_reinfection_treat=0.3786963860725696, rr_reinfection_inf=0.3786963860725696, inf_cle=1.096360650781019, inf_non=0.28835656080532845,
           inf_asy=0.29221029563085277, k_latent=4.386486579912555, inf_non_remote=0.018294823643255624, inf_asy_remote=0.018539324405797444,
           non_rec=0.19836132749607227, non_asy=0.21864632061828498, asy_non=1.4317678244499885, asy_sym=0.8828914335637069, sym_asy=0.7449974360759625,
           sym_dead=0.4281782226888061, mu=0.014285714285714285)
trend = sc.objdict(sym_dead_1995=0.4281782226888061, sym_dead_2024=0.2594218426069118, tx_covg_2010=0.5205280260110898, tx_covg_2024=0.5563580999901585,
                   efficacy_1995=0.6608069508714522, efficacy_2024=0.7039086032143753, p_relapse=0.06678454615736101)
wpp = tbode4.WPP()


def untreated_equilibrium():
    """ The equilibrium without ages or treatment (tbode4.fastode), as shares by state: the frozen run's starting point (exp 27's) """
    p = fo.make_pars(**nat)
    d = dict(zip(fo.names(p), fo.equilibrium(p)))
    init = {k: d[k] for k in fo.state_names if k not in ['non0', 'non1']}
    init['non_infectious'] = d['non0'] + d['non1']
    return {k: v for k, v in init.items() if v > 0}


def tb_model(init, treat):
    """ TBTreat with mu = 0 (WPP's deaths instead). Without treatment, sym_dead is held at its 1995 value """
    tb_nat = {k: v for k, v in nat.items() if k not in ['sym_dead', 'mu']}
    if not treat:
        return tbode4.TBTreat(init=init, course='fixed', sym_dead=trend.sym_dead_1995, mu=0, **tb_nat)
    tx = tbode4.lai_tpt_treatment(row=dict(tx_covg_2010=trend.tx_covg_2010, tx_covg_2024=trend.tx_covg_2024, efficacy_1995=trend.efficacy_1995,
                                           efficacy_2024=trend.efficacy_2024, p_relapse=trend.p_relapse), step=dt.years, end=stop)
    sym_dead = ss.peryear(ss.timeseries({1995.0: trend.sym_dead_1995, 2024.0: trend.sym_dead_2024}, interpolation='linear'))
    return tbode4.TBTreat(init=init, course='fixed', tx_rate=tx.tx_rate, tx_success=tx.tx_success, tx_p_relapse=trend.p_relapse, dur_relapse_tx=1.5,
                          sym_dead=sym_dead, mu=0, **tb_nat)


def make_sim(init, treat, frozen, years):
    """ Starsim's ODE for India from 1950's population (a population of 1), births and deaths from WPP (held at 1950's if frozen) """
    sim = ss.Sim(tb_model(init, treat), demographics=tbode4.ode_demographics(wpp, frozen=frozen), people=ss.population('India', year=start),
                 total_pop=1.0, start=years[0], stop=years[1], dt=dt, solver='ode', verbose=0)
    sim.stratify(age=tbode4.age_edges(width), sex=tbode4.sexes)
    return sim


def timed(sim):
    """ Run a sim; returns it and the seconds taken by init() and run() """
    t0 = time.perf_counter()
    sim.init()
    t1 = time.perf_counter()
    sim.run()
    return sim, t1 - t0, time.perf_counter() - t1


def main():
    t0 = time.perf_counter()
    ss.compile(verbose=False)
    print(f'Kernels compiled or loaded in {time.perf_counter() - t0:.0f} s (untimed below)')
    eq = untreated_equilibrium()
    rows = []
    for rep in range(reps):
        sim1, i1, r1 = timed(make_sim(eq, treat=False, frozen=True, years=(start, start + settle_years)))
        st = tbode4.settled_start(sim1) # Shares at the end by single year of age and sex: the starting table
        sim2, i2, r2 = timed(make_sim(st.init, treat=True, frozen=False, years=(start, stop)))
        rows.append((i1, r1, i2, r2))
        print(f'Rep {rep}: starting state {i1 + r1:.1f} s (init {i1:.1f} s), 1950–{stop} {i2 + r2:.1f} s (init {i2:.1f} s), whole draw {i1 + r1 + i2 + r2:.1f} s')
    m = np.median(np.array(rows), axis=0)
    drift = max(st.drift.values())
    prev = sim2.results.tb
    p2020 = float(np.interp(2020, np.asarray(sim2.t.yearvec, dtype=float), (np.asarray(prev.asymptomatic.values) + np.asarray(prev.symptomatic.values))
                            / np.asarray(sim2.results.alive.values)))
    print(f'\nMedian over {reps} rep(s), seconds (init + run):')
    print(f'  Starting state, {settle_years} years frozen: {m[0] + m[1]:.1f}')
    print(f'  1950–{stop}:                     {m[2] + m[3]:.1f}')
    print(f'  Whole draw:                    {m.sum():.1f}')
    print(f'Checks: largest change in a group\'s share over the frozen run\'s last 20 years {drift:.1e}; all-ages prevalence 2020 {1e5*p2020:.0f} per 100,000')
    print(f'Machine: {os.cpu_count()} cores, NUMBA_NUM_THREADS={os.environ["NUMBA_NUM_THREADS"]}; starsim {ss.__version__}')
    return


if __name__ == '__main__':
    main()
