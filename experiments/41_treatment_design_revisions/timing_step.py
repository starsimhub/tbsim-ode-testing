"""
Exp 41, stage 3: timing and step.

1. Seconds per draw (settle + run, one core) for fastode_age at monthly steps with v13's course (tx_options_v12(), as sweep.full_run()), against
   exp 37's model (the same run without it), at the first n_time of stage 1's full runs.
2. At stage 2's 3 sets (arm A), each target monthly ÷ weekly. Weekly steps are Starsim's 7 days, so yearly totals are taken as the rate over
   the year's steps × 1 year (exp 37's target_values()), not their sum.

Run: v4/.venv/bin/python experiments/41_treatment_design_revisions/timing_step.py
"""
import warnings
import numpy as np
import pandas as pd
import sciris as sc
import tbode4
from tbode4 import fastode_age as fa

here = sc.thispath(__file__)
ag = None # agents.py, loaded in main (it loads exp 32's calib.py)
n_time = 10
mo, wk = 1/12, 7/365
start, stop = 1950, 2041


def target_values(out, over_detection):
    """ Exp 37's run-based targets (as exp 37's agents.target_values()): 15+ prevalence, point values at the step nearest 1 January, yearly totals as rates × 1 year """
    year = out.year
    at = lambda y: int(np.argmin(np.abs(year - y)))
    dt = year[1] - year[0]
    def total(k, y):
        inside = (year >= y - 1e-9) & (year < y + 1 - 1e-9)
        return out[k][inside].sum()/(inside.sum()*dt)
    prev15 = lambda y: out['prev_15+'][at(y)]
    inc = {y: total('first', y) for y in [2015, 2020, 2024]}
    deaths = {y: total('deaths', y) for y in [2015, 2024]}
    notif = (1 + over_detection)*total('tx_start', 2019)
    return dict(prevalence=prev15(2020), prop_asymptomatic=out['prop_asymptomatic_15+'][at(2020)], prev_to_inc=prev15(2020)/inc[2020],
                mort_to_inc=deaths[2024]/inc[2024], prev_to_notif=prev15(2020)/notif, inc_ratio=inc[2024]/inc[2015], mort_ratio=deaths[2024]/deaths[2015],
                prev_2040_ratio=prev15(2040)/prev15(2020), notifications_2019=notif)


def timing():
    sw = ag.load_module('sweep41', here / 'sweep.py')
    post = sc.load(sw.exp40 / 'sweep_posterior.obj')
    runs = pd.read_csv(here / 'sweep_runs.csv').head(n_time)
    solves = pd.read_csv(here / 'sweep_solves.csv').set_index('draw')
    rows = []
    for _, r in runs.iterrows():
        row = solves.loc[int(r.draw)]
        nat, trend = sw.cb37.to_pars(post.theta[int(row.post)])
        for model in ['exp37', 'v13']:
            T = sc.timer()
            init, flagged = sw.cb32.untreated_equilibrium(nat)
            p = sw.cb32.model_pars(nat, trend)
            tx = None
            if model == 'v13':
                p['rr_reinfection_treat'] = p['rr_reinfection_treat'] + row.omega*(1 - p['rr_reinfection_treat'])
                hk = [row[f'h_{y}'] for y in sw.knots]; mk = [row[f'mu_f_{y}'] for y in sw.knots]
                tx = fa.tx_options_v12(sw.h, c=row.c, sigma=row.sigma, kappa=row.kappa, half_life=row.half_life/12, mu0=row.mu0,
                                       mu_f=lambda y, mk=mk: float(np.interp(y, sw.knots, mk)), ltfu=lambda y, hk=hk: float(np.interp(y, sw.knots, hk)), ltfu_cure=sw.q)
            t0 = T.toc(output=True)
            st = fa.settle(p, sw.h, init, flagged, years=sw.cb32.settle_years, start=sw.cb32.start)
            table, fl = fa.start_table(st)
            t1 = T.toc(output=True)
            with warnings.catch_warnings():
                warnings.simplefilter('ignore')
                fa.run_cohort(p, sw.h, sw.cb32.start, sw.cb32.stop, table=table, share_flagged=fl, tx=tx)
            t2 = T.toc(output=True)
            rows.append(dict(draw=int(r.draw), model=model, settle=t1 - t0, run=t2 - t1, total=t2))
            print(f'  draw {int(r.draw)} {model}: settle {t1 - t0:.2f} s, run {t2 - t1:.2f} s', flush=True)
    return pd.DataFrame(rows)


def step_effect():
    sets = sc.load(ag.fn.sets)
    rows = []
    for s in sets:
        p = ag.fa_pars(s)
        res = {}
        for name, h in [('monthly', mo), ('weekly', wk)]:
            tx = fa.tx_options_v12(h, c=s.c, sigma=s.sigma, kappa=s.kappa, half_life=s.half_life, mu0=s.mu0, mu_f=ag.interp(s.mu_f), ltfu=ag.interp(s.h),
                                   ltfu_cure=s.q, phase_dur=ag.phase_dur)
            T = sc.timer()
            with warnings.catch_warnings():
                warnings.simplefilter('ignore')
                out = fa.run_cohort(p, h, start, stop, table=s.table, share_flagged=s.share_flagged, tx=tx)
            res[name] = {**target_values(out, s.trend.over_detection), **fa.tx_targets_v13(out)}
            print(f'  set {s.set} {name}: {T.toc(output=True):.1f} s', flush=True)
        for k in res['weekly']:
            rows.append(dict(set=s.set, target=k, monthly=res['monthly'][k], weekly=res['weekly'][k], ratio=res['monthly'][k]/res['weekly'][k]))
    return pd.DataFrame(rows)


if __name__ == '__main__':
    import importlib.util, sys
    spec = importlib.util.spec_from_file_location('agents41', here / 'agents.py')
    ag = importlib.util.module_from_spec(spec)
    sys.modules['agents41'] = ag
    spec.loader.exec_module(ag)
    T = sc.timer()
    tbode4.save_versions(here, 'v4')
    print('1. Timing, one core:', flush=True)
    tm = timing()
    tm.to_csv(here / 'timing_step_timing.csv', index=False)
    print('2. Step effect, arm A:', flush=True)
    se = step_effect()
    se.to_csv(here / 'timing_step_targets.csv', index=False)
    g = tm.groupby('model')[['settle', 'run', 'total']].median()
    lines = [f'1. Seconds per draw (median over {tm.draw.nunique()} draws, one core; settle = 100-year frozen start, run = 1950–2050 at monthly steps):',
             g.round(2).to_string(), f'   v13 ÷ exp 37, total: {g.loc["v13", "total"]/g.loc["exp37", "total"]:.2f}', '',
             "2. Monthly ÷ weekly fastode_age at stage 2's 3 sets (arm A); % difference by set, and the largest |difference|:"]
    wide = se.pivot(index='target', columns='set', values='ratio')
    wide = 100*(wide - 1)
    wide['max_abs'] = wide.abs().max(axis=1)
    lines += [wide.round(3).to_string(), '', f'{T.toc(output=True):.0f} s']
    sc.savetext(here / 'timing_step.out', '\n'.join(lines))
    print('\n'.join(lines))
