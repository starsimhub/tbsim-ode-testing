"""
Experiment 42: moving the v4 pins to Starsim 4.0.0rc7 (784457c8) and tbsim 1fa92cf. See README.md. Run from the repo root.

Stage 1 (the bump):

    PYTHONPATH=v4 experiments/42_starsim_rc7_pins/.venv/bin/python experiments/42_starsim_rc7_pins/run.py tests     # v4/tests/ at the new pins

Stage 2 (the same ODE at both pins):

    PYTHONPATH=v4 v4/.venv/bin/python experiments/42_starsim_rc7_pins/run.py pins_ode                             # current pins
    PYTHONPATH=v4 experiments/42_starsim_rc7_pins/.venv/bin/python experiments/42_starsim_rc7_pins/run.py pins_ode  # new pins
    PYTHONPATH=v4 experiments/42_starsim_rc7_pins/.venv/bin/python experiments/42_starsim_rc7_pins/run.py pins_compare

Two models, each run in both environments with every step's results kept: exp 33's comparison run (exp 30's v4 ODE with exp 35's TBTreat), and
TBTreatV12 (v13's course, with previous treatment) at exp 41's stage 2 set 1, arm A. Both at monthly steps with quarter-year groups aged at a rate.

Stage 3 (agents with v13's course): exp 41's agents.py at the new pins (set 1, arm A), on zebra; see the SUMMARY for the commands.

Stage 4 (Starsim's SMC on exp 39's synthetic target, 400,000-run budget, seeds 1 and 2), at the new pins:

    experiments/42_starsim_rc7_pins/.venv/bin/python experiments/42_starsim_rc7_pins/run.py smc
"""
import os
os.environ.setdefault('NUMBA_NUM_THREADS', '1')
import sys
import subprocess
import warnings
import importlib.util
import numpy as np
import pandas as pd
import sciris as sc

here = sc.thispath(__file__)
root = here.parents[1]
start, stop = 1950, 2041


def load_module(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    sys.modules[name] = mod
    spec.loader.exec_module(mod)
    return mod


def env_label():
    import starsim as ss
    return f'starsim_{ss.__version__}'


#%% Stage 1

def tests():
    """ v4/tests/ in this environment, with the log saved """
    cmd = [sys.executable, '-m', 'pytest', '-q', '-p', 'no:cacheprovider', str(root / 'v4' / 'tests')]
    res = subprocess.run(cmd, capture_output=True, text=True, env={**os.environ, 'PYTHONPATH': str(root / 'v4')}, cwd=root)
    sc.savetext(here / f'tests_{env_label()}.log', res.stdout + res.stderr)
    print(res.stdout[-4000:], res.stderr[-2000:], flush=True)
    return res.returncode


#%% Stage 2

def series(sim):
    """ Every step's sim-level and TB results (1-D) """
    r = sim.results
    out = sc.objdict(year=np.asarray(sim.t.yearvec, dtype=float))
    for k, v in r.items():
        if hasattr(v, 'values') and np.ndim(v.values) == 1 and len(v.values) == len(out.year):
            out[f'sim_{k}'] = np.asarray(v.values, dtype=float)
    for k, v in r.tb.items():
        if hasattr(v, 'values') and np.ndim(v.values) == 1 and len(v.values) == len(out.year):
            out[f'tb_{k}'] = np.asarray(v.values, dtype=float)
    return out


def v13_ode():
    """ TBTreatV12 at exp 41's stage 2 set 1 (arm A) as v4's ODE: monthly, quarter-year groups by sex, WPP demography """
    import starsim as ss
    import tbode4
    ag = load_module('agents41', root / 'experiments' / '41_treatment_design_revisions' / 'agents.py')
    s = sc.load(root / 'experiments' / '41_treatment_design_revisions' / 'agent_sets.obj')[1]
    mo = 1/12
    wpp = tbode4.WPP()
    t = s.trend
    tx = tbode4.lai_tpt_treatment(row=dict(tx_covg_2010=t.tx_covg_2010, tx_covg_2024=t.tx_covg_2024, efficacy_1995=t.efficacy_1995,
                                           efficacy_2024=t.efficacy_2024, p_relapse=t.p_relapse), step=mo, end=stop)
    sym_dead = ss.peryear(ss.timeseries({1995.0: t.sym_dead_1995, 2024.0: t.sym_dead_2024}, interpolation='linear'))
    nat = {k: v for k, v in s.nat.items() if k not in ['sym_dead', 'mu']}
    nat['rr_reinfection_treat'] = s.rr_treat
    tb = tbode4.TBTreatV12(init=tbode4.init_table(s.table, ag.table_lows), tx_rate=tx.tx_rate, c=s.c, sigma=s.sigma, kappa=s.kappa, half_life=s.half_life,
                           mu0=s.mu0, mu_f=dict(s.mu_f), ltfu=dict(s.h), ltfu_cure=s.q, tx_phase_dur=tbode4.phase_lengths(0.5, 1/6, mo), sym_dead=sym_dead, mu=0, **nat)
    sim = ss.Sim(tb, demographics=tbode4.ode_demographics(wpp), people=ss.population('India', year=start), total_pop=1.0, start=start, stop=stop,
                 dt=ss.months(1), solver='ode', verbose=0)
    sim.stratify(age=tbode4.age_edges(0.25), sex=tbode4.sexes)
    return sim


def pins_ode():
    """ Both models at whichever pins this environment has; every step's results saved """
    import starsim as ss
    import tbode4
    ss.solvers.Engine.group_bytes = 4e9
    r33 = load_module('run33', root / 'experiments' / '33_starsim_rc5_demography' / 'run.py')
    out = sc.objdict(env=env_label(), versions=tbode4.versions('v4'))
    T = sc.timer()
    r33.here = sc.path(os.environ.get('EXP42_SCRATCH', here / 'scratch')) # pins_ode() writes its own copy and versions.json there, not into exp 33's folder
    r33.here.mkdir(parents=True, exist_ok=True)
    out.exp35 = r33.pins_ode()
    out.exp35.secs = T.toc(output=True)
    T = sc.timer()
    sim = v13_ode()
    sim.run()
    out.v13 = series(sim)
    out.v13.secs = T.toc(output=True)
    sc.save(here / f'pins_ode_{env_label()}.obj', out)
    tbode4.save_versions(here, 'v4')
    print(f'{env_label()}: exp 35 model {out.exp35.secs:.1f} s, v13 model {out.v13.secs:.1f} s; v13 series {len(out.v13) - 2}', flush=True)
    return out


def compare(a, b):
    rows = []
    keys = [k for k in a if isinstance(a[k], np.ndarray) and k != 'year']
    for k in keys:
        if k not in b or np.shape(a[k]) != np.shape(b[k]):
            rows.append(dict(series=k, note='missing or a different shape'))
            continue
        x, y = np.asarray(a[k], dtype=float), np.asarray(b[k], dtype=float)
        scale = np.maximum(np.abs(x), 1e-300)
        ok = np.abs(x) > 1e-12*np.nanmax(np.abs(x)) if np.nanmax(np.abs(x)) > 0 else np.zeros(len(x), bool)
        row = dict(series=k, max_rel=float(np.nanmax((np.abs(y - x)/scale)[ok])) if ok.any() else float(np.nanmax(np.abs(y - x))))
        if len(x) > 2 and ok[:-1].any():
            row['max_rel_shifted_by_one'] = float(np.nanmax((np.abs(y[1:] - x[:-1])/scale[:-1])[ok[:-1]]))
        rows.append(row)
    for k in [k for k in b if isinstance(b[k], np.ndarray) and k not in a]:
        rows.append(dict(series=k, note='only at the second pin'))
    return pd.DataFrame(rows)


def pins_compare():
    files = sorted(here.glob('pins_ode_starsim_*.obj'))
    assert len(files) == 2, f'Expected a run at each pin, found {[f.name for f in files]}'
    a, b = [sc.load(f) for f in files]
    lines = [f'{a.env} against {b.env} (monthly, 1950–2041); largest relative difference at any step, and with the second run shifted by one step']
    for model in ['exp35', 'v13']:
        x, y = a[model], b[model]
        df = compare(x, y)
        df.insert(0, 'model', model)
        df.to_csv(here / f'pins_compare_{model}.csv', index=False)
        lines += ['', f'{model}: run time {x.secs:.1f} s against {y.secs:.1f} s; steps {len(x.year)} against {len(y.year)}, grids equal: '
                  f'{len(x.year) == len(y.year) and np.allclose(x.year, y.year)}']
        with pd.option_context('display.width', 250, 'display.max_rows', 500):
            lines.append(df.to_string(index=False, float_format=lambda v: f'{v:.2e}'))
    text = '\n'.join(lines)
    print(text)
    sc.savetext(here / 'pins_compare.log', text)
    return


#%% Stage 4

def smc():
    """ Exp 39's `starsim` arm on its synthetic target (deterministic, 400,000 runs, seeds 1 and 2), against exp 39's saved runs """
    e39 = root / 'experiments' / '39_imis_smc'
    sys.path.insert(0, str(e39))
    r39 = load_module('run39', e39 / 'run.py')
    sm, syn = r39.sm, r39.syn
    ref = syn.reference()
    rq, rsd = np.quantile(ref, r39.qs, axis=0), ref.std(axis=0)
    rows = []
    for seed in [1, 2]:
        T = sc.timer()
        t = sm.Target(syn.loglik, syn.d, noise=0, n_runs=1, budget=400_000, seed=seed)
        with sc.capture():
            r = r39.run_method('starsim', t, seed)
        e = np.array([np.abs(sm.weighted_quantile(r.Z[:, j], r.weights, r39.qs) - rq[:, j]) for j in range(syn.d)])/rsd[:, None]
        e = e.max(axis=1)
        rows.append(dict(seed=seed, runs=r.runs, done=r.done, max_err=e.max(), mean_err=e.mean(), log_evidence=r.log_evidence, secs=T.toc(output=True)))
        print(rows[-1], flush=True)
    df = pd.DataFrame(rows)
    old = pd.read_csv(e39 / 'synthetic_starsim.csv')
    old = old[(old.noise == 0) & (old.n_runs == 1) & (old.budget == 400_000)].set_index('seed')
    df['runs_39'] = df.seed.map(old.runs)
    df['mean_err_39'] = df.seed.map(old.mean_err)
    df['max_err_39'] = df.seed.map(old.max_err)
    df.to_csv(here / 'smc.csv', index=False)
    text = f'{env_label()}: ss.fitting.smc() on exp 39\'s synthetic target against exp 39\'s runs (starsim 3d0b79f2)\n' + df.to_string(index=False)
    print(text)
    sc.savetext(here / 'smc.log', text)
    return df


if __name__ == '__main__':
    which = sys.argv[1] if len(sys.argv) > 1 else 'tests'
    dict(tests=tests, pins_ode=pins_ode, pins_compare=pins_compare, smc=smc)[which]()
