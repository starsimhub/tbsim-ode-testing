"""
Experiment 39: prototype samplers for Starsim's sim.fit() (IMIS with fixes, likelihood-tempered SMC) against exps 24/32's IMIS. See README.md.
Run from the repo root:

    python experiments/39_imis_smc/run.py synthetic                   # the samplers on a known 21-parameter posterior, deterministic and noisy
    python experiments/39_imis_smc/run.py synthetic starsim           # only Starsim's SMC, to synthetic_starsim.csv
    PYTHONPATH=v4 python experiments/39_imis_smc/run.py tb smc 1      # exp 24's calibration, one method and seed (classic, imis, smc, starsim)
    PYTHONPATH=v4 python experiments/39_imis_smc/run.py summary       # tables from the saved runs

EXP39_NCPUS sets the workers for the TB model (8 by default); EXP39_BUDGET the model runs per TB run (150,000 by default).
"""
import os
import sys
import numpy as np
import pandas as pd
import sciris as sc

here = sc.thispath(__file__)
sys.path.insert(0, str(here))
import samplers as sm
import synthetic as syn

qs = [0.025, 0.25, 0.5, 0.75, 0.975]
budget = int(os.environ.get('EXP39_BUDGET', 150_000))


def run_method(method, target, seed, n_final=20_000):
    if method == 'classic':
        return sm.imis_classic(target, seed=seed, verbose=True)
    elif method == 'imis':
        return sm.imis(target, optimize=3, n_final=n_final, seed=seed, verbose=True)
    elif method == 'imis_plain': # Without the optimization stage
        return sm.imis(target, n_final=n_final, seed=seed, verbose=True)
    elif method == 'smc':
        return sm.smc(target, n=1000, seed=seed, verbose=True)
    elif method == 'starsim': # Starsim's ss.fitting.smc(), as shipped
        return sm.starsim(target, n=1000, seed=seed, verbose=True)
    raise ValueError(method)


#%% Synthetic

def synthetic(methods=('classic', 'imis_plain', 'imis', 'smc')):
    """ Each method at 100k and 400k runs, deterministic and with noise, 2 seeds: the largest and mean quantile error (in reference SDs) """
    ref = syn.reference()
    rq, rsd = np.quantile(ref, qs, axis=0), ref.std(axis=0)
    rows = []
    for noise, n_runs in [(0, 1), (1.0, 1), (2.0, 1), (2.0, 4)]:
        for bud in [100_000, 400_000]:
            for method in methods:
                if noise and method == 'imis':
                    continue # The optimization stage is for deterministic targets (imis_plain covers the rest)
                for seed in [1, 2]:
                    print(f'synthetic: {method}, noise {noise}, n_runs {n_runs}, budget {bud:,}, seed {seed}', flush=True)
                    t = sm.Target(syn.loglik, syn.d, noise=noise, n_runs=n_runs, budget=bud, seed=seed)
                    with sc.capture():
                        r = run_method(method, t, seed)
                    e = np.array([np.abs(sm.weighted_quantile(r.Z[:, j], r.weights, qs) - rq[:, j]) for j in range(syn.d)])/rsd[:, None]
                    e = e.max(axis=1) # Worst quantile, per parameter
                    rows.append(dict(method=method, noise=noise, n_runs=n_runs, budget=bud, seed=seed, runs=r.runs, ess=sm.ess(r.weights),
                                     khat=r.khat, done=r.get('done', np.nan), max_err=e.max(), mean_err=e.mean(), banana=e[:2].max(),
                                     ridge=e[10:12].max(), edge=e[[5, 6]].max(), flat=e[12:20].max()))
                    print(pd.DataFrame(rows[-1:]).round(3).to_string(index=False, header=len(rows) == 1), flush=True)
    df = pd.DataFrame(rows)
    df.to_csv(here / ('synthetic.csv' if 'classic' in methods else f'synthetic_{"_".join(methods)}.csv'), index=False)
    return df


#%% TB (exp 24's calibration)

def tb_run(method, seed):
    import tb
    target = sm.Target(tb.loglik, tb.d, budget=budget, seed=seed)
    r = run_method(method, target, seed)
    keep = r.weights > 0
    r.Z, r.ll, r.weights = r.Z[keep], r.ll[keep], r.weights[keep]
    r.theta = tb.cb.from_unit(r.Z)
    sc.save(here / f'tb_{method}_seed{seed}.obj', r)
    print(f'{method} seed {seed}: {r.runs:,} runs, {r.time/60:.0f} min, ESS {sm.ess(r.weights):.0f}, k-hat {r.khat:.2f}, max ll {np.max(r.ll):.2f}')
    return r


def summary():
    """ Per method: runs, time, ESS, k-hat, best ll; quantiles per parameter; and the parameters both seeds agree on (exp 32's rule:
    each seed's median inside the other's central 50% interval) """
    import tb
    rows, pars = [], []
    res = {}
    for fn in sorted(here.glob('tb_*_seed*.obj')):
        method, seed = fn.stem[3:].rsplit('_seed', 1)
        r = sc.load(fn)
        res[(method, int(seed))] = r
        w = r.weights
        bad = w[r.ll < r.ll.max() - 20].sum()
        rows.append(dict(method=method, seed=int(seed), runs=r.runs, minutes=r.time/60, ess=sm.ess(w), khat=r.khat, max_ll=r.ll.max(),
                         mean_ll=w @ r.ll, weight_ll_below_best_minus_20=bad, done=r.get('done', np.nan)))
        for j, k in enumerate(tb.names):
            q = sm.weighted_quantile(r.theta[:, j], w, qs)
            pars.append(dict(method=method, seed=int(seed), parameter=k, **{f'q{int(1000*p):03d}': v for p, v in zip(qs, q)}))
    runs = pd.DataFrame(rows)
    pars = pd.DataFrame(pars)
    agree = []
    for method in runs.method.unique():
        a, b = pars[(pars.method == method) & (pars.seed == 1)], pars[(pars.method == method) & (pars.seed == 2)]
        if len(a) and len(b):
            a, b = a.set_index('parameter'), b.set_index('parameter')
            ok = ((a.q500 >= b.q250) & (a.q500 <= b.q750) & (b.q500 >= a.q250) & (b.q500 <= a.q750))
            agree.append(dict(method=method, agree=int(ok.sum()), of=len(ok), disagree=', '.join(ok.index[~ok])))
    agree = pd.DataFrame(agree)
    runs.to_csv(here / 'tb_runs.csv', index=False)
    pars.to_csv(here / 'tb_parameters.csv', index=False)
    agree.to_csv(here / 'tb_agreement.csv', index=False)
    with pd.option_context('display.width', 250, 'display.max_rows', 500):
        print(runs.round(3).to_string(index=False))
        print(agree.to_string(index=False))
        wide = pars.pivot_table(index='parameter', columns=['method', 'seed'], values='q500').loc[tb.names]
        print('Medians:')
        print(wide.round(3).to_string())
    return runs, pars, agree


if __name__ == '__main__':
    part = sys.argv[1] if len(sys.argv) > 1 else 'summary'
    if part == 'synthetic':
        synthetic(tuple(sys.argv[2:]) or ('classic', 'imis_plain', 'imis', 'smc'))
    elif part == 'tb':
        tb_run(sys.argv[2], int(sys.argv[3]))
    elif part == 'summary':
        summary()
    else:
        raise ValueError(part)
