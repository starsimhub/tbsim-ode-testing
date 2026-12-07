"""
Exp 41, change 1's evidence: what exp 40's stage 2 solves imply with κ free instead of solved from η, and how the deaths rule depends on
sym_dead and α. Reads exp 40's sweep_solves.csv and sweep_posterior.obj; writes kappa_check.csv and prints the summary (kappa_check.out).

    v4/.venv/bin/python experiments/41_treatment_design_revisions/kappa_check.py > experiments/41_treatment_design_revisions/kappa_check.out
"""
import os
for _k in ['NUMBA_NUM_THREADS', 'OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS']:
    os.environ.setdefault(_k, '1')
import sys
import warnings
import numpy as np
import pandas as pd
import sciris as sc
from scipy import stats

here = sc.thispath(__file__)
exp40 = here.parents[0] / '40_treatment_v12_build'
sys.argv = sys.argv[:1]
sys.path.insert(0, str(exp40))
import sweep as S # Exp 40's settings: widths, q, half-life, knots, target years
import tbode4

rf_target = 0.0054 # Recorded failure's point estimate
rf_lo, rf_hi = S.tgt.recorded_failure.ppf([0.025, 0.975])
rel_lo, rel_hi = S.tgt.relapse_12.ppf([0.025, 0.975])


def free_kappa(row, post):
    """ F (failures among completers, all recorded at κ = 0), the κ that puts recorded failure at its target, and the η that κ implies """
    hk = [row[f'h_{y}'] for y in S.knots]; mk = [row[f'mu_f_{y}'] for y in S.knots]
    def shares(y, kappa):
        return tbode4.outcome_shares_v12(row.c, row.mu0, float(np.interp(y, S.knots, mk)), float(np.interp(y, S.knots, hk)), S.q, S.widths, row.sigma, kappa,
                                         bg=post.bg[y], half_life=S.half_life)
    F = float(np.mean([shares(y, 0.0).recorded_failure for y in S.target_years]))
    k = 1 - rf_target/F if F > 0 else np.nan
    o = [shares(y, max(k, 0.0)) for y in S.target_years]
    eta = float(np.mean([x.hidden/x.success for x in o]))
    return F, k, eta


if __name__ == '__main__':
    df = pd.read_csv(exp40 / 'sweep_solves.csv')
    post = sc.load(exp40 / 'sweep_posterior.obj')
    runs = {r.i: r for r in post.runs if r is not None}
    with warnings.catch_warnings():
        warnings.simplefilter('ignore')
        out = [free_kappa(r, runs[int(r.post)]) for _, r in df.iterrows()]
    df['F'], df['kappa_free'], df['eta_free'] = np.array(out).T
    df['sym_dead_2023'] = df.post.map(lambda j: float(np.interp(2023, [1995, 2024], [runs[j].sym_dead_1995, runs[j].sym_dead_2024])))
    df['hazard_ratio_2023'] = (df.mu0 + df.mu_f_2023)/df.sym_dead_2023 # Fail track's phase-1 TB death hazard ÷ untreated
    df.to_csv(here / 'kappa_check.csv', index=False)
    rel_ok = (df.relapse_12 >= rel_lo) & (df.relapse_12 <= rel_hi) # relapse_12 doesn't depend on κ
    both_v12 = df.feasible & rel_ok & (df.recorded_failure >= rf_lo) & (df.recorded_failure <= rf_hi)

    print(f'{len(df):,} prior draws from exp 40 stage 2 (alpha U(0.6, 0.95), sigma U(0.5, 0.9), eta U(0, 0.1), u U(0, 1); exp 37 posterior otherwise)\n')
    print('v12 as specified (eta drawn, kappa solved, kappa > 1 rejected): share rejected for kappa > 1 by alpha')
    for lo in [0.6, 0.7, 0.8, 0.85, 0.9]:
        s = df[df.alpha >= lo]
        print(f'  alpha >= {lo:.2f}: {np.mean(s.kappa > 1):.0%}')
    df['eta_max'] = df.eta/(df.eta + df.kappa*(1 - df.eta)) # eta at kappa = 1
    print('  largest feasible eta, median (5–95%) by alpha:')
    for lo, hi in [(0.6, 0.7), (0.7, 0.8), (0.8, 0.9), (0.9, 0.95)]:
        s = df[(df.alpha >= lo) & (df.alpha < hi)]
        print(f'    alpha {lo}–{hi}: {s.eta_max.median():.3f} ({s.eta_max.quantile(0.05):.3f}–{s.eta_max.quantile(0.95):.3f})')
    print(f'  draws meeting recorded failure and relapse by 12 months: {both_v12.mean():.1%} of all draws\n')

    print('kappa free (set so recorded failure is at its target, 0.54%)')
    print(f'  F, failures among completers (% of starts): median {100*df.F.median():.2f}, 5–95% {100*df.F.quantile(0.05):.2f}–{100*df.F.quantile(0.95):.2f}, min {100*df.F.min():.2f}')
    print(f'  recorded failure reachable (F >= {rf_lo:.4f}): {np.mean(df.F >= rf_lo):.1%} of draws')
    print(f'  relapse by 12 months within its 95% interval: {rel_ok.mean():.1%} of draws (the binding constraint)')
    s = df[rel_ok]
    print(f'  where relapse fits: kappa median {s.kappa_free.median():.2f} (5–95% {s.kappa_free.quantile(0.05):.2f}–{s.kappa_free.quantile(0.95):.2f}); '
          f'implied eta median {s.eta_free.median():.3f} (5–95% {s.eta_free.quantile(0.05):.3f}–{s.eta_free.quantile(0.95):.3f})')
    print(f'  evidence (relapse_hidden_failure_summary.md, section 1): about 0.037 (0.01–0.08)\n')

    print('The deaths rule in 2023 (mu0 <= sym_dead and mu0 + mu_f <= sym_dead), feasible v12 draws')
    f = df[df.feasible].copy()
    f['q_sd'] = pd.qcut(f.sym_dead_2023, 5); f['q_a'] = pd.qcut(f.alpha, 5)
    print('  holds, by fifth of sym_dead in 2023:', ', '.join(f'{k.left:.3f}–{k.right:.3f} {v:.0%}' for k, v in f.groupby('q_sd', observed=True).rule_2023.mean().items()))
    print('  holds, by fifth of alpha:', ', '.join(f'{k.left:.2f}–{k.right:.2f} {v:.0%}' for k, v in f.groupby('q_a', observed=True).rule_2023.mean().items()))
    g = f[both_v12[f.index]]
    print(f'  draws meeting both treatment targets ({len(g)}): rule holds in {g.rule_2023.mean():.1%}; fail-track phase-1 hazard ÷ sym_dead median {g.hazard_ratio_2023.median():.2f} '
          f'({g.hazard_ratio_2023.min():.2f}–{g.hazard_ratio_2023.max():.2f})')

    print('\nChange 3: one broadened target for the previously treated shares (exp 40 full runs, sweep_runs.csv)')
    lo, hi = 0.126, 0.308 # Notifications share's lower 95% bound, prevalence share's upper
    from scipy import optimize
    ab = np.exp(optimize.fsolve(lambda x: [stats.beta(*np.exp(x)).ppf(0.025) - lo, stats.beta(*np.exp(x)).ppf(0.975) - hi], np.log([20, 60])))
    print(f'  Beta spanning {lo:.1%}–{hi:.1%}: Beta({ab[0]:.1f}, {ab[1]:.1f}); rounded Beta(15.5, 59.5)')
    tb = stats.beta(15.5, 59.5)
    t_lo, t_hi = tb.ppf([0.025, 0.975])
    print(f'  Beta(15.5, 59.5): mean {tb.mean():.1%}, 95% interval {t_lo:.1%}–{t_hi:.1%}, CV {tb.std()/tb.mean():.2f}')
    runs_pt = pd.read_csv(exp40 / 'sweep_runs.csv')
    for k, name in [('notif_pt', 'notifications share, 2019'), ('prev_pt', 'prevalence share, 15+, 2020')]:
        x = runs_pt[k]
        print(f'  {name}: within the interval {np.mean((x >= t_lo) & (x <= t_hi)):.0%}, below {np.mean(x < t_lo):.0%}, above {np.mean(x > t_hi):.0%} of {len(x)} runs')
