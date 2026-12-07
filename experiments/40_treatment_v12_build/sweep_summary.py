"""
Exp 40, stage 2: summaries and figures from sweep.py's saved results (sweep_solves.csv, sweep_runs.csv, sweep_posterior.obj), without rerunning.

    v4/.venv/bin/python experiments/40_treatment_v12_build/sweep_summary.py
"""
import numpy as np
import pandas as pd
import sciris as sc
from scipy import stats
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

here = sc.thispath(__file__)
knots = [1999, 2003, 2014, 2023]
pars = ['alpha', 'sigma', 'eta', 'u']
ci = lambda dist: dist.ppf([0.025, 0.975])
rf_ci, rl_ci, np_ci = ci(stats.beta(11, 2034)), ci(stats.beta(6, 78)), ci(stats.beta(84, 460))
pp_ci = ci(stats.beta(114.5 + 1, 431.5 - 114.5 + 1)) # Binomial with a design effect of 2, as an interval on the share
df = pd.read_csv(here / 'sweep_solves.csv')
lines = []
say = lambda *x: lines.append(' '.join(str(v) for v in x))
pct = lambda x: f'{100*x:.1f}%'

say(f'{len(df):,} prior draws of alpha U(0.6, 0.95), sigma U(0.5, 0.9), eta U(0, 0.1), u U(0, 1), each paired with one of exp 37\'s posterior draws')
say(f'\nFeasible: {pct(df.feasible.mean())}. Infeasible, by reason (a draw can have several):')
for r in ['kappa > 1', 'mu_f < 0', 'no solution']:
    say(f'  {r:12s} {pct(df.reason.fillna("").str.contains(r, regex=False).mean())}')
say('\nShare feasible by fifth of each parameter\'s prior (lowest to highest):')
for p in pars:
    b = pd.qcut(df[p], 5, labels=False)
    say(f'  {p:6s} ' + '  '.join(pct(df.feasible[b == k].mean()) for k in range(5)))

f = df[df.feasible]
say(f'\nThe deaths rule (mu0 <= sym_dead and mu0 + mu_f <= sym_dead, sym_dead of the draw in the knot\'s year), feasible draws:')
say('  holds at ' + ', '.join(f'{y} {pct(f[f"rule_{y}"].mean())}' for y in knots) + f'; at every knot {pct(f.deaths_rule.mean())}')
say('  holds at every knot, by fifth of u: ' + '  '.join(pct(f.deaths_rule[pd.qcut(f.u, 5, labels=False) == k].mean()) for k in range(5)))
say(f'  mu_f at 2023: median {f.mu_f_2023.median():.3f}, 5–95% {f.mu_f_2023.quantile(0.05):.3f}–{f.mu_f_2023.quantile(0.95):.3f} per year')

say(f'\nkappa, one value per draw from eta over 2019–2023: eta in other years differs by at most '
    f'{max((f[f"eta_{y}"] - f.eta).abs().max() for y in [1999, 2014, 2023]):.4f} (largest |eta_year − eta| over feasible draws)')

inrf = f.recorded_failure.between(*rf_ci)
inrl = f.relapse_12.between(*rl_ci)
say(f'\nTargets from the cohort solves (feasible draws; 95% intervals of the targets\' likelihoods):')
say(f'  recorded failure, 2019–2023: median {pct(f.recorded_failure.median())}, 5–95% {pct(f.recorded_failure.quantile(0.05))}–{pct(f.recorded_failure.quantile(0.95))}; '
    f'target 0.54% ({pct(rf_ci[0])}–{pct(rf_ci[1])}): {pct(inrf.mean())} within')
say(f'  relapse by 12 months: median {pct(f.relapse_12.median())}, 5–95% {pct(f.relapse_12.quantile(0.05))}–{pct(f.relapse_12.quantile(0.95))}; '
    f'target 6.8% ({pct(rl_ci[0])}–{pct(rl_ci[1])}): {pct(inrl.mean())} within')
say(f'  both within: {pct((inrf & inrl).mean())} of feasible draws ({(inrf & inrl).sum()} draws)')
both = f[inrf & inrl]
if len(both):
    say('  those draws\' parameters (min–max): ' + ', '.join(f'{p} {both[p].min():.3f}–{both[p].max():.3f}' for p in pars))
say('  Rank correlation with each parameter (feasible draws): ' + '; '.join(f'{t}: ' + ', '.join(f'{p} {stats.spearmanr(f[p], f[t])[0]:+.2f}' for p in pars) for t in ['recorded_failure', 'relapse_12']))

if (here / 'sweep_runs.csv').exists():
    rr = pd.read_csv(here / 'sweep_runs.csv')
    post = sc.load(here / 'sweep_posterior.obj')
    base = {r.i: r.outputs for r in post.runs if r is not None}
    say(f'\nFull fastode_age runs with the v12 course: {len(rr)} feasible draws')
    say(f'  previously treated share of notifications, 2019: median {pct(rr.notif_pt.median())}, 5–95% {pct(rr.notif_pt.quantile(0.05))}–{pct(rr.notif_pt.quantile(0.95))}; '
        f'target 15.5% ({pct(np_ci[0])}–{pct(np_ci[1])}): {pct(rr.notif_pt.between(*np_ci).mean())} within')
    say(f'  previously treated share of prevalent TB, 15+, 2020: median {pct(rr.prev_pt.median())}, 5–95% {pct(rr.prev_pt.quantile(0.05))}–{pct(rr.prev_pt.quantile(0.95))}; '
        f'target 26.5% ({pct(pp_ci[0])}–{pct(pp_ci[1])}): {pct(rr.prev_pt.between(*pp_ci).mean())} within')
    say(f'  odds ratio (prevalence share against notification share): median {rr.odds_ratio.median():.2f}, 5–95% {rr.odds_ratio.quantile(0.05):.2f}–{rr.odds_ratio.quantile(0.95):.2f}, '
        f'max {rr.odds_ratio.max():.2f}; the data give 2.0')
    say('  Exp 37\'s targets and outputs with the v12 course ÷ the same posterior draw with exp 37\'s treatment (median, 5–95%):')
    for k in ['prevalence', 'prev_to_notif', 'prev_to_inc', 'mort_to_inc', 'prop_asymptomatic', 'notifications_2019', 'incidence_2024', 'mortality_2024']:
        ratio = np.array([r[f'v12_{k}']/base[int(r.post)][k] for _, r in rr.iterrows()])
        say(f'    {k:18s} {np.median(ratio):.3f} ({np.quantile(ratio, 0.05):.3f}–{np.quantile(ratio, 0.95):.3f})')
text = '\n'.join(lines)
print(text)
sc.savetext(here / 'sweep_summary.out', text)

# Figure: the two treatment-outcome targets across the feasible draws, and the previously treated shares from the full runs
fig, axes = plt.subplots(1, 2, figsize=(11, 4.5))
ax = axes[0]
sc_ = ax.scatter(100*f.recorded_failure, 100*f.relapse_12, c=f.alpha, s=3, cmap='viridis')
ax.add_patch(plt.Rectangle((100*rf_ci[0], 100*rl_ci[0]), 100*(rf_ci[1] - rf_ci[0]), 100*(rl_ci[1] - rl_ci[0]), fill=False, color='k', lw=1.5))
ax.set_xlabel('Recorded failure, 2019–2023 (% of starts)'); ax.set_ylabel('Relapse by 12 months (% of true cures)')
ax.set_title('Feasible prior draws (box: targets\' 95% intervals)', fontsize=10)
fig.colorbar(sc_, ax=ax, label='alpha')
ax = axes[1]
if (here / 'sweep_runs.csv').exists():
    ax.scatter(100*rr.notif_pt, 100*rr.prev_pt, s=5, color='C1')
    ax.add_patch(plt.Rectangle((100*np_ci[0], 100*pp_ci[0]), 100*(np_ci[1] - np_ci[0]), 100*(pp_ci[1] - pp_ci[0]), fill=False, color='k', lw=1.5))
    lim = [0, 100*max(rr.notif_pt.max(), rr.prev_pt.max(), pp_ci[1])*1.05]
    ax.plot(lim, lim, color='grey', lw=0.8, ls='--', label='equal shares')
    ax.set_xlabel('Previously treated share of notifications, 2019 (%)'); ax.set_ylabel('Previously treated share of prevalent TB, 15+, 2020 (%)')
    ax.set_title(f'Full runs, {len(rr)} feasible draws (box: targets\' 95% intervals)', fontsize=10)
    ax.legend(frameon=False, fontsize=8)
fig.tight_layout()
fig.savefig(here / 'sweep.png', dpi=150)
