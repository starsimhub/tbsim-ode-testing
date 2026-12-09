"""
Exp 41, stage 1: summaries and figure from sweep.py's saved results (sweep_solves.csv, sweep_runs.csv; exp 40's sweep_solves.csv, sweep_runs.csv
and sweep_posterior.obj for comparison), without rerunning.

    v4/.venv/bin/python experiments/41_treatment_design_revisions/sweep_summary.py
"""
import numpy as np
import pandas as pd
import sciris as sc
from scipy import stats
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

here = sc.thispath(__file__)
exp40 = here.parents[0] / '40_treatment_v12_build'
knots = [1999, 2003, 2014, 2023]
pars = ['alpha', 'sigma', 'kappa', 'u', 'half_life', 'omega']
tgt = dict(recorded_failure=stats.beta(11, 2034), relapse_12=stats.beta(6, 78), eta=stats.beta(2.5, 60))
pt_tgt = stats.beta(15.5, 59.5) # The broadened previously treated target, on the notifications share
ci = lambda dist: dist.ppf([0.025, 0.975])
df = pd.read_csv(here / 'sweep_solves.csv')
old = pd.read_csv(exp40 / 'sweep_solves.csv')
lines = []
say = lambda *x: lines.append(' '.join(str(v) for v in x))
pct = lambda x: f'{100*x:.1f}%'
q5 = lambda s: f'median {pct(s.median())}, 5–95% {pct(s.quantile(0.05))}–{pct(s.quantile(0.95))}'

say(f'{len(df):,} prior draws of alpha U(0.6, 0.95), sigma U(0.5, 0.9), kappa U(0, 1), u U(0, 1), relapse half-life U(2.5, 7.5) months and omega U(0, 1) '
    f'(rr_reinfection_treat = pi + omega (1 - pi)), each paired with one of exp 37\'s posterior draws (alpha, sigma, u and the pairing as exp 40\'s draws)')
say(f'\nUsable (feasible and meeting the deaths rule): {pct(df.usable.mean())}; exp 40 (v12: eta drawn, the rule per track): '
    f'{pct((old.feasible & old.deaths_rule).mean())}')
say('Rejected, by reason (a draw can have several):')
for r in ['mu_f < 0', 'no solution']:
    say(f'  {r:28s} {pct(df.reason.fillna("").str.contains(r, regex=False).mean())}')
say(f'  {"deaths rule (rule A)":28s} {pct((~df.deaths_rule).mean())}  (of draws with mu_f >= 0: {pct((~df.deaths_rule[df.feasible]).mean())})')
say('Usable by fifth of each parameter\'s prior (lowest to highest):')
for p in pars:
    b = pd.qcut(df[p], 5, labels=False)
    say(f'  {p:6s} ' + '  '.join(pct(df.usable[b == k].mean()) for k in range(5)))

f = df[df.feasible]
say('\nThe deaths rule (rule A: the worst phase\'s TB death hazard averaged over the tracks <= sym_dead in the knot\'s year), draws with mu_f >= 0:')
say('  holds at ' + ', '.join(f'{y} {pct(f[f"rule_{y}"].mean())}' for y in knots) + f'; at every knot {pct(f.deaths_rule.mean())}')
for y in knots:
    say(f'  {y}: averaged hazard ÷ sym_dead median {f[f"rule_ratio_{y}"].median():.2f} (95th pct {f[f"rule_ratio_{y}"].quantile(0.95):.2f}); '
        f'fail track mu_f ÷ sym_dead median {f[f"muf_ratio_{y}"].median():.2f}, above 1 in {pct((f[f"muf_ratio_{y}"] > 1).mean())}')
bad = f[~f.deaths_rule]
say('  where it fails: ' + ', '.join(f'{p} median {bad[p].median():.2f} (all {f[p].median():.2f})' for p in pars))

u = df[df.usable].copy()
say(f'\nTreatment targets from the cohort solves, usable draws ({len(u):,}; 95% intervals of the targets\' likelihoods):')
inside = {}
for k, dist in tgt.items():
    lo, hi = ci(dist)
    inside[k] = u[k].between(lo, hi)
    say(f'  {k:16s} {q5(u[k])}; target {pct(dist.mean())} ({pct(lo)}–{pct(hi)}): {pct(inside[k].mean())} within')
rf_rl = inside['recorded_failure'] & inside['relapse_12']
all3 = rf_rl & inside['eta']
say(f'  recorded failure and relapse within: {pct(rf_rl.mean())} ({rf_rl.sum()} draws; exp 40, of its feasible draws: '
    f'{pct((old.feasible & old.recorded_failure.between(*ci(tgt["recorded_failure"])) & old.relapse_12.between(*ci(tgt["relapse_12"]))).sum()/old.feasible.sum())})')
say(f'  all three within: {pct(all3.mean())} ({all3.sum()} draws)')
say(f'  eta in other years against 2019–2023: largest |difference| {max((u[f"eta_{y}"] - u.eta).abs().max() for y in [1999, 2014, 2023]):.4f}')

# The treatment targets as likelihood weights on the usable draws: how much of the prior they leave
logw = sum(tgt[k].logpdf(u[k]) for k in tgt)
w = np.exp(logw - logw.max()); w /= w.sum()
ess = 1/np.sum(w**2)
say(f'\nThe three treatment targets as likelihood weights on the usable draws: effective sample size {ess:.0f} of {len(u):,}')
wq = lambda x, p: float(np.interp(p, np.cumsum(w[np.argsort(x)]), np.sort(x)))
for p in pars + ['eta', 'recorded_failure', 'relapse_12']:
    say(f'  {p:16s} weighted median {wq(u[p].values, 0.5):.3f}, 5–95% {wq(u[p].values, 0.05):.3f}–{wq(u[p].values, 0.95):.3f}; '
        f'unweighted usable {u[p].median():.3f}')
w_rfrl = np.exp(tgt['recorded_failure'].logpdf(u.recorded_failure) + tgt['relapse_12'].logpdf(u.relapse_12))
w_rfrl /= w_rfrl.sum()
say(f'  without the eta target: effective sample size {1/np.sum(w_rfrl**2):.0f}; implied eta weighted median '
    f'{float(np.interp(0.5, np.cumsum(w_rfrl[np.argsort(u.eta.values)]), np.sort(u.eta.values))):.3f}')

rr = None
if (here / 'sweep_runs.csv').exists():
    rr = pd.read_csv(here / 'sweep_runs.csv')
    rr40 = pd.read_csv(exp40 / 'sweep_runs.csv')
    post = sc.load(exp40 / 'sweep_posterior.obj')
    base = {r.i: r.outputs for r in post.runs if r is not None}
    lo, hi = ci(pt_tgt)
    say(f'\nFull fastode_age runs: {len(rr)} usable draws')
    say(f'  previously treated share of notifications, 2019: {q5(rr.run_notif_pt)}; broadened target {pct(pt_tgt.mean())} ({pct(lo)}–{pct(hi)}): '
        f'{pct(rr.run_notif_pt.between(lo, hi).mean())} within (exp 40\'s runs: {pct(rr40.notif_pt.between(lo, hi).mean())})')
    say(f'  previously treated share of prevalent TB, 15+, 2020 (an output; survey 26.5%): {q5(rr.run_prev_pt)}, max {pct(rr.run_prev_pt.max())}')
    say(f'  odds ratio (an output; the data give 2.0): median {rr.run_odds_ratio.median():.2f}, 5–95% {rr.run_odds_ratio.quantile(0.05):.2f}–'
        f'{rr.run_odds_ratio.quantile(0.95):.2f}, max {rr.run_odds_ratio.max():.2f}')
    m = rr.merge(df[['draw'] + pars + ['eta', 'recorded_failure', 'relapse_12']], on='draw')
    say(f'  eta from the run (completions, 2019–2023) against the cohort solve: largest |difference| {(m.run_eta - m.eta).abs().max():.1e}, '
        f'median {(m.run_eta - m.eta).median():+.1e}')
    say('  The notifications share where the cohort solves meet each treatment target (draws within its 95% interval):')
    who = stats.beta(84, 460) # WHO's 2019 share alone (v12's target)
    for name, sel in [('recorded failure', m.recorded_failure.between(*ci(tgt['recorded_failure']))), ('relapse by 12 months', m.relapse_12.between(*ci(tgt['relapse_12']))),
                      ('eta', m.eta.between(*ci(tgt['eta']))), ('all three', m.recorded_failure.between(*ci(tgt['recorded_failure'])) & m.relapse_12.between(*ci(tgt['relapse_12'])) & m.eta.between(*ci(tgt['eta'])))]:
        s = m[sel].run_notif_pt
        say(f'    {name:20s} {len(s):4d} runs: {q5(s)}; within the broadened target {pct(s.between(lo, hi).mean())}, within WHO\'s alone (15.5%) {pct(s.between(*ci(who)).mean())}')
    say('  Rank correlation of the notifications share with: ' + ', '.join(f'{p} {stats.spearmanr(m[p], m.run_notif_pt)[0]:+.2f}' for p in pars + ['relapse_12', 'recorded_failure', 'eta']))
    say('  All four targets as likelihood weights on the runs, with the relapse target as set and broadened (same mean): weighted median (5–95%)')
    for ab in [(6, 78), (4.5, 58.5), (3, 39), (2, 26)]:
        rl = stats.beta(*ab)
        for withpt in [False, True]:
            l = tgt['recorded_failure'].logpdf(m.recorded_failure) + tgt['eta'].logpdf(m.eta) + rl.logpdf(m.relapse_12) + (pt_tgt.logpdf(m.run_notif_pt) if withpt else 0)
            w4 = np.exp(l - l.max()); w4 /= w4.sum()
            wq4 = lambda c: (lambda x: ' '.join(f'{float(np.interp(q, np.cumsum(w4[np.argsort(x)]), np.sort(x))):.3f}' for q in [0.5, 0.05, 0.95]))(m[c].values)
            say(f'    relapse Beta{ab} (95% {pct(rl.ppf(0.025))}–{pct(rl.ppf(0.975))}){" + share" if withpt else "        "}: effective sample {1/np.sum(w4**2):3.0f}; '
                f'share {wq4("run_notif_pt")}; relapse {wq4("relapse_12")}; alpha {wq4("alpha")}; half-life {wq4("half_life")}; omega {wq4("omega")}')
    say('  Exp 37\'s targets and outputs with the course ÷ the same posterior draw with exp 37\'s treatment (median, 5–95%):')
    for k in ['prevalence', 'prev_to_notif', 'prev_to_inc', 'mort_to_inc', 'prop_asymptomatic', 'notifications_2019', 'incidence_2024', 'mortality_2024']:
        ratio = np.array([r[f'v13_{k}']/base[int(r.post)][k] for _, r in rr.iterrows()])
        say(f'    {k:18s} {np.median(ratio):.3f} ({np.quantile(ratio, 0.05):.3f}–{np.quantile(ratio, 0.95):.3f})')
text = '\n'.join(lines)
print(text)
sc.savetext(here / 'sweep_summary.out', text)

# Figure: the treatment targets across the usable draws, and the previously treated shares from the full runs
fig, axes = plt.subplots(1, 3, figsize=(16, 4.6))
ax = axes[0]
rf_ci, rl_ci = ci(tgt['recorded_failure']), ci(tgt['relapse_12'])
s_ = ax.scatter(100*u.recorded_failure, 100*u.relapse_12, c=u.alpha, s=3, cmap='viridis')
ax.add_patch(plt.Rectangle((100*rf_ci[0], 100*rl_ci[0]), 100*(rf_ci[1] - rf_ci[0]), 100*(rl_ci[1] - rl_ci[0]), fill=False, color='k', lw=1.5))
ax.set_xscale('log')
ax.set_xlabel('Recorded failure, 2019–2023 (% of starts; log scale)'); ax.set_ylabel('Relapse by 12 months (% of true cures)')
ax.set_title('Usable prior draws (box: targets\' 95% intervals)', fontsize=10)
fig.colorbar(s_, ax=ax, label='alpha')
ax = axes[1]
bins = np.linspace(0, 0.2, 51)
ax.hist(u.eta, bins=bins, density=True, color='C0', alpha=0.4, label='usable draws')
ax.hist(u.eta, bins=bins, density=True, weights=w_rfrl, color='C1', alpha=0.6, label='weighted by recorded failure and relapse')
x = np.linspace(0, 0.2, 300)
ax.plot(x, tgt['eta'].pdf(x), color='k', label='eta target, Beta(2.5, 60)')
ax.set_xlabel('eta, hidden ÷ recorded successes, 2019–2023'); ax.set_ylabel('density')
ax.set_title('Hidden failure: implied by the other targets, and its target', fontsize=10)
ax.legend(frameon=False, fontsize=8)
ax = axes[2]
if rr is not None:
    s_ = ax.scatter(100*m.run_notif_pt, 100*m.run_prev_pt, c=m.alpha, s=5, cmap='viridis')
    fig.colorbar(s_, ax=ax, label='alpha')
    lo, hi = ci(pt_tgt)
    ax.axvspan(100*lo, 100*hi, color='grey', alpha=0.15, label='broadened target, 95% (on notifications)')
    ax.axhline(26.5, color='k', lw=0.8, ls=':', label='survey share, 26.5% (an output)')
    lim = [0, 100*max(rr.run_notif_pt.max(), rr.run_prev_pt.max(), 0.31)*1.05]
    ax.plot(lim, lim, color='grey', lw=0.8, ls='--', label='equal shares')
    ax.set_xlabel('Previously treated share of notifications, 2019 (%)'); ax.set_ylabel('Previously treated share of prevalent TB, 15+, 2020 (%)')
    ax.set_title(f'Full runs, {len(rr)} usable draws', fontsize=10)
    ax.legend(frameon=False, fontsize=8)
fig.tight_layout()
fig.savefig(here / 'sweep.png', dpi=150)
