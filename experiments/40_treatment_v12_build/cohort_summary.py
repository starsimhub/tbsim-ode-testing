"""
Exp 40, stage 1: summaries and the figure from cohort.py's saved results (cohort.csv, cohort_states.csv), without rerunning.

    v4/.venv/bin/python experiments/40_treatment_v12_build/cohort_summary.py
"""
import numpy as np
import pandas as pd
import sciris as sc
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

here = sc.thispath(__file__)
outputs = ['died_tb', 'died_bg', 'died', 'lost', 'lost_cured', 'complete_cure', 'relapse', 'hidden', 'recorded_failure', 'success', 'eta']
solvers = ['fa_month', 'fa_week', 'v4_ode', 'agents']

df = pd.read_csv(here / 'cohort.csv')
lines = []
say = lambda *x: lines.append(' '.join(str(v) for v in x))

sym_dead = lambda y: float(np.interp(y, [1995, 2024], [0.30, 0.15])) # Exp 37's posterior medians: sym_dead_1995 0.30, × sym_dead_frac 0.50 by 2024, linear between
df['sym_dead'] = df.year.map(sym_dead)
df['rule_2024'] = (df.mu0 <= 0.15) & (df.mu0 + df.mu_f <= 0.15) # Against sym_dead in 2024, as mu0 is defined
df['rule_year'] = (df.mu0 <= df.sym_dead) & (df.mu0 + df.mu_f <= df.sym_dead) # Against sym_dead in the course's year
say('Solves (weekly widths): feasibility, and the deaths rule (mu0 <= sym_dead and mu0 + mu_f <= sym_dead) against sym_dead in 2024 and in the year')
sv = df[df.solver == 'v4_ode'][['setting', 'year', 'feasible', 'reason', 'c', 'mu0', 'mu_f', 'h', 'kappa', 'sym_dead', 'rule_2024', 'rule_year']]
say(sv.round(4).to_string(index=False))

ok = df[df.feasible].copy()
for k in outputs:
    ok[f'd_{k}'] = ok[k] - ok[f'{k}_closed']
say('\nLargest |solver − closed form| over feasible cases, per course (shares of starts; eta: hidden ÷ recorded successes)')
say(ok.groupby('solver')[[f'd_{k}' for k in outputs]].agg(lambda x: np.nanmax(np.abs(x))).loc[solvers].map(lambda v: f'{v:.1e}').to_string())

ag = ok[ok.solver == 'agents'].copy()
base = ['died_tb', 'died_bg', 'lost', 'lost_cured', 'complete_cure', 'relapse', 'hidden', 'recorded_failure'] # Shares of starts (died, success, eta derive from them)
for k in base:
    ag[f'z_{k}'] = ag[f'd_{k}']/np.sqrt(ag[f'{k}_closed']*(1 - ag[f'{k}_closed'])/ag.starts)
rep = ag[ag.seed >= 1000]
one = ag[ag.seed < 1000]
say(f'\nAgents (1,000,000 each, weekly): z = (agents − closed form) ÷ binomial SE of a share of starts (courses are not independent draws: SE approximate)')
say(f'  {len(one)} cases, a seed each: SD of z by output ' + ', '.join(f'{k} {one[f"z_{k}"].std():.2f}' for k in base))
say(f'  max |z| {np.nanmax(np.abs(one[[f"z_{k}" for k in base]].values)):.2f}; share |z| > 2: {np.nanmean(np.abs(one[[f"z_{k}" for k in base]].values) > 2):.3f} (0.046 for independent normal z)')
say(f'  mid, 2014, {len(rep)} more seeds: mean z ± SE by output ' + ', '.join(f'{k} {rep[f"z_{k}"].mean():+.2f} ± {rep[f"z_{k}"].std()/np.sqrt(len(rep)):.2f}' for k in base))

say('\nThe solves reproduced (every feasible case): ℓ, d and eta from each run against their targets, largest |difference|')
for s in solvers:
    x = ok[ok.solver == s]
    say(f'  {s:8s} lost {np.nanmax(np.abs(x.lost - x.ell_closed)):.1e}  died {np.nanmax(np.abs(x.died - x.d_closed)):.1e}  '
        f'eta {np.nanmax(np.abs(x.eta - x.eta_closed)):.1e}')

say('\nRelapse: share of those entering relapsing who relapse (not dying first), against r/(r + b); agents: mean delay and relapse within 12 months of completing')
raw = sc.load(here / 'cohort.obj')
still = {(c[0], c[1], c[2], r.get('seed', 1)): (o.final.get('relapsing', 0.0) if o is not None else np.nan) for c, r, o in zip(raw.cases, raw.rows, raw.raw)} # Still relapsing at the end
ok['still'] = [still.get((r.setting, r.year, r.solver, 1 if pd.isna(r.get('seed')) else int(r.seed)), np.nan) for _, r in ok.iterrows()]
ok['relapsed_share_done'] = ok.relapsed_share*ok.relapse/(ok.relapse - ok.still/ok.starts) # Of those who have left relapsing by the end
say(f'  relapsed share, largest |diff| (of those who left relapsing by the end): ' + ', '.join(f'{s} {np.nanmax(np.abs(ok[ok.solver == s].relapsed_share_done - ok[ok.solver == s].relapsed_share_closed)):.1e}' for s in solvers))
say(f'  agents delay mean − closed (years): {(ag.delay_mean - ag.delay_mean_closed).describe()[["mean", "min", "max"]].round(4).to_dict()} (weekly steps: about −half a step expected)')
say(f'  agents relapse_12 − closed (with background deaths): {(ag.relapse_12_agents - ag.relapse_12_bg_closed).describe()[["mean", "min", "max"]].round(4).to_dict()}')

say('\nAgents: first courses against later ones (any later course: after loss to follow-up, hidden failure, relapse or recorded failure), largest |diff|')
for x in ['died_tb', 'lost', 'complete_cure', 'relapse', 'hidden', 'recorded_failure']:
    say(f'  {x:16s} {np.nanmax(np.abs(ag[f"first_{x}"] - ag[f"later_{x}"])):.4f} (later courses per case: {int(ag.later_starts.min()):,}–{int(ag.later_starts.max()):,})')
say(f'\nCourses still running at the end ÷ starts, largest: {(ok.on_tx_end/ok.starts).max():.1e}; never-treated people outside the starting state, largest: {ok.never_not_started.max():.1e}')

st = pd.read_csv(here / 'cohort_states.csv')
say('\nEvery starting state (mid setting, 2014): final states, recorded failures, relapses, TB deaths on treatment, and the peak of any worse state')
say(st.to_string(index=False))
text = '\n'.join(lines)
print(text)
sc.savetext(here / 'cohort_summary.out', text)

# The figure: per-course differences from the closed form, by solver and output (every feasible case)
fig, ax = plt.subplots(figsize=(9, 4.5))
for j, s in enumerate(solvers):
    x = ok[ok.solver == s]
    for i, k in enumerate(outputs[:-1]):
        v = x[f'd_{k}'].abs().clip(lower=1e-9)
        ax.scatter(np.full(len(v), i) + (j - 1.5)*0.18, v, s=8, color=f'C{j}', label=s if i == 0 else None)
ax.set_yscale('log')
ax.set_xticks(range(len(outputs) - 1), outputs[:-1], rotation=30, ha='right')
ax.set_ylabel('|solver − closed form| (share of starts)')
ax.set_title('Exp 40 stage 1: one course\'s outcomes against the closed form (every feasible setting and year)')
ax.legend(frameon=False, fontsize=8)
fig.tight_layout()
fig.savefig(here / 'cohort.png', dpi=150)
