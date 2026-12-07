"""
Exp 41, change 2's evidence: the deaths rule judged per track and phase (v12) against the same rule averaged over the two tracks, as for a person
starting treatment, whose track isn't known. Reads exp 40's solves via kappa_check.csv (run kappa_check.py first) and sweep_posterior.obj.

    v4/.venv/bin/python experiments/41_treatment_design_revisions/deaths_check.py > experiments/41_treatment_design_revisions/deaths_check.out
"""
import numpy as np
import pandas as pd
import sciris as sc

here = sc.thispath(__file__)
df = pd.read_csv(here / 'kappa_check.csv')
post = sc.load(here.parents[0] / '40_treatment_v12_build' / 'sweep_posterior.obj'); runs = {r.i: r for r in post.runs if r is not None}
w = 1/6; knots = [1999, 2003, 2014, 2023]
sd = lambda j, y: float(np.interp(y, [1995, 2024], [runs[j].sym_dead_1995, runs[j].sym_dead_2024]))
f = df[df.feasible | (df.kappa > 1)].copy() # every draw with mu_f >= 0 (kappa no longer rejects)
f = f[[all(r[f'mu_f_{y}'] >= 0 for y in knots) for _, r in f.iterrows()]]
rel_ok = (f.relapse_12 >= 0.027) & (f.relapse_12 <= 0.135)
out = {}
for y in knots:
    sdy = f.post.map(lambda j: sd(j, y)); b = f.post.map(lambda j: runs[j].bg[y])
    c, mu0, muf, h = f.c, f.mu0, f[f'mu_f_{y}'], f[f'h_{y}']
    # survival to the start of each phase, by track
    hz_c = [mu0, 0*mu0, 0*mu0]; hz_f = [mu0 + muf, muf, muf]
    Sc, Sf = 1.0, 1.0; ok_phase = np.ones(len(f), bool); worst = np.zeros(len(f))
    for k in range(3):
        avg = (c*Sc*hz_c[k] + (1-c)*Sf*hz_f[k])/(c*Sc + (1-c)*Sf) # TB death hazard among those on treatment, averaged over tracks
        worst = np.maximum(worst, avg/sdy); ok_phase &= (avg <= sdy)
        Sc = Sc*np.exp(-w*(hz_c[k] + b + h)); Sf = Sf*np.exp(-w*(hz_f[k] + b + h))
    # course level: TB deaths per start over the course <= untreated TB deaths over 6 months (sym_dead competing with background only)
    tb_died = 0.0; Sc, Sf = 1.0, 1.0
    for k in range(3):
        for share, S, hz in [(c, Sc, hz_c[k]), (1-c, Sf, hz_f[k])]:
            lam = hz + b + h; tb_died = tb_died + share*S*hz/lam*(1 - np.exp(-lam*w))
        Sc = Sc*np.exp(-w*(hz_c[k] + b + h)); Sf = Sf*np.exp(-w*(hz_f[k] + b + h))
    untreated = sdy/(sdy + b)*(1 - np.exp(-(sdy + b)*0.5))
    out[y] = (ok_phase, worst, tb_died <= untreated, tb_died/untreated, (mu0 <= sdy) & (mu0 + muf <= sdy))
allk = lambda i: np.all([out[y][i] for y in knots], axis=0)
ph, co, tr = allk(0), allk(2), allk(4)
print(f'draws (mu_f >= 0, any kappa): {len(f)}; meeting the relapse target: {rel_ok.sum()}')
for name, m in [('per track and phase (v12 rule)', tr), ('per phase, averaged over tracks', ph), ('over the course, per start', co)]:
    print(f'  {name}: holds at every knot in {m.mean():.1%} of draws, {m[rel_ok].mean():.1%} where relapse fits')
for y in knots:
    print(f'  {y}: worst phase hazard averaged over tracks / sym_dead, median {np.median(out[y][1]):.2f}, 95th pct {np.percentile(out[y][1],95):.2f}, max {out[y][1].max():.2f}; course TB deaths / untreated median {np.median(out[y][3]):.2f}')
bad = ~ph
print('  where the per-phase average rule fails: u median', round(f.u[bad].median(),2), 'alpha median', round(f.alpha[bad].median(),2), ' (all draws: u', round(f.u.median(),2), 'alpha', round(f.alpha.median(),2), ')')

# Under the averaged rule, does staying on the fail track (not being lost) raise a fail-track person's hazard above untreated?
print('\nWhere relapse fits: mu_f > sym_dead (so retention on the fail track raises its TB death hazard above untreated)')
for y in knots:
    sdy = f.post.map(lambda j: sd(j, y))
    print(f'  {y}: {np.mean(f[rel_ok][f"mu_f_{y}"] > sdy[rel_ok]):.0%} of draws; mu_f ÷ sym_dead median {np.median(f[rel_ok][f"mu_f_{y}"]/sdy[rel_ok]):.2f}')

# The per-track rule if the cure track can also die of TB after month 2: TB deaths needed against the most possible with every hazard = sym_dead
def tb_deaths(hz_c, hz_f, c, b, h):
    tot, Sc, Sf = 0.0, 1.0, 1.0
    for k in range(3):
        for share, S, hz in [(c, Sc, hz_c[k]), (1 - c, Sf, hz_f[k])]:
            lam = hz + b + h
            tot = tot + share*S*hz/lam*(1 - np.exp(-lam*w))
        Sc = Sc*np.exp(-w*(hz_c[k] + b + h)); Sf = Sf*np.exp(-w*(hz_f[k] + b + h))
    return tot

print('\nPer-track rule with TB death on the cure track in every phase: TB deaths needed ÷ the most possible with every hazard at sym_dead')
feas = np.ones(len(f), bool)
for y in knots:
    sdy = f.post.map(lambda j: sd(j, y)).values; b = f.post.map(lambda j: runs[j].bg[y]).values
    c, mu0, muf, h = f.c.values, f.mu0.values, f[f'mu_f_{y}'].values, f[f'h_{y}'].values
    need = tb_deaths([mu0, 0*mu0, 0*mu0], [mu0 + muf, muf, muf], c, b, h)
    cap = tb_deaths([sdy]*3, [sdy]*3, c, b, h)
    late = tb_deaths([mu0, sdy, sdy], [mu0, sdy, sdy], c, b, h) # mu0 as drawn in phase 1, sym_dead in phases 2–3 on both tracks
    feas &= need <= late
    print(f'  {y}: median {np.median(need/cap):.2f}, max {np.max(need/cap):.2f}; reachable with mu0 as drawn and phases 2–3 at sym_dead in {np.mean(need <= late):.1%} of draws')
print(f'  reachable at every knot: {feas.mean():.1%} of draws ({feas[rel_ok].mean():.1%} where relapse fits)')
