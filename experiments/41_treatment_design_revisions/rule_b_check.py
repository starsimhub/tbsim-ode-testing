"""
Exp 41, change 2: rule B (every track and phase at most sym_dead) with TB death on both tracks after month 2, in two parameterisations, on exp 40's draws.
1. mu0 = u x sym_dead_2024 as drawn, m x mu0 on both tracks after month 2, fail track + mu_f(t) solved from d.
2. Cure track mu0(t) in phase 1 and m x mu0(t) after, fail track r times the cure track, mu0(t) solved from d. Run from the repo root:

    v4/.venv/bin/python experiments/41_treatment_design_revisions/rule_b_check.py > experiments/41_treatment_design_revisions/rule_b_check.out
"""
import numpy as np, pandas as pd, sciris as sc
from scipy.optimize import brentq
df = pd.read_csv('experiments/41_treatment_design_revisions/kappa_check.csv')
post = sc.load('experiments/40_treatment_v12_build/sweep_posterior.obj'); runs = {r.i: r for r in post.runs if r is not None}
knots = [1999, 2003, 2014, 2023]; w = 1/6
f = df[[all(r[f'mu_f_{y}'] >= 0 for y in knots) for _, r in df.iterrows()]].copy()
rel_ok = ((f.relapse_12 >= 0.027) & (f.relapse_12 <= 0.135)).values
def sd(j, y): return float(np.interp(y, [1995, 2024], [runs[j].sym_dead_1995, runs[j].sym_dead_2024]))
def tbd(hc, hf, c, b, h):
    tot, Sc, Sf = 0.0, 1.0, 1.0
    for k in range(3):
        for share, S, hz in [(c, Sc, hc[k]), (1 - c, Sf, hf[k])]:
            lam = hz + b + h; tot += share*S*hz/lam*(1 - np.exp(-lam*w))
        Sc *= np.exp(-w*(hc[k] + b + h)); Sf *= np.exp(-w*(hf[k] + b + h))
    return tot
rng = np.random.default_rng(41)
f['m'] = rng.uniform(0, 1, len(f))
res = []
for _, r in f.iterrows():
    j = int(r.post); ok = True; ratio = []
    for y in knots:
        s, b, h, c, mu0 = sd(j, y), runs[j].bg[y], r[f'h_{y}'], r.c, r.mu0
        need = tbd([mu0, 0, 0], [mu0 + r[f'mu_f_{y}'], r[f'mu_f_{y}'], r[f'mu_f_{y}']], c, b, h) # TB deaths giving WHO's died share
        g = lambda x, m=r.m: tbd([mu0, m*mu0, m*mu0], [mu0 + x, m*mu0 + x, m*mu0 + x], c, b, h) - need
        top = s - mu0
        if top < 0 or g(0) > 0 or g(top) < 0: ok = False; ratio.append(np.nan); continue
        x = brentq(g, 0, top); ratio.append((mu0 + x)/s)
    res.append((ok, ratio))
f['okB'] = [o for o, _ in res]
print(f'rule B with m ~ U(0, 1), u as drawn: feasible at every knot {f.okB.mean():.1%} of draws, {f.okB[rel_ok].mean():.1%} where relapse fits')
for lo, hi in [(0, .2), (.2, .4), (.4, .6), (.6, .8), (.8, 1)]:
    s_ = (f.m >= lo) & (f.m < hi); print(f'  m {lo:.1f}-{hi:.1f}: {f.okB[s_].mean():.0%}', end='')
print()
for lo, hi in [(0, .2), (.2, .4), (.4, .6), (.6, .8), (.8, 1)]:
    s_ = (f.u >= lo) & (f.u < hi); print(f'  u {lo:.1f}-{hi:.1f}: {f.okB[s_].mean():.0%}', end='')
print()
bad = f[~f.okB]
print('  why infeasible: m median', round(bad.m.median(), 2), 'u median', round(bad.u.median(), 2))
r23 = np.array([x[3] for _, x in res]); print('  fail-track hazard / sym_dead in 2023 where feasible: median', round(np.nanmedian(r23[f.okB.values]), 2))

# Reparameterised B: cure track mu0(t) in phase 1, m*mu0(t) after; fail track r times the cure track's hazard; mu0(t) solved from d; rule r*mu0 <= sym_dead
f['r'] = rng.uniform(1, 3, len(f))
okR, rr = [], []
for _, r in f.iterrows():
    j = int(r.post); ok = True; x23 = np.nan
    for y in knots:
        s, b, h, c = sd(j, y), runs[j].bg[y], r[f'h_{y}'], r.c
        need = tbd([r.mu0, 0, 0], [r.mu0 + r[f'mu_f_{y}'], r[f'mu_f_{y}'], r[f'mu_f_{y}']], c, b, h)
        g = lambda x: tbd([x, r.m*x, r.m*x], [r.r*x, r.r*r.m*x, r.r*r.m*x], c, b, h) - need
        x = brentq(g, 0, 50)
        if r.r*x > s: ok = False
        if y == 2023: x23 = x/s
    okR.append(ok); rr.append(x23)
f['okR'] = okR; f['mu0_23'] = rr
print(f'\nreparameterised B (m ~ U(0, 1), r ~ U(1, 3), mu0(t) solved): feasible {f.okR.mean():.1%}, {f.okR[rel_ok].mean():.1%} where relapse fits')
for col, edges in [('m', [0, .2, .4, .6, .8, 1]), ('r', [1, 1.4, 1.8, 2.2, 2.6, 3])]:
    print(f'  by {col}:', ', '.join(f'{lo:.1f}-{hi:.1f} {f.okR[(f[col] >= lo) & (f[col] < hi)].mean():.0%}' for lo, hi in zip(edges[:-1], edges[1:])))
print('  cure-track phase-1 hazard / sym_dead in 2023 (feasible): median', round(np.nanmedian(f.mu0_23[f.okR]), 2))
