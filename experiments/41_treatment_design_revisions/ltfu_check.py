"""
Exp 41, change 2: under rule A, does halving loss to follow-up raise TB deaths among people starting on the fail track, over 3 years with retreatment?
A rough individual simulation (daily steps): untreated symptomatic TB has only TB death, background death and treatment at coverage 0.53
(no natural recovery, no transmission). Two draws where relapse fits, at the median and 90th percentile of mu_f / sym_dead. Run from the repo root:

    v4/.venv/bin/python experiments/41_treatment_design_revisions/ltfu_check.py > experiments/41_treatment_design_revisions/ltfu_check.out
"""
import numpy as np, pandas as pd, sciris as sc
import tbode4
df = pd.read_csv('experiments/41_treatment_design_revisions/kappa_check.csv')
post = sc.load('experiments/40_treatment_v12_build/sweep_posterior.obj'); runs = {r.i: r for r in post.runs if r is not None}
q = np.asarray(tbode4.q_phases(2.5, tbode4.phase_lengths(0.5, 1/6, 1/12)), dtype=float); hl = 3.5/12
rel = df[(df.relapse_12 >= 0.027) & (df.relapse_12 <= 0.135) & (df.mu_f_2023 >= 0)].copy()
def sd(j, y): return float(np.interp(y, [1995, 2024], [runs[j].sym_dead_1995, runs[j].sym_dead_2024]))
rel['ratio'] = [r.mu_f_2023/sd(int(r.post), 2023) for _, r in rel.iterrows()]
def sim(r, y, hscale, n=200_000, years=3, dt=1/365, seed=0, theta=-np.log(1-0.53)):
    rng = np.random.default_rng(seed)
    s, b = sd(int(r.post), y), runs[int(r.post)].bg[y]
    c, mu0, muf, h, sig, kap = r.c, r.mu0, r[f'mu_f_{y}'], r[f'h_{y}']*hscale, r.sigma, min(max(r.kappa_free, 0), 1)
    # state: 0 sym, 1 tx, 2 relapsing, 3 cured, 4 dead TB, 5 dead bg
    st = np.ones(n, int); fail = np.ones(n, bool); t_on = np.zeros(n)  # everyone starts on the fail track
    first_fail = np.ones(n, bool)
    for _ in range(int(years/dt)):
        u = rng.random(n)
        on = st == 1; k = np.minimum((t_on/(1/6)).astype(int), 2)
        mu = np.where(fail, muf + np.where(k == 0, mu0, 0), np.where(k == 0, mu0, 0))
        haz = np.where(st == 0, s + theta + b, np.where(on, mu + b + h, np.where(st == 2, np.log(2)/hl + b, 0)))
        ev = u < 1 - np.exp(-haz*dt)
        v = rng.random(n)*haz # which event
        # sym
        i = ev & (st == 0); d_tb = i & (v < s); d_bg = i & (v >= s) & (v < s + b); start = i & (v >= s + b)
        st[d_tb] = 4; st[d_bg] = 5; st[start] = 1; t_on[start] = 0; fail[start] = rng.random(start.sum()) >= c
        # on treatment
        i = ev & on; d_tb = i & (v < mu); d_bg = i & (v >= mu) & (v < mu + b); lost = i & (v >= mu + b)
        st[d_tb] = 4; st[d_bg] = 5
        cured_l = lost & ~fail & (rng.random(n) < q[k]); st[cured_l] = 3; st[lost & ~cured_l] = 0
        # relapsing
        i = ev & (st == 2); st[i & (v < np.log(2)/hl)] = 0; st[i & (v >= np.log(2)/hl)] = 5
        # completion
        t_on[st == 1] += dt
        done = (st == 1) & (t_on >= 0.5 - 1e-9)
        st[done & ~fail] = 3
        x = rng.random(n); df_ = done & fail
        st[df_ & (x < sig)] = 2; st[df_ & (x >= sig) & (x < sig + (1-sig)*kap)] = 0
        rs = df_ & (x >= sig + (1-sig)*kap); t_on[rs] = 0; fail[rs] = rng.random(rs.sum()) >= c  # restart at once
    return (st == 4).mean()
pick = rel.iloc[(rel.ratio - rel.ratio.median()).abs().argsort()[:1]].iloc[0]
hi = rel.iloc[(rel.ratio - rel.ratio.quantile(0.9)).abs().argsort()[:1]].iloc[0]
for name, r in [('median mu_f/sym_dead', pick), ('90th pct mu_f/sym_dead', hi)]:
    for y in [1999, 2023]:
        a, bb = sim(r, y, 1.0), sim(r, y, 0.5)
        print(f'{name} draw {int(r.draw)} (c {r.c:.2f}, mu_f/sd {r[f"mu_f_{y}"]/sd(int(r.post), y):.2f}), {y}, h {r[f"h_{y}"]:.2f}: TB deaths within 3 y per fail-track start {a:.4f} -> {bb:.4f} with h halved ({bb-a:+.4f})')
