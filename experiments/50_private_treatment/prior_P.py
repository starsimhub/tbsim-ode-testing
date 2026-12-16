"""
Experiment 50, design: the prior on unnotified true-TB courses per notification, P(t), with exp 49's u_pre prior, Beta(29.7, 23.1), against arm 3's,
Beta(2, 2) on (0, 0.7); exp 49's posterior for reference. Saves prior_P.png, prior_P.csv and prior_P.obj (the draws). Run from the repo root:

    PYTHONPATH=v4 v4/.venv/bin/python experiments/50_private_treatment/prior_P.py
"""
import numpy as np
import pandas as pd
import sciris as sc
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from tbode4 import private

here = sc.thispath(__file__)
e49 = here.parent / '49_smc_v14'
x_u = 0.92 # Clinically diagnosed share of unnotified courses: tau(f) = 1 - x_u f (exp 48)
years = {'Before 2015': 2010.0, '2019': 2019.0, '2024 on': 2024.0}


def p_true(u_pre, r2019, r2024, f):
    """ Unnotified true-TB courses per notification, by period: P(t) = u(t) / (1 - u(t)), scaled by tau(f) / 0.45 (v14_schedules' p_scale), with
    u(t) at private.u_t's knots: u_pre before 2015, u_pre r2019 in 2019, u_pre r2019 r2024 from 2024 """
    tau = 1 - x_u*f
    u = {'Before 2015': u_pre, '2019': u_pre*r2019, '2024 on': u_pre*r2019*r2024}
    assert np.isclose(private.u_t(2019.0, 0.5, 0.4, 0.3), 0.5*0.4) and np.isclose(private.u_t(2024.0, 0.5, 0.4, 0.3), 0.5*0.4*0.3) and np.isclose(private.u_t(2010.0, 0.5, 0.4, 0.3), 0.5)
    return {k: tau/0.45*v/(1 - v) for k, v in u.items()}


def main(n=200_000, seed=50):
    rng = np.random.default_rng(seed)
    common = dict(r2019=rng.uniform(0.25, 0.7, n), r2024=rng.uniform(0, 1, n), f=rng.uniform(0, 0.9, n)) # Exp 49's priors
    D = sc.objdict(exp49_prior=p_true(rng.beta(29.7, 23.1, n), **common), arm3_prior=p_true(0.7*rng.beta(2, 2, n), **common)) # Arm 3: u_pre ~ Beta(2, 2) on (0, 0.7) (user, 2026-12-16)
    F = sc.load(e49 / 'summary_figdata_moved0.9999_max100.obj')
    th = {k: np.asarray(F.theta[k]) for k in ['u_pre', 'r2019', 'r2024', 'f']}
    D.exp49_posterior = p_true(**th)
    rows = []
    for name, d in D.items():
        for k, v in d.items():
            q = np.percentile(v, [2.5, 25, 50, 75, 97.5])
            rows.append(dict(distribution=name, period=k, p2_5=q[0], p25=q[1], median=q[2], p75=q[3], p97_5=q[4], share_below_half_exp49_median=np.nan))
    df = pd.DataFrame(rows)
    for k in years: # The survey's reading: about half exp 49's prior median contribution
        half = 0.5*np.median(D.exp49_prior[k])
        for name in D:
            df.loc[(df.distribution == name) & (df.period == k), 'share_below_half_exp49_median'] = np.mean(D[name][k] < half)
    df.to_csv(here / 'prior_P.csv', index=False)
    sc.save(here / 'prior_P.obj', D)

    style = dict(exp49_prior=('Exp 49 prior: u_pre ~ Beta(29.7, 23.1)', '#1f4e8c', '-'), arm3_prior=('Arm 3 prior: u_pre ~ 0.7 × Beta(2, 2)', '#c4620b', '-'),
                 exp49_posterior=('Exp 49 posterior', '0.35', '--'))
    fig, axs = plt.subplots(1, 3, figsize=(15, 4.6), sharey=False)
    bins = np.linspace(0, 3.5, 71)
    for ax, k in zip(axs, years):
        for name, (lab, c, ls) in style.items():
            v = D[name][k]
            h, e = np.histogram(v, bins=bins) # Density per unit of P over all draws; those above 3.5 aren't drawn (their share is in the title)
            ax.plot(0.5*(e[1:] + e[:-1]), h/(len(v)*np.diff(e)), color=c, ls=ls, lw=2, label=lab)
        tail = {nm: 100*np.mean(D[nm][k] > bins[-1]) for nm in style}
        note = f"\nAbove 3.5, not shown: exp 49 prior {tail['exp49_prior']:.1f}%, arm 3 prior {tail['arm3_prior']:.1f}%" if max(tail.values()) >= 0.05 else ''
        ax.set_title(f'{k}{note}', fontsize=10)
        ax.set_xlabel('Unnotified true-TB courses per notification, P')
        ax.set_yticks([])
        ax.set_xlim(0, bins[-1])
        ax.grid(axis='x', alpha=0.3)
    axs[0].set_ylabel('Density')
    axs[0].legend(fontsize=9, frameon=False)
    fig.suptitle('Prior on unnotified true-TB courses per notification, P(t) = τ(f)/0.45 × u(t)/(1 − u(t)): exp 49\'s u_pre prior against arm 3\'s\n'
                 'Both with exp 49\'s priors on r2019 U(0.25, 0.7), r2024 U(0, 1) and f U(0, 0.9)', fontsize=10)
    fig.tight_layout()
    fig.savefig(here / 'prior_P.png', dpi=120)
    print(df.to_string(index=False, float_format=lambda v: f'{v:.3g}'))


if __name__ == '__main__':
    main()
