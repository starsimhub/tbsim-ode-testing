"""
Exp 53, stage 0: the checks that must pass before anything is calibrated.

1. The Dirichlet likelihood against a closed form at known shares, and its failed marginal against the `recorded_failure` target it replaces.
2. The deaths rule holds in all three phases for every prior draw, confirming that phase 1 in 2024 binds and that mu_f's limit is exact.
3. A draw that only renames the solved values as parameters changes nothing: at points from exp 51's arm 3 posterior, giving mu_f and h
   reproduces solving for them.
4. Step halving: 2-month against 1-month steps, over every target.
5. What a second pass for the background death rate of people with symptomatic TB would change (exp 46's `bg_given=`).

Run: PYTHONPATH=v4:experiments/53_calibrated_treatment_inputs v4/.venv/bin/python experiments/53_calibrated_treatment_inputs/checks.py
"""
import sys
from pathlib import Path

import numpy as np
import sciris as sc
from scipy import stats
from scipy.special import gammaln

import tbode4
import exp53
from tbode4 import calib

here = Path(__file__).resolve().parent
n_points = 3     # Points from exp 51's arm 3 posterior, for checks 3-5
n_rule = 100_000 # Prior draws for the deaths rule


def dirichlet_logpdf(x, alpha):
    """ A Dirichlet's log density, written out: log G(sum a) - sum log G(a_k) + sum (a_k - 1) log x_k """
    x, alpha = np.asarray(x, dtype=float), np.asarray(alpha, dtype=float)
    return float(gammaln(alpha.sum()) - gammaln(alpha).sum() + ((alpha - 1)*np.log(x)).sum())


def check_dirichlet(log):
    """ 1. The Dirichlet term against the closed form, and its failed marginal against Beta(11, 2034) """
    tg = exp53.targets53()
    t = tg['recorded_outcomes']
    rng = np.random.default_rng(0)
    worst = 0.0
    for _ in range(2000):
        x = rng.dirichlet(np.ones(4))
        worst = max(worst, abs(calib.target_ll(t, x) - dirichlet_logpdf(x, t['alpha'])))
    log(f'  Dirichlet against the closed form, 2,000 random share vectors: largest absolute difference {worst:.3e}')
    m = calib.dirichlet_marginals(t)['recorded_failure']
    old = calib.targets['recorded_failure']
    a0, b0 = stats.beta(m['a'], m['b']), stats.beta(old['a'], old['b'])
    grid = np.linspace(*b0.ppf([0.005, 0.995]), 500) # The old target's central 99%: outside it both densities are negligible
    d = np.abs(stats.beta.logpdf(grid, m['a'], m['b']) - stats.beta.logpdf(grid, old['a'], old['b']))
    log(f"  Failed marginal Beta({m['a']:.1f}, {m['b']:.1f}) against the old Beta({old['a']}, {old['b']}): "
        f'means {a0.mean():.5f} and {b0.mean():.5f}, standard deviations {a0.std():.5f} and {b0.std():.5f}, '
        f'largest log-density difference over the old target\'s central 99% ({100*grid[0]:.2f}-{100*grid[-1]:.2f}%) {d.max():.3f}')
    renorm = calib.target_ll(t, [0.5, 0.5, 0.5, 0.5]) - calib.target_ll(t, [0.25, 0.25, 0.25, 0.25])
    log(f'  Renormalising: a vector scaled by 2 scores the same, difference {abs(renorm):.3e}')
    return sc.objdict(dirichlet_max_diff=worst, marginal_a=m['a'], marginal_b=m['b'], marginal_logpdf_max=float(d.max()))


def check_rule(log, n=n_rule):
    """ 2. The deaths rule over prior draws: never exceeded, and binding in phase 1 of 2024 """
    sp = exp53.Space53(2)
    w = tbode4.phase_lengths(0.5, 1/6, calib.model.h0)
    x = sp.from_unit(np.random.default_rng(0).random(len(sp.names)))
    nat, trend, tx = calib.to_pars(x)
    bgs = [float(tbode4.tb_death_on_treatment(tx.c, tx.mu0, tx.mu_f, 0.1, w, b).max()) for b in (0.0, 0.005, 0.05)]
    log(f'  The rule\'s margin is free of the background death rate: spread over bg = 0, 0.005, 0.05 is {np.ptp(bgs):.3e}')
    rng = np.random.default_rng(1)
    worst, where = -np.inf, None
    for _ in range(n):
        nat, trend, tx = calib.to_pars(sp.from_unit(rng.random(len(sp.names))))
        hk = sorted(tx.h_knots)
        for y in calib.model.knots:
            hy = float(np.interp(y, hk, [tx.h_knots[j] for j in hk]))
            m = tbode4.tb_death_on_treatment(tx.c, tx.mu0, tx.mu_f, hy, w, 0.005)/calib.sym_dead_at(trend, y)
            if m.max() > worst:
                worst, where = float(m.max()), (int(y), int(np.argmax(m)) + 1)
    log(f'  {n:,} prior draws x {len(calib.model.knots)} knots x 3 phases: largest margin {worst:.10f}, at year {where[0]} phase {where[1]}')
    log(f'  Rule never exceeded: {worst <= 1.0}')
    return sc.objdict(worst=worst, where=where, bg_spread=float(np.ptp(bgs)))


def posterior_points(n=n_points):
    """ Points from exp 51's arm 3 posterior, spread over its log-likelihood, with mu_f and h given as the solve returns them """
    d = sc.load(here.parent / '51_previously_treated_pre1995' / 'smc_arm3_seed1.obj')
    z, ll = np.atleast_2d(d.z), np.asarray(d.loglik)
    ok = np.flatnonzero(np.isfinite(ll))
    pick = ok[np.argsort(ll[ok])][np.linspace(0, len(ok) - 1, n).astype(int)] # Worst, middle, best of the finite points
    calib.set_arm(3)
    return [calib.Space(3).from_unit(z[i]) for i in pick], ll[pick]


def check_given(log, xs):
    """ 3. Giving the solved values changes nothing """
    jobs = [(i, x, {}) for i, x in enumerate(xs)]
    solved = calib.run_jobs(jobs, n=min(4, len(xs)), log_every=len(xs))
    xs2 = [dict(x, mu_f_knots=dict(r.solves.mu_f), h_knots=dict(r.solves.h)) for x, r in zip(xs, solved)]
    given = calib.run_jobs([(i, x, {}) for i, x in enumerate(xs2)], n=min(4, len(xs)), log_every=len(xs))
    rows = []
    for k, (a, b) in enumerate(zip(solved, given)):
        shared = [j for j in a.targets if j in b.targets]
        rel = max(abs(a.targets[j] - b.targets[j])/max(abs(a.targets[j]), 1e-300) for j in shared)
        rows.append(dict(point=k, loglik=a.loglik, d_loglik=abs(a.loglik - b.loglik), n_targets=len(shared), worst_rel=rel))
        log(f'  point {k}: {len(shared)} targets, largest relative difference {rel:.3e}, log-likelihood difference {abs(a.loglik - b.loglik):.3e}')
    return sc.objdict(rows=rows, solved=solved, xs2=xs2)


def check_steps(log, xs2):
    """ 4. Step halving, and 5. a second pass for the background death rate """
    out = []
    for k, x in enumerate(xs2):
        jobs = [(0, x, dict(h=calib.model.h0)), (1, x, dict(h=calib.model.h0/2)), (2, x, dict(passes=2))]
        base, half, twice = calib.run_jobs(jobs, n=3, log_every=3)

        def rel(r):
            d = {j: abs(r.targets[j] - base.targets[j])/max(abs(base.targets[j]), 1e-300) for j in base.targets if j in r.targets}
            k = max(d, key=d.get)
            return d[k], k

        (sr, sk), (br, bk) = rel(half), rel(twice)
        out.append(dict(point=k, step_rel=sr, step_worst=sk, step_dll=abs(half.loglik - base.loglik), bg_rel=br, bg_worst=bk,
                        bg_dll=abs(twice.loglik - base.loglik)))
        log(f'  point {k}: halving the step moves targets by at most {100*sr:.3f}% ({sk}; log-likelihood {abs(half.loglik - base.loglik):.3f}); '
            f'a second pass for bg by at most {100*br:.3f}% ({bk}; log-likelihood {abs(twice.loglik - base.loglik):.3f})')
    return out


def main():
    lines = []

    def log(s=''):
        print(s, flush=True)
        lines.append(s)

    T = sc.timer()
    log('Exp 53, stage 0\n')
    log(f'Space: arm 1 {len(exp53.Space53(1).names)} parameters, arm 2 {len(exp53.Space53(2).names)}; targets {len(exp53.targets53())}\n')
    log('1. The Dirichlet likelihood')
    r1 = check_dirichlet(log)
    log('\n2. The deaths rule over prior draws')
    r2 = check_rule(log)
    xs, lls = posterior_points()
    log(f'\n3. Given values against solved, at {len(xs)} points from exp 51 arm 3 (log-likelihood {np.round(lls, 2).tolist()})')
    r3 = check_given(log, xs)
    log('\n4-5. Step halving, and a second pass for the background death rate')
    r45 = check_steps(log, r3.xs2)
    log(f'\nTotal {T.toc(output=True):.0f} s')
    (here / 'checks.out').write_text('\n'.join(lines) + '\n')
    sc.save(here / 'checks.obj', dict(dirichlet=r1, rule=r2, given=r3.rows, steps=r45, loglik=lls))
    tbode4.save_versions(here, 'v4')


if __name__ == '__main__':
    sys.exit(main())
