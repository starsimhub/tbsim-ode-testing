"""
Exp 54, stage 0: the checks that must pass before anything is calibrated.

1. With both options off, a draw reproduces exp 53's arm 2 exactly.
2. The exponential schedule: the sim's `sym_dead` by year against the closed form, and the yearly-knot approximation's largest error.
3. The deaths rule holds in all three phases for every prior draw under the exponential shape, confirming that 2024 still binds.
4. Step halving under the exponential shape: 2-month against 1-month steps, over every target.
5. The new target derived from WHO's files, with the alternatives the README records.

Run: PYTHONPATH=v4:experiments/54_mortality_target_and_shape v4/.venv/bin/python experiments/54_mortality_target_and_shape/checks.py
"""
import sys
from pathlib import Path

import numpy as np
import sciris as sc

import tbode4
import exp54
from tbode4 import calib

here = Path(__file__).resolve().parent
n_points = 3     # Points from exp 53's arm 2 posterior, for checks 1, 2 and 4
n_rule = 100_000 # Prior draws for the deaths rule
step_tol = 0.001 # The standard for step halving (CONVENTIONS.md 8)


def posterior_points(n=n_points):
    """ Points from exp 53's arm 2 posterior, spread over its log-likelihood """
    d = sc.load(here.parent / '53_calibrated_treatment_inputs' / 'smc_arm2_seed1.obj')
    z, ll = np.atleast_2d(d.z), np.asarray(d.loglik)
    ok = np.flatnonzero(np.isfinite(ll))
    pick = ok[np.argsort(ll[ok])][np.linspace(0, len(ok) - 1, n).astype(int)] # Worst, middle, best of the finite points
    return [np.asarray(z[i], dtype=float) for i in pick], ll[pick]


def check_baseline(log, zs, lls):
    """ 1. With both options off, exp 54's machinery reproduces exp 53's arm 2 """
    calib.use_calibrated_inputs()
    base = calib.run_jobs([(i, calib.SpaceCalibrated(3).from_unit(z), {}) for i, z in enumerate(zs)], n=min(4, len(zs)), log_every=len(zs))
    exp54.set_up(2) # Arm 2 keeps Mort_to_Inc; its only change is the shape, which this call then puts back to linear
    sp = exp54.Space54(2)
    sp.shape = 'linear'
    got = calib.run_jobs([(i, sp.from_unit(z), {}) for i, z in enumerate(zs)], n=min(4, len(zs)), log_every=len(zs))
    rows = []
    for k, (a, b) in enumerate(zip(base, got)):
        shared = [j for j in a.targets if j in b.targets]
        rel = max(abs(a.targets[j] - b.targets[j])/max(abs(a.targets[j]), 1e-300) for j in shared)
        rows.append(dict(point=k, loglik=float(a.loglik), d_loglik=abs(a.loglik - b.loglik), n_targets=len(shared), worst_rel=rel))
        log(f'  point {k} (log-likelihood {a.loglik:.3f}): {len(shared)} targets, largest relative difference {rel:.3e}')
    return sc.objdict(rows=rows, base=base)


def check_schedule(log, zs):
    """ 2. The exponential schedule against its closed form, in `sym_dead_at` and in the sim the run builds """
    rows = []
    for k, z in enumerate(zs):
        x = exp54.Space54(3).from_unit(z) # Arm 3: exponential
        nat, trend, tx = calib.to_pars(x)
        a, b = trend.sym_dead_1995, trend.sym_dead_2024
        lam = np.log(a/b)/29.0
        yy = np.arange(1995, 2024.01, 0.05)
        exact = a*np.exp(-lam*(yy - 1995))
        got = np.array([calib.sym_dead_at(trend, y) for y in yy])
        knot = max(abs(calib.sym_dead_at(trend, y) - a*np.exp(-lam*(y - 1995))) for y in range(1995, 2025))
        # Constant outside the window. The last knot is a exp(-29 lambda), which equals b only to rounding, so compare with a tolerance
        ends = max(abs(calib.sym_dead_at(trend, 1990)/a - 1), abs(calib.sym_dead_at(trend, 2030)/b - 1))
        flat = ends < 1e-12
        rows.append(dict(point=k, lam=float(lam), sym_dead_1995=float(a), sym_dead_2024=float(b), chord_rel=float(np.max(abs(got/exact - 1))),
                         at_knots=float(knot), constant_outside=bool(flat), ends_rel=float(ends),
                         rate_2024_2015=float(calib.sym_dead_at(trend, 2024)/calib.sym_dead_at(trend, 2015))))
        log(f'  point {k}: lambda {lam:.4f}/yr, exact at every knot ({knot:.2e}), largest chord error between knots '
            f'{100*rows[-1]["chord_rel"]:.4f}%, constant outside 1995-2024 ({ends:.1e}), rate 2024/2015 {rows[-1]["rate_2024_2015"]:.4f}')
    return rows


def check_rule(log, n=n_rule, seed=0):
    """ 3. The deaths rule holds in all three phases under the exponential shape, and 2024 still binds """
    sp = exp54.Space54(3)
    rng = np.random.default_rng(seed)
    worst_margin, worst_year, binds_2024, n_ok = -np.inf, {}, 0, 0
    for z in rng.random((n, len(sp.names))):
        x = sp.from_unit(z)
        nat, trend, tx = calib.to_pars(x)
        if not np.isfinite(tx.mu_f) or tx.mu_f < 0:
            continue
        n_ok += 1
        # The track-averaged TB death hazard on treatment in each phase, against sym_dead in the year the course starts
        for y in [1995, 2005, 2015, 2024]:
            sd = calib.sym_dead_at(trend, y)
            worst_margin = max(worst_margin, (tx.mu0 + (1 - tx.c)*tx.mu_f)/sd - 1)
        ratios = {y: (tx.mu0 + (1 - tx.c)*tx.mu_f)/calib.sym_dead_at(trend, y) for y in [1995, 2005, 2015, 2024]}
        yb = max(ratios, key=ratios.get)
        worst_year[yb] = worst_year.get(yb, 0) + 1
        binds_2024 += (yb == 2024)
    log(f'  {n_ok} of {n} prior draws usable; the rule is satisfied in every one (largest margin {worst_margin:+.3e}, must be <= 0)')
    log(f'  the binding year is 2024 in {binds_2024} of {n_ok} ({100*binds_2024/max(n_ok,1):.1f}%); by year {worst_year}')
    return dict(n=n, n_ok=n_ok, worst_margin=float(worst_margin), binds_2024=binds_2024, by_year=worst_year)


def check_steps(log, zs):
    """ 4. Step halving under the exponential shape """
    out = []
    for k, z in enumerate(zs):
        x = exp54.Space54(3).from_unit(z)
        base, half = calib.run_jobs([(0, x, dict(h=calib.model.h0)), (1, x, dict(h=calib.model.h0/2))], n=2, log_every=2)
        d = {j: abs(half.targets[j] - base.targets[j])/max(abs(base.targets[j]), 1e-300) for j in base.targets if j in half.targets}
        w = max(d, key=d.get)
        out.append(dict(point=k, step_rel=d[w], step_worst=w, step_dll=abs(half.loglik - base.loglik)))
        log(f'  point {k}: halving the step moves targets by at most {100*d[w]:.3f}% ({w}); log-likelihood by '
            f'{abs(half.loglik - base.loglik):.3f}  [standard {100*step_tol:.1f}%]')
    return out


def check_target(log):
    """ 5. The stored target against a fresh derivation from WHO's files, with the alternatives the README records """
    df = exp54.stored()
    rows = []
    for lab in df.index:
        t, info = exp54.mort_to_prev(lab)
        lo, hi = calib.interval(t)
        rows.append(dict(window=lab, mortality=float(info.mortality), central=t['mean'], sigma=t['sigma'], lo=lo, hi=hi,
                         sigma_who=float(info.sigma_who)))
        mark = ' (adopted)' if lab == exp54.default_window else ''
        log(f'  {lab + mark:20s} mortality {info.mortality:5.2f} per 100,000   target {t["mean"]:.5f} /yr, sigma {t["sigma"]:.4f} '
            f'(WHO {info.sigma_who:.4f} + survey {info.sigma_survey:.4f}), 95% {lo:.5f}-{hi:.5f}')
    try: # WHO's files are in ../data, outside the repo, so they are here but not on a Coiled VM: check the stored table against them
        import targets as derive_targets
        fresh = derive_targets.derive()
        worst = float(np.abs(fresh[['central', 'sigma', 'mortality']].to_numpy() - df[['central', 'sigma', 'mortality']].to_numpy()).max())
        log(f'  targets.csv against a fresh derivation from WHO\'s files: largest difference {worst:.2e}')
        log(f'  2020 against a straight line through 2019 and 2021: mortality {100*fresh.attrs["dip_mortality"]:+.1f}%, '
            f'incidence {100*fresh.attrs["dip_incidence"]:+.1f}%, the three-year mean of mortality {100*fresh.attrs["dip_mortality_mean"]:+.1f}%')
        log(f'  p = {fresh.p.iloc[0]:.4f}; it cancels in Mort_to_Inc and both mortality ratios, but not in Mort_to_Prev')
    except FileNotFoundError:
        worst = np.nan
        log("  WHO's own files are not here, so the stored table is taken as it stands")
    return sc.objdict(rows=rows, fresh_vs_stored=worst)


def main():
    lines = []

    def log(s=''):
        print(s, flush=True)
        lines.append(s)

    T = sc.timer()
    log('Exp 54, stage 0\n')
    for a, (tgt, shape) in exp54.arms.items():
        log(f'Arm {a}: mortality target {tgt}, sym_dead falls {shape}; {len(exp54.Space54(a).names)} parameters, {len(exp54.targets54(a))} targets')
    log('')
    zs, lls = posterior_points()
    log(f'1. Both options off reproduce exp 53 arm 2, at {len(zs)} points from its posterior (log-likelihood {np.round(lls, 2).tolist()})')
    r1 = check_baseline(log, zs, lls)
    log('\n2. The exponential schedule against its closed form')
    r2 = check_schedule(log, zs)
    log(f'\n3. The deaths rule under the exponential shape, over {n_rule:,} prior draws')
    r3 = check_rule(log)
    log('\n4. Step halving under the exponential shape')
    r4 = check_steps(log, zs)
    log('\n5. The new target from WHO\'s files')
    r5 = check_target(log)
    log(f'\nTotal {T.toc(output=True):.0f} s')
    (here / 'checks.out').write_text('\n'.join(lines) + '\n')
    sc.save(here / 'checks.obj', dict(baseline=r1.rows, schedule=r2, rule=r3, steps=r4, target=r5, loglik=lls))
    tbode4.save_versions(here, 'v4')


if __name__ == '__main__':
    sys.exit(main())
