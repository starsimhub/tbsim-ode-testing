"""
Exp 55 arm 2, stage 0: the checks that must pass before anything is calibrated.

Arm 2 makes the two calibrated coverage knots name C, the annual coverage of symptomatic TB by courses of every kind that reach people who
really have TB, and derives the notified rate from it; everything else of the adopted model is untouched.

1. With the option off, a draw reproduces exp 54's arm 3 exactly, at three points from its posterior.
2. The schedule against its closed form at the knots, and over prior draws: total coverage never falls once pre-1995 private treatment has
   faded out, the derived notified rate is positive everywhere and never exceeds the total, so no draw is refused.
3. The same model, differently shaped: v14's relation between notified and unnotified courses holds identically, and mapping exp 54's
   parameters to their equivalents here reproduces its rates exactly in 2010 and 2024, differing between them.
4. The deaths rule still holds by construction, so no draw is rejected for it.
5. Step halving at three posterior points: 2-month against 1-month steps, over every target.

Run: PYTHONPATH=v4:experiments/55_treatment_parameters_and_coverage v4/.venv/bin/python experiments/55_treatment_parameters_and_coverage/checks2.py
"""
import sys
from pathlib import Path

import numpy as np
import sciris as sc

import tbode4
import exp55
from checks import check_baseline, posterior_points, grid, n_points, step_tol
from tbode4 import calib

here = Path(__file__).resolve().parent
n_prior = 100_000 # Prior draws for the closed-form and deaths-rule checks
n_paths = 5_000   # Prior draws for the checks that build the whole schedule, which is slower
faded = 2005.0    # Pre-1995 private treatment has faded out by here, so the curve the knots name is the whole of it from then on
periods = [(1995, 2005, 'pre-1995 private treatment fading out, outside the knots'), (2005, 2010, 'coverage interpolated as a total'),
           (2010, 2015, 'the same, between the knots'), (2015, 2019, 'u falling, so notifications take a larger share of the total'),
           (2019, 2024, 'the same'), (2024, 2041, 'constant total, with over-detection still drifting')]


def check_shape(log, n=n_prior, n_real=n_paths, seed=10):
    """ 2. The knots against their closed form, and over prior draws: total coverage never falls after `faded`, and theta stays in (0, total] """
    sp = exp55.space55_arm2()
    rng = np.random.default_rng(seed)
    worst_knot, falls_after, theta_bad, falls_early, notified_falls, worst_notified_fall, n_real_done = 0.0, 0, 0, 0, 0, 0.0, 0
    worst_drawdown = 0.0 # The largest peak-to-trough fall in notified coverage within a draw
    late, early = (grid >= faded), (grid >= 1995) & (grid <= faded)
    for j, z in enumerate(rng.random((n, len(sp.names)))):
        x = sp.from_unit(z)
        tr = calib.true_coverage(x)
        worst_knot = max(worst_knot, max(abs(float(tbode4.private.coverage_t(y, tr.t2010, tr.t2024)) - v)
                                         for y, v in [(1990.0, 0.0), (1994.9, 0.0), (2010.0, tr.t2010), (2024.0, tr.t2024), (2041.0, tr.t2024)]))
        if j >= n_real:
            continue
        n_real_done += 1
        s = exp55.rates_of(x, grid)
        tot, th = s.theta + s.unnotified, s.theta
        falls_after += int(np.min(np.diff(tot[late])) < -1e-12)
        falls_early += int(np.min(np.diff(tot[early])) < -1e-12)
        theta_bad += int(np.min(th[grid >= 1995]) < 0 or np.max((th - tot)[grid >= 1995]) > 1e-12)
        a = th[grid >= 1995]
        d = np.diff(a)
        if np.min(d) < -1e-12:
            notified_falls += 1
            worst_notified_fall = max(worst_notified_fall, float(-np.min(d)/max(np.max(th), 1e-300)))
            peak = np.maximum.accumulate(a)
            worst_drawdown = max(worst_drawdown, float(np.max(1 - a/np.where(peak > 0, peak, np.nan))))
    log(f'  {n:,} prior draws: total coverage at its two knots against the closed form, largest difference {worst_knot:.2e}')
    log(f'  {n_real_done:,} draws with the whole schedule built:')
    log(f'    total coverage falls somewhere from {faded:.0f} on in {falls_after} of {n_real_done:,} (it cannot: the 2010 knot is a fraction of the 2024 one)')
    log(f'    the derived notified rate is negative or above the total in {theta_bad} of {n_real_done:,} (it cannot: it is the total over 1 + a '
        'positive multiplier), so no draw is refused')
    log(f'    total coverage falls somewhere over 1995-{faded:.0f} in {falls_early} of {n_real_done:,}: pre-1995 private treatment fades out there '
        'and sits outside the knots, which is the dip arm 1 showed is not an artefact')
    log(f'    notified coverage falls somewhere in {notified_falls} of {n_real_done:,} draws, by at most {100*worst_notified_fall:.4f}% of its peak '
        f'in one grid step and {100*worst_drawdown:.3f}% from peak to trough within a draw: it is derived, so it gives way where over-detection '
        'rises faster than the total')
    return dict(n=n, n_real=n_real_done, worst_knot=float(worst_knot), falls_after=falls_after, falls_early=falls_early, theta_bad=theta_bad,
                notified_falls=notified_falls, worst_notified_fall=float(worst_notified_fall), worst_drawdown=float(worst_drawdown))


def check_same_model(log, zs, n=200, seed=11):
    """ 3. v14's relation between the two rates is untouched, and the two parameterisations agree exactly at the knots they share """
    sp = exp55.space55_arm2()
    rng = np.random.default_rng(seed)
    worst_rel, worst_tot = 0.0, 0.0
    t = grid[(grid >= faded) & (grid <= 2041)]
    for z in rng.random((n, len(sp.names))):
        x = sp.from_unit(z)
        s = exp55.schedule_of(x)
        tr = calib.true_coverage(x)
        p_scale = (1 - x['x_u']*x['f'])/0.45
        u, od, theta, unn = s.u(t), s.od(t), s.theta(t), np.asarray(s.unnotified(t), dtype=float)
        worst_rel = max(worst_rel, float(np.max(np.abs(unn/(p_scale*(u/(1 - u))*(1 + od)*theta) - 1))))         # v14's relation
        C = -np.log1p(-tbode4.private.coverage_t(t, tr.t2010, tr.t2024))
        worst_tot = max(worst_tot, float(np.max(np.abs((theta + unn)/C - 1))))                                   # The knots name the total
    log(f'  over {n} prior draws, from {faded:.0f} on: unnotified = p_scale P (1 + od) theta to {worst_rel:.2e}, and notified + unnotified is the '
        f'curve the knots name to {worst_tot:.2e}')
    sp54 = calib.SpaceCalibrated(3, shape='exponential')
    rows = []
    for j, z in enumerate(zs):
        x54 = sp54.from_unit(z)
        zz, eq = exp55.as_point2(x54, sp)
        x2 = sp.from_unit(zz)
        a, b = exp55.rates_of(x54, grid), exp55.rates_of(x2, grid)
        at = lambda arr, y: float(arr[int(np.argmin(np.abs(grid - y)))])
        knots = {f'{lab} {y:.0f}': abs(at(getattr(b, key), y) - at(getattr(a, key), y))/max(at(getattr(a, key), y), 1e-300)
                 for y, key, lab in [(2010.0, 'theta', 'notified'), (2010.0, 'unnotified', 'unnotified'),
                                     (2024.0, 'theta', 'notified'), (2024.0, 'unnotified', 'unnotified')]}
        clipped = [k for k in eq if eq[k] > (1.0 if k.endswith('_frac') else exp55.true_prior.tx_true_2024[2])]
        log(f'  point {j}: equivalent values ' + ', '.join(f'{k} {v:.4f}' for k, v in eq.items()) + (f'  [clipped: {clipped}]' if clipped else ''))
        log('    at the shared knots: ' + ', '.join(f'{k} {100*v:.3e}%' for k, v in knots.items()))
        for lo, hi, why in periods:
            m = (grid >= lo) & (grid <= hi)
            rel = lambda key: float(np.max(np.abs(getattr(b, key)[m] - getattr(a, key)[m])/np.maximum(np.abs(getattr(a, key)[m]), 1e-12)))
            rows.append(dict(point=j, lo=lo, hi=hi, why=why, theta=rel('theta'), unnotified=rel('unnotified')))
            log(f'    {lo}-{hi}: notified {100*rows[-1]["theta"]:8.3f}%, unnotified {100*rows[-1]["unnotified"]:8.3f}%   ({why})')
    return sc.objdict(relation=float(worst_rel), total=float(worst_tot), rows=rows)


def check_rule(log, n=n_prior, seed=12):
    """ 4. The deaths rule holds by construction: mu_f is a fraction of its limit, which the coverage change does not touch """
    sp = exp55.space55_arm2()
    rng = np.random.default_rng(seed)
    worst, n_ok = -np.inf, 0
    for z in rng.random((n, len(sp.names))):
        x = sp.from_unit(z)
        nat, trend, tx = calib.to_pars(x)
        if not np.isfinite(tx.mu_f) or tx.mu_f < 0:
            continue
        n_ok += 1
        for y in [1995, 2005, 2015, 2024]:
            worst = max(worst, (tx.mu0 + (1 - tx.c)*tx.mu_f)/calib.sym_dead_at(trend, y) - 1)
    log(f'  {n_ok:,} of {n:,} prior draws usable; the rule holds in every one (largest margin {worst:+.3e}, must be <= 0)')
    return dict(n=n, n_ok=n_ok, worst_margin=float(worst))


def check_steps(log, zs):
    """ 5. Step halving at the equivalent of exp 54's posterior points """
    sp, sp54 = exp55.space55_arm2(), calib.SpaceCalibrated(3, shape='exponential')
    out = []
    for k, z in enumerate(zs):
        x = sp.from_unit(exp55.as_point2(sp54.from_unit(z), sp)[0])
        base, half = calib.run_jobs([(0, x, dict(h=calib.model.h0)), (1, x, dict(h=calib.model.h0/2))], n=2, log_every=2)
        if base.status != 'ok' or half.status != 'ok':
            log(f'  point {k}: {base.status} / {half.status}')
            continue
        d = {j: abs(half.targets[j] - base.targets[j])/max(abs(base.targets[j]), 1e-300) for j in base.targets if j in half.targets}
        w = max(d, key=d.get)
        out.append(dict(point=k, step_rel=d[w], step_worst=w, step_dll=abs(half.loglik - base.loglik)))
        log(f'  point {k}: halving the step moves targets by at most {100*d[w]:.3f}% ({w}); log-likelihood by '
            f'{abs(half.loglik - base.loglik):.3f}  [standard {100*step_tol:.1f}%]')
    return out


def main():
    lines = []

    def log(s=''):
        print(s, flush=True)
        lines.append(s)

    T = sc.timer()
    got = exp55.set_up2()
    log(f'Exp 55 arm 2, stage 0: {len(got.space.names)} parameters ({len(exp55.dropped2)} replaced by {len(exp55.added2)}), '
        f'{len(calib.targets_used())} targets\n')
    zs, lls, kept, out_keys = posterior_points(n_points)
    log(f'1. The option off reproduces exp 54 arm 3, at {len(zs)} points from its posterior (log-likelihood {np.round(lls, 2).tolist()})')
    r1 = check_baseline(log, zs, lls, kept, out_keys)
    exp55.set_up2() # check_baseline installs the adopted space; put arm 2's back
    log(f'\n2. The schedule against its closed form, over {n_prior:,} prior draws')
    r2 = check_shape(log)
    log('\n3. The same model, differently shaped')
    r3 = check_same_model(log, zs)
    log(f'\n4. The deaths rule, over {n_prior:,} prior draws')
    r4 = check_rule(log)
    log('\n5. Step halving')
    r5 = check_steps(log, zs)
    log(f'\nTotal {T.toc(output=True):.0f} s')
    (here / 'checks2.out').write_text('\n'.join(lines) + '\n')
    sc.save(here / 'checks2.obj', dict(baseline=r1, shape=r2, same_model=r3, rule=r4, steps=r5, loglik=lls))
    tbode4.save_versions(here, 'v4')


if __name__ == '__main__':
    sys.exit(main())
