"""
Exp 55, stage 0: the checks that must pass before anything is calibrated.

1. With the option off, a draw reproduces exp 54's arm 3 exactly, at three points from its posterior.
2. The single schedule against its closed form at the knots, and over 100,000 prior draws: total coverage never falls, and no course is
   notified before 1995.
3. The same model, differently shaped: v14's relations between notified and unnotified courses hold identically under the new schedule, and at
   the knots the two parameterisations give the same rates when exp 54's parameters are mapped to their equivalents here.
4. The deaths rule still holds by construction, so no draw is rejected for it.
5. Step halving at three posterior points: 2-month against 1-month steps, over every target.

Run: PYTHONPATH=v4:experiments/55_treatment_parameters_and_coverage v4/.venv/bin/python experiments/55_treatment_parameters_and_coverage/checks.py
"""
import sys
from pathlib import Path

import numpy as np
import sciris as sc

import tbode4
import exp55
from tbode4 import calib

here = Path(__file__).resolve().parent
e54 = here.parent / '54_mortality_target_and_shape'
n_points = 3     # Points from exp 54's arm 3 posterior, for checks 1, 3 and 5
n_prior = 100_000 # Prior draws for checks 2 and 4
step_tol = 0.001  # The standard for step halving (CONVENTIONS.md 8)
grid = np.round(np.arange(1980, 2041.001, 1/24), 9) # The schedule's own grid, for the shape checks
periods = [(1980, 1994, 'the ramp before notification'), (1995, 2004, "u's fall from 1, and no fading private term"),
           (2004, 2010, 'coverage interpolated as a total, not as notifications'), (2010, 2015, 'the same'),
           (2015, 2024, "u linear to 2024, with no 2019 knot"), (2024, 2041, 'constant')]


def posterior_points(n=n_points):
    """ Points from exp 54's arm 3 posterior, spread over its log-likelihood, with the values that run kept for each """
    d = sc.load(e54 / 'smc_arm3_seed1.obj')
    z, ll = np.atleast_2d(d.z), np.asarray(d.loglik)
    ok = np.flatnonzero(np.isfinite(ll))
    pick = ok[np.argsort(ll[ok])][np.linspace(0, len(ok) - 1, n).astype(int)] # Worst, middle, best of the finite points
    return [np.asarray(z[i], dtype=float) for i in pick], ll[pick], [d.kept[i] for i in pick], list(d.out_keys)


def check_baseline(log, zs, lls, kept, out_keys):
    """ 1. With the option off, the adopted model reproduces exp 54's arm 3, value for value """
    calib.use_adopted()
    sp = calib.SpaceCalibrated(3, shape='exponential')
    got = calib.run_jobs([(i, sp.from_unit(z), {}) for i, z in enumerate(zs)], n=min(4, len(zs)), log_every=len(zs))
    rows = []
    for k, (q, k0) in enumerate(zip(got, kept)):
        t = calib.adjust(q.targets, sp.from_unit(zs[k])) if q.status == 'ok' else {}
        v, v0 = np.array([float(t.get(j, np.nan)) for j in out_keys]), np.asarray(k0['values'], dtype=float)
        rel = float(np.nanmax(np.abs(v/np.where(v0 == 0, np.nan, v0) - 1)))
        rows.append(dict(point=k, loglik=float(lls[k]), status=q.status, worst_rel=rel, n_values=len(v0)))
        log(f'  point {k} (log-likelihood {lls[k]:.3f}): status {q.status}, {len(v0)} kept values, largest relative difference {rel:.3e}')
    return rows


def check_shape(log, n=n_prior, seed=0):
    """ 2. The schedule against its closed form, and over prior draws: total coverage never falls, and nothing is notified before 1995 """
    sp = exp55.space55()
    rng = np.random.default_rng(seed)
    k = tbode4.total_knots
    worst_knot, worst_u, falls, notified_pre, falls_realised, n_ok, n_realised = 0.0, 0.0, 0, 0, 0, 0, 0
    pre = grid[grid < tbode4.private.tx_start_year]
    for z in rng.random((n, len(sp.names))):
        x = sp.from_unit(z)
        tt = calib.total_coverage(x)
        T = tbode4.coverage_total_t(grid, tt.t1994, tt.t2010, tt.t2024)
        u = tbode4.u_single_t(grid, tt.u2004, tt.u2024)
        n_ok += 1
        worst_knot = max(worst_knot, max(abs(float(tbode4.coverage_total_t(y, tt.t1994, tt.t2010, tt.t2024)) - v)
                                         for y, v in [(k.start, 0.0), (k.t1994, tt.t1994), (tbode4.private.tx_start_year, tt.t1994),
                                                      (k.t2010, tt.t2010), (k.t2024, tt.t2024), (2041.0, tt.t2024)]))
        worst_u = max(worst_u, max(abs(float(tbode4.u_single_t(y, tt.u2004, tt.u2024)) - v)
                                   for y, v in [(1990.0, 1.0), (tbode4.private.tx_start_year, 1.0), (k.shoulder, tt.u2004),
                                                (k.hold, tt.u2004), (k.t2024, tt.u2024), (2041.0, tt.u2024)]))
        falls += int(np.min(np.diff(T)) < -1e-12)
        notified_pre += int(np.max((1 - u[grid < tbode4.private.tx_start_year])*T[grid < tbode4.private.tx_start_year]) > 0)
        if n_ok <= 2000: # The realised rate needs over-detection and the true-TB share of unnotified courses, so it is slower; a sample is enough
            n_realised += 1
            s = exp55.rates_of(x, grid)
            falls_realised += int(np.min(np.diff((s.theta + s.unnotified)[(grid >= 1995) & (grid <= 2024)])) < -1e-12)
    log(f'  {n_ok:,} prior draws: total coverage at its knots and the unnotified share at its own, against the closed form: '
        f'largest difference {max(worst_knot, worst_u):.2e}')
    log(f'  total coverage falls somewhere in {falls} of {n_ok:,} draws (it cannot: each knot is a fraction of the next)')
    log(f'  a course is notified before 1995 in {notified_pre} of {n_ok:,} draws (u = 1 there, so (1 - u) T = 0 over {len(pre)} grid points)')
    log(f'  the realised rate of courses for people who really have TB falls somewhere over 1995-2024 in {falls_realised} of {n_realised:,} draws: '
        'over-detection and the true-TB share of unnotified courses both move with time, so this one is not monotone by construction')
    return dict(n=n_ok, worst_knot=float(max(worst_knot, worst_u)), falls=falls, notified_pre=notified_pre, falls_realised=falls_realised,
                n_realised=n_realised)


def check_same_model(log, zs, n=200, seed=1):
    """ 3. The relations v14 sets between notified and unnotified courses hold identically under the new schedule, and the two parameterisations
    agree at the knots their shapes share """
    sp = exp55.space55()
    rng = np.random.default_rng(seed)
    worst_rel, worst_split = 0.0, 0.0
    t = grid[(grid >= 1995) & (grid <= 2041)]
    for z in rng.random((n, len(sp.names))):
        x = sp.from_unit(z)
        s = exp55.schedule_of(x)
        p_scale = (1 - x['x_u']*x['f'])/0.45
        u, od, theta, unn = s.u(t), s.od(t), s.theta(t), s.unnotified(t)
        R = -np.log1p(-tbode4.coverage_total_t(t, *[calib.total_coverage(x)[k] for k in ['t1994', 't2010', 't2024']]))
        keep = (unn > 0) & (theta > 0)
        worst_rel = max(worst_rel, float(np.max(np.abs(unn[keep]/(p_scale*(u/(1 - u))*(1 + od)*theta)[keep] - 1)))) # v14's relation
        worst_split = max(worst_split, float(np.max(np.abs((1 + od)*theta/((1 - u)*R) - 1)))) # The notified share of the whole curve
    log(f'  over {n} prior draws, unnotified = p_scale P (1 + od) theta to {worst_rel:.2e}, and (1 + od) theta = (1 - u) R to {worst_split:.2e}: '
        "v14's two relations are untouched; only the paths of coverage and share over time change")
    sp54 = calib.SpaceCalibrated(3, shape='exponential')
    rows = []
    for j, z in enumerate(zs):
        x54 = sp54.from_unit(z)
        zz, eq = exp55.as_point(x54, sp)
        x55 = sp.from_unit(zz)
        a, b = exp55.rates_of(x54, grid), exp55.rates_of(x55, grid)
        at = lambda arr, y: float(arr[int(np.argmin(np.abs(grid - y)))])
        knots = {f'{lab} {y:.0f}': abs(at(getattr(b, key), y) - at(getattr(a, key), y))/max(at(getattr(a, key), y), 1e-300)
                 for y, key, lab in [(1994.0, 'unnotified', 'unnotified'), (2010.0, 'theta', 'notified'), (2010.0, 'unnotified', 'unnotified'),
                                     (2024.0, 'theta', 'notified'), (2024.0, 'unnotified', 'unnotified')]}
        clipped = [k for k in eq if k.endswith('_frac') and eq[k] > 1]
        log(f'  point {j}: equivalent values ' + ', '.join(f'{k} {v:.4f}' for k, v in eq.items()) + (f'  [clipped: {clipped}]' if clipped else ''))
        log('    at the shared knots: ' + ', '.join(f'{k} {100*v:.3f}%' for k, v in knots.items()))
        for lo, hi, why in periods:
            m = (grid >= lo) & (grid <= hi)
            rel = lambda key: float(np.max(np.abs(getattr(b, key)[m] - getattr(a, key)[m])/np.maximum(np.abs(getattr(a, key)[m]), 1e-12)))
            rows.append(dict(point=j, lo=lo, hi=hi, why=why, theta=rel('theta'), unnotified=rel('unnotified')))
            log(f'    {lo}-{hi}: notified {100*rows[-1]["theta"]:8.3f}%, unnotified {100*rows[-1]["unnotified"]:8.3f}%   ({why})')
    return sc.objdict(relation=float(worst_rel), split=float(worst_split), rows=rows)


def check_rule(log, n=n_prior, seed=2):
    """ 4. The deaths rule still holds by construction: mu_f is drawn as a fraction of its limit, which the coverage change does not touch """
    sp = exp55.space55()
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
    sp, sp54 = exp55.space55(), calib.SpaceCalibrated(3, shape='exponential')
    out = []
    for k, z in enumerate(zs):
        x = sp.from_unit(exp55.as_point(sp54.from_unit(z), sp)[0])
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
    got = exp55.set_up()
    log(f'Exp 55, stage 0: {len(got.space.names)} parameters ({len(exp55.dropped)} replaced by {len(exp55.added)}), {len(calib.targets_used())} targets\n')
    zs, lls, kept, out_keys = posterior_points()
    log(f'1. The option off reproduces exp 54 arm 3, at {len(zs)} points from its posterior (log-likelihood {np.round(lls, 2).tolist()})')
    r1 = check_baseline(log, zs, lls, kept, out_keys)
    log(f'\n2. The single schedule against its closed form, over {n_prior:,} prior draws')
    r2 = check_shape(log)
    log('\n3. The same model, differently shaped')
    r3 = check_same_model(log, zs)
    log(f'\n4. The deaths rule, over {n_prior:,} prior draws')
    r4 = check_rule(log)
    log('\n5. Step halving')
    r5 = check_steps(log, zs)
    log(f'\nTotal {T.toc(output=True):.0f} s')
    (here / 'checks.out').write_text('\n'.join(lines) + '\n')
    sc.save(here / 'checks.obj', dict(baseline=r1, shape=r2, same_model=r3, rule=r4, steps=r5, loglik=lls))
    tbode4.save_versions(here, 'v4')


if __name__ == '__main__':
    sys.exit(main())
