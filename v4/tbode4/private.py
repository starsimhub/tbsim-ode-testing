"""
Unnotified private treatment and over-detection by sector (treatment_parameters_v14.docx, decisions 13–14; methods/treatment/private_sector_notes.md;
exp 46), for both solvers.

- `s_private()`: the private share of notifications s(t), a logistic curve from mandatory notification (May 2012)
- `od_sector()`, `od_t()`: each sector's over-detection, od_k = x_k f ÷ (1 − x_k f), and the two combined by s(t)
- `u_t()`, `p_t()`: the unnotified share of courses u(t) and unnotified courses per notification P = u ÷ (1 − u)
- `returns_notified()`: r_n, the share of notified courses that return to TB, from a course's closed-form shares
- `coverage_total_t()`, `u_single_t()`: the single schedule of exp 55 — total coverage T(t) of courses of every kind, and the unnotified share
  u(t) of them, which replace notified coverage, u(t)'s three parameters and the pre-1995 private rate when `v14_schedules(total=)` is given
- `v14_schedules()`: the notified start rate θ(t), the unnotified start rate P(t) (1 + od(t)) θ(t) and the unnotified share to relapsing r_u(t),
  as Starsim time series for `TBTreatV12(tx_rate=, tx_unnotified=, r_unnotified=)`
"""
import numpy as np
import sciris as sc
import starsim as ss

__all__ = ['s_pars', 'x_pub', 'x_priv', 's_private', 'od_sector', 'od_t', 'u_t', 'p_t', 'returns_notified', 'coverage_t', 'total_knots',
           'coverage_total_t', 'u_single_t', 'v14_schedules']

s_pars = sc.objdict(K=0.330, r=0.595, t0=2016.3, ts=2012.35, end=2025.0) # The review's smoothed series (private_share_and_clinical_dx.md), in calendar time: its yearly values are annual means; constant from the end of 2024
x_pub, x_priv = 0.30, 0.65 # Clinically diagnosed shares of pulmonary new and relapse notifications, by sector (fixed; decision 14)
tx_start_year = 1994 + 364/365 # Coverage is 0 to here (tb_LAI_TPT's first knot, as lai_tpt_treatment())


def s_private(t, K=s_pars.K, r=s_pars.r, t0=s_pars.t0, ts=s_pars.ts, end=s_pars.end):
    """ The private share of notifications: K [L(t) − L(ts)] ÷ [1 − L(ts)] from ts, 0 before, constant after `end`; L the logistic curve """
    t = np.minimum(np.asarray(t, dtype=float), end)
    L = lambda x: 1/(1 + np.exp(-r*(x - t0)))
    return np.where(t >= ts, K*(L(t) - L(ts))/(1 - L(ts)), 0.0)


def od_sector(f, x):
    """ A sector's over-detection, x f ÷ (1 − x f): clinically diagnosed share x, a share f of clinical diagnoses not TB """
    return x*f/(1 - x*f)


def od_t(f, t, x_pub=x_pub, x_priv=x_priv):
    """ Over-detection of all notifications in year t: 1 ÷ (1 + od) = (1 − s) ÷ (1 + od_pub) + s ÷ (1 + od_priv) """
    s = s_private(t)
    inv = (1 - s)/(1 + od_sector(f, x_pub)) + s/(1 + od_sector(f, x_priv))
    return 1/inv - 1


def u_t(t, u_pre, r2019, r2024):
    """ The unnotified share of courses: u_pre to 2015, linear to u_pre r2019 in 2019 and u_pre r2019 r2024 in 2024, constant after """
    u19 = u_pre*r2019
    return np.interp(np.asarray(t, dtype=float), [2015.0, 2019.0, 2024.0], [u_pre, u19, u19*r2024])


def p_t(t, u_pre, r2019, r2024):
    """ Unnotified courses per notification, P = u ÷ (1 − u) """
    u = u_t(t, u_pre, r2019, r2024)
    return u/(1 - u)


def returns_notified(shares):
    """ r_n: the share of notified courses that return to TB, from outcome_shares_v12(): fail-track completers (relapses, hidden and recorded
    failures) and those lost and not cured """
    return float(shares.complete_fail + shares.lost - shares.lost_cured)


def coverage_t(t, cov2010, cov2024):
    """ Annual notified coverage: 0 to the end of 1994, linear to cov2010 in 2010 and cov2024 in 2024, constant after (as lai_tpt_treatment()) """
    return np.interp(np.asarray(t, dtype=float), [tx_start_year, 2010.0, 2024.0], [0.0, cov2010, cov2024], left=0.0)


total_knots = sc.objdict(start=1980.0, t1994=1994.0, t2010=2010.0, t2024=2024.0, shoulder=2004.0, hold=2015.0) # Exp 55's knot years


def coverage_total_t(t, t1994, t2010, t2024, start=total_knots.start):
    """
    Exp 55: the annual chance that someone with symptomatic TB starts a course of any kind, notified or not. 0 at `start`, linear to `t1994` in
    1994, held to the end of that year (where notification begins), then linear to `t2010` in 2010 and `t2024` in 2024, constant after.

    Courses are counted as the sources count them, so the notified ones include over-detected courses for people without TB (`od_t`) and the
    unnotified ones are the review's count; `v14_schedules` turns both into rates of courses for people who really have TB.
    """
    k = total_knots
    return np.interp(np.asarray(t, dtype=float), [start, k.t1994, tx_start_year, k.t2010, k.t2024], [0.0, t1994, t1994, t2010, t2024], left=0.0)


def u_single_t(t, u2004, u2024, shoulder=total_knots.shoulder):
    """
    Exp 55: the unnotified share of courses in the single schedule. 1 to the end of 1994 — before notification every course is unnotified, by
    definition — then linear to `u2004` at the shoulder, held to 2015 (the stretch the drug-sales evidence covers), then linear to `u2024` in
    2024 and constant after.
    """
    k = total_knots
    return np.interp(np.asarray(t, dtype=float), [tx_start_year, shoulder, k.hold, k.t2024], [1.0, u2004, u2004, u2024], left=1.0)


def v14_schedules(cov2010=None, cov2024=None, f=None, u_pre=None, r2019=None, r2024=None, r_u=None, grid=1/24, end=2041, p_scale=1.0, d_u=None,
                  pre1995=None, x_priv=x_priv, total=None, total_true=None):
    """
    The rates of v14's treatment as Starsim time series, on a grid of `grid` years from 1995 (the same grid whatever the step, so step halving
    doesn't change the inputs; Starsim reads them at mid-step, linear between grid points).

    Args:
        cov2010, cov2024 (float): annual notified coverage at the knots
        f (float): the share of clinical diagnoses that aren't TB
        u_pre, r2019, r2024 (float): u(t)'s parameters (u_t())
        r_u (dict): {year: share of unnotified courses returning to TB} (linear between, constant outside)
        grid (float): the grid's spacing (years)
        end (float): the grid's last year
        p_scale (float): a factor on P, unnotified true-TB courses per notification (exp 48: τ(f)/0.45, with the true-TB share of unnotified courses taken from f)
        d_u (dict): {year: share of unnotified true-TB courses ending in TB death} (exp 50; linear between, constant outside). If given, those courses
            become tx_unnotified_death (TBTreatV12's `tx_unnotified_death`), and tx_unnotified holds the rest, so r_u should then be the share among them
        x_priv (float): the clinically diagnosed share of private notifications, with the public share held at `x_pub` (exp 53 calibrates their
            odds ratio; the default is v14's fixed value)
        pre1995 (dict): unnotified private treatment before notified treatment (exp 51), as dict(start=1980, rate=ρ₉₄, fade_end=2005): true-TB courses
            per person with symptomatic TB per year, 0 at `start`, linear to `rate` at 1994 and held to 1995, then P (1 + od) θ + (1 − s) rate with
            s = (t − 1995) ÷ (fade_end − 1995) (fading out while the notification-linked courses build up), and P (1 + od) θ after; on the same grid from `start`. p_scale doesn't apply to `rate`, and r_u and d_u
            take their earliest values before their first year
        total (dict): exp 55's single schedule, as dict(t1994=, t2010=, t2024=, u2004=, u2024=), which replaces `cov2010`, `cov2024`, `u_pre`,
            `r2019`, `r2024` and `pre1995`. Total coverage T(t) (`coverage_total_t`) gives the rate of courses of every kind, R = −ln(1 − T); the
            unnotified share u(t) (`u_single_t`) splits it, so (1 − u) R courses are notified and u R are not. Over-detection then gives the
            notified rate of courses for people who really have TB, θ = (1 − u) R ÷ (1 + od), and p_scale the unnotified one, p_scale u R — the
            same two relations as above, since p_scale P (1 + od) θ = p_scale u R with P = u ÷ (1 − u). The grid then runs from 1980
        total_true (dict): exp 55 arm 2's reparameterisation, as dict(t2010=, t2024=), which replaces `cov2010` and `cov2024` and leaves every
            other argument alone. The knots then name C, the annual coverage of symptomatic TB by courses of every kind that reach people who
            really have TB, on the shape `coverage_t` gives notified coverage, and the notified rate is derived at each grid point:
            theta = -ln(1 - C) / [1 + p_scale P (1 + od)], so that theta + p_scale P (1 + od) theta is the rate behind C. Total coverage then
            cannot fall between 1995 and the last knot, whatever u does. `pre1995` is added on top as before and sits outside C, so the whole
            curve is monotone only once it has faded out

    Returns:
        objdict: tx_rate (θ, ss.peryear), tx_unnotified (P (1 + od) θ, ss.peryear; × (1 − d_u) if d_u is given), r_unnotified (ss.timeseries),
        tx_unnotified_death (P (1 + od) θ d_u, or None), and functions of time
        theta, unnotified, od, p, u, coverage
    """
    if total is not None and total_true is not None:
        errormsg = "The single schedule (`total`) and arm 2's reparameterisation (`total_true`) are two ways to set the same knots: give one"
        raise ValueError(errormsg)
    if total is not None:
        if pre1995 is not None:
            errormsg = "The single schedule carries pre-1995 private treatment in its own u = 1 end, so `total` and `pre1995` cannot both be given"
            raise ValueError(errormsg)
        tt = sc.objdict(total)
        times = np.round(np.arange(total_knots.start, end + grid/2, grid), 9)
        times = np.unique(np.concatenate([times, [tx_start_year]])) # The knot where notification begins is not on the grid
        R = -np.log1p(-coverage_total_t(times, tt.t1994, tt.t2010, tt.t2024))
        u = u_single_t(times, tt.u2004, tt.u2024)
        theta = (1 - u)*R/(1 + od_t(f, times, x_priv=x_priv))
        unn = p_scale*u*R
    else:
        times = np.round(np.arange(1995, end + grid/2, grid), 9)
        times = np.concatenate([[tx_start_year], times])
        mult = p_scale*p_t(times, u_pre, r2019, r2024)*(1 + od_t(f, times, x_priv=x_priv)) # Unnotified true-TB courses per notified one
        if total_true is None:
            theta = -np.log1p(-coverage_t(times, cov2010, cov2024))
        else: # Exp 55 arm 2: the knots name total coverage, and the notified rate is what the unnotified courses leave of it
            tr = sc.objdict(total_true)
            theta = -np.log1p(-coverage_t(times, tr.t2010, tr.t2024))/(1 + mult)
        unn = mult*theta
    if pre1995 is not None:
        pre = sc.mergedicts(dict(start=1980.0, fade_end=2005.0), pre1995)
        early = np.round(np.arange(pre['start'], 1995 - grid/2, grid), 9)
        early = early[early < tx_start_year]
        times, theta = np.concatenate([early, times]), np.concatenate([np.zeros(len(early)), theta])
        unn = np.concatenate([np.zeros(len(early)), unn])
        rho = pre['rate']*np.clip((times - pre['start'])/(1994.0 - pre['start']), 0, 1)
        s_fade = np.clip((times - 1995.0)/(pre['fade_end'] - 1995.0), 0, 1)
        unn = unn + (1 - s_fade)*rho
    ts = lambda v: ss.timeseries({float(t): ss.peryear(float(x)) for t, x in zip(times, v)}, interpolation='linear')
    ry = np.array(sorted(r_u), dtype=float)
    rv = np.array([r_u[k] for k in sorted(r_u)], dtype=float)
    unn_death = None
    if d_u is not None:
        dy = np.array(sorted(d_u), dtype=float)
        d = np.interp(times, dy, np.array([d_u[k] for k in sorted(d_u)], dtype=float))
        unn, unn_death = unn*(1 - d), unn*d
    if total is not None: # The same functions of time, read off the single schedule; `coverage` stays notified coverage, with `total` the whole curve
        tt = sc.objdict(total)
        u_of = lambda t: u_single_t(t, tt.u2004, tt.u2024)
        r_of = lambda t: -np.log1p(-coverage_total_t(t, tt.t1994, tt.t2010, tt.t2024))
        theta_of = lambda t: (1 - u_of(t))*r_of(t)/(1 + od_t(f, t, x_priv=x_priv))
        fns = dict(theta=theta_of, p=lambda t: p_scale*u_of(t)/(1 - u_of(t)), u=u_of, coverage=lambda t: -np.expm1(-theta_of(t)),
                   total=lambda t: coverage_total_t(t, tt.t1994, tt.t2010, tt.t2024))
    elif total_true is not None: # Exp 55 arm 2: `total` is the curve the knots name, `coverage` the notified part derived from it
        tr = sc.objdict(total_true)
        mult_of = lambda t: p_scale*p_t(t, u_pre, r2019, r2024)*(1 + od_t(f, t, x_priv=x_priv))
        theta_of = lambda t: -np.log1p(-coverage_t(t, tr.t2010, tr.t2024))/(1 + mult_of(t))
        fns = dict(theta=theta_of, p=lambda t: p_scale*p_t(t, u_pre, r2019, r2024), u=lambda t: u_t(t, u_pre, r2019, r2024),
                   coverage=lambda t: -np.expm1(-theta_of(t)), total=lambda t: coverage_t(t, tr.t2010, tr.t2024))
    else:
        fns = dict(theta=lambda t: -np.log1p(-coverage_t(t, cov2010, cov2024)), p=lambda t: p_scale*p_t(t, u_pre, r2019, r2024),
                   u=lambda t: u_t(t, u_pre, r2019, r2024), coverage=lambda t: coverage_t(t, cov2010, cov2024), total=None)
    return sc.objdict(tx_rate=ts(theta), tx_unnotified=ts(unn), tx_unnotified_death=None if unn_death is None else ts(unn_death), r_unnotified=ss.timeseries({float(t): float(v) for t, v in zip(ry, rv)}, interpolation='linear'),
                      unnotified=lambda t: np.interp(t, times, unn), od=lambda t: od_t(f, t, x_priv=x_priv), times=times, **fns)
