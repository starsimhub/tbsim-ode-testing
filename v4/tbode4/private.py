"""
Unnotified private treatment and over-detection by sector (treatment_parameters_v14.docx, decisions 13–14; methods/treatment/private_sector_notes.md;
exp 46), for both solvers.

- `s_private()`: the private share of notifications s(t), a logistic curve from mandatory notification (May 2012)
- `od_sector()`, `od_t()`: each sector's over-detection, od_k = x_k f ÷ (1 − x_k f), and the two combined by s(t)
- `u_t()`, `p_t()`: the unnotified share of courses u(t) and unnotified courses per notification P = u ÷ (1 − u)
- `returns_notified()`: r_n, the share of notified courses that return to TB, from a course's closed-form shares
- `v14_schedules()`: the notified start rate θ(t), the unnotified start rate P(t) (1 + od(t)) θ(t) and the unnotified share to relapsing r_u(t),
  as Starsim time series for `TBTreatV12(tx_rate=, tx_unnotified=, r_unnotified=)`
"""
import numpy as np
import sciris as sc
import starsim as ss

__all__ = ['s_pars', 'x_pub', 'x_priv', 's_private', 'od_sector', 'od_t', 'u_t', 'p_t', 'returns_notified', 'coverage_t', 'v14_schedules']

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


def v14_schedules(cov2010, cov2024, f, u_pre, r2019, r2024, r_u, grid=1/24, end=2041, p_scale=1.0, d_u=None, pre1995=None, x_priv=x_priv):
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

    Returns:
        objdict: tx_rate (θ, ss.peryear), tx_unnotified (P (1 + od) θ, ss.peryear; × (1 − d_u) if d_u is given), r_unnotified (ss.timeseries),
        tx_unnotified_death (P (1 + od) θ d_u, or None), and functions of time
        theta, unnotified, od, p, u, coverage
    """
    times = np.round(np.arange(1995, end + grid/2, grid), 9)
    times = np.concatenate([[tx_start_year], times])
    cov = coverage_t(times, cov2010, cov2024)
    theta = -np.log1p(-cov)
    unn = p_scale*p_t(times, u_pre, r2019, r2024)*(1 + od_t(f, times, x_priv=x_priv))*theta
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
    return sc.objdict(tx_rate=ts(theta), tx_unnotified=ts(unn), tx_unnotified_death=None if unn_death is None else ts(unn_death), r_unnotified=ss.timeseries({float(t): float(v) for t, v in zip(ry, rv)}, interpolation='linear'),
                      theta=lambda t: -np.log1p(-coverage_t(t, cov2010, cov2024)), unnotified=lambda t: np.interp(t, times, unn),
                      od=lambda t: od_t(f, t, x_priv=x_priv), p=lambda t: p_scale*p_t(t, u_pre, r2019, r2024), u=lambda t: u_t(t, u_pre, r2019, r2024),
                      coverage=lambda t: coverage_t(t, cov2010, cov2024), times=times)
