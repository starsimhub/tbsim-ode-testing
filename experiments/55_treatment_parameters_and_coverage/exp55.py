"""
Exp 55's own change to the adopted model (`tbode4.calib.use_adopted`, exp 54's arm 3): one curve of total treatment coverage and one unnotified
share of it, in place of notified coverage, the unnotified share's three parameters and the separate rate of private treatment before 1995.

Five parameters replace six, so the space has 36 rather than 37. The schedule itself is in `tbode4` (`coverage_total_t`, `u_single_t`,
`v14_schedules(total=)`, `tbode4.calib.total_coverage`), behind the presence of these parameters; this module holds only the priors, the
installer and the map from exp 54's parameters to their equivalents here.

- `total_prior`: the five priors.
- `set_up()`: installs the space and the 20 adopted targets. Run it before a pool is forked.
- `equivalent(x)`: exp 54 arm 3's parameters -> the five, matching the old schedule at the knots the two share.
"""
import numpy as np
import sciris as sc
import tbode4
from tbode4 import calib

__all__ = ['total_prior', 'dropped', 'added', 'space55', 'set_up', 'equivalent', 'as_point', 'titles55', 'schedule_of', 'rates_of']

# The five, in order. tx_total_2024 keeps exp 37's U(0.30, 0.95) and u2004 keeps u_pre's 0.7 x Beta(2, 2) (exp 50), since each is the same
# quantity as the parameter it stands in for. The fractions are uniform: each knot of total coverage is a fraction of the next, so coverage
# cannot fall, and the unnotified share in 2024 is a fraction of its 2004-2015 level, over the support r2019 x r2024 had.
total_prior = sc.objdict(
    tx_total_2024      = ('uniform', 0.30, 0.95), # Annual coverage of symptomatic TB by courses of every kind in 2024
    tx_total_2010_frac = ('uniform', 0.0, 1.0),   # Total coverage 2010 / 2024
    tx_total_1994_frac = ('uniform', 0.0, 1.0),   # Total coverage 1994 / 2010
    u2004              = ('scaled_beta', 2.0, 2.0), # The unnotified share of courses over 2004-2015: 0.7 x Beta(2, 2)
    u2024_frac         = ('uniform', 0.0, 0.7),   # The unnotified share 2024 / 2004-2015
)
dropped = list(calib.pars.total_replaces) # tx_covg_2024, tx_covg_2010_frac, u_pre, r2019, r2024, rho94
added = list(total_prior)


def space55():
    """ The 36 parameters: the adopted space with the six replaced by the five """
    return calib.SpaceCalibrated(arm=3, extra=total_prior, drop=dropped, shape='exponential')


def set_up():
    """ Install exp 55's space and the 20 adopted targets. Call it at import, before a pool is forked, so its workers inherit them """
    got = calib.use_adopted(extra=total_prior, drop=dropped)
    return sc.objdict(space=got.space, kept=got.kept)


def schedule_of(x, **kw):
    """ One parameter dict's treatment schedule, as `tbode4.v14_schedules` builds it for the run, with r_u held flat (it plays no part in the
    rates compared here). Takes either parameterisation """
    p_scale = (1 - x['x_u']*x['f'])/0.45 if 'x_u' in x else 1.0
    nat, trend, tx = calib.to_pars(x)
    cov = dict(total=trend.total) if trend.get('total') is not None else \
        dict(cov2010=trend.tx_covg_2010, cov2024=trend.tx_covg_2024, u_pre=tx.u_pre, r2019=tx.r2019, r2024=tx.r2024,
             pre1995=dict(rate=x['rho94']) if 'rho94' in x else None)
    return tbode4.v14_schedules(f=tx.f, r_u={1995: 0.2}, p_scale=p_scale, x_priv=tx.x_priv, **dict(cov, **kw))


def rates_of(x, years):
    """ A schedule's notified and unnotified start rates in these years (courses for people who really have TB, per person with symptomatic TB
    per year), and the unnotified share and total coverage behind them """
    s = schedule_of(x)
    t = np.asarray(years, dtype=float)
    theta, unn = np.asarray(s.theta(t), dtype=float), np.asarray(s.unnotified(t), dtype=float)
    return sc.objdict(year=t, theta=theta, unnotified=unn, u=np.asarray(s.u(t), dtype=float), od=np.asarray(s.od(t), dtype=float),
                      coverage=-np.expm1(-theta), coverage_private=-np.expm1(-unn), coverage_total=-np.expm1(-(theta + unn)))


def equivalent(x):
    """
    Exp 54 arm 3's parameters -> the five of this experiment, matching the two schedules where their shapes agree.

    The unnotified share carries over directly: u2004 is u_pre, the level held before 2015, and u2024_frac is r2019 x r2024, so the share in
    2024 is the same. Total coverage is read off the old schedule at its knots: in 2010 and 2024 the rate of courses of every kind is
    R = (1 + od) theta / (1 - u), and in 1994, where every course is unnotified, it is rho94 / p_scale (the single schedule scales the whole
    curve by the true-TB share of unnotified courses, where v14 exempted the pre-1995 rate). Returns the five, with the fractions as they
    stand, so a point whose total coverage falls between knots gives one above 1 and must be clipped.
    """
    s = schedule_of(x)
    rate = lambda y: float((1 + s.od(y))*s.theta(y)/(1 - s.u(y)))
    t2024, t2010 = -np.expm1(-rate(2024.0)), -np.expm1(-rate(2010.0))
    p_scale = (1 - x['x_u']*x['f'])/0.45 if 'x_u' in x else 1.0
    t1994 = -np.expm1(-float(x['rho94'])/p_scale)
    return sc.objdict(tx_total_2024=t2024, tx_total_2010_frac=t2010/t2024, tx_total_1994_frac=t1994/t2010, u2004=float(x['u_pre']),
                      u2024_frac=float(x['r2019']*x['r2024']))


def as_point(x, space=None, clip=0.999):
    """ An exp 54 arm 3 parameter dict -> a point of this experiment's unit cube: its other parameters unchanged, the five from `equivalent()`,
    with any fraction above 1 clipped (`clip`) and reported by `equivalent()` """
    sp = space if space is not None else space55()
    eq = equivalent(x)
    y = {k: v for k, v in x.items() if k not in dropped}
    y.update({k: (min(v, clip) if k.endswith('_frac') else v) for k, v in eq.items()})
    y['u2024_frac'] = min(y['u2024_frac'], clip*total_prior.u2024_frac[2])
    return sp.to_unit(y), eq


def titles55():
    """ Titles for the five parameters, for tables and figures """
    return dict(tx_total_2024='Total treatment coverage, 2024', tx_total_2010_frac='Total coverage 2010 / 2024',
                tx_total_1994_frac='Total coverage 1994 / 2010', u2004='Unnotified share of courses, 2004-2015',
                u2024_frac='Unnotified share 2024 / 2004-2015')
