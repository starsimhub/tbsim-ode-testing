""" Check for deaths_on_treatment_note.md: can a course meet WHO's died share with no TB death hazard on treatment above sym_dead?
Cure track: TB deaths in months 0-2 only; fail track: any time. Gives the lowest sym_dead that allows it by year and alpha, and the share of
exp 35's posterior draws (exp 32's calibration) that break the rule. Rerun the draw check on the recalibration's posterior.
Run from the repo root: v4/.venv/bin/python methods/treatment/check_deaths_on_treatment.py """
import warnings
import numpy as np
import pandas as pd
import sciris as sc
import scipy.optimize as so
import tbode4

warnings.filterwarnings('ignore')
widths = [1/6]*3 # Three 2-month phases
e = 0.95 # Trial efficacy (the daily regimen, every year)
died = 0.039 # The model's died share, constant
lost_knots = {1999: 0.195, 2003: 0.068, 2014: 0.056, 2023: 0.019} # The model's lost share, linear between knots, constant after
years = [2014, 2017, 2020, 2024]
alphas = [1.0, 0.95, 0.9, 0.85]


def lost_at(y):
    return float(np.interp(y, list(lost_knots), list(lost_knots.values())))


def durable_cure(y, alpha):
    """ The cure-track share: the daily regimen's in every year (the 2017 switch isn't modelled) """
    return alpha*e


def max_died(sym_dead, D, bg, lost):
    """ The most deaths a course allows under the rule: the cure track (share D) at sym_dead in months 0-2, the fail track at sym_dead throughout """
    shares = lambda h: tbode4.outcome_shares(D, [sym_dead]*3, [sym_dead, 0, 0], h, 0.0, widths, bg=bg)
    h = so.brentq(lambda h: shares(h).lost - lost, 0, 50)
    return shares(h).died


def sym_dead_floor(y, alpha, bg):
    """ The lowest sym_dead for which the rule can meet the died share """
    return so.brentq(lambda sd: max_died(sd, durable_cure(y, alpha), bg, lost_at(y)) - died, 0.01, 2)


def sym_dead_exp32(theta, y):
    """ sym_dead in year y for one of exp 32's draws: linear from 1995 to 2024, constant after """
    sd95, sd24 = theta['sym_dead_1995'], theta['sym_dead_1995'] - theta['sym_dead_frac']*(theta['sym_dead_1995'] - 0.05)
    return float(np.interp(y, [1995, 2024], [sd95, sd24]))


if __name__ == '__main__':
    draws = sc.load('experiments/35_treatment_outcomes/targets.obj') # Exp 32's posterior, 400 draws; background death by draw from exp 35
    bg_at = lambda r, y: float(np.interp(y, sorted(r.bg), [r.bg[k] for k in sorted(r.bg)]))
    floor = pd.DataFrame({f'α = {a}': [sym_dead_floor(y, a, np.median([bg_at(r, y) for r in draws])) for y in years] for a in alphas}, index=years)
    floor.index.name = 'year'
    broken = pd.DataFrame({f'α = {a}': [np.mean([max_died(sym_dead_exp32(r.theta, y), durable_cure(y, a), bg_at(r, y), lost_at(y)) < died for r in draws])
                                         for y in years] for a in alphas}, index=years)
    broken.index.name = 'year'
    sd = pd.DataFrame({'median': [np.median([sym_dead_exp32(r.theta, y) for r in draws]) for y in years],
                       '5%': [np.percentile([sym_dead_exp32(r.theta, y) for r in draws], 5) for y in years]}, index=years)
    print('Lowest sym_dead (per year) that allows the died share:\n', floor.round(3).to_string())
    print('\nExp 32\'s sym_dead:\n', sd.round(3).to_string())
    print('\nShare of exp 32\'s draws that break the rule:\n', broken.round(2).to_string())
    sc.save('methods/treatment/check_deaths_on_treatment.obj', sc.objdict(floor=floor, broken=broken, sym_dead=sd))
