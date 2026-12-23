"""
The calibration's parameters: the priors, the map from the unit cube to a parameter dict (`Space`), and the map from a parameter dict to the
model's natural history, trend and treatment values (`to_pars`).

There are 29 parameters common to every arm, plus one per arm that has one:

- **17 natural history and coverage** (`nat_prior`): transmission, latent progression, the natural history of untreated TB, the TB death rate and
  its fall, and notified treatment coverage in 2010 and 2024. Rates are per year.
- **12 treatment** (`tx_prior`): v14's treatment model (`methods/treatment/treatment_parameters_v14.docx`, section A).
- **one per arm** (`arm_prior`): arm 0 has none; arms 1–3 add the false-positive factor r, the recording factor q, or the rate of unnotified
  private treatment in 1994, rho94.

Six priors widened for exp 51 (`widened`), `beta`'s log-uniform 2–60 (CONVENTIONS.md 8) and u_pre's 0.7 x Beta(2, 2) are applied here, over the
narrower priors exps 46–49 used; `w` (the share of returns after unnotified private treatment counted as incidence) is fixed at 1, as from exp 48.

`total_coverage()` is exp 55's option, off unless its five parameters are there: one curve of total treatment coverage and one unnotified share
of it (`tbode4.coverage_total_t`, `tbode4.u_single_t`) in place of notified coverage, the unnotified share's three parameters and the separate
rate of private treatment before 1995 (`total_replaces`). A `Space` leaves those six out with `drop=`.
"""
import numpy as np
import sciris as sc
from scipy import stats

__all__ = ['nat_prior', 'tx_prior', 'arm_prior', 'widened', 'u_pre_top', 'x_u', 'x_pub', 'calibrated_prior', 'h_knot_years', 'Space',
           'SpaceCalibrated', 'x_priv_from_or', 'or_from_x_priv', 'to_pars', 'mu_f_limit', 'nat_to_pars', 'tau', 'zeta_at', 'sym_dead_at',
           'sym_dead_knots', 'total_coverage', 'true_coverage', 'ppf', 'cdf']

# Natural history and coverage: (low, high, log-uniform?). Exp 24's priors, with over_detection's U(0, 0.5) (exp 36) and tx_covg_2024's
# U(0.30, 0.95) (exp 37). v14 computes over-detection from f and sets efficacy and relapse itself, so the last four are fixed, not calibrated
nat_prior = sc.objdict(
    beta              = (2.0, 60.0, True),   # Log-uniform (CONVENTIONS.md 8, after exp 49)
    trans_asymp       = (0.5, 1.0, False),
    pi                = (0.1, 1.0, False),   # Every reinfection risk: cleared, recovered, treated, and remote latent -> recent. Widened (exp 51)
    inf_cle           = (0.5, 1.5, True),
    inf_non           = (0.04, 0.45, False),
    inf_asy           = (0.01, 0.60, True),
    k_latent          = (0.1, 12.0, False),
    phi               = (0.0, 0.1, False),   # Remote progression / recent
    non_rec           = (0.14, 0.23, False),
    non_asy           = (0.21, 0.28, False),
    asy_non           = (0.70, 2.03, False),
    asy_sym           = (0.56, 0.99, False),
    sym_asy           = (0.46, 0.85, False),
    sym_dead_1995     = (0.1, 1.0, False),   # TB death from symptomatic TB, up to 1995. Widened (exp 51)
    sym_dead_frac     = (0.0, 1.0, False),   # sym_dead_2024 = sym_dead_1995 - frac (sym_dead_1995 - 0.05): a decrease
    tx_covg_2024      = (0.30, 0.95, False), # Annual notified treatment coverage of symptomatic TB in 2024
    tx_covg_2010_frac = (0.0, 1.0, False),   # tx_covg_2010 = frac x tx_covg_2024
)
nat_fixed = dict(efficacy_1995=0.5, efficacy_frac=0.0, p_relapse=0.05, over_detection=0.0) # Exp 24's parameters v14 replaces; unused by the model
nat_names = list(nat_prior)
all_nat_names = nat_names + list(nat_fixed) # The order exp 24's to_pars() reads

# Treatment (v14, section A): (kind, a, b). 'uniform' U(a, b), 'beta' Beta(a, b), 'truncnorm' Normal(a, b) truncated at 0
tx_prior = sc.objdict(
    alpha     = ('uniform', 0.6, 0.95),  # Adherence: the share of courses taking the trial's efficacy
    sigma     = ('uniform', 0.5, 0.9),   # Of courses a full course fails, the share that relapse rather than fail outright
    kappa     = ('uniform', 0.0, 1.0),   # Of those, the share recorded as failures
    psi       = ('truncnorm', 2.5, 0.3), # Shape of cure by phase of the course
    half_life = ('uniform', 2.5, 10.0),  # Relapse half-life, months. Widened (exp 51)
    omega     = ('uniform', 0.0, 1.0),   # Extra protection after cure: rr_treat = pi + omega (1 - pi)
    u_mu      = ('uniform', 0.0, 1.0),   # TB death rate on treatment / sym_dead_2024
    f         = ('uniform', 0.0, 0.9),   # Share of clinical diagnoses that are not TB
    u_pre     = ('scaled_beta', 2.0, 2.0),  # Unnotified share of courses before 2015: 0.7 x Beta(2, 2), the 0.7 in u_pre_top. Widened (exp 51)
    r2019     = ('uniform', 0.1, 0.7),   # Unnotified share 2019 / before 2015. Widened (exp 51)
    r2024     = ('uniform', 0.0, 1.0),   # Unnotified share 2024 / 2019
    zeta      = ('uniform', 0.2, 1.0),   # Extra return to TB after unnotified private treatment. Widened (exp 51)
)
u_pre_top = 0.7 # u_pre ~ 0.7 x Beta(2, 2) (exp 50's arm 3; exp 51)
x_u = 0.92      # The clinically diagnosed share of unnotified private courses (exp 48; v14, decision 14)
e = 0.95        # Trial efficacy (v14, fixed)
# w, the share of returns after unnotified private treatment counted as incidence, is fixed at 1 (from exp 48), so run_targets()'s default applies

# The parameters exp 51 widened over exps 46-49, (low, high) uniform on the natural scale; applied in nat_prior and tx_prior above and listed
# here for the record (exp 51's prior_review.md)
widened = sc.objdict(pi=(0.1, 1.0), sym_dead_1995=(0.1, 1.0), zeta=(0.2, 1.0), r2019=(0.1, 0.7), half_life=(2.5, 10.0))

# One parameter per arm, uniform (low, high); arm 0 has none
arm_prior = {1: ('r', 0.0, 2.0), 2: ('q', 0.5, 1.0), 3: ('rho94', 0.0, 0.5)}

names = nat_names + list(tx_prior) # The 29 common parameters, in order


# The treatment inputs calibrated rather than solved, adopted from `experiments/53_calibrated_treatment_inputs` (user, 2026-12-19): mu_f as a
# fraction v of the deaths rule's limit, loss to follow-up at four knot years, and the two inputs exp 53's arm 2 freed. As (kind, lo, hi)
x_pub = 0.30  # The public sector's clinically diagnosed share, held fixed; only the sectors' ratio is identified, since f absorbs the level
h_knot_years = [1999, 2003, 2014, 2023]
calibrated_prior = sc.objdict(
    v_mu      = ('uniform', 0.0, 1.0),  # mu_f = v x mu_f_limit(), so the deaths rule holds by construction and no draw is rejected for it
    h1999     = ('log', 0.158, 1.42),   # Loss to follow-up at the knot years, the solved values divided and multiplied by 3. Log scales: they
    h2003     = ('log', 0.049, 0.44),   # span more than an order of magnitude. Deliberately generous, since the lost-share targets set h and
    h2014     = ('log', 0.039, 0.35),   # the priors only have to avoid binding. No monotonicity is imposed: the targets impose the fall
    h2023     = ('log', 0.013, 0.12),
    or_sector = ('uniform', 3.5, 6.8),  # The clinically diagnosed odds ratio between sectors (the review's range; 4.33 at v14's fixed shares)
    x_u       = ('uniform', 0.84, 1.0), # The clinically diagnosed share of unnotified private courses (the review's 0-16% confirmed)
)


def x_priv_from_or(r, pub=x_pub):
    """ The private sector's clinically diagnosed share from its odds ratio against the public sector's """
    o = r*pub/(1 - pub)
    return float(o/(1 + o))


def or_from_x_priv(priv, pub=x_pub):
    """ The odds ratio the two shares give (4.33 at v14's fixed 0.30 and 0.65) """
    return float((priv/(1 - priv))/(pub/(1 - pub)))


def tau(f):
    """ The true-TB share of unnotified private courses, 1 - x_u f (exp 48) """
    return 1 - x_u*f


def ppf(kind, a, b, u):
    """ A prior's quantile function: 'uniform' U(a, b), 'log' log-uniform (a, b), 'beta' Beta(a, b), 'scaled_beta' `u_pre_top` x Beta(a, b),
    'truncnorm' Normal(a, b) truncated at 0 """
    if kind == 'uniform':
        return float(a + u*(b - a))
    if kind == 'log':
        return float(np.exp(np.log(a) + u*(np.log(b) - np.log(a))))
    if kind == 'beta':
        return float(stats.beta(a, b).ppf(u))
    if kind == 'scaled_beta':
        return float(u_pre_top*stats.beta(a, b).ppf(u))
    if kind == 'truncnorm':
        return float(stats.truncnorm(-a/b, np.inf, loc=a, scale=b).ppf(u))
    errormsg = f'Unknown prior kind {kind!r}'
    raise ValueError(errormsg)


def cdf(kind, a, b, v):
    """ The inverse of `ppf`: a value's place on the unit cube """
    if kind == 'uniform':
        return float((v - a)/(b - a))
    if kind == 'log':
        return float((np.log(v) - np.log(a))/(np.log(b) - np.log(a)))
    if kind == 'beta':
        return float(stats.beta(a, b).cdf(v))
    if kind == 'scaled_beta':
        return float(stats.beta(a, b).cdf(v/u_pre_top))
    if kind == 'truncnorm':
        return float(stats.truncnorm(-a/b, np.inf, loc=a, scale=b).cdf(v))
    errormsg = f'Unknown prior kind {kind!r}'
    raise ValueError(errormsg)


class Space:
    """
    An arm's parameters on the unit cube. `names` lists them in order: the 29 common parameters, the arm's own if it has one, then any an
    experiment adds through `extra`. `from_unit(z)` maps a point of the cube to the parameter dict `to_pars()` and `draw()` take.

    Arms (exp 51): 0 none; 1 the false-positive factor r; 2 the recording factor q; 3 unnotified private treatment before 1995 (rho94).

    An experiment subclasses this to add parameters: pass `extra` as {name: (kind, lo, hi)}, with any kind `ppf()` takes, and override
    `finalise()` for any value derived from them (exp 53). `drop` leaves parameters out, for one that replaces them (exp 55); `to_pars()` must
    then do without them.
    """

    def __init__(self, arm=3, extra=None, drop=None):
        if arm not in [0, 1, 2, 3]:
            errormsg = f'Arm must be 0, 1, 2 or 3, not {arm}'
            raise ValueError(errormsg)
        self.arm = arm
        self.extra = sc.objdict(extra or {})
        self.drop = list(drop or [])
        self.names = [k for k in list(names) + ([arm_prior[arm][0]] if arm in arm_prior else []) + list(self.extra) if k not in self.drop]
        missing = [k for k in self.drop if k not in list(names) + [v[0] for v in arm_prior.values()]]
        if missing:
            errormsg = f'Cannot drop {missing}: not parameters of this space'
            raise ValueError(errormsg)

    def finalise(self, x):
        """ Values derived from `extra`'s parameters; a subclass overrides it, and the default adds nothing """
        return x

    def __repr__(self):
        return f'Space(arm={self.arm}): {len(self.names)} parameters'

    def from_unit(self, z):
        """ A point of the unit cube -> a parameter dict """
        z = np.asarray(z, dtype=float)
        if z.shape != (len(self.names),):
            errormsg = f'Expected {len(self.names)} coordinates, got {z.shape}'
            raise ValueError(errormsg)
        u = dict(zip(self.names, z))
        x = {}
        for k in nat_names:
            if k in u:
                lo, hi, log = nat_prior[k]
                x[k] = ppf('log' if log else 'uniform', lo, hi, u[k])
        for k, (kind, a, b) in tx_prior.items():
            if k in u:
                x[k] = ppf(kind, a, b, u[k])
        x['split'] = True      # Returns after unnotified private treatment split into relapse and staying symptomatic (exp 47)
        x['x_u'] = x_u         # The true-TB share of unnotified courses from f (exp 48)
        x['unn_death'] = True  # TB deaths on unnotified private treatment (exp 50)
        if self.arm in arm_prior and arm_prior[self.arm][0] in u:
            k, lo, hi = arm_prior[self.arm]
            x[k] = ppf('uniform', lo, hi, u[k])
        for k, (kind, a, b) in self.extra.items():
            x[k] = ppf(kind, a, b, u[k])
        return self.finalise(x)

    def to_unit(self, x):
        """ A parameter dict -> its point on the unit cube (the inverse of from_unit, for named starting points) """
        z = []
        for k in self.names:
            v = x[k]
            if k in nat_prior:
                lo, hi, log = nat_prior[k]
                z.append((np.log(v) - np.log(lo))/(np.log(hi) - np.log(lo)) if log else (v - lo)/(hi - lo))
            elif k in tx_prior:
                kind, a, b = tx_prior[k]
                z.append(cdf(kind, a, b, v))
            elif k in self.extra:
                kind, lo, hi = self.extra[k]
                z.append(cdf(kind, lo, hi, v))
            else:
                _, lo, hi = arm_prior[self.arm]
                z.append((v - lo)/(hi - lo))
        return np.clip(np.array(z, dtype=float), 1e-6, 1 - 1e-6)


class SpaceCalibrated(Space):
    """
    The adopted parameter space (user, 2026-12-19; `experiments/53_calibrated_treatment_inputs`): an arm's parameters plus the treatment
    inputs that used to be solved from WHO's recorded outcomes before each run, or held fixed.

    With `extra`, an experiment adds its own parameters on top, as it would to `Space`, and with `drop` it leaves some out. 37 parameters at
    arm 3, against `Space(3)`'s 30. `shape` is the path of the untreated TB death rate's fall between its two calibrated levels (`sym_dead_knots`):
    'linear' as exp 53 ran it, 'exponential' in the adopted model (exp 54's arm 3). Neither is a parameter.
    """

    def __init__(self, arm=3, extra=None, drop=None, shape='linear'):
        both = sc.objdict(calibrated_prior)
        both.update(sc.objdict(extra or {}))
        super().__init__(arm=arm, extra=both, drop=drop)
        self.shape = str(shape)

    def __repr__(self):
        return f'SpaceCalibrated(arm={self.arm}, {self.shape}): {len(self.names)} parameters'

    def finalise(self, x):
        """ h as a dict over its knot years, the private sector's clinically diagnosed share from the calibrated odds ratio, and the path of
        the TB death rate's fall """
        x['h_knots'] = {y: x[f'h{y}'] for y in h_knot_years}
        x['x_priv'] = x_priv_from_or(x['or_sector'])
        x['sym_dead_shape'] = self.shape
        return x


def nat_to_pars(theta):
    """
    Exp 24's map: a vector over `all_nat_names` -> the natural history (tbsim/fastode parameters, rates per year) and the trend values
    (the TB death rate in 1995 and 2024, notified coverage in 2010 and 2024)
    """
    t = dict(zip(all_nat_names, np.asarray(theta, dtype=float)))
    nat = dict(beta=t['beta'], trans_asymp=t['trans_asymp'], rr_reinfection_cleared=t['pi'], rr_reinfection_rec=t['pi'],
               rr_reinfection_treat=t['pi'], rr_reinfection_inf=t['pi'], inf_cle=t['inf_cle'], inf_non=t['inf_non'], inf_asy=t['inf_asy'],
               k_latent=t['k_latent'], inf_non_remote=t['phi']*t['inf_non'], inf_asy_remote=t['phi']*t['inf_asy'], non_rec=t['non_rec'],
               non_asy=t['non_asy'], asy_non=t['asy_non'], asy_sym=t['asy_sym'], sym_asy=t['sym_asy'], sym_dead=t['sym_dead_1995'], mu=1/70)
    trend = sc.objdict(
        sym_dead_1995  = t['sym_dead_1995'],
        sym_dead_2024  = t['sym_dead_1995'] - t['sym_dead_frac']*(t['sym_dead_1995'] - 0.05), # tb_LAI_TPT's SYM_DEAD_FLOOR
        tx_covg_2010   = t['tx_covg_2010_frac']*t['tx_covg_2024'],
        tx_covg_2024   = t['tx_covg_2024'],
        efficacy_1995  = t['efficacy_1995'],
        efficacy_2024  = t['efficacy_1995'] + t['efficacy_frac']*(0.95 - t['efficacy_1995']), # tb_LAI_TPT's EFF_CEIL
        p_relapse      = t['p_relapse'],
        over_detection = t['over_detection'],
        sym_dead_shape = 'linear', # Exp 54's option; `to_pars` overrides it from the parameter dict
        total          = None,     # Exp 55's option; `to_pars` fills it in when the single coverage schedule's parameters are there
        true           = None,     # Exp 55 arm 2's option; `to_pars` fills it in when the two total-coverage knots are there
    )
    return nat, trend


total_names = ['tx_total_2024', 'tx_total_2010_frac', 'tx_total_1994_frac', 'u2004', 'u2024_frac'] # Exp 55's five, in order
total_replaces = ['tx_covg_2024', 'tx_covg_2010_frac', 'u_pre', 'r2019', 'r2024', 'rho94']                # The six they stand in for


def total_coverage(x):
    """
    Exp 55's single treatment schedule, from the five parameters in `total_names`, as `v14_schedules(total=)` takes it: total coverage at the
    three knots and the unnotified share at its two. Each knot of total coverage is a fraction of the next, so coverage cannot fall, and the
    unnotified share in 2024 is a fraction of its level over 2004-2015. None if the parameters are not there.
    """
    if 'tx_total_2024' not in x:
        return None
    t2024 = float(x['tx_total_2024'])
    t2010 = float(x['tx_total_2010_frac'])*t2024
    return sc.objdict(t1994=float(x['tx_total_1994_frac'])*t2010, t2010=t2010, t2024=t2024, u2004=float(x['u2004']),
                      u2024=float(x['u2024_frac'])*float(x['u2004']))


true_names = ['tx_true_2024', 'tx_true_2010_frac']          # Exp 55 arm 2's two, in order
true_replaces = ['tx_covg_2024', 'tx_covg_2010_frac']       # The two they stand in for


def true_coverage(x):
    """
    Exp 55 arm 2's coverage knots, from the two parameters in `true_names`, as `v14_schedules(total_true=)` takes them: the annual coverage of
    symptomatic TB by courses of every kind that reach people who really have TB, in 2010 and 2024. The 2010 value is a fraction of the 2024
    one, so total coverage cannot fall. None if the parameters are not there.
    """
    if 'tx_true_2024' not in x:
        return None
    t2024 = float(x['tx_true_2024'])
    return sc.objdict(t2010=float(x['tx_true_2010_frac'])*t2024, t2024=t2024)


def to_pars(x):
    """ A parameter dict -> the natural history, the trend and v14's treatment values (efficacy, p_relapse and over_detection are unused) """
    total, true = total_coverage(x), true_coverage(x)
    gone = dict(nat_fixed) # The parameters a coverage option replaces are unused, and read as 0 by exp 24's map
    gone.update({k: 0.0 for k in total_replaces} if total is not None else {})
    gone.update({k: 0.0 for k in true_replaces} if true is not None else {})
    nat, trend = nat_to_pars([x[k] if k in x else gone[k] for k in all_nat_names])
    trend.sym_dead_shape = str(x.get('sym_dead_shape', 'linear')) # Exp 54: the path of sym_dead's fall between its two calibrated levels
    trend.total = total                                           # Exp 55: the single coverage schedule, or None for v14's two
    trend.true = true                                             # Exp 55 arm 2: total coverage at v14's two knots, or None
    pi = nat['rr_reinfection_treat']
    get = lambda k: x[k] if total is None else x.get(k, gone[k])
    tx = sc.objdict(c=x['alpha']*e, sigma=x['sigma'], kappa=x['kappa'], psi=x['psi'], half_life=x['half_life']/12, mu0=x['u_mu']*trend.sym_dead_2024,
                    rr_treat=pi + x['omega']*(1 - pi), f=x['f'], u_pre=get('u_pre'), r2019=get('r2019'), r2024=get('r2024'), zeta=x['zeta'],
                    unn_death=bool(x.get('unn_death', False)), delta=float(x.get('delta', 0.0)))
    if 'v_mu' in x: # Exp 53: mu_f calibrated as a fraction v of the deaths rule's limit, which phase 1 in the binding year (2024) sets
        tx.mu_f = mu_f_limit(trend, tx.c, x['u_mu'])*x['v_mu']
    elif 'mu_f_knots' in x: # mu_f given by year instead, which only exp 53's check that given values reproduce solved ones uses
        tx.mu_f = {int(k): float(v) for k, v in x['mu_f_knots'].items()}
    if 'h_knots' in x: # Exp 53: loss to follow-up calibrated at the knot years instead of solved
        tx.h_knots = {int(k): float(v) for k, v in x['h_knots'].items()}
    if 'x_priv' in x: # Exp 53, arm 2: the sectors' clinically diagnosed shares freed through their odds ratio
        tx.x_priv = float(x['x_priv'])
    return nat, trend, tx


def mu_f_limit(trend, c, u_mu):
    """
    The largest TB death rate on a failing course the deaths rule allows (exp 53). The rule is that the TB death hazard on treatment, averaged
    over the two tracks, never exceeds `sym_dead` in the year the course starts. Phase 1 binds, its average being mu_0 + (1 - c) mu_f against
    pi_k mu_f in phases 2 and 3 with pi_3 < pi_2 < 1 - c; `sym_dead` falls over time, so the binding year is 2024, where mu_0 = u_mu sym_dead_2024.
    """
    return float(trend.sym_dead_2024*(1 - u_mu)/(1 - c))


def zeta_at(tx, y):
    """ Exp 50's phase-in of zeta: zeta + delta (1 - zeta) before 2015, linear to zeta by 2019 (delta = 0: zeta in every year) """
    pre = tx.zeta + tx.delta*(1 - tx.zeta)
    return float(np.interp(y, [2015.0, 2019.0], [pre, tx.zeta]))


def sym_dead_knots(trend):
    """
    The knots of `sym_dead`'s fall from its 1995 value to its 2024 value, to be read with linear interpolation and held constant outside.

    `trend.sym_dead_shape` picks the path between the two, which are calibrated either way (exp 54):

    - 'linear' (the default): the two endpoints, as v14 has it.
    - 'exponential': a constant proportional rate lambda = ln(1995 value / 2024 value) / 29, given as yearly knots, since Starsim's
      `ss.timeseries` interpolates by step, linearly or by a cosine, not exponentially. The chord's error within a year is about lambda^2/8,
      under 0.03% of the level at the posterior's lambda.
    """
    a, b = float(trend.sym_dead_1995), float(trend.sym_dead_2024)
    shape = trend.get('sym_dead_shape', 'linear')
    if shape == 'linear':
        return {1995.0: a, 2024.0: b}
    if shape == 'exponential':
        lam = np.log(a/b)/29.0 if b > 0 and a > b else 0.0
        return {float(y): float(a*np.exp(-lam*(y - 1995))) for y in range(1995, 2025)}
    errormsg = f"sym_dead_shape is 'linear' or 'exponential', not {shape!r}"
    raise ValueError(errormsg)


def sym_dead_at(trend, y):
    """ The TB death rate of symptomatic TB in year y, from `sym_dead_knots`: constant before 1995 and after 2024 """
    k = sym_dead_knots(trend)
    return float(np.interp(y, sorted(k), [k[j] for j in sorted(k)]))
