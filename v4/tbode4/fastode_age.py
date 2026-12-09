"""
A standalone copy of v4's TB ODE with ages and demography, for calibration (exp 31): `tbode4.fastode`'s TB model and treatment, on a
population by age and sex with WPP's fertility and mortality, as exp 30 runs v4's ODE (CONVENTIONS.md 10).

The TB model is fastode's (the two-state latent model, every rate the same at every age, homogeneous mixing with exposure the share of
the living population in each state, treatment as CONVENTIONS.md 9 with a fixed course), with `mu` = 0 and no replacement of TB deaths.
Demography: deaths by age and sex at WPP's rates, the same in every TB state; births by women's age group into susceptible in the first
age group, as female as the starting population (as v4's ODE with `joint_sex()`); WPP's rates interpolated linearly between its decades.

Two ways of aging (exp 31's README):

- `run_rate()`: a copy of v4's ODE. Age groups of `width` years, aged out of at rate 1/width (as Starsim's compartmental solver does);
  solved as one system of ODEs (`solve_ivp`); the fixed course as Erlang stages; time-varying inputs in continuous time.
- `run_cohort()`: exact aging, for calibration. Age groups one step h wide, each moved up one group at the end of every step. Within a
  step, the TB transitions are expm(Q·h) applied to every age and sex group at once (Q, the transition rates, is the same at every age),
  with the force of infection at mid-step by a predictor-corrector (`foi='mid'`) or at the step's start (`foi='start'`), and inputs at
  mid-step. Deaths are survival exp(−m·h) by group. The fixed course is a conveyor of whole steps, as in Starsim's ODE: K = the course in
  whole steps (nearest), slots 0..K; people starting treatment enter slot 0 during a step, every slot moves along one at its end, and the
  last is released over the next step (half at its start, half at its end), so a course lasts K steps on average.

First-entry incidence (CONVENTIONS.md 5) is counted exactly: non-infectious TB is NON0 (not yet asymptomatic this episode) and NON1, by age.

Inputs: `fastode.make_pars()` parameters, where tx_rate, tx_success and sym_dead may be functions of calendar year (`schedules()` makes
exp 24's); a `Demography` (WPP rates, frozen or not); a starting state from `initial()` (a table of shares by single year of age and sex,
as exp 30's `start.obj`, on WPP's population). Outputs per step as exp 28's `tb_per_step()` (stocks at t_i, flows over the step from t_i),
`yearly()` as exp 28's yearly means, and `targets()` as exp 24's calibration targets.
"""
import numpy as np
import pandas as pd
import sciris as sc
import starsim as ss
from scipy.linalg import expm
from scipy.integrate import solve_ivp
from . import fastode as fo
from .demog import WPP, wpp_edges, sexes, female_share

__all__ = ['Demography', 'ConstantDemography', 'Layout', 'LayoutV12', 'schedules', 'initial', 'tx_options', 'tx_options_v12', 'run_cohort', 'run_rate', 'settle', 'start_table', 'yearly', 'calendar', 'targets', 'tx_targets_v13', 'groups5']

base_states = ['susceptible', 'infection', 'infection_remote', 'cleared', 'recovered', 'non0', 'non1', 'asymptomatic', 'symptomatic', 'treated', 'relapsing']
S, L, M, C, R, N0, N1, A, Y, TR, RL = range(len(base_states))
counter_names = ['first', 'tx_start', 'tb_death', 'tb_death_tx', 'relapse', 'tb_death_tx_cure', 'ltfu', 'ltfu_cured'] # Per-step flows: incidence (with relapses),
# notifications, TB deaths, on failing courses, relapses; and exp 35's: TB deaths on the cure track, losses to follow-up, those cured on being lost
groups5 = sc.objdict({'0-14': (0, 15), '15-29': (15, 30), '30-49': (30, 50), '50-64': (50, 65), '65+': (65, 999)}) # Exp 28's age groups
t_tx = 1994 + 364/365 # tb_LAI_TPT's first treatment knot, 1994-12-31


#%% Inputs

class Demography:
    """
    WPP's rates on an age grid (lower edges `lows`, the last open): death rates by sex and fertility by group, at any year.

    Args:
        lows (array): the groups' lower edges (years)
        country (str): WPP country
        frozen (float): if given, every rate is held at its value in this year (e.g. 1950, for the starting state)
        start_year (int): the year whose population sets the female share at birth (as v4's ODE with joint_sex())
        cohort (bool): rates for exact aging by cohort, groups one step wide: over a step, a group's people age from [g, g+1) to [g+1, g+2)
            (in steps), spending exactly half their person-time in each, so each group takes the mean of its own rate and the next group's.
            With WPP's rate boundaries on the grid, this is exact; the lower edge's rate alone applies changes with age half a step late
        birth_female (str/float): births' female share: 'start' (the starting population's overall share, as v4's ODE gives at starsim d83f4f87 with
            joint_sex()), 'young' (its share at ages 0–4, Starsim's default from 4.0.0rc5; exp 33), or a number; None takes the class default
    """
    birth_female_default = 'young' # As v4's ODE at starsim 0089ac0f (exp 33); 'start' reruns exps 31–32. Class-wide, so the Demography made inside settle() and run_cohort() follows it

    def __init__(self, lows, country='India', frozen=None, start_year=1950, cohort=False, birth_female=None):
        self.lows = np.asarray(lows, dtype=float)
        self.wpp = WPP(country)
        self.frozen = frozen
        self.jd = np.clip(np.digitize(self.lows + 1e-9, wpp_edges) - 1, 0, len(wpp_edges) - 1) # Each group's WPP mortality group
        fa = np.array(self.wpp.fert_ages, dtype=float)
        jf = np.clip(np.digitize(self.lows + 1e-9, fa) - 1, 0, len(fa) - 1)
        self.fertile = (self.lows >= fa[0] - 1e-9) & (self.lows < fa[-1] + 5 - 1e-9) # Ages 10–54 (by the group's lower edge, as v4's ODE)
        self.jf = np.where(self.fertile, jf, 0)
        bf = self.birth_female_default if birth_female is None else birth_female
        _, share, overall = female_share(country, start_year)
        self.p_female = overall if bf == 'start' else float(share[0]) if bf == 'young' else float(bf)
        self.country, self.start_year, self.cohort = country, start_year, cohort
        return

    def year(self, t):
        return self.frozen if self.frozen is not None else t

    def _over_step(self, v):
        """ With cohort=True, each group's rate over a step: the mean of its own and the next group's (the last, open, keeps its own) """
        if not self.cohort:
            return v
        nxt = np.concatenate([v[..., 1:], v[..., -1:]], axis=-1)
        return 0.5*(v + nxt)

    def mx(self, t):
        """ Death rates [sex, group] in year t """
        return self._over_step(self.wpp.mx_at(self.year(t))[:, self.jd])

    def fert(self, t):
        """ Fertility per woman per year, by group, in year t """
        return self._over_step(np.where(self.fertile, self.wpp.asfr_at(self.year(t))[self.jf], 0.0))

    def mx_first(self, t):
        """ The first group's own death rates [sex] (for births during a step, who stay in it) """
        return self.wpp.mx_at(self.year(t))[:, self.jd[0]]


class ConstantDemography:
    """ For cohort checks: one background death rate at every age and sex (per year, `bg`), no births; on run_cohort()'s grid """
    def __init__(self, lows, bg=0.0, p_female=0.5):
        self.lows, self.bg, self.p_female, self.cohort = np.asarray(lows, dtype=float), float(bg), p_female, True
        return

    def mx(self, t):
        return np.full((2, len(self.lows)), self.bg)

    def fert(self, t):
        return np.zeros(len(self.lows))

    def mx_first(self, t):
        return np.full(2, self.bg)


class Layout:
    """
    The compartments of one age and sex group: the 11 base states, each course's compartments (Erlang stages, or conveyor slots 0..K),
    then the counters (per-step flows). `course` is ('stages', k) or ('slots', K)
    """
    def __init__(self, course):
        self.kind, self.k = course
        n = self.k if self.kind == 'stages' else self.k + 1
        self.succ = np.arange(len(base_states), len(base_states) + n)
        self.fail = np.arange(self.succ[-1] + 1, self.succ[-1] + 1 + n)
        self.ns = int(self.fail[-1] + 1) # People's compartments
        self.cnt = {name: self.ns + i for i, name in enumerate(counter_names)}
        self.n = self.ns + len(counter_names)
        self.names = base_states + [f'succ_{i}' for i in range(n)] + [f'fail_{i}' for i in range(n)] + counter_names
        self.counters = list(counter_names)
        self.courses = [self.succ, self.fail]
        self.asym, self.sym, self.pt_active = [A], [Y], []
        return


# The reparameterised course (treatment_parameters_v12.docx; exp 40)
copied = ['susceptible', 'infection', 'infection_remote', 'cleared', 'recovered', 'non0', 'non1', 'asymptomatic', 'symptomatic'] # States with a previously treated copy
origin_index = dict(susceptible=S, infection=L, infection_remote=M, cleared=C, recovered=R, non0=N0, non1=N1, asymptomatic=A, symptomatic=Y, treated=TR)
two_track = ['symptomatic', 'asymptomatic'] # Starting states with a cure and a fail track
cure_only = ['non0', 'non1', 'infection', 'infection_remote'] # Everyone on the cure track: cured unless lost (or dead)
no_tb = ['susceptible', 'cleared', 'recovered', 'treated'] # The cure track with nothing to cure: back to the starting state
counter_names_v12 = counter_names + ['tx_start_pt', 'tx_complete', 'cure_complete', 'relapse_enter', 'tx_fail_hidden', 'tx_fail_rec']
# Added: starts by previously treated people (restarts included); completions (any track); cure-track completions from asymptomatic or symptomatic
# TB; fail-track completions to relapsing; hidden failures (recorded as completed); recorded failures (each a restart, counted in tx_start too)


class LayoutV12:
    """
    The compartments of one age and sex group for the reparameterised course (exp 40): the 11 base states; a previously treated copy of each
    state in `copied` (`treated` and the relapsing states are previously treated already); a relapsing state for each two-track starting state
    other than symptomatic TB (whose is `relapsing`); for each starting state, its cure-track slots 0..K and, for two-track states, fail-track
    slots; then the counters. `pt[i]` is the previously treated copy of compartment i (itself for those previously treated already)
    """
    def __init__(self, K, origins):
        names = list(base_states) + [f'{x}_pt' for x in copied]
        self.pt = {TR: TR, RL: RL}
        for j, x in enumerate(copied):
            self.pt[base_states.index(x)] = len(base_states) + j
        self.origins = list(origins)
        unknown = [o for o in self.origins if o not in origin_index]
        if unknown:
            raise KeyError(f'Treatment can start from {sorted(origin_index)}, not {unknown}')
        self.relapsing = {}
        for o in self.origins:
            if o == 'symptomatic':
                self.relapsing[o] = RL
            elif o in two_track:
                self.relapsing[o] = len(names)
                self.pt[len(names)] = len(names)
                names.append(f'relapsing_{o}')
        self.course = {}
        for o in self.origins:
            cure = np.arange(len(names), len(names) + K + 1)
            names += [f'cure_{o}_{i}' for i in range(K + 1)]
            fail = None
            if o in two_track:
                fail = np.arange(len(names), len(names) + K + 1)
                names += [f'fail_{o}_{i}' for i in range(K + 1)]
            self.course[o] = (cure, fail)
        self.kind, self.k = 'v12', K
        self.ns = len(names)
        self.counters = list(counter_names_v12)
        self.cnt = {name: self.ns + i for i, name in enumerate(self.counters)}
        self.n = self.ns + len(self.counters)
        self.names = names + self.counters
        self.courses = [x for o in self.origins for x in self.course[o] if x is not None]
        self.asym, self.sym = [A, self.pt[A]], [Y, self.pt[Y]]
        self.pt_active = [self.pt[A], self.pt[Y]]
        self.ever = sorted(set(self.pt.values())) # People who have been treated, outside treatment
        return

    def back(self, o):
        """ Where a course from o returns to: o's previously treated copy """
        return self.pt[origin_index[o]]

    def cured(self, o):
        """ Where a cure from o goes: treated, or (without TB) back to the starting state """
        return self.back(o) if o in no_tb else TR


def generator_parts(p, lay, tx=None):
    """
    The transition rates within one group as matrices, dx/dt = Q x: Q = Qc + λ·Ql + θ·s·Qs + θ·(1 − s)·Qf + d·Qd, with λ the force of
    infection on a susceptible (beta × (trans_asymp × A + Y) ÷ the living), θ the rate of starting treatment, s the chance a course cures, and
    d = sym_dead. Rows for counters accumulate flows. In 'slots' courses, people move along the conveyor outside Q.

    With `tx` (exp 35; see tx_options()), failing courses don't die at sym_dead; instead, for each phase k, parts df{k}, dc{k} and l{k} hold
    TB death on the fail and cure tracks and loss to follow-up in that phase's slots, to be multiplied by their rates
    """
    n = lay.n
    parts = sc.objdict({k: np.zeros((n, n)) for k in ['c', 'l', 's', 'f', 'd']})
    def flow(Q, src, dst, rate, counters=()):
        Q[src, src] -= rate
        if dst is not None:
            Q[dst, src] += rate
        for c in counters:
            Q[lay.cnt[c], src] += rate
    Qc, Ql = parts.c, parts.l
    for src, rr in [(S, 1.0), (C, p['rr_reinfection_cleared']), (R, p['rr_reinfection_rec']), (TR, p['rr_reinfection_treat']), (M, p['rr_reinfection_inf'])]:
        flow(Ql, src, L, rr)
    flow(Qc, L, C, p['inf_cle']); flow(Qc, L, N0, p['inf_non']); flow(Qc, L, A, p['inf_asy'], ['first']); flow(Qc, L, M, p['k_latent'])
    flow(Qc, M, C, p['inf_cle']); flow(Qc, M, N0, p['inf_non_remote']); flow(Qc, M, A, p['inf_asy_remote'], ['first'])
    for src in [N0, N1]:
        flow(Qc, src, R, p['non_rec']); flow(Qc, src, A, p['non_asy'], ['first'] if src == N0 else [])
    flow(Qc, A, N1, p['asy_non']); flow(Qc, A, Y, p['asy_sym'])
    flow(Qc, Y, A, p['sym_asy'])
    flow(Qc, RL, Y, 1/p['dur_relapse'], ['first', 'relapse'])
    flow(parts.s, Y, lay.succ[0], 1.0, ['tx_start'])
    flow(parts.f, Y, lay.fail[0], 1.0, ['tx_start'])
    flow(parts.d, Y, None, 1.0, ['tb_death'])
    if tx is None: # Exp 23's treatment: TB death at sym_dead on failing courses
        for j in lay.fail:
            flow(parts.d, j, None, 1.0, ['tb_death_tx'])
    else: # Exp 35's: by phase, death on each track, and loss to follow-up (on the cure track, a share q cured)
        pr = p['tx_p_relapse']
        for k, slots in enumerate(tx.phase_slots):
            parts[f'df{k}'] = np.zeros((n, n)); parts[f'dc{k}'] = np.zeros((n, n)); parts[f'l{k}'] = np.zeros((n, n))
            q = float(tx.ltfu_cure[k])
            for j in slots:
                wt = float(tx.weights[k, j]) # The slot's share of time in this phase
                flow(parts[f'df{k}'], lay.fail[j], None, wt, ['tb_death_tx'])
                flow(parts[f'dc{k}'], lay.succ[j], None, wt, ['tb_death_tx_cure'])
                flow(parts[f'l{k}'], lay.fail[j], Y, wt, ['ltfu'])
                Q, src = parts[f'l{k}'], lay.succ[j]
                Q[src, src] -= wt
                Q[Y, src] += wt*(1 - q)
                Q[TR, src] += wt*q*(1 - pr); Q[RL, src] += wt*q*pr
                Q[lay.cnt['ltfu'], src] += wt; Q[lay.cnt['ltfu_cured'], src] += wt*q
    if lay.kind == 'stages': # Erlang stages: k/D from each to the next; out of the last, cures to treated or relapsing, failures back to symptomatic TB
        rate = lay.k/p['tx_dur']
        for course in [lay.succ, lay.fail]:
            for a, b in zip(course[:-1], course[1:]):
                flow(Qc, a, b, rate)
        pr = p['tx_p_relapse']
        Qc[lay.succ[-1], lay.succ[-1]] -= rate
        Qc[TR, lay.succ[-1]] += (1 - pr)*rate
        Qc[RL, lay.succ[-1]] += pr*rate
        flow(Qc, lay.fail[-1], Y, rate)
    return parts


def _nat_flows(p):
    """ Natural history as (src, dst, rate, counters, part): exp 35's, in generator_parts()'s order, without relapse from `relapsing` """
    out = []
    for src, rr in [(S, 1.0), (C, p['rr_reinfection_cleared']), (R, p['rr_reinfection_rec']), (TR, p['rr_reinfection_treat']), (M, p['rr_reinfection_inf'])]:
        out.append((src, L, rr, [], 'l'))
    out += [(L, C, p['inf_cle'], [], 'c'), (L, N0, p['inf_non'], [], 'c'), (L, A, p['inf_asy'], ['first'], 'c'), (L, M, p['k_latent'], [], 'c'),
            (M, C, p['inf_cle'], [], 'c'), (M, N0, p['inf_non_remote'], [], 'c'), (M, A, p['inf_asy_remote'], ['first'], 'c')]
    for src in [N0, N1]:
        out += [(src, R, p['non_rec'], [], 'c'), (src, A, p['non_asy'], ['first'] if src == N0 else [], 'c')]
    out += [(A, N1, p['asy_non'], [], 'c'), (A, Y, p['asy_sym'], [], 'c'), (Y, A, p['sym_asy'], [], 'c')]
    return out


def generator_parts_v12(p, lay, tx):
    """
    The rates within one group for the reparameterised course (exp 40), as matrices: dx/dt = Q x with
    Q = Qc + λ Ql + d Qd + Σ_o θ_o Q_start,o + μ_0 Q_mu0 + μ_f Q_muf + h Q_ltfu, for λ the force of infection, d = sym_dead, θ_o the rate of starting
    treatment from o, μ_0 the early TB death rate (phase 1, both tracks), μ_f the fail track's TB death rate, h loss to follow-up. Natural
    history applies alike to never and previously treated people (each within their own copies). Completions and restarts happen at the
    conveyor's release, outside Q (run_cohort())
    """
    n = lay.n
    z = lambda: np.zeros((n, n))
    parts = sc.objdict(c=z(), l=z(), d=z(), mu0=z(), muf=z(), ltfu=z(), start=sc.objdict())
    def flow(Q, src, dst, rate, counters=()):
        Q[src, src] -= rate
        if dst is not None:
            Q[dst, src] += rate
        for c in counters:
            Q[lay.cnt[c], src] += rate
    pt = lambda i: lay.pt[i]
    for src, dst, rate, counters, part in _nat_flows(p):
        if src not in (TR, RL): # Never treated
            flow(parts[part], src, dst, rate, counters)
        flow(parts[part], pt(src), pt(dst), rate, counters) # Previously treated
    for y in [Y, pt(Y)]:
        flow(parts.d, y, None, 1.0, ['tb_death'])
    rate_rel = np.log(2)/tx.half_life
    for o, r in lay.relapsing.items(): # Relapse: back to the starting state, a new episode
        flow(parts.c, r, lay.back(o), rate_rel, ['first', 'relapse'])
    for o in lay.origins:
        cure, fail = lay.course[o]
        c = tx.c_by_origin.get(o, tx.c) if o in two_track else 1.0
        Q = z()
        srcs = [origin_index[o]] if o == 'treated' else [origin_index[o], pt(origin_index[o])]
        for src in srcs:
            cn = ['tx_start'] + (['tx_start_pt'] if src in lay.ever else [])
            flow(Q, src, cure[0], c, cn)
            if fail is not None:
                Q[src, src] -= 1 - c
                Q[fail[0], src] += 1 - c
                # (the counters already count every start, at rate c + (1 − c) = 1: add the fail share)
                for cc in cn:
                    Q[lay.cnt[cc], src] += 1 - c
        parts.start[o] = Q
        scale = tx.tb_death.get(o, 0.0)
        back, cured = lay.back(o), lay.cured(o)
        for k, slots in enumerate(tx.phase_slots):
            qk = 0.0 if o in no_tb else float(tx.ltfu_cure[k])
            for j in slots:
                wt = float(tx.weights[k, j])
                if scale > 0 and k == 0:
                    flow(parts.mu0, cure[j], None, wt*scale, ['tb_death_tx_cure'])
                    if fail is not None:
                        flow(parts.mu0, fail[j], None, wt*scale, ['tb_death_tx'])
                if scale > 0 and fail is not None:
                    flow(parts.muf, fail[j], None, wt*scale, ['tb_death_tx'])
                Ql = parts.ltfu
                Ql[cure[j], cure[j]] -= wt
                Ql[back, cure[j]] += wt*(1 - qk)
                Ql[cured, cure[j]] += wt*qk
                Ql[lay.cnt['ltfu'], cure[j]] += wt
                Ql[lay.cnt['ltfu_cured'], cure[j]] += wt*qk
                if fail is not None:
                    flow(Ql, fail[j], back, wt, ['ltfu'])
    return parts


def tx_options_v12(h, c, sigma, kappa, half_life, mu0, mu_f, ltfu, ltfu_cure, tx_from=None, tb_death=None, c_by_origin=None, tx_dur=0.5, phase_dur=1/6):
    """
    The reparameterised course (treatment_parameters_v12.docx; exp 40) for run_cohort(): exp 35's conveyor and phases (tx_options()), and
    - c: the cure-track share for courses from symptomatic or asymptomatic TB (α e); c_by_origin: {state: c} to differ by starting state
    - sigma, kappa: of fail-track completers, the share relapsing; of the rest, the share hidden (recorded as completed)
    - half_life: of the time from completion to relapse (years); relapse returns to the starting state
    - mu0: TB death in the first phase on both tracks; mu_f: on the fail track in every phase (a number or a function of the year); both scaled by
      tb_death {starting state: factor}, default {'symptomatic': 1} (no TB death on treatment from other states unless given)
    - ltfu: the loss-to-follow-up rate (a number or a function of the year); ltfu_cure: q by phase, as tx_options()
    - tx_from: {starting state: rate of starting treatment (a number or function of the year), or None for p's tx_rate}; default {'symptomatic': None}.
      'non_infectious' stands for both non-infectious states (non0, non1)
    """
    tx = tx_options(h, tx_dur=tx_dur, phase_dur=phase_dur, ltfu=ltfu, ltfu_cure=ltfu_cure)
    origins = {'symptomatic': None} if tx_from is None else dict(tx_from)
    if 'non_infectious' in origins:
        rate = origins.pop('non_infectious')
        origins.update(non0=rate, non1=rate)
    tb_death = {'symptomatic': 1.0} if tb_death is None else dict(tb_death)
    if 'non_infectious' in tb_death:
        f = tb_death.pop('non_infectious')
        tb_death.update(non0=f, non1=f)
    tx.update(kind='v12', c=c, sigma=sigma, kappa=kappa, half_life=half_life, mu0=mu0, mu_f=mu_f, origins=origins, tb_death=tb_death,
              c_by_origin=dict(c_by_origin or {}))
    return tx


def value(p, key, t):
    return fo.value(p, key, t)


def schedules(trend):
    """ Exp 24's treatment and sym_dead over calendar time (tb_LAI_TPT's knots, linear between them): tx_rate, tx_success, sym_dead functions of the year """
    cov = lambda y: np.interp(y, [t_tx, 2010.0, 2024.0], [0.0, trend.tx_covg_2010, trend.tx_covg_2024], left=0.0)
    eff = lambda y: np.interp(y, [t_tx, 1995.0, 2024.0], [0.0, trend.efficacy_1995, trend.efficacy_2024], left=0.0)
    sd = lambda y: np.interp(y, [1995.0, 2024.0], [trend.sym_dead_1995, trend.sym_dead_2024])
    return dict(tx_rate=lambda y: float(-np.log1p(-cov(y))), tx_success=lambda y: float(eff(y)), sym_dead=lambda y: float(sd(y)), tx_p_relapse=trend.p_relapse)


#%% The starting state

def population(lows, country='India', year=1950):
    """ WPP's population [sex, group] on the grid `lows` (the last open), each of its groups spread evenly over its years, summing to 1 """
    pyr = ss.data.population(country, year=year)
    plows = np.array(ss.data.age_edges(pyr.index), dtype=float)
    pw = np.append(np.diff(plows), np.inf) # The last population group is open
    widths = np.append(np.diff(lows), np.inf)
    out = np.zeros((2, len(lows)))
    for sx, s in enumerate(sexes):
        vals = pyr[s].values.astype(float)
        for j, lo in enumerate(lows):
            hi = lo + widths[j]
            for q, (pl, w) in enumerate(zip(plows, pw)): # The overlap of the group with each population group, as a share of that group
                ov = min(hi, pl + w) - max(lo, pl)
                if ov > 0:
                    out[sx, j] += vals[q]*(ov/w if np.isfinite(w) else (1.0 if np.isinf(hi) else 0.0))
    return out/out.sum()


def initial(lay, lows, table, share_flagged, pop=None, country='India', year=1950):
    """
    The starting state [compartment, sex, group]: WPP's population on `lows`, split by `table` ({state: shares [sex, single year 0..100]},
    as exp 30's start.obj; every state but susceptible, which takes the rest; or {state: share} the same at every age). Non-infectious TB
    is split into NON1 (a share `share_flagged`, already asymptomatic this episode) and NON0, at every age
    """
    pop = population(lows, country, year) if pop is None else pop
    yr = np.clip(np.floor(lows + 1e-9).astype(int), 0, 100)
    X = np.zeros((lay.n, 2, len(lows)))
    named = {k: i for i, k in enumerate(base_states)}
    rest = np.ones((2, len(lows)))
    for k, v in table.items():
        if k == 'susceptible':
            continue
        sh = np.asarray(v, dtype=float)
        sh = sh[:, yr] if sh.ndim == 2 else np.full((2, len(lows)), float(sh))
        if not np.any(sh > 0):
            continue
        if k == 'non_infectious':
            X[N0] += (1 - share_flagged)*sh*pop
            X[N1] += share_flagged*sh*pop
        elif k in named:
            X[named[k]] += sh*pop
        else:
            raise KeyError(f'A starting share for {k}, which this start does not take')
        rest -= sh
    X[S] = rest*pop
    return X


#%% Outputs

def _stocks(X, lay, lows):
    """ What is recorded of a state: each compartment's total, and the living and active TB by exp 28's five groups, and the living, active and asymptomatic TB at 15+,
    and active TB among the previously treated at 15+ (0 without the copies) """
    tot = X[:lay.ns].sum(axis=(1, 2))
    alive_g = X[:lay.ns].sum(axis=(0, 1))
    active_g = (X[A] + X[Y]).sum(axis=0) if not lay.pt_active else X[lay.asym + lay.sym].sum(axis=(0, 1))
    asym_g = X[A].sum(axis=0) if not lay.pt_active else X[lay.asym].sum(axis=(0, 1))
    pt_g = X[lay.pt_active].sum(axis=(0, 1)) if lay.pt_active else np.zeros_like(alive_g)
    g5 = np.clip(np.digitize(lows + 1e-9, [g[0] for g in groups5.values()]) - 1, 0, len(groups5) - 1)
    a5 = np.bincount(g5, weights=alive_g, minlength=len(groups5))
    p5 = np.bincount(g5, weights=active_g, minlength=len(groups5))
    adult = lows >= 15 - 1e-9
    return tot, a5, p5, np.array([alive_g[adult].sum(), active_g[adult].sum(), asym_g[adult].sum(), pt_g[adult].sum()])


def per_step(year, tot, a5, p5, adult, flows, lay, dt):
    """ Each output per step, as exp 28's tb_per_step(): per person (per year for flows); stocks at index i are at t_i, flows the step from t_i """
    alive = tot.sum(axis=1)
    get = lambda i: tot[:, i]
    fl = lambda k: flows[:, lay.counters.index(k)]
    out = sc.objdict(year=year)
    if lay.pt_active: # With previous treatment's copies
        act, asy = tot[:, lay.asym + lay.sym].sum(axis=1), tot[:, lay.asym].sum(axis=1)
        out.prevalence = act/alive
        out.prop_asymptomatic = asy/act
    else:
        out.prevalence = (get(A) + get(Y))/alive
        out.prop_asymptomatic = get(A)/(get(A) + get(Y))
    out.incidence = fl('first')/alive/dt
    out.notifications = fl('tx_start')/alive/dt
    out.on_treatment = tot[:, np.concatenate(lay.courses)].sum(axis=1)/alive
    out.mortality = (fl('tb_death') + fl('tb_death_tx') + fl('tb_death_tx_cure'))/alive/dt
    out.mortality_tx = (fl('tb_death_tx') + fl('tb_death_tx_cure'))/alive/dt
    out.mortality_tx_cure = fl('tb_death_tx_cure')/alive/dt
    out.ltfu = fl('ltfu')/alive/dt
    out.ltfu_cured = fl('ltfu_cured')/alive/dt
    out.relapse = fl('relapse')/alive/dt
    out.recent, out.remote, out.cleared = get(L)/alive, get(M)/alive, get(C)/alive
    for k, g in enumerate(groups5):
        out[f'prev_{g}'] = p5[:, k]/a5[:, k]
        out[f'share_{g}'] = a5[:, k]/a5.sum(axis=1)
    out['prev_15+'] = adult[:, 1]/adult[:, 0]
    out['prop_asymptomatic_15+'] = adult[:, 2]/adult[:, 1]
    out.alive = alive/alive[0]
    out.tx_start = fl('tx_start')/alive # Per person per step, for targets()
    out.deaths = (fl('tb_death') + fl('tb_death_tx') + fl('tb_death_tx_cure'))/alive
    out.first = fl('first')/alive
    out.population = alive # Shares of the starting population
    if lay.pt_active:
        for k in counter_names_v12[len(counter_names):]:
            out[k] = fl(k)/alive # Per person per step
        out.prev_pt = tot[:, lay.pt_active].sum(axis=1)/tot[:, lay.asym + lay.sym].sum(axis=1) # Previously treated share of prevalent TB
        out['prev_pt_15+'] = adult[:, 3]/adult[:, 1]
        out.ever_treated = tot[:, lay.ever].sum(axis=1)/alive # Outside treatment
    return out


stock_keys = ['prevalence', 'prop_asymptomatic', 'on_treatment', 'recent', 'remote', 'cleared', 'alive', 'prev_15+', 'prop_asymptomatic_15+'] + [f'prev_{g}' for g in groups5] + [f'share_{g}' for g in groups5]
flow_keys = ['incidence', 'notifications', 'mortality', 'mortality_tx', 'relapse', 'mortality_tx_cure', 'ltfu', 'ltfu_cured']
unscaled = ['prop_asymptomatic', 'prop_asymptomatic_15+', 'alive'] + [f'share_{g}' for g in groups5]


def yearly(out, dt):
    """ Yearly means, as exp 28's yearly(): stocks at each step's end, flows over the step, dated by its middle; per 100,000 except shares and population """
    year = np.floor(out.year[1:] - dt/2 + 1e-9).astype(int)
    df = pd.DataFrame({k: (out[k][1:] if k in stock_keys else out[k][:-1])*(1.0 if k in unscaled else 1e5) for k in stock_keys + flow_keys})
    df['year'] = year
    return df.groupby('year').mean()


def calendar(out):
    """
    By calendar year: stocks on 1 January, and flows as totals over the year per 100,000 of the population on its 1 January (shares unscaled).
    Unlike yearly(), these don't depend on the step. A year's flow is the rate over the steps from its 1 January to the next, × 1 year: on grids
    that tile years (quarter-year, monthly, 1/52 year) that is their sum, and on Starsim's 7-day weeks it allows for years of 52 or 53 steps (exp 37)
    """
    year = out.year
    first = [int(np.argmin(np.abs(year - y))) for y in range(int(np.ceil(year[0] - 1e-9)), int(np.floor(year[-1] + 1e-9)) + 1)]
    yrs = np.round(year[first]).astype(int)
    df = pd.DataFrame({k: out[k][first]*(1.0 if k in unscaled else 1e5) for k in stock_keys}, index=pd.Index(yrs, name='year'))
    dt = year[1] - year[0]
    pop = out.population
    for k in flow_keys:
        counts = out[k]*pop*dt # People per step (shares of the starting population)
        df[k] = [counts[a:b].sum()/((b - a)*dt)/pop[a]*1e5 if b > a else np.nan for a, b in zip(first[:-1], first[1:])] + [np.nan]
    return df


def targets(out, over_detection):
    """ Exp 24's targets from a run's per-step outputs (point values on 1 January, totals over calendar years; as exp 27's target_values()),
    with prevalence also at 15+ (the survey's ages) """
    year = out.year
    at = lambda y: int(np.argmin(np.abs(year - y)))
    dt = year[1] - year[0]
    def total(k, y): # The rate over the steps starting in year y, × 1 year: their sum on grids that tile years (calendar())
        inside = (year >= y - 1e-9) & (year < y + 1 - 1e-9)
        return out[k][inside].sum()/(inside.sum()*dt)
    prev = lambda y: out.prevalence[at(y)]
    inc = {y: total('first', y) for y in [2015, 2020, 2024]}
    deaths = {y: total('deaths', y) for y in [2015, 2024]}
    notif = (1 + over_detection)*total('tx_start', 2020)
    return dict(prevalence=prev(2020), prevalence_15plus=out['prev_15+'][at(2020)], prop_asymptomatic=out.prop_asymptomatic[at(2020)],
                prev_to_inc=prev(2020)/inc[2020], mort_to_inc=deaths[2024]/inc[2024], prev_to_notif=prev(2020)/notif, inc_ratio=inc[2024]/inc[2015],
                mort_ratio=deaths[2024]/deaths[2015], prev_2040_ratio=prev(2040)/prev(2020))


def tx_targets_v13(out, eta_years=(2019, 2023), notif_year=2019, prev_year=2020):
    """
    The treatment model's outputs for v13's targets (treatment_parameters_v13.docx; exp 41) from a run with tx_options_v12():

    - eta: hidden failures ÷ recorded successes (cure-track completions from symptomatic or asymptomatic TB, fail-track completions to relapsing,
      and the hidden failures), counted from completions over the steps starting in eta_years (inclusive), recorded failure's window
    - notif_pt: the previously treated share of starts (notifications, restarts after recorded failure included) over the steps starting in
      notif_year: the broadened target's share (change 3)
    - prev_pt: the previously treated share of prevalent TB at 15+ on 1 January of prev_year, and odds_ratio, its odds ÷ notif_pt's: outputs
    """
    year = out.year
    over = lambda a, b: (year >= a - 1e-9) & (year < b + 1 - 1e-9)
    tot = lambda k, sel: float((out[k][sel]*out.population[sel]).sum())
    ratio = lambda a, b: a/b if b > 0 else np.nan # nan if nothing to count (no completions or starts in the window)
    e = over(*eta_years)
    hid = tot('tx_fail_hidden', e)
    eta = ratio(hid, tot('cure_complete', e) + tot('relapse_enter', e) + hid)
    n = over(notif_year, notif_year)
    notif_pt = ratio(tot('tx_start_pt', n), tot('tx_start', n))
    prev_pt = float(out['prev_pt_15+'][int(np.argmin(np.abs(year - prev_year)))])
    odds = lambda x: ratio(x, 1 - x)
    return dict(eta=eta, notif_pt=notif_pt, prev_pt=prev_pt, odds_ratio=ratio(odds(prev_pt), odds(notif_pt)))


#%% Exact aging by cohort

def tx_options(h, tx_dur=0.5, phase_dur=None, death_fail=None, death_cure=0.0, ltfu=0.0, ltfu_cure=0.0):
    """
    Exp 35's treatment options for run_cohort(): the course in phases of whole steps (as tbode4.phase_lengths()), TB death on the fail track
    (`death_fail`; None: sym_dead) and on the cure track (`death_cure`), each a number, a function of the year, or a list of these by phase;
    loss to follow-up at `ltfu` (a number or a function of the year); and on the cure track a share `ltfu_cure` of those lost cured (a number,
    a list by phase, or a function of the fraction of the course completed by the middle of the phase)

    The course is a conveyor of K = the course in whole steps (slots 0..K, as run_cohort()). People spend on average half a step in slot 0 (entering
    during a step), a step in each of slots 1..K−1, and half a step in slot K (released half at the start of a step, half at its end): slot j
    covers time on treatment [j − ½, j + ½) (slot 0 [0, ½), slot K [K − ½, K)). Each slot takes each phase's hazards in proportion to its overlap
    with the phase (`weights` [phase, slot])
    """
    from .treat import phase_lengths
    widths = phase_lengths(tx_dur, tx_dur if phase_dur is None else phase_dur, h)
    steps = [int(round(w/h)) for w in widths]
    K = sum(steps)
    bounds = np.cumsum([0] + steps)
    M = len(steps)
    lo = np.clip(np.arange(K + 1) - 0.5, 0, K); hi = np.clip(np.arange(K + 1) + 0.5, 0, K)
    weights = np.array([[max(0.0, min(hi[j], bounds[k + 1]) - max(lo[j], bounds[k]))/(hi[j] - lo[j]) for j in range(K + 1)] for k in range(M)])
    phase_slots = [list(np.flatnonzero(weights[k] > 0)) for k in range(M)]
    mid = [float((bounds[k] + steps[k]/2)/K) for k in range(M)]
    def per_phase(x):
        if isinstance(x, (list, tuple)):
            assert len(x) == M, f'{len(x)} values for {M} phases'
            return list(x)
        return [x]*M
    lc = [ltfu_cure(f) for f in mid] if callable(ltfu_cure) else per_phase(ltfu_cure)
    return sc.objdict(K=K, steps=steps, phase_slots=phase_slots, weights=weights, mid=mid, death_fail=None if death_fail is None else per_phase(death_fail),
                      death_cure=per_phase(death_cure), ltfu=ltfu, ltfu_cure=lc)


def _at(x, t):
    return x(t) if callable(x) else x


def cohort_grid(h, top=100):
    """ Lower edges of groups one step h wide up to `top`, and the open group from there """
    n = int(np.ceil(top/h - 1e-9))
    return np.arange(n + 1)*h


def run_cohort(p, h, start, stop, table=None, share_flagged=0.0, X0=None, demog=None, foi='mid', keep_final=False, tx=None):
    """
    Exact aging (exp 31's option 2): groups one step h wide, from calendar year `start` to `stop`.

    Args:
        p (dict): fastode.make_pars() parameters (mu = 0); tx_rate, tx_success, sym_dead may be functions of calendar year
        h (float): the step and the groups' width (years)
        table, share_flagged: the starting state (see initial()); or X0, a state on this grid
        demog (Demography): on this grid (default: WPP, not frozen)
        foi (str): 'mid' (predictor-corrector) or 'start' (the force of infection at the step's start)
        keep_final (bool): also return the state at the end
        tx (objdict): exp 35's death and loss to follow-up on treatment, from tx_options(); or exp 40's reparameterised course, from
            tx_options_v12(); None: exp 23's treatment

    Returns:
        objdict: per-step outputs (per_step()), with lows, h, and optionally X (the final state)
    """
    lows = cohort_grid(h)
    ng = len(lows)
    demog = Demography(lows, cohort=True) if demog is None else demog
    assert demog.cohort and len(demog.lows) == ng, 'run_cohort() needs a Demography(cohort=True) on its grid'
    v12 = tx is not None and tx.get('kind') == 'v12'
    K = max(1, int(round(p['tx_dur']/h))) if tx is None else tx.K
    lay = LayoutV12(K, tx.origins) if v12 else Layout(('slots', K))
    if X0 is not None and X0.shape[0] != lay.n: # A start from another layout (e.g. a settled run without treatment): its people's compartments by name
        X = np.zeros((lay.n,) + X0.shape[1:])
        X[:len(base_states)] = X0[:len(base_states)]
    else:
        X = initial(lay, lows, table, share_flagged) if X0 is None else X0.copy()
    parts = generator_parts_v12(p, lay, tx) if v12 else generator_parts(p, lay, tx)
    nsteps = int(round((stop - start)/h))
    year = start + np.arange(nsteps + 1)*h
    tot = np.zeros((nsteps + 1, lay.ns)); a5 = np.zeros((nsteps + 1, 5)); p5 = np.zeros_like(a5); adult = np.zeros((nsteps + 1, 4))
    flows = np.zeros((nsteps + 1, len(lay.counters)))
    bg_sym = np.zeros(nsteps + 1) # The background death rate of people with symptomatic TB (weighted by age and sex), at mid-step
    people = np.arange(lay.ns)
    cnt = np.array([lay.cnt[c] for c in lay.counters])
    beta, kappa, pr = p['beta'], p['trans_asymp'], p['tx_p_relapse']
    Xf = X.reshape(lay.n, 2*ng) # A view: [compartment, sex × group]
    rel_flows = np.zeros(len(lay.counters)) # Flows at the conveyors' release in the current step (outside Q)

    if v12:
        def release(frac):
            """ A share frac of the conveyors' last slots leaves (exp 40): the cure track to cured (or back, without TB); the fail track to relapsing
            (sigma), back as hidden failures ((1 − sigma) kappa), or straight into a new course as recorded failures """
            sg, kp = tx.sigma, tx.kappa
            add = lambda name, x: rel_flows.__setitem__(lay.counters.index(name), rel_flows[lay.counters.index(name)] + float(x.sum()))
            for o in lay.origins:
                cure, fail = lay.course[o]
                s_ = frac*Xf[cure[-1]]
                Xf[cure[-1]] -= s_
                Xf[lay.cured(o)] += s_
                add('tx_complete', s_)
                if fail is None:
                    continue
                add('cure_complete', s_)
                f_ = frac*Xf[fail[-1]]
                Xf[fail[-1]] -= f_
                rel, hid, rec = sg*f_, (1 - sg)*kp*f_, (1 - sg)*(1 - kp)*f_
                Xf[lay.relapsing[o]] += rel
                Xf[lay.back(o)] += hid
                c = tx.c_by_origin.get(o, tx.c)
                Xf[cure[0]] += c*rec
                Xf[fail[0]] += (1 - c)*rec
                for name, x in [('tx_complete', f_), ('relapse_enter', rel), ('tx_fail_hidden', hid), ('tx_fail_rec', rec), ('tx_start', rec), ('tx_start_pt', rec)]:
                    add(name, x)
            return
    else:
        sK, fK = lay.succ[-1], lay.fail[-1]
        def release(frac):
            """ A share frac of the conveyors' last slots leaves: cures to treated or relapsing, failures back to symptomatic TB """
            s, f = frac*Xf[sK], frac*Xf[fK]
            Xf[TR] += (1 - pr)*s; Xf[RL] += pr*s; Xf[Y] += f
            Xf[sK] -= s; Xf[fK] -= f
            return

    if v12:
        def force(v, extra=0.0):
            return beta*(kappa*v[lay.asym].sum() + v[lay.sym].sum())/(v[:lay.ns].sum() + extra)
    else:
        def force(v, extra=0.0):
            return beta*(kappa*v[A] + v[Y])/(v[:lay.ns].sum() + extra)

    for i in range(nsteps):
        tot[i], a5[i], p5[i], adult[i] = _stocks(X, lay, lows)
        tm = year[i] + h/2
        if v12:
            sd = value(p, 'sym_dead', tm)
            Qb = parts.c + sd*parts.d + _at(tx.mu0, tm)*parts.mu0 + _at(tx.mu_f, tm)*parts.muf + _at(tx.ltfu, tm)*parts.ltfu
            for o, r in tx.origins.items():
                Qb = Qb + (value(p, 'tx_rate', tm) if r is None else _at(r, tm))*parts.start[o]
        else:
            th, sc_, sd = value(p, 'tx_rate', tm), value(p, 'tx_success', tm), value(p, 'sym_dead', tm)
            Qb = parts.c + th*sc_*parts.s + th*(1 - sc_)*parts.f + sd*parts.d
        if tx is not None and not v12:
            hl = _at(tx.ltfu, tm)
            for k in range(len(tx.phase_slots)):
                Qb = Qb + (sd if tx.death_fail is None else _at(tx.death_fail[k], tm))*parts[f'df{k}'] + _at(tx.death_cure[k], tm)*parts[f'dc{k}'] + hl*parts[f'l{k}']
        mx = demog.mx(tm) # [sex, group]
        ysym = Xf[lay.sym].sum(axis=0) if v12 else Xf[Y]
        bg_sym[i] = float((mx.ravel()*ysym).sum()/ysym.sum()) if ysym.sum() > 0 else np.nan
        surv = np.exp(-mx*h).ravel()
        mh = (mx*h).ravel()
        cfac = np.where(mh > 1e-12, -np.expm1(-mh)/np.where(mh > 1e-12, mh, 1.0), 1.0) # Counters: flows over the step thinned by deaths during it
        women0 = Xf[people][:, :ng].sum(axis=0)

        rel_flows[:] = 0.0
        release(0.5)
        lam0 = force(Xf.sum(axis=1))
        if foi == 'mid':
            P0 = expm((Qb + lam0*parts.l)*h)
            born_pred = h*np.sum(demog.fert(tm)*women0) # The step's births, all susceptible, in the living at its end
            lam1 = force(P0 @ (Xf @ surv), born_pred) # The end of the step, predicted: survival commutes with Q, which acts within a group
            lam = 0.5*(lam0 + lam1)
        else:
            lam = lam0
        P = expm((Qb + lam*parts.l)*h)
        Xf[:] = P @ Xf
        Xf[people] *= surv[None, :]
        Xf[cnt] *= cfac[None, :]
        release(1.0)
        flows[i] = Xf[cnt].sum(axis=1) + rel_flows
        Xf[cnt] = 0.0

        # The conveyors move along one slot
        for course in lay.courses:
            Xf[course[1:]] = Xf[course[:-1]]
            Xf[course[0]] = 0.0

        # Births over the step (women at its start and end), surviving half a step in the first group; then everyone ages one group
        women1 = Xf[people][:, :ng].sum(axis=0)
        births = h*np.sum(demog.fert(tm)*0.5*(women0 + women1))
        X[:, :, -1] += X[:, :, -2]
        X[:, :, 1:-1] = X[:, :, :-2].copy()
        X[:, :, 0] = 0.0
        m0 = demog.mx_first(tm)
        born = expm((Qb + lam*parts.l)*h/2)[:lay.ns, S] # Born on average half a step before its end: half a step of its TB transitions from susceptible
        X[:lay.ns, 0, 0] = demog.p_female*births*np.exp(-m0[0]*h/2)*born
        X[:lay.ns, 1, 0] = (1 - demog.p_female)*births*np.exp(-m0[1]*h/2)*born
    tot[-1], a5[-1], p5[-1], adult[-1] = _stocks(X, lay, lows)
    out = per_step(year, tot, a5, p5, adult, flows, lay, h)
    out.lows, out.h, out.layout = lows, h, lay
    out.bg_sym = bg_sym
    if keep_final:
        out.X = X.copy()
    return out


#%% Aging at a rate: a copy of v4's ODE

def run_rate(p, width, start, stop, t_eval_step, table=None, share_flagged=0.0, stages=12, rtol=1e-8, atol=1e-13):
    """
    Constant-rate aging (exp 31's option 1), as v4's ODE: groups of `width` years up to 100 (100+ open), aged out of at rate 1/width,
    the course as `stages` Erlang stages, solved by solve_ivp (RK45) in continuous time. Outputs at every `t_eval_step` years from `start`
    (e.g. the step of the Starsim run compared with), with flows integrated exactly between them
    """
    lows = np.round(np.arange(0, 100 + 1e-9, width), 6)
    ng = len(lows)
    demog = Demography(lows)
    lay = Layout(('stages', stages))
    X0 = initial(lay, lows, table, share_flagged)[:lay.ns]
    parts = generator_parts(p, lay)
    ns = lay.ns
    cnt = [lay.cnt[c] for c in counter_names]
    beta, kappa = p['beta'], p['trans_asymp']
    age_rate = np.full(ng, 1/width); age_rate[-1] = 0.0

    def rhs(t, z):
        X = z[:ns*2*ng].reshape(ns, 2, ng)
        tot = X.sum(axis=(1, 2))
        lam = beta*(kappa*tot[A] + tot[Y])/tot.sum()
        th, s, sd = value(p, 'tx_rate', t), value(p, 'tx_success', t), value(p, 'sym_dead', t)
        Q = parts.c + lam*parts.l + th*s*parts.s + th*(1 - s)*parts.f + sd*parts.d
        Xf = X.reshape(ns, 2*ng)
        QX = Q[:, :ns] @ Xf
        dX = QX[:ns].reshape(ns, 2, ng) - demog.mx(t)[None]*X
        out_age = X*age_rate
        dX -= out_age
        dX[:, :, 1:] += out_age[:, :, :-1]
        births = np.sum(demog.fert(t)*X[:, 0].sum(axis=0))
        dX[S, 0, 0] += demog.p_female*births
        dX[S, 1, 0] += (1 - demog.p_female)*births
        return np.concatenate([dX.ravel(), QX[cnt].sum(axis=1)])

    n = int(round((stop - start)/t_eval_step))
    year = start + np.arange(n + 1)*t_eval_step
    z0 = np.concatenate([X0.ravel(), np.zeros(len(cnt))])
    sol = solve_ivp(rhs, (start, year[-1]), z0, t_eval=year, method='RK45', rtol=rtol, atol=atol)
    if not sol.success:
        raise RuntimeError(sol.message)
    tot = np.zeros((len(year), ns)); a5 = np.zeros((len(year), 5)); p5 = np.zeros_like(a5); adult = np.zeros((len(year), 4))
    for i in range(len(year)):
        X = np.zeros((lay.n, 2, ng)); X[:ns] = sol.y[:ns*2*ng, i].reshape(ns, 2, ng)
        tot[i], a5[i], p5[i], adult[i] = _stocks(X, lay, lows)
    cum = sol.y[ns*2*ng:].T
    flows = np.vstack([np.diff(cum, axis=0), np.zeros((1, len(cnt)))]) # Index i: the step from t_i
    out = per_step(year, tot, a5, p5, adult, flows, lay, t_eval_step)
    out.lows, out.layout, out.nfev = lows, lay, sol.nfev
    return out


#%% The settled start with ages (exp 30's, in this model)

def settle(p, h, init, share_flagged, years=200, start=1950, foi='mid', drift_years=20):
    """
    Exp 30's starting state in this model: from shares the same at every age (`init`, e.g. exp 27's untreated equilibrium), run `years`
    with `start`'s demography frozen, no treatment and sym_dead at p's value at `start` (pass its 1995 value), by exact aging at step h.
    Returns the final state, and the drift (the largest change in any group's share of any state over the last `drift_years`)
    """
    q = dict(p); q.update(tx_rate=0.0, sym_dead=value(p, 'sym_dead', start))
    lows = cohort_grid(h)
    demog = Demography(lows, frozen=start, cohort=True)
    first = run_cohort(q, h, start, start + years - drift_years, table=init, share_flagged=share_flagged, demog=demog, foi=foi, keep_final=True)
    last = run_cohort(q, h, start + years - drift_years, start + years, X0=first.X, demog=demog, foi=foi, keep_final=True)
    sh = lambda X: X[:last.layout.ns]/np.maximum(X[:last.layout.ns].sum(axis=0), 1e-300)
    drift = float(np.max(np.abs(sh(last.X) - sh(first.X))))
    return sc.objdict(X=last.X, lows=lows, layout=last.layout, drift=drift, years=years)


def start_table(st):
    """ A settled run's shares by single year of age and sex (weighted by its people), as exp 30's start.obj table, and the share of
    non-infectious TB already asymptomatic this episode """
    X, lows, lay = st.X, st.lows, st.layout
    yr = np.clip(np.floor(lows + 1e-9).astype(int), 0, 100)
    pop = X[:lay.ns].sum(axis=0)
    den = np.zeros((2, 101))
    for sx in range(2):
        np.add.at(den[sx], yr, pop[sx])
    def avg(rows):
        num = np.zeros((2, 101))
        v = X[rows].sum(axis=0) if np.ndim(rows) else X[rows]
        for sx in range(2):
            np.add.at(num[sx], yr, v[sx])
        return np.divide(num, den, out=np.zeros_like(num), where=den > 0)
    table = {k: avg(i) for i, k in enumerate(base_states) if k not in ['non0', 'non1']}
    table['non_infectious'] = avg([N0, N1])
    nontot = X[[N0, N1]].sum()
    return table, float(X[N1].sum()/nontot) if nontot > 0 else 0.0
