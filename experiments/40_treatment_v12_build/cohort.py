"""
Exp 40, stage 1: the reparameterised course (treatment_parameters_v12.docx) on its own. A cohort with symptomatic TB starts treatment over its
first 2 years, with natural history and transmission off and a fixed background death rate, and is followed to year 5. Per course, every
solver's outcome shares are compared with the closed form (tbode4.outcome_shares_v12()), at h, mu_f and kappa solved for each setting and year
(tbode4.solve_v12()). Then every starting state, with the pitfall checks.

Solvers: fastode_age (monthly, weekly), TBTreatV12 in v4's ODE (weekly), TBTreatV12 as agents (weekly, 1,000,000).

    v4/.venv/bin/python experiments/40_treatment_v12_build/cohort.py
"""
import os
os.environ.setdefault('NUMBA_NUM_THREADS', '1')
import sys
import warnings
import numpy as np
import pandas as pd
import sciris as sc
import starsim as ss
import tbode4
from tbode4 import fastode as fo, fastode_age as fa

here = sc.thispath(__file__)
wk = 7/365 # Starsim's weekly step (years)
n_agents = 1_000_000
start, stop, t_off = 2000.0, 2005.0, 2002.0 # Starts at rate theta from 2000 to 2002, then none; followed to 2005
theta = 3.0 # Per year: 99.75% start within 2 years; within a step, starts are nearly uniform (as the conveyor assumes)
e = 0.95 # Trial efficacy of a completed regimen; c = alpha e
d = 0.0388 # WHO's died share (exp 35's schedule, constant)
ell = {1999: 0.2062, 2014: 0.0558, 2023: 0.0193} # WHO's lost share at three knots (exp 35's schedule)
bg = {1999: 0.0061, 2014: 0.0053, 2023: 0.0052} # Background death rate of people with symptomatic TB, mean over exp 35's 400 draws (carve_out.csv)
sym_dead_2024 = 0.15 # Exp 37's posterior median of sym_dead_1995 × sym_dead_frac (0.30 × 0.50); mu0 = u × this
nat0 = dict(beta=0, trans_asymp=0, inf_cle=0, inf_non=0, inf_asy=0, non_rec=0, non_asy=0, asy_non=0, asy_sym=0, sym_asy=0, sym_dead=0.0) # Natural history off
fa_zero = dict(nat0, k_latent=0, inf_non_remote=0, inf_asy_remote=0, mu=0)

# Settings: (alpha, sigma, eta, u) spanning the priors U(0.6, 0.95), U(0.5, 0.9), U(0, 0.1), U(0, 1); psi and the half-life at their centres
# (2.5; 3.5 months) unless varied; one stress setting with eta and 1 − sigma near their upper bounds, at 1999's high loss to follow-up
mid = dict(alpha=0.775, sigma=0.70, eta=0.05, u=0.5, psi=2.5, half_life=3.5/12)
settings = sc.objdict(
    low     = dict(mid, alpha=0.65, sigma=0.55, eta=0.01, u=0.1),
    mid     = dict(mid),
    high    = dict(mid, alpha=0.90, sigma=0.85, eta=0.09, u=0.9),
    mixed_1 = dict(mid, alpha=0.65, sigma=0.85, eta=0.05, u=0.9),
    mixed_2 = dict(mid, alpha=0.90, sigma=0.55, eta=0.09, u=0.5),
    mixed_3 = dict(mid, alpha=0.775, sigma=0.70, eta=0.01, u=0.1),
    psi_lo  = dict(mid, psi=1.9), # Normal(2.5, 0.3): ± 2 SD
    psi_hi  = dict(mid, psi=3.1),
    hl_lo   = dict(mid, half_life=2.5/12), # U(2.5, 4.5) months
    hl_hi   = dict(mid, half_life=4.5/12),
    stress  = dict(mid, alpha=0.65, sigma=0.52, eta=0.098, u=0.5),
)
years = sc.objdict({k: ([1999] if k == 'stress' else list(ell)) for k in settings})
solvers = sc.objdict(fa_month=('fastode_age', 1/12), fa_week=('fastode_age', wk), v4_ode=('ode', wk), agents=('abm', wk))
outputs = ['died_tb', 'died_bg', 'died', 'lost', 'lost_cured', 'complete_cure', 'relapse', 'hidden', 'recorded_failure', 'success']


def solve(s, year, step):
    """ The phases (whole steps), q_k, and the solved h, mu_f and kappa for setting s in a year, at this step """
    w = tbode4.phase_lengths(0.5, 1/6, step)
    q = tbode4.q_phases(s['psi'], w)
    c, mu0 = s['alpha']*e, s['u']*sym_dead_2024
    r = tbode4.solve_v12(c, mu0, d, ell[year], s['eta'], s['sigma'], w, q, bg=bg[year])
    return sc.objdict(w=w, q=q, c=c, mu0=mu0, bg=bg[year], half_life=s['half_life'], sigma=s['sigma'], kappa=r.kappa, mu_f=r.mu_f, h=r.h,
                      feasible=r.feasible, reason=r.reason, residual=r.residual,
                      deaths_rule=bool(mu0 <= sym_dead_2024 and mu0 + r.mu_f <= sym_dead_2024)) # mu0 ≤ sym_dead and mu0 + mu_f ≤ sym_dead


def closed(p):
    o = tbode4.outcome_shares_v12(p.c, p.mu0, p.mu_f, p.h, p.q, p.w, p.sigma, p.kappa, bg=p.bg, half_life=p.half_life)
    o.eta = o.hidden/o.success
    return o


#%% The runs

class CourseLog(ss.Analyzer):
    """ Agents: each course's outcome by its number (first course, or a restart after recorded failure), and the delay from completing the fail track to relapse """
    def init_post(self):
        super().init_post()
        self.n = np.zeros(2*len(self.sim.people) + 10, dtype=np.int16) # Courses started, per agent
        self.t_rel = np.full(len(self.n), np.nan) # When the agent entered relapsing
        self.tally = {k: sc.objdict({x: 0 for x in ['starts', 'died_tb', 'lost', 'lost_cured', 'complete_cure', 'relapse', 'hidden', 'recorded_failure']}) for k in ['first', 'later']}
        self.delays = []
        return

    def _grow(self, u):
        if len(u) and u.max() >= len(self.n):
            extra = int(u.max()) + 1
            self.n = np.concatenate([self.n, np.zeros(extra, dtype=self.n.dtype)])
            self.t_rel = np.concatenate([self.t_rel, np.full(extra, np.nan)])
            self.on = np.concatenate([self.on, np.zeros(extra, dtype=bool)])

    def _add(self, key, u, course):
        """ Tally an event for agents u, in course number course[u] """
        u = np.asarray(u, dtype=int)
        k = course(u)
        self.tally['first'][key] += int((k == 1).sum())
        self.tally['later'][key] += int((k >= 2).sum())

    def step(self):
        """ An outcome this step belongs to the course an agent was on at the end of the last step (self.on), or else to one started this step;
        self.n counts the courses started up to the end of the last step """
        tb, I = self.sim.diseases.tb, self.sim.diseases.tb.tx_info
        if not hasattr(self, 'on'):
            self.on = np.zeros(len(self.n), dtype=bool)
        get = lambda name: np.asarray(getattr(tb, name).uids, dtype=int)
        cat = lambda names: np.concatenate([get(n) for n in names] + [np.array([], dtype=int)]).astype(int)
        now = float(self.t.now('year'))
        starts = cat(I.start)
        done = cat(I.tx_done_fail)
        relapsed = cat(I.relapse)
        self._grow(np.concatenate([starts, done, relapsed, cat_states(tb, I.states), [0]]).astype(int))
        ended = lambda u: self.n[u] + (~self.on[u]).astype(int) # A course under way at the last step's end, or one started this step
        self._add('died_tb', cat(I.deaths), ended)
        self._add('lost', np.concatenate([cat(I.ltfu_cure), cat(I.ltfu_back)]), ended)
        self._add('lost_cured', cat(I.ltfu_cure), ended)
        self._add('complete_cure', cat(I.tx_cure), ended)
        # Where fail-track completers went; later moves in the same step (a relapse, or a new start from the starting state) are read back
        rel = done[np.isin(done, cat_states(tb, I.relapsing)) | np.isin(done, relapsed)]
        back = done[(np.isin(done, cat_states(tb, I.origins)) | np.isin(done, starts)) & ~np.isin(done, rel)] # Hidden failures, some starting again at once
        rec = done[np.isin(done, cat_states(tb, [n for n in I.states if n.endswith('_1')])) & ~np.isin(done, starts) & ~np.isin(done, rel)] # Recorded failures
        self._add('relapse', rel, ended); self._add('hidden', back, ended); self._add('recorded_failure', rec, ended)
        new = np.concatenate([starts, rec]).astype(int) # The courses started this step
        self._add('starts', new, lambda u: self.n[u] + 1)
        np.add.at(self.n, new, 1)
        self.on[:] = False
        self.on[cat_states(tb, I.states)] = True
        self.t_rel[rel] = now # Those relapsing in the same step have a delay of 0 (within the step)
        self.delays += list(now - self.t_rel[relapsed])
        self.t_rel[relapsed] = np.nan
        return


def cat_states(tb, names):
    return np.concatenate([np.asarray(getattr(tb, n).uids, dtype=int) for n in names] + [np.array([], dtype=int)])


def run_v4(p, solver, origin='symptomatic', n=None, seed=1):
    """ TBTreatV12's cohort in v4's ODE or as agents, weekly """
    rate = ss.peryear(ss.timeseries({start: theta, t_off - 1e-6: theta, t_off: 0.0}, interpolation='linear'))
    tb = tbode4.TBTreatV12(tx_from={origin: rate}, init={origin: 1.0}, c=p.c, sigma=p.sigma, kappa=min(p.kappa, 1.0), half_life=p.half_life, mu0=p.mu0,
                           mu_f=p.mu_f, ltfu=p.h, ltfu_cure=p.q, tx_phase_dur=p.w, mu=p.bg, **nat0)
    size = dict(total_pop=1) if solver == 'ode' else dict(n_agents=n or n_agents, rand_seed=seed)
    log = [CourseLog(name='courses')] if solver == 'abm' else []
    sim = ss.Sim(tb, solver=solver, start=start, stop=stop, dt=ss.days(7), verbose=0, analyzers=log, **size).run()
    r, I = sim.results.tb, tb.tx_info
    tot = lambda names: sum(float(np.sum(r[k].values)) for k in names)
    out = sc.objdict(starts=tot(I.start) + tot(I.restart), died_tb=tot(I.deaths), lost=tot(I.ltfu_cure) + tot(I.ltfu_back), lost_cured=tot(I.ltfu_cure),
                     complete_cure=tot(I.tx_cure), relapse=tot(I.relapse_enter), hidden=tot(I.hidden), recorded_failure=tot(I.restart),
                     back_complete=tot(I.tx_back), relapsed=tot(I.relapse), on_tx_end=sum(float(r[k].values[-1]) for k in I.states))
    out.died_bg = out.starts - (out.died_tb + out.lost + out.complete_cure + out.back_complete + out.relapse + out.hidden + out.recorded_failure + out.on_tx_end) # Every course ends one way
    ever = list(tb.strats.tx_history.labels).index('ever')
    never_end = {k: float(np.asarray(r[k].by('tx_history').values, dtype=float)[-1, 1 - ever]) for k in tb.states if k in r and k != 'susceptible'}
    out.never_not_started = sum(v for k, v in never_end.items() if k != origin) # People never treated anywhere but where they started: should be 0
    out.final = {k: float(r[k].values[-1]) for k in tb.states if k in r}
    out.final_pt = {k: float(np.asarray(r[k].by('tx_history').values, dtype=float)[-1, ever]) for k in tb.states if k in r}
    worse = [k for k in worse_states(origin) if k in r] # Those the model has
    out.worse = float(max(np.max(np.asarray(r[k].values, dtype=float)) for k in worse)) if worse else 0.0
    if solver == 'abm':
        a = sim.analyzers.courses
        out.by_course = {k: dict(v) for k, v in a.tally.items()}
        out.delays = np.array(a.delays)
    return out


def worse_states(origin):
    """ The states a course from `origin` must never lead to (apart from cure to treated): TB states worse than it, and any TB state from no TB """
    order = ['infection', 'non_infectious', 'asymptomatic', 'symptomatic']
    if origin in order:
        return [s for s in order[order.index(origin) + 1:]] + (['relapsing'] if origin != 'symptomatic' else [])
    return order + ['relapsing', 'relapsing_asymptomatic'] if origin in ['susceptible', 'cleared', 'recovered', 'treated'] else []


def run_fa(p, step, origin='symptomatic'):
    """ fastode_age's cohort (run_cohort, mid-step force of infection; there is none) """
    tx = fa.tx_options_v12(step, c=p.c, sigma=p.sigma, kappa=min(p.kappa, 1.0), half_life=p.half_life, mu0=p.mu0, mu_f=p.mu_f, ltfu=p.h, ltfu_cure=p.q,
                           tx_from={origin: lambda y: theta if y < t_off else 0.0})
    with warnings.catch_warnings():
        warnings.simplefilter('ignore') # Empty age groups as the cohort ages
        f = fa.run_cohort(fo.make_pars(**fa_zero, tx_rate=0.0), step, start, stop, table={} if origin == 'susceptible' else {origin: 1.0},
                          demog=fa.ConstantDemography(fa.cohort_grid(step), bg=p.bg), tx=tx, keep_final=True)
    tot = lambda k: float((f[k]*f.population).sum())
    out = sc.objdict(starts=tot('tx_start'), died_tb=tot('deaths'), lost=tot('ltfu')*step, lost_cured=tot('ltfu_cured')*step, complete_cure=tot('cure_complete'),
                     relapse=tot('relapse_enter'), hidden=tot('tx_fail_hidden'), recorded_failure=tot('tx_fail_rec'), complete=tot('tx_complete'),
                     relapsed=tot('relapse')*step, on_tx_end=float(f.on_treatment[-1]*f.population[-1]))
    out.died_bg = out.starts - (out.died_tb + out.lost + out.complete + out.on_tx_end) # tx_complete counts every completion, recorded failures included
    lay = f.layout
    X = f.X[:lay.ns].sum(axis=(1, 2))
    out.final = {lay.names[i]: float(v) for i, v in enumerate(X) if v > 1e-12}
    own = {fa.S} | ({fa.N0, fa.N1} if origin == 'non_infectious' else {fa.origin_index[origin]}) # Never treated: only those who never started
    out.never_not_started = float(sum(v for i, v in enumerate(X[:len(fa.base_states)]) if i not in own and i not in (fa.TR, fa.RL)))
    return out


def shares(o):
    s = sc.objdict({k: o[k]/o.starts for k in ['died_tb', 'died_bg', 'lost', 'lost_cured', 'complete_cure', 'relapse', 'hidden', 'recorded_failure']})
    s.died = s.died_tb + s.died_bg
    s.success = 1 - s.died - s.lost - s.recorded_failure
    s.eta = s.hidden/s.success
    return s


def run_case(key, year, solver, seed=1):
    s = settings[key]
    kind, step = solvers[solver]
    p = solve(s, year, step)
    row = sc.objdict(setting=key, year=year, solver=solver, feasible=p.feasible, reason=p.reason, deaths_rule=p.deaths_rule, h=p.h, mu_f=p.mu_f, kappa=p.kappa,
                     mu0=p.mu0, c=p.c)
    if not p.feasible:
        return row, None
    o = run_fa(p, step) if kind == 'fastode_age' else run_v4(p, kind, seed=seed)
    row.seed = seed
    got, want = shares(o), closed(p)
    for k in outputs + ['eta']:
        row[k], row[f'{k}_closed'] = got[k], want[k]
    row.ell_closed, row.d_closed = ell[year], d
    row.on_tx_end, row.never_not_started, row.starts = o.on_tx_end, o.never_not_started, o.starts
    rr, b = np.log(2)/p.half_life, p.bg
    row.relapsed_share = o.relapsed/o.relapse if o.relapse > 0 else np.nan # Of those entering relapsing, the share relapsing (not dying first)
    row.relapsed_share_closed = rr/(rr + b)
    row.relapse_12_closed = want.relapse_12
    if kind == 'abm':
        dl = o.delays
        row.delay_mean, row.delay_mean_closed = (float(dl.mean()) if len(dl) else np.nan), 1/(rr + b) # Given relapse, the delay is exponential at rr + b
        row.relapse_12_agents = float((dl <= 1.0).sum())/(o.complete_cure + o.relapse) # Relapses within a year of completing ÷ true cures, background deaths competing
        row.relapse_12_bg_closed = want.relapse/want.true_cures*rr/(rr + b)*(1 - np.exp(-(rr + b))) # The same in closed form
        for k in ['first', 'later']:
            t = o.by_course[k]
            for x in ['died_tb', 'lost', 'complete_cure', 'relapse', 'hidden', 'recorded_failure']:
                row[f'{k}_{x}'] = t[x]/t['starts'] if t['starts'] else np.nan
            row[f'{k}_starts'] = t['starts']
    return row, o


def starting_states():
    """ A cohort from each kind of starting state (mid setting, 2014), in each solver; asymptomatic TB with TB death on treatment off (none unless given) """
    rows = []
    origins = ['asymptomatic', 'non_infectious', 'infection', 'susceptible']
    for solver in ['fa_week', 'v4_ode', 'agents']:
        kind, step = solvers[solver]
        p = solve(settings.mid, 2014, step)
        for origin in origins:
            o = run_fa(p, step, origin) if kind == 'fastode_age' else run_v4(p, kind, origin, n=200_000)
            rows.append(sc.objdict(solver=solver, origin=origin, starts=o.starts, recorded_failure=o.recorded_failure, relapse=o.relapse, hidden=o.hidden,
                                   died_tb=o.died_tb, worse=o.get('worse', np.nan), never_not_started=o.never_not_started,
                                   final=', '.join(f'{k} {v:.4f}' for k, v in sorted(o.final.items()) if v > 1e-9)))
    return pd.DataFrame(rows)


if __name__ == '__main__':
    T = sc.timer()
    tbode4.save_versions(here, 'v4')
    if 'states' in sys.argv[1:]: # The starting states only
        starting_states().to_csv(here / 'cohort_states.csv', index=False)
        sys.exit()
    cases = [(k, y, s, i + 1) for i, (k, y, s) in enumerate((k, y, s) for k in settings for y in years[k] for s in solvers)] # A seed per case
    cases += [('mid', 2014, 'agents', 1000 + i) for i in range(8)] # Repeated seeds of one case, to check the agents for bias
    if 'agents' in sys.argv[1:]: # Rerun the agents only, keeping the deterministic solvers' saved rows
        old = sc.load(here / 'cohort.obj')
        keep = [(c, r, o) for c, r, o in zip(old.cases, old.rows, old.raw) if c[2] != 'agents']
        todo = [c for c in cases if c[2] == 'agents']
        new = sc.parallelize(run_case, iterarg=todo, ncpus=tbode4.ncpus, progress=False)
        cases = [c for c, _, _ in keep] + todo
        out = [(r, o) for _, r, o in keep] + list(new)
    else:
        out = sc.parallelize(run_case, iterarg=cases, ncpus=tbode4.ncpus, progress=False)
    rows = [r for r, _ in out]
    df = pd.DataFrame(rows)
    df.to_csv(here / 'cohort.csv', index=False)
    sc.save(here / 'cohort.obj', sc.objdict(cases=cases, rows=rows, raw=[o for _, o in out]))
    st = starting_states()
    st.to_csv(here / 'cohort_states.csv', index=False)
    print(f'Done in {T.toc(output=True):.0f} s')
