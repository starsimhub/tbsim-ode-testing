"""
Exp 54's analysis (README, "What is reported"): each run's convergence, every target's posterior predictive against its interval, the
parameters against exp 53's arm 2 and against their priors, both mortality quantities for all four cells of the 2x2 (so each arm is read
against the mortality target it does not fit), TB mortality against WHO's 95% bounds at 2005, 2015, 2020 and 2024, the TB death rate's path
under each shape, the standing trajectories figure and the treatment-outcomes figure (CLAUDE.md).

The 2x2 is over the mortality target (Mort_to_Inc or Mort_to_Prev) and the fall in the TB death rate (linear or exponential). Exp 53's arm 2
is the fourth cell, Mort_to_Inc with a linear fall, and is loaded from its folder.

Usage, from the repo root with PYTHONPATH=v4:
    python experiments/54_mortality_target_and_shape/analysis.py tables    # runs, targets, parameters, the deaths rule (seconds)
    python experiments/54_mortality_target_and_shape/analysis.py reruns    # 100 posterior draws an arm, rerun with their series (minutes)
    python experiments/54_mortality_target_and_shape/analysis.py figures   # every figure, from the saved outputs
"""
import sys
import numpy as np
import pandas as pd
import sciris as sc
import tbode4
from tbode4 import calib

here = sc.thispath(__file__)
sys.path.insert(0, str(here))
import exp54 # noqa: E402

e53 = here.parent / '53_calibrated_treatment_inputs'
arms = [1, 2, 3]
arm_names = {1: '1: Mort_to_Prev, linear fall', 2: '2: Mort_to_Inc, exponential fall', 3: '3: Mort_to_Prev, exponential fall'}
arm_colours = {1: '#1f77b4', 2: '#ff7f0e', 3: '#d62728'}
ref_colour, ref_label = '0.45', 'exp 53 arm 2 (Mort_to_Inc, linear)'
targets_of = {a: exp54.targets54(a) for a in arms}            # Arms 1 and 3 share a set; arm 2 keeps exp 53's
targets = dict(targets_of[2])                                  # The union, for display: both mortality targets
targets['mort_to_prev'] = targets_of[1]['mort_to_prev']
mort_key = {a: exp54.arms[a][0] for a in arms}                 # Which mortality target each arm fits
shape_of = {a: exp54.arms[a][1] for a in arms}
titles = exp54.titles54()
ncpus = tbode4.ncpus
who_years = list(range(1999, 2024)) # WHO's cohort years for recorded outcomes
who_bound_years = [2005, 2015, 2020, 2024] # README: mortality against WHO's bounds at these years


def wquantile(x, w, q):
    """ Weighted quantiles (exp 49's) """
    i = np.argsort(x)
    c = np.cumsum(w[i])
    c = (c - 0.5*w[i])/c[-1]
    return np.interp(q, c, x[i])


def q3(x, w=None):
    x = np.asarray(x, dtype=float)
    return np.nanpercentile(x, [50, 2.5, 97.5]) if w is None else np.array([wquantile(x, w, q) for q in [0.5, 0.025, 0.975]])


fmt3 = lambda q: f'{q[0]:.3g} ({q[1]:.3g}-{q[2]:.3g})'


def sym_dead_path(theta, shape, years):
    """ The untreated TB death rate in each year for every draw of a posterior: `pars.sym_dead_knots`, vectorised.
    Both ends are calibrated (`sym_dead_1995`, and `sym_dead_2024` as a fraction of the way down to 0.05); only the path between them
    changes with the shape. Returns an array of draws by years """
    a = np.asarray(theta['sym_dead_1995'], dtype=float)
    b = a - np.asarray(theta['sym_dead_frac'], dtype=float)*(a - 0.05)
    y = np.clip(np.asarray(years, dtype=float), 1995, 2024)[None, :]
    if shape == 'linear':
        return a[:, None] + (b - a)[:, None]*(y - 1995)/29
    lam = (np.log(a/b)/29)[:, None]
    return a[:, None]*np.exp(-lam*(y - 1995))


#%% Posteriors

def posterior(arm):
    """ An arm's posterior: parameters on their own scales and on the unit cube, outputs, log-likelihoods, each target's term """
    sp = exp54.Space54(arm)
    runs = {int(f.stem.split('seed')[1]): sc.load(f) for f in sorted(here.glob(f'smc_arm{arm}_seed*.obj')) if 'test' not in f.stem}
    z = np.concatenate([np.asarray(r.z) for r in runs.values()])
    X = [sp.from_unit(v) for v in z]
    keys = list(list(runs.values())[0].out_keys)
    P = sc.objdict(arm=arm, space=sp, names=list(sp.names), runs=runs, z=z, out_keys=keys,
                   theta={k: np.array([x[k] for x in X]) for k in sp.names},
                   outs=np.concatenate([np.array([k['values'] for k in r.kept]) for r in runs.values()]),
                   ll=np.concatenate([np.asarray(r.loglik) for r in runs.values()]),
                   rule=np.concatenate([np.array([np.max(k['rule']) for k in r.kept]) for r in runs.values()]),
                   mu_f=np.concatenate([np.array([k['mu_f'][-1] for k in r.kept]) for r in runs.values()]),
                   seed=np.concatenate([np.full(len(r.z), s) for s, r in runs.items()]))
    P.out = {k: P.outs[:, keys.index(k)] for k in keys}
    tg = targets_of[arm]
    P.terms = {k: np.array([calib.target_ll(tg[k], _vals(P, k, tg)[i]) for i in range(len(z))]) for k in tg}
    return P


def _vals(P, k, tg=None):
    """ A target's model value for every draw: a tuple of components for the Dirichlet, a scalar otherwise """
    t = (tg or targets)[k]
    if t['kind'] == 'dirichlet':
        return list(zip(*[P.out[c] for c in t['keys']]))
    return P.out[k]


def posterior53():
    """ Exp 53's arm 2, both seeds pooled: the fourth cell of the 2x2, Mort_to_Inc with a linear fall """
    sp = calib.SpaceCalibrated(3)
    th, outs, ll = {}, [], []
    files = sorted(e53.glob('smc_arm2_seed*.obj'))
    for f in files:
        r = sc.load(f)
        X = [sp.from_unit(v) for v in r.z]
        for k in sp.names:
            th.setdefault(k, []).append(np.array([x[k] for x in X]))
        outs.append(np.array([k['values'] for k in r.kept]))
        ll.append(np.asarray(r.loglik))
        keys = list(r.out_keys)
    outs = np.concatenate(outs)
    return sc.objdict(names=list(sp.names), theta={k: np.concatenate(v) for k, v in th.items()},
                      out={k: outs[:, keys.index(k)] for k in keys}, ll=np.concatenate(ll),
                      runs={int(f.stem.split('seed')[1]): sc.load(f) for f in files})


#%% Tables

def tables():
    P = {a: posterior(a) for a in arms}
    P53 = posterior53()
    seeds = {a: len(P[a].runs) for a in arms}
    L = [f'Experiment 54: SMC on Coiled; 1,000 draws a seed, moved=0.9999, max_moves=100. {len(P[1].names)} parameters, '
         f'{len(targets_of[1])} targets in every arm. Seeds: ' + ', '.join(f'arm {a}: {n}' for a, n in seeds.items()) +
         '. Arm 3 is the adopted one, so it has the second seed.',
         'The 2x2: the mortality target (Mort_to_Inc or Mort_to_Prev) by the fall in the TB death rate (linear or exponential).',
         "Exp 53's arm 2 is the fourth cell (Mort_to_Inc, linear); its two seeds are pooled here."]

    # 1. Each run, with exp 53's arm 2 for comparison
    rows = []
    for lab, runs in [('exp 53 arm 2', P53.runs), *[(f'arm {a}', P[a].runs) for a in arms]]:
        for s, r in runs.items():
            st = pd.DataFrame(r.stages)
            best = float(np.nanmax(r.points.loglik))
            st_counts = _statuses(r)
            rows.append(dict(run=lab, seed=s, parameters=len(r.names), stages=len(st), max_steps=int(st.moves.max()),
                             median_acceptance=round(float(st.acceptance.median()), 3), points=r.runs, model_runs=r.model_runs,
                             rejected=st_counts.get('rejected', 0), no_equilibrium=st_counts.get('no_equilibrium', 0),
                             distinct=len(np.unique(r.z, axis=0)), log_evidence=round(r.log_evidence, 2),
                             best_loglik=round(best, 2), posterior_loglik_median=round(float(np.median(r.loglik)), 2),
                             share_20_below_best=round(float(np.mean(r.loglik < best - 20)), 4), hours=round(r.secs/3600, 2)))
    conv = pd.DataFrame(rows).set_index(['run', 'seed'])
    conv.to_csv(here / 'summary_runs.csv')
    L += ['', '1. Each run. Log evidence compares the two shapes WITHIN a mortality target, never across them: arm 2 against exp 53 arm 2',
          '   (both Mort_to_Inc), and arm 3 against arm 1 (both Mort_to_Prev). A changed likelihood changes the evidence scale.',
          "   Exp 53's two seeds of one arm differ by 0.20, which is the scale of the Monte Carlo error here", conv.to_string()]
    ev = {f'arm {a}': float(np.mean([r.log_evidence for r in P[a].runs.values()])) for a in arms}
    ev['exp 53 arm 2'] = float(np.mean([r.log_evidence for r in P53.runs.values()]))
    L += ['', f"   Mort_to_Inc column: exponential (arm 2) {ev['arm 2']:.2f} - linear (exp 53 arm 2) {ev['exp 53 arm 2']:.2f} = {ev['arm 2'] - ev['exp 53 arm 2']:+.2f}",
          f"   Mort_to_Prev column: exponential (arm 3) {ev['arm 3']:.2f} - linear (arm 1) {ev['arm 1']:.2f} = {ev['arm 3'] - ev['arm 1']:+.2f}"]

    # 1b. Agreement between an arm's seeds, where it has two (exp 49's test: each seed's median inside the other's central 50%)
    rows = []
    for a in arms:
        p = P[a]
        ss = sorted(set(p.seed.tolist()))
        if len(ss) < 2:
            continue
        for k in p.names:
            x1, x2 = p.theta[k][p.seed == ss[0]], p.theta[k][p.seed == ss[1]]
            qa, qb = np.percentile(x1, [25, 50, 75]), np.percentile(x2, [25, 50, 75])
            ok = bool(qb[0] <= qa[1] <= qb[2] and qa[0] <= qb[1] <= qa[2])
            rows.append(dict(arm=a, parameter=k, agree=ok, gap_sd=round(abs(qa[1] - qb[1])/np.std(p.theta[k]), 3),
                             median_1=round(qa[1], 4), median_2=round(qb[1], 4)))
    if rows:
        ag = pd.DataFrame(rows)
        ag.to_csv(here / 'summary_agreement.csv', index=False)
        L += ['', "1b. Agreement between an arm's two seeds (exp 49's test: each seed's median inside the other seed's central 50%)"]
        for a in sorted(set(ag.arm)):
            g = ag[ag.arm == a]
            bad = g[~g.agree]
            L.append(f'  arm {a}: {int(g.agree.sum())} of {len(g)} parameters agree' +
                     ('; disagree: ' + ', '.join(f'{r.parameter} ({r.gap_sd:.2f} SD apart)' for r in bad.itertuples()) if len(bad) else ''))

    # 2. Targets: the posterior predictive against the data
    rows = []
    for k, tt0 in targets.items():
        comps = list(tt0['keys']) if tt0['kind'] == 'dirichlet' else [k]
        for c in comps:
            iv = calib.interval(calib.dirichlet_marginals(tt0)[c]) if tt0['kind'] == 'dirichlet' else calib.interval(tt0)
            ctr = calib.centre(calib.dirichlet_marginals(tt0)[c]) if tt0['kind'] == 'dirichlet' else calib.centre(tt0)
            row = dict(target=titles.get(c, c), data=f'{ctr:.3g}', data_95=f'{iv[0]:.3g}-{iv[1]:.3g}')
            for a in arms:
                if c in P[a].out:
                    q = q3(P[a].out[c])
                    row[f'arm {a}'] = fmt3(q)
                    row[f'in {a}'] = 'yes' if iv[0] <= q[0] <= iv[1] else 'no'
                else: # The mortality target this arm does not fit: table 5 reports it from the reruns
                    row[f'arm {a}'] = 'see table 5'
                    row[f'in {a}'] = '-'
            row['exp 53 arm 2'] = fmt3(q3(P53.out[c])) if c in P53.out else 'see table 5'
            rows.append(row)
    tg = pd.DataFrame(rows).set_index('target')
    tg.to_csv(here / 'summary_targets.csv')
    L += ['', '2. Every target: the posterior predictive, median (95%), against the data interval. "in": is the posterior median inside it.',
          '   Each arm fits one mortality target and predicts the other; the one it fits is marked in table 5', tg.to_string()]

    # 3. Parameters, against exp 53's arm 2 and against their priors
    rows = []
    for k in P[1].names:
        sp = P[1].space
        lo, hi = _prior_range(sp, k)
        row = dict(parameter=k, prior=f'{lo:.3g}-{hi:.3g}')
        for a in arms:
            row[f'arm {a}'] = fmt3(q3(P[a].theta[k])) if k in P[a].theta else '-'
        row['exp 53 arm 2'] = fmt3(q3(P53.theta[k])) if k in P53.theta else '-'
        rows.append(row)
    pa = pd.DataFrame(rows).set_index('parameter')
    pa.to_csv(here / 'summary_parameters.csv')
    L += ['', '3. Parameters: posterior median (95%)', pa.to_string()]

    # 4. The deaths rule and v, which the exponential shape must not break
    rows = []
    for a in arms:
        v = P[a].theta['v_mu']
        rows.append(dict(arm=f'arm {a}', shape=shape_of[a], v_median=round(float(np.median(v)), 3), v_above_0p9=round(float(np.mean(v > 0.9)), 3),
                         rule_margin_median=round(float(np.median(P[a].rule)), 3), rule_margin_max=round(float(P[a].rule.max()), 4),
                         mu_f_median=round(float(np.median(P[a].mu_f)), 3), rejected=int(sum(_statuses(r).get('rejected', 0) for r in P[a].runs.values()))))
    rows.append(dict(arm='exp 53 arm 2', shape='linear', v_median=round(float(np.median(P53.theta['v_mu'])), 3),
                     v_above_0p9=round(float(np.mean(P53.theta['v_mu'] > 0.9)), 3),
                     rule_margin_median=round(float(np.median(_knot(P53.runs, 'rule', np.max))), 3),
                     rule_margin_max=round(float(np.max(_knot(P53.runs, 'rule', np.max))), 4),
                     mu_f_median=round(float(np.median(_knot(P53.runs, 'mu_f', lambda v: v[-1]))), 3),
                     rejected=int(sum(_statuses(r).get('rejected', 0) for r in P53.runs.values()))))
    dr = pd.DataFrame(rows).set_index('arm')
    dr.to_csv(here / 'summary_deaths_rule.csv')
    L += ['', "4. The deaths rule under each shape. v is mu_f as a share of the rule's limit, prior U(0, 1). The margin is the largest TB death",
          "   rate on treatment over the course's year, divided by sym_dead that year: it must not exceed 1", dr.to_string()]

    # 4b. The untreated TB death rate's path, which the shape changes, from each posterior's two calibrated endpoints
    yrs4 = [1995, 2005, 2015, 2024]
    rows = []
    for lab, th, shape in [('exp 53 arm 2', P53.theta, 'linear'), *[(f'arm {a}', P[a].theta, shape_of[a]) for a in arms]]:
        path = sym_dead_path(th, shape, yrs4)
        rows.append(dict(cell=lab, shape=shape, **{f'sym_dead_{y}': round(float(np.median(path[:, i])), 3) for i, y in enumerate(yrs4)},
                         rate_2024_over_2015=round(float(np.median(path[:, 3]/path[:, 2])), 3),
                         rate_2015_over_2005=round(float(np.median(path[:, 2]/path[:, 1])), 3)))
    sd = pd.DataFrame(rows).set_index('cell')
    sd.to_csv(here / 'summary_sym_dead.csv')
    L += ['', '4b. The untreated TB death rate (sym_dead) per year, posterior median. Only the path between the two calibrated endpoints',
          '    changes: 1995 and 2024 are the same parameters in every cell. The rate ratios are what Mort_Ratio (target 0.732) and',
          '    Mort_Ratio_2005 (target 0.546) would be if prevalence were flat, so they show the shape change on its own', sd.to_string()]
    sc.savetext(here / 'summary.out', '\n'.join(L))
    print('\n'.join(L))
    sc.save(here / 'summary_figdata.obj', sc.objdict(P={a: _slim(P[a]) for a in arms}, P53=_slim(P53)))


def _knot(runs, key, f):
    """ One summary per kept draw of a by-knot array (rule, mu_f) """
    return np.concatenate([np.array([f(k[key]) for k in r.kept]) for r in runs.values()])


def _statuses(r):
    """ A run's draw statuses, from its saved points """
    s = r.points.get('status', None)
    if s is None:
        return {}
    v, n = np.unique(np.asarray(s), return_counts=True)
    return dict(zip([str(x) for x in v], [int(x) for x in n]))


def _prior_range(sp, k):
    """ A parameter's prior range, for the share of it the posterior takes up """
    i = sp.names.index(k)
    out = []
    for u in [0.001, 0.999]:
        z = np.full(len(sp.names), 0.5)
        z[i] = u
        out.append(sp.from_unit(z)[k])
    return out[0], out[1]


def _slim(P):
    """ What the figures need, without the big arrays """
    return sc.objdict(theta=P.theta, out=P.out, ll=P.ll, names=P.names, **({'rule': P.rule, 'arm': P.arm} if 'rule' in P else {}))


#%% Reruns: posterior draws run again, keeping their series

def shares_by_year(q, years=who_years):
    """ One draw's closed-form outcome shares of a course started in each year, from its solved mu_f, h and background death rate """
    from tbode4.treat import outcome_shares_v12
    sol, x = q.solves, q.x
    _, _, tx = calib.to_pars(x)
    widths = tbode4.phase_lengths(0.5, 1/6, calib.model.h0)
    qk = tbode4.q_phases(tx.psi, widths)
    kx = np.array(calib.model.knots, dtype=float)
    at = lambda kn, y: float(np.interp(y, kx, [kn[k] for k in calib.model.knots]))
    out = {}
    for y in years:
        out[y] = outcome_shares_v12(tx.c, tx.mu0, at(sol.mu_f, y), at(sol.h, y), qk, widths, tx.sigma, tx.kappa, bg=sol.bg[y], half_life=tx.half_life)
        out[y].update(mu_f=at(sol.mu_f, y), h=at(sol.h, y), bg=sol.bg[y])
    return out


def outcome_row(q):
    """ One draw's true outcomes of a notified course over courses started in the window, and of a private course for someone with TB (exp 51's) """
    sol, x = q.solves, q.x
    _, _, tx = calib.to_pars(x)
    sh = shares_by_year(q, calib.model.window)
    o = list(sh.values())
    keys_o = ['complete_cure', 'complete_fail', 'relapse', 'hidden', 'recorded_failure', 'died_tb', 'died_bg', 'lost', 'lost_cured', 'success', 'relapse_12', 'true_cures']
    row = {k: float(np.mean([v[k] for v in o])) for k in keys_o}
    row['lost_not_cured'] = row['lost'] - row['lost_cured']
    r_n = np.array([tbode4.returns_notified(v) for v in o])
    d = np.array([v.died_tb for v in o])
    rel = np.array([v.relapse for v in o])
    z = x['zeta']
    row.update(r_n=float(r_n.mean()), c=tx.c, zeta=z, tau=1 - x['x_u']*x['f'], unn_died=float(d.mean()), unn_relapse=float(rel.mean()), unn_stay=float((r_n - rel).mean()),
               unn_stay_zeta=float((z*(1 - r_n - d)).mean()), unn_cured=float(((1 - z)*(1 - r_n - d)).mean()))
    return row


def yearly(sr, years=range(1975, 2041)):
    """ exp 49's yearly series, plus the previously treated share of prevalent TB 15+, private courses for people with TB per 100,000, and
    treatment rates (exp 51's): courses started for people with TB per person with symptomatic TB per year, notified (public), unnotified
    (private) and both. Coverage, as the model's tx_covg, is 1 - e^(-rate) """
    rows = calib.model.yearly_series(sr, years=years)
    for row in rows:
        y = row['year']
        i = int(np.argmin(np.abs(sr.year - y)))
        inside = (sr.year >= y - 1e-9) & (sr.year < y + 1 - 1e-9)
        row['prev_pt_15'] = float(sr.prev_pt_15[i])
        sym = float(sr.sym[inside].mean())
        row['unnotified'] = 1e5*float(sr.unnotified[inside].sum()/(inside.sum()*sr.dt))
        row['rate_public'] = float(sr.tx_start[inside].sum()/(inside.sum()*sr.dt))/sym
        row['rate_private'] = float(sr.unnotified[inside].sum()/(inside.sum()*sr.dt))/sym
        row['rate_total'] = row['rate_public'] + row['rate_private']
    return rows


def reruns(n=100, seed=54):
    """ n draws from each arm's posterior, rerun with their series: yearly trajectories, true outcomes, and the shares by cohort year.
    Exp 53's arm 2 is the fourth cell and is read from its own reruns, so it is not rerun here """
    rng = np.random.default_rng(seed)
    tr, oc, by = [], [], []
    for a in arms:
        sp = exp54.Space54(a)
        calib.set_targets(targets_of[a]) # Before the pool is forked
        Z = posterior(a).z
        jobs = [((a, int(i)), sp.from_unit(Z[i]), dict(keep=True)) for i in rng.choice(len(Z), n, replace=False)]
        res = calib.run_jobs(jobs, n=ncpus, log_every=25)
        for q in res:
            if q.status != 'ok':
                continue
            _, i = q.i
            tr += [dict(arm=a, draw=i, **row) for row in yearly(q.series)]
            oc.append(dict(arm=a, draw=i, **outcome_row(q)))
            for y, v in shares_by_year(q).items():
                by.append(dict(arm=a, draw=i, year=y, **{k: float(v[k]) for k in ['success', 'recorded_failure', 'died', 'lost', 'mu_f', 'h', 'bg',
                                                                                  'complete_cure', 'relapse', 'hidden', 'died_tb', 'died_bg', 'lost_cured']}))
        print(f'arm {a}: {sum(1 for r in res if r.status == "ok")} of {len(jobs)} draws ok', flush=True)
    for df, name in [(pd.DataFrame(tr), 'reruns_trajectories'), (pd.DataFrame(oc), 'reruns_outcomes'), (pd.DataFrame(by), 'reruns_by_year')]:
        df.to_csv(here / f'{name}.csv', index=False)
    reruns_text()


def mortality_quantities(tr):
    """ Both mortality targets for every arm of the 2x2, from the rerun series, so each arm is read against the one it does not fit.
    Mort_to_Prev is TB deaths averaged over 2019-2021 divided by 15+ prevalence on 1 January 2020; Mort_to_Inc is TB deaths in 2024
    divided by incidence in 2024. Per 100,000 cancels in both """
    out = {}
    for (a, d), g in tr.groupby(['arm', 'draw']):
        s = g.set_index('year')
        m = float(np.mean([s.mortality[y] for y in [2019, 2020, 2021]]))
        out.setdefault(a, []).append(dict(mort_to_prev=m/float(s.prev_15[2020]), mort_to_inc=float(s.mortality[2024]/s.incidence[2024])))
    return {a: pd.DataFrame(v) for a, v in out.items()}


def reruns_text():
    """ The two mortality quantities for all four cells, mortality against WHO's bounds, the by-year outcome shares, and the burden """
    tr, oc, by = [pd.read_csv(here / f'reruns_{n}.csv') for n in ['trajectories', 'outcomes', 'by_year']]
    tr53 = pd.read_csv(e53 / 'reruns_trajectories.csv')
    tr53 = tr53[tr53.arm == 2].copy()
    tr53['arm'] = 0 # The fourth cell, exp 53 arm 2
    allt = pd.concat([tr, tr53], ignore_index=True)
    cells = {0: 'exp 53 arm 2: Mort_to_Inc, linear', **{a: arm_names[a] for a in arms}}
    L = []

    # 5. Both mortality quantities, for all four cells
    M = mortality_quantities(allt)
    rows = []
    for k in ['mort_to_prev', 'mort_to_inc']:
        tt = targets[k]
        lo, hi = calib.interval(tt)
        row = dict(quantity=titles.get(k, k), data=f'{calib.centre(tt):.4g}', data_95=f'{lo:.4g}-{hi:.4g}')
        for a in [0, *arms]:
            q = q3(M[a][k])
            fitted = a in arms and mort_key[a] == k
            row[cells[a]] = fmt3(q) + (' *' if fitted or (a == 0 and k == 'mort_to_inc') else '')
            row[f'in: {a}'] = 'yes' if lo <= q[0] <= hi else 'no'
        rows.append(row)
    mq = pd.DataFrame(rows).set_index('quantity')
    mq.to_csv(here / 'summary_mortality.csv')
    L += ['5. Both mortality quantities for all four cells, from the rerun draws: median (95%). * = the target that cell fits;',
          '   the other line is that cell\'s prediction of the target it does not fit', mq.to_string()]

    # 6. TB mortality against WHO's 95% bounds (README: the check that stands in for the level targets left out)
    d, wb = _data37(), pd.read_csv(here.parent / '37_notif2019_coverage_bound/who_bounds.csv', index_col='year')
    rows = []
    for y in who_bound_years:
        lo, hi = float(wb.mortality_hivneg_pulm_lo[y]), float(wb.mortality_hivneg_pulm_hi[y])
        row = dict(year=y, who=round(float(d.pulmonary_scaled_mortality_hivneg[y]), 1), who_95=f'{lo:.1f}-{hi:.1f}')
        for a in [0, *arms]:
            g = allt[(allt.arm == a) & (allt.year == y)].mortality
            q = q3(g)
            row[cells[a]] = f'{q[0]:.1f}' + (' ok' if lo <= q[0] <= hi else f' x{q[0]/float(d.pulmonary_scaled_mortality_hivneg[y]):.2f}')
        rows.append(row)
    wbt = pd.DataFrame(rows).set_index('year')
    wbt.to_csv(here / 'summary_who_mortality.csv')
    L += ['', "6. TB mortality per 100,000, posterior median, against WHO's pulmonary-scaled HIV-negative estimate and its 95% bounds.",
          '   "ok" = the median is inside the bounds; otherwise the ratio of the median to WHO\'s central estimate', wbt.to_string()]

    # 7. WHO's four shares by cohort year against the model's (exp 53's check, to confirm the treatment fit is unchanged)
    tgt_years = {1999: 'target', 2003: 'target', 2014: 'target', **{y: 'target' for y in calib.model.window}}
    wy = calib.model.who_outcomes(years=who_years, yearly=True)
    rows = []
    for y in who_years:
        g = by[by.year == y]
        row = dict(year=y, role=tgt_years.get(y, 'prediction'))
        for mk, wk in [('success', 'success'), ('recorded_failure', 'failed'), ('died', 'died'), ('lost', 'lost')]:
            for a in arms:
                row[f'{wk} arm {a}'] = round(float(g[g.arm == a][mk].median()), 4)
            row[f'{wk} WHO'] = round(float(wy.loc[y, wk]), 4)
        rows.append(row)
    sh = pd.DataFrame(rows).set_index('year')
    sh.to_csv(here / 'summary_shares_by_year.csv')
    L += ['', "7. WHO's four recorded shares by cohort year against the model's (posterior medians of the rerun draws), to confirm that",
          "   exp 53's treatment fit is unchanged. Four years are targets; the other 21 are predictions",
          sh[[c for c in sh.columns if c.startswith(('role', 'died', 'lost'))]].to_string()]

    # 8. True outcomes
    cols = ['c', 'complete_cure', 'relapse', 'hidden', 'recorded_failure', 'lost_not_cured', 'died_tb', 'true_cures', 'r_n', 'unn_cured']
    tt = pd.DataFrame([dict(arm=a, **{k: f'{np.median(oc[oc.arm == a][k]):.3f}' for k in cols}) for a in arms]).set_index('arm')
    L += ['', '8. True outcomes of a notified course (shares of starts, courses started 2019-2023), medians', tt.to_string()]

    # 9. Burden
    med = lambda col, yrs: allt[allt.year.isin(yrs)].pivot_table(index=['arm', 'draw'], columns='year', values=col).groupby('arm').median()
    who = lambda a, b: '; '.join(f'{y}: {d[a][y]:.0f} / {d[b][y]:.0f}' for y in [2000, 2005, 2010, 2015])
    L += ['', '9. Burden, medians of the rerun draws. Arm 0 is exp 53 arm 2',
          'Prevalence 15+ per 100,000 on 1 January\n' + med('prev_15', [1995, 2005, 2015, 2020]).round(0).to_string(),
          '\nIncidence per 100,000\n' + med('incidence', [1990, 1995, 2000, 2005, 2010, 2015]).round(0).to_string(),
          '  WHO, every form / pulmonary-scaled HIV-negative: ' + who('incidence_all', 'pulmonary_scaled_incidence_hivneg'),
          '\nTB mortality per 100,000\n' + med('mortality', [1990, 1995, 2000, 2005, 2010, 2015]).round(0).to_string(),
          '  WHO, every form / pulmonary-scaled HIV-negative: ' + who('mortality_all', 'pulmonary_scaled_mortality_hivneg'),
          '\nPreviously treated share of prevalent TB 15+ (survey 2020: 0.265; not a target)\n'
          + med('prev_pt_15', [1995, 2005, 2020]).round(3).to_string()]
    for part, lab, _ in cov_parts:
        allt[f'cov_{part}'] = coverage(allt, part)
        L += [f'\nTreatment coverage of symptomatic TB, {lab.lower()}: 1 - e^(-courses for people with TB per person with symptomatic TB per year)\n'
              + med(f'cov_{part}', [1995, 2005, 2015, 2024, 2040]).round(3).to_string()]
    text = '\n'.join(L)
    sc.savetext(here / 'reruns.out', text)
    print(text)


def _data37():
    """ Exp 37's WHO series, which exps 49-51's figures use """
    return pd.read_csv(here.parent / '37_notif2019_coverage_bound/data.csv', index_col='year')


#%% Figures

def plt_():
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    return plt


par_titles = dict(beta='Transmission rate (beta)', trans_asymp='Asymptomatic infectiousness', pi='Reinfection risk (pi)', inf_cle='Clearance, recent infection',
                  inf_non='Recent to non-infectious', inf_asy='Recent to asymptomatic', k_latent='Recent to remote latent', phi='Remote / recent progression (phi)',
                  non_rec='Non-infectious to recovery', non_asy='Non-infectious to asymptomatic', asy_non='Asymptomatic to non-infectious',
                  asy_sym='Asymptomatic to symptomatic', sym_asy='Symptomatic to asymptomatic', sym_dead_1995='TB death rate, 1995',
                  sym_dead_frac='Fall in TB death rate by 2024', tx_covg_2024='Notified coverage, 2024', tx_covg_2010_frac='Coverage 2010 / 2024',
                  alpha='Adherence (alpha)', sigma='Relapse share (sigma)', kappa='Hidden failure share (kappa)', psi='Partial cure if lost (psi)',
                  half_life='Relapse half-life (months)', omega='Reinfection after cure (omega)', u_mu='TB death on treatment (u_mu)',
                  f='Clinical diagnoses not TB (f)', u_pre='Unnotified share pre-2015', r2019='Unnotified 2019 / pre-2015', r2024='Unnotified 2024 / 2019',
                  zeta='Extra return, private (zeta)', rho94='Private rate 1994 (rho94)', v_mu='mu_f / its deaths-rule limit (v) *',
                  h1999='Loss to follow-up, 1999 *', h2003='Loss to follow-up, 2003 *', h2014='Loss to follow-up, 2014 *', h2023='Loss to follow-up, 2023 *',
                  or_sector='Clinical diagnosis, private / public odds *', x_u='Clinically diagnosed, private (x_u) *')
new_pars = ['v_mu', 'h1999', 'h2003', 'h2014', 'h2023', 'or_sector', 'x_u']


def fig_targets():
    """ Each target's posterior predictive by arm, with exp 53's arm 2, against the data's 95% interval """
    plt = plt_()
    D = sc.load(here / 'summary_figdata.obj')
    keys = [c for k, t in targets.items() for c in (list(t['keys']) if t['kind'] == 'dirichlet' else [k])]
    fig, axs = plt.subplots(5, 5, figsize=(20, 16))
    for k, ax in zip(keys, axs.flat):
        t = targets.get(k)
        tt = t if t is not None else [v for v in targets.values() if v['kind'] == 'dirichlet' and k in v['keys']][0]
        tt = calib.dirichlet_marginals(tt)[k] if tt['kind'] == 'dirichlet' else tt
        lo, hi = calib.interval(tt)
        has = [a for a in arms if k in D.P[a].out] # An arm has no line on the mortality target it does not fit; fig_mortality has both
        allv = np.concatenate([D.P[a].out[k] for a in has] + ([D.P53.out[k]] if k in D.P53.out else []))
        a0, a1 = np.nanpercentile(allv, [0.5, 99.5])
        bins = np.linspace(min(a0, lo), max(a1, hi), 40)
        ax.axvspan(lo, hi, color='0.88', label='data 95% interval')
        ax.axvline(calib.centre(tt), color='0.5', lw=1, label='data centre')
        if k in D.P53.out:
            ax.hist(D.P53.out[k], bins=bins, histtype='step', lw=1.3, ls='--', density=True, color=ref_colour, label=ref_label)
        for a in has:
            ax.hist(D.P[a].out[k], bins=bins, histtype='step', lw=1.4, density=True, color=arm_colours[a], label=f'arm {arm_names[a]}')
        ax.set_title(titles.get(k, k), fontsize=9)
        ax.set_yticks([])
        ax.tick_params(labelsize=9)
    for ax in list(axs.flat)[len(keys):]:
        ax.axis('off')
    h, l = axs.flat[0].get_legend_handles_labels()
    axs.flat[len(keys)].legend(h, l, fontsize=11, loc='center', frameon=False)
    fig.suptitle("Exp 54: each target's posterior predictive by arm, against the data's 95% interval, with exp 53's arm 2 (the fourth cell).\n"
                 "Each arm fits one mortality target and not the other, so only the arms that fit a mortality target have a line on its panel; "
                 "fig_mortality has both for every cell", fontsize=12)
    fig.tight_layout()
    fig.savefig(here / 'fig_targets.png', dpi=110)
    plt.close(fig)


def fig_parameters():
    """ Each parameter's posterior by arm, with exp 53's arm 2, against the shared prior """
    plt = plt_()
    D = sc.load(here / 'summary_figdata.obj')
    names = list(dict.fromkeys(sum([D.P[a].names for a in arms], [])))
    log_scale = ['beta', 'inf_cle', 'inf_asy'] + [k for k in names if k.startswith('h') and k[1:].isdigit()]
    rng = np.random.default_rng(1)
    prior = {}
    for a in arms:
        sp = exp54.Space54(a)
        X = [sp.from_unit(z) for z in rng.random((4000, len(sp.names)))]
        for k in sp.names:
            prior.setdefault(k, np.array([x[k] for x in X]))
    nc = 6
    fig, axs = plt.subplots(int(np.ceil((len(names) + 1)/nc)), nc, figsize=(20, 19))
    for nm, ax in zip(names, axs.flat):
        allv = np.concatenate([D.P[a].theta[nm] for a in arms if nm in D.P[a].theta] + ([D.P53.theta[nm]] if nm in D.P53.theta else []) + [prior[nm]])
        lo, hi = np.percentile(allv, [0.2, 99.8])
        log = nm in log_scale
        bins = np.geomspace(lo, hi, 30) if log else np.linspace(lo, hi, 30)
        dens = lambda v: np.histogram(np.log(v) if log else v, bins=np.log(bins) if log else bins, density=True)[0]
        ax.stairs(dens(prior[nm]), bins, fill=True, color='0.9', label="exp 53's prior")
        if nm in D.P53.theta:
            ax.stairs(dens(D.P53.theta[nm]), bins, lw=1.3, ls='--', color=ref_colour, label=ref_label)
        for a in arms:
            if nm in D.P[a].theta:
                ax.stairs(dens(D.P[a].theta[nm]), bins, lw=1.4, color=arm_colours[a], label=f'arm {arm_names[a]}')
        if log:
            from matplotlib.ticker import FuncFormatter, LogLocator, NullFormatter
            ax.set_xscale('log')
            ax.xaxis.set_major_locator(LogLocator(subs=(1, 2, 5)))
            ax.xaxis.set_major_formatter(FuncFormatter(lambda v, _: f'{v:g}'))
            ax.xaxis.set_minor_formatter(NullFormatter())
        ax.set_title(par_titles.get(nm, nm), fontsize=11)
        ax.set_yticks([])
        ax.tick_params(labelsize=10)
    for ax in list(axs.flat)[len(names):]:
        ax.axis('off')
    h, l = axs.flat[0].get_legend_handles_labels()
    axs.flat[len(names)].legend(h, l, fontsize=12, loc='center', frameon=False)
    fig.suptitle("Exp 54: each parameter's posterior by arm, with exp 53's arm 2 (the fourth cell) and the shared prior (grey). "
                 'Every arm has the same 37 parameters; the arms differ in the mortality target and in the shape of the fall in the TB death rate. '
                 'Rates per year; on log axes, density per unit of the log', fontsize=13)
    fig.tight_layout(rect=(0, 0, 1, 0.97))
    fig.savefig(here / 'fig_parameters.png', dpi=110)
    plt.close(fig)


def fig_shares_by_year():
    """ WHO's four recorded shares by cohort year against the model's, with the target years marked """
    plt = plt_()
    by = pd.read_csv(here / 'reruns_by_year.csv')
    wy = calib.model.who_outcomes(years=who_years, yearly=True)
    pairs = [('success', 'success', 'Recorded success'), ('recorded_failure', 'failed', 'Recorded failure'),
             ('died', 'died', 'Recorded died'), ('lost', 'lost', 'Recorded lost to follow-up')]
    tgt = {'lost': [1999, 2003, 2014] + list(calib.model.window)}
    for k in ['success', 'failed', 'died']:
        tgt[k] = list(calib.model.window)
    fig, axs = plt.subplots(2, 2, figsize=(14, 9))
    for ax, (mk, wk, title) in zip(axs.flat, pairs):
        for a in arms:
            g = by[by.arm == a].pivot_table(index='year', columns='draw', values=mk)
            md, q1, q2 = g.median(axis=1), g.quantile(0.025, axis=1), g.quantile(0.975, axis=1)
            ax.fill_between(md.index, q1*100, q2*100, color=arm_colours[a], alpha=0.18, lw=0)
            ax.plot(md.index, md*100, color=arm_colours[a], lw=1.6, label=f'arm {arm_names[a]}, posterior median and 95%')
        ax.plot(wy.index, wy[wk]*100, 'k.', ms=7, label='WHO, recorded, by cohort year')
        lab = 'fitted: 1999, 2003, 2014 each on its own, and the 2019-23 mean' if wk == 'lost' else 'fitted: the 2019-23 mean of these five'
        ax.plot(tgt[wk], wy.loc[tgt[wk], wk]*100, 'o', mfc='none', mec='k', ms=12, mew=1.4, label=lab)
        ax.set_title(title, fontsize=11)
        ax.set_ylabel('Share of courses started (%)')
        ax.grid(alpha=0.3)
    for ax in axs.flat:
        ax.legend(fontsize=8, frameon=False)
    fig.suptitle("Exp 54: WHO's recorded treatment outcomes of India's new and relapse cohorts, 1999-2023, against the model's.\n"
                 'Four cohort years are fitted (the lost share at 1999, 2003 and 2014; all four shares over 2019-2023); the other 21 years are predictions', fontsize=12)
    fig.tight_layout()
    fig.savefig(here / 'fig_shares_by_year.png', dpi=120)
    plt.close(fig)


def fig_recorded(arm=1):
    """ True outcomes of a notified course against WHO's recorded outcomes by cohort year, for one arm's posterior (exp 51's fig_recorded).
    CLAUDE.md: every calibration's SUMMARY has it """
    plt = plt_()
    oc = pd.read_csv(here / 'reruns_outcomes.csv')
    df = oc[oc.arm == arm].reset_index(drop=True)
    parts = calib.model.outcome_parts
    who, wy = calib.model.who_outcomes(), calib.model.who_outcomes(yearly=True)
    mean = {k: float(df[k].mean()) for k, _, _ in parts}
    rec = {cat: df[[k for k, _, c in parts if c == cat]].sum(axis=1) for cat in ['success', 'failed', 'died', 'lost']}
    colours = dict(complete_cure='#2ca02c', relapse='#98df8a', hidden='#ff7f0e', recorded_failure='#7f7f7f', died_tb='#d62728', died_bg='#ff9896',
                   lost_cured='#1f77b4', lost_not_cured='#aec7e8')
    fig, axs = plt.subplots(1, 3, figsize=(20, 7.5), gridspec_kw=dict(width_ratios=[1, 2.2, 1.3]))
    names_cat = dict(success='Recorded as success', failed='Recorded as failed', died='Recorded as died', lost='Recorded as lost to follow-up')
    for ax, cats in [(axs[0], ['success']), (axs[1], ['failed', 'died', 'lost'])]:
        ticks, labels = [], []
        bw = 0.17
        for j, cat in enumerate(cats):
            x0 = 3*j
            for i, y in enumerate(wy.index):
                xi = x0 - 0.34 + i*bw
                ax.bar(xi, wy.loc[y, cat]*100, width=bw*0.9, color='white', edgecolor='k', hatch='//',
                       label='WHO, reported, by cohort year (all four fitted, as one Dirichlet)' if (j == 0 and i == 0) else None)
                ticks.append(xi)
                labels.append(str(y))
            bottom = 0.0
            for k, lab, c in parts:
                if c != cat:
                    continue
                ax.bar(x0 + 1, mean[k]*100, width=0.8, bottom=bottom, color=colours[k], edgecolor='k', label=lab)
                bottom += mean[k]*100
            lo, hi = np.percentile(rec[cat], [2.5, 97.5])*100
            ax.errorbar(x0 + 1, bottom, yerr=[[bottom - lo], [hi - bottom]], color='k', capsize=4, lw=1)
            ticks.append(x0 + 1)
            labels.append('Model\n2019-23')
            ax.text(x0 + 0.5, -0.2, names_cat[cat], transform=ax.get_xaxis_transform(), ha='center', va='top', fontsize=10)
        ax.set_xticks(ticks, labels, fontsize=7.5, rotation=90)
        ax.set_ylabel('Share of courses started (%)')
        ax.grid(axis='y', alpha=0.3)
    axs[0].set_ylim(0, 100)
    ax = axs[2]
    groups = [('Notified course', [('Cured', df.complete_cure + df.lost_cured, '#2ca02c'), ('Relapse after cure', df.relapse, '#98df8a'),
                                   ('Failure or loss, not cured', df.hidden + df.recorded_failure + df.lost_not_cured, '#ff7f0e'),
                                   ('Died', df.died_tb + df.died_bg, '#d62728')]),
              ('Unnotified private\ncourse (TB only)', [('Cured', df.unn_cured, '#2ca02c'), ('Relapse after cure', df.unn_relapse, '#98df8a'),
                                   ('Failure or loss, not cured', df.unn_stay, '#ff7f0e'), ('Extra return to TB (zeta)', df.unn_stay_zeta, '#9467bd'),
                                   ('Died', df.unn_died, '#d62728')])]
    seen = set()
    for j, (name, grp) in enumerate(groups):
        bottom = 0.0
        for lab, v, c in grp:
            mv = float(v.mean())*100
            ax.bar(j, mv, width=0.6, bottom=bottom, color=c, edgecolor='k', label=lab if lab not in seen else None)
            seen.add(lab)
            if mv > 2.5:
                ax.text(j, bottom + mv/2, f'{mv:.1f}%', ha='center', va='center', fontsize=8)
            bottom += mv
        cured = grp[0][1]*100
        ax.errorbar(j, float(cured.mean()), yerr=[[float(cured.mean() - np.percentile(cured, 2.5))], [float(np.percentile(cured, 97.5) - cured.mean())]], color='k', capsize=4, lw=1)
    ax.set_xticks([0, 1], [g[0] for g in groups], fontsize=9)
    ax.set_ylim(0, 100)
    ax.set_ylabel('Share of courses started by people with TB (%)')
    ax.grid(axis='y', alpha=0.3)
    tau = df.tau*100
    ax.set_title(f'True outcomes, notified against unnotified private treatment\n(error bars: 95% interval of the share cured). Only tau = {tau.median():.0f}% '
                 f'({np.percentile(tau, 2.5):.0f}-{np.percentile(tau, 97.5):.0f}%)\nof unnotified private courses are for TB; the model counts only those', fontsize=9)
    for ax, ncol in [(axs[0], 1), (axs[1], 2), (axs[2], 1)]:
        ax.legend(loc='upper center', bbox_to_anchor=(0.5, -0.27), ncol=ncol, fontsize=9, frameon=False)
    true_cure = (df.complete_cure + df.lost_cured)*100
    fig.suptitle(f'Exp 54, arm {arm_names[arm]}: what happens to people starting notified treatment (2019-2023 starts), against what WHO records\n'
                 f'Model: posterior means of {len(df)} draws, error bars the 95% interval of each recorded category. Truly cured: {true_cure.mean():.1f}% '
                 f'({np.percentile(true_cure, 2.5):.1f}-{np.percentile(true_cure, 97.5):.1f}%); recorded success {rec["success"].mean()*100:.1f}%, '
                 f'WHO {who["success"]*100:.1f}% (2019-2023 mean)', fontsize=10)
    fig.tight_layout()
    fig.savefig(here / f'fig_recorded_arm{arm}.png', dpi=120)
    plt.close(fig)
    rows = [dict(outcome=lab, who_category=c, mean=mean[k], lo=np.percentile(df[k], 2.5), hi=np.percentile(df[k], 97.5)) for k, lab, c in parts]
    rows += [dict(outcome=f'recorded {cat}', who_category=cat, mean=float(rec[cat].mean()), lo=np.percentile(rec[cat], 2.5), hi=np.percentile(rec[cat], 97.5)) for cat in rec]
    rows += [dict(outcome=f'WHO {cat}, 2019-2023 mean', who_category=cat, mean=who[cat], lo=np.nan, hi=np.nan) for cat in ['success', 'failed', 'died', 'lost']]
    pd.DataFrame(rows).to_csv(here / f'recorded_arm{arm}.csv', index=False)


cov_parts = [('total', 'Overall', '-'), ('public', 'Public (notified)', '--'), ('private', 'Private (unnotified)', ':')]


def coverage(tr, part):
    """ Coverage from a treatment rate, as the model's tx_covg: the chance that someone who stays symptomatic for a year starts a course in it """
    return 1 - np.exp(-tr[f'rate_{part}'])


def fig_trajectories():
    """ Posterior trajectories by arm (median and 95% band) with exp 53 arm 2's median, against the data and the targets, 1980-2041, and
    treatment coverage. Laid out as exps 49-51's: six panels, WHO's 95% bounds on every year, and each target's interval in red """
    plt = plt_()
    from matplotlib.lines import Line2D
    tr = pd.read_csv(here / 'reruns_trajectories.csv')
    tref = pd.read_csv(e53 / 'reruns_trajectories.csv')
    tref = tref[tref.arm == 2]
    e37 = here.parent / '37_notif2019_coverage_bound'
    d = _data37().loc[2000:2024]
    wb = pd.read_csv(e37 / 'who_bounds.csv', index_col='year').loc[2000:2024]
    nd = calib.notification_data()
    p_pulm = float((d.pulmonary_scaled_incidence_hivneg/d.incidence_hivneg).dropna().iloc[0])
    prev15 = 310.296 # The survey's 15+ prevalence, 2020
    iv = lambda k: (calib.centre(targets[k]), *calib.interval(targets[k]))
    _, lo, hi = iv('prevalence')
    r40, pn, nr = iv('prev_2040_ratio'), iv('prev_to_notif'), iv('notif_ratio')
    n15 = nd.notifications_pulm_ret[2015]
    red = '#c0392b'
    bars = {'prev_15': [(2020, prev15, lo*1e5, hi*1e5, 'Target: prevalence 2020, 95%', 's'),
                        (2040, r40[0]*prev15, r40[1]*prev15, r40[2]*prev15, "Target: prevalence 2040 / 2020 (an anchor, not data), 95%, x 2020's survey value", 'D')],
            'notifications': [(2019, prev15/pn[0], prev15/pn[2], prev15/pn[1], 'Target: Prev_to_Notif, 95%: survey prevalence / the ratio (2019)', 's'),
                              (2024.4, nr[0]*n15, nr[1]*n15, nr[2]*n15, "Target: Notif_Ratio 2024 / 2015, 95%: x 2015's notifications", 'D')]}
    who_series = dict(incidence=[(d.incidence_all, 'incidence_all', '0.5', 'none', 'Data: every form and HIV status: WHO, 95%'),
                                 (d.pulmonary_scaled_incidence_hivneg, 'incidence_hivneg_pulm', 'k', 'k', 'Data: pulmonary-scaled, HIV-negative (targets use it): WHO, 95%')],
                      mortality=[(d.mortality_all, 'mortality_all', '0.5', 'none', 'Data: every form and HIV status: WHO, 95%'),
                                 (d.pulmonary_scaled_mortality_hivneg, 'mortality_hivneg_pulm', 'k', 'k', 'Data: pulmonary-scaled, HIV-negative (targets use it): WHO, 95%')])
    panels = {'prev_15': 'Prevalence 15+ (1 Jan) per 100,000', 'incidence': 'Incidence per 100,000', 'mortality': 'TB mortality per 100,000',
              'notifications': 'Reported notifications per 100,000', 'coverage': 'Treatment coverage of symptomatic TB (medians)',
              'prev_pt_15': 'Previously treated share of prevalent TB 15+ (1 Jan)'}
    fig, axes = plt.subplots(3, 2, figsize=(15, 19))
    for ax, (key, title) in zip(axes.flat, panels.items()):
        if key == 'coverage':
            s = tr[tr.year >= 1980]
            for a in arms:
                for part, lab, ls in cov_parts:
                    g = coverage(s[s.arm == a], part).groupby(s.year[s.arm == a]).median()
                    ax.plot(g.index, g.values, color=arm_colours[a], lw=1.5, ls=ls)
            handles = [Line2D([], [], color=arm_colours[a], lw=2, label=f'arm {arm_names[a]}') for a in arms]
            handles += [Line2D([], [], color='0.35', lw=1.5, ls=ls, label=lab) for _, lab, ls in cov_parts]
            ax.axvline(1995, color='0.8', lw=0.8)
            ax.set_title(title, fontsize=11)
            ax.set_xlim(1980, 2041)
            ax.set_ylim(0, 1)
            ax.set_xlabel('Year')
            ax.legend(handles=handles, fontsize=7, frameon=False, loc='upper left', bbox_to_anchor=(0, -0.11), ncol=2)
            continue
        for a in arms:
            g = tr[(tr.arm == a) & (tr.year >= 1980)].groupby('year')[key]
            ax.fill_between(g.median().index, g.quantile(0.025), g.quantile(0.975), color=arm_colours[a], alpha=0.13, lw=0, label=f'arm {a}: posterior 95%')
            ax.plot(g.median().index, g.median(), color=arm_colours[a], lw=1.5, label=f'arm {arm_names[a]}: median')
        if key in tref:
            g = tref[tref.year >= 1980].groupby('year')[key]
            ax.plot(g.median().index, g.median(), color=ref_colour, lw=1.5, ls='--', label=f'{ref_label}: median')
        if key == 'prev_15':
            ax.plot([2020], [prev15], 'o', color='k', ms=4, label='Data: national survey, 15+, 2020')
        if key == 'prev_pt_15':
            ax.plot([2020], [0.265], 'o', color='k', ms=5, label='Data: national survey, 2020 (26.5%), not a target')
        for j, (y, col, c, mfc, lab) in enumerate(who_series.get(key, [])):
            y = y.dropna()
            ax.errorbar(y.index + (-0.15 if j == 0 else 0.15), y.values, yerr=[y.values - wb[f'{col}_lo'][y.index].values, wb[f'{col}_hi'][y.index].values - y.values],
                        fmt='o', color=c, mfc=mfc, ms=3.5, capsize=2, lw=0.8, label=lab)
        if key == 'incidence':
            v = p_pulm*d.incidence_all[2020]
            ax.errorbar([2020.45], [v], yerr=[[v - wb.incidence_all_pulm_lo[2020]], [wb.incidence_all_pulm_hi[2020] - v]], fmt='o', color='#7b3294', ms=4.5, capsize=2, lw=0.9,
                        label='Data: pulmonary-scaled, HIV included, 2020 (Prev_to_Inc): WHO, 95%')
        if key in ('incidence', 'mortality'):
            for yr in [2005, 2015]:
                ax.axvline(yr, color='0.7', lw=0.8, ls=':')
        if key == 'notifications':
            ax.plot(nd.index, nd.notifications_all, 'o', mfc='none', color='0.5', ms=3.5, label='Data: every form, new and relapse')
            ax.plot(nd.index, nd.notifications_pulm, 'o', mfc='none', color='k', ms=3.5, label='Data: pulmonary, new and relapse')
            ax.plot(nd.index, nd.notifications_pulm_ret, 'o', color='k', ms=3.5, label='Data: pulmonary, with other previously treated (Prev_to_Notif, Notif_Ratio)')
        for x, y, blo, bhi, lab, mk in bars.get(key, []):
            ax.errorbar([x], [y], yerr=[[y - blo], [bhi - y]], fmt=mk, color=red, mfc='none', ms=7, mew=1.3, capsize=4, lw=1.3, label=lab)
        ax.axvline(1995, color='0.8', lw=0.8)
        ax.set_title(title, fontsize=11)
        ax.set_xlim(1980, 2041)
        ax.set_ylim(bottom=0)
        ax.set_xlabel('Year')
        ax.legend(fontsize=7, frameon=False, loc='upper left', bbox_to_anchor=(0, -0.11), ncol=2)
    fig.suptitle("Exp 54: posterior trajectories by arm (100 draws an arm) and exp 53 arm 2's, 1980-2041. Grey line: 1995, when notified treatment starts\n"
                 "WHO's 95% bounds on every year. Red: the targets' 95% intervals; for a ratio, the interval it implies with its other term at the data value. "
                 "Dotted lines: 2005 and 2015, the ratio targets' years", fontsize=10)
    fig.tight_layout(rect=(0, 0, 1, 0.975))
    fig.savefig(here / 'fig_trajectories.png', dpi=110)
    plt.close(fig)


def fig_mortality():
    """ The experiment's own figure: TB mortality against WHO's bounds, both mortality quantities for all four cells, and the death rate's path """
    plt = plt_()
    tr = pd.read_csv(here / 'reruns_trajectories.csv')
    tref = pd.read_csv(e53 / 'reruns_trajectories.csv')
    tref = tref[tref.arm == 2].copy()
    tref['arm'] = 0
    allt = pd.concat([tr, tref], ignore_index=True)
    cells = {0: ref_label, **{a: arm_names[a] for a in arms}}
    short = {0: 'exp 53 arm 2', **{a: f'arm {a}' for a in arms}}
    colours = {0: ref_colour, **arm_colours}
    d, wb = _data37(), pd.read_csv(here.parent / '37_notif2019_coverage_bound/who_bounds.csv', index_col='year')
    M = mortality_quantities(allt)
    fig, axs = plt.subplots(1, 3, figsize=(20, 6.5))

    # TB mortality against WHO
    ax = axs[0]
    for a in [0, *arms]:
        g = allt[(allt.arm == a) & (allt.year >= 1990) & (allt.year <= 2041)].groupby('year').mortality
        ax.plot(g.median().index, g.median(), color=colours[a], lw=1.6, ls='--' if a == 0 else '-', label=cells[a])
        if a in arms:
            ax.fill_between(g.median().index, g.quantile(0.025), g.quantile(0.975), color=colours[a], alpha=0.10, lw=0)
    y = d.pulmonary_scaled_mortality_hivneg.dropna()
    ax.errorbar(y.index, y.values, yerr=[y.values - wb.mortality_hivneg_pulm_lo[y.index].values, wb.mortality_hivneg_pulm_hi[y.index].values - y.values],
                fmt='o', color='k', ms=3.5, capsize=2, lw=0.8, label="WHO, pulmonary-scaled, HIV-negative, 95%")
    for yr in who_bound_years:
        ax.axvline(yr, color='0.85', lw=0.8, ls=':')
    ax.set_title('TB mortality per 100,000', fontsize=11)
    ax.set_xlabel('Year')
    ax.set_ylim(bottom=0)
    ax.grid(alpha=0.3)
    ax.legend(fontsize=8, frameon=False)

    # Both mortality quantities
    ax = axs[1]
    pos, labs = [], []
    for j, k in enumerate(['mort_to_prev', 'mort_to_inc']):
        tt = targets[k]
        lo, hi = calib.interval(tt)
        ax.axhspan(lo, hi, xmin=j/2 + 0.02, xmax=(j + 1)/2 - 0.02, color='0.88', zorder=0)
        ax.hlines(calib.centre(tt), j*5 - 0.4, j*5 + 3.4, color='0.5', lw=1)
        for i, a in enumerate([0, *arms]):
            q = q3(M[a][k])
            fitted = (a in arms and mort_key[a] == k) or (a == 0 and k == 'mort_to_inc')
            ax.errorbar([j*5 + i], [q[0]], yerr=[[q[0] - q[1]], [q[2] - q[0]]], fmt='o' if fitted else 's', color=colours[a],
                        mfc=colours[a] if fitted else 'none', ms=8, capsize=4, lw=1.4)
            pos.append(j*5 + i)
            labs.append(short[a])
    ax.set_xticks(pos)
    ax.set_xticklabels(labs, fontsize=8, rotation=45, ha='right')
    ax.set_title('Both mortality quantities: Mort_to_Prev (left), Mort_to_Inc (right)\nfilled = the target that cell fits; grey band = the data 95%', fontsize=10)
    ax.set_yscale('log')
    ax.grid(alpha=0.3, axis='y')

    # The TB death rate's path
    ax = axs[2]
    D = sc.load(here / 'summary_figdata.obj')
    yrs = np.arange(1995, 2025)
    for a, th, shape in [(0, D.P53.theta, 'linear'), *[(a, D.P[a].theta, shape_of[a]) for a in arms]]:
        path = sym_dead_path(th, shape, yrs)
        md = np.median(path, axis=0)
        ax.plot(yrs, md, color=colours[a], lw=1.6, ls='--' if a == 0 else '-', label=cells[a])
        if a in arms:
            ax.fill_between(yrs, np.percentile(path, 2.5, axis=0), np.percentile(path, 97.5, axis=0), color=colours[a], alpha=0.10, lw=0)
    ax.set_title('Untreated TB death rate (sym_dead) per year\nsame two calibrated endpoints, different path between them', fontsize=10)
    ax.set_xlabel('Year')
    ax.set_ylim(bottom=0)
    ax.grid(alpha=0.3)
    ax.legend(fontsize=8, frameon=False)
    fig.suptitle("Exp 54: the mortality level, the two mortality quantities, and the shape of the fall in the TB death rate, over the 2x2's four cells", fontsize=12)
    fig.tight_layout()
    fig.savefig(here / 'fig_mortality.png', dpi=120)
    plt.close(fig)


def figures():
    fig_targets()
    fig_parameters()
    if (here / 'reruns_by_year.csv').exists():
        fig_mortality()
        fig_shares_by_year()
        fig_trajectories()
        for a in arms:
            fig_recorded(a)
    print('figures written')


if __name__ == '__main__':
    cmd = sys.argv[1] if len(sys.argv) > 1 else 'tables'
    dict(tables=tables, reruns=reruns, reruns_text=reruns_text, figures=figures)[cmd]()
