"""
Exp 55's analysis (README, "Arms"): each run's convergence and log evidence, every target's posterior predictive against its interval in all
three arms, treatment coverage by year with the two dips named, the parameters the arms share, how hard monotone total coverage binds, whether
lifting that constraint could remove the fall and rise in private coverage, the standing trajectories figure and the treatment-outcomes figure
(CLAUDE.md).

Three arms, all with the same 20 targets, so their log evidence compares directly:

    arm 1   one total-coverage curve and one unnotified share, in place of all three of the adopted model's schedules (5 parameters for 6)
    arm 2   the adopted model with its two coverage knots naming total true-TB coverage instead of notified coverage (6 for 6)
    ref     exp 54's arm 3, the adopted model, loaded from its own folder

Usage, from the repo root with PYTHONPATH=v4:
    python experiments/55_treatment_parameters_and_coverage/analysis.py tables     # runs, targets, parameters, the monotone constraint (seconds)
    python experiments/55_treatment_parameters_and_coverage/analysis.py reruns 2   # 100 posterior draws of that arm, rerun with their series (minutes)
    python experiments/55_treatment_parameters_and_coverage/analysis.py text       # the reruns' tables again, from the saved CSVs (seconds)
    python experiments/55_treatment_parameters_and_coverage/analysis.py convergence # what the seeds of one arm do and do not agree on
    python experiments/55_treatment_parameters_and_coverage/analysis.py figures    # every figure, from the saved outputs
"""
import sys
import numpy as np
import pandas as pd
import sciris as sc
import tbode4
from tbode4 import calib

here = sc.thispath(__file__)
sys.path.insert(0, str(here))
import exp55 # noqa: E402

e54 = here.parent / '54_mortality_target_and_shape'
arm_colour, arm_label = '#1f77b4', 'arm 1: one total-coverage curve'
arm2_colour, arm2_label = '#d62728', 'arm 2: total coverage at the adopted knots'
ref_colour, ref_label = '0.45', 'exp 54 arm 3 (two schedules)'
# Each arm's key in the rerun frames, its label, colour and line style. Arm 0 is the reference, read from exp 54's own reruns.
ARMS = {2: (arm2_label, arm2_colour, '-'), 1: (arm_label, arm_colour, '-.'), 0: (ref_label, ref_colour, '--')}
targets = calib.model.targets_adopted() # The 20 adopted targets, shared by both arms
titles = dict(calib.target_titles)
titles.update({f'lost_{y}': f'Lost to follow-up, courses started {y}' for y in calib.model.lost_knots},
              recorded_outcomes='Recorded outcomes of courses started 2019-2023', recorded_success='Recorded success, share of courses',
              recorded_failure='Recorded failure, share of courses', recorded_died='Recorded died, share of courses',
              recorded_lost='Recorded lost, share of courses')
ncpus = tbode4.ncpus
who_years = list(range(1999, 2024)) # WHO's cohort years for recorded outcomes
dip_years = [1994, 2000, 2005, 2010, 2015, 2019, 2024] # The README's table of coverage by year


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


#%% Posteriors

def _load(files, sp):
    """ The posterior of one or more SMC runs of the same space: parameters, outputs, log-likelihoods """
    runs = {int(f.stem.split('seed')[1]): sc.load(f) for f in files}
    z = np.concatenate([np.asarray(r.z) for r in runs.values()])
    X = [sp.from_unit(v) for v in z]
    keys = list(list(runs.values())[0].out_keys)
    P = sc.objdict(space=sp, names=list(sp.names), runs=runs, z=z, out_keys=keys,
                   theta={k: np.array([x[k] for x in X]) for k in sp.names},
                   outs=np.concatenate([np.array([k['values'] for k in r.kept]) for r in runs.values()]),
                   ll=np.concatenate([np.asarray(r.loglik) for r in runs.values()]),
                   rule=np.concatenate([np.array([np.max(k['rule']) for k in r.kept]) for r in runs.values()]),
                   seed=np.concatenate([np.full(len(r.z), s) for s, r in runs.items()]))
    P.out = {k: P.outs[:, keys.index(k)] for k in keys}
    P.terms = {k: np.array([calib.target_ll(targets[k], _vals(P, k)[i]) for i in range(len(z))]) for k in targets}
    return P


def posterior():
    """ Arm 1's posterior, every seed pooled """
    return _load(sorted(f for f in here.glob('smc_seed*.obj') if 'test' not in f.stem), exp55.space55())


def posterior2():
    """ Arm 2's posterior, every seed pooled """
    return _load(sorted(f for f in here.glob('smc_arm2_seed*.obj') if 'test' not in f.stem), exp55.space55_arm2())


def posteriors():
    """ The three posteriors, in the order the tables and figures use them """
    return sc.objdict({2: posterior2(), 1: posterior(), 0: posterior54()})


def posterior54():
    """ Exp 54's arm 3, both seeds pooled: the reference """
    return _load(sorted(e54.glob('smc_arm3_seed*.obj')), calib.SpaceCalibrated(3, shape='exponential'))


def _vals(P, k):
    """ A target's model value for every draw: a tuple of components for the Dirichlet, a scalar otherwise """
    t = targets[k]
    if t['kind'] == 'dirichlet':
        return list(zip(*[P.out[c] for c in t['keys']]))
    return P.out[k]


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
    return sc.objdict(theta=P.theta, out=P.out, ll=P.ll, names=P.names)


#%% Tables

def tables():
    A = posteriors()
    cells = [(2, A[2]), (1, A[1]), (0, A[0])]
    lab = lambda a: ARMS[a][0] if a == 0 else f'arm {a}'
    L = [f'Experiment 55: SMC on Coiled; 1,000 draws a seed, moved=0.9999, max_moves=100. All three arms have the same {len(targets)} targets,',
         'so their log evidence compares directly. Parameters: ' + ', '.join(f'{lab(a)} {len(Q.names)}' for a, Q in cells) + '.',
         f'Arm 1 replaces notified coverage, the unnotified share\'s three parameters and the pre-1995 private rate ({", ".join(exp55.dropped)})',
         f'with one total-coverage curve and one unnotified share ({", ".join(exp55.added)}).',
         f'Arm 2 keeps the adopted model and only renames its two coverage knots ({", ".join(exp55.dropped2)} -> {", ".join(exp55.added2)}):',
         'they name total true-TB coverage, and the notified rate is derived from it, so total coverage cannot fall from 2005.']

    # 1. Each run, and the log evidence
    rows = []
    for a, Q in cells:
        for sd, r in Q.runs.items():
            st = pd.DataFrame(r.stages)
            best = float(np.nanmax(r.points.loglik))
            sts = _statuses(r)
            rows.append(dict(run=lab(a), seed=sd, parameters=len(r.names), stages=len(st), max_steps=int(st.moves.max()),
                             median_acceptance=round(float(st.acceptance.median()), 3), points=r.runs, model_runs=r.model_runs,
                             rejected=sts.get('rejected', 0), no_equilibrium=sts.get('no_equilibrium', 0), distinct=len(np.unique(r.z, axis=0)),
                             log_evidence=round(r.log_evidence, 2), best_loglik=round(best, 2),
                             posterior_loglik_median=round(float(np.median(r.loglik)), 2),
                             share_20_below_best=round(float(np.mean(r.loglik < best - 20)), 4), hours=round(r.secs/3600, 2)))
    conv = pd.DataFrame(rows).set_index(['run', 'seed'])
    conv.to_csv(here / 'summary_runs.csv')
    ev = {a: float(np.mean([r.log_evidence for r in Q.runs.values()])) for a, Q in cells}
    L += ['', '1. Each run. The likelihood is the same in all three arms, so the log evidence compares them directly; two seeds of one arm',
          '   differ by about 0.20 (exp 53), which is the scale of the Monte Carlo error here', conv.to_string(),
          '', '   log evidence against exp 54 arm 3: ' +
              '; '.join(f'{lab(a)} {ev[a]:.2f} ({ev[a] - ev[0]:+.2f})' for a in [2, 1]) + f'; the reference {ev[0]:.2f}. 0.20 is noise']

    # 1b. Agreement between seeds, where there are two
    for a, Q in cells:
        ss = sorted(set(Q.seed.tolist()))
        if len(ss) < 2:
            continue
        rows = []
        for k in Q.names:
            x1, x2 = Q.theta[k][Q.seed == ss[0]], Q.theta[k][Q.seed == ss[1]]
            qa, qb = np.percentile(x1, [25, 50, 75]), np.percentile(x2, [25, 50, 75])
            rows.append(dict(arm=lab(a), parameter=k, agree=bool(qb[0] <= qa[1] <= qb[2] and qa[0] <= qb[1] <= qa[2]),
                             gap_sd=round(abs(qa[1] - qb[1])/np.std(Q.theta[k]), 3), median_1=round(qa[1], 4), median_2=round(qb[1], 4)))
        ag = pd.DataFrame(rows)
        ag.to_csv(here / f'summary_agreement{"" if a == 1 else f"_{a}"}.csv', index=False)
        bad = ag[~ag.agree]
        L += ['', f"1b. Agreement between {lab(a)}'s two seeds (exp 49's test: each seed's median inside the other seed's central 50%)",
              f'  {int(ag.agree.sum())} of {len(ag)} parameters agree' +
              ('; disagree: ' + ', '.join(f'{r.parameter} ({r.gap_sd:.2f} SD apart)' for r in bad.itertuples()) if len(bad) else '')]

    # 2. Targets: the posterior predictive against the data
    rows = []
    for k, tt0 in targets.items():
        for c in (list(tt0['keys']) if tt0['kind'] == 'dirichlet' else [k]):
            tt = calib.dirichlet_marginals(tt0)[c] if tt0['kind'] == 'dirichlet' else tt0
            iv, ctr = calib.interval(tt), calib.centre(tt)
            row = dict(target=titles.get(c, c), data=f'{ctr:.3g}', data_95=f'{iv[0]:.3g}-{iv[1]:.3g}')
            for a, Q in cells:
                q = q3(Q.out[c])
                row[lab(a)] = fmt3(q)
                row[f'in: {lab(a)}'] = 'yes' if iv[0] <= q[0] <= iv[1] else 'no'
            rows.append(row)
    tg = pd.DataFrame(rows).set_index('target')
    tg.to_csv(here / 'summary_targets.csv')
    L += ['', '2. Every target: the posterior predictive, median (95%), against the data interval. "in": is the posterior median inside it.',
          '   Notif_Ratio and Prev_to_Notif are the two the shape change is aimed at', tg.to_string()]

    # 2b. Where the fit moved: each target's log-likelihood term, median over the posterior
    rows = []
    for k in targets:
        row = dict(target=titles.get(k, k), **{lab(a): round(float(np.median(Q.terms[k])), 2) for a, Q in cells})
        row.update({f'{lab(a)} change': round(row[lab(a)] - row[lab(0)], 2) for a in [2, 1]})
        rows.append(row)
    tm = pd.DataFrame(rows).sort_values('arm 2 change').set_index('target')
    tm.to_csv(here / 'summary_terms.csv')
    L += ['', "2b. Where the fit moved: each target's log-likelihood term at the posterior median, and the change from the reference. A negative",
          '    change means the arm fits that target less well. These do not add up to the log evidence, which also carries the prior volume,',
          '    but they show whether a difference sits in one target or is spread. Totals: ' +
          ', '.join(f'{lab(a)} {tm[lab(a)].sum():.2f}' for a, _ in cells), tm.to_string()]

    # 3. Parameters, each arm against the reference
    names = list(dict.fromkeys([n for _, Q in cells for n in Q.names]))
    rows = []
    for k in names:
        row = dict(parameter=k)
        for a, Q in cells:
            row[lab(a)] = fmt3(q3(Q.theta[k])) if k in Q.theta else '-'
            if k in Q.theta:
                lo, hi = _prior_range(Q.space, k)
                row.setdefault('prior', f'{lo:.3g}-{hi:.3g}')
        rows.append(row)
    pa = pd.DataFrame(rows).set_index('parameter')
    pa.to_csv(here / 'summary_parameters.csv')
    L += ['', '3. Parameters: posterior median (95%). A parameter an arm does not have has a dash in its column: arm 1 replaces six of the',
          "   reference's with five of its own, and arm 2 replaces two with two", pa.to_string()]

    # 4. How hard monotone total coverage binds: each arm's fractions against their U(0, 1) priors
    eq = {a: equivalents(A[0], arm=a) for a in [1, 2]}
    rows = []
    for a, keys in [(2, ['tx_true_2010_frac']), (1, ['tx_total_2010_frac', 'tx_total_1994_frac'])]:
        for k in keys:
            v = A[a].theta[k]
            rows.append(dict(arm=lab(a), parameter=k, median=round(float(np.median(v)), 3), q2p5=round(float(np.percentile(v, 2.5)), 3),
                             q97p5=round(float(np.percentile(v, 97.5)), 3), above_0p9=round(float(np.mean(v > 0.9)), 3),
                             above_0p95=round(float(np.mean(v > 0.95)), 3), above_0p99=round(float(np.mean(v > 0.99)), 3),
                             ref_median=round(float(np.median(eq[a][k])), 3), ref_above_1=round(float(np.mean(eq[a][k] > 1)), 3)))
    mb = pd.DataFrame(rows).set_index(['arm', 'parameter'])
    mb.to_csv(here / 'summary_monotone.csv')
    L += ['', "4. How hard monotone total coverage binds. Each fraction has a U(0, 1) prior, so a posterior flat near 1 would put 10% of its",
          '   weight above 0.9; piling up there means the data want total coverage to fall between those knots. "ref" columns map every draw',
          "   of exp 54's arm 3 to the fraction it implies (exp55.equivalent, equivalent2), so ref_above_1 is the share of the reference",
          '   posterior whose total coverage falls between those knots. The two arms measure different curves: arm 1 counts courses as the',
          '   sources count them, arm 2 counts those reaching people who really have TB', mb.to_string()]
    sc.savetext(here / 'summary.out', '\n'.join(L))
    print('\n'.join(L))
    sc.save(here / 'summary_figdata.obj', sc.objdict(P=_slim(A[1]), P2=_slim(A[2]), R=_slim(A[0]), equivalents=eq))


def equivalents(R, arm=1):
    """ Every draw of exp 54 arm 3's posterior mapped to the parameters it implies in one arm (exp55.equivalent, equivalent2), so the
    reference's own coverage curve can be read on that arm's scale """
    sp = R.space
    fn = exp55.equivalent if arm == 1 else exp55.equivalent2
    rows = [fn(sp.from_unit(z)) for z in R.z]
    return pd.DataFrame(rows)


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
    """ One draw's true outcomes of a notified course over the courses started in the window, and of an unnotified private course for someone
    with TB (exp 51's, as exp 54 computes it) """
    sol, x = q.solves, q.x
    _, _, tx = calib.to_pars(x)
    o = list(shares_by_year(q, calib.model.window).values())
    keys_o = ['complete_cure', 'complete_fail', 'relapse', 'hidden', 'recorded_failure', 'died_tb', 'died_bg', 'lost', 'lost_cured', 'success',
              'relapse_12', 'true_cures']
    row = {k: float(np.mean([v[k] for v in o])) for k in keys_o}
    row['lost_not_cured'] = row['lost'] - row['lost_cured']
    r_n = np.array([tbode4.returns_notified(v) for v in o])
    d = np.array([v.died_tb for v in o])
    rel = np.array([v.relapse for v in o])
    z = x['zeta']
    row.update(r_n=float(r_n.mean()), c=tx.c, zeta=z, tau=1 - x['x_u']*x['f'], unn_died=float(d.mean()), unn_relapse=float(rel.mean()),
               unn_stay=float((r_n - rel).mean()), unn_stay_zeta=float((z*(1 - r_n - d)).mean()), unn_cured=float(((1 - z)*(1 - r_n - d)).mean()))
    return row


def yearly(sr, years=range(1975, 2041)):
    """ Exp 49's yearly series, plus the previously treated share of prevalent TB 15+ and the three treatment rates (exp 51's): courses
    started for people with TB per person with symptomatic TB per year, notified, unnotified and both. Coverage is 1 - e^(-rate) """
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


def reruns(n=100, seed=55, arm=2):
    """ n draws from one arm's posterior, rerun with their series, merged into the rerun frames. Exp 54's arm 3 is read from its own reruns,
    so it is not rerun here """
    rng = np.random.default_rng(seed)
    if arm == 1:
        exp55.set_up() # Before the pool is forked
        sp, Z = exp55.space55(), posterior().z
    else:
        exp55.set_up2()
        sp, Z = exp55.space55_arm2(), posterior2().z
    jobs = [(int(i), sp.from_unit(Z[i]), dict(keep=True)) for i in rng.choice(len(Z), n, replace=False)]
    res = calib.run_jobs(jobs, n=ncpus, log_every=25)
    tr, oc, by = [], [], []
    for q in res:
        if q.status != 'ok':
            continue
        tr += [dict(arm=arm, draw=q.i, **row) for row in yearly(q.series)]
        oc.append(dict(arm=arm, draw=q.i, **outcome_row(q)))
        for y, v in shares_by_year(q).items():
            by.append(dict(arm=arm, draw=q.i, year=y, **{k: float(v[k]) for k in ['success', 'recorded_failure', 'died', 'lost', 'mu_f', 'h', 'bg',
                                                                                  'complete_cure', 'relapse', 'hidden', 'died_tb', 'died_bg', 'lost_cured']}))
    print(f'{sum(1 for r in res if r.status == "ok")} of {len(jobs)} draws ok', flush=True)
    for df, name in [(pd.DataFrame(tr), 'reruns_trajectories'), (pd.DataFrame(oc), 'reruns_outcomes'), (pd.DataFrame(by), 'reruns_by_year')]:
        f = here / f'{name}.csv'
        if f.exists(): # Keep the other arms' draws, and replace this one's
            old = pd.read_csv(f)
            df = pd.concat([old[old.arm != arm], df], ignore_index=True)
        df.to_csv(f, index=False)
    reruns_text()


cov_parts = [('total', 'Overall', '-'), ('public', 'Public (notified)', '--'), ('private', 'Private (unnotified)', ':')]


def coverage(tr, part):
    """ Coverage from a treatment rate, as the model's tx_covg: the chance that someone who stays symptomatic for a year starts a course in it """
    return 1 - np.exp(-tr[f'rate_{part}'])


def both_trajectories():
    """ Every arm's rerun trajectories and exp 54 arm 3's, in one frame, with coverage added """
    tr = pd.read_csv(here / 'reruns_trajectories.csv')
    ref = pd.read_csv(e54 / 'reruns_trajectories.csv')
    ref = ref[ref.arm == 3].copy()
    ref['arm'] = 0 # The reference
    allt = pd.concat([tr, ref], ignore_index=True)
    for part, _, _ in cov_parts:
        allt[f'cov_{part}'] = coverage(allt, part)
    return allt


def arms_present(allt):
    """ The arms the rerun frames hold, in the tables' order """
    return {a: ARMS[a][0] for a in ARMS if a in set(allt.arm)}


def reruns_text():
    """ The dips the change is meant to remove, the true outcomes, WHO's shares by cohort year and the burden """
    allt = both_trajectories()
    oc, by = pd.read_csv(here / 'reruns_outcomes.csv'), pd.read_csv(here / 'reruns_by_year.csv')
    cells = {a: (lab if a == 0 else f'arm {a}') for a, lab in arms_present(allt).items()}
    L = []

    # 5. Coverage by year, and the two dips
    rows = []
    for a, lab in cells.items():
        g = allt[(allt.arm == a) & (allt.year.isin(dip_years))]
        for part, pl, _ in cov_parts:
            med = g.pivot_table(index='draw', columns='year', values=f'cov_{part}').median()
            rows.append(dict(arm=lab, coverage=pl, **{str(y): round(float(med[y]), 3) for y in dip_years}))
    cv = pd.DataFrame(rows).set_index(['arm', 'coverage'])
    cv.to_csv(here / 'summary_coverage.csv')
    L += ['5. Treatment coverage of symptomatic TB by year: the chance that a person with symptomatic TB starts a course within the year,',
          '   1 - e^(-courses for people with TB per person with symptomatic TB per year). Posterior medians of the rerun draws', cv.to_string()]
    rows = []
    for a, lab in cells.items():
        p = allt[allt.arm == a].pivot_table(index='draw', columns='year', values='cov_total')
        pr = allt[allt.arm == a].pivot_table(index='draw', columns='year', values='cov_private')
        rows.append(dict(arm=lab, total_2019_over_2015=round(float((p[2019]/p[2015]).median()), 3),
                         total_falling=round(float((p[2019] < p[2015]).mean()), 3),
                         private_2005_over_1994=round(float((pr[2005]/pr[1994]).median()), 3),
                         private_falling=round(float((pr[2005] < pr[1994]).mean()), 3),
                         total_2024_over_2015=round(float((p[2024]/p[2015]).median()), 3)))
    dp = pd.DataFrame(rows).set_index('arm')
    dp.to_csv(here / 'summary_dips.csv')
    L += ['', '5b. The two dips the change is meant to remove: total coverage 2019 / 2015 and private coverage 2005 / 1994 (medians), with the',
          '    share of draws in which each falls. Both should be at or above 1 in arm 1', dp.to_string()]

    # 5c. Would freeing the two fractions remove the fall and rise in private coverage?
    rows = []
    for a, lab in cells.items():
        pr = allt[allt.arm == a].pivot_table(index='draw', columns='year', values='cov_private')
        med = pr.median()
        yrs = [y for y in med.index if 1994 <= y <= 2015]
        trough = int(min(yrs, key=lambda y: med[y]))
        rows.append(dict(arm=lab, y1994=round(float(med[1994]), 3), trough_year=trough, trough=round(float(med[trough]), 3),
                         y2005=round(float(med[2005]), 3), y2015=round(float(med[2015]), 3),
                         rise_2015_over_2005=round(float((pr[2015]/pr[2005]).median()), 3), share_rising=round(float((pr[2015] > pr[2005]).mean()), 3)))
    pv = pd.DataFrame(rows).set_index('arm')
    pv.to_csv(here / 'summary_private_rise.csv')
    L += ['', "5c. The fall and rise in private coverage, and whether freeing the two fractions could remove it. u(t) is held flat over",
          '    2004-2015 in both arms, so private coverage = u x total rises there whenever total coverage does, whatever shape the total',
          '    curve has. Private coverage by year (medians) and its rise from 2005 to 2015', pv.to_string()]
    eq = equivalents(posterior54(), arm=1)
    t2010 = eq.tx_total_2010_frac*eq.tx_total_2024
    t1994 = eq.tx_total_1994_frac*t2010
    tot = lambda y: np.array([tbode4.coverage_total_t(y, a, b, c) for a, b, c in zip(t1994, t2010, eq.tx_total_2024)])
    t05, t15 = tot(2005.0), tot(2015.0)
    fr = pd.DataFrame([dict(posterior=ref_label, T_2005=round(float(np.median(t05)), 3), T_2015=round(float(np.median(t15)), 3),
                            ratio_2015_over_2005=round(float(np.median(t15/t05)), 3), share_2015_at_or_below_2005=round(float(np.mean(t15 <= t05)), 3),
                            share_2010_above_2024=round(float(np.mean(eq.tx_total_2010_frac > 1)), 3))]).set_index('posterior')
    fr.to_csv(here / 'summary_free_fractions.csv')
    L += ['', "5d. What the data want of total coverage once the monotone constraint is lifted: every draw of exp 54's arm 3 mapped to the",
          '    fractions it implies, with no clipping (exp55.equivalent), and total coverage read off the resulting curve. The last column is',
          '    the share wanting coverage to fall over 2010-2024, for contrast: that is where the constraint binds, not over 2005-2015',
          fr.to_string()]

    # 6. WHO's four shares by cohort year against the model's
    wy = calib.model.who_outcomes(years=who_years, yearly=True)
    arms_by = [a for a in cells if a in set(by.arm)]
    rows = []
    for y in who_years:
        row = dict(year=y, role='target' if y in [1999, 2003, 2014] + list(calib.model.window) else 'prediction')
        for mk, wk in [('success', 'success'), ('recorded_failure', 'failed'), ('died', 'died'), ('lost', 'lost')]:
            for a in arms_by:
                row[f'{wk} {cells[a]}'] = round(float(by[(by.year == y) & (by.arm == a)][mk].median()), 4)
            row[f'{wk} WHO'] = round(float(wy.loc[y, wk]), 4)
        rows.append(row)
    sh = pd.DataFrame(rows).set_index('year')
    sh.to_csv(here / 'summary_shares_by_year.csv')
    L += ['', "6. WHO's four recorded shares by cohort year against the model's (posterior medians), to confirm that the treatment fit is",
          '   unchanged. Six cohort years are fitted; the other 19 are predictions',
          sh[[c for c in sh.columns if c.startswith(('role', 'died', 'lost'))]].to_string()]

    # 7. True outcomes
    cols = ['c', 'complete_cure', 'relapse', 'hidden', 'recorded_failure', 'lost_not_cured', 'died_tb', 'true_cures', 'r_n', 'unn_cured']
    tt = pd.DataFrame([dict(arm=cells[a], **{k: f'{np.median(oc[oc.arm == a][k]):.3f}' for k in cols})
                       for a in cells if a in set(oc.arm)]).set_index('arm')
    L += ['', '7. True outcomes of a notified course (shares of starts, courses started 2019-2023), medians', tt.to_string()]

    # 8. Burden
    d = _data37()
    med = lambda col, yrs: allt[allt.year.isin(yrs)].pivot_table(index=['arm', 'draw'], columns='year', values=col).groupby('arm').median()
    who = lambda a, b: '; '.join(f'{y}: {d[a][y]:.0f} / {d[b][y]:.0f}' for y in [2000, 2005, 2010, 2015])
    L += ['', '8. Burden, medians of the rerun draws. Arm 0 is exp 54 arm 3, the reference',
          'Prevalence 15+ per 100,000 on 1 January\n' + med('prev_15', [1995, 2005, 2015, 2020]).round(0).to_string(),
          '\nIncidence per 100,000\n' + med('incidence', [1990, 1995, 2000, 2005, 2010, 2015]).round(0).to_string(),
          '  WHO, every form / pulmonary-scaled HIV-negative: ' + who('incidence_all', 'pulmonary_scaled_incidence_hivneg'),
          '\nTB mortality per 100,000\n' + med('mortality', [1990, 1995, 2000, 2005, 2010, 2015]).round(0).to_string(),
          '  WHO, every form / pulmonary-scaled HIV-negative: ' + who('mortality_all', 'pulmonary_scaled_mortality_hivneg'),
          '\nReported notifications per 100,000\n' + med('notifications', [2000, 2010, 2015, 2019, 2024]).round(0).to_string(),
          '\nPreviously treated share of prevalent TB 15+ (survey 2020: 0.265; not a target)\n'
          + med('prev_pt_15', [1995, 2005, 2020]).round(3).to_string()]
    text = '\n'.join(L)
    sc.savetext(here / 'reruns.out', text)
    print(text)


def _data37():
    """ Exp 37's WHO series, which exps 49-54's figures use """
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
                  sym_dead_frac='Fall in TB death rate by 2024', tx_covg_2024='Notified coverage, 2024 +', tx_covg_2010_frac='Notified coverage 2010 / 2024 +',
                  alpha='Adherence (alpha)', sigma='Relapse share (sigma)', kappa='Hidden failure share (kappa)', psi='Partial cure if lost (psi)',
                  half_life='Relapse half-life (months)', omega='Reinfection after cure (omega)', u_mu='TB death on treatment (u_mu)',
                  f='Clinical diagnoses not TB (f)', u_pre='Unnotified share pre-2015 +', r2019='Unnotified 2019 / pre-2015 +', r2024='Unnotified 2024 / 2019 +',
                  zeta='Extra return, private (zeta)', rho94='Private rate 1994 (rho94) +', v_mu='mu_f / its deaths-rule limit (v)',
                  h1999='Loss to follow-up, 1999', h2003='Loss to follow-up, 2003', h2014='Loss to follow-up, 2014', h2023='Loss to follow-up, 2023',
                  or_sector='Clinical diagnosis, private / public odds', x_u='Clinically diagnosed, private (x_u)',
                  tx_total_2024='Total coverage, 2024 *', tx_total_2010_frac='Total coverage 2010 / 2024 *', tx_total_1994_frac='Total coverage 1994 / 2010 *',
                  u2004='Unnotified share 2004-2015 *', u2024_frac='Unnotified 2024 / 2004-2015 *',
                  tx_true_2024='Total true-TB coverage, 2024 *', tx_true_2010_frac='Total true-TB coverage 2010 / 2024 *')


def _cells(D):
    """ The three posteriors as (label, colour, line style, slim posterior), in the figures' order """
    out = [(arm2_label, arm2_colour, '-', D.P2), (arm_label, arm_colour, '-.', D.P), (ref_label, ref_colour, '--', D.R)]
    return [c for c in out if c[3] is not None]


def fig_targets():
    """ Each target's posterior predictive in all three arms, against the data's 95% interval """
    plt = plt_()
    D = sc.load(here / 'summary_figdata.obj')
    keys = [c for k, t in targets.items() for c in (list(t['keys']) if t['kind'] == 'dirichlet' else [k])]
    fig, axs = plt.subplots(5, 5, figsize=(20, 16))
    for k, ax in zip(keys, axs.flat):
        t = targets.get(k)
        tt = t if t is not None else [v for v in targets.values() if v['kind'] == 'dirichlet' and k in v['keys']][0]
        tt = calib.dirichlet_marginals(tt)[k] if tt['kind'] == 'dirichlet' else tt
        lo, hi = calib.interval(tt)
        cells = _cells(D)
        allv = np.concatenate([Q.out[k] for _, _, _, Q in cells])
        a0, a1 = np.nanpercentile(allv, [0.5, 99.5])
        bins = np.linspace(min(a0, lo), max(a1, hi), 40)
        ax.axvspan(lo, hi, color='0.88', label='data 95% interval')
        ax.axvline(calib.centre(tt), color='0.5', lw=1, label='data centre')
        for labq, col, ls, Q in reversed(cells):
            ax.hist(Q.out[k], bins=bins, histtype='step', lw=1.4, ls=ls, density=True, color=col, label=labq)
        ax.set_title(titles.get(k, k), fontsize=9)
        ax.set_yticks([])
        ax.tick_params(labelsize=9)
    for ax in list(axs.flat)[len(keys):]:
        ax.axis('off')
    h, l = axs.flat[0].get_legend_handles_labels()
    axs.flat[len(keys)].legend(h, l, fontsize=11, loc='center', frameon=False)
    fig.suptitle("Exp 55: each target's posterior predictive in the two arms and exp 54 arm 3, with the data's 95% interval.\n"
                 'All three have the same 20 targets. Notif_Ratio and Prev_to_Notif are the two the change is aimed at', fontsize=12)
    fig.tight_layout()
    fig.savefig(here / 'fig_targets.png', dpi=110)
    plt.close(fig)


def fig_parameters():
    """ Each parameter's posterior in all three arms, against its prior; a parameter an arm does not have has no line there """
    plt = plt_()
    D = sc.load(here / 'summary_figdata.obj')
    cells = _cells(D)
    names = list(dict.fromkeys([n for _, _, _, Q in cells for n in Q.names]))
    log_scale = ['beta', 'inf_cle', 'inf_asy'] + [k for k in names if k.startswith('h') and k[1:].isdigit()]
    rng = np.random.default_rng(1)
    prior = {}
    for sp in [exp55.space55_arm2(), exp55.space55(), calib.SpaceCalibrated(3, shape='exponential')]:
        X = [sp.from_unit(z) for z in rng.random((4000, len(sp.names)))]
        for k in sp.names:
            prior.setdefault(k, np.array([x[k] for x in X]))
    nc = 6
    fig, axs = plt.subplots(int(np.ceil((len(names) + 1)/nc)), nc, figsize=(20, 20))
    for nm, ax in zip(names, axs.flat):
        allv = np.concatenate([Q.theta[nm] for _, _, _, Q in cells if nm in Q.theta] + [prior[nm]])
        lo, hi = np.percentile(allv, [0.2, 99.8])
        log = nm in log_scale
        bins = np.geomspace(max(lo, 1e-9), hi, 30) if log else np.linspace(lo, hi, 30)
        dens = lambda v: np.histogram(np.log(v) if log else v, bins=np.log(bins) if log else bins, density=True)[0]
        ax.stairs(dens(prior[nm]), bins, fill=True, color='0.9', label='prior')
        for labq, col, ls, Q in reversed(cells):
            if nm in Q.theta:
                ax.stairs(dens(Q.theta[nm]), bins, lw=1.4, ls=ls, color=col, label=labq)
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
    fig.suptitle("Exp 55: each parameter's posterior against its prior (grey). + marks a parameter of exp 54 arm 3 that an arm replaces, "
                 '* one that replaces it; each has a line only in the arms that have it.\nRates per year; on log axes, density per unit of the log', fontsize=13)
    fig.tight_layout(rect=(0, 0, 1, 0.97))
    fig.savefig(here / 'fig_parameters.png', dpi=110)
    plt.close(fig)


def fig_coverage():
    """ The experiment's own figure: treatment coverage by year in all three arms, the unnotified share, and the fractions that make total
    coverage monotone against their priors """
    plt = plt_()
    D = sc.load(here / 'summary_figdata.obj')
    allt = both_trajectories()
    cells = [(a, *ARMS[a]) for a in arms_present(allt)]
    fig, axs = plt.subplots(2, 2, figsize=(14, 10))
    ax = axs[0, 0]
    for a, labq, col, ls in cells:
        g = allt[(allt.arm == a) & (allt.year >= 1980)]
        m = g.groupby('year').cov_total
        ax.fill_between(m.median().index, m.quantile(0.025), m.quantile(0.975), color=col, alpha=0.11, lw=0)
        ax.plot(m.median().index, m.median(), color=col, lw=1.8, ls=ls, label=f'{labq}: median and 95%')
    ax.set_title('Total treatment coverage of symptomatic TB', fontsize=11)
    ax = axs[0, 1]
    for a, labq, col, ls in cells:
        g = allt[(allt.arm == a) & (allt.year >= 1980)]
        for part, pl, pls in cov_parts[1:]:
            m = g.groupby('year')[f'cov_{part}'].median()
            ax.plot(m.index, m.values, color=col, lw=1.6, ls=pls, label=f'{labq}, {pl.lower()}')
    ax.set_title('Notified and unnotified coverage (medians)', fontsize=11)
    for ax in axs[0]:
        ax.axvline(1995, color='0.8', lw=0.8)
        ax.axvline(2015, color='0.85', lw=0.8, ls=':')
        ax.set_xlim(1980, 2041)
        ax.set_ylim(0, 1)
        ax.set_xlabel('Year')
        ax.set_ylabel('Coverage within the year')
        ax.grid(alpha=0.3)
        ax.legend(fontsize=7.5, frameon=False, loc='upper left')
    ax = axs[1, 0]
    yrs = np.arange(1980, 2041.01, 0.25)
    for labq, col, ls, Q in _cells(D):
        th = Q.theta
        n = len(next(iter(th.values())))
        idx = np.random.default_rng(3).choice(n, min(200, n), replace=False)
        if 'u2004' in th: # Arm 1's single shoulder; the other two keep v14's three-piece share
            u = np.array([tbode4.u_single_t(yrs, th['u2004'][i], th['u2024_frac'][i]*th['u2004'][i]) for i in idx])
        else:
            u = np.array([tbode4.u_t(yrs, th['u_pre'][i], th['r2019'][i], th['r2024'][i]) for i in idx])
        ax.fill_between(yrs, np.percentile(u, 2.5, axis=0), np.percentile(u, 97.5, axis=0), color=col, alpha=0.11, lw=0)
        ax.plot(yrs, np.median(u, axis=0), color=col, lw=1.8, ls=ls, label=f'{labq}: median and 95%')
    ax.axvline(1995, color='0.8', lw=0.8)
    ax.set_xlim(1980, 2041)
    ax.set_ylim(0, 1.02)
    ax.set_title('u(t), the unnotified share of courses', fontsize=11)
    ax.set_xlabel('Year')
    ax.set_ylabel('Share of courses not notified')
    ax.grid(alpha=0.3)
    ax.legend(fontsize=7.5, frameon=False, loc='lower left')
    ax = axs[1, 1]
    bins = np.linspace(0, 1, 30)
    fracs = [(2, 'tx_true_2010_frac', arm2_colour, '-'), (1, 'tx_total_2010_frac', arm_colour, '-.'), (1, 'tx_total_1994_frac', '#2ca02c', '-.')]
    for a, k, col, ls in fracs:
        th = (D.P2 if a == 2 else D.P).theta
        if k not in th:
            continue
        ax.hist(th[k], bins=bins, histtype='step', lw=1.6, ls=ls, density=True, color=col, label=f'arm {a}, {par_titles[k][:-2].lower()}: posterior')
        ax.hist(D.equivalents[a][k].clip(0, 1), bins=bins, histtype='step', lw=1.1, ls=':', density=True, color=col,
                label=f'arm {a}: exp 54 arm 3 implies (clipped at 1)')
    ax.axhline(1.0, color='0.6', lw=1, ls='--', label='U(0, 1) prior')
    ax.set_xlim(0, 1)
    ax.set_title('How hard monotone total coverage binds', fontsize=11)
    ax.set_xlabel('Fraction of the next knot')
    ax.set_yticks([])
    ax.legend(fontsize=7, frameon=False, loc='upper left')
    fig.suptitle('Exp 55: treatment coverage in the two arms and exp 54 arm 3\n'
                 'Dotted vertical line: 2015, where the unnotified share starts to fall. Bottom right: the fractions that make total\n'
                 'coverage monotone, against their U(0, 1) priors and the values exp 54 arm 3 implies on each scale', fontsize=11)
    fig.tight_layout(rect=(0, 0, 1, 0.95))
    fig.savefig(here / 'fig_coverage.png', dpi=120)
    plt.close(fig)


def fig_shares_by_year(arm=2):
    """ WHO's four recorded shares by cohort year against the model's, with the target years marked, for the leading arm """
    plt = plt_()
    by = pd.read_csv(here / 'reruns_by_year.csv')
    by = by[by.arm == arm]
    alab, acol = ARMS[arm][:2]
    wy = calib.model.who_outcomes(years=who_years, yearly=True)
    pairs = [('success', 'success', 'Recorded success'), ('recorded_failure', 'failed', 'Recorded failure'),
             ('died', 'died', 'Recorded died'), ('lost', 'lost', 'Recorded lost to follow-up')]
    tgt = {'lost': [1999, 2003, 2014] + list(calib.model.window)}
    for k in ['success', 'failed', 'died']:
        tgt[k] = list(calib.model.window)
    fig, axs = plt.subplots(2, 2, figsize=(14, 9))
    for ax, (mk, wk, title) in zip(axs.flat, pairs):
        g = by.pivot_table(index='year', columns='draw', values=mk)
        md, q1, q2 = g.median(axis=1), g.quantile(0.025, axis=1), g.quantile(0.975, axis=1)
        ax.fill_between(md.index, q1*100, q2*100, color=acol, alpha=0.18, lw=0)
        ax.plot(md.index, md*100, color=acol, lw=1.6, label=f'{alab}, posterior median and 95%')
        ax.plot(wy.index, wy[wk]*100, 'k.', ms=7, label='WHO, recorded, by cohort year')
        lab = 'fitted: 1999, 2003, 2014 each on its own, and the 2019-23 mean' if wk == 'lost' else 'fitted: the 2019-23 mean of these five'
        ax.plot(tgt[wk], wy.loc[tgt[wk], wk]*100, 'o', mfc='none', mec='k', ms=12, mew=1.4, label=lab)
        ax.set_title(title, fontsize=11)
        ax.set_ylabel('Share of courses started (%)')
        ax.grid(alpha=0.3)
        ax.legend(fontsize=8, frameon=False)
    fig.suptitle(f"Exp 55, {alab}: WHO's recorded treatment outcomes of India's new and relapse cohorts, 1999-2023, against the model's.\n"
                 'Six cohort years are fitted (the lost share at 1999, 2003 and 2014; all four shares over 2019-2023); the other 19 are predictions', fontsize=12)
    fig.tight_layout()
    fig.savefig(here / 'fig_shares_by_year.png', dpi=120)
    plt.close(fig)


def fig_recorded(arm=2):
    """ True outcomes of a notified course against WHO's recorded outcomes by cohort year (exp 51's fig_recorded, as exp 54 draws it), for
    the leading arm. CLAUDE.md: every calibration's SUMMARY has it """
    plt = plt_()
    df = pd.read_csv(here / 'reruns_outcomes.csv')
    df = df[df.arm == arm].reset_index(drop=True)
    alab = ARMS[arm][0]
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
        ax.errorbar(j, float(cured.mean()), yerr=[[float(cured.mean() - np.percentile(cured, 2.5))], [float(np.percentile(cured, 97.5) - cured.mean())]],
                    color='k', capsize=4, lw=1)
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
    fig.suptitle(f'Exp 55, {alab}: what happens to people starting notified treatment (2019-2023 starts), against what WHO records\n'
                 f'Model: posterior means of {len(df)} draws, error bars the 95% interval of each recorded category. Truly cured: {true_cure.mean():.1f}% '
                 f'({np.percentile(true_cure, 2.5):.1f}-{np.percentile(true_cure, 97.5):.1f}%); recorded success {rec["success"].mean()*100:.1f}%, '
                 f'WHO {who["success"]*100:.1f}% (2019-2023 mean)', fontsize=10)
    fig.tight_layout()
    fig.savefig(here / 'fig_recorded.png', dpi=120)
    plt.close(fig)
    rows = [dict(outcome=lab, who_category=c, mean=mean[k], lo=np.percentile(df[k], 2.5), hi=np.percentile(df[k], 97.5)) for k, lab, c in parts]
    rows += [dict(outcome=f'recorded {cat}', who_category=cat, mean=float(rec[cat].mean()), lo=np.percentile(rec[cat], 2.5),
                  hi=np.percentile(rec[cat], 97.5)) for cat in rec]
    rows += [dict(outcome=f'WHO {cat}, 2019-2023 mean', who_category=cat, mean=who[cat], lo=np.nan, hi=np.nan)
             for cat in ['success', 'failed', 'died', 'lost']]
    pd.DataFrame(rows).to_csv(here / 'recorded.csv', index=False)


def fig_trajectories():
    """ The standing trajectories figure (CLAUDE.md, user 2026-12-19; exp 53's, as exps 49-54 draw it): six panels over 1980-2041, each arm's
    posterior median and 95% band with exp 54 arm 3's median dashed, WHO's 95% bounds on every year, and each target's 95% interval in red """
    plt = plt_()
    from matplotlib.lines import Line2D
    tr = pd.read_csv(here / 'reruns_trajectories.csv')
    arms = [a for a in ARMS if a and a in set(tr.arm)]
    tref = pd.read_csv(e54 / 'reruns_trajectories.csv')
    tref = tref[tref.arm == 3]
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
            series = [(tr[(tr.arm == a) & (tr.year >= 1980)], ARMS[a][1]) for a in arms] + [(tref[tref.year >= 1980], ref_colour)]
            for sr, col in series:
                for part, lab, ls in cov_parts:
                    g = coverage(sr, part).groupby(sr.year).median()
                    ax.plot(g.index, g.values, color=col, lw=1.5, ls=ls)
            handles = [Line2D([], [], color=ARMS[a][1], lw=2, label=ARMS[a][0]) for a in arms]
            handles += [Line2D([], [], color=ref_colour, lw=2, label=ref_label)]
            handles += [Line2D([], [], color='0.35', lw=1.5, ls=ls, label=lab) for _, lab, ls in cov_parts]
            ax.axvline(1995, color='0.8', lw=0.8)
            ax.set_title(title, fontsize=11)
            ax.set_xlim(1980, 2041)
            ax.set_ylim(0, 1)
            ax.set_xlabel('Year')
            ax.legend(handles=handles, fontsize=7, frameon=False, loc='upper left', bbox_to_anchor=(0, -0.11), ncol=2)
            continue
        for a in arms:
            labq, col, ls = ARMS[a]
            g = tr[(tr.arm == a) & (tr.year >= 1980)].groupby('year')[key]
            ax.fill_between(g.median().index, g.quantile(0.025), g.quantile(0.975), color=col, alpha=0.12, lw=0, label=f'arm {a}: posterior 95%')
            ax.plot(g.median().index, g.median(), color=col, lw=1.5, ls=ls, label=f'{labq}: median')
        if key in tref:
            gr = tref[tref.year >= 1980].groupby('year')[key]
            ax.plot(gr.median().index, gr.median(), color=ref_colour, lw=1.5, ls='--', label=f'{ref_label}: median')
        if key == 'prev_15':
            ax.plot([2020], [prev15], 'o', color='k', ms=4, label='Data: national survey, 15+, 2020')
        if key == 'prev_pt_15':
            ax.plot([2020], [0.265], 'o', color='k', ms=5, label='Data: national survey, 2020 (26.5%), not a target')
        for j, (y, col, c, mfc, lab) in enumerate(who_series.get(key, [])):
            y = y.dropna()
            ax.errorbar(y.index + (-0.15 if j == 0 else 0.15), y.values,
                        yerr=[y.values - wb[f'{col}_lo'][y.index].values, wb[f'{col}_hi'][y.index].values - y.values],
                        fmt='o', color=c, mfc=mfc, ms=3.5, capsize=2, lw=0.8, label=lab)
        if key == 'incidence':
            v = p_pulm*d.incidence_all[2020]
            ax.errorbar([2020.45], [v], yerr=[[v - wb.incidence_all_pulm_lo[2020]], [wb.incidence_all_pulm_hi[2020] - v]], fmt='o', color='#7b3294',
                        ms=4.5, capsize=2, lw=0.9, label='Data: pulmonary-scaled, HIV included, 2020 (Prev_to_Inc): WHO, 95%')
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
    fig.suptitle("Exp 55: posterior trajectories of the two arms (100 draws each) and exp 54 arm 3's, 1980-2041. "
                 'Grey line: 1995, when notified treatment starts\n'
                 "WHO's 95% bounds on every year. Red: the targets' 95% intervals; for a ratio, the interval it implies with its other term at "
                 "the data value. Dotted lines: 2005 and 2015, the ratio targets' years", fontsize=10)
    fig.tight_layout(rect=(0, 0, 1, 0.975))
    fig.savefig(here / 'fig_trajectories.png', dpi=110)
    plt.close(fig)


#%% Convergence: what the seeds of one arm do and do not agree on

def convergence():
    """ Whether the seed-to-seed disagreement in the parameters reaches the predictions, where it sits, and whether any prior bound cuts the
    posterior off. Writes summary_predictive.csv, summary_ridge.csv and summary_bounds.csv """
    A = posteriors()
    cells = [(2, arm2_label), (0, ref_label)]

    # 1. Do the seeds agree on each target's prediction?
    rows = []
    for key, lab in cells:
        P = A[key]
        for k in targets:
            if targets[k]['kind'] == 'dirichlet':
                continue
            v = np.asarray(_vals(P, k), dtype=float)
            m = {int(x): np.median(v[P.seed == x]) for x in np.unique(P.seed)}
            a, b = m[min(m)], m[max(m)]
            q = np.percentile(v, [2.5, 97.5])
            rows.append(dict(arm=lab, target=titles.get(k, k), seed1=a, seed2=b, gap_pct=100*abs(a - b)/((a + b)/2), gap_of_95width=abs(a - b)/(q[1] - q[0])))
    pred = pd.DataFrame(rows)
    pred.to_csv(here/'summary_predictive.csv', index=False)
    print('1. Seed-to-seed agreement in each target\'s posterior predictive: the median of each seed\'s draws, the gap between them as a\n'
          '   percentage of the value, and as a fraction of the pooled 95% width. The parameters disagree; the question is whether the\n'
          '   predictions do')
    for key, lab in cells:
        t = pred[pred.arm == lab].sort_values('gap_of_95width', ascending=False)
        print(f'\n   {lab}: median gap {t.gap_pct.median():.2f}% of the value, {t.gap_of_95width.median():.3f} of the 95% width; widest three:')
        for _, r in t.head(3).iterrows():
            print(f'     {r.target:48s} {r.seed1:8.3g} {r.seed2:8.3g}  {r.gap_pct:5.1f}%  {r.gap_of_95width:.3f}')

    # 2. Where the disagreement sits: the ridge, and whether each seed covers it
    P, sp = A[2], A[2].space
    dis = pd.read_csv(here/'summary_agreement_2.csv')
    bad = list(dis.loc[~dis.agree.astype(bool), 'parameter'])
    M = np.column_stack([np.asarray(P.theta[n]) for n in sp.names])
    C = np.corrcoef(M.T)
    rows = []
    for n in bad:
        i = sp.names.index(n)
        o = [j for j in np.argsort(-np.abs(C[i])) if j != i][0]
        v = np.asarray(P.theta[n]); lo, hi = _prior_range(sp, n)
        q = {int(x): np.percentile(v[P.seed == x], [2.5, 50, 97.5]) for x in np.unique(P.seed)}
        a, b = q[min(q)], q[max(q)]
        pool = np.percentile(v, [2.5, 97.5])
        rows.append(dict(parameter=n, partner=sp.names[o], corr=C[i, o], gap_sd=float(dis.loc[dis.parameter == n, 'gap_sd'].iloc[0]),
                         seed1_median=a[1], seed2_median=b[1], seed1_width_of_pooled=(a[2] - a[0])/(pool[1] - pool[0]),
                         seed2_width_of_pooled=(b[2] - b[0])/(pool[1] - pool[0]),
                         each_median_in_other_95=bool(a[0] <= b[1] <= a[2] and b[0] <= a[1] <= b[2]), pooled_of_prior=(pool[1] - pool[0])/(hi - lo)))
    ridge = pd.DataFrame(rows)
    ridge.to_csv(here/'summary_ridge.csv', index=False)
    print('\n2. Arm 2\'s five disagreeing parameters: each one\'s strongest partner in the space, and whether each seed covers the whole of\n'
          '   the pooled posterior or only a segment of it. A seed exploring a segment would have a narrow interval and its median outside\n'
          '   the other seed\'s 95%\n')
    print(ridge.to_string(index=False, float_format=lambda x: f'{x:.2f}'))

    # 3. Does any prior bound cut the posterior off?
    rows = []
    for key, lab in cells:
        P, sp = A[key], A[key].space
        for n in sp.names:
            v = np.asarray(P.theta[n]); lo, hi = _prior_range(sp, n); w = hi - lo
            rows.append(dict(arm=lab, parameter=n, at_lower=np.mean(v < lo + 0.05*w), at_upper=np.mean(v > hi - 0.05*w),
                             width_of_prior=(np.percentile(v, 97.5) - np.percentile(v, 2.5))/w))
    b = pd.DataFrame(rows)
    b.to_csv(here/'summary_bounds.csv', index=False)
    print('\n3. Share of posterior weight within 5% of a prior bound, where it exceeds 0.15. A posterior flat at the bound gives 0.05, so a\n'
          '   larger share means the prior, not the data, is setting the limit\n')
    print(b[b[['at_lower', 'at_upper']].max(axis=1) > 0.15].sort_values('at_upper', ascending=False).to_string(index=False, float_format=lambda x: f'{x:.2f}'))
    a2 = b[b.arm == arm2_label]
    print(f'\n   Arm 2: {int((a2.width_of_prior > 0.8).sum())} of {len(a2)} parameters keep more than 80% of their prior\'s width; median {a2.width_of_prior.median():.2f}.')
    return sc.objdict(predictive=pred, ridge=ridge, bounds=b)


def figures():
    for f in [fig_targets, fig_parameters, fig_coverage, fig_shares_by_year, fig_recorded, fig_trajectories]:
        f()
        print(f'{f.__name__} done', flush=True)


if __name__ == '__main__':
    cmd = sys.argv[1] if len(sys.argv) > 1 else 'tables'
    arg = lambda i, d: int(sys.argv[i]) if len(sys.argv) > i else d # reruns <arm> [n]
    {'tables': tables, 'reruns': lambda: reruns(n=arg(3, 100), arm=arg(2, 2)), 'text': reruns_text, 'convergence': convergence, 'figures': figures}[cmd]()
