"""
Exp 50's analysis (README, Stage 3; SUMMARY): each run's convergence, the adoption criteria, targets and parameters by arm against exp 49's posterior,
reruns of posterior draws (trajectories and true treatment outcomes), and two analyses of what limits the fit:

- reweighting: each arm's posterior with one target's likelihood (or a group's) taken out, by importance weights 1 / L_target, to see which targets
  hold the treatment levers and the 2005 ratios where they are;
- levers: from arm 0's best point, one lever moved at a time (adherence, relapse, hidden failure, the relapse half-life, private treatment's level and
  effectiveness, the coverage ramp and the fall in the TB death rate), with beta retuned so 2020's prevalence stays at the best point's.

Usage, from the repo root with PYTHONPATH=v4:
    python experiments/50_private_treatment/analysis.py tables      # criteria, targets, parameters, reweighting (seconds)
    python experiments/50_private_treatment/analysis.py reruns      # 100 posterior draws per arm, rerun with their series (a few minutes on 4 cores)
    python experiments/50_private_treatment/analysis.py levers      # the lever runs from arm 0's best point (a few minutes on 4 cores)
    python experiments/50_private_treatment/analysis.py figures     # every figure, from the saved outputs
"""
import os
import sys
import importlib.util
import multiprocessing as mp
import numpy as np
import pandas as pd
import sciris as sc

here = sc.thispath(__file__)
root = here.parents[1]
spec = importlib.util.spec_from_file_location('run50', here / 'run.py')
m = importlib.util.module_from_spec(spec)
sys.modules['run50'] = m
spec.loader.exec_module(m)
r46, r48, r49 = m.r46, m.r48, m.r49
import tbode4

runs = [(0, 1), (1, 1), (1, 2), (2, 1), (3, 1), (3, 2), (4, 1), (4, 2)]
arm_names = {0: "0: exp 49's model", 1: '1: lower effectiveness', 2: '2: phase-in', 3: '3: less private treatment', 4: '4: arms 1 + 3'}
arm_colours = {0: '#1f77b4', 1: '#ff7f0e', 2: '#2ca02c', 3: '#d62728', 4: '#9467bd'}
e49_colour = '0.45'
e49 = root / 'experiments' / '49_smc_v14'
suffix49 = '_moved0.9999_max100'
targets, target_keys, keys = m.targets, m.target_keys, m.keys
interval = lambda k: r46.interval(targets[k])
centre = lambda k: r46.centre(targets[k])


def target_ll(k, x):
    """ One target's log-likelihood term (exp 46's loglik(), one target at a time) """
    return r46.loglik({k: x}, {k: targets[k]})


#%% Posteriors

def posterior(arm):
    """ An arm's posterior, its seeds pooled: parameters on their own scales, outputs, log-likelihoods, and each target's term """
    sp = m.Space(arm)
    parts = []
    for a, s in runs:
        if a != arm:
            continue
        r = sc.load(here / f'smc_arm{a}_seed{s}.obj')
        X = [sp.from_unit(z) for z in r.z]
        parts.append(sc.objdict(res=r, seed=np.full(len(X), s), z=np.asarray(r.z), theta={k: np.array([x[k] for x in X]) for k in sp.names},
                                outs=np.array([k['values'] for k in r.kept]), ll=np.asarray(r.loglik)))
    P = sc.objdict(arm=arm, names=sp.names, runs=[p.res for p in parts], seed=np.concatenate([p.seed for p in parts]), z=np.concatenate([p.z for p in parts]),
                   theta={k: np.concatenate([p.theta[k] for p in parts]) for k in sp.names}, outs=np.concatenate([p.outs for p in parts]),
                   ll=np.concatenate([p.ll for p in parts]))
    P.out = {k: P.outs[:, keys.index(k)] for k in keys}
    P.terms = {k: np.array([target_ll(k, x) for x in P.out[k]]) for k in target_keys}
    return P


def posterior49():
    """ Exp 49's posterior (the longer moves, both seeds): parameters and outputs; its 2005 ratios come from its trajectories (100 draws a seed) """
    th, outs = {}, []
    for s in [1, 2]:
        r = sc.load(e49 / f'smc_seed{s}{suffix49}.obj')
        for k in r.names:
            th.setdefault(k, []).append(np.array([t[k] for t in r.theta]))
        outs.append(np.array([k['values'] for k in r.kept]))
        out_keys = list(r.out_keys)
    outs = np.concatenate(outs)
    P = sc.objdict(theta={k: np.concatenate(v) for k, v in th.items()}, out={k: outs[:, out_keys.index(k)] for k in out_keys})
    tr = pd.read_csv(e49 / f'trajectories{suffix49}.csv')
    w = tr.pivot_table(index=['seed', 'draw'], columns='year', values=['incidence', 'mortality'])
    P.out['inc_ratio_2005'] = (w['incidence'][2015]/w['incidence'][2005]).values
    P.out['mort_ratio_2005'] = (w['mortality'][2015]/w['mortality'][2005]).values
    return P


def q3(x, w=None):
    x = np.asarray(x, dtype=float)
    if w is None:
        return np.nanpercentile(x, [50, 2.5, 97.5])
    return np.array([r49.wquantile(x, w, q) for q in [0.5, 0.025, 0.975]])


fmt3 = lambda q: f'{q[0]:.3g} ({q[1]:.3g}–{q[2]:.3g})'


#%% Tables

def tables():
    P = {a: posterior(a) for a in m.arms}
    P49 = posterior49()
    L = ['Experiment 50: SMC on Coiled, 8 runs (arms 1, 3 and 4 with seeds 1 and 2; arms 0 and 2 with seed 1); 1,000 draws each, moved=0.9999, max_moves=100']

    # 1. Each run
    rows = []
    for a, s in runs:
        r = sc.load(here / f'smc_arm{a}_seed{s}.obj')
        st, pts = pd.DataFrame(r.stages), r.points
        rows.append(dict(run=f'arm{a}_seed{s}', stages=len(st), max_steps=int(st.moves.max()), capped_stages=int((st.moves >= r.max_moves).sum()),
                         median_acceptance=round(float(st.acceptance.median()), 3), points=r.runs, model_runs=r.model_runs, distinct=len(np.unique(r.z, axis=0)),
                         log_evidence=round(r.log_evidence, 2), best_loglik_any_point=round(float(np.nanmax(pts.loglik)), 2),
                         posterior_loglik_median=round(float(np.median(r.loglik)), 2), share_20_below_best=float(np.mean(r.loglik < np.nanmax(pts.loglik) - 20)),
                         hours=round(r.secs/3600, 2), workers=r.ncpus))
    conv = pd.DataFrame(rows).set_index('run')
    conv.to_csv(here / 'summary_runs.csv')
    L += ['\n1. Each run', conv.T.to_string()]

    # 2. Agreement between seeds (exp 49's test: each seed's median inside the other's central 50%)
    rows, agree = [], {}
    for a in [1, 3, 4]:
        p = P[a]
        n_ok = 0
        for k in p.names:
            x1, x2 = p.theta[k][p.seed == 1], p.theta[k][p.seed == 2]
            qa, qb = np.percentile(x1, [25, 50, 75]), np.percentile(x2, [25, 50, 75])
            ok = bool(qb[0] <= qa[1] <= qb[2] and qa[0] <= qb[1] <= qa[2])
            n_ok += ok
            rows.append(dict(arm=a, parameter=k, agree=ok, gap_sd=abs(qa[1] - qb[1])/np.std(p.theta[k]), median_1=qa[1], median_2=qb[1]))
        agree[a] = n_ok
    ag = pd.DataFrame(rows)
    ag.to_csv(here / 'summary_agreement.csv', index=False)
    L += ['\n2. Agreement between seeds (each median inside the other seed\'s central 50%)']
    for a in [1, 3, 4]:
        g = ag[ag.arm == a]
        bad = g[~g.agree]
        L.append(f'  arm {a}: {agree[a]} of {len(g)}; disagree: ' + ', '.join(f'{r.parameter} ({r.gap_sd:.2f} SD)' for r in bad.itertuples()))

    # 3. Targets by arm
    rows = []
    for k in target_keys:
        lo, hi = interval(k)
        row = dict(target=k, data=f'{centre(k):.3g} ({lo:.3g}–{hi:.3g})')
        row['exp49'] = fmt3(q3(P49.out[k])) if k in P49.out else ''
        for a in m.arms:
            q = q3(P[a].out[k])
            row[f'arm{a}'] = fmt3(q) + ('' if lo <= q[0] <= hi else ' *')
        rows.append(row)
    tg = pd.DataFrame(rows).set_index('target')
    tg.to_csv(here / 'summary_targets.csv')
    L += ['\n3. Targets: posterior median (95%), seeds pooled; * = median outside the data\'s 95% interval; exp 49\'s 2005 ratios from 200 of its draws', tg.to_string()]

    # 4. Parameters by arm
    rows = []
    for k in P[2].names:
        row = dict(parameter=k, exp49=fmt3(q3(P49.theta[k])) if k in P49.theta else '')
        for a in m.arms:
            row[f'arm{a}'] = fmt3(q3(P[a].theta[k])) if k in P[a].theta else ''
        rows.append(row)
    pr = pd.DataFrame(rows).set_index('parameter')
    pr.to_csv(here / 'summary_parameters.csv')
    L += ['\n4. Parameters: posterior median (95%), seeds pooled', pr.to_string()]

    # 5. Criteria
    rows = []
    for a in m.arms:
        p = P[a]
        outside = [k for k in target_keys if not interval(k)[0] <= np.median(p.out[k]) <= interval(k)[1]]
        caps = sum(int((pd.DataFrame(r.stages).moves >= r.max_moves).sum()) for r in p.runs)
        best = max(float(np.nanmax(r.points.loglik)) for r in p.runs)
        rows.append(dict(arm=a, seeds_agree=f'{agree[a]} of {len(p.names)}' if a in agree else 'one seed', capped_stages=caps,
                         targets_outside=', '.join(outside) or 'none', share_20_below_best=float(np.mean(p.ll < best - 20)),
                         log_evidence=' / '.join(f'{r.log_evidence:.2f}' for r in p.runs)))
    cr = pd.DataFrame(rows).set_index('arm')
    cr.to_csv(here / 'summary_criteria.csv')
    L += ['\n5. Criteria (README, What would decide it)', cr.to_string()]

    # 6. Reweighting: which targets hold the posterior where it is
    show = ['alpha', 'sigma', 'kappa', 'half_life', 'tx_covg_2024', 'tx_covg_2010_frac', 'sym_dead_frac', 'u_pre', 'zeta']
    show_out = ['prev_to_notif', 'inc_ratio_2005', 'mort_ratio_2005', 'relapse_12', 'eta', 'recorded_failure', 'notif_pt', 'notif_ratio', 'prev_to_inc']
    drops = {'none': [], 'prev_to_notif': ['prev_to_notif'], 'relapse_12': ['relapse_12'], 'eta': ['eta'], 'recorded_failure': ['recorded_failure'],
             'notif_pt': ['notif_pt'], 'treatment (4)': ['relapse_12', 'eta', 'recorded_failure', 'notif_pt'], 'notif_ratio': ['notif_ratio'],
             '2005 ratios': ['inc_ratio_2005', 'mort_ratio_2005']}
    rows = []
    for a in m.arms:
        p = P[a]
        for name, ks in drops.items():
            lw = -sum(p.terms[k] for k in ks) if ks else np.zeros(len(p.ll))
            w = np.exp(lw - lw.max())
            ess = w.sum()**2/(w**2).sum()
            row = dict(arm=a, dropped=name, ess=round(float(ess)))
            for k in show:
                if k in p.theta:
                    row[k] = q3(p.theta[k], w)[0]
            for k in show_out:
                row[k] = q3(p.out[k], w)[0]
            rows.append(row)
    rw = pd.DataFrame(rows)
    rw.to_csv(here / 'summary_reweighting.csv', index=False)
    with pd.option_context('display.float_format', '{:.3g}'.format, 'display.width', 250):
        L += ['\n6. Reweighting: posterior medians with the named targets\' likelihood taken out (importance weights 1/L; ESS = effective draws of each arm\'s '
              '1,000–2,000). Rows "none" are the posteriors as run', rw.to_string(index=False)]

    # 7. Posterior correlations (Spearman) with the quantities the 2005 targets and Prev_to_Notif constrain, arm 0 and arm 4
    from scipy import stats
    rows = []
    for a in [0, 4]:
        p = P[a]
        for k in p.names:
            row = dict(arm=a, parameter=k)
            for o in ['prev_to_notif', 'inc_ratio_2005', 'mort_ratio_2005', 'notif_pt']:
                row[o] = stats.spearmanr(p.theta[k], p.out[o])[0]
            rows.append(row)
    co = pd.DataFrame(rows)
    co.to_csv(here / 'summary_correlations.csv', index=False)
    with pd.option_context('display.float_format', '{:.2f}'.format, 'display.width', 250):
        big = co[(co[['prev_to_notif', 'inc_ratio_2005', 'mort_ratio_2005', 'notif_pt']].abs() > 0.3).any(axis=1)]
        L += ['\n7. Posterior rank correlations with Prev_to_Notif, the 2005 ratios and notif_pt (arms 0 and 4; parameters with any |r| > 0.3)', big.to_string(index=False)]

    text = '\n'.join(L)
    sc.savetext(here / 'summary.out', text)
    print(text)
    sc.save(here / 'summary_figdata.obj', sc.objdict(P={a: sc.objdict(names=P[a].names, theta=P[a].theta, out=P[a].out, seed=P[a].seed) for a in P},
                                                     P49=sc.objdict(theta=P49.theta, out=P49.out)))
    return text


#%% Reruns: trajectories and true treatment outcomes at posterior draws

def outcome_row(q):
    """ One draw's true outcomes of a notified course over courses started in 2019–2023, and of a private course for someone with TB (exp 49's outcomes()) """
    from tbode4.treat import outcome_shares_v12
    sol, x = q.solves, q.x
    nat, trend, tx = r46.to_pars(x)
    widths = tbode4.phase_lengths(0.5, 1/6, r46.h0)
    qk = tbode4.q_phases(tx.psi, widths)
    kx = np.array(r46.knots, dtype=float)
    at = lambda kn, y: float(np.interp(y, kx, [kn[k] for k in r46.knots]))
    o = [outcome_shares_v12(tx.c, tx.mu0, at(sol.mu_f, y), at(sol.h, y), qk, widths, tx.sigma, tx.kappa, bg=sol.bg[y], half_life=tx.half_life) for y in r46.window]
    keys_o = ['complete_cure', 'complete_fail', 'relapse', 'hidden', 'recorded_failure', 'died_tb', 'died_bg', 'lost', 'lost_cured', 'success', 'relapse_12', 'true_cures']
    row = {k: float(np.mean([v[k] for v in o])) for k in keys_o}
    row['lost_not_cured'] = row['lost'] - row['lost_cured']
    r_n = float(np.mean([tbode4.returns_notified(v) for v in o]))
    row.update(r_n=r_n, c=tx.c, tau=1 - r48.x_u*x['f'], unn_cured=(1 - r_n)*(1 - x['zeta']))
    return row


def reruns(n=100, seed=50):
    """ n draws from each arm's posterior (seeds pooled), rerun with their series: yearly trajectories and each draw's true outcomes """
    rng = np.random.default_rng(seed)
    jobs = []
    for a in m.arms:
        sp = m.Space(a)
        Z = np.concatenate([sc.load(here / f'smc_arm{a}_seed{s}.obj').z for b, s in runs if b == a])
        for i in rng.choice(len(Z), n, replace=False):
            jobs.append(((a, int(i)), sp.from_unit(Z[i]), dict(keep=True)))
    res = r46.run_jobs(jobs, n=m.ncpus, log_every=50)
    tr, oc = [], []
    for q in res:
        if q.status != 'ok':
            continue
        a, i = q.i
        tr += [dict(arm=a, draw=i, **row) for row in r49.yearly_series(q.series)]
        oc.append(dict(arm=a, draw=i, **outcome_row(q)))
    tr, oc = pd.DataFrame(tr), pd.DataFrame(oc)
    tr.to_csv(here / 'reruns_trajectories.csv', index=False)
    oc.to_csv(here / 'reruns_outcomes.csv', index=False)
    print(f'{oc.shape[0]} of {len(jobs)} draws ok')
    # Exp 49's true outcomes, for the same table
    o49 = sc.load(e49 / f'outcomes{suffix49}.obj').draws
    cols = ['c', 'complete_cure', 'relapse', 'hidden', 'recorded_failure', 'lost_not_cured', 'true_cures', 'r_n', 'unn_cured']
    rows = [dict(arm='exp49', **{k: f'{np.median(o49[k]):.3f}' for k in cols if k in o49})]
    for a in m.arms:
        g = oc[oc.arm == a]
        rows.append(dict(arm=a, **{k: f'{np.median(g[k]):.3f}' for k in cols}))
    t = pd.DataFrame(rows).set_index('arm')
    burden = tr[tr.year.isin([1995, 2005, 2015, 2020])].pivot_table(index=['arm', 'draw'], columns='year', values='prev_15').groupby('arm').median()
    text = ('True outcomes of a notified course (shares of starts, courses started 2019–2023; c = cure-track share; r_n = share returning to TB; '
            'unn_cured = share of private courses for people with TB cured), medians of 100 draws an arm\n' + t.to_string() +
            '\n\nPrevalence 15+ per 100,000 on 1 January, medians\n' + burden.round(0).to_string())
    sc.savetext(here / 'reruns.out', text)
    print(text)


#%% Levers from arm 0's best point, beta retuned to hold 2020's prevalence

lever_grid = sc.objdict(
    alpha=[0.80, 0.75, 0.70, 0.65, 0.60],
    sigma=[0.6, 0.8, 0.95],
    kappa=[0.6, 0.8, 0.95],
    half_life=[24, 48, 96],
    u_pre=[0.3, 0.15, 0.0],
    zeta=[0.5, 0.75, 1.0],
    tx_covg_2010_frac=[0.5, 0.35, 0.2],
    sym_dead_frac=[0.3, 0.15, 0.0],
    tx_covg_2024=[0.6, 0.7, 0.8])

combos = [ # Coverage up with adherence down together (the trade the user asked about): more notifications per case without a faster fall in burden
    ('covg 0.6 + alpha 0.75', dict(tx_covg_2024=0.6, alpha=0.75)),
    ('covg 0.7 + alpha 0.70', dict(tx_covg_2024=0.7, alpha=0.70)),
    ('covg 0.7 + alpha 0.65', dict(tx_covg_2024=0.7, alpha=0.65)),
    ('covg 0.8 + alpha 0.60', dict(tx_covg_2024=0.8, alpha=0.60))]


def best_point(arm=0):
    """ The arm's highest-log-likelihood posterior draw, as a parameter dict """
    best = None
    for a, s in runs:
        if a != arm:
            continue
        r = sc.load(here / f'smc_arm{a}_seed{s}.obj')
        i = int(np.argmax(r.loglik))
        if best is None or r.loglik[i] > best[0]:
            best = (float(r.loglik[i]), r.z[i])
    return m.Space(arm).from_unit(best[1]), best[0]


def retuned(job):
    """ One lever setting: draws with beta adjusted by the secant method on log beta until 2020's 15+ prevalence matches `prev` to 0.1% """
    name, x, prev = job
    x = dict(x)
    b0 = np.log(x['beta'])
    def f(lb):
        r = r46.draw(dict(x, beta=float(np.exp(lb))))
        return (np.log(r.targets['prevalence']) - np.log(prev)) if r.status == 'ok' else np.nan, r
    f0, r0 = f(b0)
    if not np.isfinite(f0):
        return sc.objdict(name=name, status=r0.status, reasons=r0.reasons, x=x, iters=1)
    b1 = b0 - 0.05*np.sign(f0) if f0 != 0 else b0
    f1, r1 = (f0, r0) if b1 == b0 else f(b1)
    it = 2
    while np.isfinite(f1) and abs(f1) > 1e-3 and it < 12:
        b2 = b1 - f1*(b1 - b0)/(f1 - f0) if f1 != f0 else b1 - 0.05
        b2 = float(np.clip(b2, b1 - 0.5, b1 + 0.5))
        b0, f0 = b1, f1
        b1 = b2
        f1, r1 = f(b1)
        it += 1
    out = sc.objdict(name=name, status=r1.status, reasons=r1.reasons, x=dict(x, beta=float(np.exp(b1))), iters=it, miss=float(f1) if np.isfinite(f1) else np.nan,
                     targets={k: float(r1.targets.get(k, np.nan)) for k in keys})
    return out


def levers():
    """ Each lever moved from arm 0's best point, one at a time, beta retuned; saved to levers.obj and summarised in levers.out """
    import tbode4
    x0, ll0 = best_point(0)
    r0 = r46.draw(x0)
    prev = r0.targets['prevalence']
    jobs = [('best', 'best', x0, prev)]
    for k, vals in lever_grid.items():
        for v in vals:
            jobs.append((k, v, dict(x0, **{k: v}), prev))
    for label, ch in combos:
        jobs.append(('combo', label, dict(x0, **ch), prev))
    import starsim as ss
    ss.compile(verbose=False)
    r46.population_by_age()
    with mp.get_context('fork').Pool(m.ncpus, maxtasksperchild=1) as pool:
        guard = r46.memory_guard(pool)
        res = list(pool.map(retuned, [((k, v), x, p) for k, v, x, p in jobs], chunksize=1))
        guard.set()
    rows = []
    for (k, v, _, _), q in zip(jobs, res):
        row = dict(lever=k, value=v, start=x0[k] if k in x0 else np.nan, status=q.status, beta=q.x['beta'], iters=q.iters)
        if q.status == 'ok':
            t = q.targets
            row.update({o: t[o] for o in ['prevalence', 'prev_to_notif', 'inc_ratio_2005', 'mort_ratio_2005', 'relapse_12', 'eta', 'recorded_failure', 'notif_pt',
                                         'notif_ratio', 'prev_to_inc', 'mort_to_inc', 'inc_ratio', 'mort_ratio', 'prop_asymptomatic', 'prev_pt']})
            terms = {o: target_ll(o, t[o]) for o in target_keys}
            row['loglik'] = r46.loglik(t, targets)
            row.update({f'll_{o}': terms[o] for o in target_keys})
        else:
            row['reasons'] = q.reasons
        rows.append(row)
    df = pd.DataFrame(rows)
    df.to_csv(here / 'levers.csv', index=False)
    sc.save(here / 'levers.obj', sc.objdict(x0=x0, ll0=ll0, prev=prev, results=res, table=df))
    base = df.iloc[0]
    cols = ['lever', 'value', 'status', 'beta', 'prev_to_notif', 'inc_ratio_2005', 'mort_ratio_2005', 'relapse_12', 'eta', 'recorded_failure', 'notif_pt', 'notif_ratio', 'loglik']
    lines = [f'Levers from arm 0\'s best point (log-likelihood {ll0:.2f}; beta retuned so 15+ prevalence in 2020 stays at {prev*1e5:.1f} per 100,000)',
             'Starting values: ' + ', '.join(f'{k} {x0[k]:.3g}' for k in lever_grid),
             'Data centres: ' + ', '.join(f'{k} {centre(k):.3g}' for k in ['prev_to_notif', 'inc_ratio_2005', 'mort_ratio_2005', 'relapse_12', 'eta', 'recorded_failure', 'notif_pt', 'notif_ratio'])]
    with pd.option_context('display.float_format', '{:.3g}'.format, 'display.width', 250):
        lines.append(df[[c for c in cols if c in df]].to_string(index=False))
        # The biggest losses in log-likelihood against the best point, per row
        lines.append('\nLargest changes in each target\'s log-likelihood term against the best point (top three per row)')
        for _, row in df.iloc[1:].iterrows():
            if row.status != 'ok':
                lines.append(f'  {row.lever} = {row.value}: {row.status}')
                continue
            d = {o: row[f'll_{o}'] - base[f'll_{o}'] for o in target_keys}
            top = sorted(d.items(), key=lambda kv: kv[1])[:3]
            lines.append(f'  {row.lever} = {row.value}: total {row.loglik - base.loglik:+.1f}; ' + ', '.join(f'{o} {v:+.1f}' for o, v in top))
    text = '\n'.join(lines)
    sc.savetext(here / 'levers.out', text)
    print(text)


#%% Private treatment's cures per notification, before 2015 and in 2019

def private():
    """ Unnotified private courses for people with TB per notification, P(t) (prior_P.py's p_true()), and the cures they give per notification,
    P × (1 − r_n)(1 − ζ_t), at the rerun draws (r_n from each draw's notified course; arm 2's ζ before 2015 is ζ + δ(1 − ζ)); with the
    previously treated shares, f and coverage, by arm and for exp 49 """
    spec2 = importlib.util.spec_from_file_location('priorP', here / 'prior_P.py')
    pp = importlib.util.module_from_spec(spec2)
    spec2.loader.exec_module(pp)
    oc = pd.read_csv(here / 'reruns_outcomes.csv')
    rows = []
    o49 = sc.load(e49 / f'outcomes{suffix49}.obj').draws
    F49 = sc.load(e49 / f'summary_figdata{suffix49}.obj')
    groups = [('exp49', None)] + [(a, a) for a in m.arms]
    for label, a in groups:
        if a is None:
            th = {k: np.asarray(F49.theta[k]) for k in ['u_pre', 'r2019', 'r2024', 'f', 'zeta']}
            idx = [(int(sd) - 1)*len(th['f'])//2 + int(d) for sd, d in zip(o49.seed, o49.draw)] if len(th['f']) == 2000 else None
            r_n = o49.r_n.values
            if idx is None:
                continue
            th = {k: v[idx] for k, v in th.items()}
            zpre = th['zeta']
        else:
            P = posterior(a)
            g = oc[oc.arm == a]
            th = {k: P.theta[k][g.draw.values] for k in P.names}
            r_n = g.r_n.values
            zpre = th['zeta'] + th.get('delta', 0*th['zeta'])*(1 - th['zeta'])
        Pt = pp.p_true(th['u_pre'], th['r2019'], th['r2024'], th['f'])
        cures_pre = Pt['Before 2015']*(1 - r_n)*(1 - zpre)
        cures_19 = Pt['2019']*(1 - r_n)*(1 - th['zeta'])
        rows.append(dict(arm=label, P_before_2015=fmt3(q3(Pt['Before 2015'])), cures_per_notif_before_2015=fmt3(q3(cures_pre)),
                         P_2019=fmt3(q3(Pt['2019'])), cures_per_notif_2019=fmt3(q3(cures_19))))
    t = pd.DataFrame(rows).set_index('arm')
    D = sc.load(here / 'summary_figdata.obj')
    rows = [dict(arm='exp49', **{k: fmt3(q3(D.P49.out[k])) if k in D.P49.out else '' for k in ['prev_pt', 'notif_pt']},
                 **{k: fmt3(q3(D.P49.theta[k])) for k in ['f', 'tx_covg_2024', 'tx_covg_2010_frac']})]
    for a in m.arms:
        rows.append(dict(arm=a, **{k: fmt3(q3(D.P[a].out[k])) for k in ['prev_pt', 'notif_pt']}, **{k: fmt3(q3(D.P[a].theta[k])) for k in ['f', 'tx_covg_2024', 'tx_covg_2010_frac']}))
    t2 = pd.DataFrame(rows).set_index('arm')
    text = ('Unnotified private courses for people with TB per notification (P) and the cures they give per notification, median (95%), 100 draws an arm '
            '(exp 49: 200)\n' + t.to_string() + '\n\nPreviously treated shares (prevalence: survey 26.5%; notifications: target 15.4%), f and coverage, posterior median (95%)\n' + t2.to_string())
    sc.savetext(here / 'private.out', text)
    print(text)


#%% Figures

def plt_():
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    return plt


def fig_targets():
    """ Each target's posterior predictive distribution by arm (seeds pooled), with exp 49's, against the data's 95% interval """
    plt = plt_()
    D = sc.load(here / 'summary_figdata.obj')
    titles = dict(r49.target_titles, inc_ratio_2005='Incidence ratio, 2015 ÷ 2005 (likelihood zero above 1)', mort_ratio_2005='TB deaths ratio, 2015 ÷ 2005')
    fig, axs = plt.subplots(4, 5, figsize=(20, 14))
    for k, ax in zip(target_keys, axs.flat):
        lo, hi = interval(k)
        allv = np.concatenate([D.P[a].out[k] for a in m.arms] + ([D.P49.out[k]] if k in D.P49.out else []))
        a0, a1 = np.nanpercentile(allv, [0.5, 99.5])
        bins = np.linspace(min(a0, lo), max(a1, hi), 40)
        ax.axvspan(lo, hi, color='0.88', label='data 95% interval')
        ax.axvline(centre(k), color='0.5', lw=1, label='data centre')
        if k in D.P49.out:
            ax.hist(D.P49.out[k], bins=bins, histtype='step', lw=1.3, ls='--', density=True, color=e49_colour, label='exp 49')
        for a in m.arms:
            ax.hist(D.P[a].out[k], bins=bins, histtype='step', lw=1.4, density=True, color=arm_colours[a], label=f'arm {arm_names[a]}')
        ax.set_title(f'{titles[k]}\n({k})', fontsize=9)
        ax.set_yticks([])
        ax.tick_params(labelsize=8)
    for ax in list(axs.flat)[len(target_keys):]:
        ax.axis('off')
    h, l = axs.flat[0].get_legend_handles_labels()
    axs.flat[len(target_keys)].legend(h, l, fontsize=10, loc='center', frameon=False)
    fig.suptitle('Exp 50: each target\'s posterior predictive distribution by arm (seeds pooled), with exp 49\'s, against the data\'s 95% interval\n'
                 '(treatment targets: courses started 2019–2023; exp 49\'s 2005 ratios from 200 of its draws)', fontsize=11)
    fig.tight_layout()
    fig.savefig(here / 'fig_targets.png', dpi=110)
    plt.close(fig)


short_titles = dict( # One-line titles for fig_parameters(); rates per year
    beta='Transmission rate (β)', trans_asymp='Asymptomatic infectiousness', pi='Reinfection risk (π)', inf_cle='Clearance, recent infection',
    inf_non='Recent → non-infectious', inf_asy='Recent → asymptomatic', k_latent='Recent → remote latent', phi='Remote ÷ recent progression (φ)',
    non_rec='Non-infectious → recovery', non_asy='Non-infectious → asymptomatic', asy_non='Asymptomatic → non-infectious', asy_sym='Asymptomatic → symptomatic',
    sym_asy='Symptomatic → asymptomatic', sym_dead_1995='TB death rate, 1995', sym_dead_frac='Fall in TB death rate by 2024', tx_covg_2024='Notified coverage, 2024',
    tx_covg_2010_frac='Coverage 2010 ÷ 2024', alpha='Adherence (α)', sigma='Relapse share (σ)', kappa='Hidden failure share (κ)', psi='Partial cure if lost (ψ)',
    half_life='Relapse half-life (months)', omega='Reinfection after cure (ω)', u_mu='TB death on treatment (u_μ)', f='Clinical diagnoses not TB (f)',
    u_pre='Unnotified share pre-2015', r2019='Unnotified 2019 ÷ pre-2015', r2024='Unnotified 2024 ÷ 2019', zeta='Extra return, private (ζ)',
    delta='Private worse pre-2015 (δ)')


def fig_parameters():
    """ Each parameter's posterior by arm (seeds pooled), with exp 49's, on its own scale """
    plt = plt_()
    D = sc.load(here / 'summary_figdata.obj')
    names = D.P[2].names
    log_scale = getattr(r49, 'log_scale', ['beta', 'inf_cle', 'inf_asy'])
    nc = 6
    fig, axs = plt.subplots(int(np.ceil((len(names) + 1)/nc)), nc, figsize=(20, 16))
    for nm, ax in zip(names, axs.flat):
        allv = np.concatenate([D.P[a].theta[nm] for a in m.arms if nm in D.P[a].theta] + ([D.P49.theta[nm]] if nm in D.P49.theta else []))
        lo, hi = np.percentile(allv, [0.2, 99.8])
        log = nm in log_scale
        bins = np.geomspace(lo, hi, 30) if log else np.linspace(lo, hi, 30)
        dens = lambda v: np.histogram(np.log(v) if log else v, bins=np.log(bins) if log else bins, density=True)[0]
        if nm in D.P49.theta:
            ax.stairs(dens(D.P49.theta[nm]), bins, lw=1.3, ls='--', color=e49_colour, label='exp 49')
        for a in m.arms:
            if nm in D.P[a].theta:
                ax.stairs(dens(D.P[a].theta[nm]), bins, lw=1.4, color=arm_colours[a], label=f'arm {arm_names[a]}')
        if log:
            from matplotlib.ticker import FuncFormatter, LogLocator, NullFormatter
            ax.set_xscale('log')
            ax.xaxis.set_major_locator(LogLocator(subs=(1, 2, 5)))
            ax.xaxis.set_major_formatter(FuncFormatter(lambda v, _: f'{v:g}'))
            ax.xaxis.set_minor_formatter(NullFormatter())
        ax.set_title(short_titles[nm], fontsize=12)
        ax.set_yticks([])
        ax.tick_params(labelsize=10)
    for ax in list(axs.flat)[len(names):]:
        ax.axis('off')
    h, l = axs.flat[0].get_legend_handles_labels()
    axs.flat[len(names)].legend(h, l, fontsize=12, loc='center', frameon=False)
    fig.suptitle('Exp 50: each parameter\'s posterior by arm (seeds pooled), with exp 49\'s. Rates per year; on log axes, density per unit of the log', fontsize=13)
    fig.tight_layout(rect=(0, 0, 1, 0.97))
    fig.savefig(here / 'fig_parameters.png', dpi=110)
    plt.close(fig)


def fig_trajectories():
    """ Posterior trajectories by arm (median; 95% band for arm 0) with exp 49's median, against the data and the targets, 1995–2041 (as exp 49's figure) """
    plt = plt_()
    tr = pd.read_csv(here / 'reruns_trajectories.csv')
    t49 = pd.read_csv(e49 / f'trajectories{suffix49}.csv')
    e37 = r46.e37
    d = pd.read_csv(e37 / 'data.csv', index_col='year').loc[2000:2024]
    wb = pd.read_csv(e37 / 'who_bounds.csv', index_col='year').loc[2000:2024]
    nd = r49.notification_data()
    p_pulm = float((d.pulmonary_scaled_incidence_hivneg/d.incidence_hivneg).dropna().iloc[0])
    prev15 = 310.296 # The survey's 15+ prevalence, 2020
    iv = lambda k: (r46.centre(targets[k]), *interval(k))
    _, lo, hi = iv('prevalence')
    r40, pn, nr = iv('prev_2040_ratio'), iv('prev_to_notif'), iv('notif_ratio')
    n15 = nd.notifications_pulm_ret[2015]
    red = '#c0392b'
    bars = {'prev_15': [(2020, prev15, lo*1e5, hi*1e5, 'Target: prevalence 2020, 95%', 's'),
                        (2040, r40[0]*prev15, r40[1]*prev15, r40[2]*prev15, 'Target: prevalence 2040 ÷ 2020 (an anchor, not data), 95%, × 2020\'s survey value', 'D')],
            'notifications': [(2019, prev15/pn[0], prev15/pn[2], prev15/pn[1], 'Target: Prev_to_Notif, 95%: survey prevalence ÷ the ratio (2019)', 's'),
                              (2024.4, nr[0]*n15, nr[1]*n15, nr[2]*n15, 'Target: Notif_Ratio 2024 ÷ 2015, 95%: × 2015\'s notifications', 'D')]}
    who_series = dict(incidence=[(d.incidence_all, 'incidence_all', '0.5', 'none', 'Data: every form and HIV status: WHO, 95%'),
                                 (d.pulmonary_scaled_incidence_hivneg, 'incidence_hivneg_pulm', 'k', 'k', 'Data: pulmonary-scaled, HIV-negative (targets use it): WHO, 95%')],
                      mortality=[(d.mortality_all, 'mortality_all', '0.5', 'none', 'Data: every form and HIV status: WHO, 95%'),
                                 (d.pulmonary_scaled_mortality_hivneg, 'mortality_hivneg_pulm', 'k', 'k', 'Data: pulmonary-scaled, HIV-negative (targets use it): WHO, 95%')])
    panels = {'prev_15': 'Prevalence 15+ (1 Jan)', 'incidence': 'Incidence', 'mortality': 'TB mortality', 'notifications': 'Reported notifications'}
    fig, axes = plt.subplots(2, 2, figsize=(15, 13))
    for ax, (key, title) in zip(axes.flat, panels.items()):
        for a in m.arms:
            g = tr[(tr.arm == a) & (tr.year >= 1995)].groupby('year')[key]
            if a == 0:
                ax.fill_between(g.median().index, g.quantile(0.025), g.quantile(0.975), color=arm_colours[0], alpha=0.15, lw=0, label='arm 0: posterior 95%')
            ax.plot(g.median().index, g.median(), color=arm_colours[a], lw=1.5, label=f'arm {arm_names[a]}: median')
        g = t49[t49.year >= 1995].groupby('year')[key]
        ax.plot(g.median().index, g.median(), color=e49_colour, lw=1.5, ls='--', label='exp 49: median')
        if key == 'prev_15':
            ax.plot([2020], [prev15], 'o', color='k', ms=4, label='Data: national survey, 15+, 2020')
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
        ax.set_title(title + ' per 100,000', fontsize=11)
        ax.set_xlim(1995, 2041)
        ax.set_ylim(bottom=0)
        ax.set_xlabel('Year')
        ax.legend(fontsize=7, frameon=False, loc='upper left', bbox_to_anchor=(0, -0.11), ncol=2)
    fig.suptitle('Exp 50: posterior trajectories by arm (100 draws an arm, seeds pooled) and exp 49\'s, 1995–2041\n'
                 'WHO\'s 95% bounds on every year. Red: the targets\' 95% intervals; for a ratio, the interval it implies with its other term at the data value. '
                 'Dotted lines: 2005 and 2015, the new ratio targets\' years', fontsize=10)
    fig.tight_layout()
    fig.savefig(here / 'fig_trajectories.png', dpi=110)
    plt.close(fig)


def fig_outcomes():
    """ True outcomes of a notified course by arm, with exp 49's: stacked shares of starts (courses started 2019–2023), medians """
    plt = plt_()
    oc = pd.read_csv(here / 'reruns_outcomes.csv')
    o49 = sc.load(e49 / f'outcomes{suffix49}.obj').draws
    parts = [('complete_cure', 'Cured by completing', '#2ca02c'), ('lost_cured', 'Lost, cured', '#98df8a'), ('relapse', 'Relapse after apparent cure', '#ff7f0e'),
             ('hidden', 'Hidden failure', '#ffbb78'), ('recorded_failure', 'Recorded failure', '#7f7f7f'), ('lost_not_cured', 'Lost, not cured', '#aec7e8'),
             ('died_tb', 'Died of TB', '#d62728'), ('died_bg', 'Died of other causes', '#ff9896')]
    labels = ['exp 49'] + [f'arm {a}' for a in m.arms]
    groups = [o49] + [oc[oc.arm == a] for a in m.arms]
    fig, axs = plt.subplots(1, 2, figsize=(15, 5.5), gridspec_kw=dict(width_ratios=[1.4, 1]))
    ax = axs[0]
    bottom = np.zeros(len(groups))
    for k, lab, col in parts:
        v = np.array([g[k].mean()*100 for g in groups])
        ax.barh(labels, v, left=bottom, color=col, edgecolor='white', lw=1, label=lab)
        bottom += v
    ax.invert_yaxis()
    ax.set_xlabel('Share of notified courses started (%), posterior mean')
    ax.set_xlim(0, 100)
    ax.legend(fontsize=8, ncol=2, frameon=False, loc='upper left', bbox_to_anchor=(0, -0.12))
    ax.set_title('True outcomes of a notified course', fontsize=11)
    ax = axs[1]
    for j, (k, lab) in enumerate([('c', 'Notified course: cure-track share (c = α × 0.95)'), ('unn_cured', 'Private course for someone with TB: share cured')]):
        for i, g in enumerate(groups):
            if k not in g:
                continue
            q = np.percentile(g[k], [2.5, 50, 97.5])*100
            ax.errorbar([q[1]], [i + (j - 0.5)*0.3], xerr=[[q[1] - q[0]], [q[2] - q[1]]], fmt='o^'[j], color=['#555555', '#9467bd'][j], ms=5, capsize=2, label=lab if i == 0 else None)
    ax.set_yticks(range(len(groups)), labels)
    ax.invert_yaxis()
    ax.set_xlabel('% (median and 95%)')
    ax.legend(fontsize=8, frameon=False, loc='upper left', bbox_to_anchor=(0, -0.12))
    ax.set_title('Cure shares', fontsize=11)
    fig.suptitle('Exp 50: true outcomes of a notified course (courses started 2019–2023) by arm, with exp 49\'s (100 draws an arm; exp 49: 200)', fontsize=11)
    fig.tight_layout()
    fig.savefig(here / 'fig_outcomes.png', dpi=110)
    plt.close(fig)


def fig_levers():
    """ The lever runs: for each lever, the quantities the 2005 targets and Prev_to_Notif constrain and the treatment targets, each ÷ its data centre,
    and the total log-likelihood against the best point """
    plt = plt_()
    df = pd.read_csv(here / 'levers.csv')
    base = df.iloc[0]
    want = [('prev_to_notif', 'Prev ÷ notifications'), ('inc_ratio_2005', 'Incidence 2015 ÷ 2005'), ('mort_ratio_2005', 'Deaths 2015 ÷ 2005')]
    tx = [('relapse_12', 'Relapse within 12 months'), ('eta', 'Hidden failure share'), ('recorded_failure', 'Recorded failure'), ('notif_pt', 'Previously treated share'),
          ('notif_ratio', 'Notifications 2024 ÷ 2015')]
    lv = list(lever_grid)
    titles = dict(alpha='Adherence α', sigma='Relapse share σ', kappa='Hidden failure share κ', half_life='Relapse half-life (months)',
                  u_pre='Unnotified share before 2015 (u_pre)', zeta='Extra return after private treatment (ζ)', tx_covg_2010_frac='Coverage 2010 ÷ 2024',
                  sym_dead_frac='Fall in TB death rate by 2024', tx_covg_2024='Notified coverage 2024')
    fig, axs = plt.subplots(3, len(lv), figsize=(3.0*len(lv), 9.5), sharey='row')
    for j, k in enumerate(lv):
        g = pd.concat([df.iloc[[0]], df[df.lever == k]])
        x = np.r_[base_value(k, df), g.value.iloc[1:].astype(float)]
        order = np.argsort(x)
        for row, group in [(0, want), (1, tx)]:
            ax = axs[row, j]
            for i, (o, lab) in enumerate(group):
                lo, hi = interval(o)
                y = (g[o].values/centre(o))[order]
                ax.plot(x[order], y, 'o-', ms=3.5, lw=1.3, color=f'C{i}', label=lab)
            ax.axhline(1, color='0.6', lw=0.8)
            ax.set_yscale('log')
        ax = axs[2, j]
        ax.plot(x[order], (g.loglik.values - base.loglik)[order], 'o-', ms=3.5, color='k')
        ax.axhline(0, color='0.6', lw=0.8)
        ax.axvline(x[0], color='0.7', lw=0.8, ls=':')
        for row in range(2):
            axs[row, j].axvline(x[0], color='0.7', lw=0.8, ls=':')
        axs[0, j].set_title(titles[k], fontsize=9)
        axs[2, j].set_xlabel('value (dotted: best point)', fontsize=8)
    axs[0, 0].set_ylabel('÷ data centre')
    axs[1, 0].set_ylabel('÷ data centre')
    axs[2, 0].set_ylabel('log-likelihood − best point\'s')
    axs[0, -1].legend(fontsize=8, frameon=False, loc='upper left', bbox_to_anchor=(1.02, 1))
    axs[1, -1].legend(fontsize=8, frameon=False, loc='upper left', bbox_to_anchor=(1.02, 1))
    fig.suptitle('Exp 50: one lever at a time from arm 0\'s best point, transmission (beta) retuned so 2020\'s 15+ prevalence is unchanged\n'
                 'Top: what the 2005 targets and Prev ÷ notifications constrain; middle: treatment and notification targets; bottom: total log-likelihood', fontsize=11)
    fig.tight_layout()
    fig.savefig(here / 'fig_levers.png', dpi=110)
    plt.close(fig)


def base_value(k, df):
    return float(df[df.lever == k].start.iloc[0])


def figures():
    fig_targets()
    fig_parameters()
    if (here / 'reruns_trajectories.csv').exists():
        fig_trajectories()
        fig_outcomes()
    if (here / 'levers.csv').exists():
        fig_levers()


if __name__ == '__main__':
    cmd = sys.argv[1] if len(sys.argv) > 1 else 'tables'
    dict(tables=tables, reruns=reruns, levers=levers, private=private, figures=figures)[cmd]()
