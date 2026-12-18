"""
Exp 51's analysis (README, What is reported; SUMMARY): each run's convergence and the candidate criteria, targets and parameters by arm against exp 50's
arm 1 (the same model before exp 51's changes: TB deaths on private treatment), where each posterior sits in its prior, the previously treated shares,
reruns of posterior draws (trajectories from 1975, private courses, true treatment outcomes), and reweighting to see which targets hold the posteriors.

Usage, from the repo root with PYTHONPATH=v4:
    python experiments/51_previously_treated_pre1995/analysis.py tables      # criteria, targets, parameters, shares, reweighting (seconds)
    python experiments/51_previously_treated_pre1995/analysis.py reruns      # 100 posterior draws per arm, rerun with their series (minutes on 4 cores)
    python experiments/51_previously_treated_pre1995/analysis.py figures     # every figure, from the saved outputs
"""
import sys
import importlib.util
import numpy as np
import pandas as pd
import sciris as sc

here = sc.thispath(__file__)
root = here.parents[1]
spec = importlib.util.spec_from_file_location('run51', here / 'run.py')
m = importlib.util.module_from_spec(spec)
sys.modules['run51'] = m
spec.loader.exec_module(m)
r46, r48, r49, r50 = m.r46, m.r48, m.r49, m.r50
import tbode4

e50 = m.e50
arm_names = {0: '0: common changes only', 1: '1: false positives (r)', 2: '2: recording factor (q)', 3: '3: private treatment from 1980'}
arm_colours = {0: '#1f77b4', 1: '#ff7f0e', 2: '#2ca02c', 3: '#d62728'}
e50_colour = '0.45'
e50_label = 'exp 50 arm 1'
targets, target_keys, keys = m.targets, m.target_keys, m.keys
interval = lambda k: r46.interval(targets[k])
centre = lambda k: r46.centre(targets[k])
added = {a: m.arm_pars[a][0] for a in m.arm_pars}


def target_ll(k, x):
    """ One target's log-likelihood term (exp 46's loglik(), one target at a time) """
    return r46.loglik({k: x}, {k: targets[k]})


#%% Posteriors

def posterior(arm):
    """ An arm's posterior, its seeds pooled: parameters on their own scales and on the prior's unit cube, outputs, log-likelihoods, each target's term """
    sp = m.Space(arm)
    runs = {s: sc.load(f) for s, f in ((int(f.stem.split('seed')[1]), f) for f in sorted(here.glob(f'smc_arm{arm}_seed*.obj')))}
    z = np.concatenate([np.asarray(r.z) for r in runs.values()])
    X = [sp.from_unit(v) for v in z]
    P = sc.objdict(arm=arm, names=sp.names, runs=runs, z=z, seed=np.concatenate([np.full(len(r.z), s) for s, r in runs.items()]),
                   theta={k: np.array([x[k] for x in X]) for k in sp.names},
                   outs=np.concatenate([np.array([k['values'] for k in r.kept]) for r in runs.values()]), ll=np.concatenate([np.asarray(r.loglik) for r in runs.values()]))
    P.out = {k: P.outs[:, keys.index(k)] for k in keys}
    P.terms = {k: np.array([target_ll(k, x) for x in P.out[k]]) for k in target_keys}
    return P


def posterior50():
    """ Exp 50's arm 1 (both seeds): the same model before exp 51's changes; its targets scored on exp 50's own notif_pt target """
    sp = r50.Space(1)
    th, outs = {}, []
    for s in [1, 2]:
        r = sc.load(e50 / f'smc_arm1_seed{s}.obj')
        X = [sp.from_unit(v) for v in r.z]
        for k in sp.names:
            th.setdefault(k, []).append(np.array([x[k] for x in X]))
        outs.append(np.array([k['values'] for k in r.kept]))
    outs = np.concatenate(outs)
    return sc.objdict(theta={k: np.concatenate(v) for k, v in th.items()}, out={k: outs[:, r50.keys.index(k)] for k in r50.keys})


def q3(x, w=None):
    x = np.asarray(x, dtype=float)
    if w is None:
        return np.nanpercentile(x, [50, 2.5, 97.5])
    return np.array([r49.wquantile(x, w, q) for q in [0.5, 0.025, 0.975]])


fmt3 = lambda q: f'{q[0]:.3g} ({q[1]:.3g}–{q[2]:.3g})'


#%% Tables

def tables():
    P = {a: posterior(a) for a in m.arms}
    P50 = posterior50()
    L = ['Experiment 51: SMC on Coiled, one seed per arm (arm 3: two, pooled); 1,000 draws per seed, moved=0.9999, max_moves=100']

    # 1. Each run
    rows = []
    for a in m.arms:
      for s, r in P[a].runs.items():
        st, pts = pd.DataFrame(r.stages), r.points
        best = float(np.nanmax(pts.loglik))
        rows.append(dict(arm=a, seed=s, stages=len(st), max_steps=int(st.moves.max()), capped_stages=int((st.moves >= r.max_moves).sum()),
                         median_acceptance=round(float(st.acceptance.median()), 3), points=r.runs, model_runs=r.model_runs, distinct=len(np.unique(r.z, axis=0)),
                         log_evidence=round(r.log_evidence, 2), best_loglik_any_point=round(best, 2), posterior_loglik_median=round(float(np.median(r.loglik)), 2),
                         share_20_below_best=float(np.mean(r.loglik < best - 20)), hours=round(r.secs/3600, 2), workers=r.ncpus))
    conv = pd.DataFrame(rows).set_index(['arm', 'seed'])
    conv.to_csv(here / 'summary_runs.csv')
    L += ['\n1. Each run', conv.T.to_string()]

    # 1b. Agreement between seeds where an arm has two (exp 49's test: each seed's median inside the other's central 50%)
    rows = []
    for a in m.arms:
        p = P[a]
        if len(p.runs) < 2:
            continue
        for k in p.names:
            x1, x2 = p.theta[k][p.seed == 1], p.theta[k][p.seed == 2]
            qa, qb = np.percentile(x1, [25, 50, 75]), np.percentile(x2, [25, 50, 75])
            rows.append(dict(arm=a, parameter=k, agree=bool(qb[0] <= qa[1] <= qb[2] and qa[0] <= qb[1] <= qa[2]),
                             gap_sd=abs(qa[1] - qb[1])/np.std(p.theta[k]), median_1=qa[1], median_2=qb[1]))
    ag = pd.DataFrame(rows)
    ag.to_csv(here / 'summary_agreement.csv', index=False)
    L += ['\n1b. Agreement between seeds (each median inside the other seed\'s central 50%)']
    for a, g in ag.groupby('arm'):
        L.append(f'  arm {a}: {int(g.agree.sum())} of {len(g)} agree; largest gap {g.gap_sd.max():.2f} SD ({g.loc[g.gap_sd.idxmax(), "parameter"]})')

    # 2. Targets by arm
    rows = []
    for k in target_keys:
        lo, hi = interval(k)
        row = dict(target=k, data=f'{centre(k):.3g} ({lo:.3g}–{hi:.3g})')
        row[e50_label] = fmt3(q3(P50.out[k])) if k in P50.out else ''
        for a in m.arms:
            q = q3(P[a].out[k])
            row[f'arm{a}'] = fmt3(q) + ('' if lo <= q[0] <= hi else ' *')
        rows.append(row)
    tg = pd.DataFrame(rows).set_index('target')
    tg.to_csv(here / 'summary_targets.csv')
    L += ['\n2. Targets: posterior median (95%); * = median outside the data\'s 95% interval. notif_pt is the share as compared with the target '
          '(adjusted in arms 1 and 2); exp 50 arm 1\'s is its own, against its narrower target (12.5–18.6%)', tg.to_string()]

    # 3. Parameters by arm, and where each posterior sits in its prior (share of draws in the prior's bottom and top 5%)
    rows, edge = [], []
    names = list(dict.fromkeys(sum([P[a].names for a in m.arms], [])))
    for k in names:
        row = dict(parameter=k, **{e50_label: fmt3(q3(P50.theta[k])) if k in P50.theta else ''})
        for a in m.arms:
            row[f'arm{a}'] = fmt3(q3(P[a].theta[k])) if k in P[a].theta else ''
        rows.append(row)
        for a in m.arms:
            if k in P[a].names:
                u = P[a].z[:, P[a].names.index(k)]
                edge.append(dict(parameter=k, arm=a, bottom5=float(np.mean(u < 0.05)), top5=float(np.mean(u > 0.95)), widened=k in m.widened or k in ('beta', 'u_pre')))
    pr = pd.DataFrame(rows).set_index('parameter')
    pr.to_csv(here / 'summary_parameters.csv')
    ed = pd.DataFrame(edge)
    ed.to_csv(here / 'summary_prior_edges.csv', index=False)
    L += ['\n3. Parameters: posterior median (95%)', pr.to_string()]
    piv = ed.pivot_table(index='parameter', columns='arm', values=['bottom5', 'top5'])
    near = piv[(piv > 0.15).any(axis=1)]
    with pd.option_context('display.float_format', '{:.2f}'.format, 'display.width', 250):
        L += ['\n3b. Parameters with more than 15% of an arm\'s posterior in its prior\'s bottom or top 5% (a prior with no pull would put 5% in each)', near.to_string()]

    # 4. The previously treated shares and the arms' added parameters
    rows = []
    for a in m.arms:
        p = P[a]
        row = dict(arm=a, notif_pt_model=fmt3(q3(p.out['notif_pt_model'])), notif_pt_compared=fmt3(q3(p.out['notif_pt'])), prev_pt_15=fmt3(q3(p.out['prev_pt'])),
                   reported_per_start_2019=fmt3(q3(p.out['reported_per_start_2019'])))
        if a == 1:
            row['g = r × pt'] = fmt3(q3(p.theta['r']*p.out['notif_pt_model']))
        rows.append(row)
    rows.append(dict(arm=e50_label, notif_pt_model=fmt3(q3(P50.out['notif_pt'])), notif_pt_compared='', prev_pt_15=fmt3(q3(P50.out['prev_pt'])), reported_per_start_2019=''))
    sh = pd.DataFrame(rows).set_index('arm')
    sh.to_csv(here / 'summary_shares.csv')
    L += ['\n4. Previously treated shares: of true notified starts in 2019 (model), as compared with the target, and of prevalent TB 15+ in 2020 (survey 26.5%); '
          'reported notifications per true start in 2019 (1 + od)', sh.to_string()]

    # 5. Criteria
    rows = []
    for a in m.arms:
        p = P[a]
        outside = [k for k in target_keys if not interval(k)[0] <= np.median(p.out[k]) <= interval(k)[1]]
        R = list(p.runs.values())
        best = max(float(np.nanmax(r.points.loglik)) for r in R)
        rows.append(dict(arm=a, capped_stages=sum(int((pd.DataFrame(r.stages).moves >= r.max_moves).sum()) for r in R), targets_outside=', '.join(outside) or 'none',
                         share_20_below_best=float(np.mean(p.ll < best - 20)), log_evidence=' / '.join(f'{r.log_evidence:.2f}' for r in R), best_loglik=round(best, 2)))
    cr = pd.DataFrame(rows).set_index('arm')
    cr.to_csv(here / 'summary_criteria.csv')
    L += ['\n5. Criteria (README, What would decide it)', cr.to_string()]

    # 6. Reweighting: which targets hold the posterior where it is
    show = ['alpha', 'sigma', 'kappa', 'half_life', 'tx_covg_2024', 'tx_covg_2010_frac', 'sym_dead_1995', 'sym_dead_frac', 'u_pre', 'zeta', 'f', 'r', 'q', 'rho94']
    show_out = ['prev_to_notif', 'inc_ratio_2005', 'mort_ratio_2005', 'relapse_12', 'eta', 'recorded_failure', 'notif_pt', 'notif_pt_model', 'notif_ratio', 'prev_to_inc']
    drops = {'none': [], 'prev_to_notif': ['prev_to_notif'], 'notif_pt': ['notif_pt'], 'relapse_12': ['relapse_12'],
             'treatment (4)': ['relapse_12', 'eta', 'recorded_failure', 'notif_pt'], '2005 ratios': ['inc_ratio_2005', 'mort_ratio_2005']}
    rows = []
    for a in m.arms:
        p = P[a]
        for name, ks in drops.items():
            lw = -sum(p.terms[k] for k in ks) if ks else np.zeros(len(p.ll))
            w = np.exp(lw - lw.max())
            row = dict(arm=a, dropped=name, ess=round(float(w.sum()**2/(w**2).sum())))
            row.update({k: q3(p.theta[k], w)[0] for k in show if k in p.theta})
            row.update({k: q3(p.out[k], w)[0] for k in show_out})
            rows.append(row)
    rw = pd.DataFrame(rows)
    rw.to_csv(here / 'summary_reweighting.csv', index=False)
    with pd.option_context('display.float_format', '{:.3g}'.format, 'display.width', 250):
        L += ['\n6. Reweighting: posterior medians with the named targets\' likelihood taken out (importance weights 1/L; ESS = effective draws of 1,000; arm 3 of 2,000). '
              'Rows "none" are the posteriors as run', rw.to_string(index=False)]

    # 7. Rank correlations with the quantities in tension, by arm
    from scipy import stats
    rows = []
    for a in m.arms:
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
        L += ['\n7. Posterior rank correlations with Prev_to_Notif, the 2005 ratios and notif_pt (parameters with any |r| > 0.3)', big.to_string(index=False)]

    text = '\n'.join(L)
    sc.savetext(here / 'summary.out', text)
    print(text)
    sc.save(here / 'summary_figdata.obj', sc.objdict(P={a: sc.objdict(names=P[a].names, z=P[a].z, theta=P[a].theta, out=P[a].out) for a in P},
                                                     P50=sc.objdict(theta=P50.theta, out=P50.out)))
    return text


#%% Reruns: trajectories, private courses and true treatment outcomes at posterior draws

def outcome_row(q):
    """ One draw's true outcomes of a notified course over courses started in 2019–2023, and of a private course for someone with TB (exp 50's) """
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
    # A private course for someone with TB (exp 46's solve() with unn_death): a share d_u = the notified course's TB deaths dies; of the rest, the notified
    # course's returns (relapse, and failure or loss not cured) and a share zeta of the remainder return to TB; the others are cured
    r_n = np.array([tbode4.returns_notified(v) for v in o])
    d = np.array([v.died_tb for v in o]) if x.get('unn_death', False) else np.zeros(len(o))
    rel = np.array([v.relapse for v in o])
    z = x['zeta']
    row.update(r_n=float(r_n.mean()), c=tx.c, zeta=z, tau=1 - r48.x_u*x['f'], unn_died=float(d.mean()), unn_relapse=float(rel.mean()), unn_stay=float((r_n - rel).mean()),
               unn_stay_zeta=float((z*(1 - r_n - d)).mean()), unn_cured=float(((1 - z)*(1 - r_n - d)).mean()))
    return row


def yearly(sr, years=range(1975, 2041)):
    """ exp 49's yearly series, plus unnotified (private) courses for people with TB per 100,000, the previously treated share of prevalent TB 15+, and
    treatment rates: courses started for people with TB per person with symptomatic TB per year (the unit of the model's notified rate θ and of ρ₉₄),
    notified (public), unnotified (private) and both, each a year's starts ÷ the year's mean symptomatic share. Coverage, as the model's tx_covg, is 1 − e^(−rate) """
    rows = r49.yearly_series(sr, years=years)
    year, dt = sr.year, sr.dt
    for row in rows:
        y = row['year']
        i = int(np.argmin(np.abs(year - y)))
        inside = (year >= y - 1e-9) & (year < y + 1 - 1e-9)
        row['unnotified'] = 1e5*float(sr.unnotified[inside].sum()/(inside.sum()*dt))
        row['prev_pt_15'] = float(sr.prev_pt_15[i])
        sym = float(sr.sym[inside].mean())
        row['rate_public'] = float(sr.tx_start[inside].sum()/(inside.sum()*sr.dt))/sym
        row['rate_private'] = float(sr.unnotified[inside].sum()/(inside.sum()*sr.dt))/sym
        row['rate_total'] = row['rate_public'] + row['rate_private']
    return rows


def reruns(n=100, seed=51):
    """ n draws from each arm's posterior, rerun with their series: yearly trajectories and each draw's true outcomes """
    rng = np.random.default_rng(seed)
    jobs = []
    for a in m.arms:
        sp = m.Space(a)
        Z = posterior(a).z
        for i in rng.choice(len(Z), n, replace=False):
            jobs.append(((a, int(i)), sp.from_unit(Z[i]), dict(keep=True)))
    res = r46.run_jobs(jobs, n=m.ncpus, log_every=50)
    tr, oc = [], []
    for q in res:
        if q.status != 'ok':
            continue
        a, i = q.i
        tr += [dict(arm=a, draw=i, **row) for row in yearly(q.series)]
        oc.append(dict(arm=a, draw=i, **outcome_row(q)))
    tr, oc = pd.DataFrame(tr), pd.DataFrame(oc)
    tr.to_csv(here / 'reruns_trajectories.csv', index=False)
    oc.to_csv(here / 'reruns_outcomes.csv', index=False)
    print(f'{oc.shape[0]} of {len(jobs)} draws ok')
    reruns_text()


def reruns_text():
    tr, oc = pd.read_csv(here / 'reruns_trajectories.csv'), pd.read_csv(here / 'reruns_outcomes.csv')
    o50 = pd.read_csv(e50 / 'reruns_outcomes.csv')
    o50 = o50[o50.arm == 1]
    cols = ['c', 'complete_cure', 'relapse', 'hidden', 'recorded_failure', 'lost_not_cured', 'died_tb', 'true_cures', 'r_n', 'unn_cured']
    rows = [dict(arm=e50_label, **{k: f'{np.median(o50[k]):.3f}' for k in cols})]
    for a in m.arms:
        g = oc[oc.arm == a]
        rows.append(dict(arm=a, **{k: f'{np.median(g[k]):.3f}' for k in cols}))
    t = pd.DataFrame(rows).set_index('arm')
    med = lambda col, yrs: tr[tr.year.isin(yrs)].pivot_table(index=['arm', 'draw'], columns='year', values=col).groupby('arm').median()
    # Private cures per reported notification, 2019: unnotified courses for people with TB ÷ reported notifications × the share they cure
    y19 = tr[tr.year == 2019].merge(oc[['arm', 'draw', 'unn_cured']], on=['arm', 'draw'])
    d = pd.read_csv(r46.e37 / 'data.csv', index_col='year')
    who = lambda a, b: '; '.join(f'{y}: {d[a][y]:.0f} / {d[b][y]:.0f}' for y in [2000, 2005, 2010, 2015])
    pc = (y19.unnotified/y19.notifications*y19.unn_cured).groupby(y19.arm).median()
    text = ('True outcomes of a notified course (shares of starts, courses started 2019–2023; c = cure-track share; r_n = share returning to TB; '
            'unn_cured = share of private courses for people with TB cured), medians of 100 draws an arm\n' + t.to_string() +
            '\n\nPrevalence 15+ per 100,000 on 1 January, medians\n' + med('prev_15', [1980, 1990, 1995, 2005, 2015, 2020]).round(0).to_string() +
            '\n\nIncidence per 100,000, medians\n' + med('incidence', [1990, 1995, 2000, 2005, 2010, 2015]).round(0).to_string() +
            '\n  WHO, every form / pulmonary-scaled HIV-negative: ' + who('incidence_all', 'pulmonary_scaled_incidence_hivneg') +
            '\n\nTB mortality per 100,000, medians\n' + med('mortality', [1990, 1995, 2000, 2005, 2010, 2015]).round(0).to_string() +
            '\n  WHO, every form / pulmonary-scaled HIV-negative: ' + who('mortality_all', 'pulmonary_scaled_mortality_hivneg') +
            '\n\nUnnotified courses for people with TB per 100,000, medians\n' + med('unnotified', [1985, 1990, 1994, 1995, 2000, 2005, 2019]).round(0).to_string() +
            '\n\nPreviously treated share of prevalent TB 15+, medians (survey 2020: 0.265)\n' + med('prev_pt_15', [1995, 2005, 2020]).round(3).to_string() +
            '\n\nPrivate cures per reported notification, 2019, medians\n' + pc.round(3).to_string())
    for part, lab, _ in cov_parts:
        tr[f'cov_{part}'] = coverage(tr, part)
        text += (f'\n\nTreatment coverage of symptomatic TB, {lab.lower()}: 1 − e^(−courses for people with TB per person with symptomatic TB per year), medians\n'
                 + med(f'cov_{part}', [1985, 1990, 1994, 1996, 2000, 2005, 2010, 2015, 2019, 2024, 2030]).round(2).to_string())
    sc.savetext(here / 'reruns.out', text)
    print(text)


#%% Figures

def plt_():
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    return plt


def fig_targets():
    """ Each target's posterior predictive distribution by arm, with exp 50's arm 1, against the data's 95% interval """
    plt = plt_()
    D = sc.load(here / 'summary_figdata.obj')
    titles = dict(r49.target_titles, inc_ratio_2005='Incidence ratio, 2015 ÷ 2005', mort_ratio_2005='TB deaths ratio, 2015 ÷ 2005',
                  notif_pt='Previously treated share of notifications, 2019\n(as compared; target broadened)')
    fig, axs = plt.subplots(4, 5, figsize=(20, 14))
    for k, ax in zip(target_keys, axs.flat):
        lo, hi = interval(k)
        allv = np.concatenate([D.P[a].out[k] for a in m.arms] + [D.P50.out[k]])
        a0, a1 = np.nanpercentile(allv, [0.5, 99.5])
        bins = np.linspace(min(a0, lo), max(a1, hi), 40)
        ax.axvspan(lo, hi, color='0.88', label='data 95% interval')
        ax.axvline(centre(k), color='0.5', lw=1, label='data centre')
        ax.hist(D.P50.out[k], bins=bins, histtype='step', lw=1.3, ls='--', density=True, color=e50_colour, label=e50_label)
        for a in m.arms:
            ax.hist(D.P[a].out[k], bins=bins, histtype='step', lw=1.4, density=True, color=arm_colours[a], label=f'arm {arm_names[a]}')
        ax.set_title(titles.get(k, k), fontsize=10)
        ax.set_yticks([])
        ax.tick_params(labelsize=9)
    for ax in list(axs.flat)[len(target_keys):]:
        ax.axis('off')
    h, l = axs.flat[0].get_legend_handles_labels()
    axs.flat[len(target_keys)].legend(h, l, fontsize=11, loc='center', frameon=False)
    fig.suptitle('Exp 51: each target\'s posterior predictive distribution by arm, with exp 50\'s arm 1, against the data\'s 95% interval\n'
                 '(treatment targets: courses started 2019–2023; exp 50 arm 1\'s previously treated share is its own, unadjusted)', fontsize=12)
    fig.tight_layout()
    fig.savefig(here / 'fig_targets.png', dpi=110)
    plt.close(fig)


def fig_parameters():
    """ Each parameter's posterior by arm, with exp 50's arm 1, on its own scale; exp 51's prior in light grey """
    plt = plt_()
    titles = dict(beta='Transmission rate (β)', trans_asymp='Asymptomatic infectiousness', pi='Reinfection risk (π)', inf_cle='Clearance, recent infection',
                  inf_non='Recent → non-infectious', inf_asy='Recent → asymptomatic', k_latent='Recent → remote latent', phi='Remote ÷ recent progression (φ)',
                  non_rec='Non-infectious → recovery', non_asy='Non-infectious → asymptomatic', asy_non='Asymptomatic → non-infectious',
                  asy_sym='Asymptomatic → symptomatic', sym_asy='Symptomatic → asymptomatic', sym_dead_1995='TB death rate, 1995',
                  sym_dead_frac='Fall in TB death rate by 2024', tx_covg_2024='Notified coverage, 2024', tx_covg_2010_frac='Coverage 2010 ÷ 2024',
                  alpha='Adherence (α)', sigma='Relapse share (σ)', kappa='Hidden failure share (κ)', psi='Partial cure if lost (ψ)',
                  half_life='Relapse half-life (months)', omega='Reinfection after cure (ω)', u_mu='TB death on treatment (u_μ)', f='Clinical diagnoses not TB (f)',
                  u_pre='Unnotified share pre-2015', r2019='Unnotified 2019 ÷ pre-2015', r2024='Unnotified 2024 ÷ 2019', zeta='Extra return, private (ζ)',
                  r='FP previously treated ÷ pt (r, arm 1)', q='Recording factor (q, arm 2)', rho94='Private rate 1994 (ρ₉₄, arm 3)')
    D = sc.load(here / 'summary_figdata.obj')
    names = list(dict.fromkeys(sum([D.P[a].names for a in m.arms], [])))
    log_scale = getattr(r49, 'log_scale', ['beta', 'inf_cle', 'inf_asy'])
    rng = np.random.default_rng(1)
    prior = {}
    for a in m.arms:
        sp = m.Space(a)
        X = [sp.from_unit(z) for z in rng.random((4000, len(sp.names)))]
        for k in sp.names:
            prior.setdefault(k, np.array([x[k] for x in X]))
    nc = 6
    fig, axs = plt.subplots(int(np.ceil((len(names) + 1)/nc)), nc, figsize=(20, 17))
    for nm, ax in zip(names, axs.flat):
        allv = np.concatenate([D.P[a].theta[nm] for a in m.arms if nm in D.P[a].theta] + ([D.P50.theta[nm]] if nm in D.P50.theta else []) + [prior[nm]])
        lo, hi = np.percentile(allv, [0.2, 99.8])
        log = nm in log_scale
        bins = np.geomspace(lo, hi, 30) if log else np.linspace(lo, hi, 30)
        dens = lambda v: np.histogram(np.log(v) if log else v, bins=np.log(bins) if log else bins, density=True)[0]
        ax.stairs(dens(prior[nm]), bins, fill=True, color='0.9', label='exp 51 prior')
        if nm in D.P50.theta:
            ax.stairs(dens(D.P50.theta[nm]), bins, lw=1.3, ls='--', color=e50_colour, label=e50_label)
        for a in m.arms:
            if nm in D.P[a].theta:
                ax.stairs(dens(D.P[a].theta[nm]), bins, lw=1.4, color=arm_colours[a], label=f'arm {arm_names[a]}')
        if log:
            from matplotlib.ticker import FuncFormatter, LogLocator, NullFormatter
            ax.set_xscale('log')
            ax.xaxis.set_major_locator(LogLocator(subs=(1, 2, 5)))
            ax.xaxis.set_major_formatter(FuncFormatter(lambda v, _: f'{v:g}'))
            ax.xaxis.set_minor_formatter(NullFormatter())
        widened = nm in m.widened or nm in ('beta', 'u_pre')
        ax.set_title(titles.get(nm, nm) + (' *' if widened else ''), fontsize=12)
        ax.set_yticks([])
        ax.tick_params(labelsize=10)
    for ax in list(axs.flat)[len(names):]:
        ax.axis('off')
    h, l = axs.flat[0].get_legend_handles_labels()
    axs.flat[len(names)].legend(h, l, fontsize=12, loc='center', frameon=False)
    fig.suptitle('Exp 51: each parameter\'s posterior by arm, with exp 50\'s arm 1 and exp 51\'s prior (grey). * = prior widened in exp 51. '
                 'Rates per year; on log axes, density per unit of the log', fontsize=13)
    fig.tight_layout(rect=(0, 0, 1, 0.97))
    fig.savefig(here / 'fig_parameters.png', dpi=110)
    plt.close(fig)


def fig_trajectories():
    """ Posterior trajectories by arm (median; 95% band for arms 0 and 3) with exp 50 arm 1's median, against the data and the targets, 1980–2041,
    and treatment coverage """
    plt = plt_()
    tr = pd.read_csv(here / 'reruns_trajectories.csv')
    t50 = pd.read_csv(e50 / 'reruns_trajectories.csv')
    t50 = t50[t50.arm == 1]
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
    panels = {'prev_15': 'Prevalence 15+ (1 Jan) per 100,000', 'incidence': 'Incidence per 100,000', 'mortality': 'TB mortality per 100,000',
              'notifications': 'Reported notifications per 100,000', 'coverage': 'Treatment coverage of symptomatic TB (medians)',
              'prev_pt_15': 'Previously treated share of prevalent TB 15+ (1 Jan)'}
    band_arms = [0, 3]
    fig, axes = plt.subplots(3, 2, figsize=(15, 19))
    for ax, (key, title) in zip(axes.flat, panels.items()):
        if key == 'coverage':
            t = tr[tr.year >= 1980]
            for a in m.arms:
                for part, lab, ls in cov_parts:
                    g = coverage(t[t.arm == a], part).groupby(t.year[t.arm == a]).median()
                    ax.plot(g.index, g.values, color=arm_colours[a], lw=1.5, ls=ls)
            from matplotlib.lines import Line2D
            handles = [Line2D([], [], color=arm_colours[a], lw=2, label=f'arm {arm_names[a]}') for a in m.arms]
            handles += [Line2D([], [], color='0.35', lw=1.5, ls=ls, label=lab) for _, lab, ls in cov_parts]
            ax.axvline(1995, color='0.8', lw=0.8)
            ax.set_title(title, fontsize=11)
            ax.set_xlim(1980, 2041)
            ax.set_ylim(0, 1)
            ax.set_xlabel('Year')
            ax.legend(handles=handles, fontsize=7, frameon=False, loc='upper left', bbox_to_anchor=(0, -0.11), ncol=2)
            continue
        for a in m.arms:
            g = tr[(tr.arm == a) & (tr.year >= 1980)].groupby('year')[key]
            if a in band_arms:
                ax.fill_between(g.median().index, g.quantile(0.025), g.quantile(0.975), color=arm_colours[a], alpha=0.13, lw=0, label=f'arm {a}: posterior 95%')
            ax.plot(g.median().index, g.median(), color=arm_colours[a], lw=1.5, label=f'arm {arm_names[a]}: median')
        if key in t50:
            g = t50[t50.year >= 1980].groupby('year')[key]
            ax.plot(g.median().index, g.median(), color=e50_colour, lw=1.5, ls='--', label=f'{e50_label}: median')
        if key == 'prev_15':
            ax.plot([2020], [prev15], 'o', color='k', ms=4, label='Data: national survey, 15+, 2020')
        if key == 'prev_pt_15':
            ax.plot([2020], [0.265], 'o', color='k', ms=5, label='Data: national survey, 2020 (26.5%)')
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
    fig.suptitle('Exp 51: posterior trajectories by arm (100 draws an arm) and exp 50 arm 1\'s, 1980–2041. Grey line: 1995, when notified treatment starts\n'
                 'WHO\'s 95% bounds on every year. Red: the targets\' 95% intervals; for a ratio, the interval it implies with its other term at the data value. '
                 'Dotted lines: 2005 and 2015, the ratio targets\' years', fontsize=10)
    fig.tight_layout(rect=(0, 0, 1, 0.975))
    fig.savefig(here / 'fig_trajectories.png', dpi=110)
    plt.close(fig)


cov_parts = [('total', 'Overall', '-'), ('public', 'Public (notified)', '--'), ('private', 'Private (unnotified)', ':')]


def coverage(tr, part):
    """ Coverage from a treatment rate, as the model's tx_covg: the chance that someone who stays symptomatic for a year starts a course in it """
    return 1 - np.exp(-tr[f'rate_{part}'])


def fig_coverage():
    """ Public, private and overall treatment coverage of people with symptomatic TB by arm, 1980–2041 (median; 95% band for arms 0 and 3) """
    plt = plt_()
    tr = pd.read_csv(here / 'reruns_trajectories.csv')
    tr = tr[tr.year >= 1980]
    fig, axs = plt.subplots(1, 3, figsize=(16, 5.2), sharey=True)
    for ax, (part, lab, _) in zip(axs, cov_parts):
        for a in m.arms:
            g = coverage(tr[tr.arm == a], part).groupby(tr.year[tr.arm == a])
            if a in (0, 3):
                ax.fill_between(g.median().index, g.quantile(0.025), g.quantile(0.975), color=arm_colours[a], alpha=0.13, lw=0, label=f'arm {a}: posterior 95%')
            ax.plot(g.median().index, g.median(), color=arm_colours[a], lw=1.6, label=f'arm {arm_names[a]}: median')
        ax.axvline(1995, color='0.8', lw=0.8)
        ax.set_title(lab, fontsize=11)
        ax.set_xlim(1980, 2041)
        ax.set_ylim(0, 1)
        ax.set_xlabel('Year')
    axs[0].set_ylabel('Coverage')
    h, l = axs[0].get_legend_handles_labels()
    fig.legend(h, l, fontsize=8.5, frameon=False, loc='lower center', ncol=3)
    fig.suptitle('Exp 51: treatment coverage of people with symptomatic TB by arm (100 draws an arm). Coverage = 1 − e^(−courses for people with TB per person with\n'
                 'symptomatic TB per year), the model\'s scale for notified coverage: the chance that someone who stays symptomatic for a year starts a course in it.\n'
                 'Private counts only courses for people with TB. Overall comes from the summed rates, so it is less than public + private. Grey line: 1995', fontsize=10)
    fig.tight_layout(rect=(0, 0.09, 1, 0.9))
    fig.savefig(here / 'fig_coverage.png', dpi=110)
    plt.close(fig)


def fig_outcomes():
    """ True outcomes of a notified course by arm, with exp 50 arm 1's: stacked shares of starts (courses started 2019–2023), and cure shares """
    plt = plt_()
    oc = pd.read_csv(here / 'reruns_outcomes.csv')
    o50 = pd.read_csv(e50 / 'reruns_outcomes.csv')
    o50 = o50[o50.arm == 1]
    parts = [('complete_cure', 'Cured by completing', '#2ca02c'), ('lost_cured', 'Lost, cured', '#98df8a'), ('relapse', 'Relapse after apparent cure', '#ff7f0e'),
             ('hidden', 'Hidden failure', '#ffbb78'), ('recorded_failure', 'Recorded failure', '#7f7f7f'), ('lost_not_cured', 'Lost, not cured', '#aec7e8'),
             ('died_tb', 'Died of TB', '#d62728'), ('died_bg', 'Died of other causes', '#ff9896')]
    labels = [e50_label] + [f'arm {a}' for a in m.arms]
    groups = [o50] + [oc[oc.arm == a] for a in m.arms]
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
            q = np.percentile(g[k], [2.5, 50, 97.5])*100
            ax.errorbar([q[1]], [i + (j - 0.5)*0.3], xerr=[[q[1] - q[0]], [q[2] - q[1]]], fmt='o^'[j], color=['#555555', '#9467bd'][j], ms=5, capsize=2, label=lab if i == 0 else None)
    ax.set_yticks(range(len(groups)), labels)
    ax.invert_yaxis()
    ax.set_xlabel('% (median and 95%)')
    ax.legend(fontsize=8, frameon=False, loc='upper left', bbox_to_anchor=(0, -0.12))
    ax.set_title('Cure shares', fontsize=11)
    fig.suptitle('Exp 51: true outcomes of a notified course (courses started 2019–2023) by arm, with exp 50 arm 1\'s (100 draws an arm)', fontsize=11)
    fig.tight_layout()
    fig.savefig(here / 'fig_outcomes.png', dpi=110)
    plt.close(fig)


def fig_recorded(arm=3):
    """ True outcomes of a notified course against WHO's recorded outcomes by cohort year (courses started 2019–2023), for one arm's posterior (exp 49's
    fig_outcomes: success; failed, died and lost; and a notified against a private course for someone with TB). CLAUDE.md: every calibration's SUMMARY has it """
    plt = plt_()
    oc = pd.read_csv(here / 'reruns_outcomes.csv')
    df = oc[oc.arm == arm].reset_index(drop=True)
    parts = r49.outcome_parts
    schedule = dict(died=r46.d_share, lost=float(np.mean([r46.ell(y) for y in r46.window])))
    who, wy = r49.who_outcomes(), r49.who_outcomes(yearly=True)
    mean = {k: float(df[k].mean()) for k, _, _ in parts}
    rec = {cat: df[[k for k, _, c in parts if c == cat]].sum(axis=1) for cat in ['success', 'failed', 'died', 'lost']}
    colours = dict(complete_cure='#2ca02c', relapse='#98df8a', hidden='#ff7f0e', recorded_failure='#7f7f7f', died_tb='#d62728', died_bg='#ff9896',
                   lost_cured='#1f77b4', lost_not_cured='#aec7e8')
    fig, axs = plt.subplots(1, 3, figsize=(20, 7.5), gridspec_kw=dict(width_ratios=[1, 2.2, 1.3]))
    names_cat = dict(success='Recorded as success', failed='Recorded as failed', died='Recorded as died', lost='Recorded as lost to follow-up')
    for ax, cats in [(axs[0], ['success']), (axs[1], ['failed', 'died', 'lost'])]:
        ticks, labels = [], []
        bw = 0.17 # WHO's yearly bars, five side by side
        for j, cat in enumerate(cats):
            x0 = 3*j
            for i, y in enumerate(wy.index):
                xi = x0 - 0.34 + i*bw
                ax.bar(xi, wy.loc[y, cat]*100, width=bw*0.9, color='white', edgecolor='k', hatch='//', label='WHO, reported, by cohort year' if (j == 0 and i == 0) else None)
                ticks.append(xi)
                labels.append(str(y))
            if cat in schedule: # The share the model's h and mu_f are solved to (exp 35's schedule: died the 1999–2023 mean, lost a fitted trend)
                ax.plot([x0 - 0.5, x0 + 1.5], [schedule[cat]*100]*2, color='k', ls='--', lw=1.2,
                        label='The model\'s input (solved to; died: the 1999–2023 mean)' if cat == 'died' else None)
            bottom = 0.0
            for k, lab, c in parts:
                if c != cat:
                    continue
                ax.bar(x0 + 1, mean[k]*100, width=0.8, bottom=bottom, color=colours[k], edgecolor='k', label=lab)
                bottom += mean[k]*100
            lo, hi = np.percentile(rec[cat], [2.5, 97.5])*100
            ax.errorbar(x0 + 1, bottom, yerr=[[bottom - lo], [hi - bottom]], color='k', capsize=4, lw=1)
            ticks.append(x0 + 1)
            labels.append('Model\n2019–23')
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
                                   ('Failure or loss, not cured', df.unn_stay, '#ff7f0e'), ('Extra return to TB (ζ)', df.unn_stay_zeta, '#9467bd'),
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
    ax.set_title(f'True outcomes, notified against unnotified private treatment\n(error bars: 95% interval of the share cured). Only τ = {tau.median():.0f}% '
                 f'({np.percentile(tau, 2.5):.0f}–{np.percentile(tau, 97.5):.0f}%)\nof unnotified private courses are for TB; the model counts only those', fontsize=9)
    for ax, ncol in [(axs[0], 1), (axs[1], 2), (axs[2], 1)]:
        ax.legend(loc='upper center', bbox_to_anchor=(0.5, -0.27), ncol=ncol, fontsize=9, frameon=False)
    true_cure = (df.complete_cure + df.lost_cured)*100
    fig.suptitle(f'Exp 51, arm {arm_names[arm]}: what happens to people starting notified treatment (2019–2023 starts), against what WHO records\n'
                 f'Model: posterior means of {len(df)} draws, error bars the 95% interval of each recorded category. Truly cured: {true_cure.mean():.1f}% '
                 f'({np.percentile(true_cure, 2.5):.1f}–{np.percentile(true_cure, 97.5):.1f}%); recorded success {rec["success"].mean()*100:.1f}%, '
                 f'WHO {who["success"]*100:.1f}% (2019–2023 mean)', fontsize=10)
    fig.tight_layout()
    fig.savefig(here / f'fig_recorded_arm{arm}.png', dpi=120)
    plt.close(fig)
    rows = [dict(outcome=lab, who_category=c, mean=mean[k], lo=np.percentile(df[k], 2.5), hi=np.percentile(df[k], 97.5)) for k, lab, c in parts]
    rows += [dict(outcome=f'recorded {cat}', who_category=cat, mean=float(rec[cat].mean()), lo=np.percentile(rec[cat], 2.5), hi=np.percentile(rec[cat], 97.5)) for cat in rec]
    rows += [dict(outcome=f'WHO {cat}, 2019–2023 mean', who_category=cat, mean=who[cat], lo=np.nan, hi=np.nan) for cat in ['success', 'failed', 'died', 'lost']]
    rows += [dict(outcome=f'private course for TB: {k[4:]}', who_category='', mean=float(df[k].mean()), lo=np.percentile(df[k], 2.5), hi=np.percentile(df[k], 97.5))
             for k in ['unn_cured', 'unn_relapse', 'unn_stay', 'unn_stay_zeta', 'unn_died']]
    tab = pd.DataFrame(rows)
    tab.to_csv(here / f'recorded_arm{arm}.csv', index=False)
    print(tab.to_string(index=False, float_format=lambda v: f'{100*v:.2f}%'))


def figures():
    fig_targets()
    fig_parameters()
    if (here / 'reruns_trajectories.csv').exists():
        fig_trajectories()
        fig_coverage()
        fig_outcomes()
        fig_recorded(3)


if __name__ == '__main__':
    cmd = sys.argv[1] if len(sys.argv) > 1 else 'tables'
    dict(tables=tables, reruns=reruns, reruns_text=reruns_text, figures=figures, recorded=fig_recorded)[cmd]()
