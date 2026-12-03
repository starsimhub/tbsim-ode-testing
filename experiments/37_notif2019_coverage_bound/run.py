"""
Experiment 37, v4 environment: exp 36's calibration (tbode4.fastode_age, IMIS; pulmonary, HIV-negative targets) with Prev_to_Notif from 2019's
notifications and tx_covg_2024's prior U(0.30, 0.95). See README.md. Run from the repo root (targets.py first, once), in order; on zebra with
EXP37_NCPUS=160:

    PYTHONPATH=v4 v4/.venv/bin/python experiments/37_notif2019_coverage_bound/run.py coverage    # prior predictive check
    PYTHONPATH=v4 v4/.venv/bin/python experiments/37_notif2019_coverage_bound/run.py real        # IMIS seed 1
    PYTHONPATH=v4 v4/.venv/bin/python experiments/37_notif2019_coverage_bound/run.py real_seed2  # IMIS seed 2 (convergence)
    PYTHONPATH=v4 v4/.venv/bin/python experiments/37_notif2019_coverage_bound/run.py summary     # tables and figures from the saved runs

`all` runs coverage, real, real_seed2 and summary. The agents check is agents.py.
"""
import os
for _k in ['NUMBA_NUM_THREADS', 'OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS']:
    os.environ.setdefault(_k, '1')
import sys
import numpy as np
import pandas as pd
import sciris as sc
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

outdir = sc.thispath(__file__)
sys.path.insert(0, str(outdir))
import calib as cb # noqa: E402
import tbode4 # noqa: E402

fn = sc.objdict({k: outdir / f'{k}.obj' for k in ['coverage', 'real', 'real_seed2']})
exp36 = cb.root / 'experiments' / '36_pulmonary_hivneg_targets'
exp32 = cb.root / 'experiments' / '32_demography_calibration'

labels = dict(prevalence='Prevalence 15+, 2020 (per 100k)', prop_asymptomatic='Share asymptomatic, 15+', prev_to_inc='Prevalence 15+ ÷ incidence (y)',
              mort_to_inc='Mortality ÷ incidence', prev_to_notif='Prevalence 15+ ÷ notifications (y)', inc_ratio='Incidence 2024 ÷ 2015',
              mort_ratio='Mortality 2024 ÷ 2015', prev_2040_ratio='Prevalence 15+, 2040 ÷ 2020', ProgressionY1='ProgressionY1', ProgressionRatio='ProgressionRatio')
scale = dict(prevalence=1e5)
# Data over time, per 100,000 (targets.py): every form and HIV status (as exp 32's targets), and the pulmonary, HIV-negative series the targets now use
_d = pd.read_csv(outdir / 'data.csv', index_col='year').loc[2010:2024]
data = sc.objdict(incidence=sc.objdict(all=_d.incidence_all, model=_d.pulmonary_scaled_incidence_hivneg),
                  mortality=sc.objdict(all=_d.mortality_all, model=_d.pulmonary_scaled_mortality_hivneg),
                  notifications=sc.objdict(all=_d.notifications_all, model=_d.notifications_pulm.dropna()),
                  prev15=sc.objdict(model=pd.Series({2020: 310.296})))
model_label = dict(incidence='Data: pulmonary-scaled, HIV-negative (Inc_Ratio, Mort_to_Inc)', mortality='Data: pulmonary-scaled, HIV-negative (Mort_to_Inc, Mort_Ratio)',
                   notifications='Data: pulmonary, new and relapse (Prev_to_Notif)', prev15='Data: national survey, 15+ (Prevalence)')
p_pulm = float((_d.pulmonary_scaled_incidence_hivneg/_d.incidence_hivneg).dropna().iloc[0]) # The pulmonary share p (targets.py), the same every year


def target_bars():
    """
    Each target's 95% interval (the likelihood's: Jeffreys for the Binomial, ±1.96σ in the log for a log-Normal) shown on one data point per
    panel. Only prevalence is a target on a level; for a ratio, the bar is the interval the ratio implies for that point with the ratio's other
    term held at its data value. Returns {panel: [(x, y, lo, hi, label, marker)]}
    """
    iv = {k: target_interval(t) for k, t in cb.targets.items()}
    prev15 = data.prev15.model[2020]
    inc, mort = data.incidence.model, data.mortality.model
    inc_p_all_2020 = p_pulm*_d.incidence_all[2020] # Prev_to_Inc keeps HIV-positive TB (pulmonary-scaled incidence, every HIV status)
    bars = {'prev_15+': [(2020, prev15, iv['prevalence'][1]*1e5, iv['prevalence'][2]*1e5, 'Prevalence, 95%', 's'),
                         (2040, iv['prev_2040_ratio'][0]*prev15, iv['prev_2040_ratio'][1]*prev15, iv['prev_2040_ratio'][2]*prev15,
                          'Prevalence 2040 ÷ 2020 (an anchor, not data), 95%, × 2020\'s survey value', 'D')],
            'notifications': [(cb.notif_year, prev15/iv['prev_to_notif'][0], prev15/iv['prev_to_notif'][2], prev15/iv['prev_to_notif'][1],
                               f'Prev_to_Notif, 95%: survey prevalence ÷ the ratio ({cb.notif_year})', 's')],
            'incidence': [(2020, prev15/iv['prev_to_inc'][0], prev15/iv['prev_to_inc'][2], prev15/iv['prev_to_inc'][1],
                           'Prev_to_Inc, 95%: survey prevalence ÷ the ratio (pulmonary-scaled, HIV included, 2020)', 's'),
                          (2024.4, iv['inc_ratio'][0]*inc[2015], iv['inc_ratio'][1]*inc[2015], iv['inc_ratio'][2]*inc[2015], 'Inc_Ratio, 95%: × 2015\'s incidence', 'D')],
            'mortality': [(2023.6, iv['mort_to_inc'][0]*inc[2024], iv['mort_to_inc'][1]*inc[2024], iv['mort_to_inc'][2]*inc[2024], 'Mort_to_Inc, 95%: × 2024\'s incidence', 's'),
                          (2024.4, iv['mort_ratio'][0]*mort[2015], iv['mort_ratio'][1]*mort[2015], iv['mort_ratio'][2]*mort[2015], 'Mort_Ratio, 95%: × 2015\'s mortality', 'D')]}
    return bars, inc_p_all_2020
colors = sc.objdict(real='#1f4e8c', real_seed2='#c4620b', exp36='0.3', exp36_seed2='0.55', exp32='0.7', exp32_seed2='0.85')


def target_interval(t):
    """ The target's mean and 95% interval (Jeffreys for a Binomial, ±1.96σ in the log for a log-Normal) """
    if t['kind'] == 'binomial':
        from scipy.stats import beta
        return t['x']/t['n'], *beta.ppf([0.025, 0.975], t['x'] + 0.5, t['n'] - t['x'] + 0.5)
    return t['mean'], t['mean']*np.exp(-1.96*t['sigma']), t['mean']*np.exp(1.96*t['sigma'])


def weighted_quantile(x, w, q):
    i = np.argsort(x)
    x, w = x[i], w[i]
    cw = (np.cumsum(w) - 0.5*w)/w.sum()
    return np.interp(q, cw, x)


def outs_df(res):
    return pd.DataFrame(res.outs, columns=res.out_keys)


#%% Runs

def coverage(n=5000, seed=2):
    """ Prior predictive check: the share of prior draws with an endemic state, and each output's spread against its target """
    Z = np.random.default_rng(seed).random((n, cb.d))
    T = sc.timer()
    outs, ll = cb.evaluate(Z)
    secs = T.toc(output=True)
    sc.save(fn.coverage, sc.objdict(Z=Z, theta=cb.from_unit(Z), outs=outs, out_keys=cb.out_keys, ll=ll, secs=secs, ncpus=cb.ncpus))
    tbode4.save_versions(outdir, 'v4')
    df = pd.DataFrame(outs, columns=cb.out_keys)
    lines = [f'{n} prior draws in {secs:.0f} s on {cb.ncpus} workers ({secs*cb.ncpus/n:.2f} s per draw per worker); no endemic state in {df.prevalence.isna().mean():.1%}; '
             f'errors {int(df.error.sum())}']
    rows = []
    every = np.ones(len(df), bool)
    for k, t in cb.targets.items():
        m, lo, hi = target_interval(t)
        v = df[k].dropna().values
        rows.append(dict(target=k, target_mean=m, target_lo=lo, target_hi=hi, prior_p05=np.percentile(v, 5), prior_p50=np.percentile(v, 50),
                         prior_p95=np.percentile(v, 95), share_in_interval=np.mean((v >= lo) & (v <= hi)), share_below=np.mean(v < lo)))
        every &= (df[k] >= lo).values & (df[k] <= hi).values
    cov = pd.DataFrame(rows)
    cov.to_csv(outdir / 'coverage.csv', index=False)
    with pd.option_context('display.width', 220):
        lines.append(cov.round(4).to_string(index=False))
    lines.append(f'Prior draws inside every target interval at once: {every.sum()} of {n}')
    write_log('coverage', lines)
    return


def run_imis(part, tgts, **kwargs):
    res = cb.imis(tgts, **kwargs)
    res.targets = tgts
    res.ncpus = cb.ncpus
    sc.save(fn[part], res)
    tbode4.save_versions(outdir, 'v4')
    return res


def write_log(part, lines):
    text = '\n'.join(lines)
    print(text, flush=True)
    sc.savetext(outdir / f'{part}.log', text)
    return


#%% Summaries

def summarise(part):
    """ Posterior table (weighted quantiles per parameter against the prior; the weight on badly fitting points) and the fit to each target """
    res = sc.load(fn[part])
    w = res.weights
    df = outs_df(res)
    last = res.log[-1]
    lines = [f'{part}: {last["n"]:,} model runs, {len(res.comps)} IMIS components, {last["iteration"]} iterations, ESS {last["ess"]:.0f}, '
             f'expected unique {last["expected_unique"]:.0f} of {res.j} (stop at {(1 - np.exp(-1))*res.j:.0f}), {last["time"]/3600:.2f} h on {res.ncpus} workers; '
             f'errors {int(np.nansum(df.error))}; mixture check {res.mixture_check:.1e}']
    rows = []
    for j, k in enumerate(cb.names):
        x = res.theta[:, j]
        lo, hi, lg = cb.priors[k]
        q = weighted_quantile(x, w, [0.025, 0.25, 0.5, 0.75, 0.975])
        u = (np.log(x/lo)/np.log(hi/lo)) if lg else (x - lo)/(hi - lo) # Position in the prior's range (in the log for log-uniform priors)
        row = dict(parameter=k, prior_lo=lo, prior_hi=hi, mean=float(w @ x), q025=q[0], q25=q[1], q50=q[2], q75=q[3], q975=q[4], ci_width_share_of_prior=(q[4] - q[0])/(hi - lo),
                   weight_lowest_5pct=float(w[u < 0.05].sum()), weight_highest_5pct=float(w[u > 0.95].sum())) # About 0.05 each if the posterior were flat there
        rows.append(row)
    pars = pd.DataFrame(rows)
    bad = res.ll < np.max(res.ll) - 20 # CONVENTIONS.md 8: weight on badly fitting points
    lines.append(f'Weight on points with log-likelihood more than 20 below the best: {w[bad].sum():.4f} ({int((w[bad] > 0).sum())} points with weight); '
                 f'largest single weight {w.max():.4f}')
    pars.to_csv(outdir / f'{part}_posterior.csv', index=False)
    rows = []
    for k, t in res.targets.items():
        m, lo, hi = target_interval(t)
        v = df[k].values
        ok = np.isfinite(v)
        q = weighted_quantile(v[ok], w[ok], [0.025, 0.5, 0.975])
        rows.append(dict(target=k, target_mean=m, target_lo=lo, target_hi=hi, post_q025=q[0], post_q50=q[1], post_q975=q[2]))
    for k in cb.extra:
        v = df[k].values
        ok = np.isfinite(v)
        q = weighted_quantile(v[ok], w[ok], [0.025, 0.5, 0.975])*(1 if k == 'population_2020' else 1e5)
        rows.append(dict(target=k + ('' if k == 'population_2020' else ' (per 100k)'), post_q025=q[0], post_q50=q[1], post_q975=q[2]))
    fit = pd.DataFrame(rows)
    fit.to_csv(outdir / f'{part}_fit.csv', index=False)
    with pd.option_context('display.width', 250, 'display.max_columns', 30):
        lines += [pars.round(4).to_string(index=False), fit.round(5).to_string(index=False)]
    write_log(f'{part}_summary', lines)
    return pars, fit


def posterior_draws(part, n=200, seed=37):
    """ A weighted resample of parameter sets (with replacement), saved for the agents check, and their trajectories 1950–2040 by calendar year """
    res = sc.load(fn[part])
    rng = np.random.default_rng(seed)
    idx = rng.choice(len(res.weights), size=n, replace=True, p=res.weights)
    draws = pd.DataFrame(res.theta[idx], columns=cb.names)
    draws.insert(0, 'index', idx)
    draws.to_csv(outdir / f'{part}_draws.csv', index=False)
    cals = cb.pool().map(cb.trajectory, list(res.theta[idx]), chunksize=1)
    rows = []
    for i, cal in zip(idx, cals):
        c = cal.loc[1950:2040].reset_index()
        c.insert(0, 'index', int(i))
        rows.append(c)
    tr = pd.concat(rows, ignore_index=True)
    tr.to_csv(outdir / f'{part}_trajectories.csv', index=False)
    return tr


def plot_part(part):
    """ Marginals against the prior, the posterior predictive of each target, and trajectories against the data """
    res = sc.load(fn[part])
    w = res.weights
    fig, axes = plt.subplots(4, 6, figsize=(18, 11))
    for ax, (j, k) in zip(axes.flat, enumerate(cb.names)):
        lo, hi, lg = cb.priors[k]
        bins = np.geomspace(lo, hi, 40) if lg else np.linspace(lo, hi, 40)
        ax.hist(res.theta[:, j], bins=bins, weights=w, density=True, color='#3b6ea8', alpha=0.8)
        if not lg:
            ax.axhline(1/(hi - lo), color='0.5', lw=0.8, ls='--')
        else:
            ax.set_xscale('log')
        ax.set_title(k, fontsize=9)
        ax.set_yticks([])
    for ax in axes.flat[len(cb.names):]:
        ax.axis('off')
    fig.suptitle(f'Exp 37, {part}: posterior marginals (blue; dashed: the uniform prior)', fontsize=10)
    fig.tight_layout()
    fig.savefig(outdir / f'{part}_marginals.png', dpi=130)
    plt.close(fig)

    df = outs_df(res)
    fig, axes = plt.subplots(2, 5, figsize=(17, 6))
    for ax, (k, t) in zip(axes.flat, res.targets.items()):
        m, lo, hi = target_interval(t)
        s = scale.get(k, 1)
        v = df[k].values
        ok = np.isfinite(v)
        q = weighted_quantile(v[ok], w[ok], [0.001, 0.999])
        edges = np.linspace(min(q[0], lo), max(q[1], hi), 41)*s
        ax.hist(v[ok]*s, bins=edges, weights=w[ok], density=True, color='#3b6ea8', alpha=0.8)
        ax.set_xlim(edges[0], edges[-1])
        ax.axvspan(lo*s, hi*s, color='0.85', zorder=0)
        ax.axvline(m*s, color='0.2', lw=1)
        ax.set_title(labels[k], fontsize=9)
        ax.set_yticks([])
    fig.suptitle(f'Exp 37, {part}: posterior predictive of each target (blue) against the target mean and 95% interval (grey)', fontsize=10)
    fig.tight_layout()
    fig.savefig(outdir / f'{part}_fit.png', dpi=130)
    plt.close(fig)

    tr = pd.read_csv(outdir / f'{part}_trajectories.csv')
    panels = sc.objdict({'prev_15+': 'Prevalence 15+ (1 Jan)', 'prevalence': 'Prevalence, all ages (1 Jan)', 'incidence': 'Incidence',
                         'notifications': 'Reported notifications', 'mortality': 'TB mortality', 'alive': 'Population ÷ 1950'})
    plot_trajectories(part, tr, panels, name=f'{part}_trajectories')
    zoom = sc.objdict({k: panels[k] for k in ['prev_15+', 'incidence', 'notifications', 'mortality']})
    plot_trajectories(part, tr, zoom, name=f'{part}_trajectories_zoom', xlim=(2005, 2041))
    if (outdir / 'who_bounds.csv').exists():
        plot_trajectories(part, tr, panels, name=f'{part}_trajectories_who', who=True)
        plot_trajectories(part, tr, zoom, name=f'{part}_trajectories_who_zoom', xlim=(2005, 2041), who=True)
    return


def plot_trajectories(part, tr, panels, name, xlim=None, who=False):
    """
    Trajectories of the posterior draws against the data, with each target's 95% interval on one data point (target_bars). With who=True, the
    incidence and mortality panels show WHO's own 95% uncertainty bounds on every year's data instead (who_bounds.csv, from targets.py)
    """
    bars, inc_p_all_2020 = target_bars()
    if who:
        wb = pd.read_csv(outdir / 'who_bounds.csv', index_col='year').loc[2010:2024]
        who_series = dict(incidence=[('all', 'incidence_all', '0.5', 'none'), ('model', 'incidence_hivneg_pulm', 'k', 'k')],
                          mortality=[('all', 'mortality_all', '0.5', 'none'), ('model', 'mortality_hivneg_pulm', 'k', 'k')])
        bars = {k: v for k, v in bars.items() if k not in who_series}
    seed = dict(real='seed 1', real_seed2='seed 2')[part]
    if xlim is not None:
        tr = tr[(tr.year >= xlim[0]) & (tr.year <= xlim[1])]
    fig, axes = plt.subplots(2, (len(panels) + 1)//2, figsize=(16 if len(panels) > 4 else 13, 9.5))
    for ax, (key, title) in zip(axes.flat, panels.items()):
        g = tr.groupby('year')[key]
        lo, md, hi = g.quantile(0.025), g.median(), g.quantile(0.975)
        ax.fill_between(lo.index, lo, hi, color='#3b6ea8', alpha=0.25, lw=0, label='Posterior 95%')
        ax.plot(md.index, md, color='#1f4e8c', lw=1.5, label='Posterior median')
        dk = 'prev15' if key == 'prev_15+' else key
        if who and key in who_series:
            for j, (s, col, c, mfc) in enumerate(who_series[key]):
                y = data[key][s]
                y = y[y.index.isin(wb.index)]
                x = y.index + (-0.15 if j == 0 else 0.15) # Side by side, so the two series' bars don't overlap
                ax.errorbar(x, y.values, yerr=[y.values - wb[f'{col}_lo'][y.index].values, wb[f'{col}_hi'][y.index].values - y.values], fmt='o', color=c,
                            mfc=mfc, ms=4, capsize=2, lw=0.9, label=('Data, every form and HIV status' if s == 'all' else model_label[key]) + ': WHO estimate, 95% bounds')
            if key == 'incidence':
                ax.errorbar([2020.45], [inc_p_all_2020], yerr=[[inc_p_all_2020 - wb.incidence_all_pulm_lo[2020]], [wb.incidence_all_pulm_hi[2020] - inc_p_all_2020]],
                            fmt='o', color='#7b3294', ms=5, capsize=2, lw=0.9, label='Data: pulmonary-scaled, HIV included (Prev_to_Inc), 2020: WHO 95% bounds')
        elif dk in data:
            if 'all' in data[dk]:
                ax.plot(data[dk].all.index, data[dk].all.values, 'o', mfc='none', color='0.5', ms=4, label='Data, every form and HIV status')
            ax.plot(data[dk].model.index, data[dk].model.values, 'o', color='k', ms=4, label=model_label[dk])
        if key == 'incidence' and not who:
            ax.plot([2020], [inc_p_all_2020], 'o', color='#7b3294', ms=5, label='Data: pulmonary-scaled, HIV included (Prev_to_Inc), 2020')
        for x, y, blo, bhi, lab, mk in bars.get(key, []):
            ax.errorbar([x], [y], yerr=[[y - blo], [bhi - y]], fmt=mk, color='#c0392b', mfc='none', ms=7, mew=1.3, capsize=4, lw=1.3, label=lab)
        ax.set_title(title + ('' if key == 'alive' else ' per 100,000'), fontsize=10)
        ax.set_xlabel('Year')
        ax.set_ylim(bottom=0)
        if xlim is not None:
            ax.set_xlim(*xlim)
        if key != 'alive': # Below the axes, so it covers no data
            ax.legend(fontsize=7, frameon=False, loc='upper left', bbox_to_anchor=(0, -0.13), ncol=1)
    for ax in axes.flat[len(panels):]:
        ax.axis('off')
    fig.suptitle(f'Exp 37, {part} ({seed}): trajectories of 200 posterior draws by calendar year{"" if xlim is None else f", {xlim[0]}–{xlim[1]}"}\n'
                 + ('Incidence and mortality: WHO\'s 95% uncertainty bounds on every year (HIV-negative incidence: all-forms bounds minus HIV-positive incidence).\n'
                    'Red, other panels: the targets\' 95% intervals' if who else
                    'Red: each target\'s 95% interval (the likelihood\'s) on one data point; for a ratio, the interval it implies with its other term at the data value'), fontsize=10)
    fig.tight_layout()
    fig.savefig(outdir / f'{name}.png', dpi=130)
    plt.close(fig)
    return


def compare():
    """ Seed 1 against seed 2 on parameter marginals and predictions, and both against exp 32's two seeds """
    runs = sc.objdict(real=sc.load(fn.real), real_seed2=sc.load(fn.real_seed2))
    ext = sc.objdict()
    for k, f in [('exp36', exp36 / 'real.obj'), ('exp36_seed2', exp36 / 'real_seed2.obj'), ('exp32', exp32 / 'real.obj'), ('exp32_seed2', exp32 / 'real_seed2.obj')]:
        if f.exists():
            ext[k] = sc.load(f)
    allr = sc.mergedicts(runs, ext)
    rows = []
    for j, k in enumerate(cb.names):
        row = dict(parameter=k)
        for name, r in allr.items():
            q = weighted_quantile(r.theta[:, j], r.weights, [0.025, 0.25, 0.5, 0.75, 0.975])
            row.update({f'{name}_q025': q[0], f'{name}_q25': q[1], f'{name}_q50': q[2], f'{name}_q75': q[3], f'{name}_q975': q[4]})
        a, b = 'real', 'real_seed2'
        row['seeds_agree'] = bool(row[f'{b}_q25'] <= row[f'{a}_q50'] <= row[f'{b}_q75'] and row[f'{a}_q25'] <= row[f'{b}_q50'] <= row[f'{a}_q75'])
        rows.append(row)
    pars = pd.DataFrame(rows)
    pars.to_csv(outdir / 'seeds_parameters.csv', index=False)
    rows = []
    for k, t in cb.targets.items():
        row = dict(target=k)
        for name, r in allr.items():
            v = outs_df(r)[k].values
            ok = np.isfinite(v)
            q = weighted_quantile(v[ok], r.weights[ok], [0.025, 0.5, 0.975])
            row.update({f'{name}_q025': q[0], f'{name}_q50': q[1], f'{name}_q975': q[2]})
        rows.append(row)
    preds = pd.DataFrame(rows)
    preds.to_csv(outdir / 'seeds_targets.csv', index=False)
    corr = {}
    for name, r in allr.items():
        jk, ja = cb.names.index('k_latent'), cb.names.index('inf_asy')
        x, y, w = r.theta[:, jk], np.log(r.theta[:, ja]), r.weights
        mx, my = w @ x, w @ y
        corr[name] = float(w @ ((x - mx)*(y - my))/np.sqrt((w @ (x - mx)**2)*(w @ (y - my)**2)))
    lines = ['Seeds compared on parameter marginals (agree: each median inside the other\'s 25–75%):',
             f'{pars.seeds_agree.sum()} of {len(pars)} agree; disagree: {", ".join(pars.parameter[~pars.seeds_agree])}',
             'Weighted correlation of k_latent with log(inf_asy): ' + ', '.join(f'{k} {v:.2f}' for k, v in corr.items())]
    show = ['parameter'] + [f'{n}_{s}' for n in allr for s in ['q025', 'q50', 'q975']] + ['seeds_agree']
    with pd.option_context('display.width', 300, 'display.max_columns', 40):
        lines += [pars[show].round(4).to_string(index=False), preds.round(5).to_string(index=False)]
    write_log('compare', lines)

    fig, axes = plt.subplots(4, 6, figsize=(18, 11))
    for ax, (j, k) in zip(axes.flat, enumerate(cb.names)):
        lo, hi, lg = cb.priors[k]
        bins = np.geomspace(lo, hi, 40) if lg else np.linspace(lo, hi, 40)
        for name, r in allr.items():
            ax.hist(np.clip(r.theta[:, j], lo, hi), bins=bins, weights=r.weights, density=True, histtype='step', lw=1.3, color=colors[name],
                    ls='-' if name.startswith('real') else '--', label=name)
        if lg:
            ax.set_xscale('log')
        ax.set_title(k, fontsize=9)
        ax.set_yticks([])
    for ax in axes.flat[len(cb.names):]:
        ax.axis('off')
    axes.flat[0].legend(fontsize=7, frameon=False)
    fig.suptitle('Exp 37 posterior marginals, seed 1 (blue) and seed 2 (orange), against exp 36\'s seeds (dark grey, dashed) and exp 32\'s (light grey, dashed)', fontsize=10)
    fig.tight_layout()
    fig.savefig(outdir / 'compare_marginals.png', dpi=130)
    plt.close(fig)
    return


def summary():
    for part in ['real', 'real_seed2']:
        if fn[part].exists():
            summarise(part)
            if not (outdir / f'{part}_trajectories.csv').exists():
                posterior_draws(part)
            plot_part(part)
    if fn.real.exists() and fn.real_seed2.exists():
        compare()
    return


if __name__ == '__main__':
    which = sys.argv[1] if len(sys.argv) > 1 else 'coverage'
    parts = ['coverage', 'real', 'real_seed2', 'summary'] if which == 'all' else [which]
    for part in parts:
        T = sc.timer()
        print(f'=== {part} ({cb.ncpus} workers) ===', flush=True)
        if part == 'coverage':
            coverage()
        elif part == 'real':
            run_imis('real', cb.targets)
        elif part == 'real_seed2':
            run_imis('real_seed2', cb.targets, seed=2)
        elif part == 'summary':
            summary()
        elif part == 'plots': # Redraw the figures from saved results
            for p in ['real', 'real_seed2']:
                plot_part(p)
        print(f'=== {part} done in {T.toc(output=True)/60:.1f} min ===', flush=True)
    if cb.cb32._pool is not None: # Closed here, not at interpreter exit, where its teardown raises once modules are gone
        cb.cb32._pool.close()
        cb.cb32._pool.join()
