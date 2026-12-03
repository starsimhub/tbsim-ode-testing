"""
Experiment 36: the calibration targets for pulmonary, HIV-negative TB, from WHO's files for India (README.md, "Target definitions").
Writes targets.csv (the new target means, with exp 32's) and data.csv (the yearly series shown in trajectory plots, both forms), which
calib.py and run.py read, so zebra doesn't need WHO's files. Run from the repo root:

    v4/.venv/bin/python -I experiments/36_pulmonary_hivneg_targets/targets.py
"""
import numpy as np
import pandas as pd
import sciris as sc

outdir = sc.thispath(__file__)
datadir = outdir.parents[2] / 'data' # ../data, next to the repo
files = sc.objdict(burden=datadir / 'TB_burden_countries_2026-03-26.csv', notifications=datadir / 'TB_notifications_2026-03-26.csv')
prev15 = 310.296 # The survey's 15+ prevalence, 2020 (per 100,000), unchanged
p_years = [2021, 2022, 2023, 2024] # The pulmonary share p: mean over these years (user, 2026-12-01)
pulmonary = ['new_labconf', 'new_clindx', 'ret_rel_labconf', 'ret_rel_clindx'] # New and relapse pulmonary cases, confirmed or clinically diagnosed
clinical = ['new_clindx', 'ret_rel_clindx']


def series():
    """ India by year: WHO's estimates and notifications per 100,000 (from counts and WHO's population), and the pulmonary share of notifications """
    b = pd.read_csv(files.burden)
    b = b[b.iso3 == 'IND'].set_index('year')
    n = pd.read_csv(files.notifications, low_memory=False)
    n = n[n.iso3 == 'IND'].set_index('year')
    pop = b.e_pop_num/1e5
    df = pd.DataFrame(dict(
        incidence_all      = b.e_inc_num/pop,
        incidence_hivneg   = (b.e_inc_num - b.e_inc_tbhiv_num)/pop,
        mortality_all      = b.e_mort_num/pop,
        mortality_hivneg   = b.e_mort_exc_tbhiv_num/pop,
        notifications_all  = n.c_newinc/pop,
        notifications_pulm = n[pulmonary].sum(axis=1, min_count=len(pulmonary))/pop,
    ))
    df['pulmonary_share'] = df.notifications_pulm/df.notifications_all
    df['clinical_share_of_pulm'] = n[clinical].sum(axis=1, min_count=2)/n[pulmonary].sum(axis=1, min_count=len(pulmonary))
    return df.loc[2000:2024]


def make_targets(df):
    """ The new target means (README), with exp 32's for reference """
    p = float(df.pulmonary_share.loc[p_years].mean())
    new = sc.objdict(
        prev_to_notif = prev15/df.notifications_pulm[2020],
        prev_to_inc   = prev15/(p*df.incidence_all[2020]),
        mort_to_inc   = df.mortality_hivneg[2024]/df.incidence_hivneg[2024], # × p in both, which cancels
        inc_ratio     = df.incidence_hivneg[2024]/df.incidence_hivneg[2015],
        mort_ratio    = df.mortality_hivneg[2024]/df.mortality_hivneg[2015],
    )
    old = dict(prev_to_notif=310.296/116.666, prev_to_inc=310.296/197.482, mort_to_inc=21.073/187.31, inc_ratio=187.31/237.197, mort_ratio=21.073/32.03)
    t = pd.DataFrame(dict(new=pd.Series(new), exp32=pd.Series(old)))
    t.index.name = 'target'
    return t, p


if __name__ == '__main__':
    df = series()
    t, p = make_targets(df)
    t.to_csv(outdir / 'targets.csv')
    df['pulmonary_scaled_incidence_hivneg'] = p*df.incidence_hivneg
    df['pulmonary_scaled_mortality_hivneg'] = p*df.mortality_hivneg
    df.to_csv(outdir / 'data.csv')
    s = df.pulmonary_share.dropna()
    lines = [f'Pulmonary share of notifications p = {p:.4f} (mean of {p_years[0]}–{p_years[-1]}; SD {df.pulmonary_share.loc[p_years].std():.4f}); '
             f'by year: ' + ', '.join(f'{y} {v:.3f}' for y, v in s.items()),
             f'Clinically diagnosed share of pulmonary notifications, 2020: {df.clinical_share_of_pulm[2020]:.3f}',
             'Targets (new against exp 32\'s):', t.round(4).to_string()]
    text = '\n'.join(lines)
    print(text)
    sc.savetext(outdir / 'targets.log', text)
