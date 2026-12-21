"""
Exp 54: derives Mort_to_Prev from WHO's files and writes `targets.csv`, which `exp54.py` reads.

WHO's files sit in ../data, next to the repo, so they do not travel to Coiled or zebra; the derived values do, as in exps 36 and 37. Run from
the repo root whenever WHO's files change:

    v4/.venv/bin/python -I experiments/54_mortality_target_and_shape/targets.py
"""
import numpy as np
import pandas as pd
import sciris as sc

outdir = sc.thispath(__file__)
datadir = outdir.parents[2] / 'data' # ../../data, next to the repo
prev15 = 310.296       # The survey's 15+ prevalence, 2020, per 100,000 (CONVENTIONS.md 11)
survey_n = 77          # Its cases, which set the survey's sampling error
survey_years = [2019, 2020, 2021] # The survey's field period, which the adopted target averages mortality over
p_years = [2021, 2022, 2023, 2024] # The pulmonary share p: mean over these years (exp 36)
pulmonary = ['new_labconf', 'new_clindx', 'ret_rel_labconf', 'ret_rel_clindx']
windows = {'2019-2021': survey_years, '2019': [2019], '2020': [2020], '2024': [2024]} # The adopted window first, then the README's alternatives


def india():
    """ WHO's burden and notification files for India, indexed by year, with the population per 100,000 """
    b = pd.read_csv(datadir / 'TB_burden_countries_2026-03-26.csv')
    b = b[b.iso3 == 'IND'].set_index('year')
    n = pd.read_csv(datadir / 'TB_notifications_2026-03-26.csv', low_memory=False)
    n = n[n.iso3 == 'IND'].set_index('year')
    return b, n, b.e_pop_num/1e5


def p_pulm(n=None, pop=None):
    """ p, the pulmonary share of new and relapse notifications, as exp 36 defines it (0.750) """
    if n is None:
        _, n, pop = india()
    return float(((n[pulmonary].sum(axis=1, min_count=len(pulmonary))/pop)/(n.c_newinc/pop)).loc[p_years].mean())


def derive():
    """
    Mort_to_Prev for each window: WHO's HIV-negative TB deaths, pulmonary-scaled and averaged over the window, per prevalent case aged 15+ per
    year. sigma covers both terms of the ratio - WHO's own bounds and the survey's sampling error - since p does not cancel here (README)
    """
    b, n, pop = india()
    p = p_pulm(n, pop)
    s_survey = 1/np.sqrt(survey_n)
    cols = ['e_mort_exc_tbhiv_num', 'e_mort_exc_tbhiv_num_lo', 'e_mort_exc_tbhiv_num_hi']
    rows = []
    for lab, years in windows.items():
        m, lo, hi = (float(p*(b[c]/pop).loc[years].mean()) for c in cols)
        s_who = float(np.log(hi/lo)/(2*1.96))
        rows.append(dict(window=lab, years=' '.join(str(y) for y in years), mortality=m, mortality_lo=lo, mortality_hi=hi,
                         central=m/prev15, sigma=round(float(np.hypot(s_who, s_survey)), 4), sigma_who=s_who, sigma_survey=s_survey, p=p))
    df = pd.DataFrame(rows).set_index('window')
    # The 2020 dip, which is why the adopted window is the survey's field period and not a single year (README)
    mh, ih = b.e_mort_exc_tbhiv_num/pop, (b.e_inc_num - b.e_inc_tbhiv_num)/pop
    line = lambda s: float(s[2020]/((s[2019] + s[2021])/2) - 1)
    df.attrs = dict(dip_mortality=line(mh), dip_incidence=line(ih),
                    dip_mortality_mean=float(mh.loc[2019:2021].mean()/((mh[2019] + mh[2021])/2) - 1))
    return df


if __name__ == '__main__':
    df = derive()
    df.to_csv(outdir / 'targets.csv')
    lines = [f'p = {df.p.iloc[0]:.4f}; the survey: {prev15} per 100,000 aged 15+ from {survey_n} cases (sigma {df.sigma_survey.iloc[0]:.4f})',
             'Mort_to_Prev by window (the first is adopted):', df.drop(columns=['p', 'sigma_survey']).round(5).to_string(),
             f'2020 against a straight line through 2019 and 2021: mortality {100*df.attrs["dip_mortality"]:+.1f}%, '
             f'incidence {100*df.attrs["dip_incidence"]:+.1f}%, the three-year mean of mortality {100*df.attrs["dip_mortality_mean"]:+.1f}%']
    text = '\n'.join(lines)
    print(text)
    sc.savetext(outdir / 'targets.log', text)
