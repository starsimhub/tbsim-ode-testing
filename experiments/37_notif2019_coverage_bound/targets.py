"""
Experiment 37: exp 36's target means (pulmonary, HIV-negative TB), with Prev_to_Notif's notifications from 2019 instead of 2020 (README.md).
Uses exp 36's targets.py on WHO's files. Writes targets.csv (the target means here, with exp 36's) and data.csv (exp 36's yearly series),
which calib.py and run.py read. Run from the repo root:

    v4/.venv/bin/python -I experiments/37_notif2019_coverage_bound/targets.py
"""
import importlib.util
import pandas as pd
import sciris as sc

outdir = sc.thispath(__file__)
notif_year = 2019 # User, 2026-12-02
_spec = importlib.util.spec_from_file_location('targets36', outdir.parent / '36_pulmonary_hivneg_targets' / 'targets.py')
t36 = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(t36)


if __name__ == '__main__':
    df = t36.series()
    t, p = t36.make_targets(df)
    t = t.rename(columns=dict(new='exp36'))[['exp36']]
    t['new'] = t.exp36
    t.loc['prev_to_notif', 'new'] = t36.prev15/df.notifications_pulm[notif_year]
    t = t[['new', 'exp36']]
    t.to_csv(outdir / 'targets.csv')
    df['pulmonary_scaled_incidence_hivneg'] = p*df.incidence_hivneg
    df['pulmonary_scaled_mortality_hivneg'] = p*df.mortality_hivneg
    df.to_csv(outdir / 'data.csv')
    # WHO's 95% uncertainty bounds, per 100,000, for the trajectory plots (run.py, who=True). WHO gives none for HIV-negative incidence: take its
    # all-forms bounds minus its HIV-positive point estimate (1–6% of incidence in 2010–2024). Pulmonary-scaled series × p, as the targets
    b = pd.read_csv(t36.files.burden)
    b = b[b.iso3 == 'IND'].set_index('year').loc[2000:2024]
    pop = b.e_pop_num/1e5
    who = pd.DataFrame({f'{k}_{e}': v for e in ['lo', 'hi'] for k, v in dict(
        incidence_all=b[f'e_inc_num_{e}']/pop,
        incidence_hivneg_pulm=p*(b[f'e_inc_num_{e}'] - b.e_inc_tbhiv_num)/pop,
        incidence_all_pulm=p*b[f'e_inc_num_{e}']/pop, # Prev_to_Inc's incidence: pulmonary-scaled, HIV-positive TB kept
        mortality_all=b[f'e_mort_num_{e}']/pop,
        mortality_hivneg_pulm=p*b[f'e_mort_exc_tbhiv_num_{e}']/pop).items()})
    who.to_csv(outdir / 'who_bounds.csv')
    lines = [f'Pulmonary notifications (new and relapse) per 100,000, 2017–2022: ' + ', '.join(f'{y} {df.notifications_pulm[y]:.1f}' for y in range(2017, 2023)),
             f'Prev_to_Notif = {t36.prev15} ÷ {df.notifications_pulm[notif_year]:.2f} ({notif_year}) = {t.loc["prev_to_notif", "new"]:.4f} years',
             'Targets (here against exp 36\'s):', t.round(4).to_string()]
    text = '\n'.join(lines)
    print(text)
    sc.savetext(outdir / 'targets.log', text)
