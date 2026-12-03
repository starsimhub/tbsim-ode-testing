# Modelling decision: India's 2017 switch from thrice-weekly to daily TB treatment

*Decision note, 1 December 2026. Supporting extraction table: [intermittent_vs_daily_extraction.csv]({{artifact:73c64883-9d21-4f1a-bd3c-d7ab0965a078}}).*

## Question

India's public programme moved first-line treatment from a thrice-weekly regimen (2H₃R₃Z₃E₃/4H₃R₃, directly observed) to a daily fixed-dose regimen (2HRZE/4HRE), nationwide from 30 October 2017. Should the model represent this as a historical change in treatment outcomes?

## Decision

**No. The switch is not modelled.** Treatment parameters are constant over time and represent the daily regimen.

Changes in end-of-treatment outcomes over time are represented only through the model's existing time-varying loss to follow-up.

Where a relapse or treatment-outcome value comes from thrice-weekly-era data, it is scaled toward the daily regimen. The scaling factor for relapse is uncertain between 1.0 and 1.9 and is carried as a prior range, not as a time-varying switch.

## Rationale

- **Only relapse changes.** Trials show about a two-fold higher relapse risk with thrice-weekly dosing. They show no difference in failure or death for HIV-negative patients.
- **The effect on incidence is small.** A relapse ratio of 1.88 lowers relapse by at most 47% among patients on the old regimen. The first-order effect on incidence is (relapse share of incidence) × (share treated on the old public regimen) × 0.47. With illustrative shares of 5–15% and 50–70%, that is 1–5%.
- **Real-world benefit is uncertain.** The one direct Indian comparison is compatible with both no change and the full trial effect. The switch also loosened supervision, which may offset part of the gain.
- **It is not identifiable.** Over 2017–2020 the change coincides with expanding private-sector notification and then COVID-19 disruption.
- **The model is forward-looking.** Getting the daily-regimen level right matters more than reproducing the transition. The accepted cost is that modelled relapse before 2017 is somewhat too low.

## Strongest evidence

### Efficacy (trials)

| Source | Design | Thrice-weekly | Daily | Estimate |
|---|---|---|---|---|
| Johnston 2017, HIV arms excluded | 56 RCTs, arms pooled as cohorts | Relapse 99/1,953 (5.5%) | 230/6,959 (2.4%) | aIRR 1.88 (1.03–3.43) |
| Johnston 2017, HIV arms excluded | as above | Failure 9/2,109 (0.2%) | 104/7,607 (0.2%) | aIRR 2.28 (0.45–11.67) |
| Hong Kong 1981 | Head-to-head RCT, 6HRZE | Recurrence 5/186 | 1/192 | RR 4.0 (0.66–24.1) |
| Jawahar 2013 | India's exact regimen, HIV-negative, no daily arm | Recurrence 8/132 (6%); unfavourable at end of treatment 2/137 | – | – |

- **Johnston 2017** is the central estimate. The comparison is across trials, not randomised: 15 of the 19 thrice-weekly arms are Hong Kong or Hong Kong/Madras trials. Percentages are pooled random-effects proportions.
- **Hong Kong 1981** is the only head-to-head trial in HIV-negative patients. It implies relapse-free cure of about 99.5% (daily) and 96.8% (thrice-weekly) at 12 months, with wide uncertainty.
- **Death** was not analysed in the pooled reviews. No trial shows a difference.

### Effectiveness (programme, India)

- **Pooled Pune/Chennai cohorts (2024).** Recurrence was 8.4 per 100 person-years on thrice-weekly treatment (82/976) and 8.2 on daily treatment (11/181). The rate ratio is 1.02 (0.55–1.92), derived here. The interval includes the trial estimate.
- **Velayutham 2018 (pre-switch baseline).** Under the thrice-weekly regimen, failure was 126/1,565 (8%) and recurrence within 12 months was 158/1,210 (13%). Both are well above trial values for the same regimen.
- **Karnataka HIV-TB pilot (2019).** Daily self-administered treatment had more unsuccessful outcomes than thrice-weekly DOT (30.5% vs 23.4%). This shows the supervision change can work against the dosing change.

## Check against WHO programme data

WHO-reported outcomes for India (cohort years 2005–2023) show no clear signal of the switch, and support relying on the model's existing time-varying loss to follow-up. See [who_india_treatment_outcomes.png]({{artifact:a2e3f42f-746f-4762-b6f2-1eede2227b3d}}) and [who_india_treatment_outcomes_2000_2023.csv]({{artifact:5f2129e6-0fae-46e0-8ae4-80759bba93b8}}).

- **Loss to follow-up drives the trend.** Among evaluated patients, success rose from 87.4% (2005) to 93.9% (2023), a gain of 6.5 points. Loss to follow-up fell by 5.7 points (7.3% to 1.6%). Failure fell by 0.9 points (1.4% to 0.5%). Deaths were flat (3.6–4.9%).
- **No step at the switch.** Success among evaluated patients was 88–89% in 2012–2016 and about 91% in 2017–2020. The improvement is already present in the 2017 cohort, most of which started treatment before the nationwide change.
- **The published success rate is misleading for 2014–2019.** It fell from 88% (2013) to 69% (2016) because the share of the cohort not evaluated rose from 1% to 22%. Loss to follow-up should be fitted among evaluated patients, not to the published rate.
- **Relapse is not captured.** These are end-of-treatment outcomes, so they cannot test the effect seen in trials.

Values before 2012 are for new cases only; from 2012 they include relapse cases.

## When to reconsider

### 1. The model is used for rifampicin-resistant TB (main flag)

Acquired resistance is where the two schedules differ most in relative terms.

- **Pooled trials.** Johnston 2017 reports acquired resistance in 16/1,778 thrice-weekly and 11/4,700 daily patients; aIRR 10.0 (2.1–46.7). Menzies 2009 reports 2.4 (1.05–5.5). The outcome is resistance to any drug received, counted per patient treated. It is not specific to rifampicin.
- **Rifampicin-specific evidence is mostly from HIV-positive patients.** In Gopalan 2018, all 4 cases of acquired rifampicin resistance were in the thrice-weekly arm. Narendran 2014 (abstract only) reports a relative risk of 21.1 (2.6–184) for HIV-positive patients without ART versus HIV-negative patients on the same thrice-weekly regimen.
- **Baseline isoniazid resistance concentrates the risk.** In Gopalan 2018, 3 of 11 thrice-weekly patients with isoniazid resistance acquired rifampicin resistance, versus 0 of 16 given a daily intensive phase. In Jawahar 2013 (HIV-negative), the one case arose in a patient with baseline isoniazid resistance.
- **Absolute risk is low** in HIV-negative, drug-susceptible patients. Hong Kong 1981 saw no acquired resistance in either arm.

Why this could matter: a constant acquisition rate cannot be right for both eras. If it is fitted to pre-2018 resistance data, forward projections overstate acquired resistance. If it is set from daily-regimen evidence, calibration may compensate by inflating transmitted resistance.

Reconsider if any of these hold:
- The model reports rifampicin-resistant TB outcomes or evaluates interventions for it.
- Acquired resistance is a material share of modelled rifampicin-resistant incidence.
- Calibration uses pre-2018 resistance data, especially resistance among previously treated patients.

If triggered, the minimal change is a pre-2018 multiplier on the acquisition rate for publicly treated patients, ideally applied to those with baseline isoniazid resistance.

### 2. Interventions that act on relapse

Post-treatment follow-up, adherence support and regimen changes depend directly on baseline relapse. The level still matters more than the switch, but the 1.0–1.9 scaling range should be propagated.

### 3. Retreatment trends used as a calibration target

If the model is fitted to the trend in previously treated notifications across 2015–2020, an unmodelled step change in relapse could be absorbed by another parameter.

## Limitations

- The trial estimate rests on cross-trial pooling.
- The programmatic rate ratio and the Hong Kong efficacy figures are derived here, not published.
- The incidence bound uses illustrative shares, not model outputs.
- Narendran 2014 was read as an abstract only.

## Sources

- Johnston JC et al. Clin Infect Dis 2017;64:1211. doi:10.1093/cid/cix121 (with Appendix B)
- Menzies D et al. PLoS Med 2009;6:e1000146. doi:10.1371/journal.pmed.1000146
- Hong Kong Chest Service/BMRC 1981, as extracted in Mwandumba & Squire, Cochrane Database Syst Rev. doi:10.1002/14651858.CD000970
- Jawahar MS et al. PLoS One 2013. doi:10.1371/journal.pone.0067030
- Gopalan N et al. JAMA Intern Med 2018. doi:10.1001/jamainternmed.2018.0141
- Narendran G et al. Clin Infect Dis 2014. doi:10.1093/cid/ciu674
- Velayutham B et al. PLoS One 2018. doi:10.1371/journal.pone.0200150
- Pooled Indian cohorts (C-TRIUMPh, EDOTS, TB-DM). Front Tuberc 2024. doi:10.3389/ftubr.2024.1433975
- Karnataka HIV-TB pilot. Glob Health Action 2019. doi:10.1080/16549716.2019.1568826
- Ministry of Health and Family Welfare, press release on the daily regimen, 17 November 2017
- WHO Global TB Programme, treatment outcomes and notifications data files, downloaded 1 December 2026
