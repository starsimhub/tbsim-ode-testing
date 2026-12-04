# Relapse and hidden treatment failure after TB treatment in India: evidence summary for model priors and calibration

*December 2026. Scope: HIV-negative adults, drug-susceptible pulmonary TB, patients recorded as treatment successes under programme conditions. Per-study counts and definitions are in [recurrence_timing_extraction.csv]({{artifact:6e031b4f-56e7-4faa-8f04-3490bdcf7f50}}); WHO-recorded failure by year is in [india_who_recorded_failure_adjustment.csv]({{artifact:24bc8c78-d0a6-4f72-9854-f53af776331b}}).*

## Structure, priors and calibration target

Hidden failures are modelled explicitly, separate from relapse. The hidden-failure share is an adjustment for fitting to WHO outcome data: true cures = reported successes × (1 − hidden share). True failure arises in the model from regimen efficacy, adherence and competing risks. The best relapse cohorts required a negative culture at the end of treatment, so they exclude hidden failures by design.

| Parameter | Definition | Prior range (uniform) |
|---|---|---|
| Hidden failure | Share of WHO-reported treatment successes who are still culture-positive when treatment ends; these return directly to untreated disease | 0–10% |
| Relapse timing | Half-life of time from end of treatment to relapse, among those who relapse | 2.5–4.5 months |

All priors are uniform over the stated range.

| Calibration target | Definition | Likelihood |
|---|---|---|
| Relapse by 12 months | Share of true (culture-negative) cures who relapse within 12 months of ending treatment, excluding reinfection and hidden failures | Beta(6, 78): mode 6.1%, median 6.8%, interquartile range 5.1–8.8%, central 95% interval 2.7–13.5% |

The ranges and the target are judgement-based and informed by the sources below; they are not pooled estimates.

## 1. Share of reported successes that are hidden failures

No Indian study measures this share directly. Each source measures total bacteriologically defined failure among patients reaching the end of treatment. For the two programme cohorts, I subtract the failure a programme would have recorded: hidden share = (total failure − recorded failure) / (1 − recorded failure).

| Source | Setting | Total failure at end of treatment | Recorded failure subtracted | Implied share of reported successes | How total differs from recorded failure |
|---|---|---|---|---|---|
| Karnataka 2024 (Cureus 2026) | Programme, six districts, daily regimen; one liquid culture | 40/511 = 7.8% (5.6–10.5) | 0.5% (state programme) to 1.15% (WHO 2023, bacteriologically confirmed pulmonary) | 6.7–7.3% (4.5–10.1 across the confidence interval) | Total: one liquid culture at the end of treatment in patients completing treatment. Recorded: end-of-treatment smear only. Smear results for the same patients are not reported. |
| Velayutham 2018 | Programme, six states, thrice-weekly; smear and/or culture | 126/1,333 = 9.5% of those with an end-of-treatment result | 2.1% (WHO 2011, new smear-positive) to 4% (programme benchmark) | 5.7–7.5% | Total: programme smear plus a study culture, either positive. Recorded: smear only. The smear versus culture-only split is not reported. |
| RePORT India multicentric 2024 | Research cohorts, five sites; includes clinical failure | 95/1,786 = 5.3% (4.3–6.5) | Not applicable | At most 5.3% | Total: culture at month 5 or later, plus failures judged on clinical grounds. Research cohort, so no programme record to compare. |
| Velayutham 2020, control arm | Supervised trial, thrice-weekly | 10/208 = 4.8% (2.3–8.7); 2.1% if drug-susceptible | Not applicable | At most 4.8% | Total: three cultures in the last month of treatment, with repeat positives required. Trial, so no programme record to compare. |
| Johnston 2017 | Trials, standard daily regimen | 57/3,398 = 1.4% (0.8–2.0) | Not applicable | At most 1.4% | Total: smear or culture positive at 5 months or later, confirmed bacteriologically. Trials, so no programme record to compare. |
| C-TRIUMPh/TB-DM (Kendall 2026 supplement) | Research cohorts, mostly thrice-weekly | 9/861 = 1.0% (0.5–2.0) | Not applicable | At most 1.0% | Total: any positive culture at month 5 or later among patients sampled. Research cohort, so no programme record to compare. |

- **Programme studies imply 6–7%.** Both have weaknesses. Karnataka used a single culture and does not report how many eligible patients gave a specimen. Velayutham 2018 did not report smear-detected failure, so the subtraction uses external figures.
- **Research and trial cohorts cap the share at 1–5%,** but under better adherence than routine care.
- **Cohorts of programme successes constrain the sum.** With no end-of-treatment culture, they observe hidden failure and relapse together: 8.3% diagnosed by 12 months (TB Aftermath, daily regimen) and 11.3% (Thomas 2005, thrice-weekly). Allowing for relapse leaves roughly 3–6%. The constraint is soft, because hidden failures that stay undiagnosed are not counted.
- **Recorded failure for context.** WHO reports 0.49% failure in India's 2023 cohort. At a hidden share of 4%, programmes record about 15% of true failures among pulmonary cases.
- **Bacteriologically confirmed patients: about 4% (roughly 1–9%).** This central estimate is a judgement: the programme studies sit at the upper end, and the research cohorts and the sum constraint pull it down.
- **Clinically diagnosed patients** were 38% of pulmonary notifications in 2023 (WHO), and no source measures their status at the end of treatment. Two effects offset. Programmes record almost no failures for them, so all their true failures are hidden. Their disease is paucibacillary, so they should fail less often. Assuming their true failure is 0.3–1.0 times that of confirmed patients (an assumption, not a sourced estimate), their hidden share averages about 3%. This treats all modelled clinical diagnoses as true TB, because false positives are handled when fitting to notifications.
- **All pulmonary TB: about 3.7% (roughly 1–8%),** weighting the two groups 62% and 38%. The prior range of 0–10% is deliberately wider than this, so that the prior does not over-constrain the model.
- **Time.** Programme estimates from the thrice-weekly and daily eras are similar, so a constant share over time is reasonable.

## 2. Amount of relapse by 12 months, after true cure

| Source | Setting | Recurrence by 12 months |
|---|---|---|
| Velayutham 2018 | Programme, six states, thrice-weekly; any single positive result counted | 158/1,210 = 13.1% (11.2–15.1) |
| RePORT India pooled (Krishnan 2024) | Research cohorts, 84% thrice-weekly | 95/1,164 = 8.2% (6.7–9.9) |
| Jawahar 2013, control arm | Supervised trial, thrice-weekly | 8/155 = 5.2% (2.3–9.9) |
| Velayutham 2020, control arm | Supervised trial, thrice-weekly; strict two-culture definition | 8/198 = 4.0% (1.8–7.8) |
| RePORT India multicentric 2024 | Research cohorts, five sites; bacteriological or clinical recurrence; median 12 months of follow-up, up to 2 years | 50/1,691 = 3.0% (2.2–3.9) |
| Johnston 2017, HIV-excluded arms | Trials; genotyped reinfections excluded | Daily 2.4% (1.7–3.1); thrice-weekly 5.5% (2.7–8.3) |

- **Regimen.** Nearly all Indian cohorts used thrice-weekly dosing. In trials it had 1.9 times the relapse rate of daily dosing (1.03–3.43). Indian programme-era comparisons show no difference, so the upper bound stays wide.
- **Setting and definition.** Supervised trials give 4–5%; programme and research cohorts give 3–13%. The highest estimate counted single positive cultures. The two RePORT analyses (3.0% and 8.2%) cover different site mixes and are not reconciled.
- **Reinfection** is a small share in the first year: 56 of 60 typed recurrences were the same strain (Velayutham 2018).
- **Adherence.** Relapse was 8.5% in regular and 19.8% in irregular patients (Thomas 2005).
- **Consistency check.** Hidden failure (about 4% in confirmed patients) plus relapse (5%) gives about 9%. Cohorts that include both found 8.3% diagnosed by 12 months (TB Aftermath, pulmonary, daily regimen; 58/700) and 11.3% (Thomas 2005; 57/503).

## 3. Relapse after 12 months and the eventual total

The calibration target is at 12 months. Evidence on later relapse shows how much relapse the model should add after that.

| Source | Follow-up | Relapses after month 12, relative to the first 12 months |
|---|---|---|
| Thomas 2005 | 18 months | 5 vs 57 (+9%) |
| Nunn 2010 | Trial follow-up | 49 vs 525 (+9%) |
| Velayutham 2020, control arm | 24 months | 1 vs 8 (+13%) |
| TB Aftermath | 18 months, diagnosis-based | 85 vs 75 by 12 months (+13%) |
| Johnson and Thiel 2012 | Trial follow-up | 3 vs 13 (+23%) |
| Jawahar 2013, control arm | 24 months | 2 vs 8 (+25%) |
| Marx 2014, Cape Town | Up to 13 years, passive, genotyped | 29 vs 35 (+83%) |

- Active follow-up to 18–24 months gives +9% to +25%.
- Marx is the only source beyond 2 years and the only genotyped one. It overstates the tail for this purpose: detection was passive, and the setting had high HIV prevalence.
- **Multiplier from 12-month to eventual relapse:** about 1.2 (range 1.1–1.5).

### How the 12-month relapse target is derived

1. **Observed 12-month relapse after true cure (section 2):** 3.0–13.1% in Indian cohorts and trial arms, mostly under thrice-weekly dosing, and 2.4% in trials of daily dosing.
2. **Evidence range for 12-month relapse, 2.5–10%, centred near 5%.** The lower bound is the trial figure for daily dosing, a floor for programme conditions. The upper bound allows for no benefit of daily over thrice-weekly dosing under programme conditions. Dividing the thrice-weekly estimates (4–13%) by the trial rate ratio of about 1.9 gives roughly 2–7%.
3. **Allowance for later relapse (section 3):** relapses after month 12 add 9–25% in cohorts with active follow-up, and more in the one long-term cohort. With a multiplier of 1.1–1.5, eventual relapse is 3–15%.
4. **Conversion to the model's 12-month output (section 4):** with exponential timing and a half-life of 2.5–4.5 months, 84–96% of eventual relapse falls within 12 months (91% at 3.5 months). Applying 0.91 to 3–15% gives 2.7–13.6%.
5. **Likelihood:** Beta(6, 78), whose central 95% interval is 2.7–13.5%. The likelihood is proportional to p^5 × (1 − p)^77, the same shape as a binomial with 5 relapses among 82 true cures.
6. **Breadth:** the target is deliberately wider than the evidence range in step 2. Its upper end sits just above the highest Indian programme estimate (13.1%).

## 4. Timing of relapse in the first 12 months (hidden failures excluded)

| Source | Share of first-year relapses by 3 months | By 6 months |
|---|---|---|
| Velayutham 2018 | 87/158 = 55% | 122/158 = 77% |
| Velayutham 2020, control arm | 1/8; 5/8 by month 4 | 6/8 = 75% |
| Jawahar 2013, control arm | – | 8/8 |
| Nunn 2010 (15 trials) | – | 447/525 = 85% |
| RePORT India pooled | 18/95 = 19% | 48/95 = 51% |
| Thomas 2005 (includes hidden failures) | – | 48/57 = 84% |

- Relapse is front-loaded: four of five hidden-failure-free sources put 75% or more of first-year relapses in months 0–6.
- The 3-month share is uncertain (roughly 35–55%). Single positive cultures inflate it in Velayutham 2018. A two-culture rule delays confirmation by a month or more in Velayutham 2020. RePORT's cure definition and infrequent testing push its events later.
- Velayutham 2020 timing is read from the Kaplan–Meier figure, not a table.
- Diagnosis-based timing is later and should not be used for onset. In TB Aftermath the median time to diagnosis was 178 days, and 22 of 65 recurrences (34%) in C-TRIUMPh/TB-DM were asymptomatic when found (Gaikwad 2025).

**Suggested form.** An exponential time to relapse with rate 0.175 per month (half-life 4.0 months) gives 47% of first-year relapses by 3 months and 74% by 6 months. A more front-loaded alternative matches Velayutham 2018: 54% in a fast phase (half-life 2.0 months) and 46% in a slow phase (half-life 9.8 months).

This form has two parameters: the share of true cures who ever relapse and the relapse rate among them (2.1 per year at a 4-month half-life). With 5% relapsing by 12 months, the eventual share is 5.7%. An equivalent structure is a "recently treated" compartment with a relapse hazard of 0.12 per year and a stabilisation rate of 1.98 per year. A single constant relapse rate for all cured patients cannot reproduce the front-loading: matched to 5% at 12 months, it puts only 51% of first-year relapses in months 0–6 and reaches 23% by 5 years.

With exponential timing, the ratio of eventual to 12-month relapse is fixed by the half-life: 1.14 at 4 months and 1.04 at 2.5 months. That is at the low end of the evidence in section 3. Add a small residual relapse rate, or use the two-phase form (1.26), if late relapse matters.

## Main limitations

- Only one relapse cohort used the daily regimen (TB Aftermath), and it includes hidden failures and reinfection.
- The research cohorts and TB Aftermath are from Pune and Chennai and may not represent typical programme care.
- No Indian incident data cover relapse beyond 2 years.
- No source isolates failures that a smear would miss, and none covers clinically diagnosed patients.
- Not available for this summary: the full text of Narayanan 2010 (genotyping), Karnataka results by recorded outcome, and the split of failures in Velayutham 2018 into smear-positive and culture-only.

## Sources

Cox 2026, *Lancet Glob Health*, doi:10.1016/j.langlo.2026.103971 (TB Aftermath) · Gaikwad 2025, Union World Conference on Lung Health (abstract and figure only) · Jawahar 2013, *PLoS One*, doi:10.1371/journal.pone.0067030 · Johnson and Thiel 2012, *Am J Respir Crit Care Med*, doi:10.1164/ajrccm.186.5.464 (extract only) · Johnston 2017, *Clin Infect Dis*, doi:10.1093/cid/cix121 · Karnataka study, *Cureus* 2026, doi:10.7759/cureus.106165 · Kendall 2026, *BMJ Glob Health*, doi:10.1136/bmjgh-2026-024146 · Krishnan 2024, *Front Tuberc*, doi:10.3389/ftubr.2024.1433975 · Marx 2014, *Clin Infect Dis*, doi:10.1093/cid/ciu186 (abstract and secondary report) · Nunn 2010, *Int J Tuberc Lung Dis* 14:241 (abstract only) · RePORT India multicentric cohort, *Clin Infect Dis* 2024;79:1034, doi:10.1093/cid/ciae367 · Thomas 2005, *Int J Tuberc Lung Dis* 9:556 · Velayutham 2018, *PLoS One*, doi:10.1371/journal.pone.0200150 · Velayutham 2020, *Trop Med Int Health*, doi:10.1111/tmi.13371 · WHO global TB database, treatment outcomes and notifications files (downloaded December 2026)
