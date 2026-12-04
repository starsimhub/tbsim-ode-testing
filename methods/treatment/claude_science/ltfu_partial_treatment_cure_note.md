# Probability of cure after early loss to follow-up from TB treatment

*Updated 4 December 2026, after reading the full texts of the two original sources and five related papers. The proposed curve is unchanged.*

## Question

How does the probability of cure depend on the fraction of a regimen completed before loss to follow-up (LTFU), relative to completing the full course? Adherence and drug resistance are handled separately. The existing curve has two possible problems: it credits appreciable cure to patients who take under 10% of doses, and trial-measured cure may include spontaneous resolution, which the model also represents.

## Existing approach

The earlier analysis (Ryckman 2024, a modelling study of a pan-TB regimen) used a piecewise-linear curve: relative cure of 0 with no treatment, 0.70 at one-third of the regimen, 0.88 at two-thirds and 1.0 at completion. Both of its sources have now been checked.

- **Hong Kong Chest Service 1984.** A randomised trial in smear-negative, radiologically active pulmonary TB. It compared 2 and 3 months of daily SHRZ, a 12-month control regimen, and no treatment until disease was confirmed. Among culture-positive, drug-sensitive patients, relapse over 60 months was 23/71 (32%) after 2 months, 9/68 (13%) after 3 months and 4/75 (5%) in the control arm. No patient was culture-positive at the end of treatment. Relapse included radiographic deterioration; counting only bacteriologically confirmed relapse, the 2-month figure is 16/71 (23%). Relative cure at 2 months is therefore 0.71, or 0.79 on the stricter definition.
- **Fox 1981.** A review that pooled bacteriological relapse by regimen duration across short-course trials in smear- and culture-positive disease. Relapse was 41/307 (13%) after 3 months, 43/364 (12%) after 17 weeks, 17/465 (3%) after 18–22 weeks and 4/422 (1%) after 6 months. The 0.88 matches the 17-week value. Fox states that no data existed for durations under 3 months in smear-positive disease and that no such trials were expected. He recommended tracing patients who abscond early as the only way to learn more.

So the two anchors are confirmed, but the 2-month anchor comes from paucibacillary disease, and the straight line from 0 to 2 months was an assumption.

## Evidence

**Three to five months** are reasonably well supported.

- **Madras 3-month trial.** A randomised trial of 3 months of daily SHRZ in sputum-positive, drug-sensitive patients in Madras and Bangalore, reported in 1986 and at 5 years by Balasubramanian 1990. Relapse requiring retreatment was 20% of 200 by 24 months and 19/113 (17%) at 5 years in the Madras patients. Across the trial's arms, most relapses came within 6 months of stopping.
- **Singapore and East African 4-month trials.** Randomised British Medical Research Council trials of 17-week SHRZ-based regimens with rifampicin throughout, in smear-positive patients. Relapse over 26 months was 9/79 and 6/77 in Singapore, and 17/104 and 11/104 in East Africa (from Fox 1981).
- **Johnson 2009 and PredictTB.** Two randomised trials that stopped standard HRZE-based treatment at about 4 months in low-risk patients (non-cavitary and culture-negative at 2 months; low-risk on PET/CT). Relapse or unfavourable outcome was 13/185 versus 3/185 with 6 months, and 17/141 versus 2/132.
- **Hong Kong 1989.** The second Hong Kong trial in smear-negative disease, testing 3-, 4- and 6-month SHRZ regimens. In culture-positive, drug-susceptible patients, relapse over 5 years was 7/293 (2%) after 4 months and 8/166 (5%) after 6 months.

In smear-positive disease these give relative cure of 0.84–0.88 at 3 months (Madras, and Fox's pooled value) and 0.84–0.95 at 4 months. In smear-negative, culture-positive disease the values are 0.71 at 2 months, 0.92 at 3 and about 1.0 at 4.

**Duration–relapse meta-regression.** Wallis 2013 and its 2015 update regressed relapse in trial arms on the log of treatment duration and the proportion culture-positive at month 2. The update covers 66 regimens and 11,181 patients; few regimens were shorter than 6 months. For a regimen like HRZE, the models predict relapse of 15–16% at 4 months, 25–28% at 3, 45–52% at 2 and 80–86% at 1 month. The 1- and 2-month values are extrapolations, and the authors note considerable uncertainty below 4 months.

**Under two months.** There is still no trial arm. One traced cohort now gives direct, though observational, evidence.

- **Datta 1993.** A cohort of 3,357 smear-positive patients who started programme treatment in North Arcot, India, in 1986–88 and were visited at home once, 6 to 36 months later; status was established for 76%. The short-course regimen was twice-weekly RHZ then RH for 6 months. Of 472 patients who stopped within 2 months, 50% had died and 42% of the survivors were sputum-positive, so 29% were alive and negative. Among 609 who took at least 80% of doses over 6–8 months the figure was 73% (8% dead, 21% of survivors positive). The authors compare the outcomes of patients who took under half their treatment to cases found in a community survey in Bangalore, 32% of whom were sputum-negative after 18 months irrespective of treatment, and conclude that self-healing is substantial.

On this evidence, under 2 months of programme treatment left patients no better off than that benchmark. The comparison is crude: dosing was twice weekly, patients chose their regimen, the benchmark is from another study, and 21% were positive even after full treatment.

Culture conversion on treatment offers a further loose check. It overstates cure, because many patients who are culture-negative when they stop will relapse later, so it can cap the curve but cannot locate it. REMoxTB was a phase 3 trial of 4-month moxifloxacin regimens in smear-positive patients. In its HRZE control arm (n=507), 20% had reached stable culture negativity on solid medium before week 4, 43% before week 6 and 70% before week 8. The existing curve lies above even this generous cap in the first month.

**Other models.** Fofana 2014, a transmission model of shorter regimens, used the same Hong Kong trial but doubled relapse for smear-positive disease and assumed no cure for default in the first 2 weeks. Its values for weeks 3–8 are a linear interpolation, so it is a precedent, not new evidence.

## Proposed curve

Apply the Wallis duration slope to the fraction of the regimen completed (*f*):

R(f) = [1 − expit(logit(r) − b·ln f)] / (1 − r), with b = 2.5, r = 0.05 (relapse after a full course) and R(0) = 0.

| Fraction completed (6-month regimen) | Existing | Proposed | Range |
|---|---|---|---|
| 0.10 | 0.21 | 0.06 | 0.02–0.20 |
| 1/6 (1 month) | 0.35 | 0.19 | 0.07–0.40 |
| 1/3 (2 months) | 0.70 | 0.58 | 0.41–0.74 |
| 1/2 (3 months) | 0.79 | 0.81 | 0.73–0.88 |
| 2/3 (4 months) | 0.88 | 0.92 | 0.89–0.94 |

![Existing and proposed curves for relative probability of cure by fraction of regimen completed]({{artifact:dda0db19-0282-41c4-91cb-6bfe062f19ce}})

*Figure. Existing curve (dashed) and proposed curve (solid, shaded range). Circles, squares and diamonds are trial arms, expressed relative to full-course cure in the same trial where available and otherwise to Fox's pooled 6-month result. Triangles show the proportion culture-negative on solid medium during HRZE, divided by 0.95 to match the relative scale. This overstates cure and is shown only as an upper bound. The triangles come from the REMoxTB control arm, except the week-1 point, which is from Conde 2009, a phase 2 trial in Brazil of moxifloxacin in initial therapy for smear-positive TB; 2 of 68 patients in its HRZE arm were culture-negative at week 1.*

The range reflects b drawn from Normal(2.5, 0.3), a judgement set wider than the published standard error (0.23) because values below 3 months are extrapolated. The curve stays near zero in the first weeks and agrees with the smear-positive trial data at 3 and 4 months. At 2 months it sits below the Hong Kong smear-negative value (0.71), which is intended, since that value is an upper bound for smear-positive disease.

Two variants are defensible. For a mainly smear-positive population, or to reflect the Datta cohort, r = 0.065 gives lower values (0.15 at 1 month, 0.51 at 2 months). For smear-negative, culture-positive disease, r = 0.03 gives 0.70 at 2 months, close to the Hong Kong result. Setting cure to zero below 2 weeks (where the curve gives 0.04) is also reasonable.

## Spontaneous resolution

No explicit adjustment is recommended. The full texts add three direct observations.

- **Relapses that resolve.** In the Madras trial, 5 of 44 bacteriological relapses after the 3-month regimen became persistently culture-negative without retreatment. The trial's headline relapse figure excludes them, so trial-measured cure does contain some spontaneous resolution, but only about 2 percentage points here.
- **Untreated smear-positive disease resolves slowly.** In the 1947 streptomycin trial, summarised by Fox, Ellard and Mitchison 1999 (a review of all British Medical Research Council TB trials), 52 patients with severe disease had bed rest alone. At 6 months 14 had died and 2 were culture-negative. Ragonnet 2021, an analysis of 41 cohorts from the pre-chemotherapy era, estimated self-recovery at 0.23 per year for smear-positive and 0.13 per year for smear-negative TB (abstract only), which implies 12–17% recovered by 12 months.
- **Culture-negative disease should not be used as an anchor.** In the Hong Kong untreated arm, 99 of 173 culture-negative patients (57%) had active disease confirmed within 60 months, so 43% never needed treatment.

The existing curve's 0.21 at 10% of doses is similar in size to 12-month natural recovery. The proposed curve is near zero there, which leaves resolution to the model's natural history. From 2 months onward the correction is small: if 10% of uncured patients resolved before relapse was detected, relative cure at one-third would fall from 0.58 to 0.53.

## Limitations

- Values below 3 months still rest on extrapolation, one observational cohort and a loose upper bound.
- Several 3-month arms had only 9–12 months of follow-up. Fox notes their relapse rates may rise; the Madras arm was at 14% in his 9-month interim data and 20% at 24 months.
- Fox 1981, the Madras 1986 report and Fox, Ellard and Mitchison 1999 were read in part and keyword-searched for the rest. The modern trial values come from the earlier extraction and were not rechecked.

Supporting files: [curve values]({{artifact:20ebd43d-a68d-48c9-a92b-818fdc7fd0e0}}), [anchor points]({{artifact:12f2170d-d505-4832-862e-a0c6bfb82b6b}}), [Datta 1993 strata]({{artifact:4b4278ea-ac42-4543-b497-14eaf31cec69}}), [historical trials]({{artifact:e2964268-f5b9-4545-9a7b-396989cd32e7}}), [modern trials]({{artifact:3fd2be7f-082d-438a-bdc3-4c9a9f1c1af9}}), [cohorts and models]({{artifact:1563cf6f-58c6-4ccb-a289-8f782715bf47}}).
