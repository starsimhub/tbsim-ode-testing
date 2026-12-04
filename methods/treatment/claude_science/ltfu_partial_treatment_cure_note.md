# Probability of cure after early loss to follow-up from TB treatment

*Interim note, 3 December 2026. Full texts of the two original source papers have been requested and are not yet reviewed.*

## Question

How does the probability of cure depend on the fraction of a regimen completed before loss to follow-up (LTFU), relative to completing the full course? Adherence and drug resistance are handled separately. The existing curve has two possible problems: it credits appreciable cure to patients who take under 10% of doses, and trial-measured cure may include spontaneous resolution, which the model also represents.

## Existing approach

The earlier analysis (Ryckman 2024, a modelling study of a pan-TB regimen) used a piecewise-linear curve: relative cure of 0 with no treatment, 0.70 at one-third of the regimen, 0.88 at two-thirds and 1.0 at completion. It cites two sources.

- **Hong Kong Chest Service 1984.** A randomised trial in smear-negative, radiologically active pulmonary TB. It compared 2 and 3 months of daily SHRZ, a 12-month control regimen, and no treatment until disease was confirmed. At 60 months, relapse in culture-positive patients was 32%, 13% and 5%. The 0.70 appears to come from the 2-month arm.
- **Fox 1981.** A narrative review that pooled relapse by regimen duration across the British Medical Research Council short-course trials. A later replot gives relapse of 12% at 4 months and 1% at 6. The 0.88 matches the 4-month value.

Only the abstract of the Hong Kong paper was read, and Fox 1981 was not read. The 2-month anchor comes from paucibacillary disease, so it is an upper bound for smear-positive patients. The straight line from 0 to 2 months is an assumption.

## Evidence

**Three and four months** are reasonably well supported.

- **Singapore 4- versus 6-month trial.** A randomised trial of daily SHRZ-based regimens in smear-positive, drug-susceptible patients. Relapse by 30 months was 15/156 after 4 months and 2/158 after 6.
- **Johnson 2009 and PredictTB.** Two randomised trials that stopped standard HRZE-based treatment at about 4 months in low-risk patients (non-cavitary and culture-negative at 2 months; low-risk on PET/CT). Relapse or unfavourable outcome was 13/185 versus 3/185 with 6 months, and 17/141 versus 2/132.
- **Madras 3-month trial (1986).** A randomised trial of 3 months of daily SHRZ in sputum-positive, drug-sensitive patients in South India. Relapse was 20% of 200 by 24 months.

These give relative cure of 0.89–0.95 at about 4 months, consistent with the existing 0.88, and about 0.8 at 3 months. Singapore and Madras were read from abstracts only.

**Duration–relapse meta-regression.** Wallis 2013 and its 2015 update regressed relapse in trial arms on the log of treatment duration and the proportion culture-positive at month 2. The update covers 66 regimens and 11,181 patients; few regimens were shorter than 6 months. For a regimen like HRZE, the models predict relapse of 15–16% at 4 months, 25–28% at 3, 45–52% at 2 and 80–86% at 1 month. The 1- and 2-month values are extrapolations, and the authors note considerable uncertainty below 4 months.

**Under two months.** No trial arm or traced cohort was found in a targeted (not systematic) search, so the curve in this range is an extrapolation. Culture conversion on treatment offers only a loose check. It overstates cure, because many patients who are culture-negative when they stop will relapse later. It can therefore cap the curve but cannot locate it. REMoxTB was a phase 3 trial of 4-month moxifloxacin regimens in smear-positive patients. In its HRZE control arm (n=507), 20% had reached stable culture negativity on solid medium before week 4, 43% before week 6 and 70% before week 8. The existing curve lies above even this generous cap in the first month.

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

![Existing and proposed curves for relative probability of cure by fraction of regimen completed]({{artifact:790fec3c-ddf6-4468-bb72-f02b6c24affb}})

*Figure. Existing curve (dashed) and proposed curve (solid, shaded range). Circles, squares and diamonds are trial arms, expressed relative to full-course cure in the same trial where available. Triangles show the proportion culture-negative on solid medium during HRZE, divided by 0.95 to match the relative scale. This overstates cure and is shown only as an upper bound. The triangles come from the REMoxTB control arm, except the week-1 point, which is from Conde 2009, a phase 2 trial in Brazil of moxifloxacin in initial therapy for smear-positive TB; 2 of 68 patients in its HRZE arm were culture-negative at week 1.*

The range reflects b drawn from Normal(2.5, 0.3), a judgement set wider than the published standard error (0.23) because values below 3 months are extrapolated. The curve stays near zero in the first weeks, does not exceed the culture-conversion cap, and agrees with trial data at 3 and 4 months. For a mainly smear-positive population, r = 0.065 gives lower values (0.15 at 1 month, 0.51 at 2 months). Setting cure to zero below 2 weeks (where the curve gives 0.04) is also defensible.

## Spontaneous resolution

No explicit adjustment is recommended.

- Ragonnet 2021, an analysis of 41 cohorts from the pre-chemotherapy era, estimated self-recovery at 0.23 per year for smear-positive and 0.13 per year for smear-negative TB (abstract only). This implies 12–17% recovered by 12 months, similar to the existing curve's 0.21 at 10% of doses. The proposed curve is near zero there, which leaves resolution to the model's natural history.
- From 2 months onward the correction is small: if 10% of uncured patients resolved before relapse was detected, relative cure at one-third would fall from 0.58 to 0.53.
- The culture-negative stratum of the Hong Kong trial should not be used. In its untreated arm about 43% never needed treatment over 60 months.

## Limitations and next steps

Values below 3 months rest on extrapolation; the only empirical check there is a loose upper bound from culture conversion. Most historical values come from abstracts or secondary tables. Full texts of Hong Kong 1984, Fox 1981 and five related papers have been requested, to check denominators and look for data on durations under 2 months.

Supporting files: [curve values]({{artifact:20ebd43d-a68d-48c9-a92b-818fdc7fd0e0}}), [anchor points]({{artifact:eea5ca36-f9e5-4410-a6f0-197dae18a0ce}}), [historical trials]({{artifact:e2964268-f5b9-4545-9a7b-396989cd32e7}}), [modern trials]({{artifact:3fd2be7f-082d-438a-bdc3-4c9a9f1c1af9}}), [cohorts and models]({{artifact:1563cf6f-58c6-4ccb-a289-8f782715bf47}}).
