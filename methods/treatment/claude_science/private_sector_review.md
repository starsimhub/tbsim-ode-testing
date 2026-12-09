# Unnotified private-sector TB treatment in India: evidence on P and r

*December 2026. Answers [private_sector_review_prompt.md](private_sector_review_prompt.md) for [private_sector_notes.md](../private_sector_notes.md). Per-study values, with source locations, are in [private_sector_extraction.csv](private_sector_extraction.csv) (134 rows).*

## Bottom line

Unnotified private treatment can plausibly close the gap. The rise it gives in the 2019 previously treated share is about **5 percentage points (90% interval 2–15)**. That is P × r × g × q: P for the courses that fed 2019 returns (given 2014–2018) ≈ 0.7, r ≈ 0.27, g = 0.62, and q ≈ 0.5, the chance that a returning private-course patient is recorded as previously treated. Two direct checks bracket the private contribution at **3.4–6.8 points**. Pre-DOTS treatment adds about 0.1 point and can be set aside. The evidence is weakest on r for unsupported private care (no direct cohort) and on P after 2019 (no data).

## Short answers

1. **P.** About 1.0 unnotified true-TB private courses per notification in 2010–2015, falling to 0.6 in 2017 and **0.3 (0.12–0.84) in 2019**, as private drug sales fell and private notification rose. The prevalence survey points lower (0–0.35 in 2019). No national data exist after 2019.
2. **r.** No Indian study follows unnotified private courses. Built from components, **r ≈ 0.27 (0.13–0.45)** per true-TB course in unsupported care, against **0.10 (0.05–0.18)** for supported or notified private care and 0.14–0.20 for public care by the same arithmetic. Most of the excess comes from loss to follow-up, not failure or relapse.
3. **Definitions.** Yes, by rule. India uses the WHO definition (≥1 month of anti-TB drugs in the past), with no sector qualifier, and the treatment card records the source as public or private. History is mostly self-reported and is under-recorded. No published breakdown by sector of the previous course exists.
4. **Supporting data.** Private notifications are about 3–5% previously treated, against 13% in public cohorts. In the 2019–21 prevalence survey, 29.1% of people with past treatment, and 21.8% of recurrent cases, reported private care.
5. **Pre-DOTS.** Outcomes were poor, but by 2019 these cohorts are 23–57 years past treatment and largely depleted. Contribution about 0.1 point (0–0.5).

## Suggested priors

| Quantity | Central | Range | Basis and strength |
|---|---|---|---|
| P, 2010–2013 | 1.0–1.2 | 0.4–3.2 | Drug sales; assumed course length and true-TB share. Moderate. |
| P, 2014 / 2016 / 2018 | 0.94 / 0.74 / 0.44 | 0.38–2.5 / 0.30–2.0 / 0.18–1.2 | Drug sales. Moderate. |
| P, 2019 | 0.30 | 0.12–0.84 | Drug sales scaled by 0.75 towards the prevalence survey. Moderate; sources conflict. |
| P, 2020–2024 | 0.41 → 0.12 | 0.05–1.1 | Extrapolation only. Thin. |
| P for courses feeding 2019 returns (2014–2018) | 0.7 | 0.3–1.5 | Mean of yearly centrals. |
| u(t) = P/(1+P) | 0.48 (2014), 0.23 (2019), 0.11 (2024) | 0.28–0.71, 0.11–0.46, 0.04–0.34 | Assumes notified courses are true TB. |
| r, unsupported private, per true-TB course | 0.27 | 0.13–0.45 | Built from components; old, small or abstract-only sources. Thin. |
| r, supported or notified private | 0.10 | 0.05–0.18 | India TB Report and PPIA cohorts. Moderate. |
| q, recording of a private-course return as previously treated | 0.5 | 0.3–0.8 | Rules, misclassification studies and sector shares. Thin. |
| Pre-DOTS contribution to the 2019 share | 0.1 point | 0–0.5 | Cohort calculation from assumed inputs. |

P is defined throughout as **unnotified private courses for people who truly have TB**, per notified course (all notifications). Counting all private courses, including people without TB, roughly doubles P. r must then be multiplied by the true-TB share (0.4–0.6).

## Evidence

### P: unnotified private treatment

Drug sales are the only national measure, and they show a large but shrinking pool. Private rifampicin sales were stable at 17–18 million patient-months a year from 2008 to 2016, then fell to 9.8 million in 2019 ([Wells 2011](https://doi.org/10.1371/journal.pone.0018964); [Arinaminpathy 2016](https://doi.org/10.1016/S1473-3099%2816%2930259-6), Table 1; [Arinaminpathy 2019](https://doi.org/10.1186/s12879-019-4169-y); [Mandal 2023](https://doi.org/10.4103/ijcm.ijcm_160_23), Table S2). The 2016 paper's headline of 2.2 million (1.19–5.34 million) privately treated TB cases in 2014 is the midpoint of assumed ranges: a 2–6 month course and a true-TB share of 40–60%. Against 1,683,915 notifications that is 1.31 per notification. It includes notified private patients who bought their own drugs. Converting patient-months to courses is the main uncertainty: halving course length doubles P.

To get P by year, notified private patients on private drugs were subtracted and the result divided by total WHO notifications. This gives a drug-sales median of 1.25 in 2014 and 0.40 in 2019 (95% interval 0.23–0.84). The 2019 prior is set at 0.75 × that median because the national prevalence survey points lower. In the survey, 28.4% of adults on treatment (164/577) were in private care, about the private share of notifications (30.5%), which leaves little room for unnotified care. Yet the survey also found about twice as many people on treatment as notifications imply; spreading that excess by sector gives P of 0.23–0.34 (ICMR National TB Prevalence Survey report, Table 29 and Annexure 9.3). Survey estimates in low-detection districts in 2011 were higher: 46% of people on treatment were outside the programme ([Satyanarayana 2011](https://doi.org/10.1371/journal.pone.0024160)). No national patient-pathway or inventory study for India was found.

### r: private-sector outcomes

The excess risk in unsupported private care comes mainly from patients stopping treatment. Old and small sources put treatment success at about 51% for non-DOTS private care in Delhi ([Floyd 2006](https://doi.org/10.2471/blt.05.024109); figure not checked against full text) and 71.6% with 20–23% loss to follow-up on private regimens in Kerala ([Kunoor 2019](https://doi.org/10.4103/ejcdt.ejcdt_95_18), abstract only). Prescribing is poor. Only 6 of 106 Mumbai practitioners wrote a correct regimen ([Udwadia 2010](https://doi.org/10.1371/journal.pone.0012023)). Standardised patients were managed correctly in 21% of visits in Delhi ([Das 2015](https://doi.org/10.1016/s1473-3099%2815%2900077-8)) and 35% in Mumbai and Patna ([Kwan 2018](https://doi.org/10.1371/journal.pmed.1002653)). Udwadia's main error was over-treatment: only 8 of 106 prescriptions were shorter than 6 months.

Supported private care performs close to the public sector. Notified private patients in 2018 had 71% success, 5% loss to follow-up, 2% death and 19% not evaluated, against 83%, 4%, 4% and 3% in the public sector (India TB Report 2020, p.17). Re-treatment self-reported at 24 months in PPIA was 3.6% in Patna and 1.9% in Mumbai, with weak adherence: in Patna, 46% took less than 80% of doses ([Huddart 2021a](https://doi.org/10.1371/journal.pone.0249225); [Huddart 2021b](https://doi.org/10.5588/ijtld.21.0266)). These are detected re-treatments among the 55–56% of patients reached, so they understate true recurrence. Public comparators with active follow-up show 12-month recurrence of 10.9–13% after success ([Velayutham 2018](https://doi.org/10.1371/journal.pone.0200150)). Relapse within 18 months was 12%: 20% with irregular intake against 9% with regular intake ([Thomas 2005](https://pubmed.ncbi.nlm.nih.gov/15875929/), abstract).

**How r is built (2-year horizon).** r = F + L·u + NE·v + S·R2, where F is failure, L is loss to follow-up, u (0.5; range 0.3–0.8) is the share of those lost who are not cured, NE is not evaluated (v = 0.25), S is success and R2 is 2-year recurrence after success. Deaths are excluded. For unsupported care: 0.03 + 0.32 × 0.5 + 0.58 × 0.15 = 0.277. For notified private care in 2018: 0.010 + 0.050 × 0.5 + 0.186 × 0.25 + 0.707 × 0.10 = 0.152. Public care in 2018 gives 0.138, and the Velayutham cohort 0.195. No Indian source was found for u, so it is an explicit assumption and the largest single lever on r.

### Recording private courses as previous treatment

By rule, private courses count. WHO 2013 (Section A.1.2, p.4) and India's Technical and Operational Guidelines 2016 (Ch.4, p.30) both define previously treated as ≥1 month of anti-TB drugs in the past. The treatment card (TOG 2016 Annexure 15C, p.214) records months of previous treatment, previous regimen and source (public or private). The medical officer asks about past treatment and reviews any records the patient brings, so for private courses history is largely self-reported.

Private courses are recorded at scale but incompletely. In a national sample of 1,712 re-treatment registrations in 2010, 44% (38–50%) had their most recent course outside the programme. These were mostly classed as treatment after default (64% of that group) or "others" (59%), and rarely as relapse (22%) or failure (6%) ([Sachdeva 2011](https://doi.org/10.1371/journal.pone.0022061), Tables 1–2). Under-recording is substantial. Of 521 smear-positive patients registered as new, 11% reported at least a month of earlier treatment at home interview ([Shewade 2019](https://doi.org/10.12688/f1000research.18353.2)). Private notifications record few previously treated patients: an estimated 3.4% nationally in 2019 (derived from two India TB Report tables with different denominators; provisional) and 5.2% in West Bengal in 2018 ([Sharma 2021](https://doi.org/10.4081/monaldi.2021.1555)). Ni-kshay's own field definitions were not reviewed.

### Direct checks on the product

Two sources measure the end product rather than P or r. Sachdeva's 44% extrapolates to 128,907 re-treatment cases in 2010, or 8.5% of all notifications. That is P × r × g × q for 2010: with P ≈ 1.0–1.3 and g = 0.62, it implies r × q ≈ 0.10–0.14, consistent with r = 0.27 and q = 0.5. In the 2019–21 prevalence survey, only 21.8% of 381 recurrent cases reported private past care ([Giridharan 2023](https://doi.org/10.1371/journal.pone.0294254)), and 29.1% of 7,056 people with any past treatment (survey report, Table 28). Applied to a 15.5% share, 21.8% and 44% give a private contribution of 3.4–6.8 points. The survey figure argues against a very large lagged P or very poor private outcomes, unless survey respondents misreport the sector or private-treated people are less likely to survive.

### Pre-DOTS treatment

Treatment before DOTS was poor, but its effect on 2019 is small. NTI monitoring found documented completion of 28–35% on conventional and 52–59% on short-course regimens, with outcomes documented for fewer than a quarter of patients (Unnikrishnan & Jagannatha 2001, NTI Bulletin 37, p.12). Excess recurrence decays with time since treatment: in China, from 1.14 per 100 person-years in year 1 to 0.06 in year 17 ([Li 2024](https://doi.org/10.1001/jamanetworkopen.2024.27266)). In São Paulo it was 767.5 per 100,000 person-years beyond 5 years ([Lepka de Lima 2025](https://doi.org/10.1101/2025.11.20.25340642), preprint, Table 2). A cohort calculation gives about 2,500 (500–13,000) notified previously treated cases in 2019, or 0.1 point (0.02–0.54).

## Implications for the model

- **Lagged P matters more than P(2019).** Returns notified in 2019 come mostly from courses given in 2014–2018, when P was 0.6–0.9.
- **Loss to follow-up should differ by sector.** The current structure keeps the same loss to follow-up for unnotified courses and scales only the outcomes by z. The evidence puts most of the private excess in loss to follow-up (20–32% against 4–6%).
- **Recording applies to public returns too.** WHO's 15.5% is a recorded share. If public returns are recorded at 0.6–0.9, the model's comparable public-only share falls below 10–12.5%, and the gap widens.
- **Private returns are recorded mostly as treatment after default or "others".** This affects any comparison with relapse-specific categories.
- **The target is unstable.** From WHO's notifications, the pulmonary previously treated share was 22–26% in 2014–2016 and 13–19% in 2017–2023 (16.1% in 2019 by this review's calculation, which counts all non-relapse retreatment as pulmonary; 13.1% across all sites). The fall coincides with the relapse and non-relapse reclassification noted in [previously_treated_share_note.md](../previously_treated_share_note.md).
- **Unnotified courses remain in 2024.** The notes' u = 0 in 2024 is not supported. The extrapolated P is 0.12 (0.05–0.52), or u ≈ 0.11, though without data.

## Limitations

- **Episodes against patients.** Drug sales count patient-months, and conversion to courses depends on an assumed course length. One person may have several short courses.
- **True-TB share.** The 40–60% share of private diagnoses that are true TB is an assumption.
- **Double counting.** Sales include notified private patients on private drugs and exclude private patients on public drugs (about 20% in 2019).
- **Urban and supported cohorts.** PPIA, JEET and standardised-patient studies are urban. Rural private care is unmeasured.
- **Survivorship.** Survey and retrospective data count only people alive and reachable, which favours good outcomes. PPIA reached about 55% of patients, and non-responders adhered worse.
- **Self-reported sector.** In the prevalence survey, PPM-supported care may be reported as public, and private patients on public drugs as private.
- **No unsupported cohort.** No Indian study follows unnotified private courses to outcomes or recurrence.

## Not verified

- Floyd 2006 non-DOTS success of 51% (full text behind a bot check).
- Full outcome breakdowns for Kunoor 2019, Uplekar 1998 and Shibu 2020 (abstracts only).
- The IQVIA 2019 report and drug-sales data for 2020–2022; the IQVIA 2018 figure of 11.7 million patient-months comes from a company blog.
- The 1992 WHO/SIDA/Government of India programme review (secondary citations only, which disagree).
- Atre 2007 under-recording estimates (11–13%), seen only through citing papers.
- Ni-kshay user manuals and the National Strategic Plan 2017–25.
- Arinaminpathy 2019 values for 2014–15, read by eye from Figure 1A (±0.2 million patient-months).
- The source and value of u, the fraction of loss to follow-up not cured; no Indian source was found.

In the CSV, "verified = yes" means checked against the text the reviewer could access. The access column shows where that was the abstract only (18 rows). The year-by-year P values and the WHO-derived shares are this review's calculations from published inputs.
