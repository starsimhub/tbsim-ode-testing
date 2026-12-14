# Unnotified private-sector TB treatment in India and the proportion of notified cases previously treated

*Literature review informing whether to add unnotified private-sector treatment to our India TB transmission model. Per-study values, with their location in each source, are in the extraction table [private_sector_extraction.csv](private_sector_extraction.csv) (139 rows).*

## Background

In our India model, everyone who starts TB treatment is notified, and treatment outcomes follow WHO's public-programme cohort data. Fitted this way, the model under-predicts one calibration target: the proportion of notified pulmonary TB cases recorded as previously treated (below, the **previously treated proportion**).

- **Data:** WHO reports 15.5% for India in 2019.
- **Model:** about 10–12.5%, at parameter sets that also fit the treatment-outcome targets (recorded treatment failure, relapse within 12 months, and undetected failure).

The model therefore falls short by **3–6 percentage points** (below, **the shortfall**). The data are themselves unstable: in WHO's notification data, the previously treated proportion of pulmonary notifications was 22–26% in 2014–2016 and 13–19% in 2017–2023. The fall coincides with a shift between categories, with relapse notifications falling from about 252,000 in 2016 to 68,000 in 2019 while other retreatment rose to 242,000. (This review computes 16.1% for 2019 by counting all non-relapse retreatment as pulmonary, and 13.1% across all sites.) Evidence on relapse after public-sector treatment does not return enough treated people to TB to close it.

This review assesses one candidate explanation. India's private sector treats many people with TB without notifying them, and its outcomes are worse. People whose private treatment fails, who stop treatment early, or who relapse later may then be notified and recorded as previously treated. That would raise the previously treated proportion without any change to public-sector outcomes. A second candidate, treatment given before India adopted the DOTS strategy (rolled out nationally in 1997–2006), is also assessed briefly.

## Terms used

**Previously treated:** recorded at notification as having had at least one month of anti-TB treatment before (the WHO and Indian programme definition).

**Return to TB:** a person whose treatment course ends and who later has TB disease again. In the model, returns come from four routes:

- *relapse* after cure;
- *hidden failure*, where the course ends but the person still has TB and the programme doesn't record a failure;
- *loss to follow-up without cure*;
- *recorded failure*, which the model restarts on treatment at once.

**Supported private care:** private providers working with India's National TB Elimination Programme. Examples are the Private Provider Interface Agency (PPIA) pilots in Mumbai and Patna, and their national successor, the Joint Effort for Elimination of TB (JEET). These patients are notified and get free drugs and adherence support. **Unsupported private care** is everything else, and is mostly not notified.

**True-TB courses:** treatment courses given to people who have TB disease, as opposed to people treated on a mistaken diagnosis.

**The first-order check** is a hand calculation, not a model run. Holding total notifications at the data, unnotified private treatment raises the previously treated proportion by about **P × r × g × q** (a proportion of all notifications; × 100 for percentage points):

| Symbol | Definition | Source |
|---|---|---|
| P | Ratio of unnotified private true-TB courses to notified courses (all notifications) | This review: drug sales and surveys |
| r | Proportion of those courses after which the person returns to TB within about 2 years | This review: private-sector outcome studies |
| g | Proportion of returns later notified | Model runs: 0.62 (0.55–0.71) |
| q | Proportion of notified returns after a private course recorded as previously treated | This review: programme forms and misclassification studies |

Also used: **u(t)**, the proportion of all true-TB courses in year t that are not notified. If notified courses are all true TB, u = P/(1 + P) and P = u/(1 − u). The priors below are set on u(t), because that is the quantity a model would use. "Notification of returns in the hand calculations (g)" below explains how g is calculated and why the first-order check overstates the effect.

## Bottom line

**Private-sector courses plausibly account for the missing 3–6 percentage points, but the evidence conflicts and the model has not yet shown it can reproduce this.** Two sources measure the private contribution directly, without the model (see "Direct measures of the private contribution"):

- **2010 retreatment registrations:** 44% had last been treated outside the national programme ([Sachdeva 2011](https://doi.org/10.1371/journal.pone.0022061)). Applied to the 15.5%, this attributes about **6.8 percentage points** to private courses, leaving 8.7 from public courses, close to the model's 10–12.5%. This measure is consistent with the priors in this review.
- **2019–21 national prevalence survey:** only 21.8% of people with recurrent TB reported past private care ([Giridharan 2023](https://doi.org/10.1371/journal.pone.0294254)). Applied to the 15.5%, this attributes about **3.4 percentage points** to private courses. This measure is not consistent with the priors, which imply about 68%.

The first-order check gives a rise of about **7 percentage points (90% interval 2–19)** in the previously treated proportion. It combines:

- P ≈ 0.9, the average over 2014–2018, because returns notified in 2019 come from courses given up to about 5 years earlier;
- r ≈ 0.27;
- g = 0.62;
- q ≈ 0.5.

This check overstates the net rise, because g = 0.62 comes from a model in which notified treatment is the only treatment. Once unnotified treatment exists, a person who returns to TB has another way out of symptomatic TB: treatment by a private provider, without notification. This applies to people returning after public courses as well as private ones. Fewer returns are then notified, so the model's existing 10–12.5% from public courses falls, partly offsetting the gain from private returns. With the model's current notified treatment rate held fixed, the net rise is only about **0.5–1 percentage point** (see "Notification of returns in the hand calculations (g)"). In a recalibrated model, though, the notified treatment rate would rise to keep notifications at the data, because unnotified treatment lowers prevalence. That recovers part of the loss. The net rise therefore lies between about 1 and 7 percentage points, and only running the model can show where. g is used only in this hand calculation. It is not a model parameter: once unnotified treatment is in the model, whether returns are notified follows from the notified treatment rate, the unnotified proportion of courses, TB death and self-cure.

Treatment before DOTS adds about 0.1 percentage point and can be set aside. The weakest evidence is on r for unsupported private care (no direct cohort exists) and on P after 2019 (no data). The national prevalence survey also suggests less unnotified private treatment in 2019–21 than drug sales do; this conflict is unresolved.

## Short answers

1. **Volume of unnotified private treatment (P).** From drug sales, a little over half of all true-TB courses were unnotified private courses until 2015 (u ≈ 0.55, or about 1.2 unnotified courses per notified course). The proportion fell to **0.27 by 2019** (P = 0.36, 95% interval 0.18–0.80), as private drug sales fell and private notification rose. The national prevalence survey suggests less unnotified private treatment in 2019–21. There are no national data after 2019. A constant level to 2015, then linear declines to 2019 and 2024, describes the yearly estimates well.
2. **Private-sector outcomes (r).** No Indian study follows unnotified private courses to their outcomes. Built up from failure, loss to follow-up and relapse, about **0.27 (0.13–0.45)** of unsupported courses lead to a return to TB within 2 years. The figure is **0.10 (0.05–0.18)** for supported private care and 0.14–0.20 for public care by the same arithmetic. Most of the excess comes from loss to follow-up, not failure or relapse.
3. **Private courses in the "previously treated" category.** Included by rule. India uses the WHO definition with no sector qualifier, and the treatment card records whether the past course was public or private. But history is mostly self-reported and under-recorded. No breakdown by sector of the previous course is published.
4. **Supporting data.** About 3–5% of private notifications are recorded as previously treated, against 13% in public-sector cohorts. In the 2019–21 prevalence survey, 29.1% of people with any past treatment, and 21.8% of recurrent cases, reported private care.
5. **Treatment before DOTS.** Outcomes were poor, but by 2019 these cohorts are 23–57 years past treatment and largely depleted by death. Contribution about 0.1 percentage point (0–0.5).

## Suggested priors

| Quantity | Central | Range | Basis and strength |
|---|---|---|---|
| u_pre: unnotified proportion of true-TB courses up to 2015, held constant back in time | 0.55 | 0.39–0.72 | Drug sales roughly constant 2004–2015. Moderate; the level depends on the assumed course length and the proportion of private diagnoses that are true TB. |
| u_2019 ÷ u_pre: fall from 2015 to 2019 | 0.49 | 0.25–0.7 | Private drug sales fell 44% while private notification rose. Range is judgement. Moderate. |
| u_2024 ÷ u_2019: fall from 2019 to 2024 | 0.41 | 0–1 | No data; extrapolation only. Thin. |
| r: return to TB within 2 years per true-TB course, unsupported private care | 0.27 | 0.13–0.45 | Built from components; old, small or abstract-only sources. Thin. |
| q: probability a notified return after a private course is recorded as previously treated | 0.5 | 0.3–0.8 | Programme rules, misclassification studies, and previously treated proportions by sector. Thin. |
| q_pub: probability a notified return after a public course is recorded as previously treated | 0.75 | 0.6–0.9 | Lower end from combining the 11% of new registrations with earlier treatment (Shewade 2019) with the 13% recorded as previously treated in public cohorts; upper end allows for that study's population recording worse than average. Thin. |

u(t) is constant to 2015, then linear to the 2019 and 2024 values; P(t) = u/(1 − u). This shape reproduces the yearly drug-sales estimates for 2010–2019 to within 0.04 (see Table B under Evidence). The uncertainty in the level is common to all years, because the same course length and true-TB proportion apply every year. The level and the declines are therefore separate parameters, rather than independent priors for each year. The prior uses drug sales only. The national prevalence survey points lower; it is used neither in the prior nor as a calibration target, but one of its comparisons is reported as a model output (see "National prevalence survey (2019–21)").

No separate prior is needed for notified private care: notified private courses are already notified courses in the model, and their estimated return to TB (about 0.15 within 2 years) is close to the public sector's (0.14). Unnotified courses and their outcomes are counted only for people who truly have TB. Counting all private courses, including people treated without TB, roughly doubles P, and r must then be multiplied by the proportion of private diagnoses that are true TB (0.3–0.6).

## Evidence

### Volume of unnotified private treatment

Private drug sales are the only data that measure unnotified private treatment nationally and year by year, so the prior on u(t) is built from them. A few surveys give separate, less direct estimates for single years. They are compared with the drug-sales estimates below.

**Coverage of drug-sales data.** The sales data are commercial pharmacy-audit data (IMS Health, now IQVIA), covering the private retail market only. Programme drugs are bought centrally and given out free, so they never appear as sales. (Where Arinaminpathy 2016 compares the two sectors, public patient-months are estimated from programme notifications, not sales.) Private-sector treatment falls into three groups:

| Group | Notified? | In private drug sales? |
|---|---|---|
| Private patients given free programme drugs (e.g. through PPIA or JEET) | Yes | No |
| Notified private patients who buy their own drugs | Yes | Yes |
| Unnotified private patients | No | Yes |

Sales cover the second and third groups. Subtracting the second leaves the third, which is what P measures.

**Sales volume.** Private sales of rifampicin-containing drugs were stable at 17–18 million patient-months a year from 2008 to 2016, then fell to 9.8 million in 2019 ([Wells 2011](https://doi.org/10.1371/journal.pone.0018964); [Arinaminpathy 2016](https://doi.org/10.1016/S1473-3099%2816%2930259-6), Table 1; [Arinaminpathy 2019](https://doi.org/10.1186/s12879-019-4169-y); [Mandal 2023](https://doi.org/10.4103/ijcm.ijcm_160_23), Table S2). Arinaminpathy 2016 converted the 2014 volume to 2.2 million (1.19–5.34 million) privately treated TB cases, or 1.31 per notification. That count includes notified private patients who bought their own drugs, so they appear in both the numerator and the denominator of the ratio. They belong in the denominator, because they are notified courses, but must be removed from the numerator to count unnotified courses only. Removing all 194,992 private notifications that year (WHO), on the assumption that all bought their own drugs, lowers the ratio to 1.19. No national sales data have been published after 2019.

**Conversion of sales to unnotified courses.** For each year from 2010 to 2019 (set out step by step in Table A below):

unnotified true-TB private courses = true-TB proportion × (private patient-months − notified private patients × proportion buying their own drugs × months per notified patient) ÷ course length

P is this number divided by total notifications, and u = P/(1 + P). The inputs beyond sales volume are:

- *Notified private patients:* WHO's public-private mix dataset, which matches the India TB Report for 2019 (678,895). Sources disagree in some years. WHO gives 194,992 for 2014 against 106,414 cited by Arinaminpathy 2016, and 542,527 for 2018 against 483,781 in the India TB Report 2020. WHO's counts for 2011–2012 (3,970 and 3,533) are implausibly low, but private notification was small then.
- *Proportion of notified private patients buying their own drugs:* 100% until 2015, falling to 30–90% by 2019. The only figure found is from Mandal 2023: about 20% of privately managed patients received programme drugs in 2019, so about 80% bought their own. It comes from unpublished data from the private-sector support agencies. The 30% lower end allows for wider free-drug provision and is not measured.
- *Months per notified patient:* 4–6.
- *Uncertainty in sales volume:* ±7% (lognormal, standard deviation 0.07 on the log scale) for 2013–2019, an assumption. For 2010–2012, the 2008–09 volume from Wells 2011 (2.32 million full-course equivalents × 6–8 months, or 13.9–18.6 million patient-months) is carried forward unchanged.
- *Course length* (2–6 months): Arinaminpathy 2016's assumed range, not a measurement.
- *True-TB proportion of private diagnoses* (30–60%): a deliberately broad range informed by indirect evidence (see "True-TB proportion of private diagnoses" below). Arinaminpathy 2016 assumed 40–60% without citing data.
- Course length and the true-TB proportion dominate the uncertainty: halving the course length doubles P, and the true-TB proportion changes P by up to a factor of 2. Because they apply equally every year, they make the level of P uncertain but leave the trend over time much better determined.

**True-TB proportion of private diagnoses.** No study measures this directly. Three kinds of evidence bear on it. First, few private diagnoses are bacteriologically confirmed: 16% of private notifications in 2018 ([Svadzian 2023](https://doi.org/10.1016/j.lansea.2023.100152), citing programme data), and 28% in 2022 (159,638) and 2023 (182,063 of 656,262), against 57–59% in the public sector (India TB Report 2023, p.252; India TB Report 2024, Annex 4.7, p.231). Unnotified private courses are probably confirmed even less often. Second, a multi-country model of routine TB diagnosis estimated that 69.7% (66.4–73.0%) of notified diagnoses in low- and middle-income countries in 2023 were true TB, with most false positives arising from clinical diagnosis ([van Lieshout Titan 2026](https://doi.org/10.1038/s41591-025-04097-5)). They cite an Indian estimate as low as 62% ([Shewade 2021](https://doi.org/10.1016/j.ijtb.2020.09.012)). From their global totals (4.72 million true-positive diagnoses; 4.21 million bacteriologically confirmed and 2.56 million clinically diagnosed notifications; clinical diagnosis giving about one-fifth of true positives), this review derives a true-TB proportion of about 0.37 for clinical diagnoses and 0.90 for confirmed diagnoses. Applied to the private confirmation rates, this gives about 0.45 for private notifications in 2018 and 0.52 in 2022–23, and about 0.37–0.45 for unnotified courses if 0–16% are confirmed. Third, in a standardised-patient study about one in five private providers prescribed TB treatment on the basis of an abnormal chest radiograph alone (Svadzian 2023). These figures rest on global averages and an assumed 25% TB prevalence among people evaluated, and private clinical diagnosis may be less specific than average. The range used, 30–60%, is therefore deliberately broad; its midpoint, 0.45, matches the centre of this evidence.

A Monte Carlo over these uniform ranges gives a median and 95% interval for each year.

**Results by year.** Unnotified private courses made up a little over half of all true-TB courses until 2015 (0.55), and about 0.27 by 2019. In absolute terms they fell from about 1.8–2.0 million a year (median) in 2010–2015 to about 0.9 million in 2019. Over the same period, the proportion of private true-TB courses that were notified rose from about 9% in 2014–2015 to 44% in 2019. The 2019 value depends most on the proportion of notified patients buying their own drugs, the least measured input. The rises in P in 2013 and 2020 reflect dips in total notifications, not changes in private treatment.

Two tables set out the calculation. Table A converts drug sales to unnotified true-TB courses for 2010–2019, the years with sales data. Table B relates those courses to notifications for 2010–2024. Values are Monte Carlo medians with 95% intervals. The row under each header gives the source of each column, or how it is calculated from earlier columns. Because each column is a median, columns combine only approximately. Courses are counts of courses of average length, not the number completed or the number of people.

**Table A. Unnotified private true-TB courses from drug sales, 2010–2019**

| Year | (1) Private notifications | (2) Proportion of (1) buying own drugs | (3) Patient-months used by notified private patients, millions | (4) Private patient-months, millions | (5) All private courses on private drugs, millions | (6) Unnotified private patient-months, millions | (7) Unnotified private courses, all diagnoses, millions | (8) Unnotified private true-TB courses, millions |
|---|---|---|---|---|---|---|---|---|
| *Source or calculation* | *Data (WHO public-private mix)* | *Assumption: 100% until 2015, falling linearly to 30–90% in 2019* | *(1) × (2) × 4–6 months per patient* | *Data: drug sales (2013–2019 with an assumed ±7% uncertainty; † see note)* | *(4) ÷ course length (2–6 months); unadjusted* | *(4) − (3)* | *(6) ÷ course length (2–6 months)* | *(7) × true-TB proportion (30–60%)* |
| 2010 | 35,025 | 100% | 0.18 (0.14–0.21) | 16.2 (14.0–18.4)† | 4.07 (2.58–7.92) | 16.1 (13.9–18.3) | 4.02 (2.55–7.84) | 1.81 (0.94–3.91) |
| 2011 | 3,970 | 100% | 0.02 (0.02–0.02) | 16.2 (14.0–18.4)† | 4.06 (2.58–7.94) | 16.2 (14.0–18.4) | 4.05 (2.58–7.93) | 1.82 (0.95–3.95) |
| 2012 | 3,533 | 100% | 0.02 (0.01–0.02) | 16.2 (14.0–18.4)† | 4.06 (2.58–7.92) | 16.2 (14.0–18.4) | 4.06 (2.58–7.91) | 1.83 (0.95–3.94) |
| 2013 | 85,439 | 100% | 0.43 (0.35–0.51) | 18.1 (15.8–20.8) | 4.54 (2.94–8.77) | 17.7 (15.4–20.4) | 4.43 (2.87–8.57) | 1.99 (1.04–4.30) |
| 2014 | 194,992 | 100% | 0.97 (0.79–1.16) | 17.8 (15.5–20.4) | 4.46 (2.89–8.60) | 16.8 (14.5–19.4) | 4.22 (2.72–8.15) | 1.90 (0.99–4.09) |
| 2015 | 184,802 | 100% | 0.92 (0.75–1.10) | 17.6 (15.3–20.2) | 4.41 (2.86–8.51) | 16.7 (14.4–19.3) | 4.18 (2.70–8.08) | 1.88 (0.99–4.06) |
| 2016 | 330,186 | 90% (83–97%) | 1.48 (1.16–1.83) | 16.8 (14.7–19.3) | 4.22 (2.73–8.13) | 15.3 (13.1–17.8) | 3.84 (2.47–7.44) | 1.73 (0.90–3.72) |
| 2017 | 400,113 | 80% (66–94%) | 1.58 (1.15–2.12) | 12.7 (11.1–14.5) | 3.18 (2.06–6.13) | 11.1 (9.4–13.0) | 2.78 (1.77–5.40) | 1.25 (0.65–2.70) |
| 2018 | 542,527 | 70% (49–91%) | 1.87 (1.19–2.74) | 11.8 (10.3–13.5) | 2.96 (1.92–5.71) | 9.9 (8.2–11.8) | 2.49 (1.56–4.86) | 1.12 (0.58–2.43) |
| 2019 | 678,895 | 60% (31–89%) | 2.01 (1.00–3.29) | 9.8 (8.5–11.2) | 2.45 (1.59–4.74) | 7.8 (6.0–9.6) | 1.95 (1.17–3.88) | 0.87 (0.44–1.92) |

† 2008–09 volume (Wells 2011), carried forward as constant.

**Table B. Unnotified private courses relative to notifications, 2010–2024**

| Year | (9) Total notifications | (10) Private notifications | (11) Unnotified private true-TB courses, millions | (12) P: unnotified private true-TB courses per notified course | (13) u: unnotified proportion of all true-TB courses | (14) u from the three-value prior | (15) Proportion of private courses notified |
|---|---|---|---|---|---|---|---|
| *Source or calculation* | *Data (WHO)* | *Data (WHO public-private mix); same as (1)* | *(8) for 2010–2019; extrapolated for 2020–2024* | *(11) ÷ (9)* | *(12) ÷ (1 + (12))* | *Prior: constant at the 2010–2015 mean of (13), linear to the 2019 and 2024 values of (13)* | *(10) ÷ [(10) + (11)]* |
| 2010 | 1,522,147 | 35,025 | 1.81 (0.94–3.91) | 1.19 (0.62–2.57) | 0.54 | 0.55 | 2% |
| 2011 | 1,515,872 | 3,970 | 1.82 (0.95–3.95) | 1.20 (0.63–2.60) | 0.55 | 0.55 | 0% |
| 2012 | 1,467,585 | 3,533 | 1.83 (0.95–3.94) | 1.25 (0.65–2.69) | 0.55 | 0.55 | 0% |
| 2013 | 1,415,617 | 85,439 | 1.99 (1.04–4.30) | 1.41 (0.74–3.04) | 0.58 | 0.55 | 4% |
| 2014 | 1,683,915 | 194,992 | 1.90 (0.99–4.09) | 1.13 (0.59–2.43) | 0.53 | 0.55 | 9% |
| 2015 | 1,740,435 | 184,802 | 1.88 (0.99–4.06) | 1.08 (0.57–2.33) | 0.52 | 0.55 | 9% |
| 2016 | 1,936,158 | 330,186 | 1.73 (0.90–3.72) | 0.89 (0.47–1.92) | 0.47 | 0.48 | 16% |
| 2017 | 1,740,116 | 400,113 | 1.25 (0.65–2.70) | 0.72 (0.37–1.55) | 0.42 | 0.41 | 24% |
| 2018 | 2,102,828 | 542,527 | 1.12 (0.58–2.43) | 0.53 (0.28–1.15) | 0.35 | 0.34 | 33% |
| 2019 | 2,404,815 | 678,895 | 0.87 (0.44–1.92) | 0.36 (0.18–0.80) | 0.27 | 0.27 | 44% |
| 2020 | 1,812,643 | 559,923 | 0.90 (0.49–1.90)* | 0.50 (0.27–1.05)* | 0.33* | 0.23* | 38%* |
| 2021 | 2,116,976 | 693,660 | 0.72 (0.31–1.69)* | 0.34 (0.15–0.80)* | 0.25* | 0.20* | 49%* |
| 2022 | 2,402,024 | 809,484 | 0.56 (0.14–1.51)* | 0.23 (0.06–0.63)* | 0.19* | 0.17* | 59%* |
| 2023 | 2,517,810 | 933,494 | 0.40 (0.00–1.34)* | 0.16 (0.00–0.53)* | 0.14* | 0.14* | 70%* |
| 2024 | 2,618,244 | 956,417 | 0.32 (0.00–1.26)* | 0.12 (0.00–0.48)* | 0.11* | 0.11* | 75%* |

\* Assumed, not data: no sales data after 2019. These values assume all privately managed true-TB treatment (unnotified courses plus 85% of private notifications) declines by 0–10% a year from its 2019 level.

**National prevalence survey (2019–21).** The survey interviewed about 322,000 adults (aged 15 and over) in a national sample and asked whether they were on TB treatment and in which sector (ICMR National TB Prevalence Survey report, Table 29 and Annexure 9.3). It gives two comparisons with notifications, and both suggest less unnotified private treatment than drug sales do:

- *Proportion of people on treatment who were in private care.* 164 of 577 adults on treatment (28.4%; 95% CI 24.9–32.2%) were in private care. This is close to the proportion of 2019–21 notifications from the private sector (30.5%). If unnotified private courses were common, people on them would raise the private proportion on treatment above the private proportion of notifications. Taken at face value, the survey allows P of at most about 0.05, even allowing generously for sampling error, if notified and unnotified courses last equally long. Shorter unnotified courses would loosen this bound, because people on them spend less time on treatment.
- *Number of people on treatment.* The survey reports the proportion of interviewed adults currently on treatment as a quality indicator (0.2%, against an expected 0.2–0.3%), but does not estimate a national number. This review made a crude national extrapolation: 577 adults on treatment among about 322,600 interviewed (estimated as 91% of 354,541 eligible) is 0.18%, and applying that to India's adult population (about 1.03 billion, from WHO population estimates and World Bank age structure) gives about 1.85 million adults on treatment. This ignores the survey's sampling weights and cluster design. Notifications imply about 0.94 million, assuming 94% of the 1.99 million adult notifications a year (2019–21 average) start treatment and each spends 6 months on it. The survey therefore finds about twice as many people on treatment as notifications imply. If the private part of this excess (about 0.24 million person-years) were all unnotified courses of 4–6 months, P would be 0.23–0.34. But the excess is similar in both sectors: 2.0 times the implied number in the public sector and 1.8 times in the private sector. The public sector has no unnotified treatment, so the excess more likely reflects something common to both sectors. Examples are treatment lasting longer than 6 months (retreatment and drug-resistant TB regimens) or people reporting a course they had recently finished. On this reading, too, the survey points to little unnotified private treatment.

The survey thus conflicts with drug sales, which give P = 0.36 (0.18–0.80) for 2019. Either estimate could be biased. The survey's sector is self-reported, so private patients on programme drugs may be counted as private, and private care supported by the programme as public. The drug-sales estimates rest on assumed course length and true-TB proportion. Neither survey comparison is used as a calibration target. The number on treatment depends on a crude national extrapolation, on treatment lasting longer than 6 months, on reporting of recently finished courses and on survey timing during COVID-19, none of which the model represents; the excess is also similar in both sectors, so it says little about unnotified private treatment. The proportion of people on treatment in private care is also a poor target. The sector is self-reported; the sample is small (164 of 577; 95% CI 24.9–32.2%, before allowing for clustering); and the quantity reflects the number of unnotified courses times their unknown duration, so fitting it would mainly constrain unnotified course length. If the model cannot reconcile it with the drug-sales prior, a target would pull other parameters to close the gap. It is nonetheless the only population-based measure of private treatment in this period, so the model's proportion of people on treatment in private care is reported as an output for comparison with the survey's 28.4%. A large mismatch then remains visible without driving the fit. The two survey comparisons stand as evidence that the drug-sales prior may be too high.

**Other checks.**

- *Survey in 30 low-detection districts (2011), higher than drug sales.* 46% of people on treatment were treated outside the programme, and 36% were paying private patients ([Satyanarayana 2011](https://doi.org/10.1371/journal.pone.0024160)). This was before private notification grew, in districts chosen for low case detection.
- *India's national burden model.* [Mandal 2023](https://doi.org/10.4103/ijcm.ijcm_160_23) treats private notifications as a lower bound on private treatment starts, because the proportion of private providers who notify is uncertain.
- *Rajasthan (2021–23), much higher.* Estimated missed private notifications were about 7 times reported ones ([Gupta 2025](https://doi.org/10.5588/pha.25.0033)). The conversion from drug packs to people is not described and the rate is implausibly high, so this is treated as an outlier.

No national patient-pathway or inventory study for India was found.

**From yearly estimates to the prior.** The three prior parameters summarise the yearly drug-sales estimates:

- u_pre (0.55) is the mean of the 2010–2015 medians. Its range (0.39–0.72) is the mean of their 95% intervals, which barely change from year to year.
- The 2015–2019 ratio (0.49) takes u from 0.55 to the 2019 median of 0.27. Its range (0.25–0.7) is a judgement spanning the 44% fall in drug sales and the further fall from more private patients being notified.
- The 2019–2024 ratio (0.41) reproduces the assumed post-2019 decline. Its range of 0–1 is a judgement.

### Private-sector outcomes

The excess risk in unsupported private care comes mainly from people stopping treatment. Old and small sources put treatment success at about 51% for private care outside DOTS in Delhi ([Floyd 2006](https://doi.org/10.2471/blt.05.024109); figure not checked against the full text). A Kerala cohort on private regimens had 71.6% success with 20–23% loss to follow-up ([Kunoor 2019](https://doi.org/10.4103/ejcdt.ejcdt_95_18), abstract only). Prescribing is poor. Only 6 of 106 Mumbai practitioners wrote a correct regimen ([Udwadia 2010](https://doi.org/10.1371/journal.pone.0012023)), though the main error was over-treatment: only 8 of 106 prescriptions were shorter than 6 months. Standardised patients were managed correctly in 21% of visits in Delhi ([Das 2015](https://doi.org/10.1016/s1473-3099%2815%2900077-8)) and 35% in Mumbai and Patna ([Kwan 2018](https://doi.org/10.1371/journal.pmed.1002653)).

Supported private care performs close to the public sector. Of notified private patients in 2018, 71% were treated successfully, 5% were lost to follow-up, 2% died and 19% were not evaluated, against 83%, 4%, 4% and 3% in the public sector (India TB Report 2020, p.17). In the PPIA cohorts, self-reported re-treatment by 24 months was 3.6% in Patna and 1.9% in Mumbai ([Huddart 2021a](https://doi.org/10.1371/journal.pone.0249225); [Huddart 2021b](https://doi.org/10.5588/ijtld.21.0266)). Adherence was weak, though: in Patna, 46% took less than 80% of doses. These are detected re-treatments among the 55–56% of patients reached, so they understate true recurrence. Public cohorts with active sputum follow-up show 12-month recurrence of 10.9–13% after successful treatment ([Velayutham 2018](https://doi.org/10.1371/journal.pone.0200150)). Relapse within 18 months was 12% overall: 20% with irregular intake against 9% with regular intake ([Thomas 2005](https://pubmed.ncbi.nlm.nih.gov/15875929/), abstract).

**Construction of r (2-year horizon).** r = F + L × u_L + NE × v + S × R2. Deaths are excluded. The terms are proportions of people starting treatment:

- F: treatment failure (every failure counts as a return);
- L: loss to follow-up, with u_L (0.5; range 0.3–0.8) the proportion of those lost who are not cured;
- NE: not evaluated, with v = 0.25 the proportion of those who return;
- S: treatment success, with R2 the proportion recurring within 2 years after success.

Unsupported care: 0.03 + 0.32 × 0.5 + 0.58 × 0.15 = 0.277. Notified private care in 2018: 0.010 + 0.050 × 0.5 + 0.186 × 0.25 + 0.707 × 0.10 = 0.152. Public care in 2018: 0.138. The Velayutham cohort: 0.195. No Indian source was found for u_L, so it is an explicit assumption, and it is the input that changes r most.

**Checks against the model.** Two checks are needed before these values are used.

- *Unnotified treatment must not do better than notified treatment.* In model runs at parameter sets that fit the treatment-outcome targets, about 0.15 (5–95%: 0.10–0.22) of notified treatment starts return to TB, over 2015–2019. The lower end of the prior for unsupported private care (0.13) overlaps this range. Unnotified courses should therefore be parameterised relative to notified ones (for example, the notified value plus a non-negative excess, or a quality parameter that can only worsen outcomes), so that no parameter set gives unnotified courses better outcomes.
- *The model's relapse target must agree with the relapse evidence here.* The studies above report recurrence of 10.9–13% within 12 months after successful treatment (Velayutham 2018) and 12% within 18 months after cure (9% with regular intake; Thomas 2005). The model's relapse-within-12-months target has a mean of 7.1% (95% interval 2.7–13.5%), and in the runs above relapse returns about 0.10 (0.05–0.15) of treatment starts to TB. Before comparing, the denominators (treatment starts, cures or successful completions), follow-up periods and definitions (bacteriological recurrence or re-notification; relapse only or relapse plus reinfection) should be aligned. If the model's relapse is lower than this evidence, the public-sector r used here (0.14–0.20) is too high relative to the model, and the excess for private care should be judged against the model's value rather than these figures.

### Recording of private courses as previous treatment

By rule, private courses count. WHO 2013 (Section A.1.2, p.4) and India's Technical and Operational Guidelines 2016 (Ch.4, p.30) both define previously treated as at least one month of anti-TB drugs in the past. The treatment card (Guidelines Annexure 15C, p.214) records months of previous treatment, the previous regimen, and the source (public or private). The medical officer asks about past treatment and reviews any records the patient brings, so for private courses history is largely self-reported.

Private courses are recorded in large numbers, but incompletely. In a national sample of 1,712 retreatment registrations in 2010, 44% (38–50%) had their most recent course outside the programme ([Sachdeva 2011](https://doi.org/10.1371/journal.pone.0022061), Tables 1–2). By registration type, the proportion with the most recent course outside the programme was:

- 64% for treatment after default;
- 59% for "others";
- 22% for relapse;
- 6% for failure.

Under-recording is substantial. Of 521 smear-positive patients registered as new, 11% reported at least a month of earlier treatment at a home interview ([Shewade 2019](https://doi.org/10.12688/f1000research.18353.2)). Few private notifications are recorded as previously treated: an estimated 3.4% nationally in 2019, and 5.2% in West Bengal in 2018 ([Sharma 2021](https://doi.org/10.4081/monaldi.2021.1555)). The national 3.4% is derived from two India TB Report tables with different denominators, so it is provisional. The field definitions in Ni-kshay, India's online notification system, were not reviewed.

### Direct measures of the private contribution

Two sources measure how many previously treated people had their last course in the private sector. Both can be compared with what the priors in this review imply. The comparisons use a first-order calculation with the priors' central values and ranges:

- P (lognormal, median 1.19 and 95% interval 0.62–2.57 for 2010; median 0.87 for courses in 2014–2018);
- r for unsupported private care (0.27, 0.13–0.45), and about 0.15 (0.10–0.22) for notified courses, from the model;
- q (0.5, 0.3–0.8) for private returns and 0.6–0.9 for public returns;
- g = 0.62;
- private notifications making up 12–26% of notifications in 2014–2018.

The calculation ignores differences in survival between sectors.

**Programme registers, 2010 (consistent with the priors).** In a national sample of 1,712 retreatment registrations in 2010, 44% (38–50%) had their most recent course outside the programme ([Sachdeva 2011](https://doi.org/10.1371/journal.pone.0022061)). Extrapolated nationally, this is 128,907 of 292,972 retreatment registrations, or 8.5% of all 1,522,147 notifications. This quantity, the number of people notified as previously treated after a course outside the programme per notification, is what the first-order check P × r × g × q predicts. The priors imply 9.2% (90% interval 3.3–22.7%), so the observed 8.5% sits at the centre of the prior. The priors also imply that 57% (31–78%) of retreatment registrations followed a non-programme course, against 44% observed. All retreatment registrations amount to 16% (10–30%) of notifications, against 19.2% observed. Two caveats apply. "Outside the programme" includes some public treatment outside DOTS, and the source of the last course was recorded from the patient's account.

**Prevalence survey, 2019–21 (not consistent with the priors).** Among 381 people found with recurrent TB, 83 (21.8%) reported past private care ([Giridharan 2023](https://doi.org/10.1371/journal.pone.0294254)). Among all 7,056 participants who reported past TB treatment, 2,055 (29.1%) reported private care (survey report, Table 28).

- *Proportion of past treatment that was private.* The priors imply that private courses made up 57% (90% interval 43–70%) of true-TB courses in 2014–2018, or 73% (58–84%) of all courses if people treated without TB are included. The survey's 29.1% lies well below both ranges.
- *Proportion of recurrent TB after private care.* Because private courses are both more common and more likely to end in a return to TB, the priors imply that 68% (48–83%) of recurrent TB follows a private course. The survey's 21.8% lies far below this range.

The survey therefore implies a much smaller private contribution than either drug sales or the 2010 registers, in the same direction as the survey's other comparisons (see "National prevalence survey (2019–21)"). Several explanations could each account for part of the difference:

- *Survey reporting.* People treated privately may not know or report that they were treated for TB, or may report the sector of a later programme course. Private patients given programme drugs may report public care.
- *Survivorship.* People treated privately may be more likely to have died before the survey.
- *Drug-sales estimates too high.* This would follow if private courses are longer or less often for true TB than assumed.
- *r for private care lower than the prior.*

The two direct measures cannot both be right under the same assumptions. The registers record what patients reported to a medical officer at re-registration, while the survey records self-report in a household interview nine to eleven years later. The registers are closer to the quantity the model needs: previously treated notifications. The survey is more recent. The conflict is not resolved here; it is a reason to keep the priors on P and r broad, and to report the model's private proportion of people on treatment against the survey as an output.

### Treatment before DOTS

Treatment before DOTS was poor, but its effect on 2019 is small. Monitoring by India's National Tuberculosis Institute found documented completion in 28–35% of patients on conventional regimens and 52–59% on short-course regimens, with outcomes documented for fewer than a quarter of patients (Unnikrishnan & Jagannatha 2001, NTI Bulletin 37, p.12). The excess rate of recurrence declines with time since treatment. In China it fell from 1.14 per 100 person-years in year 1 to 0.06 in year 17 ([Li 2024](https://doi.org/10.1001/jamanetworkopen.2024.27266)). In São Paulo it was 767.5 per 100,000 person-years beyond 5 years ([Lepka de Lima 2025](https://doi.org/10.1101/2025.11.20.25340642), preprint, Table 2). A cohort calculation gives about 2,500 (500–13,000) previously treated notifications in 2019 from pre-DOTS treatment, or 0.1 percentage point (0.02–0.54). This is too small to need a model parameter, so no prior is proposed for it.

## Notification of returns in the hand calculations (g)

g is not a model input. It appears only in three hand calculations in this review: the first-order check (P × r × g × q), the competing-risks table below, and the comparisons of the direct measures with the priors. Once unnotified treatment is in the model, whether returns are notified follows from the notified and unnotified treatment rates, TB death and self-cure, and g is not needed.

**Calculation of g.** The model has no private sector, so g is measured on returns after the model's notified courses and borrowed for private returns. It is calculated from model runs at the 56 parameter sets that meet all three treatment-outcome targets. Over 2015–2019:

g = (previously treated treatment starts − immediate restarts after recorded failure) ÷ (relapses + hidden failures + losses to follow-up without cure)

The median across the 56 runs is 0.62 (5–95%: 0.55–0.71).

Recorded failures are left out of both numerator and denominator. The model restarts them at once, so they are notified by construction. A private failure is not detected and restarted by the programme; it behaves like a hidden failure and has to be found again. Including recorded failures changes g very little (0.64 against 0.62), because they are only 0.5% of treatment starts.

g is a ratio of flows within one period, not the outcome of a cohort followed forward. Its numerator also includes previously treated starts from new disease after cure and from repeat returns.

**Overstatement from borrowing g.** Once unnotified treatment exists, it is a competing route out of symptomatic TB for every return, public or private. Some returns are treated without notification instead of being notified, so g falls for everyone. People returning after a private course may also be more likely than others to go back to private care, which lowers g further for them.

A simple competing-risks version holds the model's current notified treatment rate fixed. Let k = (death + self-cure rate) ÷ notified treatment rate = 1/g − 1 = 0.61. Let m be the rate ratio for unnotified treatment, comparing people returning after a private course with an average person. Then:

- g for private returns = 1/(1 + mP + k);
- g for public returns = 1/(1 + P/m + k).

The table uses P = 0.36 (2019) and P = 0.9 (the 2014–2018 average), and assumes r = 0.27, q = 0.5 and a previously treated proportion from public courses alone of 11%:

| P | m | g, private returns | g, public returns | Rise from private returns (percentage points) | Previously treated proportion from public courses (%) | Net change in previously treated proportion (percentage points) |
|---|---|---|---|---|---|---|
| 0.36 | 1 | 0.51 | 0.51 | 2.5 | 9.0 | +0.5 |
| 0.36 | 2 | 0.43 | 0.56 | 2.1 | 9.9 | +1.0 |
| 0.36 | 4 | 0.33 | 0.59 | 1.6 | 10.4 | +1.0 |
| 0.9 | 1 | 0.40 | 0.40 | 4.8 | 7.1 | +0.9 |
| 0.9 | 2 | 0.29 | 0.49 | 3.6 | 8.6 | +1.2 |
| 0.9 | 4 | 0.19 | 0.55 | 2.3 | 9.6 | +1.0 |

Holding the notified treatment rate fixed gives a pessimistic bound. Recalibrating to notifications would raise the rate, because unnotified treatment lowers prevalence, and that would recover part of the loss from public courses. A higher m changes the net effect little: it lowers g for private returns and raises it for public ones. No evidence on m was reviewed. It could be below 1, since free public care may draw people in after a private course fails. Sachdeva's breakdown shows that many private returns do reach notified care.

## Implications for the model

The priors table gives values for the parameters of unnotified private treatment. Beyond those, the evidence suggests five points for adding it to the model.

- **A quick test before full recalibration.** Add unnotified treatment at the central priors, recalibrate the notified treatment rate only, and see how far the previously treated proportion moves. This shows whether the net rise is nearer 1 or 7 percentage points before committing to the full build. In the full recalibration, compare fitted values with their priors: if the private sector cannot supply the missing percentage points, the fit may close the shortfall by distorting the notified treatment rate or natural history instead.
- **Recording of treatment history.** The model counts every notified start in someone with a previous course as previously treated; the 15.5% counts only those recorded as such, and recording misses many (see "Recording of private courses as previous treatment"). Before comparison with the data, the model's previously treated notifications should be multiplied by the recording probabilities in the priors table (q after a private course, q_pub after a public course). This changes only what is observed, not the disease dynamics. Applying q_pub alone lowers the model's comparable figure from 10–12.5% to about 6–11%, so the shortfall becomes about 4.5–9.5 percentage points.
- **Optional: sector of the last course.** Labelling the post-treatment states that feed returns (relapse risk after cure, hidden failure, loss to follow-up without cure) by the sector of the last course allows two things. First, people returning after a private course can be made more likely to return to private care, with an unnotified proportion of u(t) + ρ(1 − u(t)), where ρ is between 0 and 1. No evidence on ρ was reviewed. Second, the model can output the proportion of recorded previously treated notifications whose last course was private, for calibration against 44% (38–50%) in 2010 (Sachdeva 2011). That target fixes how returns divide between the sectors, which the previously treated proportion alone cannot; it does not separate r from q, which enter as a product.
- **Loss to follow-up and course length, if modelled explicitly.** This probably does not matter unless unnotified private treatment is modelled as explicit courses. If it is modelled as an immediate outcome, with a proportion r returning to TB, only r is needed. If it is modelled as courses, two points apply. First, most of the excess return to TB after unsupported private care comes from loss to follow-up (20–32%, against 4–6% for notified care), not from failure or relapse. Second, the average time on an unnotified course should match the course length used to convert drug sales to courses (2–6 months, median about 4). Giving unnotified courses the same 6-month length and loss to follow-up as notified courses would be inconsistent with P, which is inversely proportional to course length.
- **Prevalence-survey comparison as an output.** If the model represents time spent on unnotified treatment, report its proportion of people on treatment who are in private care, for comparison with the survey's 28.4%, but do not use it as a calibration target (see "National prevalence survey (2019–21)"). If unnotified treatment is modelled as an immediate outcome, without a duration, this comparison is not available.

## Limitations

- **Episodes, not patients.** Drug sales count patient-months, and converting them to courses depends on an assumed course length. One person may have several short courses.
- **True-TB proportion.** The 30–60% proportion of private diagnoses that are true TB rests on indirect evidence: confirmation rates and multi-country modelling, not a direct study of private patients.
- **Double counting.** Drug sales include notified private patients who buy their own drugs. They exclude private patients on programme drugs (about 20% in 2019).
- **Urban and supported cohorts.** PPIA, JEET and standardised-patient studies are urban. Rural private care is unmeasured.
- **Survivorship.** Survey and retrospective data count only people alive and reachable, which favours good outcomes. PPIA reached about 55% of patients, and those not reached adhered worse.
- **Self-reported sector.** In the prevalence survey, care supported by the programme may be reported as public, and private patients on programme drugs as private.
- **No unsupported cohort.** No Indian study follows unnotified private courses to their outcomes or recurrence.
- **First-order arithmetic.** The P × r × g × q check and the competing-risks table ignore the effect of unnotified treatment on transmission and prevalence.

## Not verified

- Floyd 2006's 51% treatment success outside DOTS (full text behind a bot check).
- Full outcome breakdowns for Kunoor 2019, Uplekar 1998 and Shibu 2020 (abstracts only).
- The IQVIA 2019 report and drug-sales data for 2020–2022. The IQVIA figure of 11.7 million patient-months for 2018 comes from a company blog.
- That the earlier sales series (Wells 2011, Arinaminpathy 2016) are IMS Health pharmacy-audit data; this was not checked against those papers' methods.
- The 1992 WHO/SIDA/Government of India programme review (secondary citations only, which disagree).
- Atre 2007's under-recording estimates (11–13%), seen only through citing papers.
- Ni-kshay user manuals and the National Strategic Plan 2017–25.
- Arinaminpathy 2019's values for 2014–15, read by eye from Figure 1A (±0.2 million patient-months).
- Shewade 2021's Indian estimate of 62% true TB among diagnoses, seen only as cited by van Lieshout Titan 2026.
- The 16% bacteriological confirmation of private notifications in 2018, seen only as cited by Svadzian 2023.
- The proportion of people lost to follow-up who are not cured (u_L); no Indian source was found.
- The assumption, used in the prevalence-survey comparison, that 94% of notified adults start treatment; no source was checked.

In the extraction table, "verified = yes" means checked against the text the reviewer could access. The access column shows where that was the abstract only (18 rows). The year-by-year P values and the WHO-derived proportions are this review's calculations from published inputs.
