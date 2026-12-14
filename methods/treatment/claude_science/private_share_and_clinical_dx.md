# Private-sector proportion of TB notifications and sector-specific clinical diagnosis in India, 2010–2024

*Supplementary appendix section. Data inputs for two model quantities: s(t), the proportion of notified TB cases notified by private providers in year t; and x_pub and x_priv, the proportion of each sector's notified cases diagnosed clinically rather than bacteriologically. Every extracted value, with its source, table and page, is in `private_share_and_clinical_dx_extraction.csv` (120 rows). Derived pulmonary values are in `x_pub_x_priv_derived.csv`.*

## Definitions and sources

**Private notifications** are TB cases notified to the national programme by private-sector facilities (clinics, hospitals, laboratories, and pharmacists). **Public notifications** are those notified by government facilities, including government facilities outside the national programme (for example, medical colleges and other ministries' hospitals).

**Clinically diagnosed** cases are started on a full course of treatment without a positive smear, culture or WHO-recommended rapid molecular test. Its complement, **bacteriologically confirmed** (called "microbiologically confirmed" in reports before 2021), uses the same definition in both sectors under national guidelines; no report defines it differently by sector.

Two sources were used:

- **WHO Global TB Programme data**, downloaded 14 December 2026: the notifications file (counts by case type, site and basis of diagnosis, all sectors combined) and the public–private mix file (`priv_new_dx`, private notifications, all forms).
- **India's national programme annual reports** (*TB India* 2015–2016; *India TB Report* 2018–2024), which give notifications by sector, and confirmation by sector for some years. Each report covers the previous calendar year. The 2021 report (2020 data) is a scanned image with no extractable text; *TB India 2017* (2016 data) was not found on the programme website; no report covering 2024 had been published.

Page numbers are the reports' printed page numbers, except where marked as PDF pages.

Neither source splits private notifications by site of disease (pulmonary or extrapulmonary) or by case type (new, relapse, other previously treated) nationally. Both s and x are therefore available for all forms only, and the consequences are set out below.

## Private proportion of notifications, s(t)

**Table 1. Private notifications and their proportion of all notifications, India, 2010–2024**

| Year | Private notifications (WHO) | s, all notifications (WHO) | s, new and relapse upper bound (WHO) | Private notifications (India TB Report) | s (India TB Report) | Suggested s |
|---|---|---|---|---|---|---|
| 2010 | 35,025 | 0.026 | 0.026 |  |  | **0.000** |
| 2011 | 3,970 | 0.003 | 0.003 |  |  | **0.000** |
| 2012 | 3,533 | 0.003 | 0.003 | 3,106 | 0.002 | **0.004** |
| 2013 | 85,439 | 0.060 | 0.069 | 38,596 | 0.027 | **0.027** |
| 2014 | 194,992 | 0.116 | 0.121 | 106,414 | 0.069 | **0.061** |
| 2015 | 184,802 | 0.106 | 0.111 | 184,802 |  | **0.107** |
| 2016 | 330,186 | 0.171 | 0.187 |  |  | **0.160** |
| 2017 | 400,113 | 0.230 | 0.243 | 383,784 | 0.210 | **0.211** |
| 2018 | 542,527 | 0.258 | 0.284 | 542,390 | 0.252 | **0.253** |
| 2019 | 678,895 | 0.282 | 0.314 | 678,895 | 0.282 | **0.283** |
| 2020 | 559,923 | 0.309 | 0.344 | 556,582 | 0.310 | **0.302** |
| 2021 | 693,660 | 0.328 | 0.353 | 689,129 | 0.323 | **0.314** |
| 2022 | 809,484 | 0.337 | 0.359 | 733,694 | 0.303 | **0.321** |
| 2023 | 933,494 | 0.371 | 0.392 | 844,379 | 0.331 | **0.325** |
| 2024 | 956,417 | 0.365 | 0.383 |  |  | **0.327** |

*WHO lower bound: private ÷ all notifications (new, relapse, unknown history and other previously treated). WHO upper bound: private ÷ new and relapse notifications, which treats every private notification as new or relapse. Before 2013, WHO did not report other previously treated cases separately, so both columns use new and relapse notifications. India TB Report columns: private ÷ (public + private), by the facility that diagnosed the patient. Blank: not available. The 2020 India TB Report value (556,582; 31%) is from Table 2 of a 2023 review in* Tropical Medicine and Infectious Disease *(8:265), which cites the 2021 report. Suggested s: see the next section.*

The rows behind this table are in `private_share_and_clinical_dx_extraction.csv`; the suggested values are in `x_pub_x_priv_derived.csv`.

**Start of private notification.** TB became notifiable in India by government order on 7 May 2012, and private facilities could register in Ni-kshay, the national online notification system, from then on (*TB India 2015*, PDF p.53; *TB India 2013*, PDF p.104). The national programme counted 3,106 private notifications in 2012, 38,596 in 2013 and 106,414 in 2014 (*TB India 2015*, Table 1, p.56). WHO's earlier values (35,025 in 2010; 3,970 in 2011; 3,533 in 2012) predate the order and measure something else: patients referred by private providers into the public programme, who were notified as public cases. **s should therefore be set to zero up to 2011 and treated as effectively zero (under 0.3%) in 2012.** WHO's low 2011–2012 counts are not errors in the sense the earlier review suspected; they are consistent with the programme's own 2012 figure.

**Agreement between sources.** The two sources agree exactly in 2015 (184,802) and 2019 (678,895) and within 1% in 2018, 2020 and 2021. They disagree in three periods:

- *2013–2014:* WHO's private counts are roughly double the programme's (85,439 against 38,596; 194,992 against 106,414). The programme figures come from Ni-kshay's private-facility module; the source of WHO's higher figures is not documented.
- *2017:* WHO reports 400,113 against the programme's 383,784 (4% higher).
- *2022–2023:* WHO reports 809,484 and 933,494 against the programme's 733,694 and 844,379 (10–11% higher), while WHO's total notifications are 1% lower than the programme's. The programme's sector counts are explicitly by diagnosing facility; the basis of WHO's count is not stated.

The resulting s differs by up to 4 percentage points (2023: 0.371 WHO, 0.331 programme).

**Case type and site.** The model's targets are pulmonary new and relapse cases. Private notifications are mostly new cases: about 3–5% are recorded as previously treated, against about 13% of public notifications (earlier review). The private proportion of new and relapse notifications therefore lies close to the WHO upper bound in Table 1 (for 2019: 0.282 of all notifications; at most 0.314 of new and relapse). No national source gives the private proportion of pulmonary notifications. If private notifications contain a higher proportion of extrapulmonary cases than public ones, s for pulmonary cases would be lower than the all-forms value; no data were found to say which direction applies.

### Suggested s(t)

The last column of Table 1 gives the suggested values. They were built in two steps:

1. **Programme series with gaps filled:** programme values for 2012–2014 and 2017–2023. The gap years use WHO values: 2015 as reported (the two sources give the same private count, 184,802, but the programme published no total); 2016 and 2024 scaled by the ratio of programme to WHO s in the nearest year with both (0.91 in 2017; 0.89 in 2023). This gives 0.106 in 2015, 0.156 in 2016 and 0.326 in 2024.
2. **Smoothing:** a logistic curve that starts at zero when notification became mandatory (7 May 2012, t_s = 2012.35):

   s(t) = K · [L(t) − L(t_s)] / [1 − L(t_s)] for t ≥ t_s, and s(t) = 0 before, where L(t) = 1 / (1 + exp(−r(t − t0))).

   Each year's suggested value is the curve's average over that calendar year, and K, r and t0 were fitted by least squares to the series in step 1, 2012–2024: K = 0.330, r = 0.595 per year, t0 = 2016.3. s is therefore exactly zero up to 2011, with no separate rule for the years before notification.

The curve departs from the series in step 1 by at most 0.018 (2022, where the programme value dips to 0.303) and by 0.009 or less in every other year. A logistic curve was chosen because private notification rose steeply after 2014 and then levelled off near one-third. Smoothing removes year-to-year noise that comes from switching sources and from the 2022 dip, which has no known cause. The curve approaches 0.330, so it assumes no further rise after 2024. WHO's values also stayed level in 2023–2024 (0.371 and 0.365), so this is consistent with the data available.

The WHO–programme difference (0–4 percentage points from 2017) is a reasonable width for uncertainty in s. For new and relapse cases only, s would be about 2–3.5 percentage points higher than for all notifications from 2016 (compare the two WHO columns of Table 1).

## Clinically diagnosed proportion by sector, x_pub and x_priv

### Data available by sector

**Table 2. Proportion of notified cases clinically diagnosed, by sector, India (all forms)**

| Year | Public | Private | All sectors | Denominator | Source |
|---|---|---|---|---|---|
| 2017 | 39% | — | — | Public notifications | India TB Report 2018, Annexure 1a, p.108 |
| 2018 | 43.6% (682,695 of 1,566,623) | 84.0% (405,619 of 482,894) | 53.1% | Patients started on first-line treatment for drug-susceptible TB | India TB Report 2020, Tables 3.1 and 3.3, pp.196–201 |
| 2019 | — | — | 51.2% | Notifications | India TB Report 2020, Table 1.3, p.181 |
| 2020 | 45.8% (584,710 of 1,275,823) | 80.3% (381,946 of 475,614) | — | Patients started on first-line treatment for drug-susceptible TB | India TB Report 2022, Tables 3.1–3.2, pp.176–178 |
| 2021 | — | — | 55.1% | Notifications | India TB Report 2022, Table 1.3, p.156 |
| 2022 | 41% | 72% | 49% | Notifications, by facility after transfer | India TB Report 2023, Annex 4.7, pp.251–252 |
| 2023 | 42.6% (790,404 of 1,853,274) | 72.3% (474,199 of 656,262) | 45.4% | Notifications, by facility after transfer (sector columns); by diagnosing facility (all sectors) | India TB Report 2024, Annex 4.7, pp.229–231; Table 1.3, pp.158–159 |

*Clinically diagnosed = 1 − bacteriologically confirmed. The 2018 private value is derived: confirmed in all sectors (961,203) minus confirmed in the public sector (883,928), divided by the private cohort. It matches the 16% confirmation rate cited for 2018 private notifications by Svadzian 2023. Supported private programmes report similar pulmonary values: 66% and 72% clinically diagnosed among pulmonary private notifications in Patna in 2017 and 2018 (India TB Report 2018, p.49; 2019, p.119).*

Three features of these data matter for the model:

1. **All forms only.** Every sector-specific value includes extrapulmonary cases, which are mostly clinically diagnosed. Nationally in 2023, 45.4% of all notifications were clinically diagnosed but only 37.8% of pulmonary new and relapse notifications (WHO). All-forms values therefore overstate the pulmonary x in both sectors.
2. **Three different denominators.** The 2018 and 2020 values are for patients started on first-line treatment for drug-susceptible TB (the outcome cohort), which excludes drug-resistant TB and patients never started on treatment. The 2022–2023 values count patients at the facility where they are currently treated. About 182,000 privately diagnosed patients in 2023 (844,379 by diagnosing facility; 662,568 by current facility, India TB Report 2024, Table 1.4, pp.160–161) were transferred to public facilities and are counted there. If those transferred had confirmation rates between 0% and 100%, the private clinically diagnosed proportion by diagnosing facility would lie between about 56% and 78%; if their confirmation rate matched the public sector's (57%), it would be about 66%. Mixing of this kind narrows the apparent gap between sectors in 2022–2023.
3. **Coverage.** Private-sector values exist for 2018, 2020, 2022 and 2023 only. None exist for 2017, the year private notifications first exceeded 20% of the total, or for 2019, 2021 and 2024.

### Derivation of pulmonary x_pub and x_priv

Because sector values are for all forms and use mixed denominators, they were not used as x directly. Instead, the gap between sectors was carried over as an odds ratio, and the level was fixed to WHO's national value for pulmonary new and relapse cases. For each year:

x_national(t) = s(t) · x_priv(t) + (1 − s(t)) · x_pub(t), with odds(x_priv) = OR(t) · odds(x_pub)

where x_national is the WHO clinically diagnosed proportion of pulmonary new and relapse notifications and s is the suggested s(t) from Table 1, so that the same s is used here as in the model. OR, the odds ratio of clinical diagnosis in private against public notifications, was 6.8 in 2018, 4.8 in 2020, 3.7 in 2022 and 3.5 in 2023 (Table 2). It was held at the 2018 value before 2018, interpolated linearly between data years, and held at the 2023 value in 2024. The range in Table 3 uses the lowest (2023) and highest (2018) odds ratios in every year. Using WHO's s in place of the suggested s changes x_pub and x_priv by at most 0.025. An odds ratio was used instead of a difference because it is less affected by the mix of extrapulmonary cases, though not unaffected.

Before 2013, private notification was negligible, so x_pub equals the national value: new smear-negative ÷ (new smear-positive + new smear-negative + relapse), relapse then being smear-positive by definition.

**Table 3. Clinically diagnosed proportion of pulmonary new and relapse notifications, by sector (derived)**

| Year | National x (WHO, pulmonary new and relapse) | Suggested s | x_pub | x_priv | x_pub range | x_priv range |
|---|---|---|---|---|---|---|
| 2010 | 0.331 | 0.000 | 0.331 | — | — | — |
| 2011 | 0.311 | 0.000 | 0.311 | — | — | — |
| 2012 | 0.301 | 0.004 | 0.301 | — | — | — |
| 2013 | 0.288 | 0.027 | 0.276 | 0.722 | 0.276–0.280 | 0.577–0.722 |
| 2014 | 0.341 | 0.061 | 0.314 | 0.757 | 0.314–0.323 | 0.625–0.757 |
| 2015 | 0.361 | 0.107 | 0.313 | 0.756 | 0.313–0.328 | 0.631–0.756 |
| 2016 | 0.374 | 0.160 | 0.303 | 0.747 | 0.303–0.325 | 0.628–0.747 |
| 2017 | 0.289 | 0.211 | 0.199 | 0.628 | 0.199–0.230 | 0.511–0.628 |
| 2018 | 0.435 | 0.253 | 0.323 | 0.765 | 0.323–0.358 | 0.662–0.765 |
| 2019 | 0.425 | 0.283 | 0.309 | 0.722 | 0.300–0.340 | 0.643–0.744 |
| 2020 | 0.456 | 0.302 | 0.343 | 0.716 | 0.322–0.364 | 0.667–0.764 |
| 2021 | 0.343 | 0.314 | 0.237 | 0.576 | 0.207–0.252 | 0.542–0.640 |
| 2022 | 0.357 | 0.321 | 0.254 | 0.573 | 0.217–0.263 | 0.555–0.653 |
| 2023 | 0.378 | 0.325 | 0.282 | 0.579 | 0.235–0.282 | 0.579–0.676 |
| 2024 | 0.367 | 0.327 | 0.271 | 0.565 | 0.224–0.271 | 0.565–0.662 |

The rows of this table are in `x_pub_x_priv_derived.csv`.

**Results.** Public-sector pulmonary cases were about 27–33% clinically diagnosed through 2016. After 2016 they were 20–34%. Private pulmonary cases were about 72–76% clinically diagnosed in 2013–2020 (63% in 2017; see the next paragraph), falling to about 57–58% in 2021–2024 as the gap between sectors narrowed. The fall in x_priv after 2020 rests on the 2022–2023 data, whose denominator (current facility) is likely to understate the gap between sectors (item 2 above). The upper end of the x_priv range (0.64–0.68 in 2021–2024) is therefore at least as plausible as the central value.

**Instability in the national series.** WHO's national value moves in steps that reflect reporting changes, and the derived x_pub and x_priv inherit them. Smoothing is therefore more useful for x than for s, which already follows a smooth curve. In 2017 it falls to 0.289 because clinically diagnosed relapse cases reported to WHO fell from 140,820 in 2016 to 9,271 in 2017. In 2018–2020 it rises to 0.43–0.46, then falls to 0.34–0.38 from 2021. If the model fits x through notification targets, it may be better to fit a smooth trend in x_national (and derive x_pub and x_priv from it as above) than these yearly values.

### Suggested priors: constant x_pub and x_priv

The yearly values in Table 3 vary mostly with reporting changes in the national series rather than with any trend in clinical diagnosis, so x_pub and x_priv are held constant over time in the model, with uncertainty expressed as prior ranges.

| Quantity | Central value | 95% prior range | Suggested distribution |
|---|---|---|---|
| x_pub: clinically diagnosed proportion of public pulmonary new and relapse notifications | 0.30 | 0.22–0.38 | Beta(36.7, 87.0) |
| x_priv: clinically diagnosed proportion of private pulmonary new and relapse notifications | 0.65 | 0.50–0.80 | Beta(24.3, 12.6) |

*Beta parameters were chosen so that the 2.5th and 97.5th percentiles match the range; their means are 0.297 and 0.658.*

The ranges rest on three lines of evidence:

- **Yearly derived values (Table 3), excluding 2017.** Central x_pub was 0.24–0.34 (median 0.31), and its range across both odds-ratio limits was 0.21–0.36. Central x_priv was 0.57–0.77 (median 0.72), and its range was 0.54–0.77. 2017 is left out because of the drop in reported clinically diagnosed relapse cases.
- **Constant values fitted to the national series.** Least squares fitting of x_national(t) = s(t)·x_priv + (1 − s(t))·x_pub to 2010–2024 (excluding 2017), with s(t) the suggested values, gives x_pub = 0.32 and x_priv = 0.57 (root mean squared error 0.034). The fitted odds ratio, 2.8, is below the 3.5–6.8 seen in the sector data (Table 2), so this fit sits at the low end for x_priv.
- **Direct private pulmonary data.** Supported private care in Patna recorded 66–72% of pulmonary private notifications as clinically diagnosed in 2017–2018 (India TB Report 2018, p.49; 2019, p.119). Unsupported private providers, with less access to free rapid tests, are likely to confirm fewer.

At the central values, the model's national clinically diagnosed proportion rises from 0.30 before 2012 to 0.39 in 2018 and 0.41 in 2024, as private notification grows. The data average 0.39 over 2018–2024, though individual years range from 0.34 to 0.46. Root mean squared error against the yearly data (excluding 2017) is 0.037.

**Sampling and calibration.** The two priors are drawn independently. In 200,000 independent draws, x_priv never fell below x_pub, so the priors already respect the ordering between sectors. Independent draws do not guarantee that the model reproduces the national clinically diagnosed proportion. That link comes from the data, not the priors: once the national value is fixed, a higher x_priv implies a lower x_pub. Calibration supplies the link, in the form of a negative correlation between the two in the posterior. The suggested target is the national clinically diagnosed proportion of pulmonary new and relapse notifications, either:

- pooled: 0.39, the mean of 2018–2024 (yearly values 0.34–0.46), or
- yearly values from Table 3, each with a standard deviation of about 0.04, which matches the year-to-year movement caused by reporting changes, so the fit does not chase single-year steps such as 2017.

Where x_pub and x_priv enter the model only through over-detection, the model's national clinically diagnosed proportion is s(t)·x_priv + (1 − s(t))·x_pub, which needs no model run. The target can then be applied once to the draws of the two priors (as a joint prior on x_pub and x_priv) before any simulation, at no cost in run time.

Two alternatives were considered and not recommended:

- *Setting one x as a fixed function of the other* to match a single national value. This treats a noisy value as exact. Also, with constant x and a rising s(t), no single pair matches every year.
- *Sampling x_pub and an odds ratio, then deriving x_priv.* With an odds ratio centred on 4 (95% range 2.4–6.7), the derived x_priv has a median of 0.63 (95% range 0.47–0.76), close to its Beta prior. But the implied national value in 2024 is no narrower than with independent draws (95% range 0.31–0.49, against 0.34–0.49). This form is worth using only if the prior on the gap between sectors should rest directly on the sector odds ratios in Table 2.

## Gaps and recommended next steps

- **No pulmonary split by sector.** Ni-kshay holds site of disease and basis of diagnosis for each notification. A request to the Central TB Division, or state-level Ni-kshay reports where published, would give the pulmonary values directly.
- **Private x before 2018.** Only supported private programmes (Patna, 66–72% clinically diagnosed among pulmonary cases) give a value. Holding the 2018 odds ratio constant back to 2013 is an assumption; s was below 0.2 until 2016, so x_pub carries most of the national value in those years.
- **Facility basis in 2022–2023.** The diagnosing-facility values for the private sector cannot be recovered from published tables.
- **WHO and programme counts of private notifications disagree** in 2013–2014, 2017 and 2022–2023, by between 4% and more than double. The reasons were not found.
- **Not checked:** the project's treatment-parameter table (`treatment_parameters_v14.docx`) and the WHO files in the repository's `data/` folder, because this session had no access to the local repository. The WHO values here are from a fresh download and should be compared with those files.
