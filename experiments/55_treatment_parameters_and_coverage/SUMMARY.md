# 55: the shape of treatment coverage over time — findings

**These are arm 1's findings.** Arm 2, which makes total coverage the quantity the adopted model's two coverage knots name and changes nothing else, is designed in [README.md](README.md) and not yet run.

**Track:** v4 (`v4/.venv`; tbsim `origin/v4` @ `1fa92cf`, starsim `origin/v4` @ `784457c8`, 4.0.0rc7), calibration code `tbode4.calib`.
**Runs:** stage 0 and the coverage check on the laptop; one SMC run on Coiled (1,000 draws, `moved=0.9999`, 12 stages, 425,000 points, 3.4 h on one 32-vCPU spot VM).

## What was tried

The adopted model builds treatment from three separately written pieces: notified coverage, an unnotified share u(t) applied to it, and a separate rate of private treatment before the programme that fades out over 1995–2005. Arm 1 replaces all three with **one curve of total coverage T(t) and one unnotified share u(t)** — five parameters where there were six — so that a course moving from unnotified to notified is a fall in u at fixed T rather than a course disappearing. The design, its priors and the two settled questions are in [README.md](README.md).

## The headline

**It removes the dip it was built to remove, leaves the other one, does not move either notification quantity, and fits worse.** Against exp 54's arm 3 on the same 20 targets:

| | arm 1 (one curve) | exp 54 arm 3 (two schedules) | data |
|---|---|---|---|
| **Log evidence** | **2.23** | **3.89** (mean of two seeds) | — |
| Total coverage 2019 ÷ 2015 | **1.021** (falls in 24% of draws) | 0.907 (87%) | not observed |
| Total coverage 2024 ÷ 2015 | **1.071** | 0.941 | not observed |
| Private coverage 2005 ÷ 1994 | 0.608 (falls in 88%) | 0.607 (85%) | not observed |
| Notif_Ratio (2024 ÷ 2015) | 1.31 (1.12–1.55) | 1.30 (1.12–1.53) | 1.42 (1.17–1.73) |
| Prev_to_Notif (2019) | 2.81 (2.35–3.49) | 2.75 (2.26–3.36) | 2.25 (1.77–2.88) |

The log evidence gap is 1.66 against the 0.20 of seed noise exp 53 measured, and arm 1 has **one parameter fewer**, so the gap is a loss of fit, not a penalty for complexity. On the evidence here the single schedule should not be adopted.

## 1. The post-2015 dip goes; the pre-2015 one does not

![Treatment coverage under one total-coverage curve against two schedules](fig_coverage.png)

*Top left: total coverage, median and 95%. Top right: its notified and unnotified parts, medians. Bottom left: u(t), the unnotified share of courses. Bottom right: the two fractions that make total coverage monotone, against their U(0, 1) priors and against the values each draw of exp 54's arm 3 implies.*

Total coverage of symptomatic TB by year, posterior medians ([summary_coverage.csv](summary_coverage.csv)):

| | 1994 | 2000 | 2005 | 2010 | 2015 | 2019 | 2024 |
|---|---|---|---|---|---|---|---|
| **arm 1, total** | 0.290 | 0.382 | 0.469 | 0.542 | 0.561 | 0.575 | 0.597 |
| arm 1, notified | 0 | 0.189 | 0.352 | 0.413 | 0.437 | 0.489 | 0.563 |
| arm 1, unnotified | 0.290 | 0.230 | 0.160 | 0.193 | 0.203 | 0.136 | 0.047 |
| **reference, total** | 0.297 | 0.323 | 0.391 | 0.541 | 0.593 | 0.545 | 0.565 |
| reference, notified | 0 | 0.138 | 0.262 | 0.379 | 0.437 | 0.489 | 0.544 |
| reference, unnotified | 0.297 | 0.218 | 0.167 | 0.252 | 0.277 | 0.097 | 0.036 |

**After 2015 the change works as designed.** Total coverage rises through to 2024 instead of falling 13% over 2015–2019 and failing to recover: private notification now moves a course from one column to the other rather than removing it. Notified coverage is nearly identical in the two arms, so the whole difference is that arm 1 keeps the course.

**Before 2015 it does not.** Private coverage still falls by 39% over 1994–2005 and then rises again, as it did in the reference, and the median ratio is the same to three decimals. The diagnosis in the README — that the fall came from two separately written schedules crossing — was wrong. The fall follows from the definition of u: before notification every course is unnotified (u = 1), afterwards u drops towards its 2004–2015 level while total coverage is still low, so the unnotified rate u·T falls whichever way the schedule is written. Arm 1 does halve the upswing — private coverage rises 1.23× from its 2004 trough to 2015, against the reference's 1.64× ([summary_private_rise.csv](summary_private_rise.csv)) — because its total coverage climbs less steeply over that stretch, but the V is still there.

**Nor would freeing the two fractions remove it.** u is held flat over 2004–2015 in both parameterisations, which is where the one piece of evidence on the private sector sits, so across that stretch private coverage u·T rises whenever total coverage rises, whatever shape the total curve has; freeing the fractions changes only the total curve. Mapping every draw of the reference posterior to the fractions it implies, with no clipping, says what the data want of total coverage once monotonicity is lifted: **T(2015) is at or below T(2005) in 2.2% of draws**, with a median ratio of 1.17 ([summary_free_fractions.csv](summary_free_fractions.csv)). The 31% of that posterior that wants coverage to fall (section 3) does so over 2010–2024, where u is already dropping fast, not over the stretch the upswing occupies. Removing the V would need either a u that stayed near 1 for a decade after 1995, against the drug-sales evidence the 2004 shoulder encodes and rejected in the README, or a total curve flat or falling over 2004–2015, which the data resist in 98% of draws.

On that reading the remaining V is not obviously an artefact. It follows from two defensible statements — every course is unnotified before notification begins, and the unnotified share was roughly constant over 2004–2015 — together with total coverage rising. What was indefensible in the reference was the *sum* of the two sectors dipping, and that is what arm 1 fixes.

## 2. Nothing moved where it was meant to

Notifications were the point: both Notif_Ratio (1.30 against the data's 1.42) and Prev_to_Notif (2.75 against 2.25) said the model's notifications after 2015 are too low and rise too slowly, and the single schedule gives notifications a second reason to rise. In the event the two quantities moved by 0.01 and 0.06, both **away** from the data, and every other target is within noise of the reference ([summary_targets.csv](summary_targets.csv)). The posterior median of each is inside its interval in both arms, so this remains a shape mismatch rather than a failure.

![Each target's posterior predictive, both arms](fig_targets.png)

*Each target's posterior predictive, one total-coverage curve against two schedules, with the data's 95% interval shaded. The two arms are near-identical on every panel.*

The fit loss is spread, not concentrated ([summary_terms.csv](summary_terms.csv)): at the posterior median, arm 1 loses 0.31 on Mort_Ratio, 0.27 on Prev_to_Notif, 0.21 on the recorded-outcome Dirichlet, 0.18 on Mort_to_Prev and 0.17 on Prev_to_Inc, and gains 0.16 on Mort_Ratio_2005 and 0.10 on the previously treated share — about 1.1 net. That is the signature of a shape constraint that binds a little everywhere, not of one target the new curve cannot reach.

## 3. Monotone total coverage binds, and the data push against it

The README imposed monotone total coverage through fractions rather than by rejecting draws, and said in advance that the assumption should be reconsidered if either fraction piled up near 1 ([summary_monotone.csv](summary_monotone.csv)):

| | median | 95% | above 0.9 | above 0.95 | share of the reference posterior implying > 1 |
|---|---|---|---|---|---|
| T₂₀₁₀ ÷ T₂₀₂₄ | 0.885 | 0.704–0.993 | **43%** | 20% | **31%** |
| T₁₉₉₄ ÷ T₂₀₁₀ | 0.669 | 0.096–0.981 | 17% | 8% | 4.6% |

A posterior flat near 1 would put 10% of its weight above 0.9; the 2010/2024 fraction puts 43% there. Mapping every draw of exp 54's arm 3 into the same coordinate (`exp55.equivalent`) shows why: in **31% of the reference posterior total coverage falls between 2010 and 2024**, which arm 1 forbids. So the constraint does bind, and the pre-registered criterion for reconsidering it is met. It is not possible to say from this run how much of the 1.66 in log evidence is the constraint and how much is the rest of the shape. Arm 2 separates them, by imposing the constraint alone on the adopted shape. A run with arm 1's two fractions free would do the same arithmetic, but **it is not worth running**: freeing the fractions lets total coverage dip again, which is the one thing arm 1 was built to prevent, so it could not make the single schedule adoptable; it would not move the notification quantities, which were the experiment's question; and it would not remove the pre-2015 V (section 1). The finding worth keeping is the one already measured, that a third of the reference posterior wants total coverage to fall after 2010 — a caution to carry into any later change to the shape of treatment, not a reason to spend another run here.

## 4. Everything else is unchanged

- **The parameters the arms share barely move** ([summary_parameters.csv](summary_parameters.csv), [fig_parameters.png](fig_parameters.png)): every median is within about half an interquartile range of the reference's, including `beta` (14.2 against 14.7), the natural history and the treatment parameters. `phi` (0.055 against 0.040) and `zeta` (0.54 against 0.45) move most, both well inside their 95% intervals.
- **The treatment fit is untouched** ([fig_shares_by_year.png](fig_shares_by_year.png), [fig_recorded.png](fig_recorded.png)): WHO's four recorded shares by cohort year track as they did, and the true outcomes of a notified course are the same to within a percentage point.
- **Burden is within a few per cent** ([reruns.out](reruns.out)): prevalence 15+ in 2020 is 301 against 305 per 100,000, incidence in 2015 191 against 196, TB mortality in 2015 27 in both. Arm 1 reports more notifications before 2005 (46 against 32 per 100,000 in 2000), because u has to fall continuously from 1 after 1994 rather than starting at its pre-2015 level.

![Posterior trajectories](fig_trajectories.png)

*The standing six-panel figure: arm 1's median and 95% band with exp 54 arm 3's median dashed, WHO's 95% bounds on every year, and each target's 95% interval in red.*

![True outcomes against WHO's recorded outcomes](fig_recorded.png)

*What happens to people starting notified treatment over 2019–2023, against what WHO records, for arm 1's posterior.*

## 5. The build and the checks

All of stage 0 passed ([checks.out](checks.out)); the numbers are worth keeping because they bound what the change could have done.

1. **With the option off a draw reproduces exp 54's arm 3 to 1e-15** across all 36 kept values, at three points of its posterior.
2. **The schedule is exact at its knots** (difference 0.00 over 100,000 prior draws); **total coverage never falls** and **no course is notified before 1995** in any of them.
3. **The model is untouched, only its shape.** Over 200 prior draws and the whole grid, the unnotified rate equals p_scale·P·(1 + od)·θ to 7e-16 and (1 + od)·θ equals (1 − u)·R to 2e-16 — v14's two relations hold identically. Mapping exp 54's parameters to their equivalents here reproduces its notified and unnotified rates exactly at the knots the two shapes share (1994, 2010, 2024); elsewhere they differ by the three intended changes, by up to 25% where coverage is interpolated as a total rather than as notifications, and by more where u's path differs.
4. **The deaths rule holds in every one of 100,000 prior draws**, as it must: the coverage change does not touch `mu_f`'s limit.
5. **Halving the step moves every target by at most 0.049%**, against the 0.1% standard.

One caveat the checks turned up: **total coverage cannot fall by construction, but the realised rate of courses for people who really have TB can**, because over-detection and the true-TB share of unnotified courses both move with time. It does so somewhere over 1995–2024 in 40% of prior draws; in arm 1's posterior, total coverage in 2019 is below its 2015 level in 24% of draws.

**The coverage check passed** ([coverage.out](coverage.out)): every target's 95% interval meets the prior predictive spread over 2,000 prior draws (871 usable). Against exp 54's check, `Prev_to_Notif` is thinner at the bottom — its 2.5% quantile is 2.07 against 1.54, and 11% of usable draws fall inside the interval against 29% — because the implied prior on notified coverage in 2024 is 0.22–0.87 with median 0.50, against U(0.30, 0.95) with median 0.625. The posterior lands at 0.56, nowhere near a bound, and `Prev_to_Inc` improved from partial to full coverage.

## What this says

The two dips were real, and one of them was an artefact of adding two schedules; writing them as one removes it. But the experiment's actual question was whether that would move Notif_Ratio and Prev_to_Notif, and it does not — which, as the README anticipated, points at over-detection's trend or the private share series s(t) rather than at the shape of coverage. The cost is a worse fit, part of it from a monotonicity assumption that a third of the reference posterior violates.

**The cost of not adopting arm 1 is that the post-2015 dip stays in the adopted model** — total coverage 0.593 in 2015, 0.545 in 2019 and 0.565 in 2024, falling in 87% of draws, over the years India's programme expanded fastest. The run says why it is hard to remove, and it is not the parameterisation. Forbidding the fall gives the model more treatment after 2015, which shortens episodes of TB, and the three terms carrying most of the loss all say its TB is already too short-lived: prevalence ÷ incidence in 2020, the mean length of an episode, falls from 1.72 to 1.69 years against the data's 2.10 (−0.17); TB deaths per prevalent case rise from 0.068 to 0.069 against 0.054 (−0.18); and TB mortality 2024 ÷ 2015, the one of the three that measures a decline, falls from 0.619 to 0.604 against 0.732 (−0.31), on a decline that has run too fast since [exp 32](../32_demography_calibration/SUMMARY.md). Falling coverage is the lever the model has for keeping people in TB for longer. So the dip is not a drawing error to be written out of the schedule; it is the shape the targets prefer. Only one of the three terms is one [the incidence experiment](../../README.md) could relieve, and by changing what is counted rather than how long TB lasts: leaving brief subclinical episodes out of the incidence count raises prevalence ÷ incidence at fixed parameters, because those people stay in the numerator. Deaths per prevalent case and the mortality decline are untouched by how incidence is counted. Note that **every target is met in both arms** ([summary_targets.csv](summary_targets.csv)): this is a question of relative fit and of what the coverage path should be allowed to say, not of a target the model misses.

**Exp 54's arm 3 stands as the adopted model.** The post-2015 dip is worth removing but not at arm 1's price, which is what arm 2 is for: the same constraint imposed on the adopted shape by a change of coordinates, with u, ρ₉₄ and the early coverage path left alone. Where this leaves the Plan is in [README.md](../../README.md): the next step was already the incidence definition (Prev_to_Inc 1.72 against 2.10, and the asymptomatic → non-infectious rate at 0.90 per year against its prior's 1.37), and nothing here changes the parameter set it will start from.

## Files

- `exp55.py` — the priors, the installer and the map from exp 54's parameters to their equivalents. The schedule itself is in `tbode4` (`coverage_total_t`, `u_single_t`, `v14_schedules(total=)`, `calib.total_coverage`).
- `checks.py` → `checks.out`, `checks.obj` — stage 0.
- `run.py coverage` → `coverage.out`, `coverage.csv`, `coverage.obj` — stage 1.
- `run.py smc` → `smc_seed1.obj` — stage 2, run on Coiled through `coiled/` (job `tbsim-exp55-prod1-seed1-b1bb477`; its logs and the expected startup memory-guard note are in `coiled/logs/prod1/`).
- `analysis.py tables | reruns | text | figures` → `summary*.csv`, `summary.out`, `reruns*.csv`, `reruns.out`, `fig_*.png`. `text` redraws the reruns' tables from the saved CSVs.
