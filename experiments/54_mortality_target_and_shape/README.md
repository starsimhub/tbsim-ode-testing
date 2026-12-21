# 54: a mortality ÷ prevalence target, and the shape of the fall in the TB death rate

**Status:** design, awaiting approval. Nothing built or run.
**Track:** v4 (`v4/.venv`; tbsim `origin/v4` @ `1fa92cf`, starsim `origin/v4` @ `784457c8`, 4.0.0rc7), with the calibration code in `tbode4.calib` ([exp 52](../52_calibration_code/SUMMARY.md)).
**Run on:** the laptop for the build, its tests and the coverage check; Coiled for SMC.

## Why this experiment

The calibration's TB mortality runs well above WHO's, and the reason is the target that holds it. In [exp 53](../53_calibrated_treatment_inputs/SUMMARY.md)'s adopted arm:

| Per 100,000 | 2000 | 2015 | 2020 |
|---|---|---|---|
| Model (median) | 90 | 37.5 | 28.1 |
| WHO, HIV-negative, pulmonary-scaled (95%) | 60 (39-86) | 21.2 (15.9-27.2) | 15.8 (12.3-19.7) |

Mort_to_Inc — TB deaths ÷ incidence in 2024 — nevertheless fits, at 0.123 against a target of 0.112, because the model's **incidence** runs high too: Prev_to_Inc is 1.61 against 2.10, sitting on the very edge of its interval and the one target the calibration still misses. Mortality is therefore pegged to a quantity the model gets wrong, and inherits the error. Pegging it instead to prevalence, which the survey measures directly and the model fits, removes that.

The second change is about the same parameter. `sym_dead`, the death rate of untreated symptomatic TB, falls linearly from a calibrated 1995 level to a 2024 level. Mort_Ratio — TB deaths 2024 ÷ 2015 — is missed low in every calibration so far (exp 53 arm 2: 0.598 against 0.732), because a linear fall from 1995 is steepest, in proportional terms, at the end. An exponential fall between the same two endpoints is proportionally constant, so it takes less out of 2015-2024.

Both act on the same part of the model, so they are tested together rather than one after the other (user, 2026-12-18).

## Questions

1. Does a mortality ÷ prevalence target in place of Mort_to_Inc bring the model's TB mortality to WHO's level, and does it carry Prev_to_Inc with it?
2. Does an exponential rather than linear fall in `sym_dead` raise Mort_Ratio toward its target?
3. Do the two interact, and what does each cost on the other targets?

## Design

### Change 1: Mort_to_Prev in place of Mort_to_Inc

**The target.** WHO's HIV-negative TB deaths in 2020, pulmonary-scaled, ÷ the survey's 15+ prevalence:

> Mort_to_Prev = p × 21.03 ÷ 310.296 = 15.77 ÷ 310.296 = **0.0508 per year**, log-Normal σ = 0.120

with p = 0.750, the pulmonary share of new and relapse notifications (CONVENTIONS.md 11). The 95% interval is 0.0402-0.0643. The model's counterpart is all-ages TB deaths over calendar 2020 per 100,000 of the whole population ÷ 15+ prevalence on 1 January 2020 per 100,000 aged 15+ — the same mixture of denominators as in the data, and the same convention as Prev_to_Inc.

Four choices in that definition, each with its alternative:

- **2020, the survey's year** — see "Which year the level is anchored at" below.
- **HIV-negative deaths, as Mort_to_Inc uses.** Prev_to_Inc keeps HIV-positive TB in its incidence, to match a survey denominator that does not exclude it. HIV-positive TB is 6.7% of TB deaths in 2020 against about 3% of incidence, so either choice sits inside σ.
- **σ = 0.120, the mortality estimate's own log-SD** from WHO's 95% bounds. Taken with the prevalence target, which already carries the survey's uncertainty, this makes the pair behave like independent targets on prevalence and on mortality. Combining the two uncertainties in quadrature (0.166) would count the survey's twice; it is reported as a sensitivity, not used. The survey's prevalence now enters four targets (prevalence, Prev_to_Inc, Prev_to_Notif and this one), and the σ choice is what keeps it from being weighted four times.
- **Mort_to_Inc is removed, not kept alongside.** Mort_to_Prev at 2020, Mort_Ratio (2024 ÷ 2015) and Mort_Ratio_2005 (2015 ÷ 2005) pin the whole mortality series between them. Keeping both would fit mortality to prevalence and to incidence at once, which is the tension this experiment is meant to resolve.

The target count stays at 20 (17 of CONVENTIONS.md 11 as exp 53 left them, with `recorded_failure` replaced by the Dirichlet and three lost-share targets).

#### Which year the mortality level is measured at

Three targets carry mortality. Mort_Ratio (deaths 2024 ÷ 2015) and Mort_Ratio_2005 (2015 ÷ 2005) say only how mortality changed; neither says how large it is. The target replaced here is the one that sets the size, and it sits at 2024. Mort_to_Prev sets the size at 2020 instead, the year of the prevalence it is measured against, as Prev_to_Inc and Prev_to_Notif do. The model's mortality is a smooth curve from a two-parameter rate trend, so a size fixed at 2020 fixes it at 2015 and 2024 as well, through the ratios.

**The size target is not moved to 2024 to match the ratios' years,** although that is possible — mortality in 2024 over the same survey prevalence. It would make the target weaker, because the model's mortality falls faster than the data's over 2020-2024:

| Size measured at | Data (95%) | Exp 53 arm 2 predicts | Gap |
|---|---|---|---|
| 2020, over prevalence 2020 | 0.0508 (0.0402-0.0643) | 0.0910 (0.0642-0.1181) | 1.79x; the intervals meet at a point |
| 2024, over prevalence 2020 | 0.0500 (0.0394-0.0634) | 0.0709 (0.0502-0.0982) | 1.42x; the intervals overlap broadly |

A 2024 size target would fold part of the error into the 2020-2024 trend, which Mort_Ratio already fits, so the size and trend targets would overlap instead of dividing the work. This experiment tests the size, so the size target is kept clean.

**The ratios are not re-hinged at 2020 either,** which would make 2020 both the size year and a ratio year. WHO's HIV-negative mortality for India dips in 2020 and recovers (per 100,000: 28.3 in 2015, 23.2 in 2019, 21.0 in 2020, 22.4 in 2021, 20.7 in 2024), so mortality 2024 ÷ 2020 is 0.983 — near enough to no change, an artefact of the dip rather than a fact about the trend — against 0.732 for 2024 ÷ 2015. The rest of the decline would then sit in a single 2020 ÷ 2005 ratio spanning fifteen years. It would also break the pairing with the incidence ratios, which use the same years, and change three targets where this experiment changes one. A size target uses 2020 once; ratios hinged there would inherit the dip twice.

**Two alternatives inside the survey window, reported and not used:** 2019, as Prev_to_Notif uses, gives 0.0560 (sigma 0.138); the 2019-2021 mean, matching the survey's field period, gives 0.0537 (sigma 0.128). Both are within sigma of 2020's 0.0508, and the model's own value is the same at all three to 0.001, so the choice does not change what the experiment tests. WHO's 2020 dip is 9%, far milder than the 32% fall in notifications that moved Prev_to_Notif's year to 2019 (CONVENTIONS.md 11), and the model has no disruption to match either way.

### Change 2: an exponential fall in `sym_dead`

**Same two parameters, same endpoints, different path.** `sym_dead` is calibrated as a 1995 level and `frac`, the fraction of the way from that level down to 0.05 reached by 2024 (`sym_dead_2024 = sym_dead_1995 − frac × (sym_dead_1995 − 0.05)`), constant outside 1995-2024. Only the interpolation between the two changes, from linear to exponential at a constant proportional rate λ = ln(`sym_dead_1995` ÷ `sym_dead_2024`) ÷ 29.

**Implementation.** The same `ss.timeseries`, with yearly knots over 1995-2024 at the exponential values and linear interpolation between them; Starsim's `timeseries` offers step, linear and cosine, not exponential. The chord's error within a year is about λ²/8, under 0.03% of the level at the posterior's λ. `tbode4.calib.pars.sym_dead_at()`, which the deaths rule and the frozen start read, changes with it, so the schedule and the rule stay consistent.

**The deaths rule and μ_f's parameterisation carry over unchanged.** `sym_dead` still falls monotonically, so 2024 is still its minimum over the window and phase 1 in 2024 still binds; μ_f stays a fraction v of `sym_dead_2024` × (1 − u_μ) ÷ (1 − c), and no draw is rejected (exp 53). Stage 0 rechecks this rather than assuming it.

**What it is worth.** At exp 53 arm 2's posterior medians (`sym_dead_1995` = 0.477 per year, `frac` = 0.695, so `sym_dead_2024` = 0.180 and a 62% fall), the death **rate**'s 2024 ÷ 2015 ratio is 0.662 under a linear fall and 0.739 under an exponential one — 12% higher. Mort_Ratio, the ratio of **deaths**, is 0.598 against a target of 0.732, so the shape change moves it to roughly 0.67 before prevalence responds. Not enough on its own; the question is how much of the rest the mortality target supplies.

### Arms

A 2 × 2, of which one cell is already run:

| Arm | Mortality target | `sym_dead`'s fall | Parameters | New SMC run |
|---|---|---|---|---|
| exp 53 arm 2 | Mort_to_Inc | Linear | 37 | no, reused |
| 1 | **Mort_to_Prev** | Linear | 37 | yes |
| 2 | Mort_to_Inc | **Exponential** | 37 | yes |
| 3 | **Mort_to_Prev** | **Exponential** | 37 | yes |

No parameter is added or removed in any arm.

**How the arms are compared.** Log evidence compares arms with the same likelihood only: exp 53's arm 2 against arm 2 here (the shape, under Mort_to_Inc), and arm 1 against arm 3 (the shape, under Mort_to_Prev). It cannot compare the target change, since the data entering the likelihood differ. For that:

- each arm's prediction of the target it does **not** fit — an arm fitted with Mort_to_Prev predicts Mort_to_Inc, and the reverse;
- TB mortality, incidence and prevalence year by year against WHO's 95% bounds, which no arm fits to directly;
- whether Prev_to_Inc and Mort_Ratio, the two standing misses, come inside their intervals;
- what it costs: every other target's posterior predictive, and the shared parameters.

### What stays

Everything else of exp 53's adopted arm 2: the model, the 37 parameters and their priors, the other 19 targets, the Dirichlet and lost-share likelihood on WHO's treatment outcomes, μ_f and h calibrated, `beta` log-uniform 2-60, and SMC at `ss.fitting.smc(samples=1000, moved=0.9999, max_moves=100)` through `tbode4.calib.run_smc`.

**The 0.05 endpoint of `sym_dead`'s reparameterisation is not revisited** (user, 2026-12-18 and 2026-12-19). It is the lower endpoint of the transform, not a parameter, and it does not bind: exp 53's arm 2 has `frac` at 0.695 (95% 0.296-0.833) and `sym_dead_2024` at about 0.18 per year. Halving mortality would take that to roughly 0.10, still well clear of 0.05. Stage 2 reports how close the posterior comes, as a diagnostic only; if it does start to bind, that is a decision for later, not a change made here.

**The treatment parameters are not touched.** Simplifying them, and the shape of coverage over time, are exp 55.

### Stages

0. **Build and checks** (laptop, `checks.py`), before anything is calibrated:
   - with both options off, a draw reproduces exp 53's arm 2 exactly, at three points from its posterior;
   - the exponential schedule: the sim's `sym_dead` by year against the closed form, and `sym_dead_at()` against both, with the yearly-knot approximation's largest error;
   - the deaths rule holds in all three phases for 100,000 prior draws under the exponential shape, confirming that 2024 still binds;
   - step halving under the exponential shape at three posterior points: 2-month against 1-month steps, largest relative difference over the targets (standard 0.1%);
   - the new target derived from WHO's files, with the 2019-2021 and quadrature-σ alternatives reported alongside;
   - `v4/tests/test_calib.py` extended to the new target and schedule.
1. **Coverage check** (laptop): 2,000 prior draws per target set, each target's data interval against the prior predictive spread (CONVENTIONS.md 8). The question that matters here is whether Mort_to_Prev is reachable at all. An indicative check on exp 53's existing prior draws — using Mort_to_Inc ÷ Prev_to_Inc as a proxy, which mixes 2024 and 2020 and so is approximate — says it is: 30% of usable prior draws fall below the data value and 18% inside its 95% interval. Stage 1 computes it properly.
2. **SMC** (Coiled): arms 1, 2 and 3, one seed each, then a second seed for whichever is adopted. At exp 53's measured 2.79 worker-seconds per model run, about 4.5 hours a run on one 32-vCPU spot VM. Budget agreed from `launch.py plan` before submitting.

## What this is up against

Mort_to_Prev is a strong pull, not a re-weighting. Exp 53 arm 2's posterior predictive for it is 0.091 per year (95% 0.064-0.118) against the data's 0.0508 (0.0402-0.0643): the two intervals meet at a point. Meeting the target means close to halving TB mortality relative to prevalence, and since prevalence is pinned by the survey, that is a fall in mortality.

The reason to expect the model can do it coherently, rather than by distorting something else, is that `sym_dead` is both a death rate and an exit from symptomatic TB. Lowering it removes deaths and lengthens symptomatic episodes at the same time, which raises prevalence relative to incidence — so the same move that fixes the mortality level should push Prev_to_Inc up from 1.61 toward 2.10. If that is what happens, the two standing misses have one cause. If instead prevalence is held down by compensating changes elsewhere (faster self-cure, higher treatment coverage) while Prev_to_Inc stays put, then the mortality level and the incidence level are separate problems, and the incidence definition — the next item on the Plan — is the place to look.

## What is reported

- Each run's convergence, the rejection rates, and every arm's shared parameters against exp 53's arm 2, with `sym_dead_1995`, `frac` and the implied `sym_dead_2024` and λ given explicitly.
- Every target's posterior predictive against its interval, in one table across the four arms, plus each arm's prediction of the mortality target it does not fit.
- TB mortality, incidence and prevalence by year against WHO's 95% bounds, 1990 onward, with the levels at 2000, 2005, 2015, 2020 and 2024 tabulated — the quantity this experiment is trying to move.
- `sym_dead` by year under both shapes, at each arm's posterior, with the death rate's 2024 ÷ 2015 ratio against the fitted Mort_Ratio.
- The standing trajectories figure (CLAUDE.md, Conventions), drawn as in exps 49-53: prevalence 15+, incidence, TB mortality, reported notifications, treatment coverage and the previously treated share of prevalent TB 15+ over 1980-2041, each arm's median and 95% band, with exp 53 arm 2's medians as the dashed reference, WHO's 95% bounds, the survey points and each target's 95% interval.
- The figure of true against recorded treatment outcomes by cohort year that every calibration carries (CLAUDE.md, Conventions), for the adopted arm.
