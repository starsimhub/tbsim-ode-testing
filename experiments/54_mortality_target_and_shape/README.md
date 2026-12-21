# 54: a mortality ÷ prevalence target, and the shape of the fall in the TB death rate

**Status:** stages 0 and 1 pass (`checks.out`, `coverage_arm1.out`, `coverage_arm2.out`). Stage 2 (SMC on Coiled) to come.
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

**The target.** WHO's HIV-negative TB deaths over 2019-2021, pulmonary-scaled and averaged, ÷ the survey's 15+ prevalence:

> Mort_to_Prev = p × 22.21 ÷ 310.296 = 16.66 ÷ 310.296 = **0.0537 per year**, log-Normal σ = 0.171

with p = 0.750, the pulmonary share of new and relapse notifications (CONVENTIONS.md 11). The 95% interval is 0.0384-0.0751. The model's counterpart is mean all-ages TB deaths over calendar 2019, 2020 and 2021 per 100,000 of the whole population ÷ 15+ prevalence on 1 January 2020 per 100,000 aged 15+ — the same mixture of denominators as in the data, and the same convention as Prev_to_Inc.

**Why the three-year mean and not a single year.** 2019-2021 is the survey's field period, so the denominator already averages over it. It also keeps the target off WHO's COVID wobble: India's HIV-negative TB mortality is 7.7% below a straight line through 2019 and 2021 in 2020, where the three-year mean is 2.6% below the same line. Averaging buys accuracy rather than precision — WHO's bounds are systematic and shared across adjacent years, not independent annual noise, so the σ below averages the three years' bounds rather than dividing one year's by √3.

**σ covers both terms of the ratio.** WHO's bounds on the averaged mortality give 0.128 and the survey's sampling error (77 cases of 24,815) gives 0.114, which combine to **0.171**. Carrying only WHO's would make the pair {prevalence target, this target} behave like independent targets on prevalence and on mortality, but it would state the datum more precisely than it is known, and this ratio has one term the targets it sits beside do not: p does not cancel here. Mort_to_Inc, Mort_Ratio and Mort_Ratio_2005 all have the pulmonary share in numerator and denominator alike, so it cancels; the survey measured pulmonary prevalence directly, so Mort_to_Prev carries p and the assumption behind it, that extrapulmonary TB is as fatal as pulmonary (CONVENTIONS.md 11). p's own spread is negligible (0.9% as a four-year mean) but that assumption is not quantified. The combined σ is conservative in one respect: WHO's post-2021 India estimates are informed by this same survey, so the two terms are positively correlated and the ratio is known somewhat better than quadrature implies. At σ = 0.171 the model still sits 3.07 σ from the target, against 4.11 σ at 0.128, so the test is not blunted.

**The ratio targets' σ are left alone** (user, 2026-12-21). Mort_Ratio uses 0.120 and Mort_Ratio_2005 0.137, where WHO's bounds would give 0.183 and 0.194 if its years were independent; they are not — WHO's year-to-year errors are strongly correlated, which is what the ratios exploit, and the values in use are wide enough.

**Prev_to_Inc is left at 2020 and needs no equivalent change.** WHO's incidence for India shows no 2020 dip: all-forms incidence is 0.8% below a straight line through 2019 and 2021, and HIV-negative incidence 0.6%, against mortality's 7.7%. The prevalence target, Prev_to_Notif (2019 notifications) and the mortality and incidence ratios (2005, 2015, 2024) read no single COVID year either, so after this change no target in the set does.

Two further choices, each with its alternative:

- **HIV-negative deaths, as Mort_to_Inc uses.** Prev_to_Inc keeps HIV-positive TB in its incidence, to match a survey denominator that does not exclude it. HIV-positive TB is 6.7% of TB deaths in 2020 against about 3% of incidence, so either choice sits well inside σ.
- **Mort_to_Inc is removed, not kept alongside.** Mort_to_Prev over 2019-2021, Mort_Ratio (2024 ÷ 2015) and Mort_Ratio_2005 (2015 ÷ 2005) pin the whole mortality series between them. Keeping both would fit mortality to prevalence and to incidence at once, which is the tension this experiment is meant to resolve.

The target count stays at 20 (17 of CONVENTIONS.md 11 as exp 53 left them, with `recorded_failure` replaced by the Dirichlet and three lost-share targets).

#### Which years the mortality level is measured over

Three targets carry mortality. Mort_Ratio (deaths 2024 ÷ 2015) and Mort_Ratio_2005 (2015 ÷ 2005) say only how mortality changed; neither says how large it is. The target replaced here is the one that sets the size, and it does so at 2024. Mort_to_Prev sets the size over the survey's field period instead, as the prevalence it is measured against is. The model's mortality is a smooth curve from a two-parameter rate trend, so a size fixed over 2019-2021 fixes it at 2015 and 2024 as well, through the ratios.

**The size target is not moved to 2024 to match the ratios' years,** although that is possible — mortality in 2024 over the same survey prevalence. It would make the target weaker, because the model's mortality falls faster than the data's after 2020:

| Size measured over | Data (95%) | Exp 53 arm 2 predicts | Gap |
|---|---|---|---|
| 2019-2021, over prevalence 2020 | 0.0537 (0.0384-0.0751) | 0.0909 (0.0640-0.1182) | 1.69x, or 3.07 σ |
| 2024, over prevalence 2020 | 0.0500 (0.0361-0.0693) | 0.0709 (0.0502-0.0982) | 1.42x, or 2.10 σ |

A 2024 size target would fold part of the error into the 2020-2024 trend, which Mort_Ratio already fits, so the size and trend targets would overlap instead of dividing the work. This experiment tests the size, so the size target is kept clear of the trend.

**The ratios are not re-hinged on the survey window either,** which would make the same years serve as the size year and a ratio endpoint. WHO's HIV-negative mortality for India dips in 2020 and recovers (per 100,000: 28.3 in 2015, 23.2 in 2019, 21.0 in 2020, 22.4 in 2021, 20.7 in 2024), so mortality 2024 ÷ 2020 is 0.983 — near enough to no change, an artefact of the dip rather than a fact about the trend — against 0.732 for 2024 ÷ 2015. The rest of the decline would then sit in a single ratio spanning fifteen years. It would also break the pairing with the incidence ratios, which use the same years, and change three targets where this experiment changes one.

**The model's denominator stays 15+ prevalence on 1 January 2020,** the form the survey's other three uses take (the prevalence target, Prev_to_Inc and Prev_to_Notif). Averaging it over the window instead would change the model's value by under 1%: its 15+ prevalence runs 310, 304 and 298 per 100,000 over 2019-2021.

### Change 2: an exponential fall in `sym_dead`

**Same two parameters, same endpoints, different path.** `sym_dead` is calibrated as a 1995 level and `frac`, the fraction of the way from that level down to 0.05 reached by 2024 (`sym_dead_2024 = sym_dead_1995 − frac × (sym_dead_1995 − 0.05)`), constant outside 1995-2024. Only the interpolation between the two changes, from linear to exponential at a constant proportional rate λ = ln(`sym_dead_1995` ÷ `sym_dead_2024`) ÷ 29.

**Implementation.** The same `ss.timeseries`, with yearly knots over 1995-2024 at the exponential values and linear interpolation between them; Starsim's `timeseries` offers step, linear and cosine, not exponential. The chord's error within a year is about λ²/8, measured at 0.015-0.035% of the level across exp 53's posterior (stage 0), well inside the 0.1% standard that step halving is held to. `tbode4.calib.pars.sym_dead_at()`, which the deaths rule and the frozen start read, changes with it, so the schedule and the rule stay consistent.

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

0. **Build and checks** (laptop, `checks.py`, done; output in `checks.out`), before anything is calibrated:
   - with both options off, a draw reproduces exp 53's arm 2 exactly, at three points from its posterior;
   - the exponential schedule: the sim's `sym_dead` by year against the closed form, and `sym_dead_at()` against both, with the yearly-knot approximation's largest error;
   - the deaths rule holds in all three phases for 100,000 prior draws under the exponential shape, confirming that 2024 still binds;
   - step halving under the exponential shape at three posterior points: 2-month against 1-month steps, largest relative difference over the targets (standard 0.1%);
   - the new target derived from WHO's files, with the 2019-2021 and quadrature-σ alternatives reported alongside;
   - `v4/tests/test_calib.py` extended to the new target and schedule.
1. **Coverage check** (laptop, done; `coverage_arm1.out` and `coverage_arm2.out`): 2,000 prior draws per target set, each target's data interval against the prior predictive spread (CONVENTIONS.md 8). Arms 1 and 3 share a target set and arm 2 shares exp 53 arm 2's, so two runs cover all four cells. Both pass, with 872 and 875 draws usable (the rest have no untreated equilibrium). **Mort_to_Prev is comfortably reachable:** its prior predictive runs 0.0287-0.2532 against a data interval of 0.0384-0.0751, with 33.0% of usable draws inside it — better covered than the Mort_to_Inc it replaces (25.8%) and than most of the set. `prev_to_inc` and `relapse_12` overlap their intervals without spanning them, as in exps 51 and 53. No draw meets all 23 at once, as in every run since exp 46 (CONVENTIONS.md 8).
2. **SMC** (Coiled): arms 1, 2 and 3, one seed each, then a second seed for whichever is adopted. At exp 53's measured 2.79 worker-seconds per model run, about 4.5 hours a run on one 32-vCPU spot VM. Budget agreed from `launch.py plan` before submitting.

## What this is up against

Mort_to_Prev is a strong pull, not a re-weighting. Exp 53 arm 2's posterior predictive for it is 0.0909 per year (95% 0.0640-0.1182) against the data's 0.0537 (0.0384-0.0751): the model's median sits 3.07 σ above the target, and the two intervals overlap only in their tails. Meeting the target means cutting TB mortality by about 40% relative to prevalence, and since prevalence is pinned by the survey, that is a fall in mortality.

The reason to expect the model can do it coherently, rather than by distorting something else, is that `sym_dead` is both a death rate and an exit from symptomatic TB. Lowering it removes deaths and lengthens symptomatic episodes at the same time, which raises prevalence relative to incidence — so the same move that fixes the mortality level should push Prev_to_Inc up from 1.61 toward 2.10. If that is what happens, the two standing misses have one cause. If instead prevalence is held down by compensating changes elsewhere (faster self-cure, higher treatment coverage) while Prev_to_Inc stays put, then the mortality level and the incidence level are separate problems, and the incidence definition — the next item on the Plan — is the place to look.

## What is reported

- Each run's convergence, the rejection rates, and every arm's shared parameters against exp 53's arm 2, with `sym_dead_1995`, `frac` and the implied `sym_dead_2024` and λ given explicitly.
- Every target's posterior predictive against its interval, in one table across the four arms, plus each arm's prediction of the mortality target it does not fit.
- TB mortality, incidence and prevalence by year against WHO's 95% bounds, 1990 onward, with the levels at 2000, 2005, 2015, 2020 and 2024 tabulated — the quantity this experiment is trying to move.
- **An explicit check that each arm's TB mortality lands inside WHO's 95% bounds at 2005, 2015, 2020 and 2024,** reported as a pass or fail per year per arm. Only one year's level is a target, so this is what stands in for the level targets at 2015 and 2005 that the design deliberately leaves out (above, "Which years the mortality level is measured over"). An arm that meets Mort_to_Prev but sits outside WHO's bounds at 2015 would mean the level-plus-ratios structure is not holding the series together, and that a second level target, or a freer mortality trend, is needed after all. Exp 53's arm 2 fails it at every year: its mortality is 1.86x WHO at 2005, 1.77x at 2015, 1.78x at 2020 and 1.43x at 2024.
- `sym_dead` by year under both shapes, at each arm's posterior, with the death rate's 2024 ÷ 2015 ratio against the fitted Mort_Ratio.
- The standing trajectories figure (CLAUDE.md, Conventions), drawn as in exps 49-53: prevalence 15+, incidence, TB mortality, reported notifications, treatment coverage and the previously treated share of prevalent TB 15+ over 1980-2041, each arm's median and 95% band, with exp 53 arm 2's medians as the dashed reference, WHO's 95% bounds, the survey points and each target's 95% interval.
- The figure of true against recorded treatment outcomes by cohort year that every calibration carries (CLAUDE.md, Conventions), for the adopted arm.
