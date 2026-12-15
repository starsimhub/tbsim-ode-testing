# 46: v14's treatment model in the calibration ODE, its checks, and a prior coverage check: summary

**Track:** v4 (`v4/.venv`; tbsim `origin/v4` @ `1fa92cf`, starsim `origin/v4` @ `784457c8`). Design in [README.md](README.md).

## Findings

- **v14's treatment model is built and verified in the calibration engine:** Starsim's ODE with single-year age groups aged by cohort, at 2-month steps, called the cohort ODE here (exp 43; CONVENTIONS.md 8).
  - It adds unnotified private treatment (decision 13) and over-detection by sector (decision 14) to v13's course (`tbode4.TBTreatV12`).
  - It also adds w, the share of returns to TB after unnotified treatment counted as incidence, calibrated with prior U(0, 1) (README, "New in v14").
- **The new parts are exact.** Unnotified flows match their rates to 2e-10, and the share returning to TB matches r_u to 2e-11.
- **With unnotified treatment set to zero, a v14 draw equals v13's model exactly.**
- **Step error is negligible:** every target moves under 0.045% between 2-month and monthly steps.
- **Background death on treatment, estimated before the run, is close enough** (README, "Background death on treatment"). The died share comes out 3.85–3.87% against 3.88% solved, and every target is within 0.3% of solving twice.
- **A whole draw takes 0.80 s:** the frozen start, the solves and 1950–2041. That's against 0.50 s for exp 43's engine without the frozen start and the solves.
- **w matters:** returns after unnotified treatment are 2.4–4.0% of incidence in 2020. Counting none of them rather than all raises Prev_to_inc by 2.4–4.2% and Inc_ratio by 5.6–8.4%.
- **Coverage (stage 2): every target is covered on its own,** with each target's data inside the 5–95% range of 4,000 prior draws.
  - **The closest to an edge:** Prev_to_inc (data at the 92nd percentile), recorded failure (11th), the previously treated share of notifications (12th), relapse by 12 months (13th) and Prev_to_Notif (14th).
  - **No draw meets every target at once,** nor all but three. That's expected with 15 targets in 30 parameters.
- **At exp 37's fitted natural history, v14 leaves burden too low.** With the treatment parameters drawn from their prior, prevalence is 0.44 of the data (5–95% 0.25–0.71), and Prev_to_inc and Prev_to_Notif sit at the far edges. The natural history must be recalibrated with v14, which the calibration will do.
- **The previously treated share of notifications is reachable.** Where the three treatment targets fit, it's 14.5% (9.3–21.4%) at exp 37's natural history, against the target's 12.5–18.6%.
- **The deaths rule cuts away much of the prior's high u_μ** (μ_0 as a share of `sym_dead`). The calibration should be watched for draws piling up against it.

## Stage 0: build and unit tests

The tests are in `v4/tests/test_treat_v14.py` (7 tests). With them, all 46 tests in `v4/tests/` pass, so v13's model is unchanged when the option is off. They check:

- **Over-detection:** s(t) and od(t), as annual means, reproduce the private-sector notes' values (s = 0.107, 0.283 and 0.327 in 2015, 2019 and 2024; od = 0.22–0.33 at f = 0.6).
- **r_n:** its closed form equals the share of notified courses returning to TB in a cohort run of v4's ODE, to 1e-5.
- **The unnotified transition, in a cohort with only treatment:**
  - **v4's ODE:** unnotified starts per notified start equal the rates' ratio to 1e-9, and the share to `relapsing_unnotified` equals r_u to 1e-12. Everyone it moves is previously treated, and notifications leave it out.
  - **Agents (200,000, weekly):** the same two shares, within 4 standard errors.
- **The return state:** `relapsing_unnotified` decays at the relapse rate, and every entrant returns. Both incidence counts give its returns separately: in the ODE equal to the transition's flow, and for agents the same agents step by step.

## Stage 1: checks in the whole model

**The sets:** exp 41's stage 2 sets 0–2, which meet all three treatment targets, each run as a whole draw.

- **Unchanged from exp 41:** natural history, coverage and v13's treatment parameters.
- **f = 0.6** in place of `over_detection`.
- **The new parameters at their prior centres:** u_pre 0.55, u_2019 ÷ u_pre 0.475, u_2024 ÷ u_2019 0.5, ζ 0.13, with all returns counted (w = 1).

### Exactness

| Check | Set 0 | Set 1 | Set 2 |
|---|---|---|---|
| u_pre = 0 against v13's model: largest difference in any target, or in prevalence at any step | 0 | 0 | 0 |
| Unnotified ÷ notified first starts against P(1 + od)θ ÷ θ at mid-step: largest relative error, 1995–2040 | 2.4e-10 | 2.4e-10 | 2.4e-10 |
| Share to `relapsing_unnotified` against r_u: largest relative error | 1.4e-11 | 1.4e-11 | 8.4e-12 |
| Separate return state against one shared relapsing state (w = 1): largest relative difference in any target or in prevalence at any step, every arm | 7e-16 | 7e-16 | 7e-16 |

### What the new parts do at these sets

| | Set 0 | Set 1 | Set 2 |
|---|---|---|---|
| P, unnotified courses per notification: 1995 / 2019 / 2024 | 1.22 / 0.33 / 0.15 | same | same |
| r_n, share of notified courses returning to TB, 2019 | 0.108 | 0.103 | 0.229 |
| r_u, share of unnotified courses returning to TB: 2000 / 2019 | 0.262 / 0.224 | 0.258 / 0.220 | 0.362 / 0.329 |
| Unnotified share of courses, 2019 | 30.1% | 30.2% | 30.1% |
| Returns after unnotified treatment ÷ incidence, 2020 (w = 1) | 2.4% | 2.4% | 4.0% |

### Step halving

Each target at 2-month steps ÷ monthly steps − 1, with one RK4 substep: largest 0.045% (Prev_to_inc), then Prev_to_Notif 0.040%, Mort_ratio 0.030% and Notif_Ratio 0.029%. The closed-form treatment targets don't depend on the step. If the error is first order in the step, 2-month steps are about twice this from exact, inside the 0.1% standard. Full table: `stage1_step_halving.csv`.

### Background death on treatment

b(t) is the background death rate of people starting treatment, estimated before the run (the frozen start's rate by age × each year's population).

| | Set 0 | Set 1 | Set 2 |
|---|---|---|---|
| Estimate ÷ the run's b(t) − 1: 1999 / 2014 / 2023 / 2024 | −0.002 / +0.049 / +0.157 / +0.169 | −0.000 / +0.029 / +0.106 / +0.116 | +0.004 / +0.021 / +0.078 / +0.085 |
| Died share, 2019–2023: solved / given by the run | 3.882% / 3.852% | 3.881% / 3.863% | 3.882% / 3.866% |
| Two passes ÷ one − 1, largest over the targets | −0.29% (η in the run) | −0.19% (relapse by 12 months) | +0.08% (Mort_to_inc) |

The estimate drifts high as the population ages, up to 17% by 2024. But background death is a small part of the died share, so the run's died share stays within 0.03 points of the solved share. The solved 3.88% rather than WHO's 3.90% comes from linear interpolation of h and μ_f between knots.

### Effect of w

Counting no returns after unnotified treatment (w = 0) against all of them (w = 1), relative change in each target:

| Target | Set 0 | Set 1 | Set 2 |
|---|---|---|---|
| Prev_to_inc | +2.5% | +2.4% | +4.2% |
| Mort_to_inc | +1.4% | +1.4% | +2.3% |
| Inc_ratio | +5.6% | +5.6% | +8.4% |

Inc_ratio moves most because unnotified treatment, and so its returns, falls between 2015 and 2024.

### Targets at these sets

These sets fit exp 41's model, so with unnotified treatment at the prior's centre they show where v14 moves the fit (2-month steps, w = 1; data as 95% intervals):

| Target | Set 0 | Set 1 | Set 2 | Data's 95% interval |
|---|---|---|---|---|
| Prevalence, 15+, per 100,000 | 193 | 122 | 132 | 249–388 |
| Prev_to_inc (years) | 1.37 | 1.54 | 1.36 | 1.61–2.73 |
| Prev_to_Notif (years) | 4.06 | 4.24 | 3.70 | 1.77–2.88 |
| Notif_Ratio | 1.31 | 1.18 | 1.20 | 1.17–1.73 |
| Recorded failure | 0.83% | 0.41% | 0.82% | 0.27–0.90% |
| Relapse by 12 months | 6.0% | 6.3% | 11.7% | 2.7–13.5% |
| η, hidden failure | 1.0% | 2.7% | 6.0% | 0.7–10.0% |
| Previously treated share of notifications | 10.9% | 11.0% | 20.5% | 12.5–18.6% |

- **Unnotified treatment cuts prevalence** to 0.3–0.6 of the data at exp 37's natural history, and pushes Prev_to_Notif above its interval. The natural history needs recalibrating with v14.
- **The treatment targets stay met.** Their closed forms don't depend on unnotified treatment.
- **The previously treated share brackets the target across the sets.** Stage 2 asks where it falls across the prior.

The full output is in `stage1_summary.out`.

## Stage 2: the coverage check

**The two arms,** each a whole draw: the frozen start, the solves and 1950–2041, at 2-month steps. A draw whose force of infection × step exceeded 0.5 was rerun at four RK4 substeps.

- **Prior:** 4,000 draws from the joint prior of all 30 parameters.
- **Anchored:** 2,000 draws taking the natural history and coverage from exp 37's posterior, and the 12 treatment parameters and w from their prior.

### What happened to the draws

| | Prior | Anchored |
|---|---|---|
| Usable | 1,406 (35%) | 1,654 (83%) |
| No untreated equilibrium (`beta`'s prior) | 1,790 (45%) | 0 |
| Rejected: deaths rule broken | 593 (15%) | 335 (17%) |
| Rejected: μ_f < 0 | 211 (5%) | 11 (1%) |
| Rerun at four substeps | 501 | 0 |
| Seconds per usable draw (median, 4 at once) | 0.96 | 1.03 |
| Died share given by the run's own background deaths (median; solved 3.88%) | 3.865% | 3.865% |

- **Most rejections come from u_μ and `sym_dead_frac`:**
  - **u_μ**, μ_0 as a share of `sym_dead`(2024): the rejected share rises from 14% in its lowest fifth to 81% in its highest (prior arm), and from 0% to 67% (anchored).
  - **`sym_dead_frac`**, the fall in `sym_dead` by 2024: 88% of draws are rejected in its highest fifth, where `sym_dead` ends lowest.
  - **Both come from the deaths rule:** TB death on treatment mustn't exceed `sym_dead`.
  - **No other parameter changes the rejected share by more than a few points.**
- **So the rejections shift the prior in effect.** Among draws reaching the solves, u_μ's median moves from 0.50 to 0.38 once rejected draws are left out, and `sym_dead_frac`'s from 0.50 to 0.42. Every other parameter moves under 1%.
  - **Comparing a posterior with its prior** should use this effective prior, the accepted draws' distribution. Otherwise the shift would look like information from the data.
  - **Not changed for now** (user, 2026-12-14): calibrating μ_f and h later (decision 1(b)) would turn the conflict into a likelihood trade-off.
- **The deaths rule doesn't bind where the fit is good.** Among the 50 best-fitting draws, the largest TB death hazard on treatment is a median 0.73 (prior arm) and 0.76 (anchored) of `sym_dead`. 6% and 12% of them are above 0.9.
- **Prevalence, Prev_to_inc and Prev_to_Notif are rarely met together.** Unnotified treatment shortens prevalent duration without adding notifications.
  - **Prior arm:** of 1,406 usable draws, 14 meet prevalence and Prev_to_Notif together, 5 also meet Notif_Ratio, and 1 also meets Prev_to_inc.
  - **Anchored:** 1 meets the first pair.
  - **Those draws** have high 2024 coverage (median 0.80 against 0.62) and high f. Exp 47 tests whether a point fit can meet every target.
- **The draws rerun at four substeps are runaway epidemics,** with median prevalence 8.7% and median `beta` 62. None has prevalence inside the target's interval, and none is among the 50 best-fitting draws.

### Coverage, target by target

Each cell: where the data's centre falls among usable draws (percentile), and in brackets the share of draws inside the data's 95% interval.

| Target | Data (95% interval) | Prior | Anchored |
|---|---|---|---|
| Prevalence, 15+, per 100,000 | 310 (249–388) | 30th (4%) | **100th** (1%) |
| Asymptomatic share | 0.65 (0.58–0.72) | 35th (64%) | 9th (84%) |
| Prev_to_inc (years) | 2.10 (1.61–2.73) | 92nd (37%) | **99.9th** (20%) |
| Mort_to_inc | 0.112 (0.087–0.144) | 62nd (43%) | 93rd (62%) |
| Prev_to_Notif (years) | 2.25 (1.77–2.88) | 14th (28%) | **0.8th** (11%) |
| Inc_ratio | 0.81 (0.65–1.01) | 48th (59%) | 80th (92%) |
| Mort_ratio | 0.73 (0.58–0.93) | 53rd (47%) | 50th (82%) |
| Prev_2040_ratio | 0.81 (0.56–1.17) | 59th (58%) | 73rd (81%) |
| ProgressionY1 | 0.052 (0.044–0.063) | 70th (13%) | 48th (95%) |
| ProgressionRatio | 0.66 (0.58–0.76) | 73rd (31%) | 67th (97%) |
| Notif_Ratio | 1.42 (1.17–1.73) | 41st (45%) | 93rd (37%) |
| Recorded failure | 0.52% (0.27–0.90%) | 11th (14%) | 12th (14%) |
| Relapse by 12 months | 6.8% (2.7–13.5%) | 13th (45%) | 13th (46%) |
| η, hidden failure | 3.5% (0.7–10.0%) | 59th (79%) | 58th (81%) |
| Previously treated share of notifications | 15.5% (12.5–18.6%) | 12th (13%) | 20th (26%) |

Bold: data outside the 5–95% range.

- **Under the prior, every target is covered.**
- **Prior arm, joint coverage:** no draw is inside every target's interval, nor all but three. The best misses four: prevalence, ProgressionRatio, relapse by 12 months and the previously treated share.
  - **Inside every target in a group:** 0.1% of draws for the burden targets, 11% for notifications, 7.6% for treatment, 5.5% for progression.
- **Anchored arm:**
  - **Burden and notifications move off the data:** at exp 37's natural history and coverage, unnotified treatment leaves prevalence too low, too short a duration relative to incidence, and too few notifications relative to prevalence.
  - **Treatment and progression still fit:** 7.4% of draws meet all three treatment targets and 91% both progression targets.
  - **The best draws** miss three targets: prevalence, Prev_to_Notif and Notif_Ratio.
- **No sign of priors too narrow:**
  - **No parameter piles up at a bound** among the draws meeting any one target.
  - **Where the draws meeting a target lean:** recorded failure pulls κ up (median at the 86th percentile of all draws) and α up (70th); relapse by 12 months and the previously treated share pull α up (77th and 76th).

### w

- **Returns after unnotified treatment** are 4.1% of incidence counting them all in 2020 (median; 5–95% 1.3–10.2%) in the prior arm, and 4.0% (1.6–9.0%) anchored.
- **w moves the incidence targets the way stage 1 found:**
  - **Rank correlations, anchored:** −0.29 with Inc_ratio and −0.15 with Prev_to_inc, smaller than the other parameters' effects.
  - **Where w ends up:** among the 50 best-fitting draws, its median is 0.68 (prior arm) and 0.56 (anchored), so the data don't yet favour either end.

### The previously treated share of notifications

| | Prior | Anchored |
|---|---|---|
| All usable draws, median (5–95%) | 28.4% (12.2–55.4%) | 22.3% (11.4–34.2%) |
| Draws meeting all three treatment targets, median (5–95%) | 21.0% (9.2–48.9%), 107 draws | 14.5% (9.3–21.4%), 122 draws |
| Same, × recording probability q = 0.6 / 0.9 | 12.6% / 18.9% | 8.7% / 13.0% |

- **Anchored, among draws meeting the treatment targets, the share rises with:** a lower α (rank correlation −0.72), and a higher ζ (+0.46) and u_2019 ÷ u_pre (+0.34).
  - **α, adherence:** lower adherence means more failed courses.
  - **ζ:** more people return to TB after unnotified treatment.
  - **u_2019 ÷ u_pre:** more unnotified treatment in 2019.
- **WHO's 15.5% falls inside the 5–95% range of these draws,** so the narrow target, Beta(84, 460), can be met.
- **The previously treated share of prevalent TB stays far below the survey's 26.5%:** median 10.8% anchored (5.7–17.0%), and an odds ratio of 0.43 against the notifications share, where the data's is 2.0. As planned (decision 11), it's an output, not a target.

Full tables and figures: `stage2_<arm>_summary.out`, `_coverage.csv`, `_coverage.png` and `_notif_pt.png`. Stage 2 was run after w was added, so its draws differ from those of the first run without w (w adds a dimension to the unit cube).
