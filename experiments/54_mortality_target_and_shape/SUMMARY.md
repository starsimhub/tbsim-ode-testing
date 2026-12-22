# 54: a mortality ÷ prevalence target, and the shape of the fall in the TB death rate — findings

**Status:** complete. Four SMC runs on Coiled — one seed for arms 1 and 2, two for arm 3 — plus exp 53's arm 2 as the fourth cell of the 2 × 2.
**Adopted:** **arm 3** — Mort_to_Prev with an exponential fall in the TB death rate.
**Track:** v4 (`v4/.venv`; tbsim `origin/v4` @ `1fa92cf`, starsim `origin/v4` @ `784457c8`, 4.0.0rc7), calibration code in `tbode4.calib`.

Both changes work, and they are needed together. Replacing Mort_to_Inc with a mortality ÷ prevalence target pulls TB mortality down, but on its own it leaves the model outside the data interval; an exponential rather than linear fall in the untreated TB death rate carries it the rest of the way, and is preferred on evidence whichever mortality target is used. Prevalence ÷ incidence rises with mortality, as the mechanism predicted, so the calibration's two standing misses do have one cause. No other target moves materially.

## What was run

The 2 × 2 is over the mortality target and the shape of the fall in `sym_dead`, the death rate of untreated symptomatic TB. Each cell is a separate SMC run of 1,000 draws (`moved=0.9999`, `max_moves=100`), 37 parameters and 20 targets; no parameter is added or removed in any cell.

| Cell | Mortality target | `sym_dead`'s fall | Log evidence | Points | Hours |
|---|---|---|---|---|---|
| exp 53 arm 2 | Mort_to_Inc | Linear | 4.66 / 4.46 (two seeds) | 425,000 / 424,000 | 4.5 / 3.3 |
| Arm 1 | **Mort_to_Prev** | Linear | 0.77 | 425,000 | 3.4 |
| Arm 2 | Mort_to_Inc | **Exponential** | 6.30 | 425,000 | 3.2 |
| Arm 3 | **Mort_to_Prev** | **Exponential** | 3.88 / 3.90 (two seeds) | 425,000 / 424,000 | 3.4 / 3.4 |

Every run reached β = 1 in 12 stages with 23–24% of proposals accepted and about 1,000 distinct points, and **no draw was rejected in any arm**: exp 53's parameterisation of μ_f as a share of the deaths rule's limit holds by construction under the exponential shape too, as stage 0's 100,000 prior draws predicted. Arms 1 and 3 ran at commit `380b994` (arm 3's second seed at `c585fc0`, which changes only which arm the launcher's second-seed unit names) and arm 2 at `d34379c`; the difference between them is where the new target's value is read from, which arm 2 does not use, and arm 2's 20 targets are identical to exp 53 arm 2's to 0.0. Every number below for arm 3 is from its two seeds pooled.

## 1. The exponential fall is preferred, under either mortality target

Log evidence may be compared only within a mortality target, since a changed likelihood changes the evidence scale. Within each:

| Mortality target | Linear | Exponential | Gain |
|---|---|---|---|
| Mort_to_Inc | 4.56 (exp 53 arm 2, mean of two seeds) | **6.30** (arm 2) | **+1.74** |
| Mort_to_Prev | 0.77 (arm 1) | **3.89** (arm 3, mean of two seeds) | **+3.13** |

Arm 3's two seeds differ by 0.02 and exp 53's by 0.20, so both gaps are far clear of the Monte Carlo noise.

## 2. The new target needs the new shape to be met

Each cell fits one mortality quantity and predicts the other, so both are computed for all four from the rerun draws (100 an arm). Medians (95%); * marks the one that cell fits.

| | Data (95%) | exp 53 arm 2 | Arm 1 | Arm 2 | Arm 3 |
|---|---|---|---|---|---|
| **Mort_to_Prev** (deaths 2019–21 ÷ prevalence 15+ 2020) | 0.0537 (0.0384–0.0751) | 0.0909 ✗ | 0.0771 * ✗ | 0.0850 ✗ | **0.0662 * ✓** |
| **Mort_to_Inc** (deaths 2024 ÷ incidence 2024) | 0.1122 (0.0875–0.144) | 0.123 * ✓ | 0.115 ✓ | 0.118 * ✓ | 0.099 ✓ |

**Arm 1 is the informative failure.** Fitting Mort_to_Prev with a linear fall moves the model only from 0.0909 to 0.0771 — about a third of the way — and leaves it outside the data interval. The target alone is not enough; the model cannot reach it without a freer path for the death rate. Arm 3 reaches 0.0662, comfortably inside the interval, so the two changes are complements rather than alternatives.

**Mort_to_Inc remains satisfied everywhere,** including in the arms that no longer fit it. That is worth stating plainly: the old target was never violated, it was simply uninformative about the mortality level, because the model's incidence was high enough to absorb the discrepancy. Arm 3 predicts it at 0.099 against a target of 0.112, inside the interval and on the opposite side from the cells that fit it.

![Mortality level, both mortality quantities, and the death rate's path](fig_mortality.png)

*TB mortality against WHO's bounds (left); both mortality quantities for all four cells, filled where the cell fits that target (middle); the untreated TB death rate's path, which is the only thing the shape changes (right).*

## 3. Prevalence ÷ incidence rises with mortality, as predicted

Prev_to_Inc was the one target the calibration still missed in practice, sitting on the very edge of its interval. It moves with the mortality level:

| | exp 53 arm 2 | Arm 1 | Arm 2 | Arm 3 | Target |
|---|---|---|---|---|---|
| Prev_to_Inc | 1.61 | **1.78** | 1.62 | **1.72** | 2.10 (1.61–2.73) |

Both Mort_to_Prev arms move it up by 0.11–0.17, and both Mort_to_Inc arms leave it where it was — so the move tracks the target, not the shape. This is the mechanism the design predicted: `sym_dead` is both a death rate and an exit from symptomatic TB, so lowering it removes deaths and lengthens episodes at once, raising prevalence relative to incidence. **The two standing misses have one cause.**

It is a partial fix, not a complete one. Arm 3's 1.72 is inside the interval with room to spare but still well below the data's 2.10, and the asymptomatic → non-infectious rate stays at 0.90 per year against the prior's centre of 1.37 — the sign that the model is still compensating for an incidence count that includes short subclinical episodes. The incidence definition, the next item on the Plan, remains a live question.

## 4. Mortality against WHO's bounds: much closer, inside at two years of four

The check that stands in for the level targets at 2005 and 2015 that the design deliberately leaves out. Posterior medians of TB mortality per 100,000, against WHO's pulmonary-scaled HIV-negative estimate; "ok" means the median is inside WHO's 95% bounds, otherwise the ratio to WHO's central estimate.

| Year | WHO (95%) | exp 53 arm 2 | Arm 1 | Arm 2 | Arm 3 |
|---|---|---|---|---|---|
| 2005 | 38.8 (29.2–49.9) | 72.4 ×1.86 | 61.3 ×1.58 | 66.8 ×1.72 | **53.7 ×1.38** |
| 2015 | 21.2 (15.9–27.2) | 37.5 ×1.77 | 29.9 ×1.41 | 32.9 ×1.55 | **26.8 ok** |
| 2020 | 15.8 (12.3–19.7) | 28.1 ×1.78 | 22.9 ×1.45 | 25.1 ×1.59 | **20.4 ×1.30** |
| 2024 | 15.5 (12.0–19.4) | 22.2 ×1.43 | **18.7 ok** | 20.6 ×1.33 | **16.8 ok** |

Arm 3 cuts the gap by roughly half at every year — from 1.86× to 1.38× at 2005, and from 1.78× to 1.30× at 2020 — and comes inside WHO's bounds at 2015 and 2024. It is still outside at 2005 and 2020, though 2020's 1.30× is close to the upper bound. So the level-plus-ratios structure is holding the series together in the sense that fixing 2019–2021 improves every year by a similar factor, and the residual is a level error that persists across the whole period rather than a shape error the ratios failed to catch. A second level target at 2015 would not add much: it would restate the same systematic WHO uncertainty and push on the same two parameters.

Prevalence is unmoved by any of this — every arm fits the survey point — so the remaining gap is in the model's mortality per prevalent case, not in its burden overall.

## 5. What the shape actually changes

Not what the design predicted. The reasoning in the README was that an exponential fall between fixed endpoints is proportionally constant, so it would raise the death rate's 2024 ÷ 2015 ratio from 0.662 to 0.739 and carry Mort_Ratio with it. At the refitted posterior that is not what happens: the endpoints move too.

| Cell | Shape | `sym_dead` 1995 | 2005 | 2015 | 2024 | Rate 2024 ÷ 2015 | Rate 2015 ÷ 2005 |
|---|---|---|---|---|---|---|---|
| exp 53 arm 2 | Linear | 0.477 | 0.376 | 0.273 | 0.179 | 0.663 | 0.728 |
| Arm 1 | Linear | 0.425 | 0.334 | 0.244 | 0.163 | 0.676 | 0.735 |
| Arm 2 | Exponential | 0.652 | 0.408 | 0.255 | 0.168 | 0.663 | 0.633 |
| Arm 3 | Exponential | 0.550 | 0.337 | 0.206 | 0.133 | 0.650 | 0.620 |

The 2024 ÷ 2015 rate ratio is essentially the same in every cell (0.65–0.68). What the exponential buys is a much higher 1995 level for a *lower* 2024 level — arm 3 starts at 0.550 and ends at 0.133, against arm 1's 0.425 and 0.163 — with the fall front-loaded into 1995–2005, where the 2015 ÷ 2005 rate ratio drops from 0.735 to 0.620. In other words the exponential does not tilt the recent trend; it lets the model put a steeper decline early and a lower level late, which is what reaching the 2019–2021 mortality target requires while keeping 1995's burden plausible.

Mort_Ratio (TB deaths 2024 ÷ 2015, target 0.732) therefore improves only slightly, from 0.598 to 0.625 under Mort_to_Inc and to 0.619 in arm 3. Every cell sits inside its 95% interval (0.578–0.927), so this is not a failure, but the ratio remains low and the shape change is not the reason the arms differ.

## 6. Nothing else moves

Every one of the other 18 targets is met in all three arms, with posterior predictives within a few per cent of exp 53's. The treatment block is untouched: the four recorded outcome shares, the three lost-share targets, relapse within 12 months and hidden failure are all within 0.002 of exp 53 arm 2's, and WHO's whole 1999–2023 outcome series is reproduced as it was.

![WHO's recorded treatment outcomes against the model's](fig_shares_by_year.png)

*WHO's four recorded outcome shares by cohort year against arm 3's; unchanged from exp 53, confirming the mortality changes do not disturb the treatment fit.*

![True against recorded treatment outcomes, arm 3](fig_recorded_arm3.png)

*The standing treatment-outcomes figure for the adopted arm: what truly happens to people starting a notified course (2019–2023 starts) against what WHO records, and a notified against a private course for someone with TB.*

![Posterior trajectories](fig_trajectories.png)

*The standing trajectories figure, drawn as in exps 49–53, with exp 53 arm 2's medians dashed. The exponential arms' historical burden is markedly lower: 15+ prevalence in 1980 is about 460 per 100,000 in arm 2 and 600 in arm 3, against 750 for arm 1.*

The one visible side effect is in the historical trajectory. Because the exponential arms put a steeper fall early, their burden before 2000 is lower — 1990 incidence of 283 per 100,000 in arm 3 against 362 in exp 53 arm 2, and 1990 mortality of 101 against 123. There is no data before 2000 to judge this against, so it is a consequence to note rather than a result.

## 7. Two diagnostics worth recording

**The deaths rule binds more, for a benign reason.** Arm 3's v (μ_f as a share of the rule's limit, prior U(0, 1)) has a median of 0.842 with 31.0% of the posterior above 0.9, against 10% by construction and 8.2% in exp 53 arm 2. Taken at face value that is CONVENTIONS.md 9's trigger for revisiting the rule. It is not: in absolute terms the largest TB death rate on treatment over a course **falls**, from 0.141 per year in exp 53 arm 2 to 0.116 in arm 3, and so does the rate on the cure track (0.080 → 0.042). The margin rises because the rule's ceiling is the untreated death rate, which this experiment pushes down faster (0.179 → 0.133 per year at 2024). Death on treatment relative to untreated TB rises; death on treatment does not.

**The 0.05 endpoint of `sym_dead`'s reparameterisation still does not bind,** as the design asked be checked. Arm 3's `sym_dead_2024` is 0.133 per year with `frac` at 0.827 (95% 0.604–0.913), so the posterior does not approach the 0.05 floor and no change is needed there — in line with the decision not to revisit it (user, 2026-12-18 and 2026-12-19).

## 8. Adoption, and what it rests on

**Arm 3 is adopted:** Mort_to_Prev with an exponential fall in `sym_dead`. It is the only cell inside the mortality level's data interval; it predicts the Mort_to_Inc it does not fit as well as the cells that do; it is preferred on evidence over arm 1 by 3.13; it carries Prev_to_Inc inside its interval; it brings TB mortality inside WHO's bounds at 2015 as well as 2024; and it costs nothing on the other 18 targets.

**The two seeds agree.** By exp 49's test — each seed's median inside the other seed's central 50% — **33 of arm 3's 37 parameters agree**, slightly better than exp 53's 32 of 37 at the same size and settings. The four that do not are `asy_sym` (0.94 SD apart), `sym_asy` (0.90), `omega` (1.10) and `x_u` (1.12). Three of them are the near-prior parameters exp 55 is designed to address, whose posteriors are wide and flat, so a seed's median moves easily within them; `asy_sym`/`sym_asy` are the natural-history ridge exp 53 also found. Log evidence agrees to 0.02 and every reported prediction is from the pooled draws, so no conclusion here rests on a single seed. Individual marginals for those four should still not be quoted from one seed. Whether two seeds are needed at all is an open question on the Plan.

**Parameters.** `sym_dead_1995` is the parameter the changes move most (0.550 in arm 3 against 0.477 in exp 53 arm 2, with `frac` up from 0.695 to 0.827); `beta` falls from 18.1 to 14.7. The treatment parameters, μ_f's knots and h's four knots are all unchanged. Full tables in `summary_parameters.csv`.

![Parameters by arm](fig_parameters.png)

*Each parameter's posterior by arm against the shared prior, with exp 53 arm 2 dashed.*

![Targets by arm](fig_targets.png)

*Each target's posterior predictive against its data interval. An arm has no line on the mortality target it does not fit; both are in fig_mortality.*

## Files

- `analysis.py` — tables (`tables`), the 300 posterior reruns (`reruns`) and the figures (`figures`)
- `summary.out`, `reruns.out` — the full text output behind every number here
- `summary_runs.csv`, `summary_agreement.csv`, `summary_targets.csv`, `summary_parameters.csv`, `summary_deaths_rule.csv`, `summary_sym_dead.csv`, `summary_mortality.csv`, `summary_who_mortality.csv`, `summary_shares_by_year.csv`
- `reruns_trajectories.csv`, `reruns_outcomes.csv`, `reruns_by_year.csv` — the raw rerun output behind the figures
- `smc_arm{1,2}_seed1.obj`, `smc_arm3_seed{1,2}.obj` — the SMC runs; `coiled/logs/prod1/` and `coiled/logs/seed2/` their logs
