# 41: Revising the treatment design after exp 40's solves: summary

**Track:** v4 (tbsim `a2ae583`, starsim `0089ac0f`; `versions.json`). Stage 2's agents ran on zebra, whose checkout is older; the code was synced from the local working tree.

The treatment model ([treatment_parameters_v13.docx](../../methods/treatment/treatment_parameters_v13.docx), v13) draws each course onto a cure track (probability c = α × 0.95, α an adherence factor) or a fail track. Fail-track completers relapse (share σ), are hidden failures (a share κ of the rest, recorded as successes), or are recorded failures, who restart at once. The loss to follow-up hazard h and the fail track's TB death rate μ_f are solved in each draw to give WHO's lost and died shares. v13 makes five changes to v12, which was tested in [exp 40](../40_treatment_v12_build/SUMMARY.md). The first three came from exp 40, the last two from this experiment's first stage 1 run:

1. κ is drawn from U(0, 1). η, the hidden failures' share of recorded successes, is then an output, with a weak target, Beta(2.5, 60).
2. The deaths rule judges a course for the person starting it. In each phase, the TB death hazard averaged over the two tracks must be at most `sym_dead` (rule A).
3. The previously treated share has one broadened target, Beta(15.5, 59.5), on the notifications share.
4. Relapse timing, one exponential delay, is calibrated over a wider prior: half-life U(2.5, 7.5) months, so eventual relapse is 1.04–1.49 × relapse by 12 months.
5. The risk of new disease after cure is calibrated: `rr_reinfection_treat` = π + ω (1 − π), ω ~ U(0, 1), with π the natural history's reinfection risk ratio.

**Findings:**

- **The changes return most of the prior:** 87.9% of prior draws are usable, against 6.1% under v12. Rejection no longer depends on α, σ or κ.
- **The treatment-outcome targets are met in a corner about twice the size of v12's.** Recorded failure and relapse by 12 months are both met by 8.6% of draws, and all three treatment targets by 7.6%. As likelihood weights, the three targets leave an effective sample size of 496 of 8,791. α is pushed to 0.84–0.95, against its prior's upper bound of 0.95.
- **A tension between the relapse target and the previously treated share of notifications, which changes 4 and 5 ease but don't remove.** Where all three treatment targets are met, the notifications share is 9.8% (5–95%: 6.4–14.1%), below WHO's 15.5% and the broadened target's 20.7%. Adding the share target to the weights (an effective sample of 33 runs, so only indicative) raises the share to 12.5% (8.4–15.7%), mainly by lowering α, a calibrated parameter, to 0.85, which puts relapse by 12 months at 10.7%, in the upper half of its target. Within their priors the half-life and ω are each worth about a point on the share; α dominates it.
- **The deaths rule meets the requirement for people starting treatment, and almost for the fail track (stage 1b).** More coverage, half the loss to follow-up and α + 0.05 each lower TB deaths, per start and per person with symptomatic TB, at every usable draw, and lower total TB deaths in 2026–2035 in every full run. Halving loss to follow-up raises TB deaths per fail-track start slightly in 45% of draws (87% of those meeting the treatment targets), by at most 0.33%.
- **Agents match `fastode_age` with v13's course (stage 2).** Weekly agents against `fastode_age` at weekly steps, at 3 sets and 3 arms (as specified, a stress test, and treatment from other starting states): pooled from 1995, prevalence 0.999 and every rate per prevalent case, η and the previously treated shares within 0.4% (recorded failure, the rarest, 0.98 ± about 0.02). No pitfall check fails.
- **The prevalence share stays low:** 8.5% (at most 18%), against the survey's 26.5%. Its odds ratio against the notifications share is at most 0.76, against 2.0.
- **A draw costs 1.57 s at monthly steps (stage 3), 1.16× exp 37's model.** Monthly ÷ weekly steps, most targets move by under 0.1%; the previously treated shares move by up to 0.36%, and mortality ÷ incidence by 0.26% at one set, each far inside its target's uncertainty.

## Stage 0: the code

`TBTreatV12` and `fastode_age.tx_options_v12()` already take κ as an input, so the model is unchanged. New in `tbode4`:

- **`solve_v13()`:** solves h and μ_f, which don't depend on κ, as `solve_v12()` does. It takes κ as drawn and returns η = κF ÷ (true cures + κF), where F is the failures among completers. It rejects a draw only for μ_f < 0 or no solution.
- **`tb_death_on_treatment()`:** rule A's quantity. For each phase k it gives m̄_k = [c S_cure,k μ_cure,k + (1 − c) S_fail,k μ_fail,k] ÷ [c S_cure,k + (1 − c) S_fail,k], where S_jk is track j's share still on treatment at the start of phase k.
- **`fastode_age.tx_targets_v13()`:** reads from a run:
  - η over 2019–2023, from completions;
  - the previously treated share of notifications in 2019;
  - the previously treated share of prevalent TB at 15+ on 1 January 2020;
  - the odds ratio between the two shares.
- **`outcome_shares_v12()`** also returns η.

**Tests:** 4 more in `v4/tests/test_treat_v12.py`, and all 37 tests in `v4/tests/` pass. They check that:

- `solve_v13()` inverts `solve_v12()`'s κ;
- a draw that v12 rejects for κ > 1 is feasible at every κ;
- the averaged hazard matches its closed form and a brute-force calculation in small steps, and is largest at the start of each phase;
- η from a cohort run matches the closed form.

On exp 40's draws, `tb_death_on_treatment()` reproduces `deaths_check.py`'s 88.7%.

## Stage 1: the solves across the prior

**Design** ([sweep.py](sweep.py); summary [sweep_summary.out](sweep_summary.out) and [sweep.png](sweep.png), from [sweep_summary.py](sweep_summary.py)):

- **The draws:** exp 40's stage 2, with v13's changes. There are 10,000 prior draws of α U(0.6, 0.95), σ U(0.5, 0.9), κ U(0, 1), u U(0, 1), the relapse half-life U(2.5, 7.5) months and ω U(0, 1), where μ_0 = u × `sym_dead`(2024) is TB death in the first 2 months.
- **The pairing:** each draw is paired with one of exp 37's 200 posterior draws, which fixes natural history, coverage and `sym_dead`. Exp 40's seed and draw order are kept, so α, σ, u and the pairing are the same draw for draw. The half-life and ω are drawn last.
- **How the runs came about:** stage 1 first ran with the half-life fixed at 3.5 months and `rr_reinfection_treat` = π. Its results led to changes 4 and 5 (the quick test below), and stage 1 was rerun with them. The solves' draws are otherwise identical, so everything but relapse timing and the full runs is unchanged.
- **The solves:** h and μ_f are solved at the knots of WHO's lost share (1999, 2003, 2014, 2023), and rule A is checked at each knot. Recorded failure, relapse by 12 months and η are computed over 2019–2023 from the closed form.
- **Full runs:** `fastode_age` at monthly steps, 1950–2050, for 1,000 usable draws.

### Which draws are usable

| Reason a draw is rejected | Share of all draws |
|---|---|
| μ_f < 0 (μ_0 alone gives more than WHO's died share) | 0.9% |
| The deaths rule (rule A) | 11.2% |
| κ > 1 (v12 only; 35.3% in exp 40) | none |
| **Usable** | **87.9%** (exp 40: 6.1%) |

- **No tilt on α, σ, κ, the half-life or ω:** 87–89% of draws are usable in every fifth of each one's prior. Neither of the last two enters the solves for h and μ_f.
- **The deaths rule cuts the top of u's prior.**
  - It fails only in 2023, where `sym_dead` is lowest, and holds at every earlier knot.
  - It fails where early deaths are already near `sym_dead`: 47% of draws are usable in u's top fifth, and all draws below u ≈ 0.6.
  - The averaged hazard ÷ `sym_dead` has a median of 0.49 in 1999 and 0.75 in 2023.
- **The fail track alone dies faster than untreated TB** (μ_f > `sym_dead`) in 29% of usable draws in 1999 and 49% in 2023. The rule allows this. Stage 1b checks that it doesn't make cutting loss to follow-up harmful.

### The treatment-outcome targets

From the closed form, over the 8,791 usable draws. The values are the share of draws within each target's 95% interval.

| Target | Model, median (5–95%) | Target, mean (95% interval) | Within |
|---|---|---|---|
| Recorded failure, % of starts | 2.5% (0.2–9.9%) | 0.54% (0.27–0.90%) | 14.3% |
| Relapse by 12 months, % of true cures | 14.8% (5.2–27.7%) | 7.1% (2.7–13.5%) | 43.8% |
| η, hidden ÷ recorded successes | 3.0% (0.3–11.0%) | 4.0% (0.7–10.0%) | 80.4% |
| Recorded failure and relapse | | | 8.6% (759 draws; exp 40: 3.7% of its feasible draws, 235) |
| All three | | | 7.6% (667 draws) |

**The targets as likelihood weights.** I weighted the usable draws by the product of the three targets' Beta densities:

- **Effective sample size:** 496 of 8,791, or 562 without the η target.
- **Weighted 5–95% ranges:**
  - α 0.84–0.95 (the relapse target);
  - κ 0.55–0.92 (the recorded-failure target, given α and σ);
  - σ 0.55–0.88, u 0.04–0.86 and the half-life 2.8–7.2 months, close to their priors. ω doesn't enter these targets.
- **η:** weighted median 0.024 (0.007–0.054). The η target moves it a little from what the other two targets imply (median 0.023), as a weak target should.
- **α at its bound:** its prior's upper bound, 0.95, is inside the weighted range. α × 0.95 gives the cure-track share, so the relapse target is asking for c close to 0.90 or above.

### The previously treated shares (full runs)

| Output | Median (5–95%) | Target or data | Within |
|---|---|---|---|
| Share of notifications, 2019 | 17.4% (7.6–27.0%) | broadened target 20.7% (12.4–30.5%) | 74.9% (exp 40: 81.4%) |
| Share of prevalent TB, 15+, 2020 (an output) | 8.5% (3.9–13.8%), at most 18.1% | survey 26.5% | — |
| Odds ratio between the two (an output) | 0.46 (0.31–0.59), at most 0.76 | 2.0 | — |

η from the runs' completions matches the closed form within 2.5e-5. Against exp 37's treatment at the same posterior draws, burden falls as in exp 40: prevalence ×0.86 (0.68–1.07), mortality in 2024 ×0.81.

**The notifications share, where the cohort solves meet each treatment target:**

| Runs meeting | Runs | Notifications share, median (5–95%) | Within the broadened target | Within WHO's alone (12.6–18.7%) |
|---|---|---|---|---|
| Recorded failure | 127 | 13.9% (6.8–23.3%) | 59.8% | 38.6% |
| Relapse by 12 months | 416 | 11.6% (6.8–17.5%) | 42.8% | 37.0% |
| η | 789 | 17.2% (7.8–26.5%) | 75.9% | 33.0% |
| All three | 56 | 9.8% (6.4–14.1%) | 26.8% | 25.0% |

- **What drives it:** the share's rank correlation is −0.96 with α and +0.87 with relapse by 12 months. Fitting relapse needs high α, so few courses fail, and few treated people come back to be notified again. Across the prior the half-life and ω barely register (+0.01 each); at a given α each is worth about a point (quick test below).
- **Previously treated notifications come from five routes:** relapse, hidden failure, loss to follow-up without cure, restarts after recorded failure, and new disease after cure (reinfection at `rr_reinfection_treat`). The first four are each small where the treatment targets fit.
- **Not caused by broadening:** WHO's 15.5% alone is met by 25% of the runs that meet all three treatment targets. The broadened target, centred higher, makes it slightly worse.
- **All four targets as likelihood weights** on the 1,000 runs (effective sample size 33, so rough):

  | Weighted by | Notifications share | Relapse by 12 months | α | Half-life, months | ω |
  |---|---|---|---|---|---|
  | The three treatment targets | 8.3% (6.1–13.0%) | 6.8% | 0.92 (0.84–0.94) | 5.2 (2.6–7.2) | 0.53 (0.07–0.98) |
  | Plus the broadened share | 12.5% (8.4–15.7%) | 10.7% (6.9–14.7%) | 0.85 (0.78–0.90) | 5.7 (2.7–7.3) | 0.58 (0.14–0.95) |

  Weighted medians (5–95%). The share's target pulls relapse to the upper half of its interval and α down; it leans only slightly on the half-life and ω. The joint fit sits in the lower tail of the share's target (its density at 12.5% is about a quarter of its peak).
- **Broadening the relapse target helps little** ([sweep_summary.out](sweep_summary.out)). With the same mean (7.1%) and a 95% interval up to 14.6%, 16.5% or 19.0%, the share weighted by all four targets is 12.8%, 13.1% and 13.4%. The extra share is bought with relapse by 12 months: its weighted median rises from 10.7% to 11.1%, 11.7% and 12.8%, near or above the highest Indian programme estimate (13.1%), with α down to 0.81. A broader relapse target moves the fit along the same trade-off rather than easing it.

### More relapse, or more new disease after cure? (a quick test)

Run on stage 1's first run (half-life 3.5 months, `rr_reinfection_treat` = π), to choose changes 4 and 5. With the half-life fixed, nearly all relapse comes within a year (91% by 12 months), so the relapse target caps relapse overall. The user asked for more relapse rather than more cures. [relapse_tail_check.py](relapse_tail_check.py) ([relapse_tail_check.out](relapse_tail_check.out)) tests how much that, and more new disease after cure, can raise the notifications share:

- **Method:** a longer half-life stands in for any later tail. What matters is M, eventual relapse ÷ relapse by 12 months. Only relapse by 12 months depends on the half-life, so for each half-life the draws meeting all three treatment targets are re-selected from stage 1's closed-form outputs (relapse by 12 months rescaled to that half-life, so the selection doesn't depend on the run's own half-lives). Up to 150 of them are then rerun at that half-life.
- **A second lever, new disease after cure:** cured people go to `treated`, reinfected at `rr_reinfection_treat` = π (median 0.30 in exp 37's posterior), so less often than a susceptible person. The same draws are rerun with `rr_reinfection_treat` at 1, 2 and 4, with π unchanged everywhere else.
  - This isn't recalibrated: 2020's prevalence at 15+ rises by 1.7%, 3.1% and 4.4%.
  - `treated` is empty until 1995, so the start is unchanged.

Medians and the share within each target's 95% interval, from up to 150 draws meeting all three treatment targets:

| Half-life (M) | `rr_reinfection_treat` | Draws meeting the treatment targets | α, median | Notifications share, median (5–95%) | Within the broadened target | Within WHO's |
|---|---|---|---|---|---|---|
| 3.5 months (1.10) | π | 605 | 0.900 | 8.4% (5.9–12.2%) | 4.7% | 3.3% |
| 3.5 months (1.10) | 4 | | | 9.9% (7.2–13.5%) | 12.7% | 12.7% |
| 6 months (1.33) | π | 728 | 0.891 | 9.0% (5.9–13.7%) | 12.7% | 12.7% |
| 6 months (1.33) | 4 | | | 10.4% (7.2–15.0%) | 28.0% | 24.7% |
| 9 months (1.66) | π | 822 | 0.872 | 10.2% (6.3–15.7%) | 24.7% | 24.0% |
| 12 months (2.00) | π | 887 | 0.866 | 10.3% (6.0–16.9%) | 28.7% | 26.0% |
| 18 months (2.70) | π | 909 | 0.827 | 12.6% (7.7–22.7%) | 52.0% | 34.0% |

The half-life 6 months rows with `rr_reinfection_treat` at 1 and 2 are in the output file.

- **Relapse timing helps, but only a little within the evidence.** Cohorts followed to 18–24 months give M of 1.1–1.25, and 1.5 at most ([relapse_hidden_failure_summary.md](../../methods/treatment/claude_science/relapse_hidden_failure_summary.md), section 3). That is worth about a point on the share. Even M = 2.7 leaves the median below 15.5%.
- **New disease after cure helps less:** at 4 times a susceptible person's rate, the share gains about 1.5 points.
- **Why so little:**
  - Roughly, each course sends 12–15% of its starts back to TB: relapse about 6%, loss to follow-up without cure 3–4%, hidden failures about 2%, recorded failures 0.5%.
  - Most of them are notified again. That gives a share near 9–10%.
  - WHO's 15.5% needs roughly 20% to come back. Doubling relapse adds about 6 of those 20 points.
- **Could unnotified private treatment close the gap? A rough check** ([private_sector_check.py](private_sector_check.py)). Suppose some people are treated privately and never notified, and some of them later get TB again. If they are then diagnosed and notified, they count as previously treated, which raises the share without changing the model's public courses. Three numbers set the size of this effect: P, the number of unnotified private courses per notified course; r, the fraction of private courses after which the person gets TB again; and g, the chance that such a person is later notified. The share then rises by about P × r × g. The model gives g: at the 56 runs meeting all three treatment targets, 62% (55–71%) of people returning to TB are notified again. For comparison, 15% (10–22%) of the model's public courses end with the person back in TB. To close a gap of 3–6 points, P × r must then be about 0.05–0.10: for example, 4 private courses for every 10 notified ones (P = 0.4), with a quarter of them ending in TB again (r = 0.25). Whether numbers like these are realistic is the question for the literature review ([private_sector_notes.md](../../methods/treatment/private_sector_notes.md)).
- **Where else the returns could come from:** courses with poorer outcomes than WHO's public-sector cohorts, namely private-sector treatment (on the plan; [private_sector_notes.md](../../methods/treatment/private_sector_notes.md)) and treatment before 1995, which the model doesn't have. Neither is constrained by the relapse target, which comes from cohorts of public-programme successes. Neither is tested here.

## Stage 1b: does the deaths rule protect people starting treatment?

**The requirement** (user): treated TB must never have a higher death rate than untreated TB, so interventions that raise treatment coverage can't raise deaths. Rule A allows the fail track alone to die faster than untreated TB, but cutting loss to follow-up must not harm people on the fail track.

**Design** ([deaths_scenarios.py](deaths_scenarios.py); output [deaths_scenarios.out](deaths_scenarios.out), per draw in `deaths_scenarios_cohorts.csv` and `deaths_scenarios_runs.csv`). Three scenarios from 2026, each against no change: coverage raised by a fifth; the loss-to-follow-up hazard h halved; α + 0.05. The death hazards on treatment (μ_0, μ_f) stay at their solved values, since a scenario changes behaviour, not the regimen.

- **Cohorts, at all 8,791 usable draws.** A deterministic model of individuals in steps of 1/360 year (each 2-month phase is 60 whole steps), followed 3 years at 2026's rates. It has the natural history of active TB without transmission (recovery is final), treatment from symptomatic TB at the coverage rate, the full v13 course with restarts, and background death. Three cohorts of one person: starting treatment; starting treatment on the fail track (later courses drawn as usual); untreated symptomatic TB.
- **Check:** one course alone gives WHO's died share to within 3e-5, and its lost share exactly.
- **Full runs** (`fastode_age`, monthly) at 5 draws meeting all three treatment targets, from the lowest to the highest μ_f ÷ `sym_dead`: run to 2026, then from the 2026 state to 2036 in each scenario, since c can't change within a run. The split run with no change reproduces a continuous one exactly.

**Cohorts:** TB deaths per person over 3 years, median over draws; the change against no change, median (range); the share of draws where the scenario raises them.

| Cohort | No change | More coverage | Loss to follow-up halved | α + 0.05 |
|---|---|---|---|---|
| Starting treatment | 0.068 | −0.0023 (−0.0087 to −0.0004); none raised | −0.0004 (−0.0010 to −0.0001); none raised | −0.011 (−0.022 to −0.006); none raised |
| Starting on the fail track | 0.221 | −0.0085 (−0.024 to −0.003); none raised | −0.0000 (−0.0012 to +0.0014); 45% raised (87% of those meeting the treatment targets) | −0.0040 (−0.0086 to −0.0014); none raised |
| Untreated symptomatic TB | 0.166 | −0.015 (−0.032 to −0.008); none raised | −0.0002 (−0.0005 to −0.0001); none raised | −0.0050 (−0.013 to −0.003); none raised |

- **Halving loss to follow-up raises TB deaths among people who start on the fail track,** where the fail track dies faster than untreated TB. Loss to follow-up is halved for everyone, but this counts only people whose course is on the fail track: their TB deaths per person over the 3 years after starting, including deaths after they leave treatment and in later courses. The median change is −0.0004 where μ_f ÷ `sym_dead` is below 0.57, and +0.0004 (at most +0.0014) where it is 1.8–6.9. Among everyone starting treatment, and in total, halving loss to follow-up lowers TB deaths at every draw (above). Where the treatment targets fit, μ_f ÷ `sym_dead` has a median of 1.83: high α leaves a small fail track to carry WHO's died share. The increase is a median 0.13%, at most 0.33%, of those people's TB deaths. Kept on treatment longer, they spend more time at μ_f; what follows completion (relapse, with no TB death, and restarts) only partly offsets it.
- **Everyone else gains:** per person starting treatment, halving loss to follow-up always lowers TB deaths, because cure-track people kept on treatment are cured.

**Full runs:** TB deaths 2026–2035 ÷ no change.

| Draw | μ_f ÷ `sym_dead`, 2023 | Rule A's ratio | α | More coverage | Loss to follow-up halved | α + 0.05 |
|---|---|---|---|---|---|---|
| 7008 | 0.04 | 0.84 | 0.887 | 0.799 | 0.998 | 0.967 |
| 4714 | 1.22 | 0.78 | 0.843 | 0.851 | 0.998 | 0.955 |
| 849 | 1.83 | 0.67 | 0.831 | 0.879 | 0.998 | 0.956 |
| 8317 | 2.58 | 0.58 | 0.862 | 0.888 | 0.999 | 0.954 |
| 6381 | 6.92 | 0.72 | 0.950 | 0.823 | 0.998 | 0.878 |

Rule A's ratio is the largest phase's TB death hazard on treatment, averaged over the tracks, ÷ `sym_dead`. Every scenario lowers deaths in every run, including the draw whose fail track dies 6.9 times as fast as untreated TB.

## Stage 2: agents against `fastode_age`

**Design** ([agents.py](agents.py); summary [agents_summary.out](agents_summary.out), by set, arm and window in `agents_by_set.csv`, checks in `agents_checks.csv`): exps 34–35's setup, with India's demography from 1950 and each set's settled start by single year of age and sex. Weekly agents (`TBTreatV12`, 100,000 at the start, 20 reps per set and arm) against `fastode_age` at weekly steps and weekly age groups, with phases of whole weeks in both.

- **Sets:** 3 of stage 1's usable draws meeting all three treatment targets, at the 10th, 50th and 90th percentiles of η:

  | Set | η | Recorded failure | Relapse by 12 months | α | σ | κ | Half-life | ω |
  |---|---|---|---|---|---|---|---|---|
  | 0 | 1.0% | 0.83% | 6.0% | 0.92 | 0.81 | 0.53 | 6.4 months | 0.15 |
  | 1 | 2.7% | 0.40% | 6.3% | 0.92 | 0.67 | 0.86 | 2.8 months | 0.70 |
  | 2 | 6.0% | 0.82% | 11.7% | 0.80 | 0.70 | 0.87 | 7.2 months | 0.92 |

- **Arms:** A, as specified; B, a stress test with σ = 0.5, κ = 0.98 and loss to follow-up tripled; C, as A with treatment also from asymptomatic and non-infectious TB (a tenth of symptomatic TB's rate), recent latent infection (0.01 per year) and susceptible (0.001 per year) from 1995.
- **Compared,** in windows 1995–2010, 2010–2025 and 2025–2041: prevalence (all ages and 15+); per prevalent case, notifications (all and by previously treated people), TB deaths (all and on treatment), losses to follow-up (all and cured), entries to relapsing, relapses, hidden and recorded failures, cure-track completions and incidence; η; the previously treated shares of notifications and of prevalent TB. Relapse by 12 months is a closed-form cohort quantity, so it is checked through its flows.
- **How the runs came about:** the first batch left out the agents' stratification by age and sex, which their starting shares by group need (exp 30), and started with 34–44% of the ODE's prevalence. It was discarded and rerun with it.

**Results:** agents ÷ `fastode_age` (1.00 = match), over the 27 combinations of set, arm and window: the mean, and the range of combinations, each combination a mean over 20 reps. The median SE of a combination is in the last column.

| Output | Mean | Range | Median SE |
|---|---|---|---|
| Prevalence | 0.999 | 0.985–1.013 | 0.007 |
| Prevalence, 15+ | 0.998 | 0.983–1.014 | 0.008 |
| Notifications per case | 1.001 | 0.990–1.018 | 0.005 |
| TB deaths per case | 1.000 | 0.983–1.014 | 0.006 |
| TB deaths on treatment per case | 0.999 | 0.958–1.034 | 0.025 |
| Losses to follow-up per case | 1.002 | 0.980–1.038 | 0.015 |
| Of which cured | 1.002 | 0.947–1.079 | 0.021 |
| Entries to relapsing per case | 1.000 | 0.965–1.055 | 0.019 |
| Relapses per case | 1.001 | 0.969–1.052 | 0.020 |
| Hidden failures per case | 1.003 | 0.945–1.089 | 0.029 |
| Recorded failures per case | 0.982 | 0.544–1.262 | 0.068 |
| Cure-track completions per case | 0.999 | 0.983–1.013 | 0.005 |
| Notifications by previously treated people per case | 0.998 | 0.967–1.027 | 0.016 |
| Incidence per case | 1.000 | 0.995–1.005 | 0.002 |
| η | 1.004 | 0.944–1.099 | 0.027 |
| Previously treated share of notifications | 0.997 | 0.972–1.022 | 0.016 |
| Previously treated share of prevalent TB | 1.000 | 0.977–1.031 | 0.015 |

- **No systematic difference.** Of 459 ratios, 34 are more than 2 SE from 1 (21 expected by chance) and 3 more than 3 SE, with no pattern by arm, set or output; the largest, cures on loss to follow-up in set 0, arm A, 1995–2010 (1.079 ± 0.020), isn't repeated in arms B or C at that set. The rep-to-rep SE probably understates the spread of a ratio somewhat. Recorded failures are rare (in arm B, under 1% of fail-track completions), hence their range.
- **Prevalence over time** stays within 2.5% at every year checked from 1950, so the settled start carries over.
- **Pitfall checks** (`TxChecks`, summed over 180 runs): no course without TB disease cures or leads to TB death; nobody on treatment for latent infection relapses; nobody never treated is in a state only treatment leads to; only courses from asymptomatic or symptomatic TB are recorded as failed. Three counts aren't 0, each a further move in the same week that the model allows:
  - **A start while on treatment** (268, against 1.90 million starts): hidden failures returning to symptomatic TB and starting again in the same step. `TxChecks` doesn't know v13's fail-track completion as a way off treatment; the count scales with hidden failures (highest in arm B) and is near the expected share, θ × step ÷ 2 (about 0.7%), of them.
  - **TB death among people on the cure track** (62): lost to follow-up back to symptomatic TB and dying of it in the same step.
  - **Leaving treatment to a state other than the starting one** (329, 0.5% of 63,326): lost to follow-up and then moving on (e.g. symptomatic to asymptomatic TB) within the step.
  - TxChecks' `relapse_not_from_success` is left out: it is for exp 35's model, in which relapse follows cure.
- **Cost:** 569 s per agent run (median), on 100 of zebra's cores.

## Stage 3: run time and the step

[timing_step.py](timing_step.py); output [timing_step.out](timing_step.out), with `timing_step_timing.csv` and `timing_step_targets.csv`.

**Run time.** Seconds per draw on one core, median of 10 of stage 1's full-run draws: the 100-year frozen start (`settle()`) and the run, 1950–2050 at monthly steps (`run_cohort()`). Exp 37's model is the same run without v13's course.

| Model | Frozen start | Run | Total |
|---|---|---|---|
| Exp 37 | 0.69 | 0.63 | 1.35 |
| v13's course | 0.71 | 0.82 | 1.57 |

The course adds 0.2 s per draw (1.16×), all in the run: the frozen start has no treatment.

**The step.** Each target from `fastode_age` at monthly steps ÷ weekly steps, at stage 2's 3 sets with the course as specified (arm A), as % difference (0 = no change). Weekly yearly totals are the rate over the year's steps × 1 year, since Starsim's 7-day weeks don't tile years.

| Target | Set 0 | Set 1 | Set 2 |
|---|---|---|---|
| Prevalence, 15+, 2020 | +0.056 | +0.059 | +0.051 |
| Asymptomatic share, 2020 | +0.005 | +0.007 | +0.004 |
| Prevalence ÷ incidence, 2020 | −0.028 | −0.042 | −0.048 |
| Mortality ÷ incidence, 2024 | −0.034 | −0.034 | −0.263 |
| Prevalence ÷ notifications, 2019 | −0.004 | −0.003 | −0.010 |
| Incidence, 2024 ÷ 2015 | −0.036 | −0.042 | −0.026 |
| Mortality, 2024 ÷ 2015 | −0.071 | −0.064 | −0.129 |
| Prevalence, 2040 ÷ 2020 | −0.013 | −0.018 | +0.007 |
| Notifications, 2019 | +0.060 | +0.061 | +0.061 |
| η | −0.032 | −0.033 | −0.013 |
| Previously treated share of notifications, 2019 | −0.313 | −0.342 | −0.089 |
| Previously treated share of prevalent TB, 15+, 2020 | −0.321 | −0.362 | −0.104 |
| Odds ratio, prevalence ÷ notifications shares | +0.000 | −0.010 | −0.008 |

- **Most targets are within CONVENTIONS.md 8's 0.1%.** The exceptions are the previously treated shares (up to 0.36%, i.e. 0.04 points on a share near 12%) and mortality ÷ incidence and the mortality ratio at set 2 (0.26% and 0.13%). Each is far inside its target's uncertainty: the notifications share's target Beta(15.5, 59.5), has an SD of about 5 points. The two shares move together, so their odds ratio doesn't.
- **Not explained further.** The shares' step effect is smaller at set 2, which has the longest relapse half-life (7.2 months, against 6.4 and 2.8), so the half-life alone doesn't explain it. Set 2's larger mortality effect may come from its hidden failures (η 6.0%, the highest), who return to untreated TB. Neither was pursued; the calibration can run at monthly steps.

## What this means for the design

- **Changes 1 and 2 work as intended.** The solves reject little, and nothing tilts α, σ or κ. The deaths rule's remaining cut is in u, in 2023, where the requirement binds.
- **Changes 4 and 5 (user, 2026-12-07: more relapse, not more cures; one exponential, not two phases) ease the tension between the relapse target and the previously treated share of notifications but don't close it.** A calibration would trade the two: the share near 12.5%, relapse by 12 months near 11%, α near 0.85. The half-life and ω add little within their priors. The rest of the gap is open; the untested candidates are poorer outcomes in private-sector treatment and treatment before 1995.
- **Rule A meets the requirement for people starting treatment and for the population, but not quite for the fail track.** Cutting loss to follow-up raises fail-track TB deaths by up to 0.33% in most draws that fit the treatment targets. Accepted as negligible (user, 2026-12-07): rule A stands, rather than rejecting those draws (most of the fitting ones) or switching to rule B's second form.
- **The model is built as specified in every solver:** agents match `fastode_age` with v13's course, at sets spanning hidden failure, under stress, and with treatment from other states.
- **The calibration can run `fastode_age` at monthly steps** with v13's course (agreed, user, 2026-12-08), at about 1.6 s per draw on one core. Exp 37's targets carry the step error exp 31 found (under 0.1%); the previously treated shares, new in exps 40–41, carry up to 0.36%.
- **Next:** calibrate with v13's course, with the previously treated share of notifications targeted as WHO's 15.5%, Beta(84, 460), not this experiment's broadened Beta(15.5, 59.5) (user, 2026-12-08). It is centred lower than the broadened target but about three times narrower, so the 9.8% share where the three treatment targets fit is nearer it in points (5.7 against 10.9) but further in SDs (3.6 against 2.3), and is penalised more (log-likelihood 8.1 below the target's peak, against 3.3). Near 12.5% the two targets penalise about equally. The private-sector review may change this.
