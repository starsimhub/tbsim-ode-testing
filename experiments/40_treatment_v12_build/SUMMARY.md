# 40: Building the reparameterised treatment model — summary (stages 0–2)

**Track:** v4 (tbsim `a2ae583`, starsim `0089ac0f`; `versions.json`). The experiment stopped after stage 2. Its findings led to changes to the design, and the agents and timing checks moved to [exp 41](../41_treatment_design_revisions/README.md).

The reparameterised course (treatment_parameters_v12.docx) is the same model in three implementations, and each gives the closed form's outcomes:

- **`fastode_age`:** our matrix ODE, with a conveyor of whole steps for the course.
- **`TBTreatV12`:** declared states, run by v4's ODE and as agents.
- **The closed form:** `tbode4.outcome_shares_v12()`, v12's outcome equations.

The solves for h, μ_f and κ (`tbode4.solve_v12()`) work. Across the prior (stage 2), the model as specified is in tension with its targets:

- **κ > 1 in 35% of prior draws** (high α, σ or η): too few failures for η's hidden share.
- **The deaths rule holds in only 9.5% of feasible draws:** the fail track's TB death rate for WHO's 3.9% died share exceeds `sym_dead` by 2023.
- **Recorded failure and relapse by 12 months are both too high at most of the prior** (medians 4.2% and 18.9% against 0.54% and 6.8%). Both are met together by 3.7% of feasible draws, all with α ≥ 0.79.
- **The previously treated share of prevalent TB can't be reached:** 4–13% against 26.5%. Its odds ratio against the notifications share is at most 0.63, against the data's 2.0, as expected with the same natural history and treatment rate for everyone.

## Stage 0: the code

- **`TBTreatV12`** is a class beside exp 35's `TBTreat`, so exp 35's model is unchanged (`tbtreat_reference.npz` and `fastode_age_tx35_reference.npz` reproduce exactly).
- **Previous treatment** is an `ss.Strat`, `tx_history` (never, ever), moved to ever by `move=` on each start, in both v4's ODE and agents, so no agent flag is needed. Starsim counts a flow at the level people leave, so a start's result split by `tx_history` gives starts by previously treated people directly.
- **Tests:** 9 in `v4/tests/test_treat_v12.py`. With the full model (transmission, natural history and the course, no ages), v4's ODE and `fastode_age` agree within 1e-5 over 30 years on prevalence, notifications and both previously treated shares. That needs `fastode_age`'s mid-step force of infection; with the force at the step's start, it is 0.2% low by year 30. The suite passes (35 tests).
- **Weekly steps:** Starsim's week is 7/365 of a year. Phase lengths for weekly runs must use that step, not 1/52, or a 9-week phase is not a whole number of steps and v4's ODE is about 5e-4 off the closed form.

## Stage 1: the course on its own

**Design** ([cohort.py](cohort.py); summary [cohort_summary.out](cohort_summary.out), redrawn by [cohort_summary.py](cohort_summary.py)):

- **The cohort:** people with symptomatic TB start treatment at 3 per year over 2 years (99.75% start), with natural history and transmission off and background death at a fixed rate, followed for 5 years.
  - **Why starts at a rate:** starts spread over time are what `fastode_age`'s conveyor assumes within a step, so the comparison with the closed form is exact. A pulse at time 0 would lengthen every course by about half a step in `fastode_age`.
  - **What it doesn't change:** a course's outcome shares don't depend on when it starts.
- **Settings:** 11, at WHO's lost share in 1999, 2014 and 2023 (0.206, 0.056, 0.019) and d = 3.9%:
  - 6 spanning α, σ, η and u;
  - the ends of ψ (1.9, 3.1) and of the relapse half-life (2.5, 4.5 months);
  - a stress setting (η = 0.098, σ = 0.52, at 1999's loss to follow-up).

  μ_0 = u × 0.15, exp 37's median `sym_dead` in 2024. Background death is 0.0052–0.0061 per year, exp 35's mean for people with symptomatic TB.
- **Solvers:** `fastode_age` at monthly and weekly steps; `TBTreatV12` in v4's ODE (weekly) and as 1,000,000 agents (weekly, a seed per case, plus 8 seeds of one case).

**Feasibility:** 6 of the 31 setting-years are infeasible, all with α = 0.9 (c = 0.855). With so few courses on the fail track, κ would exceed 1 (1.7–4.9) to give η's hidden share. The calibration gives these zero likelihood (decision 2); stage 2 measures how common they are across the prior.

**Agreement with the closed form** (largest |solver − closed form| over the 25 feasible setting-years, as a share of starts; [cohort.png](cohort.png)):

| Solver | TB deaths | Lost | Cure completed | Relapse | Hidden failure | Recorded failure | η |
|---|---|---|---|---|---|---|---|
| `fastode_age`, monthly | 1.9e-4 | 2.8e-4 | 2.7e-4 | 1.0e-4 | 2.7e-5 | 4.0e-5 | 8e-6 |
| `fastode_age`, weekly | 1.0e-5 | 1.5e-5 | 1.4e-5 | 5e-6 | 1.4e-6 | 2.2e-6 | 4e-7 |
| v4's ODE, weekly | 1.0e-5 | 2.4e-5 | 2.2e-5 | 1.0e-5 | 2.8e-6 | 4.9e-6 | 6e-7 |
| Agents, weekly | 6.1e-4 | 9.9e-4 | 1.1e-3 | 6.7e-4 | 4.7e-4 | 4.9e-4 | 5.5e-4 |

- **Deterministic solvers:** agree to rounding at weekly steps. At monthly steps, `fastode_age` is up to 3e-4 off, from releasing the conveyor half at each step's start and half at its end (exp 35).
- **Agents are within noise:**
  - **Across the 25 cases, a seed each:** the SD of (agents − closed form) ÷ binomial SE is 0.87–1.32 by output; 7.5% of |z| exceed 2.
  - **Across 8 seeds of one case:** every output's mean z is within 1.3 SE of 0.
  - **First and later courses:** a later course (after loss to follow-up, hidden failure, relapse or recorded failure) has the same outcomes as a first course, within 0.003 with 200,000–480,000 later courses per case.
- **The solves are reproduced:** each run gives back ℓ, d and η to the accuracy above.
- **Relapse:**
  - **The share who relapse before dying:** of those who have left `relapsing` by the end of the run, it matches r ÷ (r + b), with r = ln 2 ÷ half-life, in every solver (within 4e-5; agents 3e-4).
  - **Agents' timing:** the delay to relapse averages 0.0007 years short of the closed form (the weekly step), and relapse within 12 months of completing is within 0.001 of the closed form with background deaths competing.
- **Bookkeeping:** every course has ended by year 5 (2e-6 of starts still running). Everyone treated is previously treated afterwards: no never-treated person is outside the starting state.

**Every starting state** (mid setting, 2014; `fastode_age` weekly, v4's ODE and 200,000 agents; [cohort_states.csv](cohort_states.csv)):

- **Asymptomatic TB:** ends in asymptomatic TB, `relapsing_asymptomatic` or `treated`, never symptomatic TB; recorded failures 3.2% and relapses 22% of starts, identical in both ODEs.
- **Non-infectious TB and latent infection:** end in `treated` or back where they started; no failures, relapses or TB deaths.
- **Susceptible:** every course returns to susceptible (previously treated); nothing to cure, nothing recorded as failed.
- **One difference between solvers:** v4's ODE has 0.6% more starts from susceptible than `fastode_age`. tbsim's births at the background death rate (`mu`) add treatable susceptible people; `fastode_age`'s cohort has no births.

**The deaths rule** (μ_0 ≤ `sym_dead` and μ_0 + μ_f ≤ `sym_dead`; [deaths_on_treatment_note.md](../../methods/treatment/deaths_on_treatment_note.md)):

- **How often it fails:** it fails in 22 of the 25 feasible setting-years against `sym_dead` in the course's year (exp 37's median, linear from 0.30 in 1995 to 0.15 in 2024), and in all 25 against 2024's.
- **Why:** WHO's 3.9% of courses dying has to come mostly from the fail track (a share 1 − c, 0.26–0.38), so μ_f is 0.19–0.31 per year at low u, above untreated symptomatic TB's death rate after about 2005.
- **Where it holds:** only in 1999 (`sym_dead` 0.28), at low u or the stress setting.

Stage 2 measures this across the prior, which bears on decision 1(b), a soft version of the rule.

## Stage 2: the solves across the prior

**Design** ([sweep.py](sweep.py); summary [sweep_summary.out](sweep_summary.out) and [sweep.png](sweep.png), redrawn by [sweep_summary.py](sweep_summary.py)):

- **Draws:** 10,000 prior draws of α U(0.6, 0.95), σ U(0.5, 0.9), η U(0, 0.1) and u U(0, 1), with ψ = 2.5 and the half-life 3.5 months. Each is paired with one of exp 37's 200 resampled posterior draws (natural history, coverage, over-detection, `sym_dead`).
- **Background death:** each posterior draw's rate for people with symptomatic TB, by year, from its run with exp 37's model.
- **The solves, at monthly steps:** h and μ_f at the knots 1999, 2003, 2014 and 2023, from WHO's lost share by year and d = 3.9% (exp 35's schedule), linear between knots.
- **κ, one value per draw:** solved from η over 2019–2023, recorded failure's window. With that κ, η in other years differs from the drawn η by at most 0.0014.
- **Full runs:** `fastode_age` with the v12 course for 1,000 feasible draws, about 1.4 s each.

**Feasibility:** 64.1% of draws are feasible. κ > 1 rules out 35.3%, μ_f < 0 0.9%, and no draw lacks a solution.

| Fifth of the prior (low → high) | 1 | 2 | 3 | 4 | 5 |
|---|---|---|---|---|---|
| α | 85% | 79% | 71% | 53% | 32% |
| σ | 85% | 80% | 71% | 51% | 33% |
| η | 98% | 84% | 63% | 43% | 33% |
| u | 63% | 63% | 64% | 66% | 65% |

(Share of draws feasible.) High α and high σ both leave few recorded failures to hide, so a large η can't be met. Decision 2 says to put the prior on κ instead (option b) if many draws are rejected; 35% is many. Exp 41 does this, with the evidence on η as a weak target.

**The deaths rule** (μ_0 and μ_0 + μ_f at most the draw's `sym_dead` in each knot's year; feasible draws):

- **Holds:** 64% at 1999, 65% at 2003, 33% at 2014, 9.5% at 2023, so 9.5% at every knot.
- **Why it fails:** μ_f in 2023 has median 0.156 per year (5–95% 0.045–0.403), while `sym_dead` falls to about 0.15–0.17 by 2024. WHO's died share stays 3.9% while untreated TB's death rate falls.
- **u barely matters:** the rule holds at every knot in 6–13% of draws across its fifths.

**The treatment targets, from the cohort solves** (feasible draws; the boxes in [sweep.png](sweep.png)):

| Target | Model, median (5–95%) | Target (95% interval) | Draws within |
|---|---|---|---|
| Recorded failure, 2019–2023 | 4.2% (0.5–12.7%) | 0.54% (0.27–0.90%) | 7.8% |
| Relapse by 12 months | 18.9% (7.1–30.2%) | 6.8% (2.7–13.5%) | 26.6% |
| Both | | | 3.7% (235 draws) |

- **Relapse by 12 months is set mainly by α** (rank correlation −0.94). A share σ of the fail track's completers relapses, so with σ ≥ 0.5 the target needs few courses on the fail track: c = αe near 0.86 or above, α about 0.9.
- **Recorded failure falls with α and σ** (−0.50, −0.51) and with η (−0.20).
- **The draws meeting both** have α 0.79–0.95, and any σ, η and u in their priors. The calibration will push α to the top of its prior, where κ > 1 limits η.

**Previously treated shares, from the full runs** (1,000 feasible draws):

| Output | Model, median (5–95%) | Target (95% interval) | Runs within |
|---|---|---|---|
| Share of notifications, 2019 | 19.4% (8.5–28.4%) | 15.5% (12.5–18.6%) | 27% |
| Share of prevalent TB, 15+, 1 January 2020 | 8.7% (3.9–13.0%) | 26.5% (22.6–30.9%) | 0% |
| Odds ratio, prevalence share against notifications share | 0.40 (0.27–0.55; max 0.63) | 2.0 | |

The model's previously treated people are less likely to have TB at a survey than to be notified, the reverse of the data. They are treated at the same rate as anyone else, and a case found again is treated again quickly. The README's open decision on the two shares stands: fitting both needs a structural reason why previously treated people stay prevalent longer or relapse more (e.g. lower treatment-seeking after a failed course, or more remote reinfection), or one of the targets has to go.

**The v12 course against exp 37's treatment, same posterior draws** (median, 5–95%):

| Output | v12 ÷ exp 37 |
|---|---|
| Prevalence 2020 | 0.86 (0.66–1.06) |
| Notifications 2019 | 0.87 (0.61–1.14) |
| Incidence 2024 | 0.92 (0.68–1.16) |
| Mortality 2024 | 0.82 (0.53–1.17) |
| Prev_to_Notif | 1.00 (0.89–1.09) |
| Prev_to_Inc | 0.92 (0.88–0.96) |

At prior draws the v12 course cures more than exp 37's calibrated efficacy (0.35–0.85), so burden falls and the calibration will have to refit natural history and coverage with it.
