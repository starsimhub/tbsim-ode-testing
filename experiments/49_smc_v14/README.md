# 49: calibrating v14's treatment model with SMC

**Status:** done; results in [SUMMARY.md](SUMMARY.md).
**Track:** v4 (`v4/.venv`; tbsim `origin/v4` @ `1fa92cf`, starsim `origin/v4` @ `784457c8`, 4.0.0rc7; `cmaes` 0.13.1).
**Run on:** zebra for the SMC runs (stages 0–1), synced 2026-12-15; the laptop for stage 2's checks and the summaries.

## Why this experiment

This is the treatment recalibration (README, Plan item 1). The model is v14's treatment model with the two changes adopted after exps 47–48 (CONVENTIONS.md 9):

- **Returns after unnotified treatment are split.** The relapse share goes through `relapsing_unnotified` and returns as a relapse; failures and losses not cured stay in symptomatic TB, moved to previously treated ([exp 47](../47_point_fit_v14/SUMMARY.md), arm B).
- **The true-TB share of unnotified private courses comes from f:** τ(f) = 1 − 0.92 f, where f is the share of clinical diagnoses that aren't TB, with u_pre's prior re-derived as Beta(29.7, 23.1) ([exp 48](../48_true_tb_share_from_f/SUMMARY.md)).

What's known before this calibration:

- **The model and its inputs are checked** ([exp 46](../46_treatment_v14/SUMMARY.md)): the new flows are exact, and 2-month steps are within 0.05% of monthly steps on every target.
- **Every target is covered by the prior** (exp 46), and a point fit puts one parameter set inside all 15 targets' 95% intervals, with a best log-likelihood of 18.7–18.9 (exp 48).
- **Two things shift the prior before any data** (exp 46). A draw is rejected if treatment would raise anyone's risk of TB death (the deaths rule) or the solved TB death rate on the fail track, μ_f, would be negative. Most rejections fall at high u_μ (TB death on the cure track as a share of `sym_dead`) and high `sym_dead_frac` (the fall in `sym_dead` by 2024). Among draws reaching the solves, u_μ's median moves from 0.50 to 0.38 and `sym_dead_frac`'s from 0.50 to 0.42 once rejected draws are left out. A posterior compared with the nominal prior would show these shifts as if the data caused them.
- **f is weakly identified.** Exp 48's profile gains under 2 log-likelihood units from f = 0.6 to 0.9, and higher f is reached by pushing u_pre into its prior's upper tail.

## Questions

1. What is the posterior of v14's model given the 15 targets, and do two SMC seeds agree on it?
2. Does it fit every target?
3. How close do the posterior's draws come to the deaths rule's limit and to μ_f = 0?
4. Which parameters do the data inform? Each parameter's shift is measured against the effective prior (the prior as left by the deaths rule and μ_f ≥ 0), as well as the nominal prior.

## Design

### The model and the draw

Exp 48's arm 2, unchanged (`Space(2)` in its `run.py`, through exp 46's `draw()`):

- **The engine:** Starsim's ODE with single-year age groups by sex, aged by cohort, 2-month steps and one RK4 substep. A draw whose force of infection × step exceeds 0.5 is rerun with four substeps (CONVENTIONS.md 8).
- **Each draw:**
  1. the untreated equilibrium without ages;
  2. a 100-year frozen start with 1950's demography;
  3. the solves of loss to follow-up (h) and μ_f at the knots for WHO's outcome shares, with the background death rate of people starting treatment estimated from the frozen start;
  4. the deaths rule and μ_f ≥ 0;
  5. 1950–2041 with `TBTreatV12`, unnotified treatment and split returns;
  6. the 15 targets.
- **Zero likelihood (log-likelihood −∞) for:** no endemic equilibrium, a rejected draw, an epidemic dying out in the frozen start, or an error. Every case is recorded.

### Parameters: 29, on the unit cube

| Group | Parameters (prior) |
|---|---|
| Natural history and transmission (exp 37's priors) | `beta` (log-uniform 2–100), `trans_asymp` (U 0.5–1), π (U 0.2–1), `inf_cle` (log-uniform 0.5–1.5), `inf_non` (U 0.04–0.45), `inf_asy` (log-uniform 0.01–0.6), `k_latent` (U 0.1–12), φ (U 0–0.1), `non_rec` (U 0.14–0.23), `non_asy` (U 0.21–0.28), `asy_non` (U 0.7–2.03), `asy_sym` (U 0.56–0.99), `sym_asy` (U 0.46–0.85) |
| TB death and coverage (exp 37's) | `sym_dead_1995` (U 0.2–0.5), `sym_dead_frac` (U 0–1), `tx_covg_2024` (U 0.3–0.95), `tx_covg_2010_frac` (U 0–1) |
| Notified treatment (v14, section A) | α, adherence (U 0.6–0.95); σ (U 0.5–0.9); κ (U 0–1); ψ (Normal(2.5, 0.3) truncated at 0); relapse half-life (U 2.5–7.5 months); ω (U 0–1); u_μ (U 0–1) |
| Over-detection and unnotified treatment | f (U 0–0.9); u_pre (Beta(29.7, 23.1)); u_2019 ÷ u_pre (U 0.25–0.7); u_2024 ÷ u_2019 (U 0–1); ζ (Beta(2.5, 15)) |

`beta`'s upper bound stays at 100 until its posterior is seen (user, 2026-12-14). It is passed to the sim with bounds [0, 200], since tbsim refuses values above 50 (proposal 08).

### Targets: 15

Exp 46's, with exp 46's likelihoods: prevalence (15+, 2020), the asymptomatic share, Prev_to_inc, Mort_to_inc, Prev_to_Notif (2019, with `ret_nrel`), Inc_ratio, Mort_ratio, Prev_2040_ratio, ProgressionY1, ProgressionRatio, Notif_Ratio, recorded failure, relapse by 12 months, η (hidden failure), and the previously treated share of notifications (Beta(84, 460)).

### Stage 0: on zebra, before the runs

1. **Reproduce exp 48's best point on zebra.** Its targets and log-likelihood should match the laptop's saved values (`fit_tau_f.obj`) to within 1e-9 relative. The synced test suite passes on zebra but for one test that requires bit-for-bit equality with a laptop reference; there the largest relative difference is 6e-15 (rounding across platforms).
2. **A short SMC run** (`max_runs` ≈ 3,000) on 150 workers. It measures seconds per draw on zebra and peak memory per worker, and checks memory within the first minute. Exp 45's pool settings apply: a fresh worker for every draw, and a guard that stops the job below 30% free memory. If 150 workers would leave less than 40% of memory free, use fewer.

### Stage 1: SMC, two seeds

- **Sampler:** `ss.fitting.smc(samples=1000, moved=0.999, max_moves=50)`, seeds 1 and 2, run until the likelihood's weight β reaches 1 (CONVENTIONS.md 8; exp 45's settings).
- **Recorded for every point evaluated:** its parameters, status and reason, every target and output, the deaths rule's margin, μ_f at each knot, whether it was rerun at four substeps, and seconds.
- **Run:** on zebra in tmux, one seed after the other on 150 workers, with the pool created in the script's `__main__` (CLAUDE.md, zebra notes).
- **Cost, estimated:** a draw takes 0.9 s on the laptop, against 0.31 s for exp 45's. Exp 45's runs took 25 minutes per seed. With about 3× the time per draw, and possibly more stages for 29 parameters and 15 targets, expect 1–3 hours per seed.
- **If the seeds disagree** (stage 1's agreement test below fails on more than 2 parameters, or a stage hits `max_moves`): rerun both seeds with longer moves, `moved=0.9999` and `max_moves=100`. This fallback is part of this design. Anything beyond it comes back for approval.

### Stage 2: checks at posterior draws (laptop)

At 10 draws from seed 1's posterior, the draw nearest the medians and 9 at random. Each draw is run three ways, each the whole model from the frozen start through 1950–2041 to the 15 targets:

1. **The base run,** as the calibration ran it: 2-month steps, and the treatment parameters solved once, before the run. Loss to follow-up (h) and TB death on the fail track (μ_f) are solved at each knot year so that a course reproduces WHO's died and lost shares. WHO's deaths include every cause, so the solve needs the background death rate of people starting treatment. That depends on their ages in the run, so it is estimated beforehand: the frozen start's rate of symptomatic TB by sex and single year of age, applied to each year's population (WPP's demography without TB), weighted by WPP's death rates.
2. **Monthly steps,** otherwise the base run. Against the base run, this measures the error from the step. Standard: every target within 0.1%.
3. **The solves done twice** (exp 46's `passes=2`): after the base run, the background death rate of people with symptomatic TB is taken from the run itself, by year, sex and age. h and μ_f are solved again with it, and 1950–2041 is rerun. Against the base run, this measures the error from estimating background death before the run. The second pass is the more self-consistent; the calibration uses one pass because it takes half the time. Standard: every target within 0.3%, as exp 46.

Also reported: how many posterior draws, across both seeds, needed four substeps (expected: none).

`fastode_age`, the cross-check engine, is frozen at v13's model and can't run v14, so it isn't used here.

### What is reported

**Convergence:**

- **Agreement between the seeds:** each parameter's median inside the other seed's central 50% (count of 29), and the gap between the medians in posterior SDs.
- **Within each run:** the number of stages, moves per stage and whether any hit `max_moves`, acceptance rates, and distinct draws in the final sample.
- **Log evidence** of each seed, and the number of model runs and points proposed per seed.

**Fit:**

- **Each target:** the posterior predictive median and 95% interval against the data's 95% interval, and the mean log-likelihood.
- **Overall:** the best log-likelihood, against exp 48's point fits (18.7–18.9), and the posterior's weight more than 20 below the best.

**The deaths rule and μ_f:**

- **The deaths rule's margin over the posterior:** the largest TB death hazard on treatment ÷ `sym_dead`, over the knots. Reported as its distribution and the shares above 0.9 and 0.95, against the same shares in the effective prior.
- **μ_f's smallest value over the knots,** reported in the same way.
- **Rejected proposals by stage,** for each rule.
- **The sign we agreed to watch for** (CONVENTIONS.md 9): accepted draws piling up against either limit, i.e. more posterior mass near it than the effective prior has. If it appears, that's the case for calibrating μ_f and h sooner. That is a decision for after this experiment.

**Each parameter against its prior:**

- **The effective prior:** exp 46's prior-arm draws that reached the solves and passed them, 1,406 of 2,210. These remain valid here because the solves don't involve f, u_pre or how returns are split. For u_pre, which has a new prior, the nominal prior is used, since u_pre plays no part in the rejections.
- **For each parameter:**
  - the posterior median's percentile in the nominal prior and in the effective prior;
  - the posterior's 95% interval width ÷ the prior's, on the unit cube;
  - the share of draws within 2% of a prior bound.

  A parameter whose posterior matches its effective prior is not informed by the data, even if it differs from the nominal prior.
- **Parameters to watch:**
  - **f:** expected to lean on its prior;
  - **u_pre:** whether the posterior piles into its prior's upper tail, which exp 48 flagged as a sign that the drug-sales level, course length or x_u needs another look;
  - **`beta`:** its upper tail against the bound of 100.
- **Exp 37's posterior:** medians of the 17 shared parameters against exp 37's, showing how v14 moves the natural history and coverage.

**Outputs that aren't targets,** as posterior medians and 95% intervals:

- the previously treated share of prevalent TB, and its odds ratio against the notifications share (the survey: 26.5%, odds ratio 2.0);
- the unnotified share of courses in 2019;
- over-detection in 2019;
- P before 2015 and τ(f);
- the share of incidence from returns after unnotified treatment.

**Figures:**

- each parameter's posterior (both seeds) against its nominal and effective priors;
- each target's posterior predictive distribution against the data;
- the deaths rule's margin, posterior against the effective prior.

### What would decide it

The posterior is taken as the treatment calibration's result if all three hold:

1. **The seeds agree:** on at least 27 of 29 parameters by the agreement test, with no stage at `max_moves`. With longer moves, exp 45's agreed on all 21.
2. **The fit:** every target's posterior predictive median lies inside its data's 95% interval. The best log-likelihood is within about 2 units of exp 48's point fits or above them.
3. **No badly fitting tail:** under 1% of the posterior's weight more than 20 below the best.

If 1 fails after the fallback, or 2 fails, the experiment stops and reports, and the next step comes back to you.

## Not covered

- **Agents at posterior sets:** a separate experiment, as exp 34 was for exp 32's posterior. So far, agents check v14's new transitions only in cohort unit tests (exps 46–47).
- **Re-identification on synthetic targets** (CONVENTIONS.md 8, workflow step 2): not done for v14's model. It would cost about one more SMC seed.
- **Calibrating μ_f, h and the other solved or fixed treatment inputs,** and retreatment outcomes: later (CONVENTIONS.md 9).
- **What high over-detection stands in for** (exp 47, flag 1): not addressed here; f's posterior is reported.

## Files

To be listed in SUMMARY.md. The planned files:

- `run.py`, with the stages `check`, `smc <seed>`, `checks` and `summary`; `EXP49_NCPUS` sets the worker count;
- the runs, `smc_seed{1,2}.obj`, each holding every point evaluated and the run's versions;
- the logs, the summary `.out` and `.csv` files, the figures, and `versions.json`.
