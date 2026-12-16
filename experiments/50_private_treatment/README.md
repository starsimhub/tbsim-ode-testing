# 50: how effective is unnotified private treatment? Recalibrating with weaker private treatment and targets for 2005

**Status:** approved (user, 2026-12-16); stages 0 and 1 done; SMC running on zebra.
**Track:** v4 (`v4/.venv`; tbsim `origin/v4` @ `1fa92cf`, starsim `origin/v4` @ `784457c8`, 4.0.0rc7).
**Run on:** the laptop for the build and its tests; zebra for the coverage check and SMC.

## Why this experiment

[Exp 49](../49_smc_v14/SUMMARY.md) calibrated v14's treatment model with SMC and fits every target, but its posterior has 2–3 times WHO's TB burden before 2010. TB mortality in 2000 is 199 per 100,000 (95% 115–388), against WHO's 60 (39–86). The cause is treatment from 1995 that is much stronger than in exp 37's model, with none before it. Meeting the survey's 2020 prevalence then needs a far higher starting point ([compare37.py](../49_smc_v14/compare37.py)):

- **Unnotified private treatment** (courses not notified to the programme; CONVENTIONS.md 9) halves 2020's prevalence: switched off at the same draws, it is 2.1 times higher.
- **A private course for someone with TB is nearly as effective as a notified one:** 75% cured, against 83%. Its outcome comes at once, with no death. A share r_u = r_n + ζ(1 − r_n) returns to TB, where r_n is the notified course's return share (relapse, failure, and losses not cured) and ζ the extra return after private treatment. ζ's prior, Beta(2.5, 15), was fitted to a review's r_u of 0.27 (0.145–0.45), and the data don't inform it.
- **The targets can't see it:** they constrain levels in 2019–2020 and trends from 2015 only.

This experiment weakens private treatment in three ways and one combination, each alongside TB deaths on private treatment, and adds targets that see the fall before 2015.

## Questions

1. With targets on the fall in incidence and mortality from 2005 to 2015 (incidence not rising), which way of weakening private treatment fits (lower effectiveness, a phase-in, a lower level, or lower effectiveness and level together), and how far does each bring the burden before 2010 towards WHO's estimates?
2. Do the arms differ in fit, or only in their priors? Lower effectiveness and a lower level both reduce cures from private treatment. They differ in who is left previously treated, which the previously treated share of notifications (a target) and of prevalence (an output) may separate. With both open (arm 4), does the posterior choose between them?
3. How do the posteriors move against exp 49's, in particular u_pre, f and coverage?

## Design

### Arms

Every arm is exp 49's model and draw (exp 48's `Space(2)` through exp 46's `draw()`), with the new targets below.

| Arm | Private treatment | New or changed parameters |
|---|---|---|
| 0, current | As exp 49: no death; r_u = r_n + ζ(1 − r_n) | None (29 parameters) |
| 1, deaths + lower effectiveness | TB deaths (below); ζ's prior U(0.2, 1), from 80% as effective as a notified course to no effect | ζ's prior (29) |
| 2, deaths + phase-in | TB deaths; worse before 2015: ζ_pre = ζ + δ(1 − ζ) before 2015, linear to ζ by 2019 and ζ after, with ζ's prior unchanged | δ ~ U(0, 1) (30) |
| 3, deaths + lower level | TB deaths; u_pre's prior widened to Beta(2, 2) on (0, 0.7), from no private treatment to the drug-sales prior's upper end | u_pre's prior (29) |
| 4, deaths + lower effectiveness + lower level | Arms 1 and 3 together: TB deaths; ζ ~ U(0.2, 1); u_pre ~ Beta(2, 2) on (0, 0.7) | ζ's and u_pre's priors (29) |

- **Arm 1's floor** (user, 2026-12-16): unnotified private treatment in India is judged less effective than notified treatment, so a private course cures at most 80% as often as a notified one would (ζ ≥ 0.2). That is at most about 66% of people with TB, against 83% for a notified course. It excludes the review's central r_u (0.27, ζ ≈ 0.14) but keeps its upper end (0.45, ζ ≈ 0.35). The floor matters because the new targets constrain cures from private treatment, about P × τ × (1 − r_u): without it, the posterior could meet them by lowering u_pre or raising f (which lowers τ) while keeping private treatment as effective as notified.
- **Arms 2 and 3** keep exp 49's ζ prior, so each arm changes one thing. Arm 2's δ runs from exp 49's private treatment (δ = 0) to none before 2015 (δ = 1).
- **Arm 3's u_pre** (user, 2026-12-16), the unnotified share of private courses before 2015, sets the level of private treatment in every year (u(t) = u_pre times the 2019 and 2024 ratios). Its drug-sales prior, Beta(29.7, 23.1), has a median of 0.56 (95% 0.43–0.69). The 2019–21 prevalence survey implies about half the private contribution, a u_pre of about 0.39, which that prior makes unlikely. Arm 3 uses Beta(2, 2) on (0, 0.7): median 0.35 (95% 0.07–0.63), keeping the old prior's upper end. Widening u_pre, rather than adding a scale on P, keeps 29 parameters and puts less private treatment in the parameter that represents it.
  - **Its effect on P,** the unnotified true-TB courses per notification, P(t) = τ(f)/0.45 × u(t)/(1 − u(t)), with exp 49's priors on r2019, r2024 and f ([prior_P.py](prior_P.py); [prior_P.png](prior_P.png)). Median (95% interval):

    | P | Exp 49 prior | Arm 3 prior | Exp 49 posterior |
    |---|---|---|---|
    | Before 2015 | 1.62 (0.48–3.78) | 0.62 (0.07–2.74) | 1.20 (0.57–2.07) |
    | 2019 | 0.43 (0.11–1.24) | 0.21 (0.03–0.91) | 0.22 (0.10–0.45) |
    | 2024 on | 0.16 (0.01–0.79) | 0.08 (0.00–0.53) | 0.06 (0.00–0.21) |
    | Before 2015, share below half the exp 49 prior's median | 15% | 61% | 13% |

    ![Prior on P: exp 49's u_pre prior against arm 3's](prior_P.png)

  - **Reading it:** τ(f) varies three-fold over f's prior, so exp 49's prior on P was already wide, and its data pulled P before 2015 below the prior's median, mostly through a higher f. A uniform prior on u_pre would have put the most prior weight on P near zero, because P = u ÷ (1 − u) compresses low u. Beta(2, 2) puts little weight there, but its median P before 2015 is still 0.62, so arm 3 leans towards less private treatment, as intended. Lowering u_pre cuts P proportionally more before 2015, where u is high, than after 2019 (for example 0.31 against 0.45 for halving u_pre), so arm 3 also acts a little like arm 2's phase-in.
- **Phase-in (arm 2)** uses the knots of the unnotified share u(t) (`tbode4.private.u_t`): its level before 2015, linear from 2015 to 2019.
- **Arm 4 combines arms 1 and 3** (user, 2026-12-16). Cures from private treatment depend on roughly the product of the level and the cure share, P × τ × (1 − r_u), so the data constrain the product better than either factor. Arm 4 shows how the posterior splits it when both are open. What separates them is previous treatment: lower effectiveness leaves more people previously treated and still ill, a lower level fewer.

### Option 2: TB deaths on private treatment (arms 1–4)

A share d_u of unnotified courses for people with TB dies of TB at once: the notified course's TB death share in the same year (`outcome_shares_v12`'s `died_tb`, about 3.6%), so private treatment kills at least as many as notified treatment. These deaths count in TB mortality. The rest of the course follows the notified one:

- **relapse:** the notified course's relapse share, through `relapsing_unnotified`, as now;
- **staying ill:** the rest of r_n (failures and losses not cured);
- **extra return:** ζ (or ζ_pre) times the notified course's remaining share, k = 1 − r_n − d_u;
- **cured:** k(1 − ζ).

With d_u = 0 this is exp 49's model except that ζ acts on k instead of 1 − r_n, a difference of d_u ζ (about 0.5 points of return). Arm 0 keeps exp 49's formula exactly.

`TBTreatV12` gains the option `tx_unnotified_death` (off by default): TB death from symptomatic TB at the unnotified rate × d_u, competing with the unnotified transition (at the rate × (1 − d_u)), so a share d_u of unnotified starts die. `tbode4.v14_schedules(d_u=...)` splits the rate, and the other shares are passed as shares among those not dying.

### Targets: 17

Exp 49's 15, plus two ratios, with the existing ratios' definitions, data series and method:

| Target | Data | Likelihood | 95% interval |
|---|---|---|---|
| Incidence, 2015 ÷ 2005 | WHO, pulmonary-scaled, HIV-negative: 170.3 ÷ 215.6 = 0.790 | log-Normal, σ = 0.137, truncated at 1 (zero likelihood above) | 0.60–1.00 |
| TB mortality, 2015 ÷ 2005 | The same: 21.2 ÷ 38.8 = 0.545 | log-Normal, σ = 0.137 | 0.42–0.71 |

- **The mortality ratio's σ:** tb_LAI_TPT's method for its ratio targets (`hm_common.calibration_sigmas`). σ = √(CV₁² + CV₂² − 2ρ CV₁ CV₂), with each year's CV from WHO's 95% bounds, ln(hi ÷ lo) ÷ 3.92, and ρ = 0.5 for WHO's estimates in different years. It gives 0.118 and 0.130 for the existing 2024 ÷ 2015 ratios, against their 0.112 and 0.120.
- **The incidence ratio's σ and bound** (user, 2026-12-16): the same method gives 0.434, because WHO's bounds on India's incidence in 2005 are very wide (66–440). But those bounds are mostly uncertainty in the level, shared across years, and the trend is better known. The method can't separate the two: even with ρ = 1, it gives 0.35. So the incidence ratio takes the mortality ratio's σ, 0.137 (same years, same estimator), and incidence can't have been lower in 2005 than in 2015: the likelihood is zero for a ratio above 1.
- **What they constrain:** exp 49's posterior has a mortality ratio of about 0.25, far below 0.545, and an incidence ratio of about 0.46, below 0.79. Exp 37's had about 0.57 and 0.77.
- **WHO's estimates before 2015 are modelled,** not measured. Notifications in the 2000s are counts, but they depend on coverage as much as on burden, so they are shown against the trajectories, not used as targets.

### Everything else as exp 49, with two settings from CONVENTIONS.md 8

The cohort ODE (single-year age groups aged by cohort, 2-month steps, one RK4 substep, a rerun at four substeps above a force of infection × step of 0.5), the solves, the deaths rule, exp 46's likelihoods. The died share stays at WHO's 1999–2023 mean (3.88%), so only private treatment and the new targets change. CONVENTIONS.md 8's current settings apply:

- **`beta`'s prior:** log-uniform 2–60;
- **SMC:** `ss.fitting.smc(samples=1000, moved=0.9999, max_moves=100)` through exp 49's `smc_staged`, which saves each stage and resumes a stopped run.

### Stage 0: build and checks (laptop)

1. **`tx_unnotified_death` in `TBTreatV12`,** with unit tests in `v4/tests/`: off by default, every existing test passes and exp 49's best point reproduces exactly. On, the unnotified flows match d_u, the relapse share, the staying share, ζk and k(1 − ζ) step by step, and the deaths appear in TB mortality.
2. **Each arm's draw at exp 49's best point:** arm 0 gives exp 49's targets exactly. Arms 1–4 at exp 49's best point (with δ = 0, and ζ and u_pre at that point's values) differ from it only through the deaths.
3. **The new targets' code** checked against the yearly trajectories (exp 49's `yearly_series`).
4. **Step halving** at three points per arm: monthly against 2-month steps, every target within 0.1%.

### Stage 1: coverage check (zebra)

2,000 prior draws per arm. Each target's data interval should fall inside the prior predictive spread; the check passes on each target's own coverage (CONVENTIONS.md 8). How many targets the best draws miss is reported for information, not required to be zero: exp 46's 4,000 draws met no more than 11 of its 15 targets at once, yet exp 47's point fit and exp 49's posterior met them all. If an arm fails, it stops there and comes back to you.

### Stage 2: SMC (zebra)

Two seeds for the arms that could be adopted (1, 3 and 4), one seed for arm 0 (the comparison) and arm 2 (exploratory; a second seed follows if it looks promising) (user, 2026-12-16). Eight runs, two at a time on 75 workers each, with exp 49's memory and load guards:

1. arm 1, seeds 1 and 2;
2. arm 3, seeds 1 and 2;
3. arm 4, seeds 1 and 2;
4. arm 0 seed 1, with arm 2 seed 1.

- **Why two at a time:** SMC waits for each step's slowest points, so in exp 49 most workers sat idle at the end of each step (100 workers used 2–55 cores). Two runs on half the workers each should fill that time, about 9–10 hours in all, against about 13 one after another. After the first pair, the queue compares its model runs per minute with exp 49's seed 1 (one run on 150 workers). If the pair isn't at least 10% faster, the rest run one at a time on 150 workers.
- **Memory:** 150 workers in all, as in exp 49 (at most 1.6 GB each).
- **Pausing for other users of zebra** (user, 2026-12-16): a driver script (`run.py queue`, in tmux) runs the pairs in order.
  - **Between pairs** (and between single runs, if it falls back to them): before starting each, it checks for a file named `PAUSE` in the experiment's folder. If the file is there, it waits until it's removed, then goes on.
  - **Immediately:** stopping the tmux session stops everything. Each run saves after every stage, so rerunning `run.py queue` resumes each unfinished run from its last stage, losing at most one stage (about 10 minutes), and skips finished runs.
  - **Records:** the driver logs every start, finish, pause and resume, with the time and zebra's load and free memory.

### What is reported

For each arm, as exp 49:

- **convergence:** agreement between the seeds on every parameter (two-seed arms), steps per stage, log evidence;
- **fit:** each target's posterior predictive against its data, the best log-likelihood, the weight more than 20 below the best;
- **the deaths rule and μ_f** (the solved TB death rate on the fail track) against the effective prior;
- **each parameter** against its prior;
- **the figures:** parameters, targets, true treatment outcomes (notified and private), and trajectories by year against WHO and notifications from 2000.

Across arms, in one table:

- the best log-likelihood and posterior log-likelihoods, and the log evidence (noisy: exp 49's seeds differed by 2.2);
- the two new targets' fit;
- the burden before 2010 against WHO: incidence, mortality and 15+ prevalence in 2000 and 2005, and notifications in 2000–2010;
- private treatment: cures per notification, P × τ × the private course's cure share, in 2005 and 2020;
- the previously treated shares, of notifications (a target) and of prevalent TB (an output; the survey's 26.5%);
- the medians of ζ, δ, u_pre, f, coverage and `sym_dead_1995`, against exp 49's.

### What would decide it

An arm's posterior is usable if it meets exp 49's three criteria, with the count scaled to its parameters:

1. the seeds agree on all but two parameters, with no stage at `max_moves` (arms 1, 3 and 4; arms 0 and 2 have one seed, so their convergence isn't checked);
2. every target's posterior median inside its data interval, the 2005 ratios included;
3. under 1% of the weight more than 20 below the best log-likelihood.

The arms are then compared on fit and on the burden before 2010. Which arm becomes the model is for you to decide on the results; the experiment recommends one.

## Not covered

- **Treatment before 1995** (private sector, national programme from 1962): the other candidate cause of the early burden, for a later experiment.
- **The died share's window** (1999–2023 against 2019–2023): unchanged here.
- **Re-identification on synthetic targets** (CONVENTIONS.md 8): not done for v14's model, or for these arms.
- **Agents at posterior sets.**

## Files

To be listed in SUMMARY.md: `run.py` (arms, stages, summaries and figures, reusing exp 49's), the runs, their logs and summaries, the figures, and `versions.json`.
