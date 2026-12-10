# 43: Starsim's own ODE as the calibration engine, with aging by cohort and v13's course

**Status:** run 2026-12-09; findings in [SUMMARY.md](SUMMARY.md).
**Track:** v4 (`v4/.venv`; tbsim `origin/v4` @ `1fa92cf`, starsim `origin/v4` @ `784457c8`, 4.0.0rc7; exp 42).
**Run on:** the laptop, one core per run (one numba thread), at most 4 at once.

## Why this experiment

Calibrations with ages and demography run `tbode4.fastode_age` (CONVENTIONS.md 8), a standalone copy of v4's TB model written for speed. Its ages are exact: age groups one step wide, all moving up one group each step. It has to be kept in step with v4's model by hand, every feature added twice and tested against v4's ODE. Starsim's own ODE was too slow to replace it: with quarter-year age groups aged at a rate (a share of each group moving up every step, which spreads ages; CONVENTIONS.md 10), a draw took about 6 s against 1.6 s.

Starsim now ages compartments by cohort (`ss.Sim(aging='cohort')`; opt-in, in the pins from exp 42): with single-year age groups, everyone moves up a group at once each year, as people do. [Exp 38](../38_starsim_cohort_aging/SUMMARY.md) found single-year groups aged this way as close to exact aging as quarter-year groups aged at a rate (largest difference 0.18%, population in 2040) and much faster: 1.37 s a draw at monthly steps against 1.87 s for `fastode_age`, and 0.23 s at quarter-year steps with one RK4 substep. But it ran before Starsim's later changes to aging by cohort, outside the pins, at one parameter set, with exp 35's treatment model (`TBTreat`), and on 7 outputs. v13's course needs steps that divide its 2-month phases, so quarter-year steps don't apply.

If Starsim's ODE is as accurate as `fastode_age` and no slower with v13's course, it can be the calibration engine: one implementation of the model for both solvers, and the standalone copy kept only as a cross-check.

## Question

1. With v13's course, how close is Starsim's ODE with single-year groups aged by cohort to exact aging, and to `fastode_age`, on every calibration target?
2. How long does a whole draw take, at the steps v13's course allows?
3. Do agents match it directly, as they match `fastode_age`?

## Design

### Stage 0: exp 38 at the pins

Exp 38's `run.py` as it is (exp 34's set 1, `TBTreat`), with `aging='cohort'` set explicitly, at the pins. Checks that its results survive Starsim's later changes to aging by cohort, before v13's model is added.

### Stage 1: accuracy at exp 41's three sets

The model is `TBTreatV12` (v13's course, with the stratification by previous treatment) at exp 41's stage 2 sets 0–2 (arm A: the course as specified), each with its start table by single year of age and sex, 1950–2041, India's WPP demography. Every arm starts from the same table, so differences are of the 1950–2041 run alone.

| Arm | Engine | Age groups and aging | Step | RK4 substeps |
|---|---|---|---|---|
| X | Starsim's ODE: exact aging, as exps 37–38 take it | 2 × eighth-year − quarter-year groups, aged at a rate | Monthly | Starsim's choice |
| C1 | Starsim's ODE | Single years, by cohort | Monthly | Starsim's choice |
| C1s | Starsim's ODE | Single years, by cohort | Monthly | 1 |
| C2s | Starsim's ODE | Single years, by cohort | 2 months (each phase one step) | 1 |
| F | `fastode_age` (`run_cohort()`, the calibration's model) | One step wide, exact | Monthly | (matrix exponential) |
| Fw | `fastode_age` | One step wide, exact | Weekly | (matrix exponential) |

- **Targets,** each computed the same way in every arm: exp 37's eight run-based targets (prevalence at 15+ in 2020, the asymptomatic share, prevalence ÷ incidence, mortality ÷ incidence, prevalence ÷ notifications over 2019, the incidence and mortality ratios 2024 ÷ 2015, prevalence 2040 ÷ 2020) and v13's run-based ones (η, the previously treated shares of notifications and of prevalent TB, their odds ratio). Point values on 1 January; yearly totals as the rate over the year's steps × 1 year (exp 37).
- **Also by year,** 1950–2041: prevalence, population, notifications, TB deaths and the previously treated shares, to see where any difference arises (e.g. after each yearly move by cohort).
- **Compare:** each Starsim arm ÷ X, ÷ F and ÷ Fw. The standard is CONVENTIONS.md 8's: within 0.1% of exact aging. Exp 41's stage 3 found F within 0.1% of Fw on exp 37's targets and within 0.36% on the previously treated shares, so those shares are compared with that in mind.
- **Incidence in Starsim's ODE** (first entry to asymptomatic TB per episode, plus relapses; CONVENTIONS.md 5) needs `tbode4.ode_incidence()` to work with `TBTreatV12`. If it doesn't, extending it is part of this stage, checked against `fastode_age`'s incidence without ages (as `v4/tests/test_treat_v12.py` checks prevalence and notifications).

### Stage 2: run time

Seconds per whole draw on one core, median of 5 reps at set 1: the 100-year frozen start (1950's demography held fixed, no treatment), the start table from it, and 1950–2041, for C1, C1s and C2s, against F (1.57 s on this laptop in exp 41's stage 3) and X's quarter-year part (the current setup for Starsim's ODE). The frozen start runs in Starsim too, in each arm's setup. Stage 1 compares 1950–2041 runs from one shared table; this stage also reports how far each arm's own frozen start moves prevalence in 2020 and the targets, so the whole draw is checked as a calibration would run it.

### Stage 3: agents against Starsim's ODE

Exp 42's 80 runs of weekly agents at set 1, arm A, against Starsim's ODE at weekly steps with single years by cohort (stage 1's setup, at the agents' step; a year isn't a whole number of 7-day steps, so the yearly move falls at the first step after each 1 January), and against Fw. The same outputs and windows as exp 41's stage 2 (1995–2010, 2010–2025, 2025–2041). No new agent runs: if Starsim's ODE matches Fw, agents' ratios against the two should agree within noise.

### What would make it the engine

Starsim's ODE replaces `fastode_age` for calibration if, at all three sets, its fastest setup that is within 0.1% of exact aging on exp 37's targets (and as close as F on the previously treated shares) takes no longer per draw than F. Then CONVENTIONS.md 8 and 10 change, as does CLAUDE.md's "calibrating with ages" fact, and `fastode_age` stays as a cross-check. If it is accurate but slower, the decision is between speed and having one implementation; that is for the user.

## Not covered

SMC (exp 39's follow-up, run on exp 37's calibration separately), the start without a frozen run (solving for the starting state directly, which exp 38 suggests), other courses (exp 35's `TBTreat` beyond stage 0), and agents at monthly steps.

## Files

- `run.py`: stages 0–3 (`stage0`, `stage1`, `summary1`, `stage2`, `stage3_ode`); stage 3's agent summary is exp 41's `agents.py summary`, run on zebra with `EXP41_OUTDIR` set to `agents_vs_starsim/` (holding exp 42's `agent_runs/` and `agent_sets.obj`), `EXP41_SETS=1`, `EXP41_ARMS=A`, `EXP41_REPS=80`.
- `stage0/`: exp 38's script at the pins. `runs/`: stage 1's series per set and arm. `stage1_targets.csv`, `stage1_summary.out`; `stage2_times.csv`, `stage2_own_start.csv`, `stage2_summary.out`; `agents_vs_starsim/` (`agent_ode.obj`, `agents_by_set.csv`, `agents_checks.csv`, `agents_summary.out`); logs and `versions.json`.
