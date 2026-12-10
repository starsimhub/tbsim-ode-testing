# 44: Single-year groups aged by cohort as the ODE reference for agents

**Status:** run 2026-12-10; findings in [SUMMARY.md](SUMMARY.md).
**Track:** v4 (`v4/.venv`; tbsim `origin/v4` @ `1fa92cf`, starsim `origin/v4` @ `784457c8`, 4.0.0rc7).
**Run on:** ODE stages on the laptop, one core per run, at most 4 at once; agent runs on zebra.

## Why this experiment

When agents are compared with v4's ODE, the ODE is run with quarter-year age groups aged at a rate: a share of each group moves up every step (CONVENTIONS.md 10). That spreads a cohort's ages, but by little enough: within 0.5% of exact aging in population and prevalence by age (exp 30). With weekly steps, a run takes about 30 s. For better accuracy, eighth-year groups are added and the two are extrapolated to exact aging (2 × eighth − quarter).

Calibration uses Starsim's ODE with single-year groups aged by cohort instead: everyone moves up one group at once each year (CONVENTIONS.md 8; [exp 43](../43_starsim_ode_engine/SUMMARY.md)). Exp 43 found it within 0.08% of exact aging on the calibration targets and within 0.22% by year. Weekly agents matched it as closely as they match `fastode_age` (a standalone copy of the model with exact aging), and it ran a weekly run in 5.5 s. But exp 43 checked agents at one set only, compared outputs by age only at 15+, and didn't run monthly agents.

Between yearly moves, a single-year group holds the cohort reaching that age during the year, from ages a − 1 + f to a + f (f the time since the move). So outputs by age over a year need the boundary group split: a share f of it counts as the older age (exp 43's `prev_15_completed()`). Without the split, prevalence at 15+ averaged 0.8% high.

If the cohort ODE is as close to exact aging as the quarter-year reference, by age as well as overall, one ODE setup can serve both calibration and comparisons with agents, at a sixth of the cost.

## Question

1. At weekly and monthly steps, how close is Starsim's ODE with single-year groups aged by cohort to exact aging, overall and by age group, with the split? Is it at least as close as the quarter-year reference?
2. Do weekly and monthly agents compare with it as they compare with exact aging, at more than one set?

Monthly steps are included throughout, as the step the model will be run at (user, 2026-12-10). Weekly steps are the most accurate comparison.

## Design

**Model and sets:** `TBTreatV12` (v13's course with the stratification by previous treatment), arm A (the course as specified), India's WPP demography, 1950–2041.

- **Stage 1** uses 12 sets: exp 41's stage 2 sets 0–2, and 9 more drawn at random from the same pool (exp 41's stage 1 draws meeting all three treatment targets), each built as exp 41's `make_sets()` builds its sets.
- **Stage 2** uses sets 0–2.
- **Starting state:** each set starts from its settled start table, by single year of age and sex, from `fastode_age`. Every arm starts from the same table.

**Outputs, the same in every arm and stage:**

- **All ages:** prevalence, population, and exp 41's per-step outputs: notifications, TB deaths (overall and on treatment), loss to follow-up, relapses, hidden and recorded failures, completed cures, incidence (first entry to asymptomatic TB per episode, plus relapses; CONVENTIONS.md 5), η, and the previously treated shares of notifications and of prevalent TB.
- **By exp 28's five age groups** (0–14, 15–29, 30–49, 50–64, 65+): prevalence and the share of the population.
  - In the cohort ODE, these are taken with the boundary groups split (15, 30, 50 and 65) and also unsplit, so the split's effect is reported.
  - Agents' ages are exact; they are counted with exp 34's `AgeCounts`, which leaves out agents dying in the step.
- **Summaries:**
  - means over exp 41's windows (1950–1995, 1995–2010, 2010–2025, 2025–2041);
  - values on 1 January each year;
  - the largest difference at any step, which shows the cohort ODE's within-year sawtooth.

### Stage 1: ODE against exact aging

| Arm | Engine | Age groups and aging | Step | RK4 substeps |
|---|---|---|---|---|
| Cw | Starsim's ODE | Single years, by cohort | Weekly | 1 |
| Cm | Starsim's ODE | Single years, by cohort | Monthly | 1 |
| Qw | Starsim's ODE (the current reference) | Quarter years, at a rate | Weekly | 1 |
| Qm | Starsim's ODE | Quarter years, at a rate | Monthly | 1 |
| Fw | `fastode_age` (exact aging) | One step wide | 1/52 year | (matrix exponential) |
| Fw365 | `fastode_age` | One step wide | Starsim's weekly step, 7/365 year | (matrix exponential) |
| Fm | `fastode_age` (exact aging) | One step wide | Monthly | (matrix exponential) |

- **The weekly reference runs at 1/52 year,** which puts WPP's age edges on `fastode_age`'s grid (CONVENTIONS.md 8). At Starsim's weekly step (7/365 year) they fall between grid points: in a test at set 0, its population ran 0.49% low by 2040 and prevalence about 0.1% low, against 1e-5 at 1/52. Exps 41–43 compared agents with `fastode_age` at 7/365, so Fw365 measures that reference's error at every set. Starsim's arms need no such alignment.
- **Comparisons:** each Starsim arm against `fastode_age` (Cw and Qw against Fw, Cm and Qm against Fm). Where the grids differ (Starsim's weekly steps against 1/52), the reference's stocks are interpolated to the arm's steps for the largest difference at any step. The reference is `fastode_age`, not 2 × eighth − quarter: exp 43 found the extrapolation unreliable for the previously treated shares.
- **Step effect:** monthly against weekly within each engine, to separate the step's effect from aging's.
- **Substeps:** one RK4 substep in every Starsim arm. A substep is one RK4 pass across the step; Starsim's automatic choice changed nothing in exps 38 and 43. As a check, Qw is also run once at Starsim's choice at set 0, since the quarter-year reference has so far run that way.
- **Run time:** seconds per run, one at a time on one core, median of 3 reps at set 0.

### Stage 2: agents

- **Runs:** weekly and monthly agents (`TBTreatV12`, 100,000 at the start, single-year age groups so they read the start table, `tbode4.use_drawn_start()`), at sets 0–2. There are 80 reps per set and step (480 runs), with new seeds.
  - Exp 42's weekly runs at set 1 have no outputs by age group, so they aren't reused.
  - Exp 41's runs at sets 0 and 2 were made at the old pins, where agents' random draws differ.
- **Cost:** about 342 s per weekly run (exp 42); monthly runs are likely about a third of that.
- **Compared:** agents ÷ Cw, Qw and Fw (1/52 year) at weekly steps, and ÷ Cm, Qm and Fm at monthly steps, as mean ± SE over reps, by window, overall and by age group.
- **What the monthly comparison tests:** monthly agents started at the ODE's settled state run up to 0.8–1.8% high in prevalence after 1995 against the exactly aged ODE (slow settling of remote latent infection; exps 27, 34, 35). So it tests whether the cohort ODE and `fastode_age` give the same ratio, not whether agents match within noise.

### What would make it the reference

Single-year groups aged by cohort replace quarter-year groups as the ODE reference for agents if all of the following hold:

1. At all 12 sets and both steps, Cw and Cm (with the split) are within 0.5% of `fastode_age` at the same step, in prevalence and population share by age group and in every all-ages output, by window and on 1 January. They must also be no further from it than Qw and Qm.
2. In stage 2, agents' ratios to the cohort ODE agree with their ratios to `fastode_age` within noise, at both steps.

Then CONVENTIONS.md 10, CLAUDE.md's "quarter-year groups" fact and the README change. The extrapolation 2 × eighth − quarter would stay for comparisons that need better than 0.5%. If the cohort ODE is close on the all-ages outputs but not by age, the decision is the user's.

## Not covered

- other courses (exp 35's `TBTreat`);
- agents at more than three sets;
- the household network and child transmission;
- a split for flows by age (none is compared here).

## Files

- `run.py`: `sets`, `stage1`, `times`, `summary1` (laptop); `stage2` (zebra, `EXP44_NCPUS=120`), `summary2`.
- `sets.obj` (the 12 sets); `ode_runs/` (stage 1's per-step series by set and arm); `stage1_compare.csv`, `stage1_summary.out`; `agent_runs/` (per-step series per agent run, with zebra's `versions.json`); `stage2_by_set.csv`, `stage2_summary.out`; logs and `versions.json`.
