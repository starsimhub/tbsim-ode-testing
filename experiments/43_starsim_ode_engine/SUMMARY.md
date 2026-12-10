# 43: Starsim's own ODE as the calibration engine: summary

**Track:** v4 (`v4/.venv`; tbsim `origin/v4` @ `1fa92cf`, starsim `origin/v4` @ `784457c8`, 4.0.0rc7). Stages 0–2 and stage 3's ODE run on the laptop, 2026-12-09, one numba thread per run. Stage 3's agent runs are exp 42's (zebra), and its summary was run on zebra with exp 41's `agents.py`.

**Question:** with v13's treatment course, is Starsim's ODE with single-year age groups aged by cohort (`ss.Sim(aging='cohort')`: everyone moves up one group at once each year) as accurate as `tbode4.fastode_age` and no slower, so that it can be the calibration engine?

**Result:** yes on the README's rule. With 2-month steps and one RK4 substep (arm C2s), Starsim's ODE is within 0.066% of `fastode_age` on every calibration target at exp 41's three sets, and within 0.076% of exact aging on exp 37's targets. A whole draw takes 0.50 s against `fastode_age`'s 1.31 s. Weekly agents match it as closely as they match `fastode_age`. There are two caveats:

- **Outputs by age between yearly moves.** These follow the age people reach in the calendar year, not their completed age (stage 3). The calibration's targets are read on 1 January and aren't affected.
- **Year-by-year accuracy.** The C arms' prevalence, population and TB deaths by year are up to 0.17–0.22% from exact aging, against 0.01% for `fastode_age`.

## Arms

| Arm | Engine | Age groups and aging | Step | RK4 substeps |
|---|---|---|---|---|
| X | Starsim's ODE, as the exact-aging reference | 2 × eighth-year − quarter-year groups, aged at a rate | Monthly | Starsim's choice |
| Xq | Starsim's ODE (the current Starsim setup) | Quarter-year groups, aged at a rate | Monthly | Starsim's choice |
| C1 | Starsim's ODE | Single years, by cohort | Monthly | Starsim's choice |
| C1s | Starsim's ODE | Single years, by cohort | Monthly | 1 |
| C2s | Starsim's ODE | Single years, by cohort | 2 months (each of v13's 2-month phases one step) | 1 |
| F | `fastode_age` (`run_cohort()`, the calibration's model): groups one step wide, exact aging | | Monthly | (matrix exponential) |
| Fw | `fastode_age` | | Weekly | (matrix exponential) |

"Aged at a rate" means a share of each group moves up every step, which spreads ages. The model is `TBTreatV12` (v13's course, stratified by previous treatment) at exp 41's stage 2 sets 0–2, arm A (the course as specified), with India's WPP demography, 1950–2041.

## Stage 0: exp 38 at the pins

Exp 38's script (exp 35's `TBTreat`, exp 34's set 1) reproduces its targets at these pins to 5 decimals: single-year groups by cohort are within 0.18% of exact aging (population in 2040), as close as quarter-year groups aged at a rate (0.29%) (`stage0/summary.out`).

## Stage 1: accuracy

Each arm starts from the same table by single year of age and sex. Values are each target ÷ the reference, as the largest |% difference| over the three sets (0 = match) (`stage1_summary.out`, `stage1_targets.csv`):

| Target | C2s ÷ X | F ÷ X | C2s ÷ F | F ÷ Fw | C2s ÷ Fw |
|---|---|---|---|---|---|
| Prevalence, 15+, 2020 | 0.076 | 0.023 | 0.066 | 0.059 | 0.124 |
| Asymptomatic share | 0.015 | 0.014 | 0.001 | 0.007 | 0.006 |
| Prevalence ÷ incidence | 0.037 | 0.014 | 0.039 | 0.048 | 0.066 |
| Mortality ÷ incidence | 0.004 | 0.039 | 0.035 | 0.263 | 0.234 |
| Prevalence ÷ notifications | 0.026 | 0.024 | 0.030 | 0.010 | 0.034 |
| Incidence 2024 ÷ 2015 | 0.015 | 0.015 | 0.029 | 0.042 | 0.071 |
| Mortality 2024 ÷ 2015 | 0.021 | 0.002 | 0.020 | 0.129 | 0.110 |
| Prevalence 2040 ÷ 2020 | 0.021 | 0.011 | 0.032 | 0.018 | 0.038 |
| η (hidden failures' share of completed courses) | 0.003 | 0.049 | 0.051 | 0.033 | 0.084 |
| Previously treated share of notifications | 0.024 | 0.028 | 0.044 | 0.342 | 0.386 |
| Previously treated share of prevalent TB | 0.366 | 0.378 | 0.012 | 0.362 | 0.351 |
| Their odds ratio | 0.400 | 0.371 | 0.059 | 0.010 | 0.048 |

- **Exp 37's eight targets:** every C arm is within 0.076% of X and within 0.066% of F. C1 and C1s are identical (Starsim's automatic substeps add nothing), and C2s is within 0.013 points of them.
- **The previously treated shares:** F and the C arms are 0.37–0.40% from X alike, so X's extrapolation looks unreliable for these shares. The C arms are within 0.06% of F.
- **Against weekly steps (Fw):** the C arms differ as F does (up to 0.39% on the previously treated shares, 0.24% on mortality ÷ incidence). This is the effect of the monthly step that exp 41's stage 3 found. It is not caused by aging by cohort.
- **By year, 1951–2040** (prevalence and population on 1 January, notifications and TB deaths over the year): the C arms are up to 0.17% from X in prevalence and population, and 0.10–0.22% in notifications and TB deaths, against 0.01% for F. This is exp 38's 0.18% for population in 2040. C2s's previously treated share of prevalent TB is 0.46% off X in 1996 only, as treatment starts, and within 0.04% from 1998.
- **Checks:** the age groups sum to everyone alive within 9e-16, and every run compiled whole.

## Stage 2: whole draws

Set 1, median of 5 reps, one run at a time on one core. Each draw is the 100-year frozen start (1950's demography, no treatment, from the untreated equilibrium without ages), its start table, then 1950–2041, all in the arm's own setup (`stage2_summary.out`):

| Arm | Frozen start (s) | 1950–2041 (s) | Whole draw (s) | Own start ÷ shared table, largest |% difference| on any target |
|---|---|---|---|---|
| F | 0.61 | 0.69 | **1.31** | 0 |
| C2s | 0.12 | 0.38 | **0.50** | 0.008 (prevalence, 15+) |
| C1s | 0.22 | 0.83 | 1.05 | 0.008 |
| C1 | 0.53 | 2.02 | 2.55 | 0.008 |
| Xq | 2.44 | 16.06 | 18.48 | 0.041 |

- C2s is 2.6× faster than F, and C1s 1.25×. Starsim's automatic substeps cost 2.4× (C1 against C1s) for no gain, as exp 38 found.
- Each engine's own frozen start gives the same targets as the shared table, to within 0.008%. The share of non-infectious TB already asymptomatic in this episode, which Starsim's model doesn't track, is taken from `fastode_age`'s start for incidence.

## Stage 3: agents against Starsim's ODE

Exp 42's 80 runs of weekly agents (set 1, arm A; 100,000 agents at the start) are compared with Starsim's ODE at weekly steps (single years by cohort, one substep; 5.5 s a run). The outputs and windows are exp 41's (`agents_vs_starsim/agents_summary.out`, whose heading is exp 41's: here the denominator is Starsim's ODE). Values are mean ± SE over the 80 reps, 1.00 = match:

| Output | Agents ÷ Starsim's ODE, 1995–2010 / 2010–2025 / 2025–2041 | Agents ÷ `fastode_age` (exp 42) | Starsim's ODE ÷ `fastode_age`, weekly |
|---|---|---|---|
| Prevalence | 0.995 / 0.997 / 0.998 (± 0.004–0.005) | 0.996 / 0.999 / 0.999 | 1.0010 / 1.0014 / 1.0013 |
| Prevalence, 15+ | 0.994 / 0.998 / 0.998 (± 0.004–0.005) | 0.995 / 0.999 / 1.000 | 1.0017 / 1.0018 / 1.0016 |
| Every rate per prevalent case, η, previously treated shares | Equal to exp 42's to the third decimal | (exp 42's table) | Within 0.02%, except incidence (+0.10% in 1995–2010, −0.04% in 2025–2041) |

- **Agents match Starsim's ODE as they match `fastode_age`.** The two ODEs differ by 0.1–0.2% in prevalence, well inside the agents' noise (SE 0.004).
- **Outputs by age between moves.** Starsim moves everyone up a group at the start of each year. Between moves, the group for age a holds the cohort reaching age a that year, from ages a − 1 + f to a + f, where f is the time since the move. Starsim's rates are averaged with the group below to match (`cohort_mean()`). A cut at the age-15 group therefore counts people still aged 14, so it is exact only just before each move. Taken directly, prevalence at 15+ jumps 1.6% above weekly `fastode_age` at each move and falls back by the next one, 0.7–0.9% high on average. In this set 14-year-olds have higher prevalence than adults on average. Counting a share f of the age-15 group as 15+ (`prev_15_completed()` in `run.py`) brings it within 0.2% of `fastode_age` at every step. The table uses this split.
- **Calibration targets on 1 January** fall just before the move and aren't affected, which is why stage 1 didn't see it. Outputs by age over a year (flows by age, yearly means by age, survey windows) need the split, or the targets must be read at the move.

## What this means

- **Starsim's ODE meets the README's rule.** Its fastest setup that is accurate enough is single-year groups aged by cohort, with 2-month steps and one RK4 substep. It is within 0.07% of `fastode_age` on every target at three sets and 2.6× faster per whole draw. It would make the calibration run on one implementation of the model for both solvers.
- **Adopted** (user, 2026-12-09): CONVENTIONS.md 8 and 10 and CLAUDE.md record it. `fastode_age` is frozen at v13's model as a cross-check, extended only where other checks are weak; new features are checked with closed forms, Starsim's ODE at smaller steps, and weekly agents. Targets by age are read on 1 January or with the split. Whether single-year groups by cohort also become the ODE reference for agents is open.
- **Limits:**
  - one model (v13's arm A) at three sets;
  - by year, the C arms are within 0.22% of exact aging, not 0.1%;
  - 2-month steps tie the step to v13's phases, so a course with shorter phases would need monthly steps (C1s, 1.05 s);
  - agents were compared at one set.
