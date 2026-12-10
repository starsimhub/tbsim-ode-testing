# 44: Single-year groups aged by cohort as the ODE reference for agents: summary

**Track:** v4 (`v4/.venv`; tbsim `origin/v4` @ `1fa92cf`, starsim `origin/v4` @ `784457c8`, 4.0.0rc7). Stage 1 ran on the laptop and stage 2's agent runs on zebra (same pins; its `versions.json` is in `agent_runs/`), 2026-12-10.

**Question:** at weekly and monthly steps, is Starsim's ODE with single-year age groups aged by cohort (everyone moves up one group at once each year; the calibration's engine, CONVENTIONS.md 8) as close to exact aging as the current reference for agents, quarter-year groups aged at a rate (a share of each group moves up every step)? And do agents compare with it as they do with exact aging?

**Result:** yes, and it is closer.

- **ODE against ODE (stage 1):** with outputs by age split at the boundaries (below), the cohort ODE is within 0.3% of exact aging on 1 January, overall and by age group, at 12 sets and both steps. The quarter-year reference is off by up to 1.2% in prevalence by age group and 2.9% in the share of the population aged 65+. CONVENTIONS.md 10 had given it as within 0.5%.
- **Agents (stage 2):** their ratios to the cohort ODE equal their ratios to exact aging to within 0.002 in prevalence (overall and by age group) and every rate per case, at 3 sets and both steps.
- **Cost,** one run at a time on one core (median of 3 at set 0, `stage1_times.csv`):
  - cohort ODE: 7.2 s weekly, 0.9 s monthly;
  - quarter-year groups: 46 s weekly, 6.2 s monthly;
  - `fastode_age`: 20.8 s at 1/52 year, 0.8 s monthly.

**Exact aging** is `tbode4.fastode_age`, a standalone copy of the model whose age groups are one step wide and move up one group each step ([exp 31](../31_fastode_ages/SUMMARY.md)). It is frozen at v13's model as the calibration's cross-check.

**The split:** between yearly moves, the cohort ODE's group for age a holds the cohort reaching age a that year: ages a − 1 + f to a + f, where f is the time since the move. For outputs by age group, a share f of each boundary group (ages 15, 30, 50, 65) is counted in the older group and 1 − f in the younger (`broad()` and `adult()` in `run.py`). The split assumes ages are spread evenly within a group.

## Design in brief

- **Model:** `TBTreatV12` (v13's treatment course, stratified by previous treatment), arm A (the course as specified), with India's WPP demography, 1950–2041.
- **Sets:**
  - stage 1: exp 41's three sets and 9 more drawn at random from the same pool (draws meeting all three treatment targets);
  - stage 2: the first three.
- **Starting state:** each set starts from its settled table by single year of age and sex.
- **ODE arms:**

  | Arm | Model | Step |
  |---|---|---|
  | Cw, Cm | Cohort ODE, one RK4 substep (one RK4 pass across each step) | Weekly, monthly |
  | Qw, Qm | Quarter-year groups aged at a rate, one RK4 substep | Weekly, monthly |
  | Qw_auto | As Qw, with Starsim's automatic substeps (how the reference has run so far) | Weekly, set 0 only |
  | Fw, Fm | `fastode_age` | 1/52 year, monthly |
  | Fw365 | `fastode_age` | Starsim's weekly step, 7/365 year (as exps 41–43 ran it) |

- **Why Fw runs at 1/52 year:** that step puts WPP's age edges on `fastode_age`'s grid (CONVENTIONS.md 8). At 7/365 they fall between grid points.
- **Agents:** 100,000 at the start, 80 reps per set and step (480 runs), weekly and monthly.
- **Outputs:**
  - prevalence and population;
  - prevalence and population share in exp 28's five age groups (0–14, 15–29, 30–49, 50–64, 65+);
  - exp 41's per-step treatment outputs.

## Stage 1: ODE against exact aging

Each Starsim arm against `fastode_age` at the same step: the largest |% difference| over 12 sets (0 = match) (`stage1_summary.out`, `stage1_compare.csv`):

| Output | Cw | Cm | Qw | Qm | Qw_auto (set 0) | Fw365 |
|---|---|---|---|---|---|---|
| Population, 1 January | 0.19 | 0.19 | 0.59 | 0.57 | 0.58 | 0.49 |
| Prevalence, all ages, 1 January | 0.19 | 0.17 | 0.30 | 0.28 | 0.25 | 0.16 |
| Prevalence by age group, 1 January | 0.24 | 0.22 | 1.18 | 1.15 | 0.83 | 0.17 |
| Population share by age group, 1 January | 0.30 | 0.20 | 2.95 | 2.95 | 2.92 | 0.37 |
| Any of the above, any step | 0.50 | 0.42 | 2.95 | 2.95 | 2.93 | 0.49 |
| Rates per case, η, previously treated shares (windows from 1995) | 0.32 | 0.17 | 0.30 | 0.16 | 0.28 | 0.31 |

η is hidden failures' share of completed courses.

- **The cohort ODE, split, is within 0.3% on 1 January and over windows.** Its worst step is 0.50% (the 65+ share in mid-year), where the split's assumption of evenly spread ages is weakest. It is closer than the quarter-year reference in every output by age.
- **Unsplit,** the cohort ODE's outputs by age are off by up to 14% between moves (the 65+ share), and by 1–5% on average over windows. They are exact only on 1 January. The split is needed for anything by age over a year.
- **The quarter-year reference spreads ages.** The 65+ share is 2.9% off and prevalence in the 30–64 groups 1.2% off. Starsim's automatic substeps improve prevalence by age (to 0.83%) but not the shares. All-ages prevalence and rates per case are within 0.3%.
- **Two differences that aren't aging:**
  - **The previously treated share of prevalent TB, weekly:** 2% off on 1 January 1996 only, within 0.15% from 1998. Starsim's weekly calendar starts treatment at 1994.992, while `fastode_age` at 1/52 starts it at 1995.0. Fw365 shows the same gap.
  - **Incidence per prevalent case before 1995:** 0.26–0.30% off in every Starsim arm. This comes from how incidence is computed from Starsim's ODE, which has one non-infectious state (exp 37's `ode_incidence`).
- **`fastode_age` at 7/365 (Fw365), the weekly reference of exps 41–43,** runs 0.49% low in population by 2040 and 0.16% low in prevalence. Its rates per case are within 0.3%.
- **Monthly against weekly steps, by window from 1995:** the step moves some treatment outputs by up to 2.4% (TB deaths on treatment, loss to follow-up after cure, the previously treated shares 0.8–1.5%). `fastode_age` shows the same differences (`Fm÷Fw` alongside `Cm÷Cw` in `stage1_summary.out`). This is the step's effect on the course, not a property of either engine.
- **Checks:**
  - every age group sums to the population within 1e-15;
  - the cohort ODE moves 91 times in 91 years;
  - each worker was replaced after every run, because long-lived workers ran the laptop out of memory in a first attempt (CLAUDE.md, Environment).

## Stage 2: agents

Agents ÷ each ODE at the same step, as the range over 3 sets × 3 windows (1995–2010, 2010–2025, 2025–2041) of the mean over 80 reps. The median SE of a ratio is in brackets. The last two columns give the largest difference between agents' ratio to the cohort ODE or the quarter-year reference and their ratio to exact aging (`stage2_summary.out`, `stage2_by_set.csv`):

| Output | Step | ÷ cohort ODE | ÷ quarter-year | ÷ exact aging | Cohort − exact | Quarter − exact |
|---|---|---|---|---|---|---|
| Prevalence (± 0.004) | Weekly | 0.996–1.006 | 0.996–1.005 | 0.996–1.006 | 0.001 | 0.002 |
| | Monthly | 1.001–1.012 | 0.999–1.011 | 1.001–1.012 | 0.001 | 0.002 |
| Prevalence by age group (± 0.004–0.008) | Weekly | 0.991–1.014 | 0.988–1.010 | 0.991–1.015 | 0.002 | 0.010 |
| | Monthly | 0.997–1.027 | 0.991–1.019 | 0.996–1.028 | 0.001 | 0.010 |
| Population (± 0.001) | Weekly | 0.994–0.995 | 0.991–0.992 | 0.995–0.997 | 0.002 | 0.006 |
| | Monthly | 0.998–0.999 | 0.995–0.997 | 1.000–1.001 | 0.002 | 0.006 |
| 65+ share of the population (± 0.001) | Weekly | 1.001–1.005 | 0.990–1.004 | 1.000–1.003 | 0.002 | 0.012 |
| | Monthly | 0.996–0.999 | 0.986–0.996 | 0.993–0.998 | 0.002 | 0.012 |
| Every rate per case, η, previously treated shares | Both | as exact aging | as exact aging | 0.976–1.028 (within noise) | 0.003 | 0.003 |

- **Agents' ratios to the cohort ODE match their ratios to exact aging within noise** in prevalence (overall and by age) and every rate per case. The only differences larger than their SE are population and the 65+ share, by 0.2%: the cohort ODE's own gap from exact aging (stage 1), visible because these vary little between reps. Against the quarter-year reference, prevalence by age differs by up to 1% and the 65+ share by 1.2%.
- **Weekly agents match exact aging** in prevalence (0.996–1.006) and every rate per case.
- **Monthly agents** run 0–1.2% high in prevalence (up to 2.8% in one age group and window) against all three ODEs alike. This is monthly agents' slow settling from the ODE's starting state (exps 27, 34, 35).
- **Weekly agents' population is 0.3–0.5% below exact aging.** The gap builds up steadily from 1950 to 0.5% by 2040. Weekly agents match `fastode_age` at 7/365 (Fw365) to within 0.04% throughout, and monthly agents match monthly exact aging (1.000–1.001). So both solvers on Starsim's 7/365 weekly calendar lose about 0.5% of population by 2040, but Starsim's own ODE on that calendar doesn't. Not investigated here; prevalence and rates per case are unaffected.
- **Pitfall checks** (exp 41's `TxChecks`) are as in exp 41. The counts that aren't 0 are moves within a step the model allows, more of them at monthly steps (1,380 starts while on treatment monthly, against 322 weekly).
- **Run time:** 873 s per weekly agent run and 182 s per monthly run, with 120 workers on zebra.

## What this means

- **The cohort ODE meets the README's rule, so it becomes the ODE reference for comparisons with agents,** as well as the calibration engine. One ODE setup then serves both: 6–7× faster than quarter-year groups, and closer to exact aging. Outputs by age need the split, or must be read on 1 January.
- **For comparisons that need better than about 0.3%:** use `fastode_age` (frozen at v13's model) at 1/52-year or monthly steps, not the extrapolation 2 × eighth − quarter.
- **Earlier comparisons by age against the quarter-year reference** (exps 30, 33–35, 37) had a reference about 1% off in prevalence by age group and up to 3% in the 65+ share. Their all-ages results stand (within 0.3%).
- **`fastode_age` needs steps that put WPP's age edges on its grid** (1/52 or monthly, not Starsim's 7/365). Exps 41–43's weekly comparisons against it were 0.5% off in population and 0.16% in prevalence, with rates per case unaffected.
- **Open: weekly agents' population,** 0.5% below exact aging by 2040, shared with `fastode_age` at 7/365.
