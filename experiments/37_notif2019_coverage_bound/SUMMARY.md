# 37: Summary: recalibrating with 2019 notifications and a wider prior on 2024 treatment coverage

**Track:** v4 (tbsim `a2ae583`, starsim `0089ac0f`). The IMIS runs and the agents ran on zebra's 160 cores (`versions_zebra.json`, `agents/versions.json`). The coverage check, the summaries, the sets and the mapping check ran on the laptop (`versions.json`). Both machines use the same pins.

## Findings

- **2024 coverage leaves the bound.** With its prior widened to U(0.30, 0.95), no posterior weight lies in the lowest 5% of the range (exp 36: 38–40% within 5% of its bound of 0.50). The medians barely move, 0.53 and 0.54 against exp 36's 0.53, but the 95% interval is now 0.43–0.64.
  - **What held coverage at the bound:** the bound itself. The 2019 target asks for more notifications, but the posterior meets it mainly with more over-detection, not more treatment.
- **Prev_to_Notif fits, on the high side:** posterior medians 2.88 and 2.81 years against 2.56 (95% interval 2.01–3.27).
  - **Notifications in 2019:** the model reports about 111 per 100,000, against the data's 121.
  - **Over-detection rises:** median 0.36 / 0.34, against exp 36's 0.21 / 0.33 and exp 32's 0.12–0.14. About 5% of weight lies within 5% of its upper bound of 0.5, which is what a posterior flat there would give.
- **Mortality still falls too fast:** Mort_Ratio (2024 ÷ 2015) is 0.63 / 0.61 against 0.73 (95% interval 0.58–0.93), the same as exp 36.
- **The model's notifications don't follow the data's rise.** The data are pulmonary notifications per 100,000, 103 in 2015 and 127 in 2024 (+23%). Over the same years, the model's median falls from 115 to 102 in seed 1 and from 108 to 106 in seed 2. Notifications aren't a trend target, but this is the same tension as Mort_Ratio: coverage rising smoothly against falling burden can't give rising notifications and slowly falling mortality together.
- **Prev_to_Inc stays low:** medians 1.68 / 1.81 years against 2.10 (95% interval 1.61–2.73), as in exp 36 (1.76 / 1.74). The likeliest cause is children.
  - **What the target compares:** 15+ prevalence with incidence at all ages.
  - **Children in WHO's estimates:** 10.7% of India's incidence in 2024 (WHO's estimates by age), while about a quarter of the population.
  - **Children in the model:** they share the adults' natural history, so they are about 31% of prevalent TB in 2020, with higher prevalence than adults. The model doesn't output incidence by age; with the same rates at every age, their share of incidence should be similar.
  - **Size of the effect:** with adult incidence unchanged and children at WHO's share, all-ages incidence would be about a quarter lower, and Prev_to_Inc about 2.2–2.3.
  - **Two smaller contributions:** the model counts brief subclinical episodes in incidence (CONVENTIONS.md 5), and Mort_to_Inc pulls against a higher Prev_to_Inc. Together the two targets imply 0.053 deaths per prevalent case per year; the posterior has about 0.07.
  - **Not tested here.** It's a check for when natural history varies by age.
- **The projected decline in prevalence slows a little:** 15+ prevalence 2040 ÷ 2020 is 0.65 / 0.73 (exp 36: 0.62 / 0.65).
- **Agents match the ODE at the new posterior.** At 6 posterior sets, agents are within 0.8% of v4's ODE in prevalence in every window, at both weekly and monthly steps. The new region of the posterior shows nothing beyond exp 34's known effects.
  - **Weekly agents:** their target values average within 1%, except Mort_Ratio at 1.017 ± 0.011.
  - **Monthly agents:** within 1% too, except three at 1.4–1.7%: 2020's 15+ prevalence and Prev_to_Notif read high, from monthly settling, and Mort_Ratio reads low.
  - **Mort_Ratio is off in opposite directions at the two steps,** so it's noise.
  - **The region tested:** over-detection up to 0.48. The sets' 2024 coverage is 0.51–0.56, so coverage below 0.5 isn't tested.

## Coverage check (step 1)

5,000 prior draws, run in 867 s on 4 cores. 45.7% of draws have no endemic TB, as in exps 32 and 36, and none errored.

- **Prev_to_Notif:** 38% of draws fall in the new interval (2.01–3.27). The prior predictive's 5th, 50th and 95th percentiles are 1.63, 3.19 and 6.79 years.
- **Other targets:** as in exp 36; Mort_Ratio is the hardest, with 37% of draws in its interval.
- **No draw meets every target at once,** as in exps 32 and 36.

## Calibration (step 2)

**Convergence:** both seeds stopped at the 300-iteration limit (310,000 model runs, 80–84 minutes each on 160 workers), before the stopping rule, as in exps 32 and 36. There were no errors, and the IMIS mixture density matches its recomputed value exactly.

| | Seed 1 | Seed 2 | Exp 36, seeds 1 / 2 |
|---|---|---|---|
| Effective sample size | 1,023 | 1,080 | 1,014 / 424 |
| Expected unique draws in a resample of 3,000 (stopping rule 1,896) | 1,666 | 1,729 | 1,612 / 1,509 |
| Largest single weight | 0.008 | 0.011 | 0.004 / 0.037 |
| Weight on points with log-likelihood > 20 below the best | 1.2% | 0.7% | 0.4% / 1.4% |
| Parameters on which the seeds agree (each median inside the other's central 50%) | 9 of 21 | | 12 of 21 |

The seeds disagree mainly on the natural history (the latent and subclinical rates, `sym_dead`, efficacy in 1995), which the targets don't pin down. They agree on β, π, φ, coverage and over-detection. `k_latent` and log(`inf_asy`) are correlated (r = 0.81 / 0.87), as in exps 32 and 36.

**Fit:** posterior predictive median (95% interval), seed 1 / seed 2.

| Target | Mean (95% interval) | Exp 37 | Exp 36 |
|---|---|---|---|
| Prevalence 15+, 2020 (per 100,000) | 310 (247–385) | 309 / 311 | 308 / 303 |
| Share asymptomatic, 15+ | 0.654 (0.584–0.719) | 0.643 / 0.629 | 0.673 / 0.655 |
| Prev_to_Inc (years) | 2.10 (1.61–2.73) | 1.68 (1.41–2.07) / 1.81 (1.49–2.17) | 1.76 / 1.74 |
| Mort_to_Inc | 0.112 (0.087–0.144) | 0.118 / 0.124 | 0.123 / 0.117 |
| Prev_to_Notif (years) | 2.56 (2.01–3.27); exp 36 3.77 | 2.88 (2.33–3.76) / 2.81 (2.29–3.54) | 3.81 / 3.54 |
| Inc_Ratio, 2024 ÷ 2015 | 0.81 (0.65–1.01) | 0.79 / 0.84 | 0.79 / 0.83 |
| Mort_Ratio, 2024 ÷ 2015 | 0.73 (0.58–0.93) | 0.63 (0.55–0.69) / 0.61 (0.53–0.69) | 0.61 / 0.62 |
| Prevalence 15+, 2040 ÷ 2020 | 0.81 (0.56–1.17) | 0.65 / 0.73 | 0.62 / 0.65 |
| ProgressionY1 | 0.052 | 0.053 / 0.052 | 0.052 / 0.053 |
| ProgressionRatio | 0.663 | 0.658 / 0.649 | 0.651 / 0.655 |

**Parameters that moved:** posterior median (95% interval), seed 1 / seed 2.

| Parameter | Prior | Exp 37 | Exp 36 |
|---|---|---|---|
| `tx_covg_2024` | U(0.30, 0.95); exp 36 U(0.50, 0.95) | 0.526 (0.435–0.619) / 0.540 (0.452–0.636) | 0.528 (0.502–0.586) / 0.529 (0.502–0.590) |
| `tx_covg_2010_frac` | U(0, 1) | 0.85 / 0.83 | 0.70 / 0.57 |
| `over_detection` | U(0, 0.5) | 0.36 (0.13–0.49) / 0.34 (0.12–0.49) | 0.21 (0.04–0.40) / 0.33 (0.11–0.47) |
| β | U(2, 100) | 15.7 / 14.8 | 13.0 / 13.7 |
| π (reinfection risk ratio) | U(0.2, 1) | 0.30 / 0.35 | 0.41 / 0.43 |

Coverage in 2010 is now closer to 2024's (`tx_covg_2010_frac` 0.83–0.85), which keeps notifications nearer flat over 2010–2024.

**Prior bounds:** the share of posterior weight within 5% of a bound, over every weighted point. A posterior flat near the bound would give about 5%. Exp 36's shares are from 200 draws per seed.

| Parameter | Bound | Exp 37, seeds 1 / 2 | Exp 36, seeds 1 / 2 |
|---|---|---|---|
| `tx_covg_2024` | lower (0.30; exp 36 0.50) | 0.0% / 0.0% | 38% / 40% |
| `efficacy_frac` | lower (0: no rise in efficacy after 1995) | 12% / 16% | 12% / 9% |
| `tx_covg_2010_frac` | upper (1: 2010 coverage equal to 2024's) | 14% / 10% | 7% / 1% |
| π | lower (0.2) | 15% / 8% | 2% / 3% |
| `asy_sym` | lower (0.56) | 8% / 3% | — |
| `over_detection` | upper (0.5) | 5.5% / 4.4% | — |
| `sym_asy` | upper (0.85) | 1% / 1% | 11% / 4% |
| `inf_cle` | lower (0.5) | 0% / 1% | 1% / 9% |

`efficacy_frac` and `tx_covg_2010_frac` sit at natural limits. π moves back towards its lower bound, where exp 32 had it (41% / 13%).

## Consistency with v4's model (step 3)

**The sets:** 6 posterior sets, 3 per seed, drawn by weighted resampling with the badly fitting points left out. `fastode_age` puts all six inside every target's interval except one set's prevalence (seed 2's set 3, 0.0024) and one set's Prev_to_Inc (seed 1's set 0, 1.52). Their parameters span most of the posterior, with over-detection 0.17–0.48 and 2024 coverage 0.51–0.56 (`agents/sets.log`).

**Mapping check** (`agents/mapping.log`): v4's ODE at monthly steps, with exact aging, against `fastode_age` from the same table, as yearly means over 1951–2040. Exact aging is extrapolated from quarter- and eighth-year groups as 2 × eighth − quarter.

- **Prevalence, mortality, notifications, time on treatment and the population:** within 0.07%.
- **Prevalence by age group:** within 0.14%.
- **Incidence:** within 0.21%, at its largest in the 1950s. That is the ODE's first-entry count, as in exp 34 (0.25%).
- **The eight targets:** within 0.05%.

**Agents ÷ v4's ODE** (`agents/summary.log`, `by_set.csv`, `agents_vs_ode.png`, `over_time_{month,week}.png`). 100,000 agents at the start, 20 reps per set at each step, each against v4's ODE at the same step. Weekly steps are the main check. Monthly steps, the step tb_LAI_TPT runs at, were added after the weekly runs. Each value is the mean over the 6 sets of each set's mean over reps, ± the SE between sets (1.00 = match); windows are means of yearly values; "per case" is ÷ all-ages prevalence.

| Output | Step | 1950–1994 | 1995–2009 | 2010–2024 | 2025–2040 |
|---|---|---|---|---|---|
| Prevalence, all ages | weekly | 1.001 ± 0.004 | 0.992 ± 0.004 | 0.994 ± 0.003 | 1.000 ± 0.005 |
| | monthly | 0.998 ± 0.002 | 1.006 ± 0.003 | 1.005 ± 0.004 | 1.005 ± 0.004 |
| Prevalence, 15+ | weekly | 1.001 ± 0.004 | 0.992 ± 0.004 | 0.994 ± 0.004 | 1.000 ± 0.005 |
| | monthly | 0.997 ± 0.003 | 1.007 ± 0.002 | 1.004 ± 0.003 | 1.006 ± 0.004 |
| Share asymptomatic | weekly | 1.000 | 1.000 | 1.002 ± 0.001 | 1.000 |
| | monthly | 0.999 | 0.998 ± 0.001 | 0.999 | 0.999 |
| Incidence per case | weekly | 0.998 | 1.000 ± 0.001 | 1.002 ± 0.001 | 1.000 ± 0.001 |
| | monthly | 0.998 | 0.999 ± 0.001 | 0.998 ± 0.001 | 0.999 ± 0.001 |
| Notifications per case | weekly | — | 0.996 ± 0.002 | 1.000 ± 0.001 | 0.999 ± 0.002 |
| | monthly | — | 0.994 ± 0.002 | 0.997 ± 0.001 | 0.997 |
| TB mortality per case | weekly | 0.999 ± 0.001 | 1.001 ± 0.002 | 0.998 ± 0.003 | 0.998 ± 0.002 |
| | monthly | 0.999 ± 0.001 | 0.999 ± 0.002 | 1.002 ± 0.001 | 0.997 ± 0.002 |
| Population | weekly | 0.998 | 0.997 | 0.996 | 0.996 |
| | monthly | 1.000 | 1.000 ± 0.001 | 1.001 ± 0.001 | 1.000 ± 0.001 |

SEs below 0.001 are left out.

- **Monthly steps:** prevalence is within 0.7% in every window. That's at the low end of exps 34–35's range (0.5–1.8% high after 1995): the slow settling of monthly agents from the ODE's starting state (exp 27), smaller at these sets.
  - **Set by set:** 2 of 24 set-windows are beyond 2 SE.
  - **Notifications per case** run 0.3–0.6% low, the known half-step lead of time-varying rates (exp 27).
  - **The population matches** at monthly steps (1.000), as in exp 34. The weekly 0.4% shortfall is a weekly-step effect.
  - **The 65+ share** reads 0.994–0.998; the ODE's quarter-year groups alone put it 0.4–0.8% high against exact aging.
  - **Recent latent infection** reads 35% high in monthly snapshots, as in exp 34.

- **Set by set:** all-ages prevalence is beyond 2 SE of the ODE in 3 of 24 set-windows (z = 2.0, 2.7 and 2.0), against about 1 by chance. The largest gap is 0.980, one set in 2010–2024. Each set's SE is about 0.7% of prevalence, so this sits at the edge of exp 34's tolerance of about 2 SE.
- **Prevalence by age group:** within 1.2% on average in every window.
- **Population:** 0.4% low by 2025–2040, as in exps 33 and 34 at weekly steps.
- **Recent latent infection** reads 7% high, as in exp 34: weekly end-of-step snapshots catch people infected in the step before they move on. Remote latent infection is within 0.7% and the cleared share within 0.2%.
- **Pitfall checks:**
  - **Starts during a course:** 1 in 1.3 million weekly, and 26 monthly (exp 34: 10 weekly and 104 monthly, in 3.1 million each).
  - **TB deaths after a successful course:** 0 weekly, 8 monthly. These are the same rare same-step counts as exps 30–35.
  - **No starts outside symptomatic TB and no relapses outside a successful course.**
  - **Courses** average 0.500 years at both steps.

**Targets:** agents ÷ v4's ODE, mean over sets ± the SE between sets (`agents/targets.csv`, `targets_pooled.csv`, `targets.png`).

| Target | Weekly | Monthly | Sets inside the 95% interval, of 6: ODE / agents weekly / agents monthly |
|---|---|---|---|
| 15+ prevalence 2020 | 0.996 ± 0.004 | 1.014 ± 0.005 | 5 / 5 / 5 |
| 15+ share asymptomatic 2020 | 1.003 ± 0.003 | 1.000 ± 0.003 | 6 / 6 / 5 |
| Prev_to_Inc | 1.000 ± 0.004 | 1.009 ± 0.003 | 5 / 5 / 5 |
| Mort_to_Inc | 1.009 ± 0.012 | 0.992 ± 0.015 | 6 / 6 / 5 |
| Prev_to_Notif | 1.005 ± 0.006 | 1.017 ± 0.004 | 6 / 6 / 6 |
| Inc_Ratio | 0.994 ± 0.003 | 1.000 ± 0.004 | 6 / 6 / 6 |
| Mort_Ratio | 1.017 ± 0.011 | 0.983 ± 0.013 | 6 / 6 / 5 |
| 15+ prevalence 2040 ÷ 2020 | 1.003 ± 0.005 | 0.998 ± 0.006 | 6 / 6 / 6 |

Range over sets: weekly 0.979–1.060, monthly 0.925–1.040, both widest for the mortality targets (`agents/targets.csv`). The interval counts test whether a set fits the data with agents as with the ODE. The ODE's count is the same at both steps: its monthly and weekly target values agree within 0.08%.

- **Weekly averages:** within 1%, except Mort_Ratio at 1.7%.
- **Monthly averages:** within 1%, except three:
  - 15+ prevalence in 2020, 1.4% high: monthly settling, larger in 2020 than in the 2010–2024 window's mean;
  - Prev_to_Notif, 1.7% high: that higher prevalence over slightly fewer notifications, as in exp 34 (1.5%);
  - Mort_Ratio, 1.7% low.
- **Mort_Ratio is off by 1.7% at both steps, in opposite directions** (weekly high, monthly low). Exp 34 had both high (1.6% weekly, 1.3% monthly). So it's noise in a one-year ratio of deaths (each set's SE is about 2–3%), not a bias in the mortality trend.
- **Inside or outside the intervals:** weekly agents put every set on the same side as the ODE. Monthly agents differ three times, for a set at an interval's edge: one each on the share asymptomatic (about 1% off), Mort_to_Inc and Mort_Ratio (both within their rep-to-rep noise).
- **Yearly totals are rates over one year.** A target's total for a calendar year (incidence, deaths, notifications) is the rate over the steps starting in that year, times one year. Monthly steps cover each year exactly. Weekly steps (7 days) cover 52 or 53 weeks: 53 in 2020, which a plain sum would count as 1.016 years, putting weekly Prev_to_Inc 1.6% low. Agents ÷ ODE is unaffected either way, since both are counted alike. The weekly runs were summed before this was found; `agents.py`'s `annualise()` rescales their saved values.

## Files

- **Targets:** `targets.csv`, `targets.log`, `data.csv`.
- **Coverage check:** `coverage.{obj,csv,log,out}`.
- **IMIS:** `real.obj`, `real_seed2.obj` and `runs.out`.
- **Posterior outputs, per seed:** `real*_draws.csv` (200 weighted draws), `real*_posterior.csv`, `real*_fit.csv`, `real*_trajectories.csv`, `real*_summary.log`, and figures. `real*_trajectories.png` (1950–2040) and `real*_trajectories_zoom.png` (2005–2041) mark each target's 95% interval on one data point; for a ratio, it's the interval the ratio implies with its other term at the data value. `real*_trajectories_who.png` and `_who_zoom.png` show WHO's own 95% uncertainty bounds on every year's incidence and mortality instead (`who_bounds.csv`, from `targets.py`; WHO gives none for HIV-negative incidence, so it's the all-forms bounds minus HIV-positive incidence).
- **Across seeds and experiments:** `seeds_parameters.csv`, `seeds_targets.csv`, `compare.log`, `compare_marginals.png`; `summary.out` is the summary's log.
- **Step 3:** `agents/` holds the sets, the mapping check, the ODE and agent runs, the summaries and the figures. Its logs are `agents_local.out` (sets and the mapping check), `agents_runs.out` and `agents_monthly_runs.out` (zebra) and `agents_summary.out`. `agents_quick/` and `agents_quick.out` are a small test of the pipeline on exp 36's posterior and can be ignored.
