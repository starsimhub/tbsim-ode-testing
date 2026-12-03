# 36: Summary — recalibrating with targets for pulmonary, HIV-negative TB

**Track:** v4 (tbsim `a2ae583`, starsim `0089ac0f`). The IMIS runs used zebra's 160 cores (`versions_zebra.json`), the rest the laptop (`versions.json`).

## Findings

- **The new targets fix the notification mismatch and halve the incidence one, but not the mortality decline.** Prev_to_Notif is now fitted. Prev_to_Inc is closer but still low in its interval. Mortality still falls too fast from 2015 to 2024.
- **Treatment coverage in 2024 is held up by its prior's lower bound (0.50).** Fitting fewer notifications per prevalent case pushes coverage down, and the bound stops it. The notification target's year, 2020, is COVID's collapse in notifications, which a model with smoothly rising coverage can only match by keeping coverage low throughout. [Exp 37](../37_notif2019_coverage_bound/README.md) moves the target to 2019 and widens the bound.
- **The projected decline in prevalence is unchanged:** 15+ prevalence 2040 ÷ 2020 is 0.62–0.65, against exp 32's 0.65–0.67. Restricting the targets did not slow treatment's effect on burden.
- **The pins' effect on exp 32's targets is at most 1.3%** (step 1), so the changes below come from the targets and the prior.
- **The agents check** (README step 4) was not run here. It runs in exp 37, at that experiment's posterior.

## Exp 32's posterior against the new targets (step 1)

Exp 32's 400 posterior draws (200 per seed), rerun at the current pins.

| Target | New mean | Exp 32's draws, median | Share in new 95% interval | Share in old 95% interval |
|---|---|---|---|---|
| Prev_to_Inc | 2.10 | 1.42 | 12.5% | 93% |
| Prev_to_Notif | 3.77 | 2.85 | 36% | 96% |
| Mort_Ratio | 0.73 | 0.59 | 64% | 96% |
| Mort_to_Inc | 0.112 | 0.118 | 95% | 95% |
| Inc_Ratio | 0.81 | 0.78 | 99.5% | 99.75% |

Median log-likelihood: −0.53 against the old targets, −8.21 against the new. Medians now against exp 32 as run differ by 0.6–1.3%.

## Coverage check (step 2)

5,000 prior draws (0.73 s per draw per core; 45.7% have no endemic TB, as in exp 32). Every target's interval lies inside the prior predictive; the share of draws in each interval is 24% (Mort_Ratio) to 72% (share asymptomatic). No draw meets every target at once, as in exp 32.

## Calibration (step 3)

**Convergence:** both seeds stopped at the 300-iteration limit (310,000 model runs, about 80 minutes each), before the stopping rule, as exp 32's did. No errors; the IMIS mixture density matches its recomputed value exactly.

| | Seed 1 | Seed 2 | Exp 32, seeds 1 / 2 |
|---|---|---|---|
| Effective sample size | 1,014 | 424 | 1,034 / 1,042 |
| Expected unique draws in a resample of 3,000 (stopping rule 1,896) | 1,612 | 1,509 | 1,621 / 1,645 |
| Largest single weight | 0.004 | 0.037 | 0.004 / 0.004 |
| Weight on points with log-likelihood > 20 below the best | 0.4% | 1.4% | — |
| Parameters on which the seeds agree (each median inside the other's central 50%) | 12 of 21 | | 5 of 21 |

**Fit:** posterior predictive median (95% interval), seed 1 / seed 2.

| Target | Mean (95% interval) | Exp 36 | Exp 32 |
|---|---|---|---|
| Prevalence 15+, 2020 (per 100,000) | 310 (247–385) | 308 / 303 | 308 / 306 |
| Share asymptomatic, 15+ | 0.654 (0.584–0.719) | 0.673 / 0.655 | 0.650 / 0.641 |
| Prev_to_Inc (years) | 2.10 (1.61–2.73) | 1.76 (1.47–2.11) / 1.74 (1.47–2.10) | 1.38 / 1.48 (old target 1.57) |
| Mort_to_Inc | 0.112 (0.087–0.144) | 0.123 / 0.117 | 0.119 / 0.116 |
| Prev_to_Notif (years) | 3.77 (2.95–4.81) | 3.81 (3.22–4.51) / 3.54 (2.84–4.33) | 2.90 / 2.80 (old target 2.66) |
| Inc_Ratio, 2024 ÷ 2015 | 0.81 (0.65–1.01) | 0.79 / 0.83 | 0.77 / 0.80 |
| Mort_Ratio, 2024 ÷ 2015 | 0.73 (0.58–0.93) | 0.61 (0.52–0.70) / 0.62 (0.52–0.71) | 0.58 / 0.60 (old target 0.66) |
| Prevalence 15+, 2040 ÷ 2020 | 0.81 (0.56–1.17) | 0.62 / 0.65 | 0.65 / 0.67 |
| ProgressionY1 | 0.052 | 0.052 / 0.053 | 0.052 / 0.053 |
| ProgressionRatio | 0.663 | 0.651 / 0.655 | 0.651 / 0.656 |

**Parameters that moved:** posterior median (95% interval), seed 1 / seed 2.

| Parameter | Prior | Exp 36 | Exp 32 |
|---|---|---|---|
| `tx_covg_2024` | U(0.50, 0.95) | 0.528 (0.502–0.586) / 0.529 (0.502–0.590) | 0.571 / 0.610 |
| `over_detection` | U(0, 0.5); exp 32 U(0, 0.2) | 0.21 (0.04–0.40) / 0.33 (0.11–0.47) | 0.12 / 0.14 |
| β | U(2, 100) | 13.0 / 13.7 | 22.3 / 19.1 |
| π (reinfection risk ratio) | U(0.2, 1) | 0.41 / 0.43 | 0.25 / 0.34 |

**Prior bounds:** the share of posterior draws within 5% of a bound (about 5% if the posterior were flat there), from 200 draws per seed.

| Parameter | Bound | Exp 36, seeds 1 / 2 | Exp 32, seeds 1 / 2 |
|---|---|---|---|
| `tx_covg_2024` | lower (0.50) | 38% / 40% | 10% / 3% |
| `efficacy_frac` | lower (0: no rise in efficacy after 1995) | 12% / 9% | 2% / 14% |
| `sym_asy` | upper (0.85) | 11% / 4% | 1% / 1% |
| `inf_cle` | lower (0.5) | 1% / 9% | 0% / 3% |
| `tx_covg_2010_frac` | upper (1: 2010 coverage equal to 2024's) | 7% / 1% | 12% / 5% |
| π | lower (0.2) | 2% / 3% | 41% / 13% |

Only `tx_covg_2024`'s bound is both a choice and pressed hard; `efficacy_frac` and `tx_covg_2010_frac` sit at natural limits. π moves off its bound.

## Files

`baseline.*`, `coverage.*`, `real*.obj` (IMIS runs), `real*_draws.csv` (200 weighted draws), `real*_posterior.csv`, `real*_fit.csv`, `real*_trajectories.csv` and figures, `seeds_parameters.csv`, `seeds_targets.csv`, `compare.log`, `compare_marginals.png`, `runs.out` (IMIS log).
