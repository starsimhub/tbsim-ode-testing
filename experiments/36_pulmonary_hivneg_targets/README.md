# 36: Recalibrating with targets for pulmonary, HIV-negative TB

**Status:** run; findings in [SUMMARY.md](SUMMARY.md). The agents check (step 4) moved to [exp 37](../37_notif2019_coverage_bound/README.md).
**Track:** v4 (`v4/.venv`; tbsim `origin/v4` @ `a2ae583`, starsim `origin/v4` @ `0089ac0f`).
**Run on:** zebra (160 cores) for the IMIS runs; the laptop for the baseline, the coverage check and the summary.

## Why this experiment

The model's active TB is infectious pulmonary disease in people without HIV: there is no extrapulmonary TB and no HIV. But some of exp 32's targets ([exp 24](../24_treatment_calibration/README.md)'s, taken from tb_LAI_TPT) count more than that:

| Target | Data | Counts extrapulmonary TB? | Counts people with HIV? |
|---|---|---|---|
| Prevalence (15+, 2020) | National prevalence survey: pulmonary TB confirmed by sputum | No | Yes |
| Notifications (2020), in Prev_to_Notif | WHO `c_newinc`: new and relapse cases of every form | Yes, 29% in 2020 | Yes |
| Incidence, in Prev_to_Inc, Mort_to_Inc, Inc_Ratio | WHO `e_inc`: every form, HIV-positive included | Yes | Yes |
| TB deaths, in Mort_to_Inc, Mort_Ratio | WHO `e_mort`: HIV-negative TB deaths plus HIV-positive TB deaths | Yes | Yes |

- **Notifications:** the model reports treatment starts × (1 + `over_detection`), so `over_detection`, with a prior up to 0.20, is all that can absorb extrapulmonary cases. Absorbing them alone would take about 0.41. Within the prior, the model must put more pulmonary cases on treatment than were notified, which overstates treatment's effect on transmission.
- **HIV:** HIV-positive TB deaths fell from 3.9 to 0.4 per 100,000 over 2015–2024, so Mort_Ratio (2024 ÷ 2015) is 0.66 with them and 0.73 without.

Exp 32's posterior fit every target but showed three tensions: too few notifications, mortality falling too fast (0.58–0.60 against 0.66) and prevalence falling too fast after 2020. Pulmonary-only notifications raise Prev_to_Notif from 2.66 to 3.77 years, so the posterior should need less treatment, which may ease the too-fast declines. The HIV-negative Mort_Ratio pulls the other way.

## Question

With targets restricted to the pulmonary, HIV-negative TB the model represents, does the ODE still meet every target? How do the posterior and its predictions change from exp 32's, in particular treatment coverage and the declines in mortality and prevalence? Do agents still match the ODE at the new posterior?

## Target definitions (the change)

WHO's data: `data/TB_burden_countries_2026-03-26.csv` and `data/TB_notifications_2026-03-26.csv` (in `../data`), India, rates per 100,000 from WHO's counts and its population (`e_pop_num`). Prevalence (310.3 per 100,000 at 15+) and the progression targets are unchanged.

| Target | Exp 32 | Here | New mean | Exp 32's |
|---|---|---|---|---|
| Prev_to_Notif | ÷ all notified cases (116.7) | ÷ pulmonary notified cases, new and relapse, bacteriologically confirmed or clinically diagnosed (2020: 82.3) | 3.77 y | 2.66 y |
| Prev_to_Inc | ÷ incidence, every form (197.5) | ÷ incidence × the pulmonary share of notifications, p = 0.750 (148.1); HIV-positive TB kept | 2.10 y | 1.57 y |
| Mort_to_Inc | All TB deaths ÷ all incidence, 2024 | HIV-negative TB deaths ÷ HIV-negative incidence, 2024 (both × p, which cancels) | 0.112 | 0.113 |
| Inc_Ratio | All incidence, 2024 ÷ 2015 | HIV-negative incidence (`e_inc` − `e_inc_tbhiv`; × p cancels) | 0.811 | 0.790 |
| Mort_Ratio | All TB deaths, 2024 ÷ 2015 | HIV-negative TB deaths (`e_mort_exc_tbhiv`; × p cancels) | 0.732 | 0.658 |

- **The pulmonary share p** of notifications (new and relapse) was 0.82–0.84 in 2014–2017 and 0.74–0.76 in 2021–2024 (SD 0.007), with 2020 at 0.71 (COVID). p = 0.750 is the 2021–2024 mean, applied to every year: it scales levels, and cancels in Inc_Ratio, Mort_Ratio and Mort_to_Inc. So it assumes WHO's incidence trend holds for pulmonary TB, i.e. that the fall in p reflects more extrapulmonary diagnosis and reporting rather than faster falling pulmonary incidence.
- **Deaths are scaled by the same p as incidence,** i.e. extrapulmonary TB is assumed as fatal as pulmonary. It is probably less fatal, so Mort_to_Inc is, if anything, slightly low.
- **σ:** each target keeps exp 32's log-scale σ. Uncertainty in p adds little next to them (0.007 on 0.75).

## Parameters and priors

Exp 32's, with one change: **`over_detection`'s prior is U(0, 0.5)** (user, 2026-12-01). Over-detection is reported notifications ÷ true treatment starts − 1. If a share f of clinically diagnosed pulmonary cases were false positives, it would be x·f/(1 − x·f), with x the clinically diagnosed share of pulmonary notifications: 0.456 in 2020, the target's year. Every clinically diagnosed case false (f = 1) would give 0.84, which is implausible; the bound of 0.5 corresponds to f = 0.73. Exp 32's bound of 0.20 corresponds to f = 0.37.

## Model

Exp 32's: `tbode4.fastode_age.run_cohort()` at monthly steps with the mid-step force of infection, a 100-year frozen start, then 1950–2041 with WPP's demography and exp 24's treatment scale-up (CONVENTIONS.md 8, 10). Exp 32 ran at earlier pins; here the current pins and Starsim's defaults for births (CONVENTIONS.md 10), whose effect is measured in step 1.

## Method

1. **Baseline (laptop):** exp 32's 400 posterior draws (exp 35's set, 200 per seed) at the current pins, against the old and the new targets: the pins' effect on the old targets, and how far exp 32's posterior misses the new ones.
2. **Coverage check:** 5,000 prior draws (CONVENTIONS.md 8). Each new target's interval should fall inside the prior predictive.
3. **Real targets, IMIS seeds 1 and 2,** exp 32's settings (10,000 initial draws, 1,000 per component, the stopping rule or 300 iterations). Convergence compared on parameter marginals, as in exp 32. Report the weight on badly fitting points (log-likelihood more than 20 below the best), as CONVENTIONS.md 8 now asks.
4. **Consistency with v4's model (not run here; run in exp 37 at its posterior):** at 6 posterior sets (3 per seed, weighted resampling without replacement, none among the badly fitting points), v4's ODE (exact aging at quarter-year groups) and weekly agents (20 reps, 100,000 agents, as exp 34) against `fastode_age`, on every target and on yearly trajectories. The model is unchanged, so this checks that the new posterior's region (lower coverage, perhaps higher over-detection) holds no surprises; exp 34's tolerances apply.

No re-identification: the model, parameters and likelihood forms are exp 32's, which passed it; only target means and one prior bound change.

## Outputs

As exp 32 (posterior with weights, marginals against priors, posterior predictive of each target, trajectories of 200 draws 1950–2040 against the data, weighted parameter sets), plus:

- **against exp 32:** marginals and predictions side by side, especially coverage, `over_detection`, `sym_dead` and the declines in mortality (2015–2024) and prevalence (2020–2040);
- **the data shown in trajectories in both forms:** notifications all forms and pulmonary, incidence and mortality all and pulmonary HIV-negative;

## Afterwards

- **CONVENTIONS.md:** a section on the definitions of calibration targets (pulmonary, HIV-negative, the share p and its assumption, `over_detection`'s bound).
- **README:** the findings log and Plan. The treatment recalibration (`methods/treatment/treatment_parameters_v9.docx`) then builds on this posterior and these targets.

## Files

- `targets.py`: the new target means from WHO's files, with the pulmonary share and the HIV-negative series (saved to `targets.csv`).
- `calib.py`: exp 32's model per draw and IMIS, with the new targets and prior.
- `run.py`: `baseline`, `coverage`, `real`, `real_seed2`, `summary`. Each part saves its raw results (`*.obj`) and `versions.json`.
- `SUMMARY.md`: findings, written after running.
