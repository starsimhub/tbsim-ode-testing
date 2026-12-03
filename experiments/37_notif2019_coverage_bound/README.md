# 37: Recalibrating with 2019 notifications and a wider prior on 2024 treatment coverage

**Status:** run; findings in [SUMMARY.md](SUMMARY.md).
**Track:** v4 (`v4/.venv`; tbsim `origin/v4` @ `a2ae583`, starsim `origin/v4` @ `0089ac0f`).
**Run on:** zebra (160 cores) for the IMIS runs, v4's ODE and the agents; the laptop for the coverage check, the summaries, the sets and the mapping check.

## Why this experiment

[Exp 36](../36_pulmonary_hivneg_targets/README.md) restricted the calibration targets to pulmonary, HIV-negative TB, the disease the model represents. Its posterior fits Prev_to_Notif (median 3.81 and 3.54 years in its two IMIS seeds, against 3.77), but two things in it trace back to the notification target and the treatment prior:

- **Treatment coverage in 2024 sits on its prior's lower bound.** Its prior is U(0.50, 0.95); 38–40% of posterior draws are in its lowest 5% (exp 32: 3–10%), with 95% intervals of 0.50–0.59. Coverage here is the annual rate at which people with symptomatic TB start treatment. No other parameter presses on a bound set by choice.
- **The target's notification year is 2020, the year of COVID's disruption.** India's pulmonary notifications (new and relapse, per 100,000) were 111 in 2018, 121 in 2019, 82 in 2020, 105 in 2021 and 119 in 2022. The model has no disruption: coverage rises smoothly to 2024. To match 2020 it must keep coverage low in every year, which is what pushes it onto the bound.

The prevalence survey ran from 2019 to 2021. 2019 is within it and is the last undisrupted year, and prevalence changes slowly, so the survey's estimate is a fair match to 2019's notifications. If the disruption raised prevalence during fieldwork, the 2019 ratio is slightly high, not low.

Exp 36's mortality decline (2024 ÷ 2015) also stays too fast: medians 0.61–0.62 against 0.73. Lower coverage was the posterior's main way to slow it, so it may get worse with more notifications to fit.

## Question

With Prev_to_Notif taken from 2019's notifications and 2024 coverage's prior widened to U(0.30, 0.95), does the ODE meet every target, and does coverage leave the bound? How do the posterior and its predictions (coverage, over-detection, the declines in mortality and prevalence) change from exp 36's? Do agents match the ODE at the new posterior?

## The changes from exp 36

Two changes are made together (user, 2026-12-02): a wider prior only matters if it binds, and testing them separately would take two IMIS runs.

| | Exp 36 | Here |
|---|---|---|
| Prev_to_Notif, data | 15+ survey prevalence (310.3 per 100,000 aged 15+) ÷ WHO's 2020 pulmonary notifications, all ages (82.3 per 100,000) = 3.77 years | ÷ 2019's (121.1 per 100,000) = 2.56 years |
| Prev_to_Notif, model | 15+ prevalence on 1 January 2020 ÷ treatment starts at all ages over calendar 2020, × (1 + `over_detection`) | ÷ those over calendar 2019 |
| `tx_covg_2024` prior | U(0.50, 0.95) | U(0.30, 0.95) |

- **Both sides of the ratio have the same ages,** a 15+ numerator and an all-ages denominator per person of the whole population.
- **σ is exp 36's** (log scale, 0.1247).
- **Everything else is exp 36's:**
  - the other targets: Prev_to_Inc and Mort_to_Inc scaled to pulmonary TB, with HIV-negative incidence and mortality in the ratios;
  - the priors, including `over_detection`'s U(0, 0.5);
  - `tx_covg_2010` = `tx_covg_2010_frac` × `tx_covg_2024`.
- **Reported output:** the model's notifications are reported for 2019 instead of 2020, and the trajectory plots mark 2019's data point.

The model's treatment starts include restarts after a failed course, which WHO's new-and-relapse notifications leave out. That is unchanged from exps 32 and 36; the treatment parameters document's model handles it separately.

## Model

Exp 36's (and exp 32's): `tbode4.fastode_age.run_cohort()` at monthly steps with the mid-step force of infection. Each draw starts with a 100-year frozen start, then runs 1950–2041 with WPP's demography and exp 24's treatment scale-up (CONVENTIONS.md 8, 10).

## Method

1. **Coverage check (prior predictive):** 5,000 prior draws (CONVENTIONS.md 8). Each target's interval should fall inside the prior predictive, Prev_to_Notif's new one in particular.
2. **Real targets, IMIS seeds 1 and 2,** with exp 36's settings: 10,000 initial draws, 1,000 per component, and the stopping rule or 300 iterations. Convergence is compared on parameter marginals as in exp 36. The run reports the weight on badly fitting points (log-likelihood more than 20 below the best), and the share of each parameter's draws within 5% of either prior bound.
3. **Consistency with v4's model,** as [exp 34](../34_calibrated_demography_agents/README.md) did for exp 32's posterior:
   - **Sets:** 6 posterior sets, 3 per seed, by weighted resampling without replacement and none among the badly fitting points. Each starts from its own frozen-start table by single year of age and sex.
   - **v4's ODE:** quarter- and eighth-year age groups, with exact aging extrapolated as 2 × eighth − quarter, as exp 34 did. Quarter-year groups alone are within about 0.5% of exact aging (CONVENTIONS.md 10), too coarse for tolerances of 0.2–0.5%.
   - **Mapping check:** for each set, v4's ODE at monthly steps against `fastode_age` (also monthly) from the same table. They should be within about 0.2% in prevalence, incidence, TB mortality and notifications; the agents wait until any larger gap is explained.
   - **Agents:** 100,000 at the start, 20 reps per set at each step, against v4's ODE at the same step.
     - **Weekly steps:** 120 runs, the main check.
     - **Monthly steps:** 120 runs, tb_LAI_TPT's step, added after the weekly runs (user, 2026-12-02). Exps 34 and 35 found monthly agents run 0.5–1.8% high after 1995 from slow settling.
   - **Compared:** agents ÷ v4's ODE, mean ± SE over reps, by set and window (1950–1994, 1995–2009, 2010–2024, 2025–2040), on every target and on yearly trajectories.
   - **The new region:** the posterior may reach coverage below 0.5 and higher over-detection than exp 34's sets. Exp 34's tolerances apply: weekly agents within about 2 SE of the ODE in prevalence per set and window, and the targets within about 1%.

No re-identification: the model, parameters and likelihood forms are those exp 32 tested; only a target mean and one prior bound change.

## Outputs

As exp 36: the posterior with weights, marginals against priors, the posterior predictive of each target, trajectories of 200 draws 1950–2040 against the data, and the weighted parameter sets. Also:

- **against exp 36 and exp 32:** marginals and predictions side by side, especially coverage, `over_detection`, `sym_dead` and the declines in mortality (2015–2024) and prevalence (2020–2040);
- **step 3:** ratios of agents and v4's ODE to `fastode_age` by target and by year, and the mapping check.

## Afterwards

- **CONVENTIONS.md:** a section on the definitions of calibration targets, from exps 36 and 37: pulmonary and HIV-negative TB, the pulmonary share and its assumption, the notification year, and `over_detection`'s bound.
- **README:** the findings log and Plan. The treatment recalibration (`methods/treatment/treatment_parameters_v9.docx`) then builds on this posterior and these targets.

## Files

- `targets.py`: exp 36's target means, with Prev_to_Notif from 2019 → `targets.csv`.
- `calib.py`: exp 36's setup, with the new Prev_to_Notif year and coverage prior.
- `run.py`: `coverage`, `real`, `real_seed2`, `summary`.
- `agents.py`: step 3 (`sets`, `check`, `ode`, `agents`, `summary`), a copy of exp 34's `run.py` adapted as above; outputs in `agents/`.
- Every part saves its raw results (`*.obj`) and `versions.json`.
- `SUMMARY.md`: findings, written after running.
