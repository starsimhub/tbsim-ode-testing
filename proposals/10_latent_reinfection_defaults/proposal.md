# Proposal 10: calibrated defaults for transmission and natural history in tbsim v4

**For:** tbsim v4 (`tbsim.tb_pars()`; `reference_pars()` in `tbsim/models.py`; `rr_superinfection_*` in `tbsim/resistance.py`).
**Status:** draft, on hold until our recalibration with treatment outcomes (user, 2026-12-11). The values below are from exp 45 and will be replaced by a draw from the new posterior, with `beta` recalibrated for tbsim's default setup (README, Plan).
**Track:** tbsim `origin/v4` @ `1fa92cf`, starsim `origin/v4` @ `784457c8` (4.0.0rc7).
**Evidence:** in [tbsim-ode-testing](https://github.com/starsimhub/tbsim-ode-testing), which compares tbsim's agents with ODE versions of the same model: [exp 45](https://github.com/starsimhub/tbsim-ode-testing/blob/main/experiments/45_smc_exp37/SUMMARY.md) (the calibration); the [options note on latent progression](https://github.com/starsimhub/tbsim-ode-testing/blob/main/proposals/02_latent_progression/options.md) and [exp 16](https://github.com/starsimhub/tbsim-ode-testing/blob/main/experiments/16_two_state_vs_lai_tpt/SUMMARY.md) (the latent structure); [exp 17](https://github.com/starsimhub/tbsim-ode-testing/blob/main/experiments/17_latent_reinfection/SUMMARY.md) (latent reinfection); conventions [2](https://github.com/starsimhub/tbsim-ode-testing/blob/main/CONVENTIONS.md#2-latent-progression-two-states-with-remote-progression), [3](https://github.com/starsimhub/tbsim-ode-testing/blob/main/CONVENTIONS.md#3-latent-reinfection-and-superinfection) and [4](https://github.com/starsimhub/tbsim-ode-testing/blob/main/CONVENTIONS.md#4-progression-targets).

## Summary

`tbsim.TB`'s defaults are the LSHTM model's (Schwalb et al. 2025). Its latent infection is a single state with a constant hazard, so progression doesn't fall with time since infection as household-contact studies show it does, and the defaults miss both progression targets. tbsim v4 can front-load progression (`k_latent`), but turning it on with the LSHTM rates makes the fit worse, since they were fitted for a single state.

We propose:

1. **Defaults for transmission and natural history from one calibrated parameter set:** one posterior draw from our calibration to India on current tbsim v4, with front-loaded progression and one reinfection risk for everyone. Taking the whole set, rather than only the latent rates, keeps the defaults a model that was fitted as a whole.
2. **The LSHTM values kept as an explicit set,** e.g. `tbsim.lshtm_pars()`, so the published model stays one call away and `reference_pars()` builds on it.
3. **A parameter for remote progression relative to recent,** so the two remote rates move together.
4. **Superinfection defaults that follow the reinfection ones,** for models with strains.

This changes tbsim's default model, and replaces a published model's values with one country's calibration. We think that's justified because the current defaults don't meet the progression targets and ours were fitted on current tbsim, but it's the maintainers' call.

## 1. Why: progression after infection

Two targets come from household-contact studies (Ferebee 1970, Sutherland 1968): the share of a newly infected cohort that has reached asymptomatic TB within 1 year, B(1) = 0.0523, and B(1) ÷ B(10) = 0.663, how front-loaded progression is. Computed exactly for a cohort without reinfection or deaths:

| Parameters | B(1) | B(1) ÷ B(10) |
|---|---|---|
| Targets | 0.0523 | 0.663 |
| Current defaults (`k_latent` = 0) | 0.034 | 0.48 |
| Current defaults with `k_latent` = 6 per year, remote rates as defaulted | 0.017 | 0.33 |
| Current defaults with `k_latent` = 6, both remote rates 0.05 × recent | 0.012 | 0.57 |
| Proposed defaults (section 2) | 0.054 | 0.68 |

The current defaults progress too little in the first year and too much later. With `k_latent` > 0, the remote rates default asymmetrically: `inf_non_remote=None` keeps progression to non-infectious TB at the recent rate for life (73% of progression with the current defaults), and `inf_asy_remote` = 0 stops progression to asymptomatic TB. So front-loading barely changes the hazard (0.22 to 0.16 per year), and the recent rates and clearance would need refitting anyway.

## 2. Proposed defaults

**The calibration** ([exp 45](https://github.com/starsimhub/tbsim-ode-testing/blob/main/experiments/45_smc_exp37/SUMMARY.md)): tbsim v4's `TB` on Starsim's ODE, with single-year age groups, India's demography (UN World Population Prospects) and treatment from 1995. 21 parameters (transmission, natural history and treatment) were fitted to India's TB burden and its trends (prevalence, the share asymptomatic, and incidence, mortality and notifications relative to prevalence) and to the two progression targets, sampled by sequential Monte Carlo (2,000 posterior draws from two seeds). We propose the draw nearest the posterior medians (in standardised parameter space), rounded:

| Parameter | Meaning | Current | Proposed | Posterior median (95% interval) |
|---|---|---|---|---|
| `beta` | Contacts per person per year | 9.0 | to be recalibrated (below) | — |
| `trans_asymp` | Infectiousness of asymptomatic TB, relative to symptomatic | 0.82 | 0.63 | 0.73 (0.51–0.97) |
| `rr_reinfection_cleared`, `_rec`, `_treat`, `_inf` | Reinfection after clearance, recovery, treatment; of a remote latent infection | 1.00, 0.21, 3.15, 0.21 | 0.29 each (π) | π: 0.32 (0.21–0.87) |
| `inf_cle` | Latent → cleared | 1.90 | 0.95 | 0.79 (0.52–1.41) |
| `inf_non` | Recent latent → non-infectious TB | 0.16 | 0.33 | 0.23 (0.06–0.43) |
| `inf_asy` | Recent latent → asymptomatic TB | 0.06 | 0.26 | 0.29 (0.12–0.49) |
| `k_latent` | Recent → remote latent | 0 | 4.7 | 6.4 (1.3–11.4) |
| `rr_progression_remote` (new) | Remote progression ÷ recent | — | 0.025 | 0.054 (0.006–0.097) |
| `non_rec` | Non-infectious TB → recovered | 0.18 | 0.19 | 0.17 (0.14–0.22) |
| `non_asy` | Non-infectious → asymptomatic TB | 0.25 | 0.25 | 0.24 (0.21–0.28) |
| `asy_non` | Asymptomatic → non-infectious TB | 1.66 | 1.19 | 1.31 (0.84–1.87) |
| `asy_sym` | Asymptomatic → symptomatic TB | 0.88 | 0.71 | 0.68 (0.57–0.91) |
| `sym_asy` | Symptomatic → asymptomatic TB | 0.54 | 0.75 | 0.70 (0.47–0.84) |
| `sym_dead` | TB death from symptomatic TB | 0.34 | 0.32 | 0.33 (0.21–0.48) |

Rates are per year. Medians and intervals are from one of the two seeds; the seeds agree on every parameter.

- **`sym_dead`** is the value before 1995. Ours falls after treatment begins (to a calibrated fraction by 2024), and tbsim's default model has no treatment.
- **`rr_progression_remote`** is poorly identified: its posterior largely reflects its prior. It must be above 0: at 0, a remote infection never progresses, and the model behaves as a single latent state with raised clearance.
- **Reinfection after treatment:** π here. Our treatment model may calibrate it between π and 1, which only matters with treatment.
- **Unchanged:** treatment (`theta`, `phi`, `delta`, `p_relapse`, `dur_relapse`), background mortality and migration, and the superinfection risks of active TB (`rr_superinfection_asy`, `_sym`, both 0).

**`beta`.** Ours (15.9 in this draw) was calibrated with India's growing, aging population and its treatment, so in tbsim's default setup (no ages, births replacing deaths, no treatment) it gives a different prevalence. We'll recalibrate `beta` with the proposed defaults in that setup, to a stated prevalence, before sending.

## 3. A parameter for remote progression

`rr_progression_remote`, used for each remote rate left at `None`: `inf_non_remote = rr_progression_remote * inf_non` and `inf_asy_remote = rr_progression_remote * inf_asy`. The explicit rates stay as overrides. Avoid the name `phi`: it is the treatment-failure rate in `tb_pars()`.

## 4. Superinfection with strains

**What happens now.** A recent latent infection or non-infectious TB is superinfected by another strain at the full force of infection (`rr_superinfection_latent` = `rr_superinfection_non` = 1.0), while a remote latent infection or a recovered person is reinfected at 0.21 of it. So with strains, someone with a recent latent infection or non-infectious TB is about 5 times as likely to acquire a new strain as someone with a remote latent infection or who has recovered.

**Proposal.** `rr_superinfection_latent` defaults to `rr_reinfection_inf`, and `rr_superinfection_non` to `rr_reinfection_rec`, so that a new strain meets the same protection as a reinfection; explicit values stay as overrides. With section 2's defaults, every one is π, as in tbsim v0.10's multistrain model (`TBResistant`, where one σ covers reinfection of latent infection and of non-infectious TB with the same strain or another). We haven't yet run the model with strains.

## Consequences

- **The reference model:** `reference_pars()` in `models.py` builds the LSHTM reference from `tb_pars()`. It would build from `lshtm_pars()` instead, as would tests comparing `TB` with the reference ODE.
- **Examples and tests** that rely on the default `beta` or on the default model's prevalence would need updating.
- **Docstrings** should say where the defaults come from: one draw from a calibration to India, with the calibration's version and targets.

## Not proposed

- **Treatment and demography defaults.** Ours are specific to India's programme and population.
- **A clock reset for reinfected recent infections.** Reinfecting a recent infection leaves it recent, which is what a reset means for a state without memory. Compared with a model in which the hazard falls continuously with time since infection, this changes cumulative progression by about 0.5% at our force of infection ([exp 17](https://github.com/starsimhub/tbsim-ode-testing/blob/main/experiments/17_latent_reinfection/SUMMARY.md)).
