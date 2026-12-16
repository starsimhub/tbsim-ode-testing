# 49: calibrating v14's treatment model with SMC: summary

**Track:** v4 (`v4/.venv`; tbsim `origin/v4` @ `1fa92cf`, starsim `origin/v4` @ `784457c8`, 4.0.0rc7). SMC on zebra (150 workers), checks and summaries on the laptop.

**Result:** the posterior meets all three of the design's criteria, so it is the treatment calibration's result. The two seeds agree on all 29 parameters, every target's posterior median lies inside its data's 95% interval, and no posterior draw fits badly. The posterior leans slightly toward the deaths rule's limit, by less than in the first runs. Against data the targets don't use, it has a burden before 2010 far above WHO's estimates (TB mortality in 2000 entirely above WHO's bounds), and too few previously treated people among prevalent TB.

## Background

The model is v14's treatment model with returns after unnotified treatment split and τ(f) = 1 − 0.92 f ([README](README.md); CONVENTIONS.md 9).
- **The engine:** Starsim's ODE with single-year age groups aged by cohort, 2-month steps and one RK4 substep.
- **Parameters and targets:** 29 parameters, 15 targets.
- **The sampler:** likelihood-tempered SMC (`ss.fitting.smc`). It raises the likelihood's weight β from 0 to 1 in stages, moving 1,000 draws by random-walk Metropolis steps at each stage.

**How the runs came about:** the design's first runs (`moved=0.999`, `max_moves=50`) agreed on 26 of 29 parameters, short of 27. That triggered the design's fallback, longer moves (`moved=0.9999`, `max_moves=100`), which this summary reports. The first runs' files are kept with no suffix; the fallback's carry `_moved0.9999_max100`.

## Convergence

| | Seed 1 | Seed 2 |
|---|---|---|
| Stages to β = 1 | 11 | 11 |
| Steps per stage (most; cap 100) | 38 | 38 |
| Acceptance of proposals, median over stages | 23.3% | 23.4% |
| Points proposed / run through the model | 389,000 / 169,073 | 389,000 / 170,091 |
| Distinct draws in the final 1,000 | 1,000 | 998 |
| Log evidence | −9.30 | −7.12 |
| Time on 150 workers | 100.5 min | 101.3 min |

- **Agreement:** each seed's median of every parameter lies inside the other seed's central 50%, 29 of 29. The gap between the medians is a median of 0.17 posterior SDs, at most 0.73 (`non_asy`).
- **The log evidence differs by 2.2** between the seeds, against 0.15 in the first runs, although the posteriors agree. How much the estimate varies between seeds hasn't been measured, so it isn't precise enough yet to compare models by.
- **Points outside the prior:** 56% of proposals fell outside the unit cube and weren't run.
- **Model runs:** 0.3% were rerun at four RK4 substeps, and no posterior draw needed that.
- **Cost:** a usable draw took a median of 2.6 s on zebra, with at most 1.6 GB per worker.

## Fit

Posterior predictive median (95% interval), both seeds pooled (2,000 draws), against the data's 95% interval:

| Target | Data | Posterior |
|---|---|---|
| Prevalence, 15+, 2020 | 0.0031 (0.0025–0.0039) | 0.0031 (0.0024–0.0039) |
| Asymptomatic share | 0.654 (0.584–0.719) | 0.664 (0.61–0.72) |
| Prevalence ÷ incidence | 2.10 (1.61–2.73) | **1.63** (1.33–1.94) |
| TB deaths ÷ incidence | 0.112 (0.087–0.144) | 0.111 (0.089–0.138) |
| Prevalence ÷ notifications, 2019 | 2.25 (1.77–2.88) | **2.72** (2.20–3.35) |
| Incidence, 2024 ÷ 2015 | 0.81 (0.65–1.01) | 0.78 (0.69–0.87) |
| TB deaths, 2024 ÷ 2015 | 0.73 (0.58–0.93) | 0.70 (0.58–0.86) |
| Prevalence, 15+, 2040 ÷ 2020 | 0.81 (0.56–1.17) | 0.76 (0.57–1.01) |
| Progression within 1 year | 0.052 (0.044–0.063) | 0.053 (0.044–0.064) |
| Progression, year 1 ÷ years 1–10 | 0.66 (0.58–0.76) | 0.65 (0.57–0.74) |
| Notifications, 2024 ÷ 2015 | 1.42 (1.17–1.73) | 1.30 (1.11–1.53) |
| Recorded failure | 0.0052 (0.0027–0.0090) | 0.0055 (0.0029–0.0092) |
| Relapse within 12 months of cure | 0.068 (0.027–0.135) | 0.077 (0.043–0.123) |
| Hidden failure among recorded successes (η) | 0.035 (0.007–0.100) | 0.028 (0.006–0.069) |
| Previously treated share of notifications, 2019 | 0.154 (0.125–0.186) | 0.153 (0.127–0.182) |

- **Every median lies inside its interval.** The closest is prevalence ÷ incidence: the pooled median of 1.63 sits just above the lower bound of 1.61. Seed 1's own median, 1.600, falls 0.4% below it; 43% of draws are below the bound. Prevalence ÷ notifications runs high, as in exps 47–48. Both pull in the same direction: too few incident and notified cases per prevalent case.
- **Best log-likelihood:** 17.6 for any point evaluated, about 1.2 below exp 48's point fits (18.7–18.9) and within the criterion's 2 units.
- **Posterior draws' log-likelihoods:** median 10.75, with a 5–95% range of 5.6–14.6. None is more than 20 below the best.

## The deaths rule and μ_f

A draw is rejected if treatment would raise anyone's risk of TB death (the deaths rule), or if the solved TB death rate on the fail track, μ_f, would be negative. The effective prior is exp 46's prior draws that pass both checks (1,406 of 2,210).

| | Posterior (pooled) | Effective prior |
|---|---|---|
| Deaths rule's margin (largest TB death hazard on treatment ÷ `sym_dead`), median | 0.74 | 0.66 |
| Share above 0.9 of the limit | 15.8% | 13.0% |
| Share above 0.95 | 7.4% | 6.3% |
| Smallest μ_f over the knots, median (2.5th percentile) | 0.38 (0.13) | 0.18 (0.02) |

- **The deaths rule:** the posterior has slightly more mass near the limit than the effective prior, by 1.2 times above 0.9 and above 0.95. That is the sign CONVENTIONS.md 9 asked us to watch for, but it is mild. In the first runs it was 1.5 times.
- **Rejections by stage:** the rule rejected 1.1–4.6% of runs at each stage, highest at the first. Neither seed shows a rise as β approaches 1.
- **μ_f:** the posterior moves away from zero.
- **The case for calibrating μ_f and h** therefore rests on the died share (below), not on draws piling up against the rule.

## Parameters

Posterior median (95% interval), pooled; the median's percentile in the effective prior; the 95% interval's width ÷ the effective prior's on the unit cube (1 = not narrowed). Parameters narrowed to under 0.8 of their effective prior's width:

| Parameter | Median (95%) | Percentile | Width |
|---|---|---|---|
| `beta` | 16.2 (10.0–28.4) | 23 | 0.35 |
| `tx_covg_2024` | 0.57 (0.47–0.67) | 42 | 0.31 |
| `inf_asy` | 0.25 (0.11–0.45) | 72 | 0.36 |
| α (adherence) | 0.89 (0.82–0.94) | 83 | 0.37 |
| `sym_dead_frac` | 0.68 (0.43–0.81) | 85 | 0.47 |
| `tx_covg_2010_frac` | 0.75 (0.50–0.97) | 75 | 0.49 |
| κ (end-of-course failures recorded as successes) | 0.82 (0.46–0.94) | 83 | 0.51 |
| f (share of clinical diagnoses that aren't TB) | 0.70 (0.38–0.89) | 78 | 0.59 |
| π | 0.34 (0.21–0.66) | 17 | 0.60 |
| `asy_non` | 0.90 (0.71–1.46) | 16 | 0.60 |
| `sym_dead_1995` | 0.42 (0.28–0.50) | 74 | 0.76 |
| `asy_sym` | 0.82 (0.65–0.97) | 58 | 0.78 |

- **Weakly informed (width 0.8–1):** u_pre, the unnotified share's ratio for 2019, and u_μ. The other 14 parameters stay close to their effective priors: σ, ψ, the relapse half-life, ω, ζ, the 2024 ratio, φ, `k_latent` and most rates.
- **The parameters we agreed to watch:**
  - **f** leans on its prior's upper half, with a wide interval, as expected.
  - **u_pre** sits at its prior's 70th percentile and isn't piling into the upper tail (median 0.60, 95% 0.49–0.71).
  - **`beta`** stays far from its bound of 100. Its percentile in the effective prior (23) is low because the effective prior also conditions on draws having an equilibrium, which favours high `beta`.
- **Against exp 37's posterior** (v13's treatment model), medians of the shared parameters:
  - **largely unchanged:** `beta` (15.3 → 16.2), π, `k_latent` and φ;
  - **moved:** `asy_non` falls from 1.39 to 0.90, `asy_sym` rises from 0.67 to 0.82, `sym_dead_1995` from 0.33 to 0.42 and `sym_dead_frac` from 0.59 to 0.68, and `tx_covg_2010_frac` falls from 0.84 to 0.75.
- **Figure:** [fig_parameters_moved0.9999_max100.png](fig_parameters_moved0.9999_max100.png) shows each posterior on its own scale against both priors.

## Outputs that aren't targets

Pooled median (95% interval):

| Output | Posterior | Data |
|---|---|---|
| Previously treated share of prevalent TB, 15+, 2020 | 11.1% (8.5–14.5%) | 26.5% (prevalence survey) |
| Its odds ÷ the odds of the notifications' share | 0.69 (0.56–0.86) | 2.0 |
| Unnotified share of courses, 2019 | 21% (12–35%) | |
| Over-detection, 2019 | 0.39 (0.18–0.55) | |
| τ(f), true-TB share of unnotified courses | 0.36 (0.18–0.65) | |
| Unnotified true-TB courses per notification, before 2015 | 1.20 (0.57–2.07) | |
| Returns after unnotified treatment ÷ incidence, 2020 | 1.0% (0.5–2.0%) | |

The model puts too few previously treated people among prevalent TB: 11% against the survey's 26.5%, with the odds ratio on the wrong side of 1. This is the known disagreement between the two previously treated shares (README, Open decisions; deferred until drug resistance is added). Previously treated people return straight to symptomatic TB, skipping the asymptomatic phase that makes up most of prevalence. Exp 40's prior gave a prevalence share of 4–13% and an odds ratio of 0.27–0.63, so v14's model and this calibration move it only a little. It is still the largest gap between the posterior and data.

## Trajectories against data the targets don't use

The targets use only 2015, 2019, 2020, 2024 and 2040. [fig_trajectories_moved0.9999_max100.png](fig_trajectories_moved0.9999_max100.png) (1950–2040) and its `_zoom` (1995–2041) show 200 posterior draws by year against WHO's estimates and notifications for every year from 2000. Posterior median (95% interval), per 100,000, against WHO and against exp 37's posterior (v13's treatment model, the same targets but treatment's):

| | Exp 49 | Exp 37 | WHO: pulmonary-scaled, HIV-negative (95% bounds) |
|---|---|---|---|
| Incidence, 2000 | 637 (374–1,230) | 290 (174–465) | 208 (49–450) |
| TB mortality, 2000 | 199 (115–388) | 68 (41–104) | 60 (39–86) |
| TB mortality, 2005 | 110 (74–169) | 56 (36–82) | 39 (29–50) |
| Prevalence, 15+, 1990 | 1,552 (805–4,426) | 553 (333–914) | |
| Reported notifications, 2005 | 144 (76–266) | 90 (49–160) | 100 (every form, new and relapse) |
| Incidence, 2020 | 188 (148–256) | 177 (124–242) | 145 (125–168) |

- **From 2015 on, the trajectories match exp 37's and the data.** Before 2010 they don't: v14's posterior has 2–3 times exp 37's burden before treatment, and a much steeper fall from 1995 to 2015.
- **Mortality in 2000 is the clearest conflict.** The whole posterior interval lies above WHO's upper bound (115–388 against 39–86). Notifications also overshoot in 2000–2010: the model's median peaks at 144 in 2005, against about 100 reported for every form, of which the pulmonary share the model represents is lower.
- **WHO's estimates before 2015 are themselves modelled and uncertain,** but the notifications are counts. Exp 37 stayed within WHO's bounds without targets for these years, so the difference comes from v14's treatment model and its posterior.
- **Why: treatment from 1995 is much stronger in v14, so reaching 2020's prevalence needs a far higher starting point** (`compare37.py`, `compare37_moved0.9999_max100.out`). Both models start treatment in 1995 from none, and both posteriors meet the survey's 2020 prevalence. Exp 49's 15+ prevalence falls to 0.20 of its 1995 value by 2020 (95% 0.08–0.38), exp 37's to 0.56 (0.36–0.75). Two parts of v14's treatment make the difference:
  - **Unnotified private treatment** (exp 49 only), at P unnotified courses per notification, starting with notified treatment in 1995. From 2000 to 2015 it gives 0.09–0.24 true-TB courses per person with TB per year, more than notified treatment's 0.06–0.19. It then falls to 0.06 by 2020 as the unnotified share drops. Switched off at the same 200 draws, with everything before 1995 unchanged, 2020's prevalence is 2.1 times higher (1.4–3.7), and the fall to 2020 is 0.41 instead of 0.20.
  - **More curative notified courses.** 85% of notified courses in exp 49 are on the cure track (c = α × 0.95), against exp 37's calibrated efficacy of about 0.5. Notified starts per person with TB are similar in the two models (0.16 against 0.21 in 2010). This accounts for the rest of the gap, from 0.41 to exp 37's 0.56.
  - **What the posterior does with it:** within exp 49's posterior, the 1995 prevalence rises with unnotified true-TB courses per notification (correlation 0.65 on log scales), adherence α (0.56) and coverage (0.38–0.41). In exp 37, the same role falls to efficacy (0.51–0.53) and coverage.
- **Why the targets allow it:** they constrain levels in 2019–2020 and trends from 2015 only. A fall over 1995–2015 that is too steep is invisible to them, and the fit is good from 2015 on.
- **What could fix it,** for a later decision:
  - a target before 2015: notifications in the 2000s are counts, and WHO's mortality fall from 2000 is an estimate;
  - private treatment before 1995: the model starts every course, notified or not, in 1995. India's private sector, and the national programme from 1962, treated TB before then, which would lower the burden before 1995 and make the fall after it less steep. That is already an untested candidate for the previously treated share (README, Open decisions);
  - unnotified treatment's level before 2015 and its effectiveness: u_pre's prior (from drug sales) and τ(f) set its level, and ζ its effectiveness (75% of courses for people with TB cured, against 83% for notified ones; True and recorded treatment outcomes). The data barely inform any of the three.

## True and recorded treatment outcomes

Courses notified and started in 2019–2023. Means and 95% intervals over 200 posterior draws (100 per seed), against WHO's recorded categories ([fig_outcomes_moved0.9999_max100.png](fig_outcomes_moved0.9999_max100.png), with WHO's shares by year):

| WHO records it as | WHO, 2019–2023 | Model | What it truly was, in the model |
|---|---|---|---|
| Success | 92.3% | 92.8% | Cured by completing 81.0% (75.0–85.6%); relapse after apparent cure 8.9% (5.4–13.6%); hidden failure 2.8% (0.5–6.6%) |
| Failed | 0.54% | 0.59% (0.31–0.97%) | Recorded failure |
| Died | 4.41% | 3.88% | TB 3.57%; other causes 0.31% |
| Lost to follow-up | 2.72% | 2.76% | Cured despite stopping 1.56%; not cured 1.20% |

- **What recorded success hides:** about 13 of every 100 recorded successes aren't cured (11.7 of every 100 courses), between later relapse and hidden failure. Counting cures among those lost to follow-up, 82.6% of courses truly cure.
- **Unnotified private treatment** (the figure's right panel): the model counts only courses for people with TB, τ = 36% (19–68%) of unnotified private courses. Their outcome comes at once, with no time on treatment and no death. They are set from the notified course: a share r_u = r_n + ζ(1 − r_n) returns to TB, where r_n is the share of notified courses that return (fail-track completers and losses not cured), and ζ the extra return after private treatment. Of each 100 such courses, 74.9 are cured (63.7–84.3), against 82.6 for a notified course. 8.9 relapse, 4.6 fail or are lost without cure, and 11.6 return through ζ (1.9–22.2). ζ's posterior is its prior (Beta(2.5, 15)), so the data don't inform how much less effective private treatment is. Notified courses' TB deaths count as not returning, so in the private course they become cures, about 4 of the 75.
- **Why this matters for the burden before 2015:** private courses for people with TB nearly match notified ones in effect, and before 2015 they outnumber them (Trajectories). That is the unnotified half of treatment's strong effect from 1995.
- **The died share runs low** because the solves reproduce WHO's 1999–2023 mean (3.88%; exp 35), and every 2019–2023 cohort is above it (4.0–4.9%). Using a recent window instead is a possible next step (README, Plan).

## Checks at posterior draws

At 10 of seed 1's posterior draws (the one nearest the medians and 9 at random), each run three ways ([README](README.md), stage 2):

| Check | Largest difference over the 15 targets and 10 draws | Standard | |
|---|---|---|---|
| Monthly against 2-month steps | 0.051% | 0.1% | Passes |
| The solves done twice against once | 0.57% (relapse within 12 months) | 0.3% | **Misses at 5 of 10 draws** |

- **What the solves-twice miss means:** the background death rate estimated before the run differs from the run's own enough to move relapse within 12 months by up to 0.6%, and TB deaths ÷ incidence by up to 0.34%.
- **Its effect on the fit:** each draw's log-likelihood changes by at most 0.12, small against the posterior's spread (5–95% range 9 units), so the posterior isn't materially affected. The first runs' checks gave the same picture (largest 0.51%, 4 of 10 draws).
- **Not closed:** the miss is consistent, so it is a bias, not noise. Making the calibration's draw use two passes would double its cost.
- **Substeps:** no posterior draw needed four RK4 substeps.

## What this leaves open

- **The burden before 2015:** 2–3 times exp 37's and WHO's in 2000, with all of the posterior's TB mortality in 2000 above WHO's bounds. The cause is stronger treatment from 1995 (unnotified private treatment, and more curative notified courses) with no treatment before it. Options: a target before 2015, treatment before 1995, or another look at unnotified treatment's level before 2015.
- **The prevalence survey's previously treated share** (11% against 26.5%): the largest gap between the posterior and data, already an open decision deferred until drug resistance (README).
- **The died share:** WHO's 1999–2023 mean against a recent window (2019–2023: 4.41%, or 4.15% without 2020–21). First check how many posterior draws a higher share would reject under the deaths rule.
- **The solves-twice bias:** 0.3–0.6% on relapse within 12 months at half the draws checked. Either accept it, or use two passes (double cost).
- **Re-identification on synthetic targets** hasn't been done for v14's model (README, Not covered).
- **SMC on the logit scale:** a possible improvement to the sampler (README, Plan).

## Files

- **Diagnostic:** `compare37.py` (exp 49 against exp 37 over 1995–2015), with `compare37_moved0.9999_max100.out` and `compare37_counterfactual_moved0.9999_max100.csv` (400 runs by year, with and without unnotified treatment).
- **Code:** `run.py`, with the stages `check`, `smc <seed> [max_runs]`, `checks`, `summary`, `outcomes`, the figures (`fig_parameters`, `fig_targets`, `fig_outcomes`) and `test_staged`.
  - **Settings by environment variable:** `EXP49_NCPUS`, `EXP49_MOVED` and `EXP49_MAX_MOVES` set the run. `EXP49_RUN` (`_moved0.9999_max100`, or empty for the first runs) chooses which runs the summary, checks, outcomes and figures read and write.
  - **Saving at each stage:** SMC runs through `smc_staged`, a step-for-step copy of Starsim's `smc()` that saves its state after each stage under `checkpoints/<run>/`. Rerunning the same command resumes from there. `test_staged` checks it against Starsim's `smc()` exactly, in 7 cases including stopped, resumed and capped runs. A run with the model, stopped after its first stage and resumed, was also identical to an unbroken one.
- **The fallback's runs (reported here):**
  - `smc_seed{1,2}_moved0.9999_max100.obj` / `.log`, each holding every point evaluated;
  - `summary_moved0.9999_max100.out` and its CSVs (`_convergence`, `_agreement`, `_fit`, `_rejections`, `_parameters`, `_exp37`, `_outputs`), plus `summary_figdata_moved0.9999_max100.obj`;
  - `checks_moved0.9999_max100.*` and `outcomes_moved0.9999_max100.*`;
  - `trajectories_moved0.9999_max100.csv` (200 draws by year) and `data_notifications.csv` (WHO's notifications by year, including other previously treated cases scaled to pulmonary);
  - the figures: `fig_parameters`, `fig_targets`, `fig_deaths_rule`, `fig_outcomes` and `fig_trajectories` (and its `_zoom`), each with the `_moved0.9999_max100` suffix.
- **The first runs:** the same files without the suffix.
- **Stage 0:** `stage0_check.out` (exp 48's best point reproduced on zebra, log-likelihood difference 2e-14), `stage0.log`, `smc_seed1_test.obj`.
- **Other:** `versions.json`, and `summary_prior_sample.obj`, the nominal prior's draws shared by both runs' figures.
