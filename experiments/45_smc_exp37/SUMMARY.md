# 45: Starsim's SMC on exp 37's calibration — summary

**Track:** v4, tbsim `1fa92cf`, starsim `784457c8` (4.0.0rc7). Stage 0 ran on the laptop; stages 1 and 2 on zebra (150 workers), whose `versions` are stored in each run's `.obj`.

**Question.** Does Starsim's ODE reproduce exp 37's calibration across its whole prior? And on it, is likelihood-tempered SMC (sequential Monte Carlo, `ss.fitting.smc()`) at least as good as IMIS (incremental mixture importance sampling), the sampler of CONVENTIONS.md 8, in fit, speed and reproducibility, and would more compute settle its posterior?

**Answer.** Yes to both, with two changes to the setup. SMC with 1,000 draws and longer moves at each stage (`moved=0.999`, `max_moves=50`) meets all four of the user's criteria. Its two seeds agree on all 21 parameters, against 9 for IMIS, in about 242,000 proposed points per seed, against IMIS's 310,000 without finishing. SMC is adopted for the treatment calibration (user, 2026-12-10; CONVENTIONS.md 8).

## The engine across the prior (stage 0)

The model is exp 37's: its 21 parameters, priors, targets and likelihood, and exp 23's fixed 6-month treatment course. It runs on Starsim's ODE with single-year age groups by sex aged by cohort, 2-month steps and one RK4 (fourth-order Runge–Kutta) substep, from each draw's own 100-year frozen start (CONVENTIONS.md 8). `fastode_age`, the standalone engine with exact aging that exp 37 calibrated on, is the reference.

- **At 20 of exp 37's posterior draws,** Starsim matches `fastode_age` within 0.05% on every target and within 0.013 in log-likelihood. `fastode_age` at these pins reproduces exp 37's saved values exactly.
- **tbsim refuses `beta` above 50.** `tbsim.TB` declares `beta` with bounds [0, 50], and Starsim won't build a sim outside a parameter's bounds. Exp 37's prior runs to 100, so 23% of prior draws failed. Our model now passes `beta` with bounds [0, 200]; drafted upstream as [proposal 08](../../proposals/08_beta_bounds/proposal.md).
- **One RK4 substep fails when the force of infection is high.** In prior draws where 10–35% of people have TB, the force of infection on susceptibles × the step exceeds 1, and one substep gives prevalence as low as 4% of the right value. Errors appear only above 1; below it the largest is 0.15%. The posterior draws stay below 0.025. At 500 prior draws (400 uniform, 100 at the corners of the prior):

| RK4 substeps per 2-month step | Largest prevalence error | Largest log-likelihood gap | Seconds per draw (pool of 4) |
|---|---|---|---|
| 1 | 96% | 8,937 | 0.33 |
| 2 | 30% | 3,685 | 0.39 |
| 4 | 2.9% | 2.7 | 0.55 |

  The 2.9% left at four substeps is in dying epidemics (prevalence 1–50 per 100,000) that fit very badly. **Adopted:** rerun a draw with four substeps if its force of infection × step exceeded 0.5 (CONVENTIONS.md 8). At the worst draws this brings Starsim within 1e-6 of `fastode_age`.
- **Run time:** 0.31 s per whole draw on one core (0.17 s frozen start, 0.14 s run), against 1.24 s for `fastode_age`.
- **About 45% of prior draws have no endemic equilibrium** in either engine and get zero likelihood, as in exp 37.

## SMC against IMIS

Exp 37's IMIS posterior (two seeds, on `fastode_age`) is the reference, since the engines agree far more closely than the likelihood's resolution. Both samplers are judged on the user's four criteria (README). Agreement is exp 37's test: a parameter agrees if each seed's median lies inside the other seed's central 50%.

| | SMC, `moved=0.95` (stage 1) | SMC, `moved=0.999` (stage 2b) | IMIS (exp 37) |
|---|---|---|---|
| Points proposed per seed | 112,000–113,000 | 242,000–243,000 | about 310,000, stopped at the 300-iteration limit |
| Model runs per seed (proposals inside the prior) | 47,600–48,500 | 98,000–102,000 | about 310,000 |
| Wall time, 150 workers | 11 min | 24–27 min | |
| Parameters agreeing between seeds (of 21) | 11 | **21** | 9 |
| Gap between seeds' medians, median and largest | 0.47 and 1.0 SD | 0.14 and 0.71 SD | largest 1.6 SD |
| Log evidence, seeds 1 and 2 | −15.85, −14.18 | −14.33, −14.21 | |
| Mean log-likelihood over all targets, seeds 1 and 2 | −2.83, −1.48 | −1.89, −1.42 | −2.80, −2.12 |
| Weight more than 20 below the best log-likelihood | 0.1% (one draw), 0 | 0, 0 | 1.2%, 0.7% (about 7–9 effective draws) |

SD: posterior standard deviation. Log-likelihoods for fit leave out draws more than 20 below the best found by any posterior and reweight the rest, the same rule for both samplers (README); as run, the numbers barely change.

**Fit (criterion 1).** Every posterior predictive median lies inside its target's 95% data interval, in every SMC run, as in exp 37. Per target, SMC's mean log-likelihood is within the allowance (the lower IMIS seed, less the gap between IMIS's seeds) except in two cases, both trivially small: incidence 2024 ÷ 2015 in stage 1's seed 2, short by 0.05, and ProgressionRatio in stage 2b's seed 1, short by 0.005. The allowance is tiny on both targets because IMIS's seeds happen to agree closely there. Treated as passes (user, 2026-12-10, for the first; the second is ten times smaller).

**More draws didn't settle it; longer moves did (criterion 4).** With the default moves (each stage stops once a draw has moved with probability 0.95, about 12 steps at 23% acceptance), runs with 2,000 and 4,000 draws were no more reproducible: each 1,000- and 2,000-draw run's quantiles differed from the 4,000-draw run's by 0.55–0.72 SD on average, and the two 2,000-draw seeds agreed on 17 parameters but differed by 1.7 SD on `non_rec`. Requiring each draw to move with probability 0.999 (about 27–29 steps per stage, cap raised to 50) made two 1,000-draw seeds agree on every parameter, for about the cost of doubling the draws. The run-to-run variation came from how far the moves spread the draws at each stage, not from their number. The 4,000-draw run used the default moves, so it isn't a converged reference: its `trans_asymp` median is 0.87, against 0.71–0.73 in both stage 2b seeds.

| Run | Points proposed | Wall time | Log evidence | Distance from the 4,000-draw run, mean / largest over parameters |
|---|---|---|---|---|
| 1,000 draws, seeds 1 and 2 | 112,000, 113,000 | 11 min | −15.85, −14.18 | 0.63 / 1.13, 0.69 / 1.86 SD |
| 2,000 draws, seeds 1 and 2 | 224,000, 222,000 | 22 min | −14.77, −13.98 | 0.55 / 1.59, 0.72 / 1.50 SD |
| 4,000 draws, seed 1 | 448,000 | 47 min | −14.62 | (reference) |
| 1,000 draws, `moved=0.999`, seeds 1 and 2 | 242,000, 243,000 | 24, 27 min | −14.33, −14.21 | 0.61 / 1.47, 0.47 / 1.48 SD |

Distance: the largest difference over the 2.5, 25, 50, 75 and 97.5% quantiles, in the 4,000-draw run's posterior SDs. No stage of any run hit its cap on moves.

**SMC's posterior is wider than each IMIS seed's** on the weakly identified parameters: `k_latent` 1.3–11.6 per year against 2.9–9.5 and 1.9–7.2, φ 0.003–0.097 against 0.03–0.095. Each IMIS seed covered part of it, as exp 39 found along the `k_latent`–`inf_asy` ridge. SMC also puts more weight near some prior bounds: 10–12% within 2% of a bound for `tx_covg_2010_frac` and `efficacy_frac`, 8% for `pi` and `efficacy_1995`, against at most 6% for IMIS. Predictions agree with IMIS's (the medians in `stage1_moved0.999_summary.out`).

## Memory

The first launch of stage 1 filled zebra's 314 GB within a minute. Any Starsim sim with a rate given as `ss.by` over `ss.timeseries` values, as WPP's death and fertility rates are, is never freed, so each draw left about 150 MB in its worker, and the workers were replaced only every 200 draws. It is reproduced with Starsim alone, still present at Starsim's latest `v4` (`84ee4092`) and branch `v4-dec10`, and drafted upstream as [proposal 09](../../proposals/09_sim_retention/proposal.md). Every run since replaces each worker after one draw and stops the job if free memory falls below 30% (`memory_guard()`; CLAUDE.md, Environment), at about 30% extra time per draw.

## Limits

- One calibration, with 21 parameters and 10 targets. The treatment calibration adds v13's course and its targets.
- No properly mixed large reference run: a 2,000-draw run with `moved=0.999` would give one (about 50 minutes on zebra).
- Wall times include forking a fresh worker for every draw.

## Files

- `run.py`: every stage (`check`, `posterior`, `prior`, `substeps`, `times`, `stage1`, `summary1`, `summary2`, `summary2b`).
- Stage 0: `stage0_check.out`, `stage0_posterior.{out,csv,obj}`, `stage0_prior.{out,csv}` with the runs in `prior_parts/`, `stage0_substeps.{out,csv,obj}`, `stage0_times.{out,csv}`, `versions.json` (laptop).
- SMC runs: `stage1_seed{1,2}.obj`, `stage1_seed{1,2}_n2000.obj`, `stage1_seed1_n4000.obj`, `stage1_seed{1,2}_moved0.999.obj` (each with every point evaluated, its kept targets and the run's versions); logs `stage1_runs.out`, `stage2_runs.out`, `stage2b_runs.out`.
- Summaries: `stage1_summary.out` and `stage1_fit.csv` (default moves), `stage1_moved0.999_summary.out` and `stage1_moved0.999_fit.csv` (adopted settings), `stage2_summary.out` (every SMC run by size and moves).
