# 39: IMIS with fixes against likelihood-tempered SMC, as a sampler for Starsim

**Status:** run, except IMIS with fixes on the TB calibration, which was stopped early (findings in [SUMMARY.md](SUMMARY.md)).
**Track:** v4, but not in `v4/.venv`, which isn't set up on this machine: the base environment with `PYTHONPATH=v4` (tbsim `origin/v4` @ `73cf821d`; starsim `v4-dec04` @ `3d0b79f2` for the `starsim` arm, `versions_starsim.json`). The TB target (exp 24's `fastode`, a standalone copy of the ODE) doesn't run Starsim or tbsim, and only the `starsim` arm's sampler is Starsim's.
**Run on:** Cliff's workstation, 8 workers.

## Why this experiment

Exps [24](../24_treatment_calibration/SUMMARY.md) and [32](../32_demography_calibration/SUMMARY.md) calibrated the ODE with a hand-rolled IMIS (incremental mixture importance sampling; Raftery & Bao 2010). Their two seeds agreed on predictions but not on parameters: 8 of 21 parameters agreed in exp 24 and 5 in exp 32, because each seed weighted a different stretch of the ridge between `k_latent` and `inf_asy`, and neither reached its stopping rule.

Users of Starsim look for IMIS, don't find it, and write their own. This experiment asks what Starsim's `sim.fit()` should offer instead: IMIS with fixes for its known weaknesses, or a likelihood-tempered sequential Monte Carlo (SMC) sampler, which targets the same posterior from batches of runs.

## Question

On a posterior that is known exactly, and on exp 24's calibration, how do classic IMIS, IMIS with fixes, and SMC compare in accuracy, in robustness to noise in the likelihood, and in agreement between seeds?

## Samplers (`samplers.py`)

- **Classic IMIS** (`imis_classic`): exp 32's algorithm, on the unit cube.
- **IMIS with fixes** (`imis`):
  - on the logit scale, so that Gaussian components near a bound don't put mass outside it;
  - an optional optimization stage (IMIS-opt; `optimize=3`): three modes found by L-BFGS-B, each with a Gaussian from a numerical Hessian, before the IMIS steps;
  - with noise, a point becomes a new center only after it is rerun with fresh seeds, so a lucky estimate doesn't;
  - a fresh final importance sample (20,000 draws) from the final mixture, so the weights don't reuse lucky estimates;
  - the PSIS k-hat diagnostic of the weights (Vehtari et al., [arXiv 1507.02646](https://arxiv.org/abs/1507.02646)): above 0.7, the weights are unreliable.
  - `imis_plain` is the same without the optimization stage.
- **SMC** (`smc`, the prototype): likelihood tempering (Del Moral, Doucet & Jasra 2006). A population of 1,000 starts from the prior. At each stage the likelihood is raised to a power β, chosen by bisection so that the effective sample size stays at half the population, until β = 1. Each stage resamples (systematic) and moves every particle by random-walk Metropolis, with the population's covariance and a scale tuned toward 23% acceptance. With noise, each particle keeps its own estimate and each proposal gets fresh seeds (pseudo-marginal), so the posterior is exact in the limit.
- **Starsim's SMC** (`starsim`): the same algorithm as shipped in Starsim, `ss.fitting.smc()` (what `sim.fit(method='smc')` runs), with the same prior on the same scale: a check that the shipped code gives the prototype's posterior.

## Targets

- **Synthetic** (`synthetic.py`): 21 parameters on the unit cube, with an exact reference sampler (`reference()`):
  - a banana (dimensions 0–1), Gaussians (2–9, of which 5 and 6 sit near a bound), a ridge (10–11), flat (12–19), and a region of zero likelihood (dimension 20 below 0.3);
  - deterministic, or with noise: the likelihood times a lognormal with a mean of 1 and an SD of 1 or 2 on the log scale, optionally the mean of 4 runs per point;
  - budgets of 100,000 and 400,000 runs, 2 seeds each.
- **TB** (`tb.py`): exp 24's calibration, `tbode4.fastode` with treatment, 21 parameters, 10 targets, about 0.1 s per draw, deterministic. Budget 150,000 runs, 2 seeds, 8 workers (the `starsim` arm: both seeds at once, 5 workers each).

## Measures

- **Synthetic:** for each parameter, the worst error over the 2.5%, 25%, 50%, 75% and 97.5% quantiles, in units of the reference SD; then the mean and the maximum over the 21 parameters.
- **TB:** whether the seeds agree, by exp 32's rule (each seed's median lies within the other's central 50% interval); the best log-likelihood; and the correlation of `k_latent` with log `inf_asy`.

## Running

From the repo root:

```
python experiments/39_imis_smc/run.py synthetic                   # every sampler on the synthetic target
python experiments/39_imis_smc/run.py synthetic starsim           # only Starsim's SMC, to synthetic_starsim.csv
PYTHONPATH=v4 python experiments/39_imis_smc/run.py tb smc 1      # the TB calibration, one sampler (classic, imis, smc, starsim) and seed
PYTHONPATH=v4 python experiments/39_imis_smc/run.py summary       # tables from the saved TB runs
```

`EXP39_NCPUS` sets the TB workers (8 by default), and `EXP39_BUDGET` the runs per TB fit (150,000 by default). Outputs: `synthetic.csv` and `synthetic.log`; `tb_<sampler>_seed<n>.obj` (draws, weights and log-likelihoods) and `.log`; `tb_runs.csv`, `tb_parameters.csv` and `tb_agreement.csv` from `summary`.
