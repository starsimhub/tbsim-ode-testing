# 39: Summary

*Written by Cliff Kerr, except "Settings, if SMC is adopted", added in this repo (December 2026) from text he had put in CONVENTIONS.md 8.*

**SMC was the most accurate sampler, and the only one that stayed accurate with noise in the likelihood. On exp 24's calibration, its two seeds agree on all 21 parameters, against 8 of 21 for exp 24's IMIS.** Starsim now has it as `sim.fit(method='smc')`. IMIS is not a method there: its docs point users who look for IMIS to SMC.

The samplers and targets are described in the [README](README.md).

## Synthetic: a posterior known exactly

Error of each sampler: the mean over the 21 parameters of the worst quantile error, in reference SDs (lower is better; under about 0.2 is close), with the largest over the parameters in brackets. Mean of 2 seeds; budget 400,000 runs. The runs used are those of the deterministic target.

| Sampler | Deterministic | Noise SD 1 | Noise SD 2 | Runs used | k-hat (deterministic; noisy) |
|---|---|---|---|---|---|
| Classic IMIS | 1.58 (4.57) | 1.52 (4.61) | 1.59 (4.78) | 246,000 | 0.90; 0.83–0.93 |
| IMIS with fixes, no optimization | 1.13 (2.49) | 1.67 (2.89) | 1.75 (3.18) | 310,000 | 0.84; 1.85–1.90 |
| IMIS with fixes, with optimization | 0.27 (1.96) | not run | not run | 125,000 | 0.24 |
| SMC | **0.16 (0.43)** | **0.20 (0.65)** | **0.53 (0.91)** | 144,000 | (no weights) |

- **IMIS-opt looks converged but isn't:** its k-hat of 0.24 says the weights are reliable, yet it misses the banana's tail by about 2 SD. k-hat can only judge the mass the proposal reaches, not mass it never reaches.
- **IMIS with noise:** lucky estimates take nearly all the weight. The effective sample size of the final 20,000 draws is 2–5, with k-hat 1.6–2.0. Rechecking centers with fresh seeds and drawing a fresh final sample didn't prevent it.
- **SMC with noise** loses accuracy gradually (0.16, 0.20, 0.53) and still uses only 144,000–168,000 runs.
- **SMC at 100,000 runs didn't finish** (β < 1 when the budget ran out). Its draws are then of a flattened posterior, with mean errors of 1.1–1.2. This is why Starsim's `max_runs=` warns when it stops SMC early.
- **Starsim's SMC on this target** (the `starsim` arm, `synthetic_starsim.csv`) matches the prototype: 0.18, 0.20 and 0.53 at 400,000 runs. Its `max_runs=` counts points, not runs, so with 4 runs per point it used about 630,000 runs.
- **Averaging 4 runs per point** (noise SD 2) didn't pay: within 400,000 runs, SMC didn't finish (error 1.15), and IMIS's effective sample size stayed at 5.

## TB: exp 24's calibration

| | SMC, seed 1 | SMC, seed 2 | Exp 24's IMIS (2 seeds) |
|---|---|---|---|
| Runs | 109,000 | 109,000 | |
| Time on 8 workers | 60 min | 51 min | |
| Temperatures (stages to β = 1) | 9 | 9 | |
| Best log-likelihood | 3.12 | 3.26 | |
| Parameters agreeing between seeds | 21 of 21 | | 8 of 21 |
| Correlation of `k_latent` with log `inf_asy` | 0.93 | 0.91 | 0.76, 0.86 |
| `k_latent`, median (95% interval) | 6.3 (1.1–11.8) | 6.2 (1.6–11.4) | 8.3 (5.0–11.1), 4.4 (1.7–8.0) |

- **SMC samples the whole ridge** between `k_latent` and `inf_asy`. Each of exp 24's IMIS seeds weighted only a part of it, so their intervals disagreed; SMC's interval spans both.
- **Starsim's own SMC** (`ss.fitting.smc()` at starsim `3d0b79f2`; the `starsim` arm) gives the same draws as the prototype in both seeds, to within 2e-8, so every number above holds for it. It took 95 min per seed on 5 workers. The log of its evidence is −13.7 and −13.4.
- **IMIS with fixes wasn't run to the end:** it was stopped after 30,570 runs (its optimization stage and one IMIS step, with an effective sample size of 38), since it would have taken another 4–5 hours. So the TB comparison is between SMC and exp 24's IMIS.

## What went into Starsim

- **`sim.fit(method='smc')`**: the same algorithm, but the moves at each stage stop once a particle has moved with a probability of 0.95 (at most `max_moves=`, 20). It runs in parallel (`workers=`), gives the log of the evidence (`fit.diagnostics.log_evidence`), and warns rather than refusing when `max_runs=` stops it before β = 1. Added to the `ssv4` checkout, uncommitted as of 2026-12-04.
- **IMIS:** in the docs and docstrings only, pointing to SMC.
- **Agents:** on an agent SIR in Starsim (not TB) with one run per point, the log-likelihood varied between runs at the same values by an SD of 200–3,200. SMC then held its population at 5 lucky values. Starsim's SMC now reruns its best draw and warns if this SD is above 2. For agents, its suggested posterior stays ABC-SMC.

## Settings, if SMC is adopted

Starsim's `ss.fitting.smc()` with 1,000 samples (`samples=`), the default moves (`max_moves=20`) and no `max_runs=`, so that it runs until β = 1. On exp 24's calibration this took about 110,000 runs, about an hour on 8 workers at 0.1 s per draw. Two seeds, compared on parameters as well as predictions. Its draws are equally weighted, so IMIS's check on weight carried by badly fitting points (exp 32) isn't needed.

## Caveats

- The runs didn't use the pinned `v4/.venv`, but neither the samplers nor the targets run Starsim or tbsim.
