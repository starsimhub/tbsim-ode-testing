# 52: the calibration code moved into `tbode4` — findings

**The moved code reproduces [exp 51](../51_previously_treated_pre1995/SUMMARY.md) to the last bit.** Over exp 51's four arms, `tbode4.calib` gives the same parameters, the same targets, the same draws and the same SMC run as exp 51's own code, with every difference exactly zero. The design and what moved are in [README.md](README.md); the output is [checks.out](checks.out), with the per-draw comparisons in `checks.obj`.

## What the checks found

| Check | What was compared | Largest difference |
|---|---|---|
| 1. Data files | The four files the package carries, against those exps 35, 46 and 49 read | Byte-identical |
| 2. Parameters | 5,000 random points of the unit cube per arm, through exp 51's `Space` and `calib.Space`: parameter names, order and values | 0 (arms 0–3) |
| 3. Targets | The 17 targets, their intervals and centres; the log-likelihood at 5,000 points saved by exp 51's arm 3 | 0 |
| 4. Draws | 200 points of arm 3 and 60 of each other arm, taken from exp 51's SMC runs and spread over their statuses: log-likelihood, targets, outputs, status, reasons, deaths-rule margins, μ_f, reruns and the force of infection | 0 (every arm) |
| 5a. `smc_staged` | Its source outside the docstring, against exp 49's | Identical |
| 5b. Two SMC runs | Arm 3, through exp 51's `run_smc()` and `calib.run_smc()`: one at the production moves (one stage within the cap) and one at faster moves (several stages), comparing the population, its log-likelihoods, the stages, the points run, the log evidence and every point kept | 0 |

Check 4 covered 380 points — 304 'ok', 38 'rejected' (the deaths rule or μ_f below zero) and 38 with no endemic equilibrium — each run through both versions, 760 draws in all. Statuses and reasons matched in every one. Check 5b's faster-moves run reached four stages, with all 1,200 points kept identical, so the checkpoint written after each stage and the points collected from them are covered as well as the single-stage path.

## The laptop against Coiled

Check 4 also compares both versions with the values exp 51 saved, which were computed on Coiled. That difference is the platform's, not the code's: **at most 3e-13 in log-likelihood and 1e-14 relative in the targets and outputs,** about one unit in the last place. Exp 51's posterior is therefore reproducible on the laptop, and a draw's result does not depend on where it is run to any degree that matters.

## What this leaves

- **`v4/tests/test_calib.py`** is the standing check, run with the rest of the suite (59 tests pass at the current pins): the parameter space and its inverse, the targets and the likelihood, a whole draw at each of four stored reference points, and `smc_staged` against Starsim's `ss.fitting.smc` — unbroken, stopped after one and after three stages and resumed, and capped by `max_runs`. If a pin bump moves the model, rebuild the reference with `make_calib_reference.py` and say in that experiment what moved.
- **Exps 46–51 are untouched** and still rerun as they did; they do not import `tbode4.calib`, and it does not import them.
- **Still in the experiment folders:** exps 49–51's summary tables, figures, prior-coverage checks and Coiled launchers. They repeat each other closely, and the figures of the targets, the parameters and the recorded treatment outcomes are needed by every calibration (CLAUDE.md, Conventions), so they are a candidate for a later move. Moving them was left out here to keep this experiment's "nothing changed" result clean.

## One addition beyond the move

`calib.set_targets()` replaces the targets every draw and SMC point is scored against, and sets the keys each point keeps. Without it an experiment that changes a target would have to copy `score()`, which is how the chain this experiment removes grew in the first place. With the targets unchanged it is a no-op, and the checks above were run with it in place.
