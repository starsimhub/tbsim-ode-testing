# 52: the calibration code moved into `tbode4`

**Status:** done (2026-12-18); findings in [SUMMARY.md](SUMMARY.md).
**Track:** v4 (`v4/.venv`; tbsim `origin/v4` @ `1fa92cf`, starsim `origin/v4` @ `784457c8`, 4.0.0rc7).
**Run on:** the laptop.

## Why this experiment

The treatment calibration was built experiment by experiment, and each experiment imported the last by file path. [Exp 51](../51_previously_treated_pre1995/README.md)'s `run.py` loads exp 50's, which loads exp 49's, which loads exp 48's, which loads exp 47's and exp 46's; exp 46 in turn loads exp 37's `agents.py`, whose `calib.py` loads exp 36's, exp 32's and exp 24's, each changing the one below it in place. The model, the priors and the targets that the adopted model uses are spread over eight folders, and a new experiment inherits all of it whether it needs it or not.

The user asked (2026-12-18) for a main version of this code, out of the experiments, as the first step of the next experiment's build (README Plan, item 1). This experiment makes that move and nothing else: no change to the model, the priors, the targets or the sampler is intended, and the checks below are there to show that none happened.

## Question

Does the moved code reproduce [exp 51](../51_previously_treated_pre1995/SUMMARY.md) exactly — the same parameters, the same targets, the same draws and the same SMC run?

## Design

### What moved

A new subpackage, `v4/tbode4/calib/`, holding the adopted model (exp 51's arm 3) and the three comparison arms beside it:

| Module | What it holds | Where it came from |
|---|---|---|
| `pars.py` | The priors (17 natural history and coverage, 12 treatment, one per arm), the map from the unit cube to a parameter dict (`Space`), and on to the model's parameters (`to_pars`) | Exp 24's priors and `to_pars`, with exp 36's and exp 37's changes applied once instead of patched in; exp 46's treatment priors; exp 48's `Space`; exp 50's and exp 51's widened priors and arm parameters |
| `targets.py` | The 17 targets, their intervals and the likelihood (`loglik`, `interval`, `centre`, `adjust`) | Exp 24's targets with exps 36, 37, 46, 50 and 51's values; exp 46's likelihood; exp 51's `adjust` |
| `model.py` | One whole draw (`draw`), its pieces (the untreated equilibrium, the frozen start, the solves of h and mu_f, the main run), the per-step series, every target (`run_targets`), the yearly series and WHO's data, and the worker pool | Exp 32's equilibrium and progression targets; exp 46's model, series and pool; exp 49's `yearly_series`, `who_outcomes` and `notification_data` |
| `smc.py` | One SMC point (`score`), Starsim's SMC checkpointed after each stage (`smc_staged`), and one whole run with its checkpoints and store (`run_smc`) | Exp 49's `score` and `smc_staged`; exp 50's and exp 51's `run_smc` |
| `data/` | WHO's died and lost shares by year, WHO's recorded outcomes, WHO's notifications, and the cached population by age | Exps 35, 46 and 49 |

Three things that were spread over the chain are now in one place: the natural-history priors (exp 24's list, with exp 36's over-detection prior and exp 37's coverage prior), the target values (exp 24's means, with exps 36, 37 and 46's recomputed ones) and the five layers of `Space`.

### What did not move

- **Each experiment's own reporting:** exps 49-51's summary tables and figures, their prior-coverage checks and their Coiled launchers stay in their folders. They repeat each other, so they are a candidate for a later move; the figures of the recorded outcomes and of the targets will be needed by every calibration (CLAUDE.md, Conventions).
- **Exps 46-51 themselves:** untouched, so they still rerun as they did. They do not import `tbode4.calib`, and `tbode4.calib` does not import them.

`tbode4.calib` is not imported by `import tbode4` (it pulls in pandas and SciPy's statistics): use `from tbode4 import calib`.

### How an experiment extends it

An experiment holds only its own changes, and makes them before its worker pool is forked, so the workers inherit them:

- **New parameters or priors:** subclass `calib.Space`, adding the names and mapping the extra coordinates in `from_unit`. This is what exp 51 did on top of exp 48, but with one layer below it instead of five.
- **New or changed targets:** copy `calib.targets`, change it, and pass it to `calib.set_targets()`, which also sets the keys each point keeps. Every draw and SMC point then scores against it.
- **A changed model:** change `tbode4.calib` itself, behind an option that defaults to the adopted model, as `tbode4`'s other modules do, and extend `v4/tests/test_calib.py`.

### Checks

[checks.py](checks.py), written to [checks.out](checks.out), with the per-draw comparisons in `checks.obj`:

1. **Data files:** the four files the package carries are byte-identical to the ones exps 35, 46 and 49 read.
2. **Parameters:** for each of exp 51's four arms, 5,000 random points of the unit cube through exp 51's `Space` and through `calib.Space`: the same parameter names in the same order, and the same parameter dicts.
3. **Targets:** the same 17 targets, the same intervals and centres, and the same log-likelihood at 5,000 points saved by exp 51's arm 3.
4. **Draws:** 200 points of exp 51's arm 3 and 60 of each other arm, taken from their SMC runs and spread over their statuses ('ok', 'rejected', 'no equilibrium'), through exp 51's `score()` and `calib.score()` in the same process. Compared: the log-likelihood, the targets and outputs, the status and its reasons, the deaths-rule margins, mu_f, the reruns at four substeps and the force of infection. Both are also compared with the values exp 51 saved, which were computed on Coiled; that difference is the platform's, not the code's.
5. **SMC:** `calib.smc_staged` is exp 49's function unchanged (its source outside the docstring), and two short SMC runs of arm 3 through exp 51's `run_smc()` and through `calib.run_smc()` give the same population, log-likelihoods, stages, log evidence and kept points. One at the production moves (60 samples, at most 2,000 runs, `moved=0.9999`), which a cap on the points run ends inside its first stage; one at faster moves (at most 1,200 runs, `moved=0.9`, `max_moves=5`), which runs several stages, so that the checkpoint written after each stage and the points collected from them are exercised too.

[v4/tests/test_calib.py](../../v4/tests/test_calib.py) is the standing test, to rerun after each pin bump: the parameter space and its inverse, the targets and the likelihood, a whole draw at each of four stored reference points (`v4/tests/data/calib_reference.npz`, built by `make_calib_reference.py`), and `smc_staged` against Starsim's `ss.fitting.smc`, unbroken and resumed.

## What is reported

Whether each check passes, with the largest difference it found, and the size of the laptop-against-Coiled difference for information. [SUMMARY.md](SUMMARY.md).

## Next

The other items of README Plan 1 ("Next, to decide") go in exp 53 (user, 2026-12-18).
