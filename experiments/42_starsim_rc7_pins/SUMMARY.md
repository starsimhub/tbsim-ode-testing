# 42: Moving the v4 pins to Starsim 4.0.0rc7: summary

**Track:** v4, trial environment in this folder: starsim `origin/v4` @ `784457c8` (4.0.0rc7) and tbsim `origin/v4` @ `1fa92cf`, against `v4/`'s pins (starsim `0089ac0f`, 4.0.0rc5; tbsim `a2ae583`). The trial environment resolves the newest numpy and scipy, not `v4/.venv`'s. Stages 1, 2 and 4 ran on the laptop, stage 3 on zebra (trial environment built there from the same `uv.lock`), 2026-12-08 to 2026-12-09. `versions.json` holds the trial environment's versions; `pins_ode_*.obj` hold each pin's.

**Question:** does tbsim `1fa92cf` work with starsim `784457c8`, giving the same model, so that `v4/` can move to the pins that have aging by cohort and Starsim's SMC?

**Result:** yes. One reference test fails, because Starsim now reads time-varying branch probabilities at mid-step; v13's treatment model isn't affected. No `tbode4` changes were needed.

## Stage 1: the bump

- **Building:** tbsim `1fa92cf` with starsim `784457c8` builds and runs, with no changes to `tbode4`.
- **`v4/tests/`:** 38 of 39 pass (`tests_starsim_4.0.0rc7.log`). Larger models now warn that they exceed `ss.options.max_compartments` (10,000); the warning is harmless.
- **The failure: `test_treat.py::test_defaults_reproduce_reference`.** It checks that exp 35's treatment model (`TBTreat`) gives, step for step and to 1e-12, the numbers it gave at the old pins. At the new pins its states differ by up to 4.8e-6 (as a share of the population), from 1995 on. The cause is a change in Starsim, not in our code:
  - **A branch probability** is the chance of each outcome at a fork. In `TBTreat`, a person finishing treatment succeeds with probability `tx_success` or fails, and `tx_success` rises linearly from 1995 to 2024, so it differs a little from month to month.
  - **When the ODE reads it.** The ODE needs one value of `tx_success` per step. At rc5 it took the value at the start of the step; at rc7 it takes it at mid-step, half a step later, as it already did for rates (exp 27). The change came with compiling time-varying branch probabilities into Starsim's kernels, which exp 38 tested and which also makes this model 2.6× faster (2.9 s against 7.7 s).
  - **The evidence.** Half a month of `tx_success`'s rise is +2.46e-4 of its value, and −2.03e-4 of the failure share. The two runs differ by +2.45e-4 in success and −2.04e-4 in failure, from the first step of treatment in 1995, and the rest of the model follows (stage 2).
  - **Why it needs no fix in our model:** v13's model (`TBTreatV12`), the one to be calibrated, has no time-varying branch probabilities (its cure-track share is fixed within a run), and gives the same numbers at both pins (stage 2). Reading probabilities and rates at the same point in the step is the more consistent choice. The effect on `TBTreat` is under 0.05% in any output.
  - **What to do:** regenerate the reference (`v4/tests/data/tbtreat_reference.npz`, `make_tbtreat_reference.py`) when `v4/` moves to the new pins, so that the test guards our code again from there.

## Stage 2: the same ODE at both pins

Each model run in both environments at monthly steps, 1950–2041, with quarter-year age groups aged at a rate and every step's results kept (`pins_compare.log`, `pins_compare_exp35.csv`, `pins_compare_v13.csv`):

| Model | Largest relative difference, any series and step | With the second run shifted by one step |
|---|---|---|
| v13's (`TBTreatV12` with previous treatment, exp 41's set 1, arm A; 74 series) | 0 (identical) | 2e-3 to 7.8 (780%) |
| Exp 35's (`TBTreat`, exp 33's comparison run; 17 series) | 4.7e-4 (treatment failures); 2.4e-4 prevalence and notifications; 1.3e-6 population | 1.9e-3 to 3.8 |

- **v13's model is unchanged,** step for step and series for series.
- **Exp 35's model moves as stage 1 explains,** from 1995 only.
- **Flows are dated as before:** a one-step shift would show as differences of up to 780% (CONVENTIONS.md 7).

## Stage 3: agents against `fastode_age` with v13's course

Exp 41's stage 2 at the new pins (exp 41's `agents.py`, with `EXP41_OUTDIR`, `EXP41_SETS`, `EXP41_ARMS`, `EXP41_REP0` and `EXP41_REPS` for this subset; outputs in `agents/` on zebra, summaries here): set 1, arm A (v13's course as specified), weekly agents (`TBTreatV12`), 100,000 at the start, 80 reps (seeds 20000–20079), against `fastode_age` at weekly steps (exp 41's saved runs, unchanged). Agents ÷ `fastode_age`, mean ± SE over the 80 reps, 1.00 = match (`agents_summary.out`):

| Output | 1995–2010 | 2010–2025 | 2025–2041 |
|---|---|---|---|
| Prevalence | 0.996 ± 0.004 | 0.999 ± 0.004 | 0.999 ± 0.005 |
| Prevalence, 15+ | 0.995 ± 0.004 | 0.999 ± 0.004 | 1.000 ± 0.005 |
| Notifications per prevalent case | 1.001 ± 0.003 | 1.002 ± 0.002 | 0.997 ± 0.002 |
| TB deaths per prevalent case | 0.998 ± 0.002 | 0.997 ± 0.003 | 1.000 ± 0.004 |
| Incidence per prevalent case | 1.001 ± 0.001 | 1.001 ± 0.001 | 1.000 ± 0.001 |
| Relapses per prevalent case | 1.015 ± 0.011 | 1.008 ± 0.009 | 1.000 ± 0.011 |
| Recorded failures per prevalent case | 0.953 ± 0.045 | 0.983 ± 0.037 | 0.954 ± 0.037 |
| η | 1.015 ± 0.021 | 1.008 ± 0.016 | 1.003 ± 0.016 |
| Previously treated share of notifications | 0.999 ± 0.015 | 1.007 ± 0.008 | 1.002 ± 0.010 |
| Previously treated share of prevalent TB | 1.020 ± 0.011 | 0.999 ± 0.008 | 1.006 ± 0.008 |

- **Agents match as in exp 41:** prevalence within 0.4%, every rate per case within noise. Recorded failures are the rarest outcome and the noisiest, as in exp 41 (0.98 there).
- **The first 20 reps** put prevalence 1.2–1.8% low after 1995 (0.982–0.988 ± about 0.008), against 1.000 in exp 41 at the same set and seeds; 60 more reps brought it to 0.996–0.999. The same seeds give different runs at the two pins, so the comparison is of ratios, not of runs.
- **Pitfall checks** (`agents_checks.csv`) as in exp 41: the counts that aren't 0 are the moves within a step the model allows (56 starts while on treatment, 12 TB deaths on the cure track, 34 of 9,326 leaving treatment to another state).
- **Cost:** 342 s per agent run (median) on zebra.

## Stage 4: Starsim's SMC

`ss.fitting.smc()` on exp 39's synthetic target (21 parameters with a known posterior, deterministic, 400,000-run budget) reproduces exp 39's runs exactly (`smc.log`, `smc.csv`):

| Seed | Runs used (exp 39) | Mean error, reference SDs (exp 39) | Largest error (exp 39) |
|---|---|---|---|
| 1 | 143,000 (143,000) | 0.139283 (0.139283) | 0.401539 (0.401539) |
| 2 | 145,000 (145,000) | 0.180725 (0.180725) | 0.457940 (0.457940) |

## What this means

- **`v4/` is at these pins.** The `TBTreat` reference was remade there (`make_tbtreat_reference.py`), and `v4/tests/` pass in `v4/.venv` (39 of 39). CLAUDE.md, CONVENTIONS.md 7 (branch probabilities read at mid-step) and the README record the move; zebra's `v4/.venv` is synced and compiled.
- **Exps 38 and 39's follow-ups can run at the pins:** Starsim's ODE with aging by cohort as the calibration engine, and SMC on exp 37's calibration.
