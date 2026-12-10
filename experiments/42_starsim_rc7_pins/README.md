# 42: Moving the v4 pins to Starsim 4.0.0rc7

**Status:** run; findings in [SUMMARY.md](SUMMARY.md).
**Track:** v4, moving from starsim `origin/v4` @ `0089ac0f` (4.0.0rc5) and tbsim `origin/v4` @ `a2ae583` to starsim `origin/v4` @ `784457c8` (4.0.0rc7) and tbsim `origin/v4` @ `1fa92cf`.
**Run on:** the laptop (stages 1, 2 and 4); zebra (stage 3's agents).

## Why this experiment

The next two steps need Starsim code that the pinned starsim lacks:

- **Starsim's own ODE as the calibration engine** ([exp 38](../38_starsim_cohort_aging/SUMMARY.md)'s follow-up) needs aging by cohort (`ss.Sim(aging='cohort')`): everyone moves up a single-year age group at once, as people do, rather than a share of each group moving up every step, which spreads ages.
- **Likelihood-tempered SMC as the sampler** ([exp 39](../39_imis_smc/SUMMARY.md)'s follow-up) needs `ss.fitting.smc()`.

Both are in starsim `origin/v4`, with 24 other commits (not counting merges) since the pin. They include changes to fitting, to parameters set on a built sim, to shrinking agent sims, and fixes to aging by cohort made after exp 38 ran. Cohort aging is opt-in there; aging at a rate stays the default, so CONVENTIONS.md 10's quarter-year reference ODE should be unchanged. tbsim `origin/v4` has two commits since its pin, to tests, a dev script and docs.

Moving the pins is a change in its own right. As at exp 33's bump, `v4/tests/` must pass, the same model must give the same numbers, and results must be indexed as before (CONVENTIONS.md 7). This experiment doesn't test aging by cohort or SMC on our model; those are the next two experiments.

## Question

1. Does tbsim `1fa92cf` build and pass `v4/tests/` with starsim `784457c8`?
2. Does v4's ODE give the same numbers at both pins, with flows and states indexed as before, for exp 35's treatment model and for v13's?
3. Do agents still match `fastode_age` with v13's course, as in exp 41's stage 2?
4. Does Starsim's SMC at the new pin reproduce exp 39's runs of it?

## Design

### Stage 1: the bump

- **A trial environment first:** this folder gets its own `pyproject.toml`, `uv.lock` and `.venv` with the new pins, as exp 33 did. `v4/` moves to the new pins only after stages 1–4 pass; until then, earlier experiments rerun unchanged in `v4/.venv`.
- **`v4/tests/`** run in the trial environment (`PYTHONPATH=v4`), with one numba thread (`v4/tests/conftest.py`): the anchor (v4's ODE reproduces `TB_ODE` and `TBODE`), `fastode`, the latent calculations, `TBTreat` against its reference run, the starting states, `fastode_age` against v4's ODE, `TBTreatV12`, and the start-table guard.
  - `tbode4` changes needed only to build or run (Starsim's API) are made in `tbode4`, kept working at both pins where possible, and listed in the SUMMARY.
- **If the pairing doesn't build:** stop, record what fails, and wait for a matching tbsim commit.

### Stage 2: the same ODE at both pins

Each run in both environments, every state and flow compared at every step (largest relative difference), and again with one run shifted by a step, so that a re-dating of flows would show (as exp 33):

- **Exp 35's model:** exp 33's comparison run (exp 30's v4 ODE: TB, `TBTreat` from 1995, WPP demography, quarter-year groups aged at a rate, monthly steps, 1950–2041).
- **v13's model:** `TBTreatV12` with the stratification by previous treatment, at exp 41's stage 2 set 1 (arm A), otherwise as above.

Pass: agreement to about 1e-12. Anything larger is traced to a commit and its effect on the targets reported.

### Stage 3: agents against `fastode_age` with v13's course

Exp 41's stage 2 at the new pins, for set 1, arm A: 80 reps (20, then 60 more to resolve a 1.5-SE shortfall in prevalence) of 100,000 weekly agents (`TBTreatV12`) against `fastode_age` at weekly steps, by window (1995–2010, 2010–2025, 2025–2041), with the same outputs and pitfall checks. Pass: ratios as close to 1 as exp 41's (pooled prevalence 0.999, per-case rates within about 1–2% by window, no pattern). Agents' draws needn't repeat exp 41's run for run, so the comparison is of ratios, not of runs.

### Stage 4: Starsim's SMC

Exp 39's `starsim` arm on its synthetic target (21 parameters with a known posterior; deterministic; 400,000-run budget, seeds 1 and 2) at the new pin. `ss.fitting.smc()` hasn't changed since exp 39 ran it (starsim `3d0b79f2`), so the draws should repeat: pass if the runs used and the errors against the reference posterior equal `../39_imis_smc/synthetic_starsim.csv`'s.

### After it passes

Move `v4/pyproject.toml` and `v4/uv.lock` to the new pins, remake the `TBTreat` reference, rerun `v4/tests/` there, update CLAUDE.md, CONVENTIONS.md 7 and the README, and sync zebra's environment.

## Files

- `pyproject.toml`, `uv.lock`: the trial environment.
- [run.py](run.py): the stages (`tests`, `pins_ode`, `pins_compare`, `smc`); stage 3 reuses exp 41's `agents.py` (options `EXP41_OUTDIR`, `EXP41_SETS`, `EXP41_ARMS`, `EXP41_REP0`, `EXP41_REPS`).
- Outputs: `tests_starsim_4.0.0rc7.log`; `pins_ode_starsim_*.obj`, `pins_compare.log` and `pins_compare_*.csv`; `agents_summary.out`, `agents_by_set.csv` and `agents_checks.csv` (agent runs on zebra, `experiments/42_starsim_rc7_pins/agents/`); `smc.log`, `smc.csv`; `versions.json`.
