# 47: can v14's model meet every target at once? A point fit, with and without split returns after unnotified treatment

**Status:** approved 2026-12-14 (with the split as proposed, and `cmaes` for this check only: the calibration itself stays SMC); run 2026-12-14, findings in [SUMMARY.md](SUMMARY.md).
**Track:** v4 (`v4/.venv`; tbsim `origin/v4` @ `1fa92cf`, starsim `origin/v4` @ `784457c8`, 4.0.0rc7).
**Run on:** the laptop, at most 4 draws at once, workers replaced after every draw, with exp 46's memory guard.

## Why this experiment

[Exp 46](../46_treatment_v14/SUMMARY.md) built v14's treatment model in the calibration engine and ran a prior coverage check. That's Starsim's ODE with single-year age groups aged by cohort, at 2-month steps; here it's called the cohort ODE. Every target was covered on its own, but a few were rarely met together:

- **The tension:** unnotified private treatment adds exits from symptomatic TB without notifications, so it shortens prevalent duration and leaves notifications per case low.
  - **Prev_to_inc** (prevalence ÷ incidence) is pushed down; the data sit at the prior's 92nd percentile.
  - **Prev_to_Notif** (prevalence ÷ notifications) is pushed up.
- **How rarely they're met together:** of 1,406 usable prior draws, 14 met prevalence and Prev_to_Notif together. Five also met Notif_Ratio, and one Prev_to_inc as well. At exp 37's fitted natural history, prevalence was 0.44 of the data.

Before a full SMC calibration (several hours on zebra), this experiment asks a cheaper question: does any point in the prior meet all 15 targets? It's a point fit: an optimiser on the log-likelihood from good starting points, not a posterior.

**A second arm tests a structural change** that may ease the tension: splitting the returns after unnotified treatment.

- **In v14 (decision 13),** a share r_u of unnotified courses returns to TB through `relapsing_unnotified`, a state that isn't prevalent, for a median of 2.5–7.5 months (the relapse half-life). That includes the people whose unsupported treatment fails or is abandoned. In reality they probably stay sick, and a prevalence survey would count them.
- **In the split arm,** only the relapse part goes through `relapsing_unnotified`. The failure and not-cured-loss part stays in symptomatic TB, marked previously treated.
- **Expected effect:** this lengthens prevalent duration (Prev_to_inc up) and raises prevalence, without adding notifications.

## The two arms

### Arm A: v14 as in exp 46

Exp 46's model and draw, unchanged.

- **The parameters (30):** the natural history and its trends (17), the 12 treatment parameters, and w.
- **w** is the share of returns after unnotified treatment counted as incidence, prior U(0, 1). These returns lump together relapse (counted as incidence) with failure and loss not cured (not counted), so w lets the fit count anywhere from none to all of them.

### Arm B: split returns

An unnotified course starts at the same rate, P(t)(1 + od(t))θ(t). It has three outcomes, at once:

| Outcome | Share | Goes to |
|---|---|---|
| Cured, will relapse | r_rel(t) | `relapsing_unnotified`, back to symptomatic TB at the relapse rate |
| Fails or is abandoned, not cured | r_u(t) − r_rel(t) | stays in symptomatic TB |
| Cured | 1 − r_u(t) | `treated` |

All three outcomes mark the person previously treated.

- **r_u(t)** is unchanged: r_n(t) + ζ(1 − r_n(t)).
- **r_rel(t)** is the relapse share of notified courses starting in year t, σ × the share completing the fail track, from the course's closed form (`outcome_shares_v12().relapse`), computed as r_n is.
- **So ζ's excess is all failure and loss.** Unnotified courses relapse as often as notified ones, and their extra returns to TB, ζ(1 − r_n), are courses that fail or are abandoned.
  - **Why:** v14's ζ is built from failure and loss to follow-up in unsupported private care (20–32% lost), not from relapse.
  - **Proposed; your call.** The alternative is to split all of r_u in notified treatment's proportions.
- **Incidence:**
  - **Returns from `relapsing_unnotified`** are relapses and count in full, as notified relapses do.
  - **People who stay in symptomatic TB** continue their episode, which isn't new incidence, as for notified failures and losses not cured.
  - **w is dropped,** leaving 29 parameters.
- **How it's built:** a `TBTreatV12` option, `r_unnotified_relapse=`, giving r_rel. When given, the unnotified transition branches three ways, the failure branch going from symptomatic TB to itself while moving the person to previously treated. A probe confirmed that Starsim accepts such a transition in both solvers.
  - **Agents' `Incidence` analyzer:** it stops ending the episode for the failure branch.
  - **If Starsim refuses a three-way branch that includes the source state,** the same flows will be built as two transitions.

## Design

### Stage 0: build and unit tests (arm B)

These go in `v4/tests/test_treat_v14.py`.

- **Shares:** in a cohort with only treatment (v4's ODE, weekly), unnotified starts split r_rel / r_u − r_rel / 1 − r_u, to 1e-9.
- **Who stays and who moves:** those staying in symptomatic TB move from never to previously treated, and the total in symptomatic TB is unchanged by the branch.
- **Agents (200,000):** the same shares within 4 standard errors.
- **Incidence:** the `Incidence` analyzer keeps the episode open for those staying.
- **Equivalence:** with r_rel = r_u, arm B equals exp 46's model, to 1e-12.
- **The rest of `v4/tests/`** still passes.

### Stage 1: checks in the whole model (arm B)

At exp 46's stage 1 sets:

- **Equivalence:** arm B with r_rel = r_u, against exp 46's runs with w = 1.
- **Exactness:** flows step by step against their shares.
- **Step halving:** 2-month against monthly steps, every target within 0.1%.
- **Run time** per draw.

### Stage 2: the point fit, both arms

- **The optimiser:** CMA-ES (`cmaes`, a small pure-Python package that depends only on NumPy, added to `v4/pyproject.toml`).
  - It works on the unit cube, with each parameter mapped through its prior (exp 46's `from_unit()`).
  - Each start has initial step size 0.1 and the package's default population of 14 for 29–30 parameters.
  - Each generation's draws run 4 at once.
  - Draws with no equilibrium, or rejected by the solves or the deaths rule, get a log-likelihood of −1e6.
- **The objective:** exp 46's log-likelihood over all 15 targets (exp 37's ten as changed in exp 46, plus Notif_Ratio, recorded failure, relapse by 12 months, η and the previously treated share of notifications, Beta(84, 460)).
- **The starts,** 4 per arm, the same parameter vectors in both arms (arm B leaves out w):
  - exp 46's three best anchored draws by log-likelihood: exp 37's natural history with v14's treatment;
  - exp 46's best prior draw, for a start from elsewhere in the prior.
- **When a start stops:** after 150 generations (2,100 draws), or once its best log-likelihood has improved by less than 0.1 over 20 generations. At most about 8,400 draws per arm, about 40 minutes at 0.3 s per draw with 4 at once.
- **Checking the best point of each arm:** rerun at monthly steps (and at four RK4 substeps if its force of infection × step exceeds 0.5). Its targets must move under 0.1%.

**Reported, for each arm's best point and each start's:**

- the log-likelihood, and each target's value against the data's 95% interval;
- the largest TB death hazard on treatment ÷ `sym_dead`, the deaths rule's margin;
- parameters within 1% of a prior bound (on the unit cube);
- for arm B, the share of unnotified courses staying in symptomatic TB, and that share's effect on prevalence and Prev_to_inc against arm A at the same point.

**Pass:** a point inside every target's 95% interval.

- **If one arm passes,** the full calibration (SMC, CONVENTIONS.md 8) uses that arm's model. If both pass, it uses the one you choose, with this experiment's comparison to decide on.
- **If neither passes,** the report names the targets that conflict at the best points, as a basis for deciding on the model or the priors before any SMC run.

### Known and not addressed here

- **The deaths rule and μ_f ≥ 0 shift the prior in effect.** μ_f(t) and h(t) are solved to match WHO's died and lost shares exactly (decision 1(a)). Draws where that needs μ_f < 0, or TB death on treatment above `sym_dead` (the deaths rule, decision 10), are rejected. So the prior in force is the nominal one restricted to draws that pass.
  - **Where it shows:** in exp 46's prior arm it moved two parameters. u_μ (μ_0 ÷ `sym_dead`(2024)) went from a median of 0.50 to 0.38, and `sym_dead_frac` from 0.50 to 0.42; others moved under 1%.
  - **What to do with it:** compare posteriors with this effective prior, the accepted draws' distribution, not the nominal one. Calibrating μ_f and h later (decision 1(b)) would turn the conflict into a likelihood trade-off.
  - **Not changed for now** (user, 2026-12-14).
- **People on treatment in the prevalence survey:** the prevalence target (310 per 100,000, 15+) already leaves out the survey's 118 cases on treatment, as the model's prevalence leaves out everyone on treatment.

## Files

- `run.py`: stages 1 and 2, importing exp 46's draw with arm B's option.
- `v4/tbode4/treat.py` (the option), `v4/tests/test_treat_v14.py` (stage 0's tests).
- Outputs:
  - `stage1_*.out`;
  - `fit_<arm>.obj`: every draw's parameters, log-likelihood and targets, by start and generation;
  - `fit_<arm>_best.csv`;
  - `fit_summary.out`;
  - `fit_targets.png`: each target at each arm's best point against the data's interval;
  - logs and `versions.json`.
