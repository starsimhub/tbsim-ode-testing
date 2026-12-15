# 47: can v14's model meet every target at once? Summary

**Track:** v4 (`v4/.venv`; tbsim `origin/v4` @ `1fa92cf`, starsim `origin/v4` @ `784457c8`; `cmaes` 0.13.1 added for this check). Design in [README.md](README.md).

## Answer

**Yes, in both arms.** The point fit found parameter sets inside all 15 targets' 95% intervals:

- **Arm A,** v14 as in [exp 46](../46_treatment_v14/SUMMARY.md): best log-likelihood 18.5. 1,195 of its 5,635 usable draws were inside every interval.
- **Arm B,** returns after unnotified treatment split: best log-likelihood 18.0, with 573 draws inside every interval.

**The tension exp 46 found** was prevalence, Prev_to_inc and Prev_to_Notif rarely met together. It is resolved mainly by high over-detection, not by the split:

- **f,** the share of clinical diagnoses that aren't TB, sits near its prior's upper bound of 0.9. It's 0.88 (A) and 0.81 (B) at the best points, and a median 0.85–0.86 among draws with log-likelihood above 10.
- **Over-detection adds reported notifications without curing anyone,** which brings Prev_to_Notif down while leaving prevalence and its duration alone.
- **At f = 0.86,** 35% more public and 127% more private notifications are reported than people with TB starting treatment.

**The split (arm B) matters little for the fit.**

- **At arm B's best point,** the same parameters in arm A's model (counting all returns, w = 1) give a log-likelihood of 17.5 against 18.0.
- **What the split changes there:** Prev_to_inc rises 1.8%, prevalence falls 0.5%, and the previously treated share of notifications falls 3.3%.
- **In arm A,** the fit prefers counting few returns as incidence: w is 0.05 at the best point, and a median 0.19 among draws with log-likelihood above 10. That's arm B's choice in effect: failures aren't new episodes.

## Flags for the calibration

1. **f presses against its upper bound.** The fit wants as much over-detection as the prior allows. Either the data call for it, or it's covering for something the model lacks.
   - **f's prior stays U(0, 0.9)** (user, 2026-12-14); what high over-detection stands in for is to be looked into.
   - **Ruled out:** people on treatment in the prevalence survey. The prevalence target already leaves them out, as the model does.
   - **If nothing else is found,** SMC's posterior for f will pile up against 0.9.
2. **The deaths rule is close at the best points.**
   - **The margin:** the largest TB death hazard on treatment is 0.91 (A) and 0.96 (B) of `sym_dead`.
   - **Among draws with log-likelihood above 10:** a median of 0.75 (A) and 0.86 (B), with 2% (A) and 34% (B) above 0.9.

   In arm B this begins to look like the sign we agreed to watch for: draws piling up against the rule. It isn't addressed here (user, 2026-12-14). SMC's diagnostics should report the margin.
3. **The optimum isn't pinned down.**
   - **The four starts ended at different log-likelihoods:** 9.1–18.5 in A, 11.7–18.0 in B.
   - **Two of arm A's starts were still improving** when they hit the 150-generation cap.
   - **The surface is multimodal or flat in places,** which SMC handles better than a local search, but it means the best value here is a lower bound.
4. **Parameters near a prior bound at the best points:**
   - **Arm A:** `asy_non` at its lower bound, f at 0.98 of its range and w at 0.05.
   - **Arm B:** u_2024 ÷ u_2019 at 0.006 of its range (unnotified treatment almost gone by 2024), and `non_asy` at 0.95.

   Among all draws with log-likelihood above 10, only f is consistently near a bound.

## Stage 1: arm B's checks in the whole model

At exp 46's stage 1 sets: exp 41's sets 0–2, with v14's new parameters at their prior centres.

- **Nobody staying equals exp 46's model exactly:** every return through `relapsing_unnotified` reproduces exp 46's runs with w = 1, every target and prevalence at every step to 0.
- **Flows:** the shares to `relapsing_unnotified` and staying in symptomatic TB match r_rel and r_u − r_rel at mid-step to 3e-11.
  - **In 2019:** r_u is 0.22–0.33, of which 0.06–0.15 is relapse and 0.15–0.18 stays.
- **Step halving:** every target within 0.044% between 2-month and monthly steps.
- **Run time:** 0.88 s per whole draw.
- **Arm B against arm A (w = 1) at these sets:**
  - Prev_to_inc +1.6 to +2.2%, Inc_ratio +3.2 to +3.8%;
  - prevalence −0.2 to −0.5%;
  - the previously treated share of notifications −2.8 to −5.6%.

  Those staying in symptomatic TB are no longer counted as new episodes when they leave it, and can be treated again.

Stage 0's tests (`v4/tests/test_treat_v14.py`, two new) pass, and so does the full suite (48).

- **The split shares** are exact in v4's ODE and within 4 standard errors as agents.
- **The agents' `Incidence` analyzer keeps the episode open** for people staying in symptomatic TB. With that fix undone, its test fails.

## Stage 2: the point fit

**The method:** CMA-ES on the unit cube (each parameter mapped through its prior), from 4 starts per arm.

- **The starts:** exp 46's three best anchored draws and its best prior draw.
- **Each generation:** 14 draws per start.
- **When a start stopped:** after 150 generations, or once 20 generations improved its best by under 0.1.
- **The run:** arm A took 26 minutes (5,726 draws), arm B 32 minutes (6,706 draws), on 4 cores of the laptop.

| | Arm A | Arm B |
|---|---|---|
| Best log-likelihood, by start (0–3) | 9.10, 12.67, 17.95, 18.50 | 11.72, 17.99, 16.39, 16.83 |
| Usable draws inside all 15 targets' 95% intervals | 1,195 (starts 1–3) | 573 (starts 1–3) |
| Rejected / no equilibrium | 68 / 23 | 100 / 36 |
| Deaths rule margin at the best point | 0.91 | 0.96 |
| Monthly ÷ 2-month steps − 1 at the best point, largest over the targets | 0.045% | 0.045% |

**Targets at each arm's best point** (2-month steps):

| Target | Arm A | Arm B | Data (95% interval) |
|---|---|---|---|
| Prevalence, 15+, per 100,000 | 301 | 296 | 310 (249–388) |
| Asymptomatic share | 0.643 | 0.665 | 0.654 (0.584–0.719) |
| Prev_to_inc (years) | 1.85 | 1.83 | 2.10 (1.61–2.73) |
| Mort_to_inc | 0.111 | 0.110 | 0.112 (0.087–0.144) |
| Prev_to_Notif (years) | 2.52 | 2.45 | 2.25 (1.77–2.88) |
| Inc_ratio | 0.779 | 0.779 | 0.812 (0.652–1.01) |
| Mort_ratio | 0.727 | 0.705 | 0.732 (0.578–0.927) |
| Prev_2040_ratio | 0.840 | 0.896 | 0.806 (0.556–1.17) |
| ProgressionY1 | 0.0522 | 0.0526 | 0.0523 (0.0435–0.0629) |
| ProgressionRatio | 0.650 | 0.650 | 0.663 (0.577–0.762) |
| Notif_Ratio | 1.35 | 1.37 | 1.42 (1.17–1.73) |
| Recorded failure | 0.46% | 0.47% | 0.52% (0.27–0.90%) |
| Relapse by 12 months | 5.7% | 8.7% | 6.8% (2.7–13.5%) |
| η, hidden failure | 3.2% | 1.7% | 3.5% (0.7–10.0%) |
| Previously treated share of notifications | 15.2% | 15.1% | 15.4% (12.5–18.6%) |

Prev_to_inc remains the weakest fit in both arms (12% below the data's centre), with Prev_to_Notif next (9–12% above).

**Parameters at the best points:**

| | Arm A | Arm B |
|---|---|---|
| `beta` | 17.2 | 14.5 |
| f | 0.88 | 0.81 |
| u_pre, u_2019 ÷ u_pre, u_2024 ÷ u_2019 | 0.57, 0.31, 0.13 | 0.53, 0.36, 0.006 |
| ζ | 0.12 | 0.12 |
| cov(2024) | 0.52 | 0.57 |
| α, σ, κ | 0.92, 0.64, 0.87 | 0.91, 0.81, 0.77 |
| w | 0.05 | (none) |

Every parameter's value is in `fit_summary.out`. Every draw's parameters, targets, status and deaths rule margin are in `fit_<arm>.obj`. The best points' targets are in `fit_best.csv`, and `fit_targets.png` plots each arm's best point against the data's intervals.

## What this means for the next step

- **The full calibration (SMC) can go ahead.** The point fit shows the targets can be met together, so SMC isn't chasing an impossible fit.
- **Arm B is the model for the calibration** (user, 2026-12-14; CONVENTIONS.md 9). It's slightly worse at its best (18.0 against 18.5), but simpler, with no w, and arguably more realistic: people whose unsupported treatment fails stay sick, as they would in a prevalence survey.
- **f's prior stays as it is.** What high over-detection stands in for is to be looked into first (flag 1). The deaths rule's margin needs watching (flag 2).
