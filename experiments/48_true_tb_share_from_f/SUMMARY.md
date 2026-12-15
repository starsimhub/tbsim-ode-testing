# 48: unnotified private treatment's true-TB share from over-detection: summary

**Track:** v4 (tbsim `1fa92cf`, starsim `784457c8`; `cmaes` 0.13.1). Design: [README.md](README.md).

## What was compared

Two versions of v14's treatment model with split returns after unnotified treatment (exp 47's arm B), fitted to the same 15 targets by CMA-ES, a point fit that maximises the likelihood:

- **Arm 1, τ from the review:** v14 as in [exp 47](../47_point_fit_v14/SUMMARY.md). The true-TB share of unnotified private courses, τ, is drawn inside u's prior (τ ~ U(0.3, 0.6)) whatever f is. Exp 47's fit is reused.
- **Arm 2, τ from f (the proposed model):** τ comes from f, the share of clinically diagnosed notifications that aren't TB:

  $$
  \tau(f) = 1 - x_u f, \qquad x_u = 0.92,
  $$

  and unnotified true-TB courses per notification are $P = \tau(f)\,V/N$, with V/N unnotified private courses of any diagnosis per notification. u_pre's prior is re-derived with τ taken out: Beta(29.7, 23.1), median 0.56 (95% interval 0.43–0.69).

## Findings

**1. Taking τ from f fits as well.** Arm 2's point fit reached a log-likelihood of 18.7, against arm 1's 18.0, and its best point is inside all 15 targets' 95% intervals. 1,183 of its 5,292 draws are inside all 15, against 573 for arm 1. The profile over f (finding 6) found slightly better points in both arms, 18.9 (arm 2) and 18.8 (arm 1), so the two fit equally well. The README's rule (within about 2 log-likelihood units) is met, so the experiment supports adopting τ from f for the calibration.

**2. f comes off its upper bound among good draws, but not at the best point.**

| | Arm 1: τ from the review | Arm 2: τ from f |
|---|---|---|
| f at the best point | 0.81 | 0.82 |
| f among draws with log-likelihood above 10, median (5–95%) | 0.85 (0.75–0.89) | 0.72 (0.59–0.82) |
| Draws with log-likelihood above 10 | 1,964 | 2,121 |

Values from each arm's CMA-ES draws (exp 47's 4 starts; the same 4 starts here). These draws come from an optimiser, not a posterior, so their spread shows where good fits lie, not uncertainty.

**3. The fit keeps unnotified treatment before 2015 about where it was, by raising u_pre.** At high f, τ(f) is low (0.25 at the best point), which would cut unnotified true-TB courses. The fit makes up for it with a higher drug-sales level:

| | Arm 1 best | Arm 2 best | Arm 2, draws with log-likelihood above 10, median (5–95%) |
|---|---|---|---|
| τ(f) | (0.3–0.6, inside u's prior) | 0.25 | 0.33 |
| u_pre | 0.53 | 0.69 | 0.58 (0.54–0.68) |
| P before 2015, unnotified true-TB courses per notification | 1.12 | 1.22 | 1.14 (0.98–1.33) |
| P in 2019 | 0.21 | 0.12 | |

- **Arm 2's best u_pre is at the 97th percentile of its re-derived prior.** The point fit ignores the prior's density, so SMC will pull it back toward 0.56, and with it f or P.
- **What the data appear to want:** about 1.1–1.2 unnotified true-TB courses per notification before 2015, together with high over-detection. With τ from f, that means about 4–5 unnotified private courses of any diagnosis per notification, against the drug-sales estimate's 2.9 (median). That needs shorter courses or more sales than the review assumed.

**4. The deaths rule is no longer close.** The largest TB death hazard on treatment is 0.77 of `sym_dead` at arm 2's best point, against 0.96 in arm 1. None of arm 2's draws with log-likelihood above 10 is above 0.9 of the limit, against 34% in arm 1. The rule binds less because the fit takes a lower u_μ (0.26 against 0.55).

**5. Checks.**

- **Stage 0:** at f = 0.598, where τ(f) = 0.45, arm 2 equals arm 1 at exp 46's three stage 1 sets: targets to 6e-16, per-step prevalence to 7e-16 (`stage0_check.out`).
- **Step halving at arm 2's best point:** monthly against 2-month steps, every target within 0.046%.
- **Arm 2's starts:** two of four reached 18.2 and 18.7, both at or near the 150-generation cap. The other two stopped early at 8.1 and 6.4, as in exp 47. The best values are lower bounds.

**6. The data barely distinguish f between about 0.45 and 0.9.** The profile fixes f at each value, lets every other parameter adjust, and records the best log-likelihood (one CMA-ES fit per value, started at the arm's best point; README, stage 2):

| f | 0.3 | 0.45 | 0.6 | 0.75 | 0.9 |
|---|---|---|---|---|---|
| Arm 1, τ from the review | 16.5 | 17.6 | 16.9 | 17.8 | 18.8 |
| Arm 2, τ from f | 15.2 | 16.1 | 18.1 | 18.6 | 18.9 |
| Arm 2: u_pre at that best fit (percentile of its prior) | 0.59 (64th) | 0.61 (73rd) | 0.62 (81st) | 0.66 (92nd) | 0.75 (99.8th) |

Best log-likelihood found with f fixed (`profile.csv`, `profile.png`).

- **High f is preferred only weakly.** From f's prior centre (0.6) to 0.9, the fit improves by 1.9 units in arm 1 and 0.9 in arm 2. A difference of about 2 units is the usual threshold for one value being clearly better supported than another (the likelihood ratio's 95% bound for one parameter). Only f = 0.3 in arm 2 falls more than 3 units below the best.
- **These values are lower bounds,** precise to about a unit. The fits at f = 0.3 and 0.45 were still improving when they hit the 80-generation cap, by 0.3–1.4 units over their last 30 generations. That would flatten the profiles further. Arm 1's dip at f = 0.6 is fit noise of that size.
- **In arm 2, higher f is reached by pushing u_pre up its prior:** to its 99.8th percentile at f = 0.9. The point fit ignores the prior's density; in SMC, u_pre's prior will weigh against the highest f.
- **The first attempt at the profile failed and isn't used.** It started each fit with stage 1's wide spread (0.1 on the unit cube), which threw the first draws far from the start, and most fits never recovered. Its outputs are in `profile_wide_spread/`.

## What this means for the calibration

- **Adopt τ from f** with x_u = 0.92 and u_pre's re-derived prior, as the README's rule says. If you agree, record it in v14's document (decisions 13–14) and CONVENTIONS.md 9.
- **Watch u_pre in SMC:** the fit wants it in its prior's upper tail. If the posterior piles up there, the drug-sales level, course length, or x_u needs another look.
- **High over-detection is a weak preference, not a requirement.** The fit at f = 0.6, f's prior centre, is within about 1–2 log-likelihood units of the best in both arms. So exp 47's f near 0.9 says little about over-detection; f is poorly identified by these targets, and its posterior will lean on its prior. Candidate #2 (clinically diagnosed true TB that is notified but not in the survey's microbiologically confirmed prevalence) is less pressing as a result.

## Files

- `u_prior.py`, `u_prior.out`, `u_prior.obj`: u_pre's prior with τ held at 0.45.
- `run.py`: stage 0, the point fit, the profile and the summary.
- `stage0_check.out`; `fit_tau_f.obj` (every draw, the best point at 2-month and monthly steps), `fit_summary.out`, `fit_best.csv`, `fit_targets.png`.
- The profile: `profile_<arm>_f<f>.obj`, `profile.csv`, `profile.png`; the failed first attempt in `profile_wide_spread/`.
- `fit.log`, `profile.log`, `summary.log`, `versions.json`.
