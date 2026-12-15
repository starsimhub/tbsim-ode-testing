# 48: unnotified private treatment's true-TB share from over-detection

**Status:** approved (user, 2026-12-14), with $x_u = 0.92$ and the profile over f.
**Track:** v4 (`v4/.venv`; tbsim `origin/v4` @ `1fa92cf`, starsim `origin/v4` @ `784457c8`, 4.0.0rc7; `cmaes` 0.13.1).
**Run on:** the laptop, at most 4 draws at once, workers replaced after every draw, with exp 46's memory guard.

## Why this experiment

**The same quantity is in the model twice, set independently.** How often a private TB diagnosis is really TB enters v14's treatment model in two places:

- **Over-detection, through f.** f is the share of clinically diagnosed pulmonary notifications that aren't TB (v14, decision 14), calibrated with prior U(0, 0.9). With $x_k$, each sector's clinically diagnosed share of notifications (fixed: 0.30 public, 0.65 private), over-detection is

  $$
  \mathrm{od}_k = \frac{x_k f}{1 - x_k f},
  $$

  and reported notifications are $(1 + \mathrm{od})$ × true notified starts. Bacteriologically confirmed diagnoses are taken to be true TB.
- **Unnotified private treatment, through u.** u is unnotified true-TB courses ÷ (those courses + notifications), so $P = u/(1 - u)$ is unnotified true-TB courses per notification (decision 13). The private-sector review built u's prior from drug sales as

  $$
  P = \tau\,\frac{V}{N},
  $$

  with V the unnotified private courses of any diagnosis (from drug sales and course length), N all notifications, and $\tau$ the true-TB share of those courses (the review: "of private diagnoses"), drawn as $\tau \sim U(0.3, 0.6)$ (median 0.45). So P is proportional to $\tau$.

Nothing makes the two agree, so a draw can pair heavy over-detection among private notifications with a high true-TB share among private courses. Taking both from f is more coherent whatever it does to the fit (user, 2026-12-14), so this experiment builds that as the proposed calibration model and asks:

**The question:** with $\tau$ from f, how do the fit, f and the other parameters move? [Exp 47](../47_point_fit_v14/SUMMARY.md)'s point fit (arm B, split returns after unnotified treatment, now the calibration's model; CONVENTIONS.md 9) met all 15 targets but pressed f against its upper bound: 0.81 at the best point, and a median of 0.85 among good draws.

## $\tau$ from f

**The formula.** The model replaces the review's independent draw of $\tau$ by f applied to unnotified courses, as to notifications:

$$
\tau(f) = 1 - x_u f,
$$

with $x_u$ the clinically diagnosed share of unnotified private courses. **$x_u = 0.92$, fixed:** the review puts 0–16% of unnotified courses as confirmed ($x_u$ 0.84–1), and 0.92 is the midpoint. Notified private diagnoses' share ($x_\text{priv} = 0.65$) would understate it: the review expects unnotified courses to be confirmed even less often than notified private ones.

**The sources agree.** The review's range for $\tau$ comes from the same evidence as f's prior: it splits van Lieshout Titan 2026 into about 37% true TB among clinical diagnoses (f ≈ 0.63) and applies that to unnotified courses' 0–16% confirmed, giving 0.37–0.45. With $x_u = 0.92$, f's prior centre (0.6) gives $\tau = 0.45$, the review's central value.

**Unnotified courses then follow from $\tau(f)$,** in the review's own formula:

$$
P(t) = \tau(f)\,\frac{V(t)}{N(t)}.
$$

u's re-derived prior (below) is the drug-sales estimate with $\tau$ held at 0.45, so in the code a draw takes P from it and multiplies by $\tau(f)/0.45$.

What this means before 2015, at the median of u_pre's prior (V/N = 2.9 unnotified private courses of any diagnosis per notification):

| f | 0 | 0.3 | 0.6 | 0.75 | 0.85 | 0.9 |
|---|---|---|---|---|---|---|
| $\tau(f)$, share of unnotified courses for people with TB | 1.00 | 0.72 | 0.45 | 0.31 | 0.22 | 0.17 |
| P, unnotified true-TB courses per notification | 2.87 | 2.08 | 1.28 | 0.89 | 0.62 | 0.49 |
| u, share of true-TB courses that are unnotified | 0.74 | 0.67 | 0.56 | 0.47 | 0.38 | 0.33 |

So with $\tau$ from f, a high f also means fewer unnotified cures. With $\tau$ from the review (v14 as in exp 47), P doesn't depend on f; with $\tau$ from f, at exp 47's f of about 0.85, P is about half the review's central value (0.62 against 1.28 per notification). Exp 47's fit wanted high f to add notifications without curing anyone; with $\tau$ from f that also costs burden, so f may come down, or other parameters (u's level and ratios, coverage, `beta`) may move instead. Which of these happens is what the experiment measures.

**u's prior, re-derived without $\tau$.** With $\tau$ from f, $\tau$'s uncertainty is carried by f, so u's prior must leave it out or it's counted twice. `u_prior.py` reruns the review's drug-sales Monte Carlo for 2010–2015 and summarises u_pre as the review did (the mean of the yearly medians and of the yearly 95% intervals):

| | u_pre, median (95% interval) | Prior |
|---|---|---|
| As the review ran it, $\tau \sim U(0.3, 0.6)$ (check) | 0.546 (0.386–0.722) | v14: Beta(18.5, 15), 0.553 (0.384–0.714) |
| $\tau$ held at 0.45 ($\tau$ from f) | 0.546 (0.435–0.700) | **Beta(29.7, 23.1), 0.562 (0.427–0.691)** |

- **What's left is mostly course length** (2–6 months). The Monte Carlo's distribution is skewed right, from 1/course length, and the Beta matches it to within 0.02 at the median and ends.
- **u's two ratios (2019 ÷ pre, 2024 ÷ 2019) are unchanged:** $\tau$ applies equally every year, so it doesn't affect them.
- **The point fit maximises the likelihood only,** so the prior changes how CMA-ES's unit cube maps onto u_pre, not where the optimum is. The re-derived prior matters for SMC.

**Kept as it is:** confirmed diagnoses are taken as true TB in both places, as od_k already assumes (the review's split gives them about 90%).

## The arms

Both use exp 47's arm B model (split returns) and the same 15 targets, the same priors apart from u_pre, and the same starting points. f's prior stays U(0, 0.9) (user, 2026-12-14).

- **Arm 1, $\tau$ from the review:** exp 47's arm B, reused, not rerun. CMA-ES with the same seeds and starts is deterministic, so a rerun would reproduce the same draws.
- **Arm 2, $\tau$ from f (the proposed model):** P as above, with u_pre's prior Beta(29.7, 23.1).
  - **How it's built:** a factor on P in `tbode4.v14_schedules()` (`p_scale=`, default 1). Exp 46's draw sets it to $\tau(f)/0.45$ when the parameter dict asks for $\tau$ from f.

## Design

### Stage 0: build and checks

- **The prior:** `u_prior.py` reproduces the review's u_pre, as above (done; `u_prior.out`).
- **A unit test:** `v14_schedules(p_scale=k)` multiplies the unnotified rate by k and leaves θ, od and r_u unchanged.
- **The whole model:** at $f = 0.55/0.92 = 0.598$, where $\tau(f) = 0.45$, arm 2 equals arm 1 to 1e-12 at exp 46's three stage 1 sets.
- **The rest of `v4/tests/`** still passes.

### Stage 1: the point fit, arm 2

Exp 47's method, unchanged:

- CMA-ES on the unit cube, from exp 46's three best anchored draws and its best prior draw (the same parameter values; their unit coordinates follow the new prior for u_pre);
- 14 draws per start per generation, at most 150 generations, stopping after 20 generations with less than 0.1 improvement;
- about 30 minutes.

The best point is checked at monthly steps.

### Stage 2: profile over f, both arms

For f fixed at 0.3, 0.45, 0.6, 0.75 and 0.9, rerun the point fit with every other parameter free, from the arm's best point with f set to the fixed value (one start).

- **Settings for a fit that starts near its optimum:** CMA-ES's initial spread is 0.02 on the unit cube, the starting point's own log-likelihood counts as the fit's first best, and a fit stops after 30 generations with less than 0.1 improvement (at most 80).
- **Why not stage 1's settings:** a first attempt with them (spread 0.1, patience 20, at most 60 generations, start not evaluated) threw its first draws far from the start and mostly never recovered: arm 1 at f = 0.9 reached 15.0, against 18.0 at its optimum of f = 0.81. Its outputs are kept in `profile_wide_spread/` and not used (user, 2026-12-14).
- **The best log-likelihood against f** shows how strongly the data want high over-detection, in both arms, and how much worse the fit is at f's prior centre (0.6) than at its optimum.
- **The cost:** 10 fits of at most 1,120 draws, about 45 minutes.

### Reported

- **For each arm:** the best log-likelihood, and each target at the best point against the data's 95% interval.
- **f, $\tau(f)$ and P** at the best point and among draws with log-likelihood above 10, and the other parameters that move between arms (u_pre and its ratios, `beta`, cov(2024), ζ).
- **Parameters within 1% of a prior bound,** and the deaths rule's margin.
- **With stage 2:** the profile of best log-likelihood against f, for both arms, in a table and a figure.

**If arm 2 fits about as well as arm 1 (within about 2 log-likelihood units),** adopt it and the re-derived u_pre prior for the calibration, and record them in v14's document (decisions 13–14) and CONVENTIONS.md 9. **If it fits clearly worse,** report which targets it misses and why, for your decision before the calibration.

## Files

- `u_prior.py`: u_pre's prior without $\tau$; outputs `u_prior.out`, `u_prior.obj`.
- `run.py`: stage 0's whole-model check, arm 2's point fit, and the profile, reusing exp 46's draw and exp 47's fit.
- `v4/tbode4/private.py`: `p_scale=`. `v4/tests/test_treat_v14.py`: its test.
- Outputs: `stage0_check.out`; `fit_tau_f.obj`, `fit_summary.out`, `fit_targets.png`; with stage 2, `profile_<arm>.obj`, `profile.csv`, `profile.png`; logs and `versions.json`.
