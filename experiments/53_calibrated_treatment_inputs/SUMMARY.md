# 53: narrow priors in place of the solved and fixed treatment inputs — findings

Exp 51's model (v14, arm 3) obtained two treatment inputs by inverting WHO's recorded outcomes before each run: **μ_f**, the TB death rate on a course that will fail, and **h**, the rate of loss to follow-up. Both were solved at five knot years from a died share held at 3.88% (the 1999–2023 mean) and a fitted loss-to-follow-up curve. Exp 53 calibrates them instead, against a likelihood on WHO's recorded shares, and frees two further fixed inputs in a second arm. The design is in [README.md](README.md).

**Three SMC runs on Coiled** — one seed for arm 1, two for arm 2, which is the adopted arm — each of 12 stages, about 425,000 points and 170,000–178,000 model runs, in 3.3–4.5 hours on 32 workers. Arm 2's results below pool its two seeds. Everything comes from those runs, from 100 draws an arm rerun with their series, and from the stage 0 and 1 checks in [checks.out](checks.out) and `coverage_arm*.out`.

## What it changes

**The parameter space is no longer carved up by rejection.** Solving μ_f and h could fail — no solution, a negative μ_f, or a TB death rate on treatment above the untreated rate — and exp 51 threw away **4.6% and 6.2% of its model runs** on those grounds (6,879 and 8,151 of its two arm-3 seeds). Exp 53 rejects **none**: 0 of 174,224, 177,694 and 171,619 across its three runs.

That is by construction, not luck. μ_f is drawn as a fraction v of the limit the deaths rule imposes, μ_f ≤ sym_dead_2024 × (1 − u_mu)/(1 − c), and the rule's margin then reduces exactly to u_mu + v(1 − u_mu). Across both posteriors that identity holds **to 3.3 × 10⁻¹⁶**, confirming the stage 0 prediction that the first phase of a course in 2024 is what binds.

**The two inputs are now identified very unequally.** h is pinned almost entirely by the data; μ_f is barely constrained.

| Parameter | Prior | Posterior, arm 1 | 95% width ÷ prior range |
|---|---|---|---|
| h, 1999 | log-uniform 0.158–1.42 /yr | 0.493 (0.452–0.544) | 0.073 |
| h, 2003 | log-uniform 0.049–0.44 | 0.152 (0.129–0.175) | 0.119 |
| h, 2014 | log-uniform 0.039–0.35 | 0.122 (0.102–0.146) | 0.141 |
| h, 2023 | log-uniform 0.013–0.12 | 0.0364 (0.0192–0.056) | 0.345 |
| v (μ_f ÷ its deaths-rule limit) | U(0, 1) | 0.635 (0.234–0.968) | 0.736 |
| μ_f itself | — | 0.272 (0.033–0.627) /yr | — |

![mu_f and h by year](fig_mu_h.png)

*The two inputs exp 51 solved, now calibrated: h follows exp 51's solved values closely, μ_f sits well below them with a wide posterior.*

h lands within a few per cent of what exp 51 solved (0.474 / 0.147 / 0.117 / 0.040 at its best draw), slightly above at every knot — as expected, since the targets here use WHO's raw yearly shares where the solve used exp 35's fitted curve. **μ_f comes out at about half exp 51's solved value** (0.272 against 0.50–0.56), with exp 51's values inside the 95% interval but far from the median. Freeing it therefore changes what the model says about death on treatment, even though the recorded died share it produces is almost the same: the solve forced one μ_f to reproduce a fixed 3.88%, while the likelihood only asks that the died share land near WHO's, which a range of μ_f can do once u_mu, c and the background death rate adjust.

**The natural history barely moves.** Across the 30 parameters exp 51 shares with arm 1, no posterior median shifts by more than 0.22 of its prior range, and the largest shifts are all in weakly identified parameters (the unnotified-share ratios r2019 and r2024, asymptomatic infectiousness, the 1995 TB death rate).

![parameters](fig_parameters.png)

*Each parameter's posterior by arm, against exp 51's arm 3 and exp 53's prior. The four h knots are sharp spikes inside wide priors; v is broad; x_u is untouched by the data.*

## Every target is met except the one that was already missed

![targets](fig_targets.png)

*Each target's posterior predictive against the data's 95% interval, with exp 51's arm 3 where the target is unchanged.*

All four recorded shares and all three lost-share targets land inside their intervals in both arms. So do the 16 targets carried over, with one exception: **Prev_to_inc stays low at 1.56 in arm 1 against the data's 1.61–2.73**, where exp 51 left it (1.59). Arm 2's pooled median is 1.614, which is inside the interval only at its very edge — not a fix, and the two seeds straddle it (1.602 and 1.628). Nothing here was expected to move it; it is on the plan as its own item.

The Dirichlet reproduces the `recorded_failure` target it replaced: its failed marginal is Beta(10.8, 1989.2) against the old Beta(11, 2034), and the posterior for that share is unchanged (0.0056 against exp 51's 0.0053).

## What 21 unfitted cohort years say about the model

Only four cohort years enter the likelihood — the lost share at 1999, 2003 and 2014 on their own, and all four shares over 2019–2023 as one Dirichlet on the five-year mean. The other 21 years are predictions, and plotting them is the clearest test the treatment model has had.

![recorded shares by cohort year](fig_shares_by_year.png)

*WHO's recorded outcomes for India's new and relapse cohorts, 1999–2023, against the model's. Circles mark what is fitted.*

- **Loss to follow-up: an unqualified success.** Four knots reproduce the whole 25-year series, including the collapse from 20.3% in 1999 to 6.8% in 2003 and the slow decline after it, almost everywhere within half a percentage point. The only visible gap is 2000–2002, where linear interpolation between the 1999 and 2003 knots cuts the corner of a convex fall (17.9% against 15.3% in 2000).
- **Recorded success follows, because loss dominates it** (74.4% against 74.4% in 1999; 93.5% against 93.9% in 2023).
- **The died share is flat where the data are not.** The model holds at 3.9–4.3% throughout; WHO's runs from 3.1% in 1999 up to 4.9% in 2021 with no smooth shape. The 1999–2002 gap is the largest, about 0.8 percentage points. That is a direct consequence of a constant μ_f, and it is now visible as misfit rather than absorbed into an imposed mean — which was the point of the change. It is also smaller than the error exp 51 imposed there, which forced 3.88% against WHO's 3.08%.
- **Recorded failure is the real miss.** The model predicts 0.45–0.55% in every year; WHO records 2.2% in 1999 falling to 0.5% by 2019. The target years are matched, but the model has no mechanism for a falling failure rate, since recorded failure depends only on the time-constant α, σ, κ and c. Before about 2015 it under-predicts by up to fourfold.

The last point is the main thing this experiment turned up that was not visible before. It does not affect the fitted quantities — failure is 0.5–2% of courses, so it barely moves the other shares — but it says the treatment model's time variation is carried entirely by h, with efficacy and adherence held constant over 70 years.

## True outcomes behind the records

![recorded against true outcomes, arm 1](fig_recorded_arm1.png)

*Arm 1: what happens to people starting notified treatment in 2019–2023, against what WHO records, and the same for an unnotified private course.*

Of a notified course started in 2019–2023, arm 1 has 78.1% truly cured (70.5–86.0%) against a recorded success of 92.5% (WHO 92.3%). The gap is 11.5% relapsing after apparent cure and 3.8% hidden failure. Arm 2 cures slightly more (80.5%) with less hidden failure (2.3%), because its higher adherence raises the cure-track share c from 0.803 to 0.840.

| Share of notified courses started, 2019–2023, posterior median | Arm 1 | Arm 2 (adopted) |
|---|---|---|
| Cure-track share (c) | 0.803 | 0.840 |
| Cured by completing | 0.763 | 0.805 |
| Relapse after apparent cure | 0.115 | 0.094 |
| Hidden failure (recorded as success) | 0.038 | 0.023 |
| Recorded failure | 0.006 | 0.006 |
| Lost to follow-up, not cured | 0.012 | 0.011 |
| Died of TB | 0.040 | 0.040 |
| Returns to TB after the course (r_n) | 0.179 | 0.137 |

## The two arms are hard to separate; arm 2 is adopted

Arm 2 adds narrow priors on the clinically diagnosed shares' odds ratio between the private and public sectors, U(3.5, 6.8) where exp 51 fixed the shares at 0.65 and 0.30 (an odds ratio of 4.33), and on x_u, the clinically diagnosed share of unnotified private courses, U(0.84, 1.0) where exp 51 fixed 0.92.

- **Log evidence gives no verdict.** Arm 2's seeds give 4.66 and 4.46 against arm 1's 4.16, and the two arms share a likelihood so the comparison is legitimate — but arm 2's own two seeds differ by 0.20 and exp 51's differ by 0.91, so a gap of 0.3–0.5 is inside the Monte Carlo noise.
- **x_u is not identified at all**: its posterior is its prior (median 0.923 against a prior midpoint of 0.92, 95% interval covering 93% of the prior range). Nothing in the data speaks to it once f is free, as expected.
- **The sector odds ratio is weakly informed and pulls upward**: median 5.70 (4.05–6.71) against the prior's midpoint of 5.15 and exp 51's fixed 4.33, with 13.2% of the posterior in the prior's top decile against 10% by construction, and 1.2% in the bottom decile. So the data prefer a wider gap between the sectors than the fixed values assumed, but do not press hard against the review's upper bound.
- **It buys a little on the target it was meant to**: Notif_Ratio, the 2024 ÷ 2015 ratio of reported notifications, which the model under-predicts, rises from 1.27 (1.09–1.50) in arm 1 to 1.31 (1.12–1.54) in arm 2, against a target of 1.42 (1.17–1.73).

Arm 2's other effect is to shift several weakly identified parameters: the relapse half-life down by a quarter of its prior range, the recent-to-remote latent rate down by 0.19, and the reinfection-after-cure share down by 0.16. None is well determined in either arm.

**Arm 2 is adopted** (user, 2026-12-19), to carry the evidence review's uncertainty on both inputs rather than fix them at single values, and a second seed was run for it. Nothing argues against it: adding the two parameters leaves every target's posterior predictive the same width to within a few per cent, so the uncertainty is carried without loosening the fit; arm 2 is equal or closer on every target it moves; and it costs 30% more compute (4.5 against 3.4 hours). The one thing to watch is the sector odds ratio's mild upward pull against the review's upper bound of 6.8. If exp 55's reparameterisation of treatment coverage does not relieve it, that bound should be revisited rather than left to truncate the posterior.

## The two seeds agree on the model's predictions, but not on five parameters

Exp 49's test asks whether each seed's median for a parameter falls inside the other seed's central 50%. **Arm 2 passes for 32 of 37 parameters.** The same test on exp 51's arm 3, with 30 parameters and the same sampler settings, passes for all 30 — so this is new, and it comes with the larger parameter space rather than with the treatment change as such.

| Parameter | Seed 1 | Seed 2 | Gap | 95% width ÷ prior |
|---|---|---|---|---|
| Recent → asymptomatic rate (`inf_asy`) | 0.239 | 0.365 | 1.15 SD | 0.66 |
| Recent → remote rate (`k_latent`) | 4.62 | 8.32 | 1.24 SD | 0.85 |
| TB death rate 1995 (`sym_dead_1995`) | 0.534 | 0.393 | 0.80 SD | 0.72 |
| Its fall to 2024 (`sym_dead_frac`) | 0.722 | 0.643 | 0.55 SD | 0.54 |
| Unnotified share, recent (`zeta`) | 0.512 | 0.388 | 0.70 SD | 0.83 |

All five are weakly identified, and they move together: `inf_asy` and `k_latent` correlate at +0.95 in the pooled posterior and at +0.96 and +0.89 **within** each seed, and `sym_dead_1995` with `sym_dead_frac` at +0.78. Each seed therefore samples a different stretch of the same ridge rather than finding a different posterior — 84–93% of one seed's draws for `inf_asy`, `k_latent` and `zeta` lie inside the other's central 95%.

**It changes nothing the model predicts.** Target by target the two seeds agree to a per cent or two: Prev_to_inc 1.602 against 1.628, Notif_Ratio 1.317 against 1.298, Mort_to_inc 0.1232 against 0.1237, prevalence 0.003083 against 0.003076.

The practical consequences: pool the seeds, as everything here does, and **do not quote one seed's marginal for these five parameters**. Whether a third seed or more SMC moves would close the ridge is untested; nothing in exp 53's conclusions turns on it.

## Burden before 2010 is unchanged for the adopted arm, and worse without it

![trajectories](fig_trajectories.png)

*The standing trajectories figure (CLAUDE.md): posterior medians and 95% bands by arm over 1980–2041, with exp 51 arm 3's medians dashed, against WHO's 95% bounds on every year (grey: every form and HIV status; black: pulmonary-scaled, HIV-negative, which the targets use), the national survey's points, and each target's 95% interval in red.*

Per 100,000, posterior medians against WHO's pulmonary-scaled HIV-negative series:

| | 2000 | 2005 | 2010 | 2015 |
|---|---|---|---|---|
| TB mortality, arm 1 | 102 | 81 | 59 | 42 |
| TB mortality, arm 2 (adopted) | 90 | 72 | 53 | 37 |
| TB mortality, exp 51 arm 3 | 90 | 72 | 52 | 37 |
| TB mortality, WHO | 60 | 39 | 28 | 21 |
| Incidence, arm 1 | 301 | 281 | 250 | 219 |
| Incidence, arm 2 (adopted) | 309 | 285 | 249 | 215 |
| Incidence, exp 51 arm 3 | 292 | 274 | 241 | 209 |
| Incidence, WHO | 208 | 216 | 194 | 170 |

**The adopted arm leaves the gap exactly where exp 51 had it** — mortality in 2000 at 90 per 100,000, 1.5 times WHO's pulmonary-scaled estimate of 60. Arm 1 is worse at 102, 1.7 times. So freeing μ_f and h does not help here, which is consistent with the cause lying elsewhere: the model's TB death rate falls linearly between 1995 and 2024, and `Mort_to_inc` is the only target anchoring the level. Both are exp 54's subject.

Prevalence 15+ in 2020 is 315 (arm 1) and 304 (arm 2) per 100,000 against the survey's 310, as in exp 51.

The figure's other two panels show the model's two standing shortfalls, neither of them exp 53's subject, and neither changed by it. **Treatment coverage of symptomatic TB dips** after 2015 — overall 0.59 (arm 1) and 0.61 (arm 2) in 2015, falling to 0.58 and 0.57 by 2024 — because the unnotified share drops steeply while notified coverage rises on its own line; exp 55 reparameterises that. **The previously treated share of prevalent TB 15+ in 2020** is 0.107 and 0.102 against the national survey's 0.265; it is not a target, and closing it is held until drug resistance is added.

## What this settles, and what it leaves

**Settled:**

- The solves-twice bias in μ_f and h is gone, since neither is inverted any more. The background death rate of people with symptomatic TB is still estimated from the frozen start, because the closed form also builds the shares that feed the run; stage 0 measured what a second pass would change, and it is at most 1.5% of the died share and 0.002 of a log-likelihood.
- The question of which years' mean to impose as the died share is gone with the imposition.
- The deaths rule holds by construction, and the diagnostic exp 49 had to run against an effective prior — how much posterior mass piles against the limit — is now just the posterior on v: 8.5% above 0.9 in arm 1 and 8.2% in arm 2, against 10% in the prior. The rule is not binding.

**Left open:**

- **Whether the ridge in the natural-history parameters needs a third seed or more SMC moves.** Two seeds agree on everything the model predicts but not on five weakly identified parameters, and no conclusion here turns on it.
- **Recorded failure's time trend**, which no version of the model can produce.
- **Prev_to_inc** and **burden before 2010**, both already on the plan (exp 54 and the incidence-definition item).
