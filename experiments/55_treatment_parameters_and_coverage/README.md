# 55: the shape of treatment coverage over time

**Status:** run; the findings are in [SUMMARY.md](SUMMARY.md). Design approved by the user, 2026-12-22.
**Track:** v4 (`v4/.venv`; tbsim `origin/v4` @ `1fa92cf`, starsim `origin/v4` @ `784457c8`, 4.0.0rc7), with the calibration code in `tbode4.calib` ([exp 52](../52_calibration_code/SUMMARY.md)).
**Run on:** the laptop for the build, its tests and the coverage check; Coiled for SMC.

## Why this experiment

The adopted model is [exp 54](../54_mortality_target_and_shape/SUMMARY.md)'s arm 3: 37 parameters, 20 targets. **Its treatment coverage dips twice, and both dips are artefacts of how the schedules were written rather than anything the model means to say.** Total annual coverage of symptomatic TB runs:

| | 1994 | 2000 | 2005 | 2010 | 2015 | 2019 | 2024 |
|---|---|---|---|---|---|---|---|
| Notified | 0 | 0.141 | 0.268 | 0.387 | 0.439 | 0.491 | 0.547 |
| Unnotified private | 0.305 | 0.231 | 0.179 | 0.266 | 0.275 | 0.072 | 0.024 |
| **Total** | 0.305 | 0.334 | 0.401 | 0.554 | **0.611** | **0.534** | **0.558** |

(The chance that a person with symptomatic TB starts a course within the year; posterior medians of 100 rerun draws.) Total coverage falls by 13% over 2015–2019 and has still not recovered by 2024, and private coverage falls by 41% over 1994–2005 before rising again. Both come from adding two schedules that were written separately:

- **After 2015,** notified coverage rises along its own straight line to 2024 while the unnotified share u(t) falls steeply, so unnotified courses collapse faster than notified ones appear. But much of the rise in notifications after 2015 was private courses *becoming* notified (private notification began in May 2012), which should move a course from one column to the other, not remove it.
- **Before 2015,** unnotified private treatment before the programme ([exp 51](../51_previously_treated_pre1995/SUMMARY.md)) is a separate additive term, ρ₉₄, that fades out linearly over 1995–2005 while the notification-linked private rate builds up only as notified coverage grows. The two cross, and the sum dips.

The two misses that remain in the fit point the same way. Notifications 2024 ÷ 2015 is 1.30 against the data's 1.42, and prevalence ÷ notifications in 2019 is 2.76 against 2.25 — both say the model's notifications after 2015 are too low and rise too slowly. Both are inside their intervals, so this is a shape problem, not a failure.

## Question

Does parameterising total coverage and the unnotified share of it, in place of notified coverage and a separate private schedule, remove both dips — and does it move Notif_Ratio and Prev_to_Notif?

## Design

**One schedule in place of two.** Treatment is currently built from notified coverage (a straight line through two calibrated knots), an unnotified share u(t) applied to it, and a separate pre-programme private rate added on top. It becomes a single total-coverage curve and a single unnotified share:

> T(t), the rate at which a person with symptomatic TB starts any course, and u(t), the unnotified share of courses; notified = (1 − u) T ÷ (1 + over-detection), unnotified = T − notified

with the knots

- **T:** 0 at 1980, T₁₉₉₄, T₂₀₁₀, T₂₀₂₄, linear between, constant after. Three parameters, each a fraction of the next, so total coverage cannot fall.
- **u:** 1 to the end of 1994 — before notification every course is unnotified, by definition — falling linearly to u₂₀₀₄, held to 2015, then linearly to u₂₀₂₄, constant after. Two parameters.

The shoulder in u sits at **2004** because that is where the evidence on the private share begins: the review's prior on u comes from drug sales, which are roughly constant over 2004–2015 ([private_sector_notes.md](../../methods/treatment/private_sector_notes.md)). A straight line from 1994 to 2015 instead would have u still falling across that stretch, against the one piece of evidence there is about it, and would cost nothing in parameters either way — both shapes need two. Before 2004 nothing measures u, so it is interpolated from the definitional u = 1 at the end of 1994.

**The five parameters and their priors.** Each is the same quantity as one it stands in for, and keeps that parameter's prior where there is one.

| Parameter | Prior | What it is |
|---|---|---|
| `tx_total_2024` | U(0.30, 0.95) | T₂₀₂₄, total coverage in 2024; `tx_covg_2024`'s prior, moved from notified coverage to the whole curve |
| `tx_total_2010_frac` | U(0, 1) | T₂₀₁₀ ÷ T₂₀₂₄ |
| `tx_total_1994_frac` | U(0, 1) | T₁₉₉₄ ÷ T₂₀₁₀ |
| `u2004` | 0.7 × Beta(2, 2) | u over 2004–2015; `u_pre`'s prior, for the same quantity |
| `u2024_frac` | U(0, 0.7) | u₂₀₂₄ ÷ u₂₀₀₄, over the support `r2019` × `r2024` had |

**How the schedule enters the model.** T counts courses as the sources count them, so notified courses include the over-detected ones and unnotified courses are the drug-sales review's count. With R = −ln(1 − T) the rate behind T, the two relations v14 already uses are unchanged: notified courses for people who really have TB start at θ = (1 − u) R ÷ (1 + od), and unnotified ones at p_scale u R, where od(t) is over-detection and p_scale = τ(f) ÷ 0.45 is the true-TB share of unnotified courses. One consequence: private treatment before 1995 is now scaled by p_scale with the rest of the curve, where ρ₉₄ was exempt from it, so T₁₉₉₄ is a rate of courses rather than of courses for people who really have TB.

That is five parameters where there are now six (`tx_covg_2024`, `tx_covg_2010_frac`, `u_pre`, `r2019`, `r2024`, `rho94`), and it removes both dips by construction:

- **after 2015,** a course moving from unnotified to notified is a fall in u at fixed T, which raises notifications without lowering total coverage — the mechanism private notification actually describes;
- **before 2015,** pre-programme private treatment is no longer a separate term that fades out. It is the u = 1 end of the same curve, so nothing crosses and nothing cancels. ρ₉₄ becomes T₁₉₉₄ directly, with the same meaning.

**It also collapses the private schedule after 2015,** which the Plan listed separately: `r2019` and `r2024` become the single u₂₀₂₄.

**What it might buy.** Notifications now rise for two reasons rather than one — T rising and u falling — so Notif_Ratio (1.30 against 1.42) and Prev_to_Notif (2.76 against 2.25) can both improve without the model treating every extra notification as extra treatment, which is what makes burden fall too fast (the standing tension, [exp 24](../24_treatment_calibration/SUMMARY.md) onward).

**What it assumes.** Monotone total coverage, imposed through the fractions rather than by rejecting draws. This is an assumption about India's history, not something the data establish: no target observes total coverage, only notifications, so leaving T's knots free would not test the assumption — it would let a weakly informed combination of priors reproduce the artefact the change exists to remove. The assumption is defensible (total TB treatment, public and private, plausibly did not fall over 1994–2024) and the dip being removed is demonstrably an artefact of adding two separately written schedules. It is also checkable after the fact: **the two fractions' posteriors are reported against their U(0, 1) priors**, as exp 54 did for v and for the 0.05 endpoint of the death rate. If either piles up near 1, so that T is flat between knots, that is the data pushing against the constraint and the assumption should be reconsidered.

### Arms

| Arm | Coverage shape | Parameters | New SMC run |
|---|---|---|---|
| exp 54 arm 3 | the current two schedules | 37 | no, reused |
| 1 | **the single T(t) and u(t)** | 36 | yes |

**Both arms share the same 20 targets,** so log evidence compares them directly, against the 0.20 of seed noise exp 53 measured. Also reported:

- every target's posterior predictive against its interval, in both arms;
- **coverage by year — notified, unnotified and total — with the dips named explicitly:** total coverage 2019 ÷ 2015 and private coverage 2005 ÷ 1994, which are 0.87 and 0.59 in the reference and should be ≥ 1 in arm 1;
- the parameters shared by both arms, to see whether anything moved;
- **how hard monotone coverage binds:** T's two fractions against their U(0, 1) priors;
- seed agreement (exp 54 managed 33 of 37).

### Where the code lives

The schedule is in `tbode4` — `coverage_total_t()`, `u_single_t()` and `v14_schedules(total=)`, with `calib.total_coverage()` building it from a draw — behind the presence of its five parameters, so a draw without them runs v14's two schedules unchanged. `exp55.py` holds only the priors, the installer and the map from exp 54's parameters to their equivalents here.

Exp 54's arm 3 is now the adopted model, so its two changes moved out of that experiment's `exp54.py` and into `tbode4.calib.use_adopted()`, with the Mort_to_Prev table in `tbode4/calib/data/`, as exp 53's arm 2 moved into `use_calibrated_inputs()` (CLAUDE.md: an experiment holds only its own changes). Exp 54's own files are untouched and still rerun.

### Considered and rejected

Three further changes were designed and then dropped. They are recorded here because the reasoning is a result in itself, and because each could be revisited.

**Fixing ψ, the shape of the partial-cure curve.** It ends the calibration with 0.89 of its prior SD and correlates with no target above 0.11, so it looked free to fix at 2.5. Rejected (user, 2026-12-22): a narrow calibrated prior is worth keeping precisely so the uncertainty is carried rather than asserted, and the parameter costs little.

**Replacing σ and κ with σ and a = (1 − σ)(1 − κ)**, the recorded-failure share of fail-track completers, to collapse their −0.60 correlation. Rejected: σ and κ cannot be decorrelated by a change of coordinates alone, and the prior that would do it is both circular and uninformative-destroying. A log-uniform prior on `a` keeps only 35% of the mass the current priors put on it, is derived from the posterior of the data about to be fitted, and induces a prior correlation between σ and κ of −0.545 — essentially the whole −0.60 it was meant to remove. The ridge is real rather than an artefact of parameterisation: σ and κ both push on η, hidden failure among apparent successes (−0.79 and +0.77), and η is a target.

**An informative prior on κ** from the evidence review's "programmes record about 15% of true failures" (κ ≈ 0.85), which is consistent with every posterior we have (median 0.82–0.87 across exps 49, 51, 53 and 54). Rejected: it would count the same evidence twice. κ is an exact function of two fitted outputs, κ = 1 ÷ (1 + recorded_failure ÷ (η × recorded_success)), verified to 1e-16 across the posterior, and the review's hidden-failure range is already the η target, Beta(2.5, 60). κ is accordingly well identified — posterior SD 0.35 of prior SD, against 0.81 for σ and 0.91 for ψ — so its prior does little work.

None of the three was costing anything measurable: σ, κ and ψ all **agree** between exp 54's two seeds (gaps of 0.38, 0.24 and 0.31 SD). The four parameters that disagreed were `asy_sym`, `sym_asy`, `omega` and `x_u`, none of which these changes touch.

Also left alone: **on-treatment TB death**, which looks like a second ridge (the baseline rate u_μ and the extra rate on a failing course μ_f correlate at −0.69) but is not — μ_f is derived, v × `sym_dead_2024` × (1 − u_μ) ÷ (1 − c), and the two parameters SMC samples, u_μ and v, correlate at +0.10.

### What stays

Everything else of exp 54's arm 3: the model, every other parameter and prior, the 20 targets, the Dirichlet and lost-share likelihood on WHO's treatment outcomes, μ_f and h calibrated, Mort_to_Prev, `sym_dead` falling exponentially, `beta` log-uniform 2–60, and SMC at `ss.fitting.smc(samples=1000, moved=0.9999, max_moves=100)` through `tbode4.calib.run_smc`.

**The TB death rate is not touched,** including the 0.05 endpoint of its reparameterisation (user, 2026-12-19).

**Recorded failure's time trend is deferred** (user, 2026-12-21). WHO's recorded-failure share of courses falls 2.6-fold over 1999–2023 (1.36% to 0.51%, adjusted), where the model holds it flat at about 0.5% because σ, κ, adherence and the cure-track share are all constant over its 70 years. The model matches the recent end, which is the part the Dirichlet fits; the mismatch is entirely before 2015, where nothing is fitted. Letting it vary would mean knots on the recorded-failure share and three more targets, for a quantity that is 0.5–1.5% of courses — so it is low priority and belongs in a later experiment.

**The incidence definition is not touched.** Prev_to_Inc is 1.72 against the data's 2.10 after exp 54, and the asymptomatic → non-infectious rate still sits at 0.90 per year against its prior's 1.37. That is the next experiment, after this one, because it may change the parameter set again.

### Stages

0. **Build and checks** (laptop, `checks.py`), before anything is calibrated:
   - with the option off, a draw reproduces exp 54's arm 3 exactly, at three points from its posterior;
   - the new coverage schedule against a closed form at the knots, and a check that total coverage is monotone and that notified coverage is 0 before 1995, over 100,000 prior draws;
   - at exp 54 arm 3's posterior medians, the new schedule reproduces the old one's notified and unnotified rates to within a stated tolerance when its parameters are set to the equivalent values — the test that this is a change of shape, not of model;
   - the deaths rule still holds by construction, so no draw is rejected;
   - step halving at three posterior points, 2-month against 1-month steps, largest relative difference over the targets (standard 0.1%);
   - `v4/tests/test_calib.py` extended to the new parameterisation.
1. **Coverage check** (laptop): 2,000 prior draws, each target's data interval against the prior predictive spread (CONVENTIONS.md 8). The targets are unchanged, so this is a check on the priors: whether the new parameterisation of coverage still spans every target the old one did, Notif_Ratio and Prev_to_Notif in particular.
2. **SMC** (Coiled): arm 1, one seed, then a second if it is adopted. At exp 54's cost, about 3.5 hours a run on one 32-vCPU spot VM. Budget agreed from `launch.py plan` before submitting.

## What this is up against

The dips the change removes are small compared with the gap it is aimed at: total coverage falls 13% over 2015–2019, where Notif_Ratio is 8% below its data value and Prev_to_Notif 23% above. The honest expectation is that the shape change removes the artefacts and moves the two notification quantities part of the way, not that it closes them. If it does not move them at all, the cause is elsewhere — over-detection's trend, or the private share series s(t) — and that belongs with the incidence work rather than here.

## Decisions settled

Both of the design's open questions were settled on the recommendations above (user, 2026-12-22): the shoulder in u stays at **2004**, where the drug-sales evidence begins and at no cost in parameters; and **monotone total coverage is imposed**, through fractions so that no draw is rejected, with how hard it binds reported so the assumption stays checkable.
