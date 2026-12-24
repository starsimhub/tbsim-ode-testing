# 55: the shape of treatment coverage over time — findings

**Track:** v4 (`v4/.venv`; tbsim `origin/v4` @ `1fa92cf`, starsim `origin/v4` @ `784457c8`, 4.0.0rc7), calibration code `tbode4.calib`.
**Runs:** each arm's stage 0 and coverage check on the laptop; SMC on Coiled (1,000 draws, `moved=0.9999`, 12 stages, ~425,000 points, ~3.4 h on one 32-vCPU spot VM) — two seeds for arm 2, one for arm 1, against the reference's two.

## What was tried

The adopted model ([exp 54](../54_mortality_target_and_shape/SUMMARY.md)'s arm 3) builds treatment from three separately written pieces: notified coverage θ(t), an unnotified share u(t) applied to it, and a separate rate of private treatment before the programme that fades out over 1995–2005. Adding them gives a *total* coverage of symptomatic TB that **dips after 2015** — the years India's programme expanded fastest — because private notification moves courses into the notified column while the total is written as if they had appeared there from nowhere. A second dip sits over 1994–2005 in the unnotified part alone.

Two arms, each against the adopted model on the same 20 targets, so the log evidence compares directly:

- **arm 1** — replace all three pieces with **one curve of total coverage T(t) and one unnotified share u(t)**: five parameters where there were six.
- **arm 2** — keep the adopted model exactly, and change only **what its two coverage knots name**: total coverage of people who really have TB instead of notified coverage, with θ derived by dividing out the unnotified courses. Six parameters for six, nothing rejected.

The designs and priors are in [README.md](README.md).

## The headline

**Arm 2 removes the post-2015 dip at no cost in fit; arm 1 removes it incompletely and fits worse. Neither moves either notification quantity, which was the experiment's question.**

| | **arm 2** (adopted knots) | arm 1 (one curve) | exp 54 arm 3 (two schedules) | data |
|---|---|---|---|---|
| Parameters | 37 | 36 | 37 | — |
| **Log evidence, by seed** | **3.91, 5.03** | 2.23 | **3.88, 3.90** | — |
| Total coverage 2019 ÷ 2015 | **1.026** (falls in **0%** of draws) | 1.021 (24%) | 0.907 (87%) | not observed |
| Total coverage 2024 ÷ 2015 | **1.052** | 1.071 | 0.941 | not observed |
| Private coverage 2005 ÷ 1994 | 0.437 (falls in 93%) | 0.608 (88%) | 0.607 (85%) | not observed |
| Notif_Ratio (2024 ÷ 2015) | 1.29 (1.10–1.56) | 1.31 (1.12–1.55) | 1.30 (1.12–1.53) | 1.42 (1.17–1.73) |
| Prev_to_Notif (2019) | 2.72 (2.23–3.30) | 2.81 (2.35–3.49) | 2.75 (2.26–3.36) | 2.25 (1.77–2.88) |

Arm 2's lower seed matches the reference and its higher one exceeds it; arm 1 sits 1.66 below, with one parameter *fewer*, so its gap is a loss of fit and not a penalty for complexity. Judge the size of these gaps against Monte Carlo noise: two seeds of the same arm differed by 0.2 and 0.9 in [exp 53](../53_calibrated_treatment_inputs/SUMMARY.md), the reference's two here differ by 0.02, and **arm 2's two differ by 1.12** — so arm 2's advantage over the reference is not established, but neither is any loss, and arm 1's deficit is larger than any seed gap seen. **Every target's posterior median is inside its 95% interval in all three** ([summary_targets.csv](summary_targets.csv)).

The README's adoption criterion for arm 2 was every target met and log evidence within 1.0 of the reference's 3.89. Both hold on either seed, so **arm 2 is recommended for adoption** — but on the strength of its structure and of showing no loss, not of an evidence advantage. Arm 2's own two seeds differ by 1.12, more than the criterion itself, so this evidence cannot resolve a difference of the size the criterion allows (section 6).

## 1. Arm 2 makes total coverage rise, and it costs nothing

![Treatment coverage in the two arms and exp 54 arm 3](fig_coverage.png)

*Top left: total coverage, median and 95%. Top right: its notified and unnotified parts, medians. Bottom left: u(t), the unnotified share of courses. Bottom right: the fractions that make total coverage monotone, against their U(0, 1) priors and against the values each draw of exp 54's arm 3 implies on the same scale.*

Total coverage of symptomatic TB by year, posterior medians ([summary_coverage.csv](summary_coverage.csv)):

| | 1994 | 2000 | 2005 | 2010 | 2015 | 2019 | 2024 |
|---|---|---|---|---|---|---|---|
| **arm 2, total** | 0.286 | 0.294 | 0.337 | 0.484 | 0.508 | 0.527 | 0.536 |
| arm 2, notified | 0 | 0.126 | 0.250 | 0.370 | 0.393 | 0.483 | 0.515 |
| arm 2, unnotified | 0.286 | 0.195 | 0.125 | 0.195 | 0.188 | 0.076 | 0.042 |
| **arm 1, total** | 0.290 | 0.382 | 0.469 | 0.542 | 0.561 | 0.575 | 0.597 |
| arm 1, notified | 0 | 0.189 | 0.352 | 0.413 | 0.437 | 0.489 | 0.563 |
| arm 1, unnotified | 0.290 | 0.230 | 0.160 | 0.193 | 0.203 | 0.136 | 0.047 |
| **reference, total** | 0.297 | 0.323 | 0.391 | 0.541 | 0.593 | 0.545 | 0.565 |
| reference, notified | 0 | 0.138 | 0.262 | 0.379 | 0.437 | 0.489 | 0.544 |
| reference, unnotified | 0.297 | 0.218 | 0.167 | 0.252 | 0.277 | 0.097 | 0.036 |

**Arm 2 is the only arm that removes the dip in the quantity that matters.** The curve it constrains is the rate of courses reaching people who really have TB, so its total coverage rises through 2024 in **every draw**. Arm 1 constrains courses as the sources count them, over-detected ones included, and because over-detection and the true-TB share of unnotified courses both move with time, its true-TB total still falls over 2015–2019 in 24% of draws — the caveat its stage 0 raised, now measured in the posterior.

**Why the constraint is free in arm 2's coordinates and expensive in arm 1's.** Both arms forbid something a large share of the reference posterior wants: mapped onto arm 2's scale, **40% of that posterior has total true-TB coverage higher in 2010 than in 2024** ([summary_monotone.csv](summary_monotone.csv)). Cutting that away costs arm 2 nothing because the constraint is imposed by a change of coordinates, not by rejecting draws — the prior is uniform over the allowed region, so no prior mass is spent on the forbidden one. Arm 1 imposes the same kind of constraint the same way, but it also rewrites u(t), the pre-1995 rate and the whole 1995–2010 coverage path, and those changes are what it pays for. The evidence confirms it directly: arm 2's two seeds reach a best log-likelihood of 36.21 and 36.34 against the reference's 36.30 and 36.39, while arm 1 reaches only 35.62 ([summary_runs.csv](summary_runs.csv)).

The constraint does bind in arm 2. Its one fraction, total coverage 2010 ÷ 2024, has a U(0, 1) prior but a posterior median of 0.928 with 63% of its weight above 0.9, where a flat posterior would put 10%. The data would prefer the fall; they are close to indifferent about not having it.

## 2. The pre-2015 dip in private coverage is not an artefact, and stays

Private (unnotified) coverage falls from 1994 to a trough in 2004 and then rises again, in all three arms and in essentially every draw. This is **not** two schedules crossing, as the README supposed. It follows from the definition of u: before notification begins every course is unnotified (u = 1), and afterwards u drops towards its 2004–2015 level while total coverage is still low, so the unnotified rate u·T falls whichever way the schedule is written.

Nor would freeing arm 1's fractions remove it. u is held flat over 2004–2015 in every arm — that is where the one piece of drug-sales evidence on the private sector sits — so across that stretch private coverage rises whenever total coverage rises, whatever shape the total curve has. Mapping the reference posterior to unclipped fractions says what the data want once monotonicity is lifted: **T(2015) is at or below T(2005) in 2.2% of draws**, median ratio 1.17 ([summary_free_fractions.csv](summary_free_fractions.csv)). Removing the V would need either a u that stayed near 1 for a decade after 1995, against that evidence, or a total curve flat or falling over 2004–2015, which the data resist in 98% of draws.

So the remaining V follows from two defensible statements — every course is unnotified before notification begins, and the unnotified share was roughly constant over 2004–2015 — together with total coverage rising. What was indefensible in the reference was the *sum* of the two sectors dipping, and that is what arm 2 fixes.

## 3. Nothing moved where it was meant to

Notifications were the point: Notif_Ratio (1.30 against the data's 1.42) and Prev_to_Notif (2.75 against 2.25) both said the model's notifications after 2015 are too low and rise too slowly, and a total-coverage curve gives notifications a second reason to rise. In the event the two moved by at most 0.05, in both arms, and both slightly **away** from the data ([summary_targets.csv](summary_targets.csv)). As the README anticipated, that points at over-detection's trend or the private share series s(t) rather than at the shape of coverage.

![Each target's posterior predictive](fig_targets.png)

*Each target's posterior predictive in the two arms and exp 54 arm 3, with the data's 95% interval shaded. The three are near-identical on every panel.*

At the posterior median both arms give up about 1 of log-likelihood against the reference, spread over many targets rather than concentrated ([summary_terms.csv](summary_terms.csv)); arm 2 loses most on Mort_Ratio (−0.63), Mort_to_Prev (−0.33) and the previously treated share of notifications (−0.15), and gains on Prev_to_Inc (+0.21), Mort_Ratio_2005 (+0.18) and Prev_to_Notif (+0.14). That arm 2 nonetheless ties on the evidence, and nearly ties on the best fit, means its posterior is simply more spread out than the reference's: its median draw fits a little less well, its best draw as well, and its average over the prior the same. The log evidence is the statistic the arms are judged on, since all three share the likelihood.

## 4. Everything else is unchanged, but the posterior does move

- **Burden is within a few per cent** ([reruns.out](reruns.out)): arm 2's incidence in 2015 is 195 per 100,000 against the reference's 196, TB mortality in 2015 30 against 27. Notifications in 2024 are 110 against 119, the one visible difference — arm 2 runs a little less treatment overall.
- **The treatment fit is untouched** ([fig_shares_by_year.png](fig_shares_by_year.png)): WHO's four recorded shares by cohort year track as they did, and the true outcomes of a notified course are the same to within a percentage point in both arms.
- **The shared parameters move a little more under arm 2 than under arm 1, and not much** ([summary_shift.csv](summary_shift.csv), [summary_parameters.csv](summary_parameters.csv), [fig_parameters.png](fig_parameters.png)): over the 35 they share with the reference, arm 2's medians shift by 0.26 pooled SD on average and at most 0.78 (`r2024`, the unnotified share's 2024 ratio, 0.56 against 0.36; then `or_sector` 0.68 SD and `u_pre` 0.56), against arm 1's 0.18 and 0.61. Every other parameter of the natural history sits within half a pooled SD of the reference.
- **Arm 2's two seeds agree on 32 of 37 parameters, the reference's on 33** ([summary_agreement_2.csv](summary_agreement_2.csv), [summary_agreement_0.csv](summary_agreement_0.csv)), by exp 49's test: each seed's median inside the other's central 50%. Arm 2 disagrees on `k_latent` (7.72 against 3.36, a gap of 1.46 pooled SD), `inf_asy` (1.41), `or_sector` (1.03), `inf_non` (0.90) and `psi` (0.54); the reference on `x_u` (1.13), `omega` (1.10), `asy_sym` (0.94) and `sym_asy` (0.90). Arm 2's disagreements fall on the progression and latency parameters rather than on treatment, and its log evidence is less settled too: 1.12 between seeds, against the reference's 0.02. Section 6 takes this apart — it is a ridge the data do not resolve, it does not reach the predictions, and it is not excluding parameter space.

![Posterior trajectories](fig_trajectories.png)

*The standing six-panel figure: each arm's median and 95% band with exp 54 arm 3's median dashed, WHO's 95% bounds on every year, and each target's 95% interval in red.*

![True outcomes against WHO's recorded outcomes](fig_recorded.png)

*What happens to people starting notified treatment over 2019–2023, against what WHO records, for arm 2's posterior.*

## 5. The build and the checks

Both arms passed stage 0 ([checks.out](checks.out), [checks2.out](checks2.out)) and the coverage check ([coverage.out](coverage.out), [coverage_arm2.out](coverage_arm2.out)). The numbers bound what each change could have done.

| | arm 1 | arm 2 |
|---|---|---|
| Option off reproduces exp 54 arm 3 | to 1e-15 over 36 kept values | to 1e-15 |
| Knots exact, over 100,000 prior draws | 0.00 | 0.00 |
| Total coverage never falls | 0 of 5,000 draws fall, from 1980 | 0 of 5,000, from 2005 (before that the fading pre-1995 rate can still pull it down, in 2,893 of 5,000 prior draws; at the posterior median it rises) |
| Draws refused by the new map | none | none (θ positive and ≤ the total in all 5,000) |
| v14's relations between notified and unnotified | hold to 7e-16 | hold to 0.00 and 3e-16 |
| Deaths rule, 100,000 prior draws | holds in all | holds in all |
| Halving the step (standard 0.1%) | ≤ 0.049% | ≤ 0.048% |
| Coverage check | pass; `Prev_to_Notif` partial | **pass; `Prev_to_Notif` full** |

Two things are worth keeping from the checks:

- **Arm 2's implied prior on notified coverage is barely changed** by moving the knots onto the total: 0.16–0.95 with median 0.59, against the U(0.30, 0.95) it replaces, because u is small in most draws ([coverage_implied_arm2.out](coverage_implied_arm2.out)). The pre-registered trigger to widen the bound did not fire, and `Prev_to_Notif`'s prior predictive coverage returns to full (1.59–10.96, 22% of usable draws inside the interval), where arm 1 thinned it (2.07–13.07, 11%).
- **Arm 2's notified coverage is not quite monotone**, by at most 0.024% of its peak in one grid step and 1.665% peak to trough across the worst of 5,000 prior draws, where over-detection rises faster than the total. That is the intended behaviour — a larger share of notified courses going to people without TB — and too small to matter.

## 6. What the two seeds say about the calibration, and about plausible parameter space

Arm 2's two seeds disagree on 5 of 37 parameters and on 1.12 of log evidence. That raises two separate worries — that the posterior is not reproducible, and that the sampler is leaving out parts of the parameter space the data allow. The first is real but confined; the second is not supported ([convergence.out](convergence.out)).

**The disagreement does not reach the predictions.** Taking each seed's own median of every target's posterior predictive ([summary_predictive.csv](summary_predictive.csv)), the two seeds differ by a median of **1.3% of the value**, 0.02 of the pooled 95% width, with a worst case of 4.5%. The reference's two seeds differ by 1.5% and 0.04, with a worst case of 31% (hidden failure among apparent successes). So arm 2's predictions are reproduced at least as well as the adopted model's, and every target stays far inside its interval either way. What is not reproducible is a marginal median of a weakly identified parameter.

**The disagreement sits on a ridge.** `k_latent` and `inf_asy` correlate at **+0.94** in the pooled posterior, with `inf_non` at +0.48 ([summary_ridge.csv](summary_ridge.csv)); the seeds sit at different points along that ridge (`k_latent` 7.72 against 3.36) while *Progression within 1 year*, the target that constrains the combination, agrees between them to 2.3%. The data pin the combination and say little about position along it, and SMC's move kernel mixes slowly in exactly that direction: a 1.46 SD gap between two medians of 1,000 draws is what an effective sample size of order 1–3 would give, so the nominal count overstates the information in those directions by two to three orders of magnitude. The reference's four disagreements are the same kind — `asy_sym`/`sym_asy` is a known ridge, `omega` and `x_u` are near-prior.

**Nothing plausible is being excluded, on either of the two ways it could be.**

- **Not by the sampler.** Each seed's 95% interval for the five disagreeing parameters is 72–95% as wide as the pooled one, and each seed's median lies inside the other seed's 95% interval in all five. Neither seed is exploring a segment of the ridge; they cover the same region and place its centre differently.
- **Not by the prior bounds, for the ridge parameters.** `k_latent` puts 0.9% of its weight within 5% of its lower bound and 2.9% of its upper, against the 5% a posterior flat at the bound would give; `inf_asy`, `inf_non` and `or_sector` are the same ([summary_bounds.csv](summary_bounds.csv)). The ridge runs inside its box.

Two parameters do press a bound, and both are worth carrying forward rather than fixing here:

- **`tx_true_2010_frac`, 36% within 5% of 1.** This is the monotone constraint, imposed deliberately and already measured: 40% of the reference posterior would have total coverage fall after 2010. It is the one place where this experiment knowingly excludes parameter space the data prefer.
- **`f`, the share of clinical diagnoses that are not TB, 25% within 5% of its upper bound of 0.9 — in the reference too,** so it is a standing feature of the adopted model and not something arm 2 introduced. It is tempting to read it as the cause of the notification gap, since more over-detection is how the model makes notifications without treating more people. It is not: `f` correlates with Prev_to_Notif at only −0.22, and among the draws pressed against the bound Prev_to_Notif is 2.67 against 2.73 elsewhere, where the data want 2.25. Raising the ceiling would not buy the target.

**For the calibration proper.** Most of this parameter space is weakly identified by design: 19 of arm 2's 37 parameters keep more than 80% of their prior's width, and the median keeps 80%. Seventeen targets constrain combinations, not individual rates, so marginal summaries are largely prior echoes and seed-to-seed scatter in them is expected. Three habits follow, none of which needs the method changed:

- **Report combinations, not marginals, for parameters on a ridge,** and pool every seed before quoting any parameter. Reading `k_latent` from one seed is what produced the spurious 7.7 above.
- **Check bound proximity for every parameter**, as in part 3 above, so that a limit set by the prior is never mistaken for one set by the data.
- **Do not resolve model comparisons below about 1 nat of log evidence on one seed.** Arm 2's own seed gap is 1.12. Where a decision turns on less, run a third seed.

The method itself is left alone. Exp 49 already chose `moved=0.9999` by exactly this kind of test, and more samples or more moves cost run time linearly to sharpen marginals that the data do not determine. The place where the ridge genuinely matters is the next experiment, on the incidence definition and the asymptomatic → non-infectious rate: those are the ridge directions, and profiling them at fixed values — which that experiment already plans — is the right instrument, not a larger sample.

## What this says

The post-2015 dip in total treatment coverage was an artefact of adding three separately written schedules, and **it can be removed for free** — by naming the right quantity in the calibration rather than by changing the model. Arm 2 does that with the same number of parameters, the same best fit, the same evidence, every target still met, and total coverage rising in every posterior draw. Arm 1 shows that the price is in the other changes, not in the constraint: rewriting u(t) and the early coverage path as well costs 1.66 in log evidence and does not even deliver a monotone true-TB total.

Two findings survive beyond the choice of arm. The 1994–2005 dip in **private** coverage is not an artefact and should be expected to stay: it follows from every course being unnotified before notification begins. And the data push against monotone total coverage — 40% of the reference posterior would have it fall after 2010 — so the constraint is doing real work, and is a caution for any later change to the shape of treatment. That the fit barely notices means the likelihood is nearly flat in that direction, not that the data support the constraint.

Neither arm moved Notif_Ratio or Prev_to_Notif, so the model's notifications after 2015 remain too low and rise too slowly relative to prevalence. That is the next thing to look at, and it is not the shape of coverage.

**Arm 2's second seed changed the reading of its posterior, not the decision.** Read from seed 1 alone, arm 2 appeared to shift `k_latent` from the reference's 5.4 to 7.7; seed 2 puts it at 3.4, the pooled median is 5.3, and the apparent shift was Monte Carlo noise along the `k_latent`–`inf_asy` ridge. The same correction applies to the average shift across the shared parameters, 0.26 pooled SD rather than 0.31. The seeds do agree on what the model predicts, to 1.3% of each target's value, and neither the sampler nor the prior bounds are cutting the ridge short (section 6). What the second seed leaves is a limit on precision rather than a fault: below about 1 nat of log evidence, this calibration cannot separate two models on one seed.

## Files

- `exp55.py` — both arms' priors, installers and the maps from exp 54's parameters to their equivalents. The schedules themselves are in `tbode4`: arm 1 `coverage_total_t`, `u_single_t`, `v14_schedules(total=)`, `calib.total_coverage`; arm 2 `v14_schedules(total_true=)`, `calib.true_coverage`.
- `checks.py` → `checks.out`, `checks.obj`; `checks2.py` → `checks2.out`, `checks2.obj` — stage 0 for arms 1 and 2.
- `run.py coverage [arm]` → `coverage*.out`, `coverage*.csv`, `coverage*.obj`; `run.py implied` → `coverage_implied_arm2.out` — stage 1.
- `run.py smc` → `smc_seed1.obj` (arm 1), `smc_arm2_seed1.obj`, `smc_arm2_seed2.obj` — stage 2, run on Coiled through `coiled/` (jobs `tbsim-exp55-prod1-seed1-b1bb477`, `tbsim-exp55-arm2-arm2_seed1-561da0f` and `tbsim-exp55-arm2b-arm2_seed2-288cdf7`; their logs, and the expected startup memory-guard note, are in `coiled/logs/`).
- `analysis.py tables | reruns <arm> [n] | text | convergence | figures` → `summary*.csv`, `summary.out`, `reruns*.csv`, `reruns.out`, `convergence.out`, `fig_*.png`. `text` redraws the reruns' tables from the saved CSVs; `convergence` writes section 6's `summary_predictive.csv`, `summary_ridge.csv` and `summary_bounds.csv`.
