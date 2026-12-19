# 53: narrow priors in place of the solved and fixed treatment inputs

**Status:** run. Stages 0 and 1 pass (`checks.out`, `coverage_arm1.out`, `coverage_arm2.out`), and stage 2 is done (three SMC runs: one seed for arm 1, two for arm 2); findings in [SUMMARY.md](SUMMARY.md). Arm 2 is adopted (user, 2026-12-19), with two seeds.
**Track:** v4 (`v4/.venv`; tbsim `origin/v4` @ `1fa92cf`, starsim `origin/v4` @ `784457c8`, 4.0.0rc7), with the calibration code in `tbode4.calib` ([exp 52](../52_calibration_code/SUMMARY.md)).
**Run on:** the laptop for the build, its tests and the coverage check; Coiled for SMC.

## Why this experiment

Several treatment inputs are not calibrated. Two of them are **solved** each draw: the TB death rate on a failing course, μ_f, and the loss-to-follow-up rate, h, are chosen so that a course reproduces WHO's recorded died share (3.88%, the 1999–2023 mean, held constant) and lost share (a fitted curve, 0.21 in 1999 falling to 0.016 in 2023). Two more are **fixed** at a single value, acting as very narrow priors without saying so ([exp 51's prior review](../51_previously_treated_pre1995/prior_review.md), "Fixed inputs that act like narrow priors"): the clinically diagnosed shares of notifications (0.30 public, 0.65 private) and of unnotified private courses (x_u = 0.92). Trial efficacy (0.95) and r, the trial relapse rate anchoring the partial-cure curve (0.05), are fixed too but stay so, each duplicating a parameter already calibrated (below).

CONVENTIONS.md 9 records this as deliberate — they stay solved or fixed in the first calibration with v14's treatment, so that it adds fewer free parameters — and names the sign to move sooner: accepted draws piling up against the deaths rule's limit or against μ_f ≥ 0. [Exp 49](../49_smc_v14/SUMMARY.md) found slightly more mass near the deaths rule's limit than the effective prior (15.8% against 13.0% above 0.9). Weak, but pointing that way.

Calibrating these inputs also retires two open decisions rather than settling them (user, 2026-12-18):

- **The died share the solves reproduce.** Today a single number, 3.88%, must be hit exactly by every draw, so the choice between it and a recent window (2019–2023: 4.41%) sets μ_f for every draw and drives the rejections. With WHO's shares entering a likelihood instead, the data's sampling uncertainty is carried through rather than a point value imposed, and a draw that sits a little away from them is merely less likely rather than rejected.
- **The solves-twice bias.** Inverting the shares needs `bg`, the background death rate of people with symptomatic TB, which depends on their ages in the run, so a draw estimates it from the frozen start before running. Exp 49 found that solving once rather than twice moves relapse within 12 months by 0.3–0.6% at half the draws checked, and log-likelihoods by at most 0.12. With μ_f and h calibrated there is no inversion, so `bg` no longer sets them — though it is still an input to the run through the closed form's return shares (below), so the bias shrinks rather than vanishing.

## Questions

1. With μ_f and h calibrated against WHO's recorded outcomes rather than solved to reproduce them, does the model still fit every target, and do the parameters it shares with [exp 51](../51_previously_treated_pre1995/SUMMARY.md)'s arm 3 move?
2. Does freeing them relieve what the deaths rule and μ_f ≥ 0 were cutting off — in particular, does the posterior move into the region those rejections excluded, and does the burden before 2010 or the fall in mortality change? How hard do the data push μ_f against the rule's limit, now that this is a parameter (v) rather than a rejection rate?
3. The died share in the early years is no longer imposed but predicted. Does it fall towards WHO's early values (2.6% in 1999) as the heavy loss to follow-up of those years competes deaths away, or stay near the recent 4.4%?
4. Do narrow priors on the two remaining fixed treatment inputs — the sectors' odds ratio and x_u — change the fit or the posterior?

## Design

### The likelihood on WHO's outcomes

WHO's recorded outcomes for India (success, failed, died, lost, as shares of evaluated new and relapse cases; `tbode4/calib/data/outcomes_all_new.csv`, extracted in [exp 35](../35_treatment_outcomes/SUMMARY.md)) replace the present `recorded_failure` target. The model's shares come from the course's closed form (`tbode4.outcome_shares_v12`, which already returns all four). `relapse_12` and η stay as they are, since neither is a WHO outcome category.

**Four targets, not twenty-five.** Fitting every cohort year would put about 25 × 2,000 effective observations on treatment outcomes against the 16 other targets, so h's knots would be pinned almost entirely by WHO's lost series and the component would dominate the joint likelihood (user, 2026-12-18). Instead:

| Target | Data | Pins |
|---|---|---|
| All four shares, cohorts started 2019–2023 | Dirichlet, α = (1846.6, 10.8, 88.2, 54.4) for (success, failed, died, lost) | μ_f, c, and h's 2023 knot |
| Lost share, cohorts started 1999 | Beta(427.5, 1572.5), i.e. 21.37% | h's 1999 knot |
| Lost share, cohorts started 2003 | Beta(143.4, 1856.6), i.e. 7.17% | h's 2003 knot |
| Lost share, cohorts started 2014 | Beta(113.8, 1886.2), i.e. 5.69% | h's 2014 knot |

One source of information per knot of h, and nothing doubly determined.

- **The effective cohort is 2,000 a year** throughout (user, 2026-12-18). India's evaluated cohorts run to 1–2 million, so the data's own sampling error is a few parts in 10,000; 2,000 is the single stated assumption that model error, not sampling, limits how closely these shares can be matched. It is also what the target being replaced already assumes: `recorded_failure` is Beta(11, 2034), an effective cohort of 2,045, and the Dirichlet's failed marginal is Beta(10.8, 1989.2) — the same target to three decimal places.
- **The form.** A Dirichlet density in the model's four predicted shares generalises exactly the Beta densities the other share targets use, so the three lost-share targets slot into `tbode4.calib.targets`' existing `kind='beta'` machinery and only the Dirichlet is new. The shares over 2019–2023 are averaged unweighted on both sides, as `model.window` already does for `recorded_failure`, `relapse_12` and η.
- **All five years of 2019–2023,** COVID included (user, 2026-12-18). Dropping 2020–21 would put the died share at 4.15% rather than 4.41% and the lost share at 2.55% rather than 2.72%; excluding years because the model has no mechanism for them is the weaker move, and the Dirichlet's concentration already expresses that spread.
- **The knot years themselves, not windows around them,** for the lost-share targets (user, 2026-12-18). The lost share falls steeply early — 21.4% in 1999, 14.0% in 2001, 7.2% in 2003 — so a three-year mean is not the knot value it is meant to pin, and a window around 2003 would straddle WHO's change of reported case definition (smear-positive only through 2003, all new 2004–11, new and relapse after). These cohorts are large enough that single-year sampling noise is not the concern.

### What becomes calibrated

| Input | Now | Prior | Uniform? | Basis |
|---|---|---|---|---|
| μ_f, TB death on a failing course | Solved at five knot years to reproduce the died share | v ~ U(0, 1), with μ_f = v × its deaths-rule limit; one value, constant over time | Yes, in v | The limit is a closed form (below); no literature prior, and the Dirichlet's died share pins μ_f |
| h, loss to follow-up, 1999 knot | Solved to reproduce the lost share | Log-uniform 0.158–1.42 per year | **No**, log | The solved value, 0.473, ÷3 and ×3 |
| h, 2003 knot | Solved | Log-uniform 0.049–0.44 per year | **No**, log | The solved value, 0.147 |
| h, 2014 knot | Solved | Log-uniform 0.039–0.35 per year | **No**, log | The solved value, 0.117 |
| h, 2023 knot | Solved | Log-uniform 0.013–0.12 per year | **No**, log | The solved value, 0.0399 |
| Sector odds ratio of clinically diagnosed shares | Fixed at 0.30 public / 0.65 private, an odds ratio of 4.33 | U(3.5, 6.8), with the public share held at 0.30 | Yes | [private_share_and_clinical_dx.md](../../methods/treatment/claude_science/private_share_and_clinical_dx.md): an odds ratio of 3.5–6.8 between sectors, which the review suggested calibrating |
| x_u, clinically diagnosed share of unnotified private courses | Fixed at 0.92 | U(0.84, 1.0) | Yes | [private_sector_review.md](../../methods/treatment/claude_science/private_sector_review.md) via [exp 48](../48_true_tb_share_from_f/README.md): 0–16% of unnotified courses confirmed, so x_u 0.84–1 |

Rates take log scales because they span more than an order of magnitude, as `beta`, `inf_cle` and `inf_asy` already do in `nat_prior`. No monotonicity is imposed across h's knots: the lost-share targets impose the fall, and a constraint would cut the prior. The log-uniform widths are generous on purpose — the targets, not the priors, are meant to set h (below). Stage 1's coverage check confirms that none of them binds.

**μ_f is one constant, because only one window informs it.** The solve varies it today, but only slightly and not because the died data vary: it holds the died share at 3.88% in every knot year while the competing exits move, so μ_f has to be a little higher in 1999, when loss removes about a fifth of the cohort before it can die on treatment, than in 2023, when loss is negligible. At exp 51's best arm-3 draw the solved values span 0.559 (1999) to 0.497 (2023) per year — a 12% range over 25 years — so a single calibrated value gives up very little.

**μ_f is drawn as a fraction of its deaths-rule limit, so the rule holds by construction.** The rule (CONVENTIONS.md 9; v13 decision 10) is that the TB death hazard on treatment, averaged over the two tracks, never exceeds `sym_dead` in the year the course starts. Phase 1 binds in every draw: its track-average is μ_0 + (1 − c)μ_f, while phases 2 and 3 give π_k μ_f with π_k the fail track's share at the start of phase k, and π_3 < π_2 < 1 − c because the fail track dies faster in phase 1. `sym_dead` falls over time, so the binding year is 2024, and the whole rule reduces to

> μ_f ≤ sym_dead_2024 × (1 − u_mu) / (1 − c),   since μ_0 = u_mu × sym_dead_2024.

So μ_f is parameterised as v × that limit, with v ~ U(0, 1) — the same device as μ_0's own u_mu, and as `sym_dead_frac`, `tx_covg_2010_frac`, `r2019` and `r2024`. **No draw is then rejected by the deaths rule or for μ_f < 0**, where exp 51's arm 3 rejects some of each. It also turns exp 49's diagnostic into a parameter: how hard the data push against the limit is just the posterior on v, whose prior share above 0.9 is 10% by construction, so no effective-prior comparison is needed.

An absolute prior would not have worked. The limit is built from three calibrated quantities, so across the priors it runs 0.016 (2.5%), 0.399 (median), 2.87 (97.5%) per year — a 200-fold spread. A log-uniform(0.02, 1.5) prior on μ_f would have had 34% of its draws cut by the rule, and the effective prior would have been set by the truncation. The cost of the fraction form is that uniform-on-closeness-to-the-limit is itself a choice of shape, putting more weight near the limit than a truncated log-uniform would; neither has an evidence basis, and the Dirichlet's died share pins μ_f either way.

**h is almost entirely data-determined, so its priors only have to avoid binding.** Across 160 draws from exp 51's arm 3 posterior, the solved h is the same number at every knot to within about 1% (1999: 0.4734–0.4781; 2023: 0.0399–0.0403, 95% intervals), because it follows from WHO's lost share and the course length and barely at all from the other parameters. μ_f is not: its solved values span 0.033–0.855 per year (median 0.278), since it absorbs the rest given a died share held at 3.88%. Under this design the lost-share targets, at an effective cohort of 2,000, pin each h knot to about 4–9%, so the posterior's width will come from the data rather than from the ÷3–×3 priors above.

**Where the priors come from.** Both priors this experiment puts on a previously fixed input — the sector odds ratio and x_u — come from the evidence reviews in [methods/treatment/claude_science/](../../methods/treatment/claude_science/), as the table's last column records. μ_f and h have no literature prior: the reviews define them structurally ([deaths_on_treatment_note.md](../../methods/treatment/deaths_on_treatment_note.md)) and anchor them to WHO's outcome data rather than to trial or cohort estimates, which is what the likelihood above now does directly. Their priors are therefore containers — for μ_f, uniform on how close it sits to the deaths rule's limit; for h, log-uniform around the solved values — with the targets doing the work. Putting μ_f on an evidence footing would mean a new review of case fatality on treatment; it is not proposed, since the 2019–2023 Dirichlet pins the died share.

**Nothing outside treatment changes, including the TB death rate's trend.** `sym_dead`, the death rate of **untreated** symptomatic TB, falls linearly from a calibrated 1995 level to a 2024 level built as `sym_dead_1995 − frac × (sym_dead_1995 − 0.05)`, with `frac` calibrated. The 0.05 is not a parameter but the lower endpoint of that reparameterisation, which exists so that a fall is automatic and no draw is rejected. It does not bind: in exp 51's arm 3 posterior `frac` never exceeds 0.84 and `sym_dead_2024` has median 0.185 per year and a 95% interval of 0.119–0.270, with none of the posterior below 0.07. A prior on it would do nothing, so it is left alone, here and in exp 54 (user, 2026-12-18): exp 54 changes the shape of the fall between the two levels from linear to exponential, which leaves the 2024 level and its endpoint as they are. This experiment changes treatment parameters only.

**The sectors' clinically diagnosed shares are freed only through their ratio.** Over-detection depends on them only as x_k f, so scaling both shares and dividing the calibrated f by the same factor leaves every over-detection exactly unchanged: with f free, only the ratio between sectors is identified. Separate priors on x_pub and x_priv would therefore add one parameter that does nothing and one that does, and the review's own evidence is in that form — an odds ratio of 3.5–6.8, against 4.33 at the fixed values. The prior is on the odds ratio with x_pub held at 0.30, which corresponds to x_priv between 0.600 and 0.745. What it frees is the shape of over-detection over time, since the two sectors are mixed by the private share of notifications, which rises from zero in 2012 to about 0.33 — so this bears on Notif_Ratio, which exp 51 misses low (1.27 against 1.42). The level is left to f, which absorbs it.

**Two fixed inputs duplicate calibrated ones and stay fixed** (user, 2026-12-18); CONVENTIONS.md records both when the experiment is built.

- **Trial efficacy, 0.95.** It enters only through c = α × e, the share a completed course would cure, with adherence α ~ U(0.6, 0.95) calibrated — so e and α are perfectly confounded and a prior on e would only convolve with α's. The honest version of "calibrate trial efficacy" is a prior on c itself, or a wider α.
- **r, the trial relapse rate anchoring the partial-cure curve, 0.05.** This is not the model's relapse after treatment, which is set by c and σ and runs at 0.144 (0.081–0.234) of courses across exp 51's arm 3 posterior. r appears only in q(f) = (1 − expit(logit r − ψ ln f))/(1 − r), the chance of cure after stopping at a fraction f of the course relative to completing it (`tbode4.q_curve`), which is normalised so q(1) = 1; r is the relapse rate in the trial populations that curve was fitted to, and sets its shape. ψ sets the same shape and is already calibrated: over r's evidence range (1–5% from the 6-month trial arms — Fox 1981 4/422, Hong Kong 1989 8/166, Hong Kong 1984 control 4/75, so up to 0.10 allowing for uncertainty), q in phase 1 runs 0.389 to 0.139, which at fixed r = 0.05 needs ψ between 1.88 and 2.97 — inside ψ's existing prior, truncnorm(2.5, 0.3), whose 95% interval is 1.91–3.09. The data also speak to q only indirectly, since someone lost to follow-up is recorded as "lost" whether or not they were cured, so the new outcome targets say nothing about it. **ψ's prior is therefore left as it is too**, since it already spans everything r's uncertainty could do.

### What this design gives up, and what it buys back

**A lost-share target leaves that year's competing exits unchecked.** The recorded lost share is loss ÷ all evaluated outcomes, so a Beta density on it is the correct marginal of the multinomial; but the model's lost share in 1999 also depends on the died and failed rates then, which nothing in the likelihood constrains. The size of it is small — getting the died share wrong by about one percentage point against a lost share of 21% shifts h's knot by order 1% — and it is weaker than what the present design does, which imposes a died share of 3.88% in 1999 exactly, where WHO recorded 2.62%.

**The early died share becomes a posterior predictive check.** Holding μ_f at its 2023 value and recomputing the closed form at exp 51's best arm-3 draw gives a died share of 3.53% in 1999 against the 3.87% the solve imposes there and WHO's 2.62% — a constant μ_f predicts a *falling* died share back in time, because heavy loss to follow-up competes deaths away, which is the direction the data go. Still well above the data, but no longer imposed, and visible rather than absorbed. Fitting every cohort year would have consumed this as data; here it is reported across the posterior.

**h's knots will not be comparable with today's solved values.** The targets use WHO's raw yearly shares (21.37%, 7.17%, 5.69%) where the solve imposes exp 35's fitted piecewise-linear curve (20.62%, 6.92%, 5.58%), so h's posterior should sit slightly above the values it replaces.

### Where the model's outcome shares come from

The likelihood needs the split into success, failed, died and lost that a draw implies. Calibrating μ_f and h removes the inversion that produced those shares from the data; it does not remove the need to predict them. The prediction comes from the closed form, which solves the same competing exits the run's treatment compartments implement — cure, TB death, background death, loss, completion — exactly in continuous time for one cohort. Formula and run therefore agree, up to the ODE's step and up to `bg` being one average per year rather than each person's age-specific rate.

Reading the shares from the run instead, as CONVENTIONS.md 9 anticipates, would need two additions (and would not remove `bg` from the run's own inputs, below): an output for background deaths on treatment, which the run does not record (it records TB deaths on treatment by track, losses three ways, failures and completions), and cohort tracking, since WHO's shares are of people who *started* in a year while the run's flows are dated by the event and spread over about a year after each start. It would also inherit the solver's discretisation, which the formula does not.

**`bg` is still estimated before the run, and the solves-twice bias shrinks rather than disappears.** The closed form does not only produce targets: `solve()` also builds the shares of treated people who return to TB (`r_n`, `r_u`, `r_rel`, `d_u`), which `v14_schedules()` turns into the sim's inputs. `bg` is one of the competing exits in those shares, so it is needed before the run and must still come from the frozen start. What calibrating μ_f and h does remove is the inversion: `bg` no longer sets μ_f and h, so it can no longer propagate through them into deaths, prevalence and every target.

What remains should be small. At exp 51's best arm-3 draw the frozen-start estimate runs above the run's own `bg` by 3% in 1999 rising to 18% in 2023 (median 15% over all years), but `bg` acts only over a 6-month course: at 0.0047 per year it removes about 0.24% of a cohort, so a 15% error moves the predicted died share by about 0.035 percentage points, against an observed 4.41% and a Dirichlet standard error of about 0.43 points. Stage 0 measures this rather than assuming it, by running three posterior points with the frozen-start `bg` and with a second pass using the run's own (exp 46's `bg_given=`). If the second pass matters it can be adopted, at twice the per-draw cost.

CONVENTIONS.md 9 anticipates that "a run's died share then comes from its own deaths, and the estimate of background death above is no longer needed". That needs the run-based outcome counting set aside above, not just calibrated μ_f and h, so this experiment does not reach it and the convention's wording stands as written.

### What stays

- **The deaths rule** (CONVENTIONS.md 9; v13 decision 10) — TB death on treatment averaged over the two tracks never exceeds `sym_dead` — stays, unchanged and still enforced, but now by construction rather than by rejection, through μ_f's parameterisation above. Phases 2 and 3 are checked as well, as a regression test that they never bind.
- Everything else of exp 51's arm 3: the model, the other priors, the 16 remaining targets, `beta` log-uniform 2–60, and SMC at `ss.fitting.smc(samples=1000, moved=0.9999, max_moves=100)` through `tbode4.calib.run_smc`.

### Arms

| Arm | Changes from exp 51's arm 3 | Parameters |
|---|---|---|
| 1 | μ_f (as v) and h's four knots calibrated, with the Dirichlet and three lost-share targets in place of `recorded_failure` | 35 |
| 2 | Arm 1, plus narrow priors on the two remaining fixed treatment inputs: the sectors' odds ratio and x_u | 37 |

Exp 51's arm 3 (30 parameters) is the reference, already run; it is not rerun.

**Arms are not compared by log evidence here.** The likelihood changes — one target becomes four — so evidence is not comparable with exp 51's, and arm 2's is not comparable with arm 1's. The comparisons are: each target's posterior predictive against its interval, the shared parameters' posteriors, the burden trajectory against WHO's, and which parameters the data inform.

### Stages

0. **Build and checks** (laptop, `checks.py`, done; output in `checks.out`), before anything is calibrated:
   - the Dirichlet density against a closed-form check at known shares, and its failed marginal against the `recorded_failure` target it replaces;
   - the deaths rule holds in all three phases for every one of 100,000 prior draws, confirming that phase 1 in 2024 binds and that v's closed-form limit is exact;
   - a draw that only renames the solved values as parameters changes nothing, at three points from exp 51's arm 3 posterior;
   - step halving at the same points: 2-month against 1-month steps, largest relative difference over the targets (standard 0.1%);
   - what a second pass for `bg` would change at those points: the frozen-start estimate against the run's own, over every target;
   - `v4/tests/test_calib.py` extended to the new parameters and likelihood (63 tests).
1. **Coverage check** (laptop): 2,000 prior draws per arm; each target's data interval against the prior predictive spread (CONVENTIONS.md 8). This matters more than usual here, since the priors on μ_f and h are new.
2. **SMC** (Coiled): arms 1 and 2, one seed each, then a second seed for whichever is adopted, at `samples=1000, moved=0.9999, max_moves=100`. Budget agreed from `launch.py plan` before submitting.

   A smoke run (arm 1, seed 9, capped at 5,000 points, one `Standard_F32als_v7` spot VM with 32 workers) checked the whole path and measured the cost: 5,000 points, of which 1,412 needed a model run, in 123 s, or **2.79 worker-seconds per model run** against exp 51's 2.2-2.6 on the same hardware. Exp 51's runs took 319,000-355,000 points and 9-10 stages, so a production run here is about 3.5-4.5 hours.

## What is reported

- Each run's convergence, and the shared parameters' posteriors against exp 51's arm 3.
- Every target's posterior predictive against its interval, and WHO's four outcome shares **for every cohort year 1999–2023** against the model's — four of those years are targets and the rest are predictions. This includes the figure of true against recorded treatment outcomes that every calibration carries (CLAUDE.md, Conventions).
- μ_f, h and the died share the model implies, by year, against the solved values and against WHO's.
- The posterior on v, μ_f as a fraction of the deaths rule's limit, against its U(0, 1) prior, and the rejection rates that remain against exp 49's and exp 51's — the question of whether freeing these inputs opens up part of the parameter space.
- The standing trajectories figure (CLAUDE.md), drawn as in exps 49-51: prevalence 15+, incidence, TB mortality, reported notifications, treatment coverage and the
  previously treated share of prevalent TB 15+ over 1980-2041, each arm's median and 95% band, with exp 51 arm 3's medians, WHO's 95% bounds, the survey points and
  each target's 95% interval.
