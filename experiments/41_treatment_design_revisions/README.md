# 41: Revising the treatment design after exp 40's solves

**Status:** design agreed (user, 2026-12-07): all three changes, with 3 as an interim target. Next: stage 0. Nothing has run except checks on exp 40's saved solves (Files).
**Track:** v4 (`v4/.venv`; tbsim `origin/v4` @ `a2ae583`, starsim `origin/v4` @ `0089ac0f`).
**Run on:** the laptop for the solves and cohort checks; zebra for the agents (as exp 35).

## Why this experiment

[Exp 40](../40_treatment_v12_build/SUMMARY.md) built the treatment model designed in [treatment_parameters_v12.docx](../40_treatment_v12_build/treatment_parameters_v12.docx) (v12) and checked it. In v12, a course is drawn onto a cure track (probability c = α e, with e = 0.95 a completed regimen's trial efficacy and α an adherence factor) or a fail track. Fail-track completers relapse (share σ), or fail: hidden failures (share κ of failures, recorded as successes, back to symptomatic TB) or recorded failures (a new course at once). The loss to follow-up hazard h(t) and the fail track's TB death rate μ_f(t) are solved in each draw so the model gives WHO's lost and died shares.

The code matches the closed form in every solver. Exp 40's stage 2, which solved h, μ_f and κ across the prior, found that parts of the design keep the calibration from using parts of the prior, or are in tension with the targets. This experiment collects the changes to v12, then reruns exp 40's checks with them. The revised design is [treatment_parameters_v13.docx](../../methods/treatment/treatment_parameters_v13.docx) (v13): change 1 is its decision 2(c), change 2 its decision 10, change 3 its decision 11. Exp 40 stopped after stage 2, and its agents check (stage 3) and timing check (stage 4) move here.

## Changes to v12

| # | Change | Status |
|---|---|---|
| 1 | Hidden failure: a prior on κ, with the evidence on η as a weak target | Agreed (user, 2026-12-07) |
| 2 | The deaths rule on treatment: judged for the person starting treatment, averaged over the tracks (rule A) | Agreed (user, 2026-12-07), subject to stage 1b's check |
| 3 | The previously treated shares: one broadened target, on the notifications share | Agreed for now, on the notifications share (user, 2026-12-07) |

### 1. A prior on κ, with η as a weak target

**v12 (decision 2(a)):** η, the hidden failures' share of recorded successes, is calibrated with prior U(0, 0.1). κ is solved from it in each draw: κ = η (1 − d − ℓ − F) ÷ ((1 − η) F), with F the share of starts failing at completion, d WHO's died share and ℓ its lost share. Draws with κ > 1 (more hidden failures than failures) get zero likelihood.

**What exp 40 found** ([kappa_check.out](kappa_check.out), from exp 40's 10,000 prior draws):

- **κ > 1 rules out draws where the targets fit.** The relapse-by-12-months target needs high α (rank correlation −0.94; exp 40). κ > 1 rejects 35% of all draws, 63% at α ≥ 0.85 and 72% at α ≥ 0.9.
- **At high α, most of η's prior is impossible.** The largest η with κ ≤ 1 has a median of 0.029 at α 0.9–0.95, against a prior up to 0.1. The uniform prior on η, cut at κ = 1, weights against high α, the region the relapse target favours. The excluded combinations are impossible, but the cut tilts the prior on α.
- **The data and the evidence on η agree.** Recorded failure is (1 − κ) F. With κ free, every draw can reach the recorded-failure target (F is at least 0.67% of starts, above the target's 95% interval of 0.27–0.90%). The κ that puts recorded failure at 0.54% then has a median of 0.87 (0.60–0.94) where relapse fits, and implies η of 0.038 (0.009–0.093). [relapse_hidden_failure_summary.md](../../methods/treatment/claude_science/relapse_hidden_failure_summary.md), section 1, estimates 0.037 (roughly 0.01–0.08).
- **So the joint tension is mostly an artefact.** Only 2.4% of draws meet both recorded failure and relapse with η drawn. With κ free, recorded failure is met through κ, and relapse (36.7% of draws) is the binding constraint.

**The change:**

- **κ ~ U(0, 1)**, calibrated, constant from 1995. This is v12's decision 2(b), without matching κ's prior to η's range: the recorded-failure target pins κ given α and σ.
- **η is an output**, hidden ÷ recorded successes over 2019–2023, recorded failure's window.
- **A weak target on η** (the broader of the two proposed; user, 2026-12-07), so the evidence on hidden failure still informs α (v12: with the recorded-failure target, η "is what separates α from recorded failure"). Beta(2.5, 60): median 3.5%, 95% interval 0.7–10.0%. This covers the summary's 1–8% and keeps v12's deliberate breadth up to 10%. The narrower Beta(3, 75) (0.8–9.1%) was considered and not chosen.
- **No draw is rejected for κ.** The only remaining rejection from the solves is μ_f < 0 (0.9% of draws in exp 40), where μ_0 alone gives more than WHO's died share.

**To watch in the calibration:**

- **The prior on κ isn't neutral either.** With recorded failure pinning κ ≈ 1 − 0.0054 ÷ F, a uniform κ gives more prior weight to small F (high α and σ). The relapse target, which sets α, and the η target should outweigh it. Check that α's posterior doesn't move when the η target is widened.
- **η at the upper end of its target**, which would point to σ's lower bound of 0.5 (v12, decision 3: with σ ≥ 0.5 and relapse at its median, η is at most about 6.5%).

**Code:** no change to `tbode4.solve_v12()`; call it with η = 0 to solve h and μ_f (as exp 40's `sweep.py` does), then use the drawn κ in `outcome_shares_v12()` and the course.

### 2. The deaths rule on treatment

Rule A below (user, 2026-12-07). v12's rule: TB death on treatment is no faster than untreated (μ_0 ≤ `sym_dead` and μ_0 + μ_f ≤ `sym_dead`; [deaths_on_treatment_note.md](../../methods/treatment/deaths_on_treatment_note.md)). Decision 1(b) is its soft version.

**What exp 40 found** ([kappa_check.out](kappa_check.out)):

- **Below `sym_dead` ≈ 0.2 in 2023, the rule can't give WHO's 3.9% died share at any treatment parameters.** It holds in 0% of draws with `sym_dead` ≤ 0.176 and 41% above 0.208. With every hazard on treatment at most `sym_dead`, deaths are at most about `sym_dead` × 2 months ≈ 2.5–3% at high c, plus 0.3% background.
- **It works against the targets:** it holds in 25% of draws at the lowest fifth of α and 1% at the highest. Among the 235 draws meeting both treatment targets, it holds in 1.3%, and the fail track's phase-1 hazard has a median of 2.15× `sym_dead`.
- **As a hard rule it would move natural history,** pushing the calibration towards higher `sym_dead` and lower α.

**The requirement** (user, 2026-12-07): treated TB must never have a higher death rate than untreated TB, or interventions that raise treatment coverage could raise deaths. Higher deaths on the fail track are acceptable if deaths are lower overall for people starting treatment, but cutting loss to follow-up must not harm people on the fail track.

**Notation:** a course has 3 phases of w = 2 months; the cure track has share c, the fail track 1 − c; μ_jk is the TB death hazard on track j in phase k; S_jk is the share of track j still on treatment at the start of phase k (S_j1 = 1); s(t) is `sym_dead` in the year the course starts.

**Rules compared** ([deaths_check.py](deaths_check.py), [deaths_check.out](deaths_check.out); exp 40's 9,912 prior draws with μ_f ≥ 0):

| Rule | Condition, at every knot | Holds | Where relapse fits |
|---|---|---|---|
| v12: each track and phase | μ_0 ≤ s and μ_0 + μ_f ≤ s (cure track: no TB death after month 2) | 7.4% | 0.7% |
| A: each phase, averaged over tracks | m̄_k ≤ s for k = 1, 2, 3, with m̄_k = (c S_cure,k μ_cure,k + (1 − c) S_fail,k μ_fail,k) ÷ (c S_cure,k + (1 − c) S_fail,k). Phase 1: μ_0 + (1 − c) μ_f ≤ s | 88.7% | 89.3% |
| B: each track and phase, with TB death on the cure track after month 2 | μ_jk ≤ s on both tracks in every phase | 100% with equal hazards on both tracks; 54% with the fail track r × the cure track | 100%; 46% |

- **A** compares treatment with no treatment for a person starting a course, whose track isn't known yet. Its failures are mostly at high u (median 0.92), where early deaths are already near `sym_dead`. Taking m̄_k at the start of each phase is the conservative choice: within a phase, the fail track's share falls as it dies faster.
- **Under A, people kept on the fail track spend longer at μ_f**, which exceeds s in 64–79% of draws where relapse fits (median μ_f ÷ s 1.20 in 1999, 1.70 in 2023). **But over 3 years their TB deaths barely change** ([ltfu_check.py](ltfu_check.py), [ltfu_check.out](ltfu_check.out)): with h halved, TB deaths per fail-track start move by −0.0003 to +0.0029, against 0.31–0.47, at two draws in 1999 and 2023 (Monte Carlo SE of the differences about 0.0015). A kept person's extra time at μ_f is offset by what follows completion: a relapsing state with no TB death, and recorded failures restarting at once. The simulation is rough (untreated TB has only TB death, background death and treatment at coverage 0.53), so stage 1b checks it properly.
- **B, as first proposed, gives both tracks the same hazards** (one hazard after month 2, solved from d), so a regimen with higher efficacy or adherence couldn't lower deaths on treatment. The user prefers the fail track to die more ([rule_b_check.py](rule_b_check.py), [rule_b_check.out](rule_b_check.out)):
  - **μ_0 × m on both tracks after month 2, μ_f on the fail track, μ_f(t) solved, m ~ U(0, 1):** feasible at every knot in 22% of draws, 9% where relapse fits. The rule fixes μ_0 + μ_f ≤ s, so the cure track must carry most of the deaths, and u × (1 + 2m) must fall in a narrow band.
  - **Fail track r times the cure track's hazard (μ_0(t) in phase 1, m μ_0(t) after), μ_0(t) solved, m ~ U(0, 1), r ~ U(1, 3):** feasible in 54%, 46% where relapse fits; 93% at m ≥ 0.8, 6% at m < 0.2; 79% at r < 1.4, 33% at r > 2.6. Under the per-track rule, deaths must be spread over the whole course, and the fail track can die at most about twice as fast as the cure track.
- **Either way, `sym_dead` needn't rise.**
- **Agreed: A** (user, 2026-12-07), with stage 1b's check. It meets the requirement for people starting treatment, lets the fail track die faster, and the rough check suggests cutting loss to follow-up doesn't raise fail-track deaths overall. B needs two more parameters and rejects about half the draws. If stage 1b finds that halving h raises fail-track deaths, switch to B's second form.
- **Recorded** as v13's decision 10 (e); (f) there is rule B.

### 3. One broadened target for the previously treated shares

**v12 (decisions 7 and 8):** two targets, the previously treated share of pulmonary notifications (15.5% in 2019, Beta(84, 460), 95% interval 12.6–18.7%) and of prevalent TB at 15+ (26.5%, 229 of 863 survey cases not on treatment, 95% interval 22.5–30.8%).

**What exp 40 found:** the model can't fit both. The prevalence share is 4–13% (at most 16%), and its odds ratio against the notifications share is at most 0.63, against the data's 2.0. Previously treated people return to symptomatic TB and are treated quickly, skipping the asymptomatic phase that makes up most of prevalence. The explanation and the fixes to try later are in [previously_treated_share_note.md](../../methods/treatment/previously_treated_share_note.md).

**The change, for now** (user, 2026-12-07): one target whose interval spans both, applied once. The user defers fixing the gap until drug resistance is added, which correlates treatment failure across a person's courses and may change both shares.

- **The target:** Beta(15.5, 59.5), mean 20.7%, 95% interval 12.4–30.5%, from the notifications share's lower bound to the prevalence share's upper bound.
- **Applied to the notifications share** (user, 2026-12-07). In exp 40's 1,000 runs, 81% of notifications shares fall within its interval, against 8% of prevalence shares. On the prevalence share it would push the calibration towards more failure and restarts, against the relapse and recorded-failure targets. The notifications share depends mainly on the treatment parameters; the prevalence share also on how long previously treated people stay undiagnosed, the part of the structure in question.
- **Outputs, not targets:** the prevalence share and the odds ratio, against 26.5% and 2.0.
- **The cost:** centred at 20.7%, the target favours a higher notifications share than WHO's 15.5% alone.

## Design

The plan, carrying over exp 40's remaining stages:

- **Stage 0, code:** the agreed changes in `tbode4.fastode_age`, `TBTreatV12` and the solves, with tests. Exp 40's tests still pass.
- **Stage 1, the solves across the prior:** exp 40's stage 2 rerun with the changes. Report: draws rejected, by reason; the treatment targets (recorded failure, relapse by 12 months, the η target) met jointly; the previously treated shares and their odds ratio from full runs.
- **Stage 1b, scenario check on the deaths rule** (laptop): at 5 feasible draws from stage 1 spanning μ_f ÷ `sym_dead` (and, under rule B, the cure track's share of deaths), from 2026:
  - **Scenarios:** coverage raised by a fifth; the loss-to-follow-up hazard h halved; α raised by 0.05; each against no change.
  - **Cohorts** (exp 40's stage 1 set-up, starts at a rate, followed 3 years with retreatment on): TB deaths per start, for all starts and separately for starts drawn onto the fail track, under h and h ÷ 2. The requirement: no scenario raises TB deaths per start, and halving h doesn't raise them on the fail track.
  - **Full runs** (`fastode_age`, monthly, to 2035): total TB deaths 2026–2035 in each scenario against no change; each must lower them.
  - Under rule A. If halving h raises TB deaths per fail-track start beyond noise, rerun under rule B's second form (fail track r times the cure track) and revisit the choice.
- **Stage 2, agents against `fastode_age`** (exp 40's stage 3, zebra): 3 sets from exp 37's posterior with treatment parameters from stage 1, chosen to spread over hidden failure and restarts.
  - **Arm A:** the model as specified.
  - **Arm B, a stress test:** κ and 1 − σ near their upper bounds and h raised, so that restarts, hidden failures and cures after loss to follow-up are frequent.
  - **Arm C, other starting states:** as A, with treatment also from asymptomatic TB (a tenth of symptomatic TB's rate), non-infectious TB (the same), recent latent infection (0.01 per year) and susceptible (0.001 per year). These are placeholder rates to check the return paths, not a model of screening.
  - **Runs:** weekly agents, 100,000 at the start, 20 reps per set and arm; `fastode_age` at weekly steps.
  - **Compare:** prevalence and ratios per prevalent case, as exp 35; the new outputs (recorded failure, relapse by 12 months, η, the two previously treated shares and their odds ratio); exp 40's pitfall checks. No course from a state without TB disease leads to a TB state, a TB death or a relapse. No course from asymptomatic TB leads to symptomatic TB. Only courses from asymptomatic or symptomatic TB are recorded as failed. Nobody previously treated returns to a never-treated state.
- **Stage 3, timing and step** (exp 40's stage 4, laptop): seconds per draw for `fastode_age` at monthly steps, against exp 37's model; the change in each target between monthly and weekly steps at stage 2's sets (CONVENTIONS.md 8 expects under 0.1%).

## Files

- [kappa_check.py](kappa_check.py): changes 1 and 2's evidence, from exp 40's saved solves. Also change 3's target, tested on exp 40's full runs. Output: [kappa_check.out](kappa_check.out), with per-draw values in `kappa_check.csv`.
- [deaths_check.py](deaths_check.py): change 2's rules compared on exp 40's draws (reads `kappa_check.csv`). Output: [deaths_check.out](deaths_check.out).
- [ltfu_check.py](ltfu_check.py): TB deaths among fail-track starts with loss to follow-up halved, under rule A (rough simulation). Output: [ltfu_check.out](ltfu_check.out).
- [rule_b_check.py](rule_b_check.py): rule B with the fail track dying faster, in two parameterisations. Output: [rule_b_check.out](rule_b_check.out).

## Not covered

As exp 40: calibration (the next experiment), retreatment outcomes, private-sector treatment, the 2017 switch to the daily regimen, and monthly agents.
