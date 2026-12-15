# 46: v14's treatment model in the calibration ODE, its checks, and a prior coverage check

**Status:** run 2026-12-14; findings in [SUMMARY.md](SUMMARY.md).
**Track:** v4 (`v4/.venv`; tbsim `origin/v4` @ `1fa92cf`, starsim `origin/v4` @ `784457c8`, 4.0.0rc7).
**Run on:** the laptop, one core per run, at most 4 at once, workers replaced after every draw, with a memory guard (CLAUDE.md, Environment). On macOS the guard reads `memory_pressure`'s free share: psutil's "available", which exp 45's guard reads, is about 30% at idle on the laptop against `memory_pressure`'s 50%, so it stopped the first runs with nothing else running.

## Why this experiment

The treatment recalibration needs three things this repo doesn't have yet:

- **v14's treatment model in the calibration engine.** [treatment_parameters_v14.docx](../../methods/treatment/treatment_parameters_v14.docx) adds two things to v13's course (built as `tbode4.TBTreatV12`, exps 40–41):
  - **unnotified private treatment** (decision 13), a fudge factor with no course;
  - **over-detection by sector** (decision 14), which changes how notifications are read from treatment starts.

  The calibration engine is Starsim's ODE with single-year age groups aged by cohort, at 2-month steps ([exp 43](../43_starsim_ode_engine/SUMMARY.md); CONVENTIONS.md 8). Here it's called the cohort ODE.
- **A whole draw from the joint prior.** Exps 40–41 drew the treatment parameters on top of exp 37's posterior, which held the natural history and coverage fixed. A calibration draws all of them at once. Each draw must also solve h(t) and μ_f(t) (below), apply the deaths rule, and compute every target.
- **A coverage check** (the prior predictive check). Draw from the prior, run the model, and ask whether each target's data lie within the spread of the model's values. A target outside that spread means a calibration can't fit it, so the prior or the model must change first. That check is cheap; a failed calibration isn't.

[private_sector_notes.md](../../methods/treatment/private_sector_notes.md) asks for "a quick test at the central priors" first: how far unnotified treatment moves the previously treated share of notifications. Stage 2 answers that across the prior instead: the share against u and ζ, among draws that fit the other targets.

## The model

### v13's course (unchanged)

People with symptomatic TB start notified treatment at θ(t) = −ln(1 − cov(t)). cov(t), the annual notified coverage, is 0 to the end of 1994, then linear to cov(2010) and to cov(2024), and constant after.

- **The two tracks.** A course is drawn at its start onto the cure track (probability c = α e, with e = 0.95) or the fail track. It runs three phases of 2 months.
- **Exits on treatment:**
  - TB death at μ_0 in phase 1 on both tracks;
  - TB death at μ_f(t) on the fail track in every phase;
  - loss to follow-up at h(t), after which a share q_k of the cure track is cured.
- **Completing the fail track.** A share σ relapses through `relapsing` (half-life calibrated). Of the rest, a share κ are hidden failures, who return to symptomatic TB; the others are recorded failures, who restart at once.
- **Solved quantities.** h(t) and μ_f(t) are solved so that every course gives WHO's died share (3.9%) and lost share ℓ(t) exactly.
- **Tracking previous treatment.** `TBTreatV12` keeps it as a stratification, `tx_history`.

### New in v14

- **Unnotified private treatment** (decision 13; one transition, from symptomatic TB only):
  - **Starts:** at rate P(t) (1 + od(t)) θ(t), with P = u/(1 − u). These starts aren't notified. So there are P unnotified courses per reported first notified start. Reported notifications also include restarts after recorded failure, which don't come from θ (0.4–0.8% of notified starts at stage 1's sets in 2019), so unnotified courses per reported notification are P × (first starts ÷ all starts), slightly below P; left as it is, being far smaller than P's uncertainty (user, 2026-12-14).
  - **u(t)**, the unnotified share of courses, as the review defines it:
    - u_pre for 1995–2015;
    - linear from 2015 to u_2019 = u_pre × (u_2019 ÷ u_pre);
    - linear to u_2024 = u_2019 × (u_2024 ÷ u_2019) in 2024;
    - constant after.
  - **Outcome, at once:** a share r_u(t) goes to `relapsing_unnotified` and returns to symptomatic TB at the relapse rate, as notified relapses do from `relapsing`; the rest are cured, to `treated`. Both outcomes move people to previously treated. `relapsing_unnotified` is a state of its own only so that these returns can be counted apart (below); with all of them counted, the model is the same as one with a single relapsing state.
  - **Who can start it:** anyone with symptomatic TB, previously treated or not, at the same rate.
  - **Returns in incidence:** incidence (CONVENTIONS.md 5) counts the first entry to asymptomatic TB per episode plus relapses. Returns after unnotified treatment lump together what on a notified course would be relapses (counted) and failures or losses not cured (not counted), so incidence counts a share w of them, calibrated with prior U(0, 1): anywhere from none to all (user, 2026-12-14). w changes no dynamics, only the incidence in Prev_to_inc, Mort_to_inc and Inc_ratio.
  - **r_u(t) = r_n(t) + ζ (1 − r_n(t)).** r_n is the share of notified courses starting in year t that return to TB: fail-track completers, plus losses to follow-up not cured. It's computed from the course's closed form (`outcome_shares_v12()`) at each year's h, μ_f and background death rate.
- **Over-detection by sector** (decision 14): od_k = x_k f/(1 − x_k f), with x_pub = 0.30 and x_priv = 0.65.
  - **Combined:** 1/(1 + od(t)) = (1 − s(t))/(1 + od_pub) + s(t)/(1 + od_priv).
  - **s(t):** the private share of notifications, a logistic curve from May 2012 (K = 0.330, r = 0.595, t_0 = 2016.3).
  - **Where it enters:** reported notifications = (1 + od(t)) × notified starts, step by step; and the factor 1 + od(t) in the unnotified start rate.
  - **What it replaces:** `over_detection` and its prior.

**How it's built:**

- **The unnotified transition** is an option of `TBTreatV12` (`tx_unnotified=` its rate, `r_unnotified=` its share to `relapsing_unnotified`, which it adds with the return transition `relapse_unnotified`), off by default, so v13's model is unchanged. Both incidence counts (`Incidence` for agents, `ode_incidence()` and the run's own for the ODE) include the returns and also give them on their own.
- **The new functions** go in a new module, `tbode4/private.py`: s(t), od(t), u(t), r_n(t), and the time series for both solvers.
- **The rates as time series:** the unnotified rate is built on the same time grid as θ(t), and r_u(t) on a yearly grid. Starsim reads both at mid-step.

### Background death on treatment, before the run (not new in v14)

This is needed to calibrate the course with death and loss to follow-up on treatment at all, whatever the private sector does. It is new here only because this is the first calibration draw to include them.

- **Why it's needed.** μ_f(t) and h(t) are solved, not calibrated: their values are set before the run so that every course gives WHO's died and lost shares exactly (decision 1(a)). WHO's "died" counts every cause, so the solve must allow for the background deaths the run will produce on treatment. Those depend on the ages of the people starting treatment, which only the run gives.
- **Why it didn't arise before.** The calibrations so far (exps 24–37) used exp 23's course, which matches nothing to WHO's outcomes. Exps 35, 40 and 41 matched the died share, but at fixed posterior draws, reading b(t), the background death rate of people starting treatment, from runs that had already happened.
- **The estimate** (user, 2026-12-14): b(t) is the frozen start's rate of symptomatic TB by sex and single year of age, times the population by sex and age in year t, weighted by WPP's death rates in year t. The population comes from one run of the demography without TB, the same for every draw, computed once. It adds no measurable time per draw.
- **Stage 1 checks it** against the run's own b(t), on the died share the run actually gives (rule: within 0.05 points of the solved share) and on every target. Two alternatives are compared:
  - **the frozen start's distribution of symptomatic TB by age, unchanged:** simpler, but the population ages over the run;
  - **two passes** (solve, run, re-solve with the run's b, run again): exact, at twice the run time.
- **Later** (user, 2026-12-14): calibrate μ_f, h and the other solved or fixed treatment inputs, with informed priors, and fit the died and lost shares with a likelihood (decision 1(b)). Each run's died share then comes from its own deaths on treatment, and no estimate is needed. They stay solved for now so that the first calibration adds fewer free parameters. A sign to move sooner: accepted draws piling up against the deaths rule's limit or against μ_f ≥ 0.

## Parameters

30 in all: exp 37's 21, minus four, plus thirteen.

**Natural history and its trends** (17): exp 37's priors, unchanged. They are `beta`, `trans_asymp`, π, the latent and disease rates, φ, `sym_dead_1995`, `sym_dead_frac`, cov(2024) U(0.30, 0.95) and cov(2010) ÷ cov(2024) U(0, 1).

**Dropped:** `efficacy_1995`, `efficacy_frac`, `p_relapse` (replaced by α, e and σ) and `over_detection` (replaced by f).

**Treatment** (12; v14, section A), and w:

| Parameter | Prior | What it is |
|---|---|---|
| α | U(0.6, 0.95) | Adherence factor: c = α × 0.95 |
| σ | U(0.5, 0.9) | Relapse share of fail-track completers |
| κ | U(0, 1) | Share of the remaining fail-track completers whose failure isn't recorded (hidden failures) |
| ψ | Normal(2.5, 0.3), truncated at 0 | Slope of cure after loss to follow-up, q(f) |
| Relapse half-life | U(2.5, 7.5) months | Time from completion to relapse |
| ω | U(0, 1) | `rr_reinfection_treat` = π + ω (1 − π) |
| u_μ (the document's u) | U(0, 1) | μ_0 = u_μ × `sym_dead`(2024) |
| f | U(0, 0.9) | Share of clinical diagnoses that aren't TB |
| u_pre | Beta(18.5, 15) | Unnotified share of courses, 1995–2015 |
| u_2019 ÷ u_pre | U(0.25, 0.7) | Its fall to 2019 |
| u_2024 ÷ u_2019 | U(0, 1) | Its fall to 2024 |
| ζ | Beta(2.5, 15) | Excess return to TB after unnotified treatment |
| w | U(0, 1) | Share of returns after unnotified treatment counted as incidence (not in v14; user, 2026-12-14) |

**Solved in each draw:** h and μ_f at the knots 1999, 2003, 2014, 2023 and 2024 (WHO's ℓ(t) knots, and `sym_dead`'s last). They are linear between knots and constant outside. `tbode4.solve_v13()` does the solve.

**Rejected draws** (zero likelihood):

- μ_f < 0 at any knot;
- the deaths rule broken at any knot (the TB death hazard on treatment, averaged over the tracks, above `sym_dead` in any phase; `tb_death_on_treatment()`);
- no untreated equilibrium;
- TB extinct.

## Targets

**Exp 37's ten,** two of them changed:

- **Prev_to_Notif** takes WHO's other previously treated cases into its notifications (decision 9): 2.5619 × 1,682,410/1,911,812 = 2.2545 years, log-Normal σ = 0.1247 (95% interval 1.77–2.88).
- **The model's notifications in it** are notified starts (restarts after recorded failure included) × (1 + od(t)).

**Five new ones:**

| Target | Data | Likelihood | Its 95% interval | Model counterpart |
|---|---|---|---|---|
| Notif_Ratio | 1.42 | log-Normal, σ = 0.10 | 1.17–1.73 | Reported notifications, 2024 ÷ 2015 |
| Recorded failure: the share of notified courses that WHO records as "treatment failed" (WHO's outcome data, all new cases, mean of 2019–2023) | 0.54% | Beta(11, 2034) | 0.27–0.90% | Fail-track completers who don't relapse and whose failure is found, (1 − κ) F, as a share of starts; courses started 2019–2023 (closed form). F is the share of starts completing the fail track and failing rather than relapsing |
| Relapse by 12 months | 6.8% (median) | Beta(6, 78) | 2.7–13.5% | Among true cures, courses 2019–2023 (closed form) |
| η, hidden failure: the share of courses WHO records as successes (cured or completed) that actually failed, still culture-positive at the end (programme and research cohorts) | 3.5% (median) | Beta(2.5, 60) | 0.7–10.0% | Fail-track completers whose failure isn't found, κ F, ÷ recorded successes; courses started 2019–2023 (closed form; the run's value as a check). They return to symptomatic TB and are treated again at the coverage rate |
| Previously treated share of notifications | 15.5% | Beta(84, 460) | 12.5–18.6% | Notified starts by previously treated people ÷ all notified starts, 2019 (from the run) |

**WHO's died and lost shares are not in this table:** they are matched exactly rather than fitted with a likelihood. μ_f(t) and h(t) are solved in each draw so that every course gives the died share (3.9%, constant) and the lost share ℓ(t) (19.5% to 1999, 6.8% in 2003, 5.6% in 2014, 1.9% from 2023, linear between) (decision 1(a)). Fitting them with a likelihood instead is for later (decision 1(b)). Treatment success needs no target of its own: with died and lost matched, success and recorded failure carry the same information.

**The previously treated share's likelihood** is Beta(84, 460), WHO's 15.5% (user, 2026-12-08, confirmed 2026-12-14; v14, decision 11). The broadened Beta(15.5, 59.5) used in exps 40–41 is reported for comparison.

**Outputs, not targets:**

- the previously treated share of prevalent TB (15+, 1 January 2020; data 26.5%) and its odds ratio against the notifications share;
- the previously treated share of notifications × q, a recording probability, for q from 0.4 to 0.9 (decision 15);
- the run's died share;
- P(t), od(t) and r_u(t);
- unnotified courses ÷ all courses for people with TB.

## Design

### Stage 0: build and unit tests

These go in `v4/tests/test_treat_v14.py`.

- **Over-detection:** s(t) and od(t) reproduce the notes' values. s is 0.107, 0.283 and 0.327 in 2015, 2019 and 2024. At f = 0.6, od is 0.22, 0.25, 0.32 and 0.33 in 2010, 2015, 2019 and 2024.
- **r_n:** it equals the course's closed-form shares (fail-track completers + lost − lost and cured). It also equals what a cohort of starts gives in v4's ODE.
- **The unnotified transition, in a cohort with only treatment** (v4's ODE, weekly; agents, 200,000):
  - unnotified starts ÷ notified starts equal the rates' ratio;
  - entries to `relapsing_unnotified` from it ÷ its starts equal r_u;
  - `relapsing_unnotified` decays at the relapse rate, every entrant returns, and both incidence counts give the returns apart, agents step by step as the transition;
  - everyone it moves is previously treated;
  - it's absent from notifications.
- **Off by default:** `v4/tests/` all pass, so v13's model is unchanged.

### Stage 1: checks in the whole model, at three sets

The three sets are exp 41's stage 2 sets 0–2, which meet all three treatment targets. Each keeps its natural history, coverage and v13 treatment parameters, with exp 41's `over_detection` replaced by f = 0.6. The new parameters are at their prior centres: u_pre 0.55, u_2019 ÷ u_pre 0.475, u_2024 ÷ u_2019 0.5, ζ 0.13.

Each set runs whole, as a calibration draw would: the frozen start, the solves, then 1950–2041.

1. **v13 is unchanged:** with u_pre = 0 and over-detection fixed, the v14 draw equals the v13 model's run (`TBTreatV12` without the option), every target to 1e-12.
2. **Flows, step by step:**
   - unnotified starts ÷ notified starts = P(t)(1 + od(t)) at mid-step;
   - entries to `relapsing_unnotified` ÷ unnotified starts = r_u(t);
   - reported notifications ÷ notified starts = 1 + od(t).
3. **Step halving.** Every target at 2-month and monthly steps, with one RK4 substep. If the error is first order in the step, 2-month steps are about twice that difference from exact; the standard is 0.1% from exact. Half-month steps were dropped: a draw peaks at 4 GB there, against 2.4 GB monthly, too much for the laptop's memory margin.
4. **Background death:** b(t) estimated before the run against the run's own; the died share the run gives, against the solved share; and two passes against one, on every target.
5. **Run time** per whole draw (median of 5), against exp 43's 0.50 s.
6. **The separate return state changes nothing:** every arm against the same runs with returns through `relapsing` (`stage1_runs_one_state.obj`), counting all returns (w = 1), every target and prevalence step by step to 1e-9. Also how far w moves the incidence targets (w = 0 against w = 1).

Stage 1's sets count all returns (w = 1).

Agents aren't run here. The new transition is a plain rate with a branch, of the kinds agents already match (exps 35, 41, 42). Stage 0 checks it in an agent cohort, and the plan's agents check at the new posterior covers it in the whole model.

### Stage 2: the coverage check

- **The draws,** in two arms, each a whole draw as above. A draw whose force of infection × step exceeds 0.5 is rerun at four RK4 substeps (CONVENTIONS.md 8).
  - **Prior:** 4,000 draws from the joint prior (uniform on the unit cube, mapped to each prior). This is the coverage check proper, target by target.
  - **Anchored:** 2,000 draws taking the natural history and coverage from exp 37's posterior (both seeds' 400 resampled draws) and the 12 treatment parameters and w from their prior. With 15 targets in 30 parameters, joint coverage under the full prior is near zero at any affordable number of draws (a trial of 24 had none inside every burden target). This arm asks whether v14's treatment can meet its targets together with exp 37's fit to the other targets, and how far it moves that fit.
- **Reported:**
  - **Rejections,** by reason.
  - **For each target,** among usable draws: the prior predictive distribution (5th, 25th, 50th, 75th and 95th percentiles), where the data fall in it, and the share of draws inside the data's 95% interval.
  - **Joint coverage:** the share of usable draws inside every target's 95% interval; also all but one, and which target fails most often then.
  - **Parameters at the edges:** for draws meeting each hard-to-reach target, how far each parameter's distribution moves from its prior. A parameter piled at one bound suggests the prior is too narrow there.
  - **The previously treated share of notifications** against u_pre, ζ and ω, among draws meeting the other treatment targets; raw and × q.
  - **Figures:** each target's prior predictive distribution against the data, and the previously treated share against u_pre.
- **Covered** means each target's data lie inside the 5–95% range of the prior predictive distribution, and some draws are inside every target's interval at once. A target outside is reported with its likely cause: the prior, the model, or the observation model.

## Files

- `run.py`: the stages (`stage1`, `stage2 prior|anchored`, `summary2 prior|anchored`), and the draw (`draw()`), which the calibration will reuse.
- `v4/tbode4/private.py`: the new functions.
- `v4/tests/test_treat_v14.py`: stage 0's tests.
- Outputs: `stage1_runs.obj`, `stage1_runs_one_state.obj` (stage 1's runs with one relapsing state, the reference for check 6), `stage1_step_halving.csv`, `stage1_summary.out`; for each arm, `stage2_<arm>.obj` (every draw's parameters, targets, solves, checks and status), `stage2_<arm>_draws.csv`, `_status.csv`, `_coverage.csv`, `_summary.out`, `_coverage.png`, `_notif_pt.png`; `demography_pop.obj` (population by age without TB); logs and `versions.json`.
