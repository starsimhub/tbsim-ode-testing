# 40: Building the reparameterised treatment model

**Status:** stages 0 (code), 1 (the course on its own) and 2 (the solves across the prior) run; see [SUMMARY.md](SUMMARY.md). Stage 3 (agents) next.
**Track:** v4 (`v4/.venv`; tbsim `origin/v4` @ `a2ae583`, starsim `origin/v4` @ `0089ac0f`).
**Run on:** the laptop for the code, cohort checks and the prior sweep; zebra for the agents (as exp 35).

## Why this experiment

**The treatment model now** is exp 35's ([SUMMARY](../35_treatment_outcomes/SUMMARY.md); CONVENTIONS.md 9). A course is drawn at its start onto a cure track or a fail track, runs in three 2-month phases, and has death and loss-to-follow-up (LTFU) hazards by phase, with partial cure for people lost from the cure track. Overall cure among people starting treatment is the calibrated efficacy s(t), and the cure-track share c is carved out of it so that WHO's died and lost shares match. Calibrated efficacy is low (0.35–0.85, against reported success near 0.9), because the fail track stands in for every way treatment doesn't work.

**The agreed design** ([treatment_parameters_v12.docx](../../methods/treatment/treatment_parameters_v12.docx), decisions 1–9, user, 2026-12-04) reparameterises this:

- **Efficacy is built from parts:** c = α × e, with e = 0.95 the trial efficacy of a completed regimen and α an adherence factor, both constant from 1995.
- **What happens after completing a fail-track course is split:**
  - relapse, with share σ, after an exponential delay (half-life 2.5–4.5 months);
  - hidden failure, with share (1 − σ)κ: recorded as completed, so a success in WHO's data, and back to symptomatic TB;
  - recorded failure, with share (1 − σ)(1 − κ): starts a new course at once.
- **Completing the cure track** is a durable cure, with no relapse.
- **Previous treatment is remembered:** every TB state has a previously treated copy, so the model can be compared with the share of notifications and of prevalent TB that have been treated before.
- **New targets:** recorded failure, relapse by 12 months among true cures, and the two previously treated shares. Prev_to_Notif's notifications gain WHO's other previously treated cases.

This experiment builds the model and checks it. Calibrating it is the next experiment (user, 2026-12-04: build, then calibrate).

## Question

1. **Is the design implemented correctly?**
   - Do a course's outcome shares in `fastode_age` match the closed-form equations (v12, "Outcome equations")?
   - Do v4's agents match `fastode_age`, at weekly steps, on the main outputs and the new ones?
2. **Can the solved quantities be solved across the prior?** For what share of prior draws are h(t), μ_f(t) and κ feasible (κ ≤ 1, hazards ≥ 0), and how often does the deaths rule fail (μ_0 ≤ `sym_dead` and μ_0 + μ_f ≤ `sym_dead`; [deaths_on_treatment_note.md](../../methods/treatment/deaths_on_treatment_note.md))? This decides whether the calibration needs decision 1(b)'s soft version of the rule.
3. **What does a draw cost?** v12 estimated about 1.5 s, against 1.1 s now.

## The model

The full specification is v12's (the diagram, the parameter table and the outcome equations). In brief, for a course started from symptomatic TB:

| Step | What happens | Rate or share |
|---|---|---|
| Start | Track drawn: cure with probability c = α e, fail otherwise | Starts at θ(t) = −ln(1 − cov(t)) |
| Phase 1 (months 0–2) | TB death on both tracks; background death; LTFU | μ_0 (cure track), μ_0 + μ_f(t) (fail track); b (WPP); h(t) |
| Phases 2–3 | TB death on the fail track only; background death; LTFU | μ_f(t); b; h(t) |
| LTFU in phase k | Cure track: cured with probability q_k, otherwise back to symptomatic TB. Fail track: back | q_k = q(f) averaged over phase k, with slope ψ (0.22 / 0.79 / 0.97 at ψ = 2.5) |
| Complete, cure track | Durably cured, to `treated` | |
| Complete, fail track | Relapse σ, to `relapsing`, then symptomatic TB; hidden failure (1 − σ)κ, to symptomatic TB; recorded failure (1 − σ)(1 − κ), a new course at once | `relapsing` → symptomatic TB at ln 2 ÷ half-life |

**Unchanged from exp 35:** natural history pauses on treatment; nobody on treatment transmits or is reinfected, nor while relapsing; every start is a notification; relapses count in incidence (CONVENTIONS.md 5).

### Courses from other starting states

Only symptomatic TB starts treatment in this experiment, but the machinery must allow courses from any state, e.g. false positives among people without TB (user, 2026-12-04). **The rule: a course never moves anyone to a worse state than the one it started from.** Every outcome other than a cure or a death returns the person to their starting state, now as previously treated. Exp 35 built this for its model in `TBTreat` (CONVENTIONS.md 9), with a set of course states for each starting state. This experiment extends it to v12's outcomes, and adds it to `fastode_age`:

| Starting state | Tracks | Loss to follow-up | Completing | Relapse | TB death on treatment |
|---|---|---|---|---|---|
| Symptomatic TB | Cure (c), fail | Cure track: cured with q_k, else back; fail track: back | Cure track: to `treated`. Fail track: relapse σ, hidden failure (1 − σ)κ, recorded failure (1 − σ)(1 − κ), a new course from symptomatic TB | To symptomatic TB, after the delay | μ_0, μ_f(t) |
| Asymptomatic TB | As symptomatic | As symptomatic, back to the starting state | As symptomatic, with hidden failures back to the starting state and recorded failures a new course from it | **To asymptomatic TB**, through a relapsing state of its own | None unless given (exp 35) |
| Non-infectious TB | Cure track only | Cured with q_k, else back | To `treated` | None | None unless given |
| Recent or remote latent infection | Cure track only | Cured with q_k, else back | To `treated` | None | None |
| No TB (susceptible, cleared, recovered, treated) | Cure track only, with nothing to cure | Back | Back to the starting state | None | None |

- **Relapse changes from exp 35.** There, a cure from any TB-disease state could relapse to symptomatic TB through the one `relapsing` state, which would make someone treated from asymptomatic TB worse off. With v12, relapse comes from the fail track, and each starting state with TB disease gets its own relapsing state, returning to it.
- **Non-infectious TB and latent infection: everyone on the cure track** (user, 2026-12-04). With few bacilli, a completed course cures; only loss to follow-up (cured with q_k) or death on treatment leaves them uncured. The cure-track share is a parameter by starting state, 1 for these by default. This replaces exp 35's separate clearance track for latent infection, with its probability e.
- **Recorded outcomes, as WHO's categories:** every course is recorded as died (any death on treatment), lost (any loss to follow-up, cured or not), failed, or otherwise a success. **Only courses from asymptomatic or symptomatic TB can be recorded as failed**, by the recorded-failure branch of the fail track. Every other course that isn't lost and doesn't end in death is a success, so people without TB disease never count towards the failure target. The model's died, lost and failed shares, and the recorded-failure target, are taken over all starts. Relapse by 12 months is taken over courses from asymptomatic or symptomatic TB, as in the cohorts behind its target.
- **The solves** use courses from symptomatic TB, the only starting state here. Once other starting states are used, WHO's shares should be matched over all starts, and the solves revisited.
- **Back to the starting state, not to `treated`:** for a state without TB, `treated` would give protection against reinfection (π) the person hasn't earned (exp 35).
- **Counted:** every course is a notification and counts as previous treatment, as a false positive's would.
- **Other starting states** take the same h, and μ_0 only if given, unless given their own.

### Previous treatment, and the solved quantities

**Previous treatment (decision 6(a)):** a previously treated copy of every state someone can return to: the 8 TB states (recent and remote latent infection, cleared, recovered, the two non-infectious states, asymptomatic and symptomatic TB), and susceptible, for courses without TB. `treated` and the relapsing states are previously treated already. `treated` stays a state of its own, though it behaves exactly as recovered or cleared with previous treatment: all three only face reinfection, at π. Keeping it lets reinfection risk after treatment differ later (`rr_reinfection_treat`), and counts cures by treatment directly. Every exit from a course lands in a previously treated state, so the course compartments themselves need no copy. In `fastode_age`, a starting state's course compartments exist only if it is in `tx_from`, so the default costs nothing extra. A counter splits treatment starts by previous treatment. Before 1995 nobody is treated, so the copies start empty.

**Solved in each draw** (v12, section B of the parameters), from the draw's other parameters and the background death rate of the people starting treatment (from the run, as exp 35):

- **h(t)** so the lost share is WHO's ℓ(t) (knots at 1999, 2003, 2014 and 2023);
- **μ_f(t)** so the died share (TB and background) is d = 3.9%;
- **κ** from η, the hidden failures' share of recorded successes: κ = η (1 − d − ℓ − F) ÷ ((1 − η) F), with F the share of courses failing at completion. Draws with κ > 1 get zero likelihood (decision 2).

### Parameters

| Symbol (code) | Definition | Here |
|---|---|---|
| α | Adherence factor; c = α e | Calibrated, U(0.6, 0.95) |
| σ | Relapse share of non-durable outcomes | Calibrated, U(0.5, 0.9) |
| η | Hidden failures as a share of recorded successes | Calibrated, U(0, 0.1); κ solved from it |
| ψ | Slope of cure after LTFU, q(f) | Fixed here at 2.5 (q_k = 0.22 / 0.79 / 0.97); prior for later calibration Normal(2.5, 0.3), truncated at 0 |
| half-life (`dur_relapse_tx` = half-life ÷ ln 2) | Time from completion to relapse | Fixed here at 3.5 months; prior for later calibration U(2.5, 4.5) months |
| u; μ_0 = u × `sym_dead`(2024) | Early TB death on treatment, phase 1, both tracks | Calibrated, u ~ U(0, 1) |
| cov(2024), cov(2010) ÷ cov(2024), over_detection | Coverage, linear in calendar time from 0 at the end of 1994 to cov(2010), then to cov(2024), constant after; over-detection | Calibrated, exp 37's priors: U(0.30, 0.95), U(0, 1), U(0, 0.5) |
| e | Trial efficacy of a completed regimen | Fixed, 0.95 |
| D, w | Course length; phase width | Fixed, 6 months; 2 months (3 phases) |
| h(t), μ_f(t), κ | LTFU hazard; fail-track TB death; hidden share of fail-track completers | Solved, as above |

**Fixed here, calibrated later** (user, 2026-12-04): parameters set directly by data or literature, ψ (the LTFU cure curve, Ryckman et al. 2024 revised) and the relapse half-life (Indian cohorts), are fixed at their prior centres for this experiment; their priors are recorded above for the calibration that frees every treatment parameter.

Natural history keeps exp 37's priors. `efficacy_1995`, `efficacy_frac` and `p_relapse` are dropped: α, e and σ replace them.

v12's table gives exp 32's priors for coverage in 2024 (U(0.50, 0.95)) and over-detection (U(0, 0.20)). Exp 37 widened both (user, 2026-12-02), and its priors are used here.

### Outputs and targets

These are the new outputs. Calibrating to them is the next experiment.

| Output | Point estimate | Source | Likelihood | Model counterpart |
|---|---|---|---|---|
| Recorded failure | 0.54% (mean of 2019–2023: 0.63, 0.55, 0.52, 0.50, 0.51%) | WHO's treatment outcome data, India, all new cases, failed ÷ evaluated (exp 35's `data/`) | Beta(11, 2034): CV 0.30, 95% interval 0.27–0.90% | (1 − κ)(1 − σ)(1 − c) × the fail track's share completing, in courses started over 2019–2023; over all starts, and only courses from asymptomatic or symptomatic TB can fail |
| Relapse by 12 months | 6.8% (median) | Indian cohorts and trial arms on the daily regimen: Velayutham et al. 2018 and 2020, RePORT India, Jawahar et al. 2013, Johnston et al. 2017 ([relapse_hidden_failure_summary.md](../../methods/treatment/claude_science/relapse_hidden_failure_summary.md), sections 2–4) | Beta(6, 78): 95% interval 2.7–13.5% | Relapses within 12 months of completing ÷ true cures (cure-track completers plus relapsing fail-track completers), courses from asymptomatic or symptomatic TB |
| Previously treated share of notifications | 15.5% (2019, pulmonary) | WHO's notifications file, 2026-03-26 release: (`ret_rel_labconf` + `ret_rel_clindx` + `ret_nrel` × (1 − e)) ÷ (`new_labconf` + `new_clindx` + `ret_rel_labconf` + `ret_rel_clindx` + `ret_nrel` × (1 − e)), with e the extrapulmonary share of relapses (v12) | Beta(84, 460): CV 0.10, 95% interval 12.6–18.7% | Starts by previously treated people ÷ all starts, over calendar 2019 (restarts after recorded failure included) |
| Previously treated share of prevalent TB | 26.5% (229 of the 863 survey cases not on treatment, 15+): an odds ratio of 2.0 against the notification share | India's National TB Prevalence Survey 2019–2021, report (ICMR-NIRT 2022), section 5.22 and Figure 30 | Binomial with a design effect of 2 (114.5 of 431.5): 95% interval 22.5–30.8% | Asymptomatic + symptomatic TB at 15+ in previously treated states ÷ all, 1 January 2020 |
| Prev_to_Notif (revised) | 2.25 years: 310.3 ÷ 137.6 per 100,000 | Numerator: the survey's 15+ prevalence, cases on treatment excluded, inflated for missed cases (tb_LAI_TPT; exp 37). Denominator: WHO's 2019 pulmonary new and relapse notifications (121.1 per 100,000) plus `ret_nrel` scaled to pulmonary, × 1.136 (v12, decision 9) | log-Normal, σ = 0.125 (exps 24–37) | 15+ prevalence on 1 January 2020 ÷ treatment starts over 2019, × (1 + over_detection) |

Exp 37's other targets are unchanged.

## Design

**Stage 0, code.**

- **`tbode4.fastode_age`:** the v12 course in `generator_parts()` and `tx_options()`, a set of course compartments for each starting state in `tx_from` (by the table above; symptomatic TB only by default), the previously treated copies in `Layout`, and counters for starts by previous treatment, recorded failures, hidden failures and relapses by time since completion. With v12's options off, it must reproduce exp 35's model exactly: a regression test against a saved exp 35 run.
- **The solves:** extend `tbode4.outcome_shares()` to v12's outcomes, and replace `carve_out()` with a solve for h(t) and μ_f(t) given c, μ_0 and q, then κ from η. Tests: a cohort run reproduces ℓ, d and η.
- **`tbode4.TBTreat`:** the same course structure, so agents can be checked against `fastode_age`. Previous treatment is a stratification (`ss.Strat`, levels never and ever treated, on the TB states), with `move=` on the transitions that start a course (decision 6). Agents then hold a level each, in effect a flag; v4's ODE holds each TB state's compartments split by level. `fastode_age`, our own matrix code, has the copies written out. If the stratification doesn't combine with `TBTreat`'s generated course states, agents carry an `ever_treated` flag instead and are compared with `fastode_age` only, as exp 35 did directly; the summary will say which.
- **Tests** in `v4/tests/test_treat_v12.py`; exp 35's in `test_treat.py` and `test_fastode_age.py` still pass.

**Stage 0 as built.**

- **`TBTreatV12`** in `v4/tbode4/treat.py`: a class beside `TBTreat`, not an option of it, so exp 35's model stays exactly as saved (`tbtreat_reference.npz`). States are `on_cure_<state>_<k>` and `on_fail_<state>_<k>` by phase, `relapsing` (from symptomatic TB) and `relapsing_asymptomatic`. The names are listed in `tx_info`.
- **Previous treatment** is the stratification `tx_history` (never, ever), declared in the class, with `move=` on each `tx_start_<state>`. It works in v4's ODE and as agents. A flow is counted at the level people leave, so `tx_start_<state>.by('tx_history')` splits starts by never and previously treated. Restarts after recorded failure are the branches of `tx_done_fail_<state>` into a new course, and `tx_outputs()` counts them as notifications by previously treated people.
- **Checks:**
  - **Cohort from symptomatic TB, against the closed form:** v4's ODE at weekly steps within 3e-6 of the shares of `outcome_shares_v12()`, and at monthly steps within 5e-5. Agents (200,000, weekly) within noise.
  - **Every starting state:** every course ends in `treated` or back in its starting state. Only asymptomatic and symptomatic TB fail or relapse.
  - **The whole model without ages or demography:** v4's ODE against `fastode_age` (mid-step force of infection) within 1e-5 over 30 years, on prevalence, notifications and both previously treated shares. `fastode_age` with the force of infection at the step's start is 0.2% low by year 30.
- **Weekly phases:** Starsim's week is 7/365 of a year, so `phase_lengths()` for weekly runs takes that step, not 1/52. With 1/52, a 9-week phase is not a whole number of Starsim's steps, which puts v4's ODE about 5e-4 off the closed form.

**Stage 1, the treatment piece on its own** (`cohort.py`, laptop). A cohort entering treatment, with no transmission, natural history paused and no new starts other than restarts after recorded failure, so every difference is in the treatment code. Cheap and with an exact answer, so bugs surface here, not in stages 2–3; **stages 2 and 3 run only once it passes.**

- **The cohort:** people with symptomatic TB start treatment at 3 per year over 2 years (99.75% start), followed for 5 years (long enough for relapses, restarts after recorded failure, and hidden failures to play out). Starts spread in time are what `fastode_age`'s conveyor assumes within a step; a pulse at time 0 would lengthen its courses by half a step. A course's outcome shares don't depend on when it starts. Background death at a fixed rate (0.0052–0.0061 per year, exp 35's mean for people with symptomatic TB), so it competes as in the full model. People lost to follow-up, hidden failures and relapses can start again while starts are on, as later courses.
- **Settings:** 6 spanning the priors (α, σ, η and u at low, middle and high values; ψ and the half-life fixed, plus one setting at the ends of each of their priors) and 3 years for h(t) and μ_f(t) (1999, 2014, 2023). One stress setting with η and 1 − σ near their upper bounds and a high h.
- **Solvers, each against the closed form** (v12's outcome equations, extended `tbode4.outcome_shares()`):
  - `fastode_age`, at monthly and weekly steps;
  - `TBTreat` in v4's ODE, at weekly steps, and as agents (a cohort of 1,000,000, so shares carry under 0.05 percentage points of noise).
- **Compared:** the shares cured, died (TB and background), lost (cured or not), recorded as failed, hidden failures and relapses; relapse by 12 months; restarts and their own outcomes; time to relapse; everyone counted as previously treated afterwards.
- **The solves:** for each setting, h, μ_f and κ solved, then a cohort run that reproduces ℓ, d and η.
- **Every starting state** (the table above): a cohort from asymptomatic TB, non-infectious TB, latent infection and susceptible, with the pitfall checks of stage 3's arm C. People without TB disease are never recorded as failed and never end in a TB state; asymptomatic TB never leads to symptomatic TB through treatment.
- **Expected:** agreement to rounding in `fastode_age` at weekly steps and v4's ODE, and within noise for agents. At monthly steps, differences come only from the conveyor's half-step release (exp 35).

**Stage 2, the solves across the prior** (`sweep.py`, laptop):

Not a coverage check: natural history, coverage and over-detection are fixed at exp 37's posterior, so stage 2 shows what the treatment parameters do and whether they can be solved. The coverage check, every parameter drawn from its prior, is the first step of the calibration experiment.

- **10,000 prior draws** of the treatment parameters, paired with draws of exp 37's posterior for natural history and `sym_dead`.
- **The cohort solves only, not full runs,** with the background death rate from exp 37's posterior runs (age-weighted, by year).
- **Report:**
  - the share infeasible, by reason (κ > 1, h or μ_f < 0, no solution), and where in the prior those draws lie;
  - the deaths rule's failures;
  - the implied recorded failure and relapse by 12 months against their targets, a first look at whether the priors can reach them.
- **Full `fastode_age` runs for 1,000 of the feasible draws** (about 6 minutes on 4 cores), for the outputs a cohort can't give: the previously treated shares of notifications (2019) and of prevalent TB (2020), each against its target, and the odds ratio between them, (prevalence share ÷ (1 − prevalence share)) ÷ (notification share ÷ (1 − notification share)). The data give 2.0 (26.5% against 15.5%). With the same natural history and treatment rate for everyone, the model should give about 1 or less, so this shows whether the two targets are in tension in the model's structure (README, Open decisions).

**Stage 3, agents against `fastode_age`** (`agents.py`, zebra; exp 37's agents setup):

- **Sets:** 3 sets from exp 37's posterior for natural history, coverage and over-detection, each with treatment parameters from stage 2's feasible draws, chosen to spread over the outputs (low, middle and high hidden failure and restarts).
- **Arm A:** the v12 model as specified.
- **Arm B, a stress test:** as A, with η and 1 − σ near their upper bounds and h raised, so that restarts, hidden failures and LTFU cures are frequent and their paths are exercised.
- **Arm C, other starting states** (exp 35's arm B, extended): as A, with treatment also from asymptomatic TB (a tenth of symptomatic TB's rate), non-infectious TB (the same), recent latent infection (0.01 per year) and susceptible (0.001 per year). Placeholder rates, to check the return paths, not a model of screening or false positives.
- **Runs:**
  - weekly agents, 100,000 at the start, 20 reps per set and arm;
  - `fastode_age` at weekly steps;
  - v4's ODE too, if the copies run there (stage 0), at quarter- and eighth-year age groups.
- **Compare:**
  - prevalence and ratios per prevalent case, as exp 35;
  - the new outputs: recorded failure, relapse by 12 months, the two previously treated shares and their odds ratio;
  - pitfall checks: nobody previously treated returns to a never-treated state; restarts are counted as previously treated; in arm C, nobody treated from a state without TB disease ever moves to a TB state, dies of TB or relapses because of the course; treatment from asymptomatic TB never leads to symptomatic TB through relapse, hidden failure or loss; courses from non-infectious TB and latent infection end in `treated` or, after loss without cure, back, and never relapse; no course from a state other than asymptomatic or symptomatic TB is ever recorded as failed, and every such course not lost and not ending in death is recorded as a success.
- **Agents at monthly steps aren't run.** Their settling is known (exps 34–37), and the calibration uses `fastode_age` at monthly steps, checked against weekly in stage 4.

**Stage 4, timing and step** (laptop): seconds per draw for `fastode_age` at monthly steps with the v12 model, against exp 37's model, and the change in each target between monthly and weekly steps at the stage 3 sets (CONVENTIONS.md 8 expects under 0.1%).

## Not covered

- **Calibration:** the next experiment. It needs this one's answers to questions 2 and 3.
- **Retreatment outcomes:** every course, restarts included, uses first courses' parameters and WHO's outcomes for new cases. Retreatment usually does worse; giving it its own outcomes is a later step (README, Plan; [retreatment_notes.md](../../methods/treatment/retreatment_notes.md)). Previous treatment's tracking here is what it needs.
- **Private-sector treatment** (private_sector_notes.md).
- **The 2017 switch to the daily regimen** (v12: c is constant).
- **Monthly agents.**
