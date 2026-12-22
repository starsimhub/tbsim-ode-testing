# CLAUDE.md

Guidance for Claude Code when working in this repository.

## Purpose

The end goal is an **ODE version of TBsim that is reasonably consistent with the ABM as the user actually runs it**, plus a clear account of which ABM features an ODE can match exactly, which only approximately, and which not at all. The approach is incremental: start from the simplest matched comparison and add one feature at a time. `README.md` holds the per-feature consistency table. Keep it short, and update it as results come in.

**Priorities (from the user):** progression by time since infection (`k_asy`/`k_non`) and latent reinfection matter most; the ODE should reproduce them at least approximately. The household network matters least; it's acceptable to conclude it can't be matched, as long as we describe the gap. Drug resistance (multiple strains) is low priority too (user, 2026-11-04), except that the latent-progression and reinfection structure must carry over to it, since superinfection of a latent infection is latent reinfection.

This is **not** the tbsim repo. Do not edit `../tbsim` unless asked. New ODE code belongs here; it can be proposed upstream later.

**`CONVENTIONS.md`** lists the modelling conventions decided here, written to be carried into a new repo or tb_LAI_TPT. When a decision changes, update it as well as README.

## Upstream files (in `../tbsim`)

- `tbsim/compartmental/lshtm_ode.py`: `default_pars`, `TB_ODE` (odeint; the reference), `TB_SS` (same equations, Euler steps in Starsim). Both share `default_pars`, have identical equations, and were last updated 2026-05-01. They predate the ABM's time-since-infection progression, latent reinfection, and `init_prev_active` (all added July 2026).
- `tbsim/tb.py`: agent-based `TB`. See `define_pars`, `set_prognoses`, `progression_rates`, `step_transitions` and `step_bookkeeping`.
- `tbsim/interventions/treatments.py`: `Tx` (adherence → success; success → possible relapse) and `TxDelivery`.
- `tests/test_compartmental.py`: existing ODE tests and the two-strain ABM↔ODE validation. A good template for matched runs.

**tbsim v4** (`origin/v4`, on starsim v4) is a rewrite. `tbsim.TB` is declared as states and transitions, so one model runs as an ODE (`solver='ode'`) or as agents (`solver='abm'`). The interventions are products and deliveries (`tbsim.care`, `tbsim.regimen`). `TB_ODE` remains as the reference, and `TB_SS`, `Tx` and `TxDelivery` are gone.

Facts from exp 12:

- The v4 ODE equals `TBODE`.
- Agents start at the equilibrium with `init=`.
- On `RandomNet`, v4's `beta/K` is 4% low at monthly `dt`. At the current pins, calibrate the per-contact `beta` on Starsim's network ODE instead (CONVENTIONS.md 1).

**Cliff's v4 redo (2026-10-27).**

- **Where it is:** the scripts at the top of `v4/` (`common.py`, `run_*.py`) and the write-up `v4/v4_findings.qmd`.
- **What it found:** it reran the key findings of exps 01–11. v4 agents match the ODE without `TBExact`, and progression works both with Poisson-mixture classes declared in v4 (`TBClasses`) and with `k_latent`. It didn't cover latent reinfection.
- **Caveats:** abbreviated reps, and unpinned versions with uncommitted changes.
- **Using it:** its code runs in the pinned `v4/.venv`. Build on it rather than redoing it.
- **Exp 13 reproduced it exactly at the pinned versions,** with 40–200 reps and a daily step. `TB_V4_FOLDER` redirects its `results/` to an experiment folder, inherited by worker processes.
- **Seeds:** v4's draws are keyed by seed, so reps with the same seed and unchanged code repeat a run. Extra reps need new seeds.

Where v4's model differs from the v0.10 ABM (front-loading via `k_latent`, latent reinfection, treatment as a rate, network `beta`), see README "Versions and tracks". Decisions so far (user, 2026-11-05):

- **Homogeneous mixing by default (user, 2026-11-08):** v4 agents run without a network unless a feature needs real contacts (household network, contact-targeted interventions). A random network runs about 2× slower with the same rep-to-rep noise (exps 21–22).
- **On a network, calibrate on Starsim's network ODE (user, 2026-11-10):** from starsim `d83f4f87` (exp 25; not rechecked at `0089ac0f`), it is the same model as agents on `RandomNet(dur=0)`, reinfection included (exp 25; proposal 03 resolved upstream). Converting a homogeneous calibration in closed form is only approximate there (about 2% of prevalence at monthly steps, with `trans_asymp` converted too). `tbode4.beta_edge_from_ode`, `rr_edge_from_ode` and `fastode`'s network option are kept only to rerun exps 12–25. CONVENTIONS.md 1.
- **Treatment (user, 2026-11-09):** CONVENTIONS.md 9's design, implemented as `tbode4.TBTreat` and in `fastode` (exp 23), with a fixed 6-month course (`tx_stages=12` in `fastode`). People whose treatment will fail keep facing TB death (`sym_dead`) while on treatment; loss to follow-up is to add later; nobody transmits on treatment. Proposal 04 holds only the parts that may go upstream to tbsim v4.
- **Latent progression:** tentatively, v4's two latent states with remote progression = φ × the recent rates (option B in `proposals/02_latent_progression/options.md`), for now.
  - Not the version with no remote progression, which is effectively single-state.
  - φ is to be calibrated eventually, but may only be identifiable with all the targets, burden data included. Until then, sweep a couple of reasonable values (about 0–0.03, up to 0.1).
  - Reopen it if the underlying behaviour lacks face validity against tb_LAI_TPT's.
  - With strains, match v0.10's multistrain model where possible: `rr_reinfection_inf` = `rr_superinfection_latent` = `rr_superinfection_non` = π.
  - Criteria: fit to the data matters much more than consistency with tb_LAI_TPT as run.
  - No new structure to propose upstream (user, 2026-12-11): B is set by tbsim v4's existing parameters. Proposal 10 (held until after the treatment recalibration) proposes calibrated defaults for transmission and natural history, with B on by default.

## Target ABM configuration (`../tb_LAI_TPT`)

The user's real ABM setup is in `../tb_LAI_TPT/run_one_sim.py`, which calls `utils.make_sim` / `utils.build_sim`. Calibrated parameters are in `results/hm_real_20260728/trajectory_selection/collapsed_samples_eps1.2.csv` (row 0 is the best fit). Main features:

- **Time:** monthly `dt`, 1950–2050.
- **Demography:** `ss.Pregnancy` and `ss.Deaths` driven by India WPP age-specific rates (quarterly `dt`). The initial age distribution comes from WPP, and the population grows.
- **Networks:**
  - `HouseholdNetFixed`: DHS India household sizes 1–13, households split over time via a time-varying `prob_move_out`.
  - `ss.RandomNet(n_contacts=10, dur=0)`: fresh contacts every step, so close to mass action.
  - Each network has its own `beta`: `{'random': beta, 'household': beta * rel_beta_hh}`.
  - Age-mixing pools exist in the code but are commented out.
- **Child transmission:** `NoChildTransmission` sets `rel_trans = 0` for ages under 10.
- **Time-since-infection progression:** `k_asy = k_non ≈ 5.85` per year in the best fit, i.e. strongly front-loaded with an e-folding time of about 2 months. This applies only to exits from `INFECTION` (`inf_non`, `inf_asy`).
- **Reinfection:** `rr_reinfection_rec = rr_reinfection_treat = rr_reinfection_cleared = pi` (calibrated, ≈ 0.24). `rr_reinfection_inf` / `rr_reinfection_non` keep their defaults, so they also equal `pi`.
- **Treatment:**
  - `SymptomaticTxDelivery` treats a time-varying fraction of symptomatic cases, with separate interventions for under-15 and 15+ (`rel_tx_covg_u15`). Coverage is 0 before 1995.
  - `TxVaryEfficacy` has adherence and time-varying efficacy, and a fixed 6-month course.
  - Failure returns the person to their prior state.
  - A success relapses with probability `p_relapse`, moving to `SYMPTOMATIC` (from `CLEARED`, `INFECTION` or `NON_INFECTIOUS`). The delay is meant to be 1.5 years, but a unit error in v0.10's `Tx` makes it fire at the next step, about 1 month after cure. That's so at the calibration's versions too (tbsim `85a977a`, starsim `8e7868a`; `experiments/23_treatment/checks/`). v4 doesn't have the error; not pursued further (user, 2026-11-09).
- **Mortality:** time-varying `sym_dead` (`TimeVaryingSymDead`).
- **Initial conditions:** `SeedInfections` seeds several states at once; `init_prev = 0.2`.
- **Outputs only:** `over_detection` affects notifications output, not dynamics.

## Prior work (`../tb_LAI_TPT/ode_testing`, May 2026)

Earlier ODE↔ABM work aimed at using an ODE burn-in and handing the result to the ABM. **The folder was deleted** in tb_LAI_TPT commit `bb19486` (2026-10-28); recover files with `git show bb19486^:ode_testing/<file>` there. Its `beta_ode_from_tb` uses the unmatched mapping (K·b, see `CONVENTIONS.md`), so don't reuse it.

- `tb_ode_demog.py`: `TB_ODE_demog`, which adds time-varying crude birth and death rates and lets N vary (TB deaths are not replaced). It is not age-structured, and its docstring says it predates the ABM's treatment/relapse refactor.
- `run_ode_vs_abm.py`: `beta_ode_from_tb()` translates the per-edge monthly betas plus `n_contacts` and average household size into an ODE `beta`. It compares the models before treatment (to 1979).
- `run_ode_handoff_test.py`: seeds the ABM from the ODE state at 1960 or 1970.

Reuse what is useful, but check it against current tbsim first.

## Established facts

- Reinfection of `INFECTION` / `NON_INFECTIOUS` leaves the state unchanged and only resets `ti_infected` (`set_prognoses`). It does inflate `incidence_kpy` / `new_infections` counts.
- `ti_infected` is only read in `progression_rates`, which only applies to `INFECTION` exits. So reinfecting latent people affects dynamics only when `k_asy` or `k_non` > 0. Reinfecting `NON_INFECTIOUS` people never affects state dynamics, because they cannot return to `INFECTION`.

- On `ss.RandomNet(n_contacts=K)` (starsim 3.6.1), K is the **mean degree** (~K/2 edges per agent, transmission both ways). Measured directly; the plugin docs and the class docstring can mislead here. The matched ABM `beta` comes from `tbode.beta_edge_from_ode`.
- `ss.Births` / `ss.Deaths` take rates per 1000 (`rate_units=1e-3`): use `ss.peryear(1000 * mu)`.
- A `tbsim.TB` step runs transmission first, then transitions that apply immediately in the fixed order INFECTION → NON → ASY → SYM. Agents can pass through several states in one step and can leave INFECTION in the step they are infected.

- **Baseline calibration** (user-chosen): single target of 500/100k (range 200–800) active ASY+SYM prevalence, all ages; only `beta` is tuned (`tbode.calibrate_beta`, ODE equilibrium); everything else fixed. With tbsim default rates, `beta` = 9.917, which is near threshold: prevalence is ~10× as sensitive as `beta`, and the approach to equilibrium is slow. Start ABMs at the ODE equilibrium (`init_from_ode`) rather than burning in. `init_from_ode` assigns states only, with `ti_infected = 0`. That's enough while rates have no memory, but it must be extended feature by feature: time since infection for `k` > 0, age, and time in treatment or relapse-pending.
- **Also report:** incidence (first ASY entry per episode, tb_LAI_TPT definition), mortality, % asymptomatic, and progression (ProgressionY1 / ProgressionRatio; targets 0.0523 / 0.663).
- **Both ABM versions in every feature experiment (user decision, 2026-10-09):**
  - Run `tbsim.TB` and `TBExact` side by side, and report `TBExact` ÷ ODE (can the ODE match the feature?) and `tbsim.TB` ÷ `TBExact` (how much does step ordering add?), compared with the baseline gap.
  - Extend `TBExact` alongside `TBODE` for each feature that changes the natural history.
- **Parameters (user decision):** use tbsim's default natural history with the 500/100k `beta` calibration. The goal is to compare ABM and ODE versions with similar dynamics and complexity to tb_LAI_TPT, *not* to reproduce the exact tb_LAI_TPT calibration in the ODE. (For reference: tb_LAI_TPT's calibrated rates only make sense with `k_asy = k_non ≈ 5.85`; without it, 42% of a latent cohort progresses within 10 years.)
- **Step-ordering bias (exp 03–05):**
  - Standard `tbsim.TB` lets agents carry on forward within a step, and stops agents moving backward, cutting time infectious. This is the whole cause of the ABM↔ODE gap: 0.5% / 1.8% / 3.8% of effective `beta` at daily / weekly / monthly `dt`, or 5% / 16% / 33% of prevalence near threshold.
  - `tbode.TBExact` (exact `expm(Q·dt)` sampling; constant hazards only) removes it: prevalence is 1.00 / 1.00 / 0.97 ± 0.02 of the ODE with 40 reps.
  - Transmission (`beta_edge_from_ode`) matches its per-step expectation, `1 − e^(−x)` with x = `beta`·w·`dt`. But that is a fraction of about x/2 below the ODE's flow, because the susceptible pool is fixed at the start of the step (exp 10). Near threshold at monthly `dt`, this costs up to 6% of prevalence (set A). Mass action with a linear per-step probability (`TBExactMassAction(infection_prob='linear')`) matches the ODE to within 1–2%. The random network behaves like mass action.
- **Incidence: use `incidence_event_py` (`TBExact`, counted from transitions), not the snapshot-based `incidence_py`.** The snapshot misses 3.3% of episodes at monthly `dt` and 0.75% at weekly (exp 11). The event count matches the ODE's incidence per prevalent case to within 0.3%. Notifications will need a transition-based count too once treatment is added. **Decision (user, 2026-10-13): the transition-based count is the standard for ODE↔ABM comparisons.** **Decision (user, 2026-11-05): count only the first entry to ASY per episode**, as tb_LAI_TPT does. **Decision (user, 2026-11-09): also count relapses after treatment** (they go straight to SYM); from exp 23. In v4, use `tbode4.fastode` (ODE) and exp 19's `Incidence` analyzer (agents). `v4/common.py`'s `outputs()` counts every entry, and misses remote → ASY, so it isn't incidence by this definition. Re-entries are about half of all entries (exp 19). Deferred: whether calibration targets should exclude brief subclinical episodes. If so, define the rule by duration in both models, not by step boundaries (see exp 11's SUMMARY).
- **Network transmission in v4 (exps 18, 22, 25):**
  - **From starsim `d83f4f87` (exp 25; not rechecked at `0089ac0f`):** agents put every factor of a contact's hazard inside the exponent, 1 − e^(−rr·κ·b·D·`rel_trans`·`rel_sus`·modifiers), and Starsim's network ODE gives each transition and source state its own saturation factor. The two agree (set B monthly prevalence 1.016 ± 0.011; exp 25).
  - **At the earlier pins (starsim `80c81f53`, `bc2704b2`):** only rr·b saturated, κ and the rest scaled the chance linearly, and the network ODE under-transmitted reinfection (set B 1.20× at monthly `dt`; exp 18). Converting b and each `rr_reinfection_*`, with `trans_asymp` unchanged, was then exact (exp 22).
  - **Not affected:** homogeneous mixing.
  - **The exp 18 environment:** tbsim `efeca56` works with starsim up to `bc2704b2`, not later. That environment is `experiments/18_network_ode/.venv`; run with `PYTHONPATH=v4`.
- **Known, unexplained, not pursued (user, 2026-11-10):** at starsim `d83f4f87` (not rechecked at `0089ac0f`), v4 agents give about 0.4% fewer TB deaths on treatment per person-time on a failing course than the ODE at monthly steps (0.996–0.997 ± 0.001; exp 26, `timeseries_check.py`). If it reappears, it's this, not a new problem; README, "Known unexplained differences in v4".
- **Time-varying rates in v4 (exp 27):** agents apply an `ss.timeseries` rate as if half a step earlier than v4's ODE. The relative error is (step/2) × (slope ÷ rate), so it shows only while a rate rises from near zero (treatment starts 9% low in 1995 at monthly steps, 1% by 2000). Matched by the ODE with its inputs delayed by half a step.
- **Monthly agents started at the ODE's equilibrium settle slowly (exp 27):** prevalence 0.99 of the ODE in the first year, rising to about 1.01 over decades as remote latent infection adjusts; weekly agents settle within a few years. Allow for it when comparing trends at monthly steps.
- **Demography in v4 (exps 28–29, 33):**
  - **At starsim `0089ac0f` (4.0.0rc5) Starsim's defaults match** (exp 33; CONVENTIONS.md 10): agents with `ss.Pregnancy` on WPP's table as given are within 0.1% of the exactly aged ODE's population through 2050, and with TB match as in exp 30. Its defaults read fertility at the age at delivery (`fertility_age='delivery'`) and start the steady-state share pregnant; `ss.population` gives the fraction female at each age to both solvers; births in both default to the fraction female at ages 0–4 (49.06% for India 1950), which the ODE honours through `ss.birth(p_female=)`; agents' ages are 64-bit; loss results count losses at the mother's death.
  - **At earlier pins these needed workarounds** (exp 29; proposal 06, resolved upstream in PR #1625): a fertility table shifted younger by the mean gestation (0.769 years), `PregnancyStart`, `joint_sex()` with births at the starting share (48.63%), and ages counted with 1e-3 years added. `tbode4.demog` keeps them for rerunning exps 29–32. Don't combine the shifted table with `fertility_age='delivery'`: it shifts twice.
  - **Pregnancies lost when the mother dies need no offset** in the fertility rate: births per woman alive at delivery already match (exp 29).
  - **The ODE's aging between 5-year groups spreads a cohort's ages** (exponential time in each group: SD 15.5 years at age 50), overstating the 65+ share by up to 14% and putting prevalence by age off by up to 10%. Single years fix most of it but are still about 2% off exact aging in population by 2000 (India); quarter-year groups 0.55%, eighth-year 0.3% (exp 29, extrapolation checked). **Single-year groups aged by cohort are the ODE for calibration and for comparisons with agents** (exps 43–44; CONVENTIONS.md 10): within 0.3% of exact aging by age group on 1 January (split outputs by age between moves), at weekly and monthly steps. Quarter-year groups aged at a rate, the earlier reference, are 1.2% off in prevalence by age and 2.9% in the 65+ share (exp 44). For better than 0.3%, use `fastode_age` at monthly or 1/52-year steps; at Starsim's 7/365 weekly step its population runs 0.49% low by 2040, which affected exps 41–43's weekly comparisons by up to 0.16% in prevalence.
  - **Starsim keeps a module's results by group at every step only up to 100 MB per run** (`ss.solvers.Engine.group_bytes`), and every few steps above it, e.g. single years of age at weekly steps. Raise it when every step is needed.
- **Agents across the calibrated posterior with demography (exp 34):** at 12 sets from exp 32's posterior, weekly agents match v4's exactly aged ODE (prevalence 0.996–1.004 by window, per-case ratios within 0.25%, targets within about 0.5% on average); monthly agents run up to 0.8% high after 1995 (slow settling). About 1% of exp 32's IMIS weight sits on badly fitting initial prior draws (log-likelihood more than 20 below the best); one was drawn as exp 34's set 0.
- **Death and loss to follow-up on treatment (exp 35; CONVENTIONS.md 9):** `TBTreat`'s new options; defaults reproduce the old model step for step (`v4/tests/data/tbtreat_reference.npz`). Phases must be whole steps in both solvers (`tbode4.phase_lengths()`). Weekly agents match the ODE; monthly agents record 1–3% fewer deaths and losses on treatment and run up to 1.8% high in prevalence after 1995. Agents also match `fastode_age` directly at weekly steps. Carved out of exp 32's calibrated efficacy with WHO's outcome data (all new cases), targets move 1–2.5% and the fit is unchanged. Treated latent infection goes to `treated`, never `relapsing`; TB death on treatment is by starting state. `v4/tests/conftest.py` sets one numba thread for the suite. Results by fine age group then need `group_bytes` up to 3e10 (about 7 GB per weekly eighth-year ODE run).
- **Weekly steps don't tile calendar years (exp 37):** Starsim's weekly step is 7/365 of a year, so 2013 and 2020 hold 53 step starts (1.016 years) and other years 52 (0.997). Summing a year's steps puts weekly yearly totals off by up to 1.6% (e.g. Prev_to_Inc with 2020's incidence); take the rate over the year's steps × 1 year instead (exp 37's `target_values()`, `fastode_age.calendar()` and `targets()`; the copies in exps 27, 32, 34 and 35 still sum). Monthly steps tile exactly. Ratios of agents to the ODE at the same step are unaffected, and so were exps 27, 34 and 35's reported results (their target intervals are checked at monthly steps only).
- **Analyzers run before Starsim removes the dead (exp 34):** counting `auids` in an analyzer's `step` includes agents dying in that step, as do people's states such as `female.uids`; `people.alive.uids` and disease states leave them out (checked at `784457c8`; proposal 11). Use `alive.uids`, or leave out `ti_dead`/`ti_removed` ≤ the current step. Exps 30 and 33's `AgeCounts` didn't, which put up to 0.3% too many people in their counts by age; not rerun.
- **Starting TB states by age and sex in v4 (exp 30):** `init=` takes `ss.by(age, sex)` tables in both solvers. Give every state but susceptible (agents refuse a share for every state). The ODE takes a table as coarse as its age groups or coarser; agents need age groups no coarser than the table's bins (a finer table gives wrong shares when several states are given). Agents' counts per group are rounded to whole agents (`Agents.init_post`, `round_preserving`), which loses rare states in small groups: with single years by sex at 100,000 agents, 65+ started with half the ODE's prevalence. `tbode4.use_drawn_start()` draws them instead, and `tbode4.settled_start()` makes the table from a frozen ODE run (both in `tbode4/start.py`). With these, agents match the exactly aged ODE with TB, treatment and India's demography (exp 30).
- **The calibration's code is `tbode4.calib`** (user, 2026-12-18; exp 52), not the chain of experiment scripts that built it (exps 24, 32, 36, 37, 46, 48, 49, 50, 51, each loading the last by path). `calib.pars` holds the priors and the parameter space (`Space(arm)`, arm 3 the adopted model), `calib.targets` the 17 targets and the likelihood, `calib.model` one whole draw (`draw(x)`) with its series and `run_targets`, and `calib.smc` one SMC point (`score`), `smc_staged` and `run_smc`. WHO's data and the cached population by age are in `calib/data/`.
  - It reproduces exp 51's four arms bit for bit (exp 52's `checks.py`); `v4/tests/test_calib.py` is the standing check, to rerun after each pin bump.
  - **An experiment holds only its own changes,** made before its pool is forked: a `Space` subclass for new parameters, `calib.set_targets()` for new targets, an option in `tbode4.calib` for a changed model.
  - **Not moved:** exps 49–51's summary tables, figures, prior-coverage checks and Coiled launchers, which repeat each other and are a candidate for a later move. Exps 46–51 are untouched and still rerun.
  - `import tbode4` doesn't import it: use `from tbode4 import calib`.
- **Calibrating with ages and demography: Starsim's ODE with single-year groups aged by cohort (user, 2026-12-09; exp 43; CONVENTIONS.md 8), sampled by SMC (user, 2026-12-10; exp 45).** SMC is `ss.fitting.smc(samples=1000, moved=0.9999, max_moves=100)` (user, 2026-12-16), run through `tbode4.calib.smc_staged` (exp 49's, which saves each stage): with the default moves exp 45's seeds agreed on 11 of 21 parameters and more draws didn't help; with `moved=0.999`, on all 21 (IMIS: 9), but on v14's 29 only `moved=0.9999` agreed on all (exp 49). `moved` sets the steps per stage; `max_moves` is only a cap and never bound. `beta`'s prior is log-uniform 2–60 after exp 49. Rerun a draw at four RK4 substeps if its force of infection × step exceeded 0.5 (one substep fails above 1, in extreme prior draws), and pass `beta` with bounds [0, 200] (tbsim's [0, 50] refuses part of the prior). `aging='cohort'`, one RK4 substep, the longest step dividing the treatment phases (2 months for v13's course): about 0.5 s per draw, within 0.07% of `fastode_age` on every target and 0.08% of exact aging on exp 37's (0.22% by year). Between yearly moves, an age group holds the cohort reaching that age in the year, so read outputs by age on 1 January or split the boundary group (exp 43's `prev_15_completed()`).
  - **`tbode4.fastode_age` is frozen at v13's model** as the cross-check (exps 31–42's engine: exact aging, about 1.3 s per draw). Don't add new features to it unless the other checks are weak (new structure such as strains, fast rates, or what cohort aging can't do); check new features with closed forms, step halving and weekly agents instead. `v4/tests/test_fastode_age.py` still runs after each pin bump. To compare runs at different steps, use `calendar()` (stocks on 1 January), not yearly means, which shift by half a step (up to 0.4% in a fast scale-up).
- **Starsim `d83f4f87` indexes a step's flows by its start (exp 26):** a flow result at index i is the step from t_i to t_(i+1), for the ODE, agents and our `Incidence` analyzer alike; states at index i are at t_i. At `80c81f53` flows sat at the index of the step's end. The dynamics are unchanged (exp 23's ODE reproduced to 1e-7 once flows are re-dated). `tbode4.ode_incidence` and exp 23's `yearly()` follow the current indexing.
- **tb_LAI_TPT's curve B (`cohort_progression.FirstPassage`) is read from end-of-step snapshots, so it misses agents who reach asymptomatic TB and leave it within a step** (v0.10 can move latent → ASY → NON in one step). At monthly `dt` that's about 11% of entries: ProgressionY1 is 0.060 counted from transitions, against 0.054 from snapshots and 0.052 for tb_LAI_TPT's model solved exactly in continuous time (exp 17, 12 sets). The snapshot loss roughly offsets v0.10's monthly overstatement of progression at 1 year, not at 10. When comparing with tb_LAI_TPT's progression, say which count is used. Exp 17's `run_lai_tpt.py` (`TBConstantFOI`) records every move.
- **Use `TBExact(infection_timing='within')` from exp 08 on (under review).** It dates each new infection uniformly within its step (exp 07), which removes the half-step INFECTION artefact.
  - **Trade-off, found 2026-10-13:** the force of infection is taken from the start-of-step state. So `'within'` dates infections on average half a step after the infectiousness that caused them, making the generation interval half a step too long. `'start'` gets it right on average, but its end-of-step INFECTION snapshots read low.
  - Neither choice affects the equilibrium. Neither changes how many progress: the latent classes shift with the infection date.
  - **Open at the v0.10 freeze:** which timing to use once runs change over time. v4 has its own timing (README, "What v4 changes").

  Still unexplained: `k` = 0 with weekly `'within'` timing runs about 3.5% low (0.966 ± 0.007 vs 0.995 predicted), with or without the network (exps 07, 10). Other near-threshold shortfalls are explained by transmission (exp 10). Compare `TBExact` with a deterministic version of its step (`experiments/10_transmission_step/step_map.py`), using the `'exp'` infection-probability form for network transmission. Runs with the same seed are uncorrelated after 100 years, so pairing by seed doesn't reduce noise.

- **Time-since-infection progression in the ODE: Poisson-mixture latent classes (user decision, 2026-10-12).**
  - With r₀ = `inf_non` + `inf_asy` and `k_asy = k_non = k`, a progression hazard of r₀·e^(−kτ) gives exactly the same progression times as a mixture of classes. A new infection joins class m with probability Poisson(m; r₀/k); class m progresses at constant rate m·k; class 0 never progresses.
  - Clearance and death act identically on every class, so the model is exact, not an approximation. Latent reinfection (clock reset) is also exact: a reinfected agent leaves its class and is reassigned with the same Poisson weights.
  - 4–5 classes are enough at `k` = 5.85 (checked against the exact time-varying cohort, to 1e-6). A chain of time-since-infection stages converges slowly (1-month stages give 4–7% too little progression) and is not used.
  - `TBExact` uses the same classes. Check both independently against `ode_cohort_progression` (exact time-varying hazard) and against `tbsim.TB` at daily `dt`.
  - **Exp 08: `TBExact` matches the ODE** (set B: 1.00 / 1.01 ± 0.01 at weekly / monthly `dt`). **`tbsim.TB` doesn't:** it evaluates the hazard at the start of each step and applies it for the whole step, overstating cohort progression by 10–19% at monthly `dt` (3–5% weekly; exact at daily). Prevalence is then 1.8× (set B) to 2.6× (set A) the ODE at monthly `dt`, and 1.2–1.3× at weekly. tb_LAI_TPT's calibration compensates for this bias. **Decision (user, 2026-10-12): no changes to tbsim.** `TBExact` is the corrected ABM and accumulates the fixes. tb_LAI_TPT will need recalibrating with it to be consistent with the ODE; that's deferred. `k` is not recalibrated: set B, measured exactly, already fits the data-derived progression targets (within 0.25 SD).
- **Parameter sets for the progression experiment (user decision, 2026-10-12):** A = tbsim defaults + `k` = 5.85 (links back to exps 01–06); B = tb_LAI_TPT best-fit natural history (row 0, pre-1995 `sym_dead` = 0.263) + `k` = 5.85. In both, `beta` is recalibrated to 500/100k. B is the reference set for later experiments. B uses tb_LAI_TPT's reinfection risk ratios: `rr_reinfection_cleared = rr_reinfection_rec = rr_reinfection_treat` = π (0.24). Latent reinfection stays off until it is the feature under test (exp 12: `rr_reinfection_inf = rr_reinfection_non` = π). A keeps tbsim's defaults, so near-threshold sensitivity is retained.

## Environment

- **Two tracks, two environments (user decision, 2026-11-03).** See README "Versions and tracks".
  - **v0.10 (frozen, exps 01–11):** the repo root's `.venv` and `tbode/`, with tbsim v0.10.3 @ `b92d7e8` and starsim v3.6.1 @ `3521adb4`.
  - **v4 (active, exps 12 on):** `v4/.venv` and `v4/tbode4/`, with tbsim `origin/v4` @ `1fa92cf` and starsim `origin/v4` @ `784457c8` (4.0.0rc7), from exp 42 on (exp 42 checked the move: v13's model is unchanged; time-varying branch probabilities are read at mid-step). Exps 33–41 ran at tbsim `a2ae583` and starsim `0089ac0f` (4.0.0rc5); exps 26–32 ran at tbsim `619c296` and starsim `d83f4f87` (for `fastode_age` as exps 31–32 ran it, set `Demography.birth_female_default = 'start'`); exps 12–25 at tbsim `dcfb522` and starsim `80c81f53`. Rerunning them needs those pins (git history of `v4/pyproject.toml` and `v4/uv.lock`) and the matching `tbode4`.

  Run v4 scripts from the repo root with `v4/.venv/bin/python`. If `VIRTUAL_ENV` points elsewhere (e.g. tb_LAI_TPT's), unset it.

- **Both environments pin tbsim and starsim to exact git commits** in `pyproject.toml` and `uv.lock`. Never point them back at the editable `../tbsim` / `../starsim` checkouts: tb_LAI_TPT shares those, and they move.
  - Bump the v4 pins only on purpose, and rerun `v4/tests/` after each bump. Check that results are indexed as before (CONVENTIONS.md 7).
  - tbsim v4 still reports `__version__ = '0.10.3'`, so only the commit identifies it.
- **Record versions.** Every experiment README has a "Track" line, and every run writes `versions*.json` via `tbode.save_versions` / `tbode4.save_versions`. The two environments can't import each other, so results cross between them as saved files (e.g. exp 12's `reference_v010.json`).
- **v0.10 arms in new experiments (rule revised by the user, 2026-11-05):**
  - **Allowed as the "tb_LAI_TPT as run" reference:** v0.10's `tbsim.TB` at tb_LAI_TPT's settings (monthly `dt`), to see how v4's behaviour changes the original ABM's. Exps 16 and 17 do this, in the pinned v0.10 environment.
  - **Not for v0.10 ABM↔ODE consistency:** that track is frozen. No new `TBExact` or `TBODE` work; compare against saved v0.10 results.
  - tb_LAI_TPT stays on v0.10 for now. New projects will probably use v4, starting from tb_LAI_TPT's parameters.
- **Starsim v4 compiles its kernels once** (`ss.compile()`, ~2 minutes).
- **Starsim v4's kernels use every core by default** (numba threads), so 4 parallel workers used about 10 cores. `import tbode4` sets one thread per process (`NUMBA_NUM_THREADS=1`), which also runs about 2× faster: 4.7 s against 9.1 s for 200,000 agents over 50 years at monthly steps (exp 23). Scripts that don't import `tbode4` must set it themselves.
- **Coiled for long SMC runs (from exp 50, user 2026-12-16):** zebra is shared, so calibrations run on Coiled (workspace `idm-coiled-idmad-r2`), one SMC run per VM, with checkpoints in Tess's storage account `idmcoiledtryckman` (container `outputs`, under `tbsim-ode-testing/exp<NN>/`).
  - **Launcher:** exp 50's `coiled/` folder (`launch.py`, `task.py`, `store.py`; its README covers setup, resuming and spot VMs). Jobs are named `tbsim-exp<NN>-<run>-<commit>`.
  - **Sign-in:** the laptop signs in with `az login`. If `VIRTUAL_ENV` or PATH points at another environment, `az` (installed with `uv tool`) may run the wrong Python; call `~/.local/bin/az` with `VIRTUAL_ENV` unset.
  - **Cost:** agree a budget from `launch.py plan` before every production submit.
  - **A memory-guard stop at startup is expected, not a fault (exp 54):** on a 32-worker VM the workers compile Starsim's Numba kernels at once, and the guard can fire on the first task at exactly its 30% threshold, giving exit code 3 within about 3 minutes. Coiled's automatic restart clears it and recompiles; three of exp 54's four runs did this and none was lost. A `crash/` file whose last lines are `Compiling the compartmental solvers` then `Memory guard: free memory 30% < 30%` is this and needs no action. A crash with any other cause, or one that repeats across restarts, is real: a run that exhausts the 8 restarts stops, and `coiled/logs/<run>/crash/` holds each attempt's tail.
  - **Spot:** spot VMs are the default, with on-demand fallback. Spot capacity for one VM size can run out and return within half an hour, so the next jobs try several VM sizes, spot without fallback, and other regions (coiled/README.md, "Spot VMs").
- **Memory on the laptop (36 GB; exp 44):** a weekly Starsim ODE run that keeps every step's results by fine group (`group_bytes` 3e10) peaks at about 10 GB. Pool workers that stay alive across runs appear to build up memory until the job is killed, so replace each worker after every run (`Pool(..., maxtasksperchild=1)`), keep to 2 such runs at once, and watch free memory (`memory_pressure`) on long jobs. Even small Starsim ODE runs leave about 150 MB behind per run in a long-lived process (any sim with a rate given as `ss.by` over `ss.timeseries` values, e.g. WPP's demography, is never freed; [proposal 09](proposals/09_sim_retention/proposal.md) has a minimal reproduction), so 150 zebra workers replaced every 200 runs filled 314 GB in a minute. **Every pool job, on zebra or the laptop, replaces workers after every run and has a guard that stops it below 30% free memory** (exp 45's `memory_guard()`). SciPy's LSODA (`solve_ivp(method='LSODA')`, used only by `fastode`'s trajectories) leaks memory per solve in SciPy 1.17.1; we're on 1.18.1 (unchecked), so apply the same worker replacement if a long job uses it.
- ABM cost (exp 06): about 10.5 ms per step at 50k agents on one core, the same for `tbsim.TB` and `TBExact` and at every `dt`. A 100-year run takes ~13 s monthly, ~1 min weekly, ~6 min daily; parallel runs are somewhat slower each. Runs are on the user's laptop: use at most 4 cores, via `sc.parallelize(..., ncpus=tbode.ncpus)` over seeds.

## Conventions

- **One folder per experiment** under `experiments/`, e.g. `experiments/01_baseline/`:
  - `README.md`, written before running: the question, the design, and the tbsim commit. **Ask the user to approve it before running anything beyond the build and its unit tests** (user, 2026-12-14), and ask again before changing the design mid-experiment (new arms, dropped checks, different methods or draw counts), rather than changing it and reporting afterwards
  - the run script(s)
  - outputs, including the raw results behind every figure (e.g. per-seed time series and ODE runs, saved with `sc.save`), so figures can be redrawn without rerunning
  - `SUMMARY.md`, written after running: the findings, with the relevant figures embedded where they're discussed (`![alt](fig.png)` and a one-line caption), not only linked (user, 2026-12-17)
  - **every calibration's SUMMARY includes a figure of true treatment outcomes against WHO's recorded outcomes by cohort year** for the adopted or leading posterior (user, 2026-12-18): recorded success, failure, death and loss to follow-up split into their true outcomes, and a notified against a private course for someone with TB. Reference: exp 51's `analysis.py`, `fig_recorded()` (from exp 49's `fig_outcomes()`)
  - **every calibration's SUMMARY includes the standing trajectories figure, drawn the same way each time** (user, 2026-12-19), so posteriors can be compared across experiments by eye. Reference: exp 53's `analysis.py`, `fig_trajectories()` (from exps 49-51's). Six panels over 1980-2041 — prevalence 15+, incidence, TB mortality, reported notifications, treatment coverage, and the previously treated share of prevalent TB 15+ — each arm's median and 95% band, the previous experiment's adopted arm as a dashed line, WHO's 95% bounds on every year, the survey points, and each target's 95% interval in red (for a ratio, the interval it implies with its other term at the data value)
- After each experiment, update `README.md`, keeping its three parts distinct and without repeating results:
  - **the consistency table:** each row's status, with headline numbers only;
  - **the Plan:** what to do next, in order, naming the row each step moves forward, plus open decisions. No "Done" summaries of experiments;
  - **the findings log:** one concise row per experiment.
  - **Decisions** go in `CONVENTIONS.md` (modelling conventions), `CLAUDE.md` (process and facts) or the relevant proposal; the README links to them.
- **Keep each `README.md` and `SUMMARY.md` a coherent, current document, not a log.** When an experiment gains new arms or reps, or a finding changes:
  - rewrite the affected sections so the document reads as one account of the current results;
  - don't append "update" or "superseded" sections;
  - merge new results into the existing tables;
  - say how the runs came about in one short note, and keep superseded numbers out of the main text;
  - make each experiment's `README.md` design describe every arm actually run;
  - update other documents that quote the changed numbers: other experiments' summaries and the findings log.
- **Make each experiment's documents readable on their own.** When a `README.md` or `SUMMARY.md` mentions a method, class or result from another experiment (e.g. `TBExact`, step ordering), explain it in a sentence or two there, as well as linking to it.
- **Make tables self-explanatory:**
  - say what each value is (e.g. "ABM ÷ ODE, 1.00 = match");
  - state which statistic is used (mean ± SE or median) and how many reps;
  - use one statistic consistently within a table.
- Change **one** thing at a time.
- Run several ABM reps (seeds) and show the mean ± SE and a 10–90% interval against the ODE. Use enough reps that the SE is small relative to the gap being tested; near threshold, the rep-to-rep spread is large (about 14% of prevalence at 50k agents).
- Compare proportions, not counts. Use the same outputs on both sides: state proportions, prevalence (`ASYMPTOMATIC + SYMPTOMATIC`), TB mortality, and notifications once treatment is on. Don't compare ABM infection-incidence outputs naively, because they include reinfections.
- Shared code goes in the `tbode/` package, not copied between experiments:
  - `ode.py`: `TBODE`, extended feature by feature, with each feature behind an option defaulting to off
  - `abm.py`: `make_abm` and the `StateCounts` analyzer
  - `compare.py`: outputs, summaries and plots
- With all options off, `TBODE` must reproduce tbsim's `TB_ODE`; keep a regression test for this in `tests/`.
- Experiments are numbered by question, not by table row; one row may need several experiments.
- **Number an experiment or proposal only when its folder is created** (user, 2026-11-06). Refer to planned ones by description (e.g. "a treatment proposal, not yet written"), not by a reserved number, so numbers follow the folders without gaps.

## Style

- Follow the Starsim style guide; use the Starsim-AI skills when writing Python. Max line length 200.
- On a `tbsim.Sim`, use `sim.get_tb()`. Pass TB parameters directly as kwargs.
- **Writing documents** (READMEs, SUMMARYs, proposals, CONVENTIONS.md):
  - **Concise:** say each thing once, and cut what doesn't help the reader.
  - **Plain language, for a scientific audience:** define terms and symbols where they first appear, and don't use the repo's shorthand without explaining it.
  - **Standing on their own:** describe the current design or findings, not how the document got there. Don't refer to earlier versions or drafts of it ("now", "no longer", "revised", "as before"), and give decision dates only where they matter. This extends "a coherent, current document, not a log" under Conventions.
- In Markdown, always leave a blank line before a list, including one that follows a lead-in line such as "**Design:**" or a nested list that follows continuation text. Some renderers otherwise merge the list into the paragraph above it.
