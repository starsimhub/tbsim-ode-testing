# Conventions to carry over

The modelling conventions decided in this repo, written so they can be adopted in a new repo or brought into tb_LAI_TPT. Each says what to do, the code, when it's valid, the pitfalls, and where it was decided. The evidence is in the linked experiments and proposals.

**They assume tbsim v4 on starsim v4** (tbsim `origin/v4` @ `1fa92cf`, starsim `origin/v4` @ `784457c8` (4.0.0rc7), the versions tested here from exp 42; exps 33–41 ran at tbsim `a2ae583` and starsim `0089ac0f`, exps 26–32 ran at tbsim `619c296` and starsim `d83f4f87`, exps 12–25 at tbsim `dcfb522` and starsim `80c81f53`), unless a section says otherwise. tb_LAI_TPT is on v0.10. Bringing these conventions into it means moving it to v4 (or to `tbode.TBExact` for v0.10 agents), and recalibrating (see [Progression targets](#4-progression-targets)).

| # | Convention | Status |
|---|---|---|
| 1 | [Contact networks: homogeneous mixing by default; on a random network, calibrate on Starsim's ODE of the network](#1-contact-networks-homogeneous-mixing-by-default-on-a-random-network-calibrate-on-starsims-ode-of-the-network) | Decided (2026-11-08; network ODE 2026-11-10) |
| 2 | [Latent progression: two states with remote progression](#2-latent-progression-two-states-with-remote-progression) | Tentative, for now (2026-11-05) |
| 3 | [Latent reinfection and superinfection](#3-latent-reinfection-and-superinfection) | Decided for one strain; multistrain to revisit |
| 4 | [Progression targets](#4-progression-targets) | Definitions fixed by tb_LAI_TPT |
| 5 | [Incidence: first entry to asymptomatic TB, counted from transitions](#5-incidence-first-entry-to-asymptomatic-tb-counted-from-transitions) | Decided (2026-10-13, 2026-11-05); in v4 since exp 19 |
| 6 | [Starting and comparing runs](#6-starting-and-comparing-runs) | Practice in this repo |
| 7 | [Versions](#7-versions) | Practice in this repo |
| 8 | [Calibrating the ODE: Starsim's ODE with ages, with SMC](#8-calibrating-the-ode-starsims-ode-with-ages-with-smc) | Decided (user, 2026-12-09 and 2026-12-10; exps 43 and 45): Starsim's ODE with single-year groups aged by cohort, sampled by SMC with `moved=0.9999` (user, 2026-12-16; exp 49); `fastode_age` frozen as a cross-check |
| 9 | [Treatment](#9-treatment) | Decided and implemented (2026-11-09; exp 23): fixed 6-month course. Death and loss to follow-up on treatment added (2026-11-23; exp 35); reparameterisation to clinical efficacy next |
| 10 | [Demography: births, ages and the starting population](#10-demography-births-ages-and-the-starting-population) | Practice in this repo (2026-11-19; exps 28–30); tested with TB and treatment (exp 30), and across the calibrated posterior (exp 34); single-year groups aged by cohort for calibration (2026-12-09; exp 43) and as the reference for agents (2026-12-10; exp 44) |
| 11 | [Calibration targets: the disease the model represents](#11-calibration-targets-the-disease-the-model-represents) | Practice in this repo (2026-12-02; exps 36–37) |

## 1. Contact networks: homogeneous mixing by default; on a random network, calibrate on Starsim's ODE of the network

**Decided (user, 2026-11-08): agents mix homogeneously by default,** with no network, and use one only when a feature needs real contacts (a household network, contact-targeted interventions). Homogeneous agents match the ODE with no conversion (exps 13–17, 21, 25). In v4, homogeneous mixing is the default only when a sim has no networks. To combine it with a household network, add the homogeneous part as an explicit `ss.MixingPool` of everyone (not yet tested).

**Decided (user, 2026-11-10): on a random network, calibrate on Starsim's ODE of the network,** which is the same model as agents on it. Its parameters are per contact: b, the per-contact `beta`, and the reinfection risks as they act on a contact.

**How transmission works on `ss.RandomNet(n_contacts=K, dur=0)`,** with fresh contacts every step and K the mean degree (about K/2 edges per agent, transmitting both ways):

- **Agents:** an edge from u to v transmits in a step of length D with chance 1 − e^(−rr·κ·b·D·`rel_trans`[u]·`rel_sus`[v]·modifiers). Here rr is the transition's relative risk (1 for susceptibles, `rr_reinfection_*` for reinfection) and κ the source state's infectiousness (`trans_asymp` for asymptomatic TB, 1 for symptomatic).
- **Starsim's ODE of the network:** each transition and each source state has its own saturation factor (1 − e^(−x))/x, with x = rr·κ·b·D.
- **They agree:** per transition, agents give 0.97–1.01 of the network ODE's flows, reinfection included; at equilibrium, prevalence is 1.016 ± 0.011 of the ODE in set B and 1.005 ± 0.019 in set A at monthly steps (exp 25).

**Code here:** `tbode4.make_sim(b, n_contacts=K, edge_beta='given', solver='ode')` runs the network ODE with a per-contact b, and `solver='abm'` the matching agents. `tbode4.fastode`'s network option with `net_source_exp=1` reproduces the network ODE to within 0.4% (exp 25), but is kept as a reference, not for calibration.

**Carrying over a homogeneous calibration instead is approximate.** With q = 1 − e^(−b·D):

> b = −ln(1 − `beta`·D/K)/D, and each rr′ = −ln(1 − rr·q)/(b·D), with κ′ the same function of κ

(`tbode4.beta_edge_from_ode`, and `tbode4.rr_edge_from_ode` for each `rr_reinfection_*` and for `trans_asymp`). On exp 20's posterior at monthly steps this gives 0.978 ± 0.006 of the homogeneous ODE's prevalence (0.94–1.02 by set); weekly, 0.996 is predicted (exp 25). No choice of b, rr′ and κ′ is exact, because every factor multiplies inside the exponent. Ratios per prevalent case (the share asymptomatic, incidence) stay within 0.2%, so the error is in the level of the epidemic, not its natural history. Leaving κ unconverted gives about 2% too much prevalence instead.

- **Valid only for networks with fresh contacts every step** (`dur=0`). Networks whose edges persist, such as tb_LAI_TPT's `HouseholdNetFixed`, are untested.
- **Pitfalls:**
  - **v4's own mapping, b = `beta`/K, is low:** about b·D/2 fewer infections, 4% at monthly steps, and 22–26% less prevalence near threshold (exp 12).
  - **The step matters.** A per-contact b means something different at another D; recalibrate, or carry over through the homogeneous `beta`.
  - **The network ODE's b isn't the matched conversion:** in set B at monthly steps it is 0.94× the converted b, because reinfection at a reduced risk and asymptomatic sources saturate less than first infection from symptomatic sources (exp 25).
  - **Don't reuse tb_LAI_TPT's old `beta_ode_from_tb`.** It took −ln(1 − p) per contact, which is K·b, the low mapping above.
  - **At the v4 track's earlier pins (starsim `80c81f53`, exps 12–25), transmission differed:** only rr·b saturated, κ and the other factors scaled the chance linearly, and the network ODE applied the susceptibles' saturation to every transition, so it under-transmitted reinfection (set B ran at 1.20× the ODE's prevalence; exp 18). Converting b and each rr, with κ unchanged, was then exact (1.000 ± 0.006; exp 22). That's why `beta_edge_from_ode` and `rr_edge_from_ode` exist; they are kept so those experiments can be rerun.
- **Evidence:** [exp 25](experiments/25_starsim_network_fix/SUMMARY.md); before Starsim's fix, [exp 12](experiments/12_v4_setup/SUMMARY.md), [exp 18](experiments/18_network_ode/SUMMARY.md) and [exp 22](experiments/22_network_conversion/SUMMARY.md); [proposal 01](proposals/01_network_beta/proposal.md) and [proposal 03](proposals/03_network_reinfection/proposal.md), which Starsim's fix resolves.

## 2. Latent progression: two states with remote progression

**Tentative (user, 2026-11-05): option B of the [options note](proposals/02_latent_progression/options.md), for now.** v4's two latent states, where remote infections progress at a fraction φ of the recent rates:

| From | To NON | To ASY | To remote | To cleared |
|---|---|---|---|---|
| Recent (`infection`) | `inf_non` | `inf_asy` | `k_latent` | `inf_cle` |
| Remote (`infection_remote`) | `inf_non_remote` = φ · `inf_non` | `inf_asy_remote` = φ · `inf_asy` | — | `inf_cle` |

```python
phi = 0.01  # Remote progression ÷ recent; swept for now
tb = tbsim.TB(inf_non=inf_non, inf_asy=inf_asy, k_latent=k_latent,
              inf_non_remote=phi*inf_non, inf_asy_remote=phi*inf_asy, ...)
```

- **φ > 0, always.** With φ = 0 a remote infection never progresses, so the model is effectively a single latent state with raised clearance, outside tb_LAI_TPT's prior for clearance. Set aside (user, 2026-11-04).
- **φ for now:** sweep a couple of values, about 0–0.03 (up to 0.1 if clearance may rise within its prior; [exp 16](experiments/16_two_state_vs_lai_tpt/SUMMARY.md)). Calibrate it eventually; it may only be identifiable with all the targets, burden data included. Exp 20's calibration without treatment (prior 0–0.1, five targets: burden and progression) didn't identify it. The likelihood is flat for φ from 0.01 to 0.1, so its posterior (0.008–0.095) reflects the prior.
- **Fitting:** fit the recent rates and `k_latent` to the progression targets (convention 4), not by converting tb_LAI_TPT's `k`. The two models aren't the same, and tb_LAI_TPT's `k` was fitted with v0.10's monthly bias.
- **Pitfalls:**
  - **Set both remote rates explicitly.** v4's defaults are `inf_non_remote=None` (the same as `inf_non`, so no front-loading to NON) and `inf_asy_remote=0`.
  - **Our φ is not v4's `phi`,** which is the treatment-failure rate.
  - **`k_latent=0`** (v4's default) means no remote state at all.
- **What would reopen it:** see the [options note](proposals/02_latent_progression/options.md#decision-tentative). Examples: the full recalibration can't fit the data within the priors, or the underlying behaviour lacks face validity against tb_LAI_TPT's.

## 3. Latent reinfection and superinfection

**Mirror tb_LAI_TPT: every relative risk of reinfection is π** (≈ 0.24 in tb_LAI_TPT's best fit). In v4:

| Parameter | Who | v4 default | Set to |
|---|---|---|---|
| `rr_reinfection_cleared`, `rr_reinfection_rec`, `rr_reinfection_treat` | Cleared, recovered, treated | 1.00, 0.21, 3.15 | π |
| `rr_reinfection_inf` | Remote latent (→ recent) | 0.21 | π |
| `rr_superinfection_latent` (with strains) | Recent latent, new strain | 1.0 | π |
| `rr_superinfection_non` (with strains) | Non-infectious TB, new strain | 1.0 | π |

- **The rule in v4:** reinfecting a remote infection makes it recent again. Reinfecting a recent one leaves it recent, which is what a clock reset means for a state without memory. With φ = 0.003–0.03 it adds 83–93% as much progression as tb_LAI_TPT's model solved exactly (continuous time). Against tb_LAI_TPT as run (v0.10, monthly `dt`), which overstates progression after each infection, it's 75–84%. Either way that's about 0.5% of cumulative progression at set B's force of infection (exp 17).
- **Multistrain: to revisit later** (user, 2026-11-05). The aim is v0.10 `TBResistant`'s behaviour where possible. The table above gives its single σ; what still differs is in the [options note](proposals/02_latent_progression/options.md#with-multiple-strains-drug-resistance), for example that v4 has no strain counts.

## 4. Progression targets

tb_LAI_TPT's targets, from household-contact studies (Ferebee 1970, Sutherland 1968):

- **ProgressionY1** = B(1) = 0.0523, log-space σ 0.094;
- **ProgressionRatio** = B(1) / B(10) = 0.663, log-space σ 0.071.

B(t) is the share of a cohort, all latent at t = 0, that has ever reached asymptomatic TB, with no transmission, reinfection or deaths. z = log(model ÷ target) ÷ σ.

- **Compute them exactly in v4:**
  - `tbode4.first_passage` or `tbode4.progression_targets` (`v4/tbode4/latent.py`), a deterministic chain;
  - or v4's own ODE cohort, `tbode4.make_sim(beta=0, solver='ode', init=dict(infection=1.0), mu=0, replace_tb_deaths=True, ...)`, which matches the chain to 2.3e-6.
- **tb_LAI_TPT computed them with v0.10's monthly ABM** (`cohort_progression.py`). That overstates early progression (exp 08), so its calibrated values don't carry over as is. At the same parameters, the exact model gives 8% less lifetime progression ([exp 16](experiments/16_two_state_vs_lai_tpt/SUMMARY.md)).
- **Weighting:** fit to the data matters much more than consistency with tb_LAI_TPT as run (user, 2026-11-05).

## 5. Incidence: first entry to asymptomatic TB, counted from transitions

**Decided (user):**

- **Count from transitions,** not from end-of-step snapshots (2026-10-13).
- **Count only the first entry to asymptomatic TB in each episode,** per person-year, as tb_LAI_TPT does (2026-11-05). Re-entries after ASY → NON → ASY don't count.
- **Count relapses after treatment as new episodes** (2026-11-09), as tb_LAI_TPT and WHO do. A relapse goes straight to symptomatic TB, so the first-entry rule alone would miss it. A failed course continues the same episode. Implemented in [exp 23](experiments/23_treatment/README.md).

**Why:**

- **Transitions:** at monthly `dt`, snapshots miss 3.3% of episodes, because they're brief ([exp 11](experiments/11_incidence_counting/SUMMARY.md)).
- **First entry:** this is tb_LAI_TPT's definition (`IncidenceTracker`). Re-entries are about half of all entries (46% in set A, 50% in set B at 500/100k), because people leave ASY for NON quickly (`asy_non` ≈ 1.7 per year). So counting every entry roughly doubles incidence and halves prevalence ÷ incidence ([exp 19](experiments/19_v4_incidence/SUMMARY.md)).

**Code:**

- **v0.10, done:**
  - **ODE:** `tbode.TBODE`'s `incidence_py` counts entries to ASY from latent infection and from NON0, the non-infectious people not yet asymptomatic in this episode (`tbode/ode.py`). NON0 is a split of NON with the same rates, so it doesn't change the dynamics.
  - **Agents:** `tbode.TBExact`'s `new_episodes` (`incidence_event_py` in `tbode.compare`).
- **v4, done ([exp 19](experiments/19_v4_incidence/SUMMARY.md)):**
  - **ODE:** `tbode4.fastode`, a standalone copy of v4's ODE with NON split into NON0 and NON1 (identical rates). `flows(x, p).incidence` counts first entries; `summary()` gives the calibration outputs. It reproduces v4's ODE (`v4/tests/test_fastode.py`; rerun after bumping the v4 pins). v4's own declared model still has a single NON state.
  - **Agents:** the `Incidence` analyzer in `experiments/19_v4_incidence/run.py`, with a per-agent flag for "has been asymptomatic this episode". It matches the ODE per prevalent case within 0.4%.
  - **Don't use** `v4/common.py`'s `outputs()` for incidence. It counts every entry to ASY, and with the two-state model it also misses remote latent → ASY.
- **Open:** whether calibration targets should leave out brief subclinical episodes. If so, define the rule by duration in both models, not by step boundaries.
- **Notifications** are counted from transitions too ([convention 9](#9-treatment)).

## 6. Starting and comparing runs

- **Start agents at the ODE's equilibrium** (`init=` in v4, exact) rather than burning in. Near threshold the approach to equilibrium is slow.
- **Compare proportions, not counts.** Use the same outputs on both sides: state shares, prevalence (ASY + SYM), TB mortality, and incidence as in convention 5. ABM infection counts include reinfections.
- **Reps:** show the mean ± SE across seeds and a 10–90% interval, with enough reps that the SE is small against the gap being tested. Near threshold, the spread across reps is about 14% of prevalence at 50k agents.
- **v4 seeds are deterministic:** reps with the same seed and code repeat a run, so extra reps need new seeds.
- **Step:** v4 agents match the ODE at monthly `dt`. v0.10's `tbsim.TB` doesn't, because of its step ordering and start-of-step hazards (exps 03–08); use `tbode.TBExact` there.

## 7. Versions

- **Pin tbsim and starsim to exact git commits** in `pyproject.toml` / `uv.lock`, not editable checkouts shared with other projects. tbsim v4 still reports `__version__ = '0.10.3'`, so only the commit identifies it.
- **Record the versions with every run's outputs** (`tbode4.save_versions`).
- **After bumping the pins,** rerun an anchor test like `v4/tests/test_anchor.py` (the v4 ODE reproduces the reference ODE).
- **After bumping the pins, also check how results are indexed.** Starsim `d83f4f87` moved a step's flows from the index of the step's end to the index of its start, while states stayed at their times; code that dates flows (e.g. yearly means) then shifts them by a step. Check that a flow at index i equals the change in its source's state from i to i + 1 (exp 26).
- **From starsim `784457c8` (4.0.0rc7), the ODE reads a time-varying branch probability at mid-step,** as it does a rate; earlier pins read it at the step's start. A probability that changes over time (e.g. `TBTreat`'s `tx_success`) then shifts by half a step: under 0.05% in exp 35's model, none in v13's, which has none (exp 42). `v4/tests/data/tbtreat_reference.npz` was remade then.

## 8. Calibrating the ODE: Starsim's ODE with ages, with SMC

**What:** calibrate v4's own model (e.g. `TBTreatV12`) through Starsim's ODE, with ages and demography (convention 10): single-year age groups aged by cohort, one RK4 substep (four where the force of infection is high), and the longest step that divides the treatment phases. Agents and the calibration then run one implementation of the model. Sample the posterior with likelihood-tempered SMC (sequential Monte Carlo, `ss.fitting.smc()`), with longer moves than its default.

**Why:** with v13's course, this is within 0.07% of `tbode4.fastode_age` (a standalone copy of the model with exact aging) on every target at three parameter sets, within 0.08% of exact aging on exp 37's targets, and 2.6× faster: about 0.5 s per draw against 1.3 s. Weekly agents match it as closely as they match `fastode_age` ([exp 43](experiments/43_starsim_ode_engine/SUMMARY.md)). A standalone copy needs every feature written twice.

**The setup:**

- **The sim:** `sim.stratify(age=tbode4.age_edges(1.0), sex=tbode4.sexes)`, `ss.Sim(aging='cohort')` (everyone moves up one group at once each year), `solver=ss.solvers.ode(substeps=1)`, demography from `tbode4.ode_demographics()`.
- **The step:** the longest that divides the treatment phases (convention 9; `tbode4.phase_lengths()`): 2 months for v13's course, about 0.5 s per draw; monthly if phases are shorter, about 1.05 s.
- **One RK4 substep, not Starsim's automatic choice,** which costs 2.4× for no change in the targets. RK4 (fourth-order Runge–Kutta) integrates the continuous flows within each step; a substep is one RK4 pass, and one pass across the whole step is accurate for these rates (within 1e-5, exp 38).
- **Four substeps where the force of infection is high:** rerun a draw with `substeps=4` if its largest force of infection on susceptibles × the step, β·(κ·A + S)·h with states as shares of the population, exceeded 0.5 at any step. Above 1, one substep can be badly wrong: prevalence as low as 4% of the right value at 2-month steps, in prior draws where 10–35% of people have TB. Four substeps are within 0.003% there. Only prior draws far from the posterior reach it (exp 45's posterior draws stay below 0.025), so it costs extra early in a calibration and almost nothing after. Keep the check in the model's run function, not only in the calibration, so runs that leave the posterior's region (e.g. counterfactual scenarios) are covered too ([exp 45](experiments/45_smc_exp37/README.md), stage 0).
- **`beta`'s bounds:** tbsim's `TB` declares `beta` with bounds [0, 50], and Starsim refuses to build a sim with a value outside a parameter's bounds. Where a prior goes above 50 (exp 37's and exp 49's run to 100, later ones to 60), pass `beta=ss.par(ss.peryear(value), bounds=[0, 200])`; the value is used as before. Drafted upstream as [proposal 08](proposals/08_beta_bounds/proposal.md).
- **Each draw's start:** a 100-year run in the same setup with 1950's demography frozen and no treatment, from the untreated equilibrium without ages (exp 32's `untreated_equilibrium()`); then `tbode4.settled_start()` gives the `init=` tables for 1950–2041. Its targets match a shared start table to within 0.008%. 100 years gives the same targets as 200 to 0.002% (exp 31).
- **Accuracy by year:** prevalence, population and TB deaths within 0.22% of exact aging (`fastode_age`: 0.01%), against 0.08% on the targets.

**Outputs by age: read them on 1 January, or split the boundary group.** Starsim moves everyone up a group at the start of each year, so between moves the group for age a holds the cohort reaching age a that year (convention 10's pitfall). Results by group are by completed age only on 1 January, just before the move. For cuts by age taken over a year (flows by age, yearly means, survey windows), count a share f of each boundary group in the older age group, f the years since the move (exp 44's `broad()` and `adult()`). Unsplit, outputs by age were 1–5% off on average over windows (up to 14% in the 65+ share between moves); split, within 0.5% at every step.

**Workflow** (`experiments/20_ode_calibration/calib.py` and `run.py`, reusable):

1. **Coverage check:** about 5,000 prior draws. Does each target's interval fall inside the spread of the model's outputs? The check passes on each target's own coverage. Don't require some draw to satisfy every target at once (user, 2026-12-16): with many targets, random prior draws rarely manage it even when calibration does. With v14's 15–17 targets over 29 parameters, none of 2,000–4,000 draws did, while point fits and posteriors met them all (exps 46, 47, 49, 50). Report how many targets the best draws miss, for information. A target out of reach is a model or prior problem, not something calibration can fix (exp 20's mortality ÷ incidence without treatment).
2. **Re-identification:** the sampler on synthetic targets from a known parameter set. It should recover the truth's best fit, and cover the truth in most marginals. A truth outside its interval can mean the parameter isn't identified; check whether the likelihood is flat in it (φ in exp 20).
3. **Real targets.**

**Settings and likelihoods:**

- **SMC** (user, 2026-12-10 and 2026-12-16; [exp 45](experiments/45_smc_exp37/SUMMARY.md), [exp 49](experiments/49_smc_v14/SUMMARY.md)): `ss.fitting.smc(samples=1000, moved=0.9999, max_moves=100)`, on the unit cube mapped to the priors (points outside the cube get zero prior density and aren't run). It raises the likelihood's weight β from 0 to 1 in stages, each keeping half the draws' effective sample size, then resamples and moves the draws by MCMC until each has moved with probability `moved`; it stops at β = 1, with 1,000 equally weighted posterior draws and an estimate of the log evidence.
  - **Longer moves, not more draws.** With the default `moved=0.95` (about 12 steps per stage), two seeds agreed on 11 of 21 parameters on exp 37's calibration, and 2,000 or 4,000 draws were no more reproducible. With `moved=0.999` (about 27–29 steps; the default cap of 20 would stop it short) they agreed on all 21, median gap 0.14 posterior SDs. IMIS's seeds agreed on 9. On v14's 29 parameters (exp 49), `moved=0.999` gave agreement on 26; `moved=0.9999` (about 35 steps) on all 29, median gap 0.17.
  - **`moved` sets the steps; `max_moves` is only a cap.** With acceptance a, a stage takes the smallest k with (1 − a)^k ≤ 1 − `moved`: at a ≈ 0.23, 26 steps for 0.999 and 35 for 0.9999. In exps 45 and 49 the cap never bound. Keep it well above the expected steps, so it stops only a stage whose acceptance collapses.
  - **Save the state after each stage** (exp 49's `smc_staged`, a step-for-step copy of `smc()`, checked identical to it), so a stopped run resumes losing at most one stage.
  - **Cost:** exp 37's model at `moved=0.999`: about 242,000 proposed points per seed, of which about 100,000 are model runs (the rest fall outside the prior); 25 minutes on 150 zebra workers at 2-month steps. v14's model at `moved=0.9999`: 389,000 points and 170,000 model runs per seed, about 100 minutes. IMIS took about 310,000 runs per seed and still hadn't met its stopping rule at 300 iterations.
  - **Parallel runs:** the evaluation pool is created in the script's `__main__`, with a fresh worker for every draw and a memory guard (CLAUDE.md, Environment; exp 45's `run.py`).
- **`beta`'s prior: log-uniform 2–60** for calibrations after exp 49 (user, 2026-12-16). Exp 49's posterior reached at most 40 (median 16), and draws above 40 caused 84–90% of the reruns at four RK4 substeps. 60 leaves room for model changes that raise `beta`. Check the posterior's upper tail against it after each calibration.
- **Likelihoods:** Binomial for survey proportions, log-Normal (data σ) for ratios and the progression targets. The ODE is deterministic, so there's no simulation-noise term.
- **Progression targets:** from `tbode4.latent`'s exact chain (convention 4).
- **Targets over calendar years:** stocks on 1 January, and a year's flow as the rate over its steps × 1 year, not their sum (Starsim's weekly step is 7/365 of a year, so some years hold 53 steps; exp 37). Monthly and 2-month steps tile years exactly.

**Checking it:**

- **`fastode_age` is frozen at v13's model** (user, 2026-12-09) and is the cross-check:
  - run it at a few posterior sets of each calibration with v13's model, and compare targets;
  - rerun `v4/tests/test_fastode_age.py` after every pin bump, as a check on the engine's core dynamics.
- **Each new feature, without a second implementation:**
  - a closed-form or cohort check where one exists (as exp 40's for a course's outcomes);
  - Starsim's ODE against itself at half and a quarter of the step;
  - weekly agents, with enough reps that the SE is small against the effect checked.

  Agents share the model's declaration with the ODE, so they check the solver, not the specification; closed-form checks are the guard against a wrong rate or flow.
- **Extend `fastode_age` only where those checks are weak:** new structure (strains, coinfection), fast rates, or anything Starsim's cohort aging can't do (it refuses diseases tracked jointly, and groups of unequal width).
- **Check convergence on parameters, not only predictions:** run two seeds and compare the marginals (each median inside the other seed's central 50%, and the gap between medians in posterior SDs). With IMIS, in exps 24 and 37, two seeds agreed on every prediction but not on parameters along a ridge (`k_latent` with `inf_asy`). With SMC, also check that no stage hits `max_moves`, and compare the seeds' log evidence. With SMC the same ridge reappears as the space grows: seeds agreed on all parameters at 21 and at 29, but on 32 of 37 in [exp 53](experiments/53_calibrated_treatment_inputs/SUMMARY.md), where predictions agreed to 1-2% throughout. Whether longer moves remove that, or whether the rule should instead allow disagreement along reported ridges, is open (README, Plan item 2).

  **When seeds disagree on a parameter, establish what kind of disagreement it is before reading anything into it** ([exp 55](experiments/55_treatment_parameters_and_coverage/SUMMARY.md), section 6; `analysis.py convergence` is the reusable form). Three checks, in order:

  1. **Does it reach the predictions?** Take each seed's own median of every target's posterior predictive and compare. Agreement there means the posterior is reproducible where the data constrain it (exp 55: 1.3% of the value, against 1.5% for an arm whose parameters agreed better).
  2. **Does each seed cover the same region, or a segment of it?** Compare each seed's 95% interval for the disagreeing parameter with the pooled one, and check that each seed's median lies inside the other's 95%. A seed exploring a segment would have a narrow interval and a median outside. Covering the same region while placing its centre differently is a ridge the data do not resolve, not lost parameter space (exp 55: each seed 72-95% as wide as the pooled interval, every median inside the other's 95%).
  3. **Which parameters does it pair with?** Report the strongest correlate of each disagreeing parameter. The pairs recur across experiments (`k_latent` with `inf_asy`, +0.94 in exp 55; `asy_sym` with `sym_asy`).

  **Then pool every seed before quoting any parameter, and report the ridge rather than its marginals.** A marginal median along a ridge is a Monte Carlo draw, not a result: exp 55 read `k_latent` = 7.7 from one seed where the pooled value is 5.3.
- **Do not separate two models on less than about 1 nat of log evidence from one seed each.** The log evidence varies between seeds of the same arm by 0.02 to 1.12 across exps 51-55, so a smaller difference is within Monte Carlo error. Where a decision turns on less, run a further seed of each, or decide on grounds other than the evidence — structure, identifiability, or whether a target moves — and say which.
- **Check the weight on badly fitting points:** report the posterior's weight more than 20 below the best log-likelihood, and the log-likelihoods of resampled sets. SMC's draws are equally weighted, and in exp 45 none were that far below. IMIS gave about 1% of each seed's weight to a few initial prior draws there (exps 32 and 37), and exp 34 drew one of them as a parameter set.
- **Check identifiability:** compare each marginal with its prior. With few targets, many parameters stay near their priors (exp 20: `beta` and π constrained; φ and the non-infectious cascade not; exp 55: 19 of 37 keep more than 80% of their prior's width, median 80%, because the targets constrain combinations rather than single rates).
- **Check that no prior bound is setting a limit the data should set.** For every parameter, report the share of posterior weight within 5% of each bound; a posterior flat at the bound gives 0.05, so more than that means the prior is doing the work. Widen a bound that binds unless it is a deliberate constraint, and say which it is. In exp 55 only two of 37 exceeded 0.15: the monotone-coverage constraint, imposed on purpose and priced, and `f` at its ceiling of 0.9 — which was checked against the target it was suspected of starving (correlation −0.22, and no shift in that target among the draws at the bound) before being left alone. Exp 37 widened `tx_covg_2024` from 0.50 to 0.30 on this test, with 38-40% of the weight against the old bound.

**Earlier engines and sampler,** kept to rerun their experiments and, for `fastode_age`, as the cross-check:

- **IMIS** (exps 20–37): 10,000 initial prior draws; 1,000 draws per added component; stop at (1 − 1/e)·3,000 expected unique points in a resample of 3,000, allowing 300 iterations.

- **`tbode4.fastode`** (no ages; exps 20–24): the endemic equilibrium by a 300-year burn-in then root-finding, about 10 ms against 0.1–0.3 s through Starsim, and the same equilibria to 1e-14 (exp 19). With treatment scale-up, each draw integrated from its untreated equilibrium (about 90 ms). A draw without an endemic equilibrium gets zero likelihood.
- **`tbode4.fastode_age`** (ages and demography; exps 31–42): `run_cohort()`, exact aging by cohort with groups one step wide, at monthly steps with the force of infection at mid-step (`foi='mid'`; the start-of-step force of infection is first order and 2–4% off). Within the step, the TB transitions are one matrix exponential for every age. Within 0.1% of exact aging and 0.06% of weekly steps on every target ([exp 31](experiments/31_fastode_ages/SUMMARY.md)). Its start is `settle(years=100)` then `start_table()`; `run_rate()`, its copy of v4's quarter-year ODE, matches Starsim's within 0.15% in every year. Pitfalls of exact aging by cohort, each an error proportional to the step: a group's rate over a step is the mean of its own and the next group's; newborns need half a step of TB transitions; the step's births belong in the force of infection's denominator; steps must put WPP's age edges on the grid (quarter-year, monthly, 1/52 year). Compare runs at different steps with `calendar()` (stocks on 1 January), not yearly means of end-of-step values, which shift by half a step (up to 0.4% in a fast fall).

## 9. Treatment

**Status:** design agreed (user, 2026-11-09), to implement in our own code: a `tbsim.TB` subclass in `tbode4`, and `fastode`. Implemented as `tbode4.TBTreat` (v4's ODE and agents) and in `tbode4.fastode`; [exp 23](experiments/23_treatment/SUMMARY.md) checks it, and compares the design with tb_LAI_TPT and with tbsim v4 as it stands. The course is fixed (user, 2026-11-09): it gives about 1% less prevalence than a rate, through TB death on treatment, and v4's ODE runs it exactly. The parts that may belong in tbsim v4 itself are in [proposal 04](proposals/04_treatment/proposal.md). With death and loss to follow-up (below), the same structure is in `tbode4.fastode_age` for calibration (`tx_options()`), checked against v4's ODE and against agents directly (exp 35).

**The design:**

- **Starting treatment:** a declared transition from symptomatic TB at θ(t) = −ln(1 − c(t)) per year, where c is the annual notified coverage (the share of people with symptomatic TB starting notified treatment within a year). Make it time-varying with `ss.timeseries` and `ss.modify`, in both solvers. Using c itself as the rate understates treatment by 31–40% at c = 0.55–0.68.
- **Unnotified private treatment** (user, 2026-12-11; `TBTreatV12`'s `tx_unnotified` and `r_unnotified` options and `tbode4.v14_schedules()`, exp 46): far less explicit than notified treatment, a fudge factor with no course, phases or exits: people with symptomatic TB start it at P(t) unnotified courses per notification and are cured, or go to `relapsing`, at once. From 1995 it is tied to θ. Before 1995 (user, 2026-12-18; exp 51, `v14_schedules(pre1995=)`), a separate rate rises linearly from 0 in 1980 to ρ₉₄ courses per person with symptomatic TB per year in 1994, then fades out linearly by 2005 while the notification-linked rate builds up. A share of people on it die of TB, as on a notified course (exp 50). It is not counted in notifications; coverage counts notified treatment only. Parameters and equations: [treatment_parameters_v14.docx](methods/treatment/treatment_parameters_v14.docx), decision 13; reasoning: [private_sector_notes.md](methods/treatment/private_sector_notes.md).
- **Every start is at a rate, short campaigns included** (e.g. a month of active case finding: −ln(1 − p) ÷ D for a share p found over D years), never a pulse of people moved at one instant. `fastode_age`'s conveyor assumes that starts within a step are spread through it. A pulse at a step's start makes every course half a step too long. A high rate front-loads starts within the step: a monthly step's courses run about 1 day long when 30% of the eligible start in it, 5 days at 90% (far less at weekly steps: under 0.1 day for 30% over a month). For a campaign that treats nearly everyone eligible within one step, use weekly steps or spread it over several. Start and end campaigns on step boundaries, so a rate read at mid-step isn't smeared over a step. Agents apply a time-varying rate about half a step earlier than v4's ODE (exp 27).
- **The outcome, drawn at the start:** a person starting treatment enters `treatment_success` with probability s = adherence × efficacy, or `treatment_fail` otherwise. A time-varying efficacy then applies at its value when treatment starts.
- **Failure, back to the starting state:** one pair of treatment states for each state treatment can start from. That's exact in both solvers, with no per-person memory. Starting from symptomatic TB only, there's one pair.
- **The course:** fixed, D = 0.5 years (user, 2026-11-09): `TBTreat(course='fixed')`, the default. In `fastode`, pass `tx_stages=12`: Erlang stages approximate the fixed course, within 0.1% of prevalence (exp 23); the default, 1, is a rate.
- **After cure:** v4's `treated` state, reinfected at `rr_reinfection_treat` = π like every other reinfection (convention 3), not v4's default of 3.15 (user, 2026-11-09). Keeping a separate state costs nothing, keeps the number previously treated visible, and leaves room for a different risk later. The treatment recalibration calibrates that risk between π and 1: `rr_reinfection_treat` = π + ω (1 − π), ω ~ U(0, 1) ([treatment_parameters_v14.docx](methods/treatment/treatment_parameters_v14.docx), decision 12).
- **Relapse:** a share `p_relapse` of successes goes to `relapsing` instead of `treated`, then to symptomatic TB at rate 1/1.5 per year. People waiting to relapse can't be reinfected.
- **On treatment:** nobody transmits or is reinfected. Exp 23's model: people whose treatment will fail keep the TB death rate of the state they started from (`sym_dead`) for the course; people who will be cured don't die of TB (user, 2026-11-09). Exp 35's, below, replaces this with death on treatment from data. Count these deaths in TB mortality, and include them in any births that replace TB deaths (`tbsim.TB`'s replacement covers symptomatic TB only).
- **Notifications:** every start of treatment, counted from the transitions into treatment, so restarts after failure or relapse count again. Report notifications ÷ incidence too.

**Declaring it in Starsim v4:**

- **A plain duration is a rate:** `dur=ss.years(0.5)` is the mean of an exponential dwell time, in both solvers. A fixed time needs `dur=ss.constant(ss.years(0.5))`. Agents then leave after exactly D, and the ODE runs it as slots of whole steps, exact to the step (or as k Erlang stages, with `stages=k`).
- **A fixed exit can branch:** `ss.Transition(treatment_success, [treated, relapsing], dur=ss.constant(...), p=[None, p_relapse])` runs in both solvers.
- **No flags:** keep every part of treatment as states and transitions, not per-person flags such as `diagnosed`, `pending_relapse` or `prior_state`. Stale flags caused most of v0.10's treatment pitfalls (re-initiation, test results carried into later courses).
- **Restarting in the step of failure is correct:** v4 agents can fail and restart within one step, for a share 1 − e^(−θ·dt/2) of failures, as in continuous time.
- **Dates of results:** a flow result at index i holds the transitions of the step from t_i to t_(i+1), and a state result at index i is the state at t_i (index 0 is the starting state); see convention 7. An `ss.timeseries` change applies from the first step starting on or after its date, and monthly steps (30.44 days) don't line up with calendar months.

**Starting runs:** before treatment starts, use the untreated equilibrium with nobody on treatment. A start at a treated equilibrium needs people in the treatment and `relapsing` states and, with a fixed course, a time already on treatment (uniform over the course). Otherwise start with nobody on treatment and burn in for a few years.

**Death and loss to follow-up on treatment** (user, 2026-11-22 and 23; [exp 35](experiments/35_treatment_outcomes/SUMMARY.md)): `TBTreat`'s options; with their defaults it is exp 23's model step for step.

- **Two tracks, drawn at the start:** the cure track (a completed regimen would cure, probability c) or the fail track.
- **Phases of fixed width** (`tx_phase_dur`, 2 months; by width, not count, so regimens of different lengths are resolved alike). Give both solvers phases of whole steps adding up to the course (`tbode4.phase_lengths()`): v4's ODE rounds each fixed length to whole steps, so 3 × 2 months at weekly steps would run 3.5% long.
- **In each phase, competing exits:** TB death at μ_f (fail track) or μ_c,k (cure track; e.g. in the first phase only), loss to follow-up at h on both tracks, background death as in every state, and the end of the phase. TB death by hazard lets a better or shorter regimen change deaths through the structure; a died share drawn at the start wouldn't, and deaths only among failures can't hold reported deaths when efficacy is high.
- **Partial benefit:** on the cure track, a share q_k of those lost in phase k is cured (q of the fraction completed); the fail track's losses never are.
- **Back to the starting state:** every exit but a cure or death, for each state treatment starts from (`tx_from`).
- **By starting state:**
  - **TB disease:** TB death on treatment is set by starting state. Symptomatic TB's comes from data; asymptomatic and non-infectious TB have none unless given.
  - **Latent infection:** a course clears it with a regimen's trial efficacy (`tx_clear_latent`; the same quantity as c), to `treated`, so the health system counts these people as previously treated, but never to `relapsing`.
  - **Any other state without TB disease** (e.g. a false positive): one track, no cure and no TB death, and everyone returns to their starting state: no relapse, no reinfection protection.
  - **In every case,** natural history pauses during the course and nobody on treatment is infected (accepted simplifications).
- **From data:** WHO's "died" counts every cause, so match the model's TB and background deaths on treatment together to it. Leave "not evaluated" out of the denominator, and use all new cases (smear-negative and extrapulmonary too). For India, the died share is held constant (its trend is noise) and the lost share is linear between knots fitted to the data. `tbode4.carve_out()` solves c, μ_f, μ_c,1 and h for given overall cure, died and lost shares; `outcome_shares()` gives a course's shares exactly. `fastode_age.tx_options()` runs the same in `fastode_age`.
- **Background death in the solves, in a calibration draw** (user, 2026-12-14; exp 46): solving μ_f for WHO's died share needs the background death rate of people starting treatment, which depends on their ages in the run, so a draw estimates it before running. It's estimated as the frozen start's rate of symptomatic TB by sex and single year of age, times each year's population by sex and age (WPP's demography run once without TB), weighted by WPP's death rates. The run's died share is then within 0.03 points of the solved share, and targets within 0.3% of solving twice (once more with the run's own rate), at no extra time.
- **Parameterisation** (v13–v14; exps 41, 46): c = α × 0.95, a completed regimen's cure share, with adherence α calibrated and trial efficacy 0.95 fixed, so overall success is an output. Unnotified private treatment is separate (above).
- **Hidden failure** (user, 2026-12-07; exp 41): a prior on κ, U(0, 1), the share of fail-track completers not relapsing whose failure isn't recorded, with η (hidden failures ÷ recorded successes) an output under a weak target, Beta(2.5, 60). Solving κ from a drawn η instead made κ > 1 in 35% of draws (72% at α ≥ 0.9) and tilted α's prior.
- **The deaths rule** (user, 2026-12-07; v13 decision 10; [deaths_on_treatment_note.md](methods/treatment/deaths_on_treatment_note.md)): in each phase, the TB death hazard averaged over the two tracks among people on treatment is at most `sym_dead`, so starting treatment never raises anyone's risk of TB death; the fail track alone may die faster.
- **Returns after unnotified treatment are split** (user, 2026-12-14; exp 47, arm B). Of unnotified courses, the relapse share of notified courses starting in the same year (σ × the share completing the fail track) goes through `relapsing_unnotified` and returns to symptomatic TB at the relapse rate, counted in incidence as a relapse. The rest of r_u, failures and losses not cured, ζ's excess included, stays in symptomatic TB, moved to previously treated, and isn't a new episode. The rest are cured. This replaces sending all of r_u through `relapsing` (v14, decision 13) and the incidence weight w that exp 46 added for it. `TBTreatV12(r_unnotified_stay=)`.
- **The true-TB share of unnotified courses comes from f** (user, 2026-12-15; [exp 48](experiments/48_true_tb_share_from_f/SUMMARY.md)): τ(f) = 1 − x_u f, with x_u = 0.92 the clinically diagnosed share of unnotified courses, replaces the review's independent τ ~ U(0.3, 0.6), so over-detection and unnotified treatment share one assumption about how often a clinical diagnosis is TB. Unnotified true-TB courses per notification are P = τ V/N (V unnotified private courses of any diagnosis, N notifications), so each draw scales P by τ(f)/0.45 (`v14_schedules(p_scale=)`), and u_pre's prior, Beta(29.7, 23.1), is the drug-sales calculation with τ held at 0.45. It fits as well as the independent τ (exp 48).
- **Solved and fixed treatment inputs** (user, 2026-12-14; revised after exp 53): μ_f and h are calibrated rather than solved from WHO's recorded shares, with those shares fitted by a likelihood (the four recorded shares of courses started 2019–2023 as a Dirichlet, plus the lost share at 1999, 2003 and 2014, all at an effective cohort of 2,000). μ_f is drawn as a fraction v ~ U(0, 1) of the limit the deaths rule imposes, so the rule holds by construction and no draw is rejected for it or for μ_f < 0. The background death rate of people with symptomatic TB is still estimated from the frozen start, because the closed form that predicts the recorded shares also builds the return shares the run uses; a second pass with the run's own rate moves the died share by at most 1.5% and a log-likelihood by 0.002 (exp 53).
- **Two fixed treatment inputs stay fixed** (user, 2026-12-18), each duplicating a calibrated one: **trial efficacy** (0.95), which enters only as c = α × e with adherence α calibrated, so it is perfectly confounded; and **r** (0.05), the trial relapse rate that anchors the partial-cure curve q(f) — not the model's relapse after treatment — whose whole evidence range (1–10%) moves q as ψ does between 1.88 and 2.97, inside ψ's existing prior.

**To add later (user, 2026-11-09):**

- **Lower coverage for children,** with age structure.
- **Not planned:** transmission on treatment.

## 10. Demography: births, ages and the starting population

**What:** with age- and sex-specific fertility and mortality (e.g. WPP), agents and v4's ODE grow alike with Starsim's own defaults, at starsim `0089ac0f` (4.0.0rc5) and later. For India, agents are within 0.1% of the ODE's population through 2050 (extrapolated to exact aging), and within about 1% of its share in each broad age group (0–14, 15–29, 30–49, 50–64, 65+). With TB and treatment on top, agents match the exactly aged ODE: population within 0.4%, ratios per prevalent case within 0.6%, and prevalence within 1% overall and by age group at weekly steps (exp 33). Across 12 sets from the calibrated posterior (exp 32), agents ÷ the exactly aged ODE prevalence is 0.996–1.004 by window at weekly steps, ratios per prevalent case within 0.25%, and the calibration targets within about 0.5% on average (exp 34).

**The setup:**

- **Both solvers:** deaths as `ss.death(rate=ss.by(age, sex))`; the starting population from `ss.population(country, year)`, which gives the fraction female at each age.
- **The ODE's births:** `ss.birth(rate=ss.by(age, sex))`, at the rate for each woman's current age group, which is how WPP's rates are defined (by age at delivery).
- **Agents' births:** `ss.Pregnancy` with WPP's table as given. `ss.birth` by age is compartmental only. Its defaults read the rates at the age at delivery (`fertility_age='delivery'`: a woman conceiving at age x takes the rate for x plus the mean gestation, 0.769 years), and start the share of women pregnant that a steady state would have.
- **Births' sex:** both solvers give births the starting population's fraction female at ages 0–4 (49.06% for India 1950), unless `p_female` is given. That stands in for WPP's sex ratio at birth, which isn't used yet. The choice matters: births at 49.06% against 48.63% girls make 1.0% more population by 2020.
- **Code:** `tbode4.demog`: `ode_demographics()`, `death_rate()`, `age_edges()` and `WPP`; the starting states by age below are in `tbode4.start` (tested in `v4/tests/test_start.py`). Its `agent_demographics()`, `shifted_fertility()`, `PregnancyStart` and `joint_sex()` were workarounds for starsim `d83f4f87` and earlier, kept to rerun exps 29–32 at their pins.

**The ODE:**

- **Single-year groups aged by cohort, for calibration and for comparisons with agents** (`age_edges(1.0)`, `ss.Sim(aging='cohort')`, one RK4 substep; convention 8, exps 43–44). Against exact aging (`tbode4.fastode_age`), with outputs by age split as in the pitfall below: within 0.3% on 1 January in population, prevalence and population share by age group, at 12 sets and at weekly and monthly steps; 0.5% at the worst step; 0.08% on the calibration targets. Agents' ratios to it equal their ratios to exact aging within noise (exp 44). About 7 s per weekly run and 0.9 s per monthly run (1950–2041, one core), against 46 s and 6 s for quarter-year groups.
- **Exact aging, for comparisons that need better than 0.3%:** `tbode4.fastode_age` (exp 31), frozen at v13's model, at steps that put WPP's age edges on its grid: monthly or 1/52 year, not Starsim's weekly 7/365 (population 0.49% low by 2040 there; exp 44). Its births' female share follows Starsim's default (`Demography.birth_female_default = 'young'`).
- **Not quarter-year groups aged at a rate** (`age_edges(0.25)`, the default `aging=True`), the earlier reference. Aging at a rate (constant-rate exits) spreads a cohort's ages with variance (age × group width): against exact aging, prevalence by age group is up to 1.2% off and the 65+ share 2.9% (exp 44), at about 46 s per weekly run; all-ages prevalence and rates per case are within 0.3%. Single years aged at a rate are worse (population 1.2–1.9% high, prevalence by age up to 2.7% off; exp 30), and WPP's 5-year groups worse still (up to 7% in population, 14% in the 65+ share, 10% in prevalence by age; exp 28). With any groups, keep the rates on their own groups (map each fine group to its rate group).
- **Split by age and sex** with `sim.stratify(age=edges, sex=['female', 'male'])`: each age group starts with the population's fraction female at that age.
- **Starsim keeps every step's results by group only up to 100 MB per run;** raise `ss.solvers.Engine.group_bytes` for fine age groups at weekly steps.

**Starting TB states by age and sex** (`init=` with `ss.by(age, sex)` tables; exp 30):

- **One table by single year of age and sex for both solvers.** The ODE takes a table as coarse as its age groups or coarser. Agents need age groups no coarser than the table's bins, or they start with wrong shares when several states are given. So stratify agents by single years of age (and sex); that only affects their results and how they read the table. Starsim gives no error otherwise (unstratified agents started with 34–44% of the ODE's prevalence in exp 41), so `TBTreat` and `TBTreatV12` refuse to start from a table the sim's groups can't read (`tbode4.check_init_strata()`).
- **Give every state but susceptible,** which takes the rest. Agents refuse a share by group for every state ("the initial values sum to 0"), though the ODE accepts it.
- **Draw agents' counts in each group, don't round them.** Starsim gives each state round(share × agents in the group), which loses rare states (e.g. active TB) in small old-age groups: 65+ prevalence started at 0.49–0.73 of the ODE's with 100,000 agents. While agents' states are set, swap `Compartmental.round_preserving` for a multinomial draw seeded by the run's seed: call `tbode4.use_drawn_start()` before initializing agents.
- **For a starting state with ages,** run the ODE with the starting year's demography frozen until the shares by age settle (200 years in exp 30), and average its groups to single years: `tbode4.settled_start(sim)` on the run gives the table and the `init=` tables.

**Pitfalls:**

- **With aging by cohort, groups are cohorts, not completed ages, between moves.** Starsim moves everyone up a group at the start of each year; between moves the group for age a holds people aged a − 1 + f to a + f, f the years since the move (Starsim averages each group's rates with the group below to match, `cohort_mean()`). Results by group are by completed age only on 1 January, just before the move. For anything by age over a year, count a share f of each boundary group in the older age group and 1 − f in the younger (exp 44's `broad()` and `adult()`), which assumes ages are spread evenly within a group. Unsplit, the 65+ share was up to 14% off between moves and prevalence by age group 1–3% off on average; split, within 0.5% at every step (exp 44).
- **Count agents by age in your own analyzer, leaving out those dying in the step.** Analyzers run before `People.step_die()` removes the dead, so counting `auids` at the end of a step includes that step's deaths (up to 0.3% of the population per month for India 1950; exps 30 and 33 counted them). Leave them out with `people.alive.uids`, which is already False for them, or by `ti_dead`/`ti_removed` at or before the current step (exp 34's `AgeCounts`). `people.female.uids` and other people's states include them too; disease states don't (they are cleared at death). [Proposal 11](proposals/11_analyzer_dead/proposal.md) (sent 2026-12-11) asks Starsim to document it.
- **Ignore `ss.Pregnancy`'s warning that births are made twice** with `ss.death`: a false positive. Its miscarriage and stillbirth results also miss losses at the mother's death; count them by balance if needed.
- **Results renamed at starsim `0089ac0f`:** the population's deaths are `death` (was `died`), births have a top-level `birth`, and `emigrated` is gone.
- **The ODE smooths sharp features of the age distribution** (e.g. the steps of a 5-year starting population, or the join between those alive at the start and those born after), so its broad age shares cycle by up to about 1% against agents' as these pass group edges.

**Upstream:** [proposal 06](proposals/06_pregnancy/proposal.md)'s changes (the fertility age, the start's share pregnant, the compartmental solver's sex split and births' sex, losses at the mother's death, the warning, 64-bit ages) are in starsim `0089ac0f` (PR #1625). [Proposal 07](proposals/07_starting_states/proposal.md) (sent 2026-12-11) asks for drawn starting counts and for shares read per agent to be drawn from all states at once; until then, keep `tbode4.use_drawn_start()` and the single-year table.

**Evidence:** [exp 28](experiments/28_age_demography/SUMMARY.md) (the gap, and single years against 5-year groups); [exp 29](experiments/29_pregnancy_timing/SUMMARY.md) (its parts, and workarounds at earlier pins); [exp 30](experiments/30_tb_corrected_demography/SUMMARY.md) (with TB and treatment, the ODE's widths with TB, and the starting states); [exp 33](experiments/33_starsim_rc5_demography/SUMMARY.md) (Starsim's defaults without workarounds, demography alone and with TB); [exp 34](experiments/34_calibrated_demography_agents/SUMMARY.md) (agents across the calibrated posterior); [exp 43](experiments/43_starsim_ode_engine/SUMMARY.md) and [exp 44](experiments/44_cohort_ode_reference/SUMMARY.md) (single-year groups aged by cohort).

## 11. Calibration targets: the disease the model represents

**What:** the model's active TB is infectious pulmonary TB in people without HIV, with no extrapulmonary TB and no HIV. So restrict every target from WHO's estimates to that disease (India; WHO's files of 2026-03-26; rates per 100,000 of the whole population):

| Target | Definition |
|---|---|
| Prevalence, 15+, 2020 | National survey (2019–2021), pulmonary TB confirmed by sputum: 310.3 per 100,000 aged 15+. Binomial |
| Prev_to_Notif | That prevalence ÷ pulmonary notifications, new and relapse, bacteriologically confirmed or clinically diagnosed, in **2019** (121.1): 2.56 years. Model: 15+ prevalence on 1 January 2020 ÷ (treatment starts at all ages over calendar 2019 × (1 + `over_detection`)) |
| Prev_to_Inc | That prevalence ÷ (WHO's incidence, every form, × p), 2020: 2.10 years. HIV-positive TB stays in the incidence |
| Mort_to_Prev | HIV-negative TB deaths, pulmonary-scaled and averaged over 2019–2021, ÷ that prevalence: 0.0537 per year, log-Normal σ = 0.171. Model: mean all-ages TB deaths over calendar 2019–2021 ÷ 15+ prevalence on 1 January 2020 |
| Inc_Ratio, Mort_Ratio | HIV-negative incidence and TB deaths, 2024 ÷ 2015: 0.811 and 0.732 |

- **p = 0.750,** the pulmonary share of new and relapse notifications, 2021–2024 mean. It scales levels and cancels in the ratios of incidence and deaths, so it assumes WHO's incidence trend holds for pulmonary TB, and that extrapulmonary TB is as fatal as pulmonary.
- **Ages:** a 15+ numerator over an all-ages denominator per person of the whole population, the same in the data and the model.
- **The notification year is 2019,** the survey's first year and the last before COVID's disruption (2020: 82.3 per 100,000). The model has no disruption, so matching 2020 forces coverage low in every year.
- **`over_detection`** (reported notifications ÷ true treatment starts − 1) has prior U(0, 0.5). If a share f of clinically diagnosed pulmonary cases were false positives, over-detection would be x·f/(1 − x·f), where x is the clinically diagnosed share of pulmonary notifications (0.46 in 2020). The bound then corresponds to f ≈ 0.73.
- **Over-detection by sector** (user, 2026-12-14; decision 14 of [treatment_parameters_v14.docx](methods/treatment/treatment_parameters_v14.docx)): with the treatment recalibration, one calibrated f, the share of clinical diagnoses that aren't TB, replaces `over_detection`'s prior. Each sector's over-detection is x_k f/(1 − x_k f), x_k its clinically diagnosed share of pulmonary new and relapse notifications, fixed at 0.30 (public) and 0.65 (private) since f absorbs their level. They combine by the private share of notifications s(t), zero before mandatory notification in 2012 and levelling off at 0.33: 1/(1 + od(t)) = (1 − s)/(1 + od_pub) + s/(1 + od_priv). Over-detection then rises with private notification ([private_sector_notes.md](methods/treatment/private_sector_notes.md)).
- **2024 notified treatment coverage** has prior U(0.30, 0.95); at 0.50 it bound the posterior.
- **Notif_Ratio** (user, 2026-12-14; decision 16 of [treatment_parameters_v14.docx](methods/treatment/treatment_parameters_v14.docx)): with the treatment recalibration, pulmonary notifications 2024 ÷ 2015, counted as Prev_to_Notif's (new and relapse plus ret_nrel scaled to pulmonary), 1.42, log-Normal σ = 0.10. One ratio, as wide as Inc_Ratio and Mort_Ratio, not a yearly series: year-on-year changes are mostly reporting noise, and burden has no yearly targets. The central value splits the difference made by 2014–2016's clinically diagnosed relapses (1.36 with them, 1.475 without), which look like a reporting artefact.
- **With v14's treatment** (user, 2026-12-04 to 2026-12-18; [treatment_parameters_v14.docx](methods/treatment/treatment_parameters_v14.docx), decisions 7–9; exps 46, 50, 51):
  - Prev_to_Notif's notifications add WHO's other previously treated cases (`ret_nrel`, pulmonary-scaled), since the model's treatment starts include them: 2.25 years (95% 1.77–2.88).
  - The previously treated share of pulmonary notifications in 2019, broadened to span the survey's share of prevalent TB: Beta(15.5, 59.5), 95% 12.4–30.5% (exp 51). WHO's own 15.5%, Beta(84, 460), was used in exps 46–50. The prevalence share is an output.
  - Treatment outcomes over courses started 2019–2023: recorded failure, relapse within 12 months of cure, and η (above, convention 9).
  - Incidence and TB deaths 2015 ÷ 2005, 0.790 and 0.545, log-Normal σ 0.137, the incidence ratio capped at 1 (exp 50).
  - The prevalence target needs no change: it already excludes the survey's 118 cases on treatment.
- **Mortality is measured against prevalence, not incidence** (user, 2026-12-18; exp 54). Mort_to_Prev replaces Mort_to_Inc, which left the mortality level unconstrained: the model's incidence runs high (Prev_to_Inc 1.61 against 2.10), so pegging deaths to it let TB mortality run 1.8 times WHO's while the target itself was met. Prevalence is measured directly by the survey and fitted, so it holds the level. Details:
  - **The three-year mean, not one year.** 2019–2021 is the survey's field period, so the denominator already averages over it, and it keeps the target off WHO's COVID wobble: India's HIV-negative TB mortality in 2020 is 7.7% below a straight line through 2019 and 2021, where the three-year mean is 2.6% below. WHO's incidence has no such dip (0.6–0.8%), so Prev_to_Inc stays at 2020.
  - **σ covers both terms:** WHO's bounds on the averaged mortality (0.128) and the survey's sampling error (0.114). Unlike Mort_to_Inc and both mortality ratios, this ratio does not cancel p, so it carries the assumption that extrapulmonary TB is as fatal as pulmonary. σ is conservative in one respect: WHO's post-2021 India estimates are informed by the same survey, so the terms are positively correlated.
  - **The ratio targets' σ are left alone** (user, 2026-12-21). They are tighter than independent years would allow (0.120 and 0.137 against 0.183 and 0.194), which is right because WHO's year-to-year errors are strongly correlated — that correlation is what a ratio exploits.
  - **One level target, not several.** WHO's uncertainty at different years is largely the same systematic uncertainty, so a second level target would count it twice and over-weight mortality against the other targets. Instead every calibration checks its mortality against WHO's 95% bounds at 2005, 2015, 2020 and 2024 as a diagnostic.
- **The untreated TB death rate falls exponentially** (user, 2026-12-18; exp 54) between its two calibrated endpoints, `sym_dead_1995` and `sym_dead_2024`, rather than linearly: `sym_dead(y) = sym_dead_1995 · e^(−λ(y − 1995))` with λ = ln(1995 ÷ 2024 values) ÷ 29, constant outside 1995–2024. The endpoints and their reparameterisation (`sym_dead_2024 = sym_dead_1995 − frac × (sym_dead_1995 − 0.05)`) are unchanged. It is preferred on evidence under either mortality target, and it is what lets the model reach Mort_to_Prev: it allows a steeper fall in 1995–2005 and a lower level late. It does not tilt the recent trend — the death rate's 2024 ÷ 2015 ratio is 0.65–0.68 under either shape.
- **The other targets** (share asymptomatic, prevalence 2040 ÷ 2020, the progression targets of convention 4) are unchanged from exp 24.

**Pitfall:** the model's treatment starts include restarts after a failed course, which WHO's new-and-relapse notifications leave out.

**Open:** mortality still runs above WHO's at 2005 and 2020 (1.38 times its central estimate at 2005 and 1.30 at 2020, inside the bounds at 2015 and 2024; exp 54), Mort_Ratio stays low (0.619 against 0.732, inside its interval), and the model's notifications fall while the data's rise.

**Evidence:** [exp 36](experiments/36_pulmonary_hivneg_targets/SUMMARY.md) (pulmonary, HIV-negative targets); [exp 37](experiments/37_notif2019_coverage_bound/SUMMARY.md) (2019 notifications, the coverage prior, agents at the posterior); [exp 54](experiments/54_mortality_target_and_shape/SUMMARY.md) (Mort_to_Prev, and the exponential fall in the TB death rate).
