# fastode_age: why, what for, and why it's fast

*3 December 2026.*

`tbode4.fastode_age` is a standalone ODE of v4's TB model with ages and India's demography, written for calibration. It runs a draw in about 1.1 s, against about 15 s through Starsim's ODE, and is checked against v4's ODE and agents rather than replacing them.

## Why we built it

Calibrating with IMIS needs hundreds of thousands of model runs, and with ages and demography Starsim's ODE took about 15 s each: about 11 days per IMIS run on the laptop's 4 cores.

- **The first version, without ages:** `tbode4.fastode` ([exp 19](../../experiments/19_v4_incidence/)) reproduces v4's ODE to within 1e-14 at equilibrium, about 30× faster (6–14 ms against 0.1–0.3 s). It ran the calibrations of [exp 20](../../experiments/20_ode_calibration/) and [exp 24](../../experiments/24_treatment_calibration/).
- **Why ages became necessary:** India's demography raises the ODE's burden 1.2–1.6× ([exp 28](../../experiments/28_age_demography/)), and the prevalence targets are for ages 15+. So the calibration had to be redone with ages.
- **The age version:** `tbode4.fastode_age` ([exp 31](../../experiments/31_fastode_ages/)) takes about 1.1 s per draw at monthly steps. It is within 0.1% of exact aging in every output and age group, and within 0.06% of its own weekly-step results on every calibration target. Through Starsim's ODE, the same draw took about 15 s: 7 s for 1950–2041 and up to 11 s for the starting state (timed on zebra, at starsim `d83f4f87`).

## What it is used for, and what it isn't

It is used only to calibrate. v4's model, run through Starsim, stays the reference definition, and `fastode_age` is checked against it.

**Used for:**

- **IMIS calibration:** [exp 32](../../experiments/32_demography_calibration/), [exp 36](../../experiments/36_pulmonary_hivneg_targets/) and [exp 37](../../experiments/37_notif2019_coverage_bound/). Each draw runs its own 100-year frozen start, then 1950–2041, and computes the targets. About 2 h per IMIS run on zebra's 160 cores. These are rough IMIS calibrations for now; we will probably move to history matching, which should speed up calibration.
- **The treatment recalibration** being set up ([treatment parameters](../treatment/)).

**Kept honest by:**

- **A test against v4's ODE:** [v4/tests/test_fastode_age.py](../../v4/tests/test_fastode_age.py) runs its copy of v4's ODE against Starsim's, live, and is rerun after every pin bump.
- **Agent checks at posterior draws:** at 12 sets from exp 32's posterior, v4's ODE is within 0.25% of `fastode_age`, and weekly agents match the exactly aged ODE (prevalence 0.996–1.004 by window; [exp 34](../../experiments/34_calibrated_demography_agents/)). Agents also match `fastode_age` directly at weekly steps with death and loss to follow-up on treatment ([exp 35](../../experiments/35_treatment_outcomes/)), and the parameter mapping holds within 0.21% at exp 37's posterior.

**Not used for:**

- **Anything needing contacts or agents:** networks, households, contact-targeted interventions, stochastic or small-population outcomes. It mixes homogeneously only.
- **Defining the model:** each feature is built in v4's model first, and `fastode_age` copies it.
- **Scenario analysis:** not decided yet. It could run scenarios that need no agents, but nothing has used it that way.
- **Upstream:** it's our own code, not proposed for Starsim or tbsim.

## Why it's faster

Three things, all from it being written for one model rather than any model.

1. **Being specialised is worth 2.5–4.5× on its own.** Exp 31 also wrote a straight copy of v4's ODE: the same quarter-year age groups and aging flows, solved in continuous time. It ran in 1.5–2.8 s against Starsim's 7 s for the same years. Starsim's ODE builds its equations from a declared model and handles any stratification, network, intervention and result by group; a hand-written copy of one model skips that generality.
2. **One small matrix serves every age.** TB's rates are the same at every age, so each step builds one transition matrix (33 × 33: 25 compartments for people, 8 that count flows) and takes its matrix exponential three times. One matrix product then applies it to all 2,402 age-and-sex columns at once; death by age is a survival factor per column. The matrix exponential solves each month exactly, with only the force of infection approximated (at mid-step, a predictor-corrector), so monthly steps are accurate: errors fall about 10× per 3× smaller step.
3. **Aging is a shift, not a flow.** Age groups are one step wide, so at each step's end everyone moves up one column: exact aging by cohort, at no cost. Starsim's ODE ages people out of each group at a rate, which needs fine groups (quarter-year) to be accurate and is still about 0.5% off exact aging.

The starting state is cheaper too: each draw needs its own 100-year frozen run, up to 11 s through Starsim and part of the 1.1 s here.

## Where the advantage would shrink

The speed rests on sharing one matrix across ages, and on keeping a hand-written copy in step with v4's model.

- **More compartments cost more than more ages.** Ages add columns; compartments enlarge the matrix, whose exponential grows roughly with the cube of its size. Tracking previous treatment (a copy of 8 TB states, for two proposed targets) would take a draw from about 1.1 s to about 1.5 s by our estimate, still well ahead of Starsim's ODE.
- **Rates varying by age need one matrix per age band.** Infectiousness by age (e.g. no transmission under 10) only reweights the force of infection and costs nothing. Coverage, susceptibility or progression by age need one matrix per band, so 2–3 bands would cost roughly 1.5–2.5× (an estimate). Rates varying at every single year of age would remove most of the advantage.
- **Two copies of the model.** Every feature is written twice, in v4's model and in `fastode_age`, and tested against each other. As features accumulate, this is likely to matter more than run time. If Starsim's ODE became fast enough for IMIS with ages, the case for `fastode_age` would weaken.
