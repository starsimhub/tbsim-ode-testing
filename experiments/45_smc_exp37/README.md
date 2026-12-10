# 45: Starsim's SMC on exp 37's calibration

**Status:** run; findings in [SUMMARY.md](SUMMARY.md). The IMIS arm in reserve wasn't needed.
**Track:** v4 (`v4/.venv`; tbsim `origin/v4` @ `1fa92cf`, starsim `origin/v4` @ `784457c8`, 4.0.0rc7). Exp 37 ran at tbsim `a2ae583` and starsim `0089ac0f`.
**Run on:** the laptop for stage 0 and the summaries; zebra for the prior draws in stage 0 if needed, and for the SMC runs.

## Why this experiment

Calibrations here sample the posterior with IMIS (incremental mixture importance sampling; CONVENTIONS.md 8). IMIS draws from a mixture of Gaussians that it grows around the best-fitting points, and weights each draw by posterior ÷ mixture density. In the last calibration with ages and demography ([exp 37](../37_notif2019_coverage_bound/SUMMARY.md)), run with this repo's full IMIS protocol:

- **Neither seed finished.** Both stopped at the 300-iteration limit (about 310,000 model runs each), before IMIS's own stopping rule was met, as in exps 32 and 36. IMIS might do better with more iterations; how many it would need isn't known.
- **The two seeds disagree on parameters,** though not on predictions. Each median falls inside the other seed's central 50% for only 9 of 21 parameters, mainly the natural history, which the targets don't pin down (the latent and subclinical rates, `sym_dead`, efficacy in 1995).
- **Some badly fitting draws carry weight.** 1.2% and 0.7% of each seed's weight sat on draws with log-likelihood more than 20 below the best. IMIS gives large weights to initial prior draws where the mixture's density is low, and exp 34 drew one such point as a parameter set.

Likelihood-tempered SMC (sequential Monte Carlo) is the candidate replacement ([exp 39](../39_imis_smc/SUMMARY.md), Cliff's). It samples prior × likelihood^β, raising β from 0 (the prior) to 1 (the posterior) in stages. Starsim's version (`ss.fitting.smc()`):

1. **Starts** with a set of draws from the prior: its sample (1,000 draws by default, `samples=`). The draws are often called particles.
2. **Chooses the next β** as large as it can while the reweighted sample keeps an effective sample size of half its draws (`ess=0.5`). Steep likelihoods therefore take more, smaller stages.
3. **Resamples** the draws by those weights, which duplicates good draws and drops poor ones.
4. **Moves** every draw with MCMC steps (proposals accepted or rejected by prior × likelihood^β), until each draw has moved with a chance of at least 0.95 (`moved=0.95`), or for at most 20 steps (`max_moves=20`). This spreads the duplicates back out.
5. **Repeats** from step 2. It **stops** when β reaches 1, after at least 3 more steps (`final_moves=3`).

**What its stopping rule means:** the run ends when the likelihood carries its full weight. That is the end of its schedule, not a check that the posterior is well characterised. How well the final sample represents the posterior depends on:

- **the sample size:** more draws give finer coverage, at a cost roughly in proportion;
- **how well the moves mix:** steps capped at 20 at many stages suggest they mix poorly.

"Running it longer" therefore means rerunning with a larger sample (more draws, or more moves), not continuing a run, as with IMIS's iterations. Its final draws are equally weighted samples of the posterior, and it also estimates the log evidence (the marginal likelihood). Exp 39 found:

- on a known 21-parameter posterior, it was more accurate than IMIS;
- on exp 24's calibration (no ages, 0.1 s per draw), its two seeds agreed on all 21 parameters, against 8 for IMIS, and sampled the whole ridge between `k_latent` and `inf_asy` that each IMIS seed covered only part of;
- it used about 110,000 runs.

Starsim has it as `ss.fitting.smc()`, unchanged in the pinned starsim (exp 42).

Exp 39 didn't test SMC on a calibration with ages and demography. The treatment calibration needs a sampler, IMIS or SMC (README, Open decisions, "IMIS weights").

**IMIS's weights on badly fitting draws.** IMIS's posterior is a set of weighted draws, each weighted by prior × likelihood ÷ the density it was drawn from. The initial 10,000 prior draws count as drawn from the final mixture, of which the prior makes up only about 3% (10,000 of 310,000 draws). So a prior draw far from the mixture's other components gets about 30 times the weight its likelihood alone would give it. That weight is correct on average: the region was sampled rarely, so each draw there stands for more of the posterior. The posterior should have such a tail; a roughly normal posterior in 21 parameters puts about 0.7% of its mass more than 20 below the best log-likelihood (a χ² tail with 21 degrees of freedom), about 0.05% if only 15 parameters are informed by the data. IMIS's 0.7–1.2% is in that range. The problem is that the tail sits on a handful of draws with large individual weights, so it is noisy: exp 34 drew one of them as one of its 12 parameter sets. SMC's draws are equally weighted, so it represents the same tail with many draws.

The treatment calibration will also run on a new engine: Starsim's own ODE with single-year age groups aged by cohort (everyone moves up one group at once each year), 2-month steps and one RK4 substep (CONVENTIONS.md 8; exps 43–44). It has been checked for accuracy at a few posterior sets, but not across a whole prior or over a calibration's hundred thousand runs. So this experiment runs SMC on that engine, as the treatment calibration will.

## Question

1. Does Starsim's cohort ODE give exp 37's log-likelihoods at its posterior draws and across its prior, including extreme draws, and how fast?
2. On exp 37's calibration, run on that engine, is SMC:
   - at least as good a fit to the targets as IMIS;
   - at least as fast as IMIS;
   - at least as reproducible, i.e. do its two seeds agree on as many parameters as IMIS's?
3. Would SMC characterise the posterior properly given more compute, at a reasonable cost?

## Design

**The inference setup is exp 37's** (`experiments/37_notif2019_coverage_bound/calib.py`): the 21 parameters and their priors, the targets (Prev_to_Notif from 2019's notifications), the likelihoods, and exp 23's fixed 6-month treatment course (success or failure at the end, relapse after success; no death or loss to follow-up on treatment) with exp 24's scale-up.

**The engine changes from exp 37's.** Exp 37 used `tbode4.fastode_age.run_cohort()`, a standalone copy of the model with exact aging, at monthly steps. Here the model runs on Starsim's ODE:

- `tbode4.TBTreat(course='fixed')`, as exp 37's agents ran it;
- single-year age groups by sex, aged by cohort (`aging='cohort'`);
- 2-month steps, so the 6-month course is 3 steps;
- one RK4 substep, with a rerun at four where the force of infection × step exceeds 0.5 (decided after stage 0; CONVENTIONS.md 8);
- each draw starts from its own 100-year frozen run in the same setup (1950's demography, no treatment), as in exp 43's stage 2.

**The outputs, defined as exp 37's:**

- prevalence at 15+ and the asymptomatic share, on 1 January (no split by age is needed, since Starsim's yearly move by cohort comes just after);
- incidence, computed from Starsim's ODE as in exp 43 (first entry to asymptomatic TB per episode, plus relapses);
- yearly flows, as the rate over the year's steps × 1 year;
- the progression targets, from `tbode4.latent`'s exact chain, which doesn't depend on the engine.

**The reference stays exp 37's IMIS posterior,** computed on `fastode_age`. Exp 43 found the cohort ODE within 0.07% of `fastode_age` on every target, against likelihood SDs of about 12% (log scale), so the two engines should give practically the same posterior. Stage 0 checks this directly.

### Stage 0: the engine across the prior

1. **Build** exp 37's simulate-and-score function on Starsim's ODE (the model, the frozen start and the outputs above). Check it against `fastode_age` at exp 37's settings, output by output, at 3 posterior draws.
2. **Posterior draws:** at 20 of exp 37's posterior draws, each target and the log-likelihood on both engines.
   - `fastode_age` is run at the current pins too, and compared with exp 37's saved values: it is our own code, and `v4/tests/test_fastode_age.py` passes at these pins, so they should agree to rounding.
   - Expected: targets within about 0.1%, and log-likelihoods within about 0.01.
3. **Prior draws:** about 500 draws from exp 37's prior on both engines, including draws at the corners of the prior (each parameter near its bounds). SMC's first stages, and IMIS's 10,000 initial draws, run across the whole prior. `fastode_age`'s matrix exponential is stable for any rates, but RK4 with one substep across 2 months may not be when rates are fast. Recorded for each draw:
   - errors or warnings from Starsim;
   - negative compartments, or population totals off by more than 1e-6;
   - non-finite outputs;
   - the log-likelihood difference from `fastode_age`, against the draw's fastest rate.
4. **If some draws fail:** decide how to handle them before stage 1, and record how often each case arises. Options:
   - zero likelihood, if failures happen only where the likelihood is negligible anyway (checked against `fastode_age`'s log-likelihood there);
   - more RK4 substeps for those draws only;
   - a smaller step for everyone, if failures are common.

   The treatment calibration will need the same handling. To choose, Starsim's ODE is rerun at the prior draws with 1, 2 and 4 substeps, against `fastode_age`, with each draw's largest force of infection × step recorded.
5. **Run time:** median seconds per whole draw on one core. Also the worker start-up time (importing Starsim and loading its compiled kernels), since workers are replaced during long runs.

Stage 1 runs only once stage 0's posterior draws agree and the prior draws are handled.

### Stage 1: SMC, two seeds

- **Sampler:** `ss.fitting.smc()` with exp 39's settings: 1,000 samples (`samples=`), the default moves (`max_moves=20`: each stage's moves stop once a draw has moved with probability 0.95), and no `max_runs=`, so it runs until β = 1. Seeds 1 and 2.
- **Parameters:** on the unit cube, mapped to the priors by exp 37's transform, as exp 39 did for exp 24. The model and outputs are stage 0's, on Starsim's cohort ODE.
- **Parallel runs:** on zebra, with the evaluation pool created in the script's `__main__`.
  - Pools that import exp 37's chain of modules by file path have hung on zebra (CLAUDE.md, zebra notes).
  - Workers are replaced every 200 runs, to return any memory a long run accumulates (CLAUDE.md, Environment).
- **Cost:** about 0.5 s per draw (exp 43), to be confirmed in stage 0. At exp 39's 110,000 runs that's about 15 core-hours per seed, roughly 10–20 minutes on 100 workers if the stages parallelise well. Wall time is recorded per stage.
- **Memory:** recorded on zebra during the runs. Weekly Starsim runs built up memory in long-lived workers in exp 44; these runs keep far fewer results (2-month steps), but run many more times.

### Stage 2: larger samples

Question 3 can't be settled by running SMC longer, since a run ends at β = 1. Instead it is tested by rerunning with more draws (`samples=` 2,000 and 4,000 instead of 1,000), which is how SMC would be given more compute. Each draw is still run through every stage, so cost grows in proportion:

- **Runs:** seeds 1 and 2 with 2,000 draws, and seed 1 with 4,000. That's about 2× and 4× stage 1's cost, roughly 60 core-hours each, about an hour on zebra.
- **What would show it converging:**
  - parameter marginals settle as the sample grows: the differences between 1,000, 2,000 and 4,000 draws shrink;
  - agreement between the two seeds holds or improves at 2,000;
  - the log evidence agrees between seeds and sample sizes;
  - the moves don't hit their cap of 20 steps at most stages.
- **What would show it isn't:** marginals that keep shifting with the sample size, especially along the `k_latent`–`inf_asy` ridge, or moves capped throughout. That would mean more draws alone don't fix it.

Taking the 4,000-draw run as the best estimate, each smaller run's error is measured against it as a check on the 1,000-draw settings, much as exp 39 did against a known posterior.

### Stage 2b: more moves per stage

If the marginals don't settle with more draws, the likely limit is the MCMC moves at each stage, which stop once each draw has moved with probability 0.95 (`moved=0.95`; about 12 steps at 23% acceptance). Stage 2b reruns seeds 1 and 2 at 1,000 draws with `moved=0.999` and the cap raised to 50 steps (`max_moves=50`), about 27 steps per stage. If the moves were the limit, the two seeds agree more closely and each lands near the 4,000-draw run.

### In reserve: IMIS run longer

If stage 1's result is mixed, IMIS is run on the same engine with 1,000 iterations instead of 300 (about a million runs per seed, roughly 140 core-hours, an hour per seed on zebra). That shows whether IMIS's disagreement comes from the 300-iteration cap or from the method. It is also IMIS's version of question 3.

### Compared with exp 37's IMIS (its saved `real.obj` and `real_seed2.obj`)

| Check | How |
|---|---|
| Speed | Runs to β = 1 per seed, against IMIS's 310,000 (unfinished). Counting runs makes the comparison independent of the engine; wall time is recorded too |
| Within-run diagnostics | Stages, steps per stage (and how many hit the cap of 20), acceptance rates, distinct draws in the final sample |
| Agreement between seeds | Each parameter's median inside the other seed's central 50% (exp 37's test): count of 21. Also, per parameter, the difference between the seeds' medians in posterior SDs |
| Against IMIS | Each parameter's median and 95% interval in both samplers; whether SMC's interval spans both IMIS seeds' where they disagree |
| The ridge | Correlation of `k_latent` with log(`inf_asy`), and its range sampled |
| Fit (criterion 1) | Each target's posterior predictive median and 95% interval against its data interval; posterior mean log-likelihood by target; best log-likelihood |
| Badly fitting draws | Share of each posterior's weight more than 20 below the best log-likelihood, and how many draws carry it (effective number of draws in that tail) |
| Bounds | Share of each parameter's draws within 5% of a prior bound (coverage and over-detection especially, as exp 37) |
| Evidence | Log evidence (`fit.diagnostics.log_evidence`) |

### What would decide it

SMC becomes the sampler for the treatment calibration (user, 2026-12-10) if all four hold. The first matters most.

1. **It fits the targets at least as well as IMIS.** For each target and each seed:
   - the posterior predictive median lies inside the target's 95% interval wherever either of exp 37's IMIS seeds' did;
   - the posterior mean log-likelihood for that target is no lower than the lower of IMIS's two seeds, by more than the gap between those two seeds.

   A sampler of the right posterior should fit about as well as IMIS, not better; a worse fit means it hasn't found the region where the likelihood is high.

   Both samplers are judged the same way: draws more than 20 below the best log-likelihood found by either are left out and the rest reweighted, as exp 37 did when drawing sets. A few such draws lower a mean log-likelihood noticeably, and both posteriors should have some. Both samplers as run are reported alongside.
2. **It is at least as fast as IMIS:** both seeds reach β = 1 within IMIS's 310,000 runs per seed.
3. **It is at least as reproducible:** its two seeds agree on at least as many parameters as IMIS's (9 of 21), by the same test.
4. **More compute would characterise the posterior, at reasonable cost:** stage 2 shows the marginals settling as the sample grows.

**Reported, not criteria:**

- the weight on badly fitting draws, and how many draws carry it;
- parameters at their prior bounds;
- the comparison of marginals with IMIS's.

**If adopted,** CONVENTIONS.md 8 changes: SMC in place of IMIS, with these settings or stage 2's sample size, and stage 0's handling of failed draws. Its IMIS weight check would no longer be needed. **If not,** IMIS stays, and the weight problem is fixed in the treatment calibration.

## Not covered

- **Agents:** the model is exp 37's, whose posterior agents matched (exp 37, step 3). New sets drawn from SMC's posterior lie in the same model and region.
- **v13's treatment course and its targets.**
- **SMC with noisy likelihoods (agents).** Exp 39 found ABC-SMC better suited there.

## Files

Listed in [SUMMARY.md](SUMMARY.md#files). [Proposals 08](../../proposals/08_beta_bounds/proposal.md) and [09](../../proposals/09_sim_retention/proposal.md) came out of stage 0 and stage 1.
