# 51: the previously treated share, wider priors, and treatment before 1995

**Status:** approved (user, 2026-12-17); stages 0 and 1 passed (stage0.out, coverage_arm*.out); stage 2 awaiting its budget.
**Track:** v4 (`v4/.venv`; tbsim `origin/v4` @ `1fa92cf`, starsim `origin/v4` @ `784457c8`, 4.0.0rc7).
**Run on:** the laptop for the build, its tests and the coverage check; Coiled for SMC.

## Why this experiment

[Exp 50](../50_private_treatment/SUMMARY.md) added targets on the fall in incidence and TB mortality from 2005 to 2015. Its posteriors moved most of the way to WHO's, but none could meet both those ratios and Prev_to_Notif (prevalence ÷ notifications, 2019). Prev_to_Notif sat at 2.95–3.04 years in every arm, against an interval of 1.77–2.88.

- **The tension:** Prev_to_Notif needs high notified coverage, and the 2005 ratios need a slow fall in burden. Less effective treatment would allow both, but in the model everyone a course fails comes back and is notified again as previously treated. The previously treated share of notifications (a target, WHO's 15.5% in 2019) then rules it out.
- **Over-detection is near its ceiling:** f, the share of clinical diagnoses that aren't TB, sits at its upper bound.
- **Three gaps in how the share is computed, or in its data:**
  - **False positives are left out of it:** over-detected notifications are counted in Prev_to_Notif but not in this share. Counting them could loosen the constraint (exp 50's [false_positives.out](../50_private_treatment/false_positives.out)).
  - **WHO's records may miss previous treatment.**
  - **The survey's share is higher:** 26.5% of the 2019–21 prevalence survey's cases were previously treated.
- **Burden falls steeply after 1995:** in the model, treatment starts from zero that year. Treatment before 1995 would make the fall after 2005 shallower at the same coverage.
- **Some priors hold the posterior against their bounds** ([prior_review.md](prior_review.md)).

## Questions

1. With the broadened previously treated target and wider priors (arm 0), does the tension between Prev_to_Notif and the 2005 ratios ease? How far do adherence and private treatment's effectiveness move?
2. Which addition fits best, and how far does each move adherence, private effectiveness, Prev_to_Notif and the 2005 ratios?
   - counting false positives in the previously treated share (arm 1);
   - a recording factor on previous treatment (arm 2);
   - treatment before 1995 (arm 3).
3. How does each arm's burden before 2010 compare with WHO's estimates? How does its previously treated share of prevalent TB compare with the survey's 26.5%?

## Design

### Common to every arm

Exp 50's model with TB deaths on private treatment (exp 50's arms 1–4, `tx_unnotified_death`), its 17 targets and its draw. Four changes apply in every arm (user, 2026-12-17):

**1. The previously treated target is broadened** to Beta(15.5, 59.5): median 20.4%, 95% interval 12.4–30.5%. It spans WHO's 15.5% (notifications, 2019) and the survey's 26.5% (prevalent TB). It is the alternative that exps 40–41 used ([previously_treated_share_note.md](../../methods/treatment/previously_treated_share_note.md)), and it allows for error in either source. It is applied to the model's previously treated share of notifications, as adjusted in arms 1 and 2.

**2. Six priors are widened** ([prior_review.md](prior_review.md), where each prior's source and its posterior in exp 50 are set out):

| Parameter | Exp 50's prior | Exp 51's prior | Why |
|---|---|---|---|
| π, reinfection risk ÷ first infection | U(0.2, 1) | U(0.1, 1) | 38–44% of exp 50's posterior in the bottom 5%. The bound sat at a meta-analysis's central value (Andrews et al. 2012), so 0.1 stays within its range |
| TB death rate, symptomatic, 1995 (per year) | U(0.2, 0.5) | U(0.1, 1) | 11–19% in the top 5%; tb_LAI_TPT narrowed it from 0.01–1 for efficiency, not from evidence |
| ζ, extra return to TB after private treatment | Beta(2.5, 15): 0.13 (0.03–0.34) | U(0.2, 1): 0.60 (0.22–0.98) | Pulled into its prior's upper tail; one review, no Indian cohort. The floor keeps private treatment curing at most 80% as often as notified treatment (exp 50's arm 1; user, 2026-12-16) |
| Unnotified share, 2019 ÷ before 2015 | U(0.25, 0.7) | U(0.1, 0.7) | 9–12% in the bottom 5% |
| u_pre, unnotified share before 2015 | Beta(29.7, 23.1): 0.56 (0.43–0.69) | 0.7 × Beta(2, 2): 0.35 (0.07–0.63) | Exp 50's arm 3 prior. The drug-sales prior rests on an assumed course length; the prevalence survey suggests about half the private contribution. In exp 50 it fitted as well, and its seeds agreed best (posterior 0.45, 0.20–0.63) |
| Relapse half-life (months) | U(2.5, 7.5) | U(2.5, 10) | 6–12% in the top 5%. At 10 months, eventual relapse is 1.77 × relapse by 12 months, beyond relapse cohorts' 1.1–1.5 |

The other priors stay as in exp 50. In particular, non_rec (non-infectious TB → recovery) stays at Horton et al. 2023's U(0.14, 0.23), although 10–14% of its posterior sat at the lower bound.

**3. `beta`'s prior** stays log-uniform 2–60 (CONVENTIONS.md 8).

**4. SMC settings:** `ss.fitting.smc(samples=1000, moved=0.9999, max_moves=100)` through exp 49's `smc_staged`.

### Arms

| Arm | Adds | Parameters |
|---|---|---|
| 0 | Nothing beyond the common changes: the comparison | 29 |
| 1 | False positives counted in the previously treated share | 30 (r) |
| 2 | A recording factor on previous treatment | 30 (q) |
| 3 | Unnotified private treatment before 1995 | 30 (ρ₉₄) |

**Arm 1: false positives in the previously treated share.**

- **What is counted:** over-detected notifications (false positives) are counted in the share's denominator. A share g of them is counted as previously treated: people treated before, such as those with lung damage after TB, can be clinically diagnosed again without active TB.
- **The adjusted share:** in 2019, (PT + g·(N_rep − N)) ÷ N_rep, where:
  - PT is starts by previously treated people;
  - N is all true notified starts;
  - N_rep is reported notifications, N_rep = N × (1 + od), with od the over-detection set by f.
- **g = r × pt,** where pt = PT ÷ N is the model's own share and r ~ U(0, 2). r = 1 leaves the share unchanged. r < 1 means false positives are previously treated less often than true cases, which lowers the share. r > 1 means more often, which raises it.
- **No change to the dynamics:** only the target's model value changes.

**Arm 2: a recording factor on previous treatment.**

- **What it represents:** notifications record a share q of previous treatment. History that is unknown, or poorly recorded in the private sector, is counted as new.
- **How it enters:** the model's share × q is compared with the target. q applies to all previous treatment, notified and unnotified alike, and q ~ U(0.5, 1).
- **Its relation to the broadened target:** they are separate sources of error. The broadened target allows for either data source being off, the survey included; q is under-recording in notifications. But both act on the same target in the same direction, so q's posterior will be weakly informed.
- **No change to the dynamics.**

**Arm 3: unnotified private treatment before 1995.**

- **Before 1995:** treatment starts in 1980, as rifampicin came into wider use in India. It is all unnotified private treatment, with private outcomes: the share returning to TB r_u, with ζ, and TB deaths d_u, each at its 1995 value.
- **Its rate:** courses per person with symptomatic TB per year, rising linearly from 0 in 1980 to ρ₉₄ in 1994, with ρ₉₄ ~ U(0, 0.5).
- **From 1995:** the 1994 rate fades out linearly by 2005 while the per-notification private rate, P(t)(1 + od(t))θ(t), builds up alongside it. Here P is unnotified true-TB courses per notification and θ the notified treatment rate. The rate in 1995–2005 is P(1 + od)θ + (1 − s)ρ₉₄, with s = (t − 1995) ÷ 10, so arm 3 never has less private treatment than arm 0, and equals it at ρ₉₄ = 0. Without the fade, private treatment would drop to zero in 1995, because it is tied to notified treatment, which starts from zero then.
- **Previous treatment:** these courses count people as previously treated, as private courses do now.
- **Build:** `tbode4.v14_schedules()` gains the pre-1995 ramp and the fade (`pre1995=dict(start=1980, rate=ρ₉₄, fade_end=2005)`, off by default), with unit tests.

### Stage 0: build and checks (laptop)

1. **Arm 3's schedules,** with unit tests in `v4/tests/`. Off by default, every existing test passes and exp 50's best point reproduces exactly. On, the unnotified rate is 0 before 1980, ρ₉₄ in 1994, and the fade's value in 1995–2005, and P(1 + od)θ from 2005.
2. **Each arm against exp 50 at a common point** (exp 50's arm 1 best point, which has deaths on private treatment):
   - arm 0 gives exp 50's arm 1 targets, except the previously treated target's term;
   - arm 1 at r = 1 equals arm 0;
   - arm 2 at q = 1 equals arm 0;
   - arm 3 at ρ₉₄ = 0 equals arm 0 exactly.
3. **Arm 1's adjusted share** checked against counts from the yearly trajectories.
4. **Step halving** at three points for arm 3: monthly against 2-month steps, every target within 0.1%.

### Stage 1: coverage check (laptop)

2,000 prior draws per arm, on 4 cores with the memory guard. It passes on each target's own coverage (CONVENTIONS.md 8): each target's data interval falls inside the spread of prior predictions. If an arm fails, it stops there and comes back to you.

### Stage 2: SMC (Coiled)

- **Runs:** one seed per arm, four runs (user, 2026-12-17: exploration). Whichever arm is adopted is rerun with a second seed to check that the runs agree.
- **Machines:** each run on its own 32-core Coiled VM, with exp 50's launcher (copied into `coiled/`), extended to wait for spot capacity rather than fall back to on-demand (user, 2026-12-17; [exp 50's coiled/README.md](../50_private_treatment/coiled/README.md), "Spot VMs"):
  - **Spot only:** `--spot-policy spot`, with no on-demand fallback.
  - **Several VM sizes:** `--vm-type` given more than once, for example `Standard_F32als_v7`, `Standard_F32als_v6` and `Standard_D32als_v6`. Spot capacity runs out by size, so this widens the pool. Each size is checked first with a short run, for the same results and similar speed.
  - **Queuing:** each run is its own Coiled job, so a run that gets a VM starts without waiting for the others.
  - **Waiting:** each job is submitted once and left to wait for spot capacity. A watcher on the laptop logs each job's state and VM count every 5 minutes. It resubmits a job, still spot only, only if Coiled marks it failed or stopped for lack of capacity; a resubmitted run resumes from its saved stages. A timed cancel-and-resubmit isn't used: if Coiled keeps requesting spot VMs, it adds nothing.
  - **After 1 hour without a VM:** the watcher alerts, and I ask you before moving that run to on-demand (user, 2026-12-17).
  - **Spot VMs taken back mid-run:** up to 8 automatic restarts, as in exp 50, each resuming from the last saved batch.
- **Budget:** the cost comes from `launch.py plan`, for your approval before submitting. At exp 50's rate it is roughly $5–25, depending on how much spot capacity there is.

### What is reported

**For each arm:**

- **fit:** each target's posterior predictive against its data;
- **convergence:** steps per stage;
- **the weight on badly fitting points:** more than 20 below the best log-likelihood;
- **log evidence;**
- **each parameter against its prior,** with the widened ones flagged;
- **figures:** parameters, targets, true treatment outcomes and trajectories by year against WHO, as exp 50's, embedded in the SUMMARY.

**Across arms and exp 50, in one table:**

- Prev_to_Notif and the 2005 ratios;
- adherence α, ζ, notified coverage, f and the 1995 TB death rate;
- the previously treated share as modelled, as compared with the target, and of prevalent TB (against the survey's 26.5%);
- private cures per notification;
- the burden in 1995–2010 against WHO;
- arm-specific: r and g (arm 1), q (arm 2), ρ₉₄ and private courses in 1990 (arm 3).

### What would decide it

With one seed, agreement between seeds isn't checked. An arm is a candidate if:

1. every target's posterior median is inside its data interval, Prev_to_Notif and the 2005 ratios included;
2. under 1% of the weight is more than 20 below the best log-likelihood;
3. no stage reaches `max_moves`.

The candidates are then compared on fit, on the burden before 2010 and on the plausibility of their posteriors, for you to choose one to rerun with a second seed.

## Not covered

- **Treatment before 1995 through the national programme** as notified treatment, or before 1980.
- **False positives as people who start courses,** and so are marked previously treated. Courses given to people without TB, who later get TB, would then count as previous treatment (exp 50's SUMMARY, mismatch 3).
- **The previously treated share of prevalent TB as a target.** The broadened target spans its value instead.
- **A second seed per arm** (later, for the arm adopted).
- **non_rec's bound,** kept at Horton et al.'s.

## Files

- [prior_review.md](prior_review.md), [prior_review.py](prior_review.py), [prior_review.out](prior_review.out): the prior review;
- `run.py`: the arms, the checks, the coverage check and SMC (to write once approved);
- `coiled/`: copies of exp 50's launcher, adapted for this experiment.
