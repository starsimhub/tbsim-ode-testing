# 38: A whole draw through Starsim's ODE: summary

*Drafted by Claude (December 2026) from Cliff Kerr's README, outputs and script, after the run.*

**Track:** v4, but not at the pins. Run by Cliff on his workstation (20 cores, timed on one, one numba thread) in an unpinned Starsim worktree (4.0.0rc7, branch `v4-dec04` @ `d4589a19`), with tbsim `origin/v4` @ `73cf821`; no `versions.json`. 5 reps of each timing (median).

**The question:** how fast is a whole calibration draw through Starsim's own ODE with single-year age groups aged by cohort, and how close is it to exact aging? A draw is a 100-year frozen start (1950's demography, no treatment), then 1950–2041 with treatment, at one parameter set (exp 34's set 1, from exp 32's posterior) with exp 27's treatment model (`tbode4.TBTreat`: a fixed 6-month course, success or failure, relapse after success). Aging by cohort moves everyone up an age group at once, every group width, as `fastode_age` does every step; aging at a rate moves a share of each group up every step, which spreads ages within groups (CONVENTIONS.md 10). Exact aging is taken as 2 × eighth-year − quarter-year groups aged at a rate, at monthly steps (exp 37's mapping check).

## Findings

| Setup | Frozen start (s) | 1950–2041 (s) | Whole draw (s) | Largest difference from exact aging |
|---|---|---|---|---|
| Quarter-year groups aged at a rate, monthly (CONVENTIONS.md 10's setup) | 2.72 | 3.19 | 5.91 | 0.29% |
| Single-year groups by cohort, monthly | 0.65 | 0.72 | 1.37 | 0.18% |
| Single-year groups by cohort, quarter-year steps | 0.24 | 0.29 | 0.53 | 0.18% |
| As above, one RK4 substep per step | 0.09 | 0.14 | 0.23 | 0.18% |
| `fastode_age`, monthly | | | 1.87 | |

- **Aging by cohort in single-year groups is as accurate as quarter-year groups aged at a rate, or more so.** Prevalence (all ages and 15+), notifications, mortality and the trend ratios are within 0.1% of exact aging; the largest difference is population in 2040 (0.18%). Prevalence in 2020 is 285.8–286.1 per 100,000 in every setup, against 285.9 in `fastode_age`.
- **At monthly steps it is about 1.4× faster than `fastode_age`** on this machine (1.37 s against 1.87 s), and 4.3× faster than quarter-year groups aged at a rate.
- **Quarter-year steps lose no accuracy here,** because the fixed 6-month course is two whole steps, and one RK4 substep per step is within 1e-5 of Starsim's automatic substeps (several per step), so a draw takes 0.23 s, 8× faster than `fastode_age`. Of that, 0.09 s is the frozen start; solving for the starting state directly would save most of it.
- **Building tables by group at once** brings quarter-year groups aged at a rate from 7.8 s (`methods/speed/fastode_age.md`) to 5.9 s.

## Limits

- **Not at the pinned versions,** and Starsim has changed since. At `origin/v4` (`784457c8`), aging by cohort is opt-in (`aging='cohort'`; rate is the default), not the default the run assumed; groups wider than a year (or the step) warn; and the cohort code was revised (`21087b43`, `a2496aa4`). The numbers need rerunning at new pins.
- **One parameter set and an older treatment model.** v13's course (`TBTreatV12`, with the stratification by previous treatment) wasn't run, nor incidence, Prev_to_Inc or the treatment targets, nor agents against it.
- **v13's 2-month phases need steps that divide 2 months,** so quarter-year steps don't apply: the gain over `fastode_age` is the monthly one, about 1.4×, unless one RK4 substep per monthly step, or 2-month steps, hold up (not tested).
- **Timings are from another machine.** On the laptop, `fastode_age` takes 1.35 s per draw for exp 37's model and 1.57 s with v13's course (exp 41, stage 3).

## Next

Rerun at new pins with v13's course, as the check of Starsim's ODE as the calibration engine (README Plan, item 2).
