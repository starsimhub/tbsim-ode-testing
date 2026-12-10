# 38: A whole draw through Starsim's ODE in under 0.5 s

**Status:** run; findings in [SUMMARY.md](SUMMARY.md), outputs in [summary.out](summary.out).
**Track:** v4, not at the pins: an unpinned Starsim worktree (4.0.0rc7, `v4-dec04` @ `d4589a19`, with the changes below); tbsim `origin/v4` @ `73cf821`.
**Run on:** Cliff's workstation (20 cores; `summary.out`), timed on one core (one numba thread), 5 reps each.

## Why this experiment

[fastode_age.md](../../methods/speed/fastode_age.md) gives a calibration draw (a 100-year frozen start, then 1950–2041) as 1.2 s in `fastode_age` against 7.8 s through Starsim's ODE. Starsim's ODE used quarter-year age groups aged at a rate (CONVENTIONS.md 10). This tests Starsim with three changes:

- **Aging by cohort.** With age groups of one width, everyone moves up a group at once every width, as `fastode_age` does each month. Set with `aging='cohort'`; the alternative is aging at a rate.
- **Branch probabilities that vary in time run compiled.** `TBTreat`'s `tx_success` is a time series. It used to make Starsim step the run in Python; now the kernels take it from the tables.
- **Tables by group built at once.** WPP's death rates by age (`ss.by` of time series) were worked out one year and group at a time.

## Question

How fast is a whole draw through Starsim's ODE with 1-year cohort groups, and how close is it to exact aging?

## Method

[run.py](run.py) runs [time_starsim_ode.py](../../methods/speed/time_starsim_ode.py)'s draw (exp 34's set 1) in each setup, and times init + run of both parts. Exact aging is 2 × eighth-year − quarter-year groups aged at a rate, at monthly steps, as exp 37's mapping check takes it. `fastode_age`'s draw is timed on the same parameters.

## Files

- [run.py](run.py): the experiment.
- [summary.out](summary.out), [times.csv](times.csv), [targets.csv](targets.csv), [run.log](run.log): its outputs.
