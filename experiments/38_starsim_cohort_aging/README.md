# 38: A whole draw through Starsim's ODE in under 0.5 s

**Status:** run; results in [summary.out](summary.out).
**Track:** v4, on a Starsim worktree not yet merged (from `v4` @ `31d71a1f`, with the changes below); tbsim `origin/v4` @ `73cf821`.
**Run on:** the laptop, one core (one numba thread), 5 reps each.

## Why this experiment

[fastode_age.md](../../methods/speed/fastode_age.md) gives a calibration draw (a 100-year frozen start, then 1950–2041) as 1.2 s in `fastode_age` against 7.8 s through Starsim's ODE. Starsim's ODE used quarter-year age groups aged at a rate (CONVENTIONS.md 10). This tests Starsim with three changes:

- **Aging by cohort.** With age groups of one width, everyone moves up a group at once every width, as `fastode_age` does each month. It is now the default in compartmental runs; `aging='rate'` keeps the old aging at a rate.
- **Branch probabilities that vary in time run compiled.** `TBTreat`'s `tx_success` is a time series. It used to make Starsim step the run in Python; now the kernels take it from the tables.
- **Tables by group built at once.** WPP's death rates by age (`ss.by` of time series) were worked out one year and group at a time.

## Question

How fast is a whole draw through Starsim's ODE with 1-year cohort groups, and how close is it to exact aging?

## Method

[run.py](run.py) runs [time_starsim_ode.py](../../methods/speed/time_starsim_ode.py)'s draw (exp 34's set 1) in each setup, and times init + run of both parts. Exact aging is 2 × eighth-year − quarter-year groups aged at a rate, at monthly steps, as exp 37's mapping check takes it. `fastode_age`'s draw is timed on the same parameters.

## Results

| Setup | Whole draw (s) | Largest difference from exact aging |
|---|---|---|
| Quarter-year groups, aged at a rate, monthly (the old setup) | 5.26 | 0.29% |
| 1-year cohort groups, monthly | 1.39 | 0.18% |
| 1-year cohort groups, quarter-year steps | 0.54 | 0.18% |
| 1-year cohort groups, quarter-year steps, one RK4 step per quarter | **0.24** | 0.18% |
| `fastode_age`, monthly | 1.88 | – |

- **0.24 s a draw, 8× faster than `fastode_age` here.** All-ages prevalence in 2020 is 285.8 per 100,000 in every setup, against 285.9 in `fastode_age`.
- **Cohort groups of one year are as close to exact aging as quarter-year groups aged at a rate, or closer.** The largest difference is population in 2040 (0.18%); prevalence, notifications and mortality are within 0.1%.
- **Quarter-year steps cost nothing in accuracy.** The fixed 6-month course is two whole steps.
- **Starsim's automatic substeps are cautious here.** It takes enough RK4 substeps that no compartment turns over by more than a quarter in one, several per quarter-year step. One substep, `solver=ss.solvers.ode(substeps=1)`, is within 1e-5 of it and 2.3× faster.
- **The old setup is now 5.3 s, against fastode_age.md's 7.8 s,** from building the tables by group at once.

## Next

- **Use it in a calibration.** Exp 37's IMIS at 0.24 s a draw would take about a third of `fastode_age`'s time, with v4's model itself in place of the copy.
- **Starting state.** The frozen start is 0.09 s of the 0.24 s; solving for it directly (fastode_age.md) would save most of that.

## Files

- [run.py](run.py): the experiment.
- [summary.out](summary.out), [times.csv](times.csv), [targets.csv](targets.csv), [run.log](run.log): its outputs.
