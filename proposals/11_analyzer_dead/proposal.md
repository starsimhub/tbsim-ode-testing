# Proposal 11: which agents an analyzer sees in the step they die

**For:** Starsim v4 (`ss.Analyzer`'s documentation; `People.step_die()` and `People.finish_step()` in `starsim/people.py`).
**Status:** sent to Starsim as a GitHub issue (2026-12-11).
**Track:** starsim `origin/v4` @ `784457c8` (4.0.0rc7), where `repro.py` ran. The code is the same in `origin/v4` @ `7df2d437` (4.0.0).
**Evidence:** [`repro.py`](https://github.com/starsimhub/tbsim-ode-testing/blob/main/proposals/11_analyzer_dead/repro.py) (Starsim alone; output in `repro.log`); [exp 34](https://github.com/starsimhub/tbsim-ode-testing/blob/main/experiments/34_calibrated_demography_agents/SUMMARY.md) in [tbsim-ode-testing](https://github.com/starsimhub/tbsim-ode-testing), where it was found.

## Summary

An analyzer's `step()` runs after `People.step_die()` has marked the step's dead, and before `People.finish_step()` removes them. This is deliberate: a comment in `step_die()` says it lets "analyzers … inspect and record outcomes for agents that died this timestep". But only some of the lists an analyzer reads leave the dead out:

| In an analyzer's `step()` | Includes agents who died in this step? |
|---|---|
| `people.auids` | Yes |
| The people's own states, e.g. `people.female.uids` | Yes |
| `people.alive.uids` | No |
| Disease states, e.g. `sis.I.uids` (cleared at death) | No |

Nothing in `ss.Analyzer`'s documentation says so. The obvious count of people by age, `people.age[people.auids]`, then counts each step's deaths as alive at the step's end. We propose documenting it, and optionally a way to get the agents alive at the end of the step.

## What it does

`repro.py`: 10,000 agents, deaths at 100 per 1,000 per year, monthly steps, half of them infected with an SIS disease that neither transmits nor recovers. In each step, an analyzer counts each list, and how many of the step's dead (`people.dying()`) are in it:

| Step | `auids` | `alive.uids` | `female.uids` | `I.uids` | Starsim's `alive` at the next step |
|---|---|---|---|---|---|
| 0 | 10,000 (91 dying) | 9,909 (0) | 4,995 (39) | 4,951 (0) | 9,909 |
| 1 | 9,909 (88) | 9,821 (0) | 4,956 (50) | 4,894 (0) | 9,821 |
| 2 | 9,821 (95) | 9,726 (0) | 4,906 (47) | 4,846 (0) | 9,726 |

Starsim's own results agree with `alive.uids`, since it records each state at the start of the next step, after the dead are removed. A count from `auids` or `female.uids` doesn't.

**In our runs:** we counted agents by age group in an analyzer from `auids`, to compare with an ODE. With India's 1950 mortality at monthly steps, that put up to 0.3% too many people in the counts (exp 34). Counting only agents still alive fixed it, and the counts then equal Starsim's `alive` exactly.

## Proposal

- **Document it** in `ss.Analyzer`'s docstring: in `step()`, the agents who died or left in this step are still active, so `people.auids` and the people's own states include them; use `people.alive` to leave them out, or `people.dying()` to find them.
- **Optionally, make it easy to do the right thing:** e.g. a property for the agents alive at the end of the step (`people.alive.uids` is that today, but it isn't obvious that it differs from `auids` here), or have `people.female.uids` and similar states leave out the dead as `alive.uids` does.

## Not proposed

- **Changing the order.** Analyzers that record deaths need the dead to be there, as the comment in `step_die()` says.
