# The previously treated share: why the model can't fit both targets, and fixes to try

*December 2026. For the treatment recalibration ([treatment_parameters_v13.docx](treatment_parameters_v13.docx), targets section D and decision 11). To be revisited after drug resistance is added.*

## The two targets disagree

- **Notifications:** previously treated people are 15.5% of India's pulmonary notifications in 2019 (WHO; Beta(84, 460), 95% interval 12.6–18.7%).
- **Prevalent TB:** they are 26.5% of the prevalence survey's cases not on treatment, at ages 15+ (2019–2021; 229 of 863, Binomial with a design effect of 2, 95% interval 22.5–30.8%).

The odds ratio between the two, (prevalence share ÷ (1 − prevalence share)) ÷ (notifications share ÷ (1 − notifications share)), is 2.0: previously treated people with TB are more likely to be found by the survey than to be notified.

## What the model gives

Across 1,000 runs from exp 40's prior draws, with natural history, coverage and over-detection from exp 37's posterior ([exp 40](../../experiments/40_treatment_v12_build/SUMMARY.md), stage 2):

- **Notifications share:** 19.4% (5–95%: 8.5–28.4%), within its target's interval in 27% of runs.
- **Prevalence share:** 8.7% (3.9–13.0%), at most 16%, and never within its interval.
- **Odds ratio:** 0.40 (0.27–0.55), at most 0.63, against 2.0. The prevalence share rises only with the notifications share, at about 0.4–0.5 times it.

## Why: previously treated episodes skip the asymptomatic phase

Roughly, at steady state, each group's share of prevalence is its share of notifications weighted by how long its episodes stay prevalent before treatment. So the odds ratio is about the prevalent time per notification for previously treated people, divided by that for new episodes.

- **New episodes** usually start in asymptomatic TB, which nobody is treated from. That time all counts towards prevalence, and some episodes resolve from it without being notified. Asymptomatic TB is about 69% of the model's prevalence.
- **Previously treated episodes** enter symptomatic TB directly: relapse, hidden failure and loss to follow-up without cure all return there. They face the treatment rate at once, and accumulate only the symptomatic part of an episode, about 0.31 of a new episode's prevalent time. The model's odds ratio, 0.40, is close to that.
- **Restarts after recorded failure** lower it further: they are notifications with no prevalent time at all.
- **Reinfection after treatment** (at π) raises it: it gives treated people a full new episode, asymptomatic phase included.

## A second tension: the relapse target

In [exp 41](../../experiments/41_treatment_design_revisions/SUMMARY.md)'s stage 1, the notifications share is 17.4% (7.6–27.0%) across the usable prior, but only 9.8% (6.4–14.1%) where all three treatment targets (recorded failure, relapse by 12 months, hidden failure) fit. That is below WHO's 15.5% too, so it is not caused by broadening the target.

- **Why:** fitting relapse needs high α (0.84–0.95), so few courses fail and few treated people come back to be notified (rank correlation of the share with α: −0.96).
- **Fixes 2 and 3 below, now in the design, act on it but not enough.** Relapse timing is calibrated over the evidence's range (half-life 2.5–7.5 months), and the risk after cure between π and 1 (v13 decisions 4 and 12). In exp 41's quick test each was worth about a point on the share. Weighted by all four targets, the share is 12.5% (8.4–15.7%), with relapse by 12 months at 10.7%. WHO's 15.5% needs about 20% of starts to return to TB, against 12–15% in the model. Untested sources: poorer outcomes of private-sector treatment, and treatment before 1995.

## Possible fixes

**Structural, in the model:**

1. **Relapse (and perhaps hidden failure) into asymptomatic TB,** for a share of them as a parameter. Recurrence is often subclinical when found: 34% of recurrences in C-TRIUMPh/TB-DM were asymptomatic (Gaikwad 2025), and the median time to diagnosing a recurrence in TB Aftermath was 178 days ([relapse_hidden_failure_summary.md](claude_science/relapse_hidden_failure_summary.md), section 4). It allows the odds ratio to reach about 1, not 2: the prevalence share would rise roughly to the notifications share. It is allowed by the rule that a course never leaves anyone worse off than where they started. Relapse by 12 months is unaffected; transmission falls (asymptomatic TB transmits at `trans_asymp`), so it needs recalibrating. A cheap first test: rerun about 100 of exp 40's full runs with the share at 0, 0.5 and 1, and compare the odds ratio.
2. **A later tail to relapse:** in the design (decision 4), with half-life 2.5–7.5 months.
3. **Higher reinfection or reactivation risk after treatment:** `rr_reinfection_treat` between π and 1 is in the design (decision 12). Not yet: risks above 1, or latent infection retained by some cures.
4. **Lower treatment-seeking after a course:** a separate rate of starting treatment for previously treated people. A modelling claim that would need its own evidence, and would mostly absorb measurement bias. Fixes 1–3 can't take the odds ratio above about 1 on their own; this, or slower progression to symptoms after treatment, could.
5. **Drug resistance,** not yet in the model. With resistance, failure is correlated across courses for the same person: someone whose first course failed is more likely to fail again, and to stay with TB, and they count in both shares. Whether that raises the prevalence share relative to the notifications share depends on how long resistant cases stay undiagnosed and untreated. To check once resistance is added.

**Measurement, in the data:**

- **Notifications may under-record previous treatment:** unknown history is counted as new; recording is poor in the private sector; classification was unstable over 2015–2019 (relapses fell from 17.8% to 4.0% of pulmonary new and relapse cases while `ret_nrel` tripled).
- **The survey may inflate it:** everyone reporting past or current treatment was tested whatever their symptoms or X-ray; Xpert detects DNA from dead bacilli, so past cases can test positive without active disease; treatment history is self-reported and may include courses without TB.

Both sources have plausible biases in the direction of the gap.

## Until then: one broadened target, on the notifications share

**The target (exp 41, change 3; v13, decision 11):** a Beta whose 95% interval spans both targets' intervals, from the notifications share's lower bound (12.6%) to the prevalence share's upper bound (30.8%): Beta(15.5, 59.5), mean 20.7%, 95% interval 12.4–30.5% (CV 0.22). It is applied once, to one share, so the data aren't counted twice.

**Applied to the notifications share, not the prevalence share:**

- **The model can reach it there.** In exp 40's runs, 81% of notifications shares fall within its interval, against 8% of prevalence shares. On the prevalence share the target would sit at the model's upper edge, and would push the calibration towards more treatment failure and restarts to raise the share, against the relapse and recorded-failure targets: the same tension, deferred in name only.
- **It doesn't depend on the structure that's missing.** The notifications share is set mainly by how many treated people come back and are treated again, which the treatment parameters describe. The prevalence share depends also on how long they stay undiagnosed, which is where the model's structure (fixes 1–4) is in question.
- **The data are a full count**, though with recording problems, while the survey share is self-reported from 863 cases.

**What it costs:** centred at 20.7%, it favours a somewhat higher notifications share than WHO's 15.5% alone. That is the price of covering both sources with one target.

**Reported as outputs, not targets:** the prevalence share and the odds ratio, against 26.5% and 2.0, so the gap stays visible in every calibration until it is fixed.
