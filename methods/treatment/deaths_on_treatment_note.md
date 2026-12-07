# Deaths on treatment: the rule that treatment never raises the risk of death

## The structure

In the treatment model ([treatment_parameters_v13.docx](treatment_parameters_v13.docx)), a course of 6 months, in three 2-month phases, is drawn at its start onto one of two tracks:

- **The cure track** holds a share c (those durably cured if they complete, c = α × e on the daily regimen). TB deaths happen only in the first 2 months, at a hazard μ_0.
- **The fail track** holds the rest (1 − c). TB deaths happen throughout, at μ_0 + μ_f in months 0–2 and μ_f after.

Background deaths and loss to follow-up apply on both. μ_0 = u × `sym_dead`(2024) is calibrated; μ_f(t) and the loss to follow-up hazard h(t) are solved so that each course gives WHO's died share, d = 3.9% (constant), and lost share, ℓ(t).

## The rule

**Requirement** (user, 2026-12-07): treated TB must never have a higher death rate than untreated TB, or interventions that raise treatment coverage could raise deaths.

**The rule (v13, decision 10):** starting treatment never raises a person's risk of TB death. The track is drawn at the start, so nobody's track is known before treatment, and the comparison is for someone starting a course. In each phase k, the TB death hazard among people on treatment, averaged over the two tracks, is at most s(t), `sym_dead` in the year the course starts:

> m̄_k = [c S_cure,k μ_cure,k + (1 − c) S_fail,k μ_fail,k] ÷ [c S_cure,k + (1 − c) S_fail,k] ≤ s(t)

Here S_jk is the share of track j still on treatment at the start of phase k (S_j1 = 1). With π_k the fail track's share of those on treatment at the start of phase k:

> μ_0 + (1 − c) μ_f ≤ s (phase 1);   π_k μ_f ≤ s (phases 2 and 3)

The start of each phase is the conservative point: within a phase, the fail track's share falls as it dies faster. A draw that breaks the rule in any year, or needs μ_f < 0, gets zero likelihood.

**The fail track alone may die faster than untreated TB.** The people treatment doesn't cure are taken to be disproportionately those who would die fastest anyway (late, severe disease; comorbidities). A regimen with higher efficacy or adherence then lowers deaths on treatment, by putting fewer people on the fail track.

## Why not the rule per track

The rule could instead hold on each track and phase: μ_0 ≤ s and μ_0 + μ_f ≤ s. That caps how many deaths a course can produce. The cure track holds most people, but dies of TB only in months 0–2, and the fail track is small, so the cap is about s × 2 months ≈ 2.5–3% at high c, plus 0.3% background. `sym_dead` falls by about 40% from 1995 to 2024 in the calibrated models, while WHO's died share doesn't fall.

**Across exp 40's prior draws** ([exp 41](../../experiments/41_treatment_design_revisions/README.md), change 2; `deaths_check.py`):

| Rule | Holds at every knot (1999, 2003, 2014, 2023) | Where the relapse target fits |
|---|---|---|
| Per track and phase | 7.4% | 0.7% |
| Averaged over tracks, per phase (the rule) | 88.7% | 89.3% |

- **Per track:** below `sym_dead` ≈ 0.2 in 2023 no treatment parameters satisfy it, and it holds in 1% of draws at the highest fifth of α. As a hard rule it would push the calibration towards higher `sym_dead` and lower α.
- **Averaged:** the averaged hazard at the worst phase is a median 0.49 × s in 1999 and 0.75 × s in 2023. Over a whole course, TB deaths per start are 27–42% of what the same people would suffer untreated over 6 months. The draws breaking it are mostly at high u (median 0.92), where early deaths are already near `sym_dead`. `sym_dead` needn't rise.

**Lowest `sym_dead` (per year) at which the per-track cap reaches 3.9%** (background death about 0.005 per year; one cure-track share in every year; `check_deaths_on_treatment.py`):

| Year | α = 1 | α = 0.95 | α = 0.9 | α = 0.85 |
|---|---|---|---|---|
| 2014 | 0.206 | 0.190 | 0.177 | 0.165 |
| 2017 | 0.206 | 0.190 | 0.176 | 0.164 |
| 2020 | 0.205 | 0.189 | 0.176 | 0.164 |
| 2024 on | 0.205 | 0.189 | 0.175 | 0.163 |

## Interventions acting on people already on treatment

The rule guarantees that moving people into treatment (more coverage, earlier treatment) can't raise their risk of TB death. It doesn't guarantee it for interventions that act during a course. Cutting loss to follow-up keeps fail-track people on treatment, at μ_f, which exceeds s in 64–79% of the draws where relapse fits (median 1.2–1.7 × s), instead of returning them to untreated TB at s.

A rough simulation over 3 years with retreatment (`ltfu_check.py`) finds that halving h changes TB deaths per fail-track start by −0.0003 to +0.0029, against 0.31–0.47 (Monte Carlo SE of the differences about 0.0015). The extra time at μ_f is offset by what follows completion: a relapsing state with no TB death, and recorded failures restarting at once.

**Checked in exp 41 (stage 1b):** more coverage, less loss to follow-up and higher α must each lower TB deaths, for all starts and for fail-track starts. If halving h raises fail-track deaths beyond noise, the fallback is the per-track rule with TB death on the cure track after month 2 too, with the fail track r times the cure track's hazard (feasible in 54% of draws, needing deaths spread over the course and r below about 2; `rule_b_check.py`).

## What to check after recalibration

1. **The coverage check:** the share of prior draws rejected by the rule, by year.
2. **The posterior:** the averaged hazard ratio m̄_k ÷ s at the worst phase, and the fail track's μ_f ÷ s, reported as outputs.
3. **Side effects:** the fit to the mortality and burden targets, and relapse among completers against the Indian studies.

## Reproducing

From the repo root:

- `v4/.venv/bin/python methods/treatment/check_deaths_on_treatment.py`: the per-track floor table, and exp 35's 400 draws (`sym_dead` from exp 32's parameters, background death from exp 35's runs); saved to `check_deaths_on_treatment.obj`.
- `experiments/41_treatment_design_revisions/deaths_check.py`, `ltfu_check.py` and `rule_b_check.py`: the rules compared on exp 40's draws.
