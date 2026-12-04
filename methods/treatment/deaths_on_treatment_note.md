# Deaths on treatment: a constraint to check after recalibration

## The rule and the structure

In the treatment model ([treatment_parameters_v12.docx](treatment_parameters_v12.docx)), a course of 6 months is drawn at its start onto one of two tracks:

- **The cure track** holds a share c (the cure-track share: those durably cured if they complete, c = α × e on the daily regimen). TB deaths happen only in the first 2 months, at a hazard μ_0.
- **The fail track** holds the rest (1 − c). TB deaths happen throughout, at μ_0 + μ_f in months 0–2 and μ_f after.

Background deaths and loss to follow-up apply on both. The TB death hazards are solved so that each course gives WHO's died share, d = 3.9% (constant), and lost share, ℓ(t).

**The rule:** treatment must never raise the risk of death. No TB death hazard on treatment may exceed sym_dead, the death rate of untreated symptomatic TB, in any phase, including the first 2 months.

## The issue

The rule caps how many deaths a course can produce. The cap is reached when the cure track dies at sym_dead for 2 months, and the fail track at sym_dead for 6. The cure track holds most people, but only for 2 months, and the fail track is small. So the cap falls with sym_dead and as c rises.

Exp 32's calibrated sym_dead falls by 40% from 1995 to 2024, and is constant after. WHO's died share doesn't fall. By the mid-2020s, the cap is below 3.9% unless sym_dead is high enough or α low enough.

**Lowest sym_dead (per year) at which the cap reaches 3.9%** (background death about 0.005 per year; one cure-track share, c = α × e, in every year):

| Year | α = 1 | α = 0.95 | α = 0.9 | α = 0.85 |
|---|---|---|---|---|
| 2014 | 0.206 | 0.190 | 0.177 | 0.165 |
| 2017 | 0.206 | 0.190 | 0.176 | 0.164 |
| 2020 | 0.205 | 0.189 | 0.176 | 0.164 |
| 2024 on | 0.205 | 0.189 | 0.175 | 0.163 |

**Exp 32's posterior against it.** Its sym_dead in 2024 has median 0.191 per year (5th percentile 0.150). The share of its 400 draws (from exp 35) that break the rule:

| Year | α = 1 | α = 0.95 | α = 0.9 | α = 0.85 |
|---|---|---|---|---|
| 2014 | 3% | 0% | 0% | 0% |
| 2017 | 12% | 3% | 0% | 0% |
| 2020 | 34% | 15% | 4% | 1% |
| 2024 on | 66% | 46% | 32% | 14% |

The binding years are 2024 on, where sym_dead is lowest. Even where the rule holds, it can be at its limit: the cure track dies at the full sym_dead for 2 months, so treatment prevents no early deaths.

Worked example, 2020, per 1,000 starts, at the median sym_dead (0.22) and α = 1: the cure track (950 people) can produce at most 33 TB deaths in 2 months, the fail track (50) at most 5, and background 2–3. That's 41 in all, against WHO's 47 that year. At the model's constant 3.9% (39), it fits, but only just.

## How recalibration could resolve it

Draws that break the rule have no solution for μ_0 and μ_f and get zero likelihood. So the recalibration will move toward combinations that satisfy it:

- **A higher sym_dead in the 2020s** (a smaller decline from 1995). This would also ease exp 32's tension on the mortality trend, where modelled mortality falls too fast (2024 ÷ 2015 of 0.58 against a target of 0.66).
- **A lower α:** a bigger fail track. This is limited by relapse: relapse among completers is (1 − c) × σ, which the planned Indian relapse targets constrain.
- **σ doesn't enter the cap directly.** The fail track's size depends only on c, and both its relapses and its failures can die on treatment. σ matters through the relapse targets, which limit how low α can go.

## What to check after recalibration

1. **Prior draws:** in the coverage check, the share rejected by the rule, by year. Most rejections should be in 2024 on.
2. **The posterior:** sym_dead in 2024 against the floor for each draw's α (the first table, recomputed by `check_deaths_on_treatment.py`).
3. **How close the rule is:** the share of draws where the cure track's hazard in months 0–2 is within, say, 5% of sym_dead.
4. **Side effects:** the fit to the mortality and burden targets, and relapse among completers against the Indian studies.

If the rule still binds for most of the posterior, revisit the structure or the data:

- a died share that varies by year;
- the assumption that the cure track has no TB deaths after month 2;
- whether WHO's "died" overstates TB deaths on treatment (it counts every cause).

## Reproducing

Run from the repo root: `v4/.venv/bin/python methods/treatment/check_deaths_on_treatment.py`. It computes the floor table and checks exp 35's 400 draws (sym_dead from exp 32's parameters, background death from exp 35's runs). Results are saved to `methods/treatment/check_deaths_on_treatment.obj`. To check a new posterior, replace the draws and `sym_dead_exp32()`.
