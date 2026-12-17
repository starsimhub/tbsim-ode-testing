# 51: review of the calibrated parameters' priors

**Purpose:** to decide, before exp 51's design, which priors to widen. It takes stock of the existing priors and their sources, with no new literature search. For each calibrated parameter, it gives the prior, where the prior comes from, and where exp 50's posteriors sit against it.

**How to read "against a bound":** the share of the posterior's draws in the outermost 5% of the prior's mass at that end. With no pull from the data it would be about 5%. Well above 5% means the data push the parameter against that edge of its prior, and a wider prior would let it go further.

**Posteriors** are exp 50's arm 0 (exp 49's model with the 2005 targets): median and 95% interval. "Against a bound" gives the range over arms 0, 1, 3 and 4. Exp 50's arms 1, 3 and 4 widened ζ and u_pre, and their values for those two are shown separately. Numbers: [prior_review.out](prior_review.out), from [prior_review.py](prior_review.py).

## Parameters pushing against a bound

| Parameter | Prior: median (95%) | Posterior, arm 0 | Against a bound | Source of the prior |
|---|---|---|---|---|
| f, share of clinical diagnoses that aren't TB | U(0, 0.9): 0.45 (0.02–0.88) | 0.85 (0.65–0.90) | **39–48% at the top (0.9)** | The private-sector review: about 37% of clinical diagnoses are TB (van Lieshout Titan et al. 2026), so f ≈ 0.6. The bound keeps x·f well below 1 |
| π, reinfection risk ÷ first infection | U(0.2, 1): 0.60 (0.22–0.98) | 0.25 (0.20–0.49) | **38–44% at the bottom (0.2)** | tb_LAI_TPT's box. A widely cited meta-analysis (Andrews et al. 2012) puts protection from earlier infection at about 79% (rr ≈ 0.21), so the bound sits near that central value |
| TB death rate, symptomatic, 1995 (per year) | U(0.20, 0.50): 0.35 (0.21–0.49) | 0.44 (0.30–0.50) | **11–19% at the top (0.5)** | tb_LAI_TPT, which narrowed it from 0.01–1 for efficiency |
| non_rec, non-infectious TB → recovery (per year) | U(0.14, 0.23): 0.185 (0.142–0.228) | 0.161 (0.141–0.217) | **10–14% at the bottom (0.14)** | Horton et al. 2023's bounds, through tb_LAI_TPT |
| ζ, extra return to TB after private treatment | Beta(2.5, 15): 0.13 (0.03–0.34) | 0.20 (0.06–0.40) | **14% in the prior's upper tail** (7% in arm 3) | Fitted to the private-sector review's r_u of 0.27 (0.13–0.45); no Indian cohort follows unnotified courses. Arm 1's U(0.2, 1) gives 0.45 (0.22–0.80) |
| Unnotified share, 2019 ÷ before 2015 | U(0.25, 0.7): 0.475 (0.26–0.69) | 0.38 (0.26–0.63) | **9–12% at the bottom (0.25)** | The review: drug sales fell 44% over 2016–2019 (central 0.49) |
| Relapse half-life (months) | U(2.5, 7.5): 5.0 (2.6–7.4) | 5.5 (2.8–7.4) | 6–12% at the top (7.5) | Cohorts followed 18–24 months: eventual relapse 1.1–1.5 × relapse by 12 months. 7.5 months gives 1.49 × |
| Unnotified share, 2024 ÷ 2019 | U(0, 1): 0.5 (0.03–0.98) | 0.30 (0.01–0.90) | 4–11% at the bottom (0) | The review's extrapolation (central 0.41); no drug-sales data after 2019 |

## Parameters inside their priors

| Parameter | Prior: median (95%) | Posterior, arm 0 | Source of the prior |
|---|---|---|---|
| `beta` (per year) | log-U(2, 60): 11 (2.2–55) | 17.7 (10.6–27.9) | A wide range, set after exp 49 |
| Asymptomatic infectiousness | U(0.5, 1): 0.75 (0.51–0.99) | 0.81 (0.57–0.99) | tb_LAI_TPT |
| Clearance of recent infection | log-U(0.5, 1.5): 0.87 (0.51–1.46) | 0.91 (0.52–1.45) | Horton et al. 2023, with tb_LAI_TPT lowering the bottom (from 0.93) and narrowing the top (from 3.3) |
| Recent → non-infectious | U(0.04, 0.45): 0.25 (0.05–0.44) | 0.29 (0.10–0.44) | Horton et al. 2023, upper bound widened by tb_LAI_TPT |
| Recent → asymptomatic | log-U(0.01, 0.6): 0.078 (0.011–0.54) | 0.25 (0.12–0.49) | Horton et al. 2023, upper bound widened by tb_LAI_TPT. In the upper half of its prior, not at the bound |
| Recent → remote latent | U(0.1, 12): 6.0 (0.4–11.7) | 4.9 (1.2–11.0) | tb_LAI_TPT's range for its time-since-infection decay |
| φ, remote ÷ recent progression | U(0, 0.1): 0.05 | 0.033 (0.002–0.087) | CONVENTIONS.md 2's upper range |
| Non-infectious → asymptomatic | U(0.21, 0.28) | 0.245 (0.212–0.278): the prior | Horton et al. 2023 |
| Asymptomatic → non-infectious | U(0.70, 2.03): 1.36 (0.73–2.00) | 1.08 (0.76–1.61) | Horton et al. 2023, lower bound widened by tb_LAI_TPT. Exp 49's posterior was against 0.7 |
| Asymptomatic → symptomatic | U(0.56, 0.99) | 0.78 (0.62–0.95) | Horton et al. 2023, upper bound widened by tb_LAI_TPT |
| Symptomatic → asymptomatic | U(0.46, 0.85) | 0.72 (0.50–0.84) | Horton et al. 2023, upper bound widened by tb_LAI_TPT |
| Fall in TB death rate by 2024 | U(0, 1) | 0.65 (0.40–0.79) | tb_LAI_TPT |
| Notified coverage, 2024 | U(0.30, 0.95) | 0.51 (0.43–0.59) | tb_LAI_TPT (0.50–0.95), lowered to 0.30 in exp 37 when 0.50 bound it |
| Coverage 2010 ÷ 2024 | U(0, 1) | 0.59 (0.40–0.81) | tb_LAI_TPT |
| Adherence α | U(0.6, 0.95): 0.78 (0.61–0.94) | 0.85 (0.77–0.92) | Imperial et al. 2018 (outcomes by doses missed in trials) |
| Relapse share σ | U(0.5, 0.9) | 0.72 (0.53–0.88) | Trials (Fox et al. 1999; Johnston et al. 2017): σ ≈ 0.6–0.9 |
| Hidden failure share κ | U(0, 1) | 0.89 (0.68–0.96) | None: uniform by design; the hidden-failure target informs it |
| ψ, partial cure after loss to follow-up | Normal(2.5, 0.3): 2.5 (1.9–3.1) | 2.49 (1.97–3.09): the prior | Wallis et al. 2013, 2016: relapse against treatment duration in trial arms (slope 2.5, SE 0.23). Narrow, and the data don't inform it |
| ω, reinfection risk after cure | U(0, 1) | 0.45 (0.02–0.98): the prior | None: uniform |
| u_μ, TB death on treatment | U(0, 1) | 0.54 (0.06–0.90) | None: uniform, limited by the deaths rule |
| u_pre, unnotified share before 2015 | Beta(29.7, 23.1): 0.56 (0.43–0.69) | 0.57 (0.47–0.66) | The review's drug-sales calculation, with course length assumed at 2–6 months. Narrow. With exp 50's wider prior (arms 3 and 4), 0.45 (0.19–0.63) |

## Fixed inputs that act like narrow priors

These aren't calibrated, so they are fixed at one value:

- **Clinically diagnosed shares of notifications, 0.30 (public) and 0.65 (private):** from data. With f they cap over-detection (even f = 1 gives 0.65 in 2019).
- **x_u = 0.92,** the clinically diagnosed share of unnotified private courses: sets τ(f).
- **Trial efficacy 0.95** and **relapse after a full course, r = 0.05** (ψ's curve).
- **No treatment before 1995**, notified or private.
- **WHO's died share (3.88%, the 1999–2023 mean) and the lost share's curve**, which the treatment solves reproduce.
- **The TB death rate's floor in 2024, 0.05 per year.**

## Points for discussion

- **f and π are the two parameters held hardest by their bounds.** f's literature value is about 0.6 and its posterior is already near 0.85, so widening its bound means accepting that almost every clinical diagnosis is wrong. The fixed clinically diagnosed shares are the other way to allow more over-detection. π's bound sits at the literature's central value, so widening it to about 0.1 would stay within that literature's range.
- **The 1995 TB death rate and non_rec** are pushed moderately against bounds that tb_LAI_TPT narrowed for efficiency or took from Horton et al.
- **ζ, u_pre and ψ** have narrow priors from thin evidence: one review for the two private-sector parameters, one meta-regression for ψ. ζ is pulled against its prior, u_pre isn't, and ψ is left at its prior by the data.
- **The two unnotified-share ratios and the relapse half-life** are mildly against their bounds.

## Decisions so far (user, 2026-12-17)

- **π:** widen the lower bound from 0.2 to 0.1, still within the reinfection meta-analysis's range.
- **TB death rate, symptomatic, 1995:** widen to U(0.1, 1); the current bounds aren't informed by evidence.
- **non_rec:** possibly lower the bottom from 0.14 to 0.1 (undecided). This would depart from Horton et al. 2023's bounds, and the README should say so.
- **ζ:** Beta(1.5, 4) in place of Beta(2.5, 15): median about 0.25, reaching about 0.7, so a private course for someone with TB cures between about a third and all as often as a notified one.
- **Unnotified share, 2019 ÷ before 2015:** U(0.1, 0.7) in place of U(0.25, 0.7).
- **Relapse half-life:** U(2.5, 10) months in place of U(2.5, 7.5). At 10 months, eventual relapse is 1.77 × relapse within 12 months, above the cohorts' 1.1–1.5.

## Design decisions so far (user, 2026-12-17), for the README

- **In every arm:** the broadened previously treated target, Beta(15.5, 59.5) (12.4–30.5%), in place of WHO's 15.5% alone; the widened priors above; exp 50's targets, the 2005 ratios included; TB deaths on private treatment (as in exp 50's arms 1–4).
- **Separate arms:** false positives in the previously treated share (g = r × pt, r ~ U(0, 2)); a recording factor q on previously treated notifications; treatment before 1995.
- **q** applies to all previous treatment (notified and unnotified alike): the model's previously treated share of notifications × q is compared with the target.
- **One seed per arm** (exploration); the arm adopted is to be rerun with a second seed to check convergence.
- **Treatment before 1995:** all unnotified private treatment (private outcomes, ζ, TB deaths), rising linearly from 0 in a start year around rifampicin's wider use to a calibrated 1994 level, with a low upper bound. From 1995 the 1994 level is held and fades linearly to the per-notification private rate, P(t) × the notified rate, by 2005.
- **Treatment before 1995:** from 1980 (rifampicin in wider use in India); the 1994 level, per person with symptomatic TB per year, U(0, 0.5).
- **q:** U(0.5, 1).
- **non_rec:** unchanged, U(0.14, 0.23) (Horton et al. 2023).
- **u_pre:** 0.7 × Beta(2, 2) (exp 50's arm 3 prior) in every arm.
- **ζ:** U(0.2, 1) (exp 50's arm 1 prior), replacing the Beta(1.5, 4) noted above.
