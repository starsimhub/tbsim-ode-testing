# 50: summary — weaker unnotified private treatment and targets for 2005

**Track:** v4 (tbsim `1fa92cf`, starsim `784457c8`). SMC on Coiled at commit `2413750`: 8 runs, one per 32-core VM, 2.7–3.2 hours each, about $40 in all (6 of the 8 VMs fell back to on-demand; [coiled/README.md](coiled/README.md), "Spot VMs").

## Result

**The two 2005 targets do most of the work; the four ways of weakening private treatment add little.** Arm 0 is exp 49's model with only the new targets. Its posterior moves the fall in incidence and TB mortality from 2005 to 2015 most of the way to WHO's (incidence 2015 ÷ 2005: 0.68 against exp 49's 0.47 and the data's 0.79; mortality: 0.44 against 0.26 and 0.55). The 15+ prevalence in 1995 falls from 1,560 to 730 per 100,000. The arms that weaken private treatment move the ratios a little further (incidence 0.70–0.73, mortality 0.47–0.50) and fit no better: arm 0 has the highest log evidence.

**No arm meets all three adoption criteria.** In every arm Prev_to_Notif's median (2.95–3.04 years) sits just above its interval's upper end (2.88). Arm 3 is the only two-seed arm whose seeds agree. So no posterior is adopted.

**Why the posterior doesn't make treatment less effective, or private treatment weaker, to keep the burden up:**

- **Prev_to_Notif depends on coverage, not on how well treatment works.** It is close to the reciprocal of notifications per prevalent case. With less effective treatment, prevalence and notifications rise together, so the ratio barely moves: adherence from 0.81 to 0.60 at arm 0's best point moves it from 2.81 to 2.76. Only more notified coverage lowers it, and more coverage steepens the fall from 2005.
- **Less effective notified treatment is held back by the previously treated share of notifications.** In v14 every fail-track course ends in relapse, hidden failure or recorded failure, and those people come back and are notified again as previously treated. Lowering adherence raises incidence 2015 ÷ 2005 towards the data (0.70 → 0.79), but the previously treated share rises from 15% to 26% against its 15.4% target. That share and relapse within 12 months cost 30 log-likelihood units at α = 0.6. The posterior uses the lever as far as those targets allow: adherence 0.85 against exp 49's 0.89, with relapse within 12 months at 0.105 against the data's 0.068.
- **The same applies to the trade you suggested.** Raising coverage to 0.6 with adherence 0.75 meets Prev_to_Notif (2.15). But the previously treated share rises to 21%, and the 2005 ratios end up further from the data than at the best point. Larger trades fail worse.
- **Arm 0 already weakens private treatment, through f.** The 2005 targets push f, the share of private diagnoses that aren't TB, to its upper bound (0.85 against exp 49's 0.70). Private cures per notification before 2015 halve, from 0.87 to 0.44. Arms 1–4 cut them further (0.13–0.35), with diminishing returns.
- **Weakening private treatment further costs fit after 2015.** With no private treatment at all (u_pre = 0) at arm 0's best point, both 2005 ratios reach the data (0.81 and 0.56). But the log-likelihood falls by 7: the falls in deaths and notifications from 2015 to 2024 move off their targets, because u_pre lowers private treatment in every year. Making private treatment useless (ζ = 1) sends everyone it treats back as a previously treated case: that share reaches 24%, at a cost of 17 units.

- **Over-detection can't close the gap either: it is already near its ceiling.** Reported notifications are true notified starts × (1 + od), where od, the over-detection, comes from f and the clinically diagnosed share of each sector's notifications (0.30 public, 0.65 private; private share 0.27 in 2019). Only clinical diagnoses can be false, so even f = 1 gives od = 0.65 in 2019. f sits at its prior's upper bound (0.9) in every arm, which gives od ≈ 0.50–0.55. Raising f from the posterior median (0.85) to 1 would lower Prev_to_Notif by about 9%, from 2.95 to about 2.7 years, holding everything else fixed: into its interval, but not near its centre (2.25), which would need od ≈ 1.
- **But over-detected notifications aren't in the previously treated share's denominator,** which may matter more (next section).

## Runs and criteria

8 SMC runs, 1,000 draws each, `moved=0.9999`, `max_moves=100`. No stage reached the cap on moves (at most 38 steps). No run lost a stage, and none crashed or restarted.

| Arm | Seeds agree (of 29–30) | Targets whose median is outside their interval | Draws more than 20 below the best log-likelihood | Log evidence |
|---|---|---|---|---|
| 0: exp 49's model | one seed | Prev_to_Notif | 0% | −9.44 |
| 1: lower effectiveness (ζ ~ U(0.2, 1)) | 22 | Prev_to_Notif, Prev_to_inc | 0% | −10.43 / −9.64 |
| 2: phase-in (δ ~ U(0, 1)) | one seed | Prev_to_Notif, Prev_to_inc | 0% | −10.96 |
| 3: less private treatment (u_pre ~ 0.7 Beta(2, 2)) | 28 | Prev_to_Notif | 0% | −11.90 / −10.97 |
| 4: arms 1 + 3 | 24 | Prev_to_Notif, Mort_Ratio, Notif_Ratio | 0.05% | −10.75 / −11.26 |

The two seeds agree if each seed's median lies inside the other seed's central 50%. Log evidence is SMC's estimate of how well the model fits overall: higher is better, and differences of about 1 are within run-to-run noise (the two seeds of one arm differ by up to 0.9).

- **The seed disagreements are in natural history:** `k_latent`, `inf_asy` and the progression rates in arm 1; `k_latent`, `non_rec` and `asy_sym` in arm 4. The gaps are 0.6–1.3 posterior SDs, along the ridge seen since exp 24.
- **Prev_to_inc** sits just below its interval in arms 1 and 2 (1.56–1.60 against 1.61). It was 1.63 in exp 49.

## Targets and posteriors

Posterior medians (95% intervals in [summary.out](summary.out)), seeds pooled. Exp 49's 2005 ratios come from 200 of its draws.

| | Data (95%) | Exp 49 | Arm 0 | Arm 1 | Arm 2 | Arm 3 | Arm 4 |
|---|---|---|---|---|---|---|---|
| Incidence 2015 ÷ 2005 | 0.79 (0.60–1.00) | 0.47 | 0.68 | 0.70 | 0.69 | 0.70 | 0.73 |
| TB deaths 2015 ÷ 2005 | 0.55 (0.42–0.72) | 0.26 | 0.44 | 0.47 | 0.47 | 0.47 | 0.50 |
| Prev_to_Notif (years) | 2.25 (1.77–2.88) | 2.72 | 2.95 | 3.00 | 2.98 | 2.96 | 3.04 |
| TB deaths 2024 ÷ 2015 | 0.73 (0.58–0.93) | 0.70 | 0.63 | 0.60 | 0.61 | 0.60 | 0.58 |
| Notifications 2024 ÷ 2015 | 1.42 (1.17–1.73) | 1.30 | 1.34 | 1.25 | 1.27 | 1.24 | 1.16 |
| Relapse within 12 months | 0.068 (0.027–0.135) | 0.077 | 0.105 | 0.087 | 0.105 | 0.117 | 0.092 |
| Previously treated share of notifications | 0.154 (0.125–0.186) | 0.152 | 0.148 | 0.155 | 0.150 | 0.145 | 0.152 |
| Previously treated share of prevalent TB (output; survey 0.265) | — | 0.111 | 0.099 | 0.102 | 0.100 | 0.094 | 0.100 |
| 15+ prevalence per 100,000, 1995 | — | 1,560 | 730 | 670 | 720 | 700 | 620 |
| Adherence α | | 0.89 | 0.85 | 0.88 | 0.84 | 0.82 | 0.87 |
| f (private diagnoses that aren't TB) | | 0.70 | 0.85 | 0.85 | 0.85 | 0.84 | 0.84 |
| u_pre | | 0.60 | 0.57 | 0.57 | 0.57 | 0.45 | 0.44 |
| ζ | | 0.13 | 0.20 | 0.45 | 0.15 (δ 0.27) | 0.15 | 0.60 |
| Notified coverage 2024 | | 0.57 | 0.51 | 0.49 | 0.50 | 0.50 | 0.47 |
| Coverage 2010 ÷ 2024 | | 0.75 | 0.59 | 0.65 | 0.64 | 0.67 | 0.72 |
| Private cures per notification, before 2015 | | 0.87 | 0.44 | 0.32 | 0.35 | 0.29 | 0.13 |

Private cures per notification is P × (1 − r_n)(1 − ζ): unnotified private courses for people with TB per notification (P), times the share of them cured. It is computed at 100 rerun draws per arm (200 for exp 49) ([private.out](private.out)). In arms 1–4, which have TB deaths on private treatment, the share cured is (1 − r_n − d_u)(1 − ζ), with d_u about 3.6%; the values here and in fig_outcomes leave d_u out, so they overstate private cures by about 4–5% of their value (exp 51's analysis).

![Posterior of each target by arm, against exp 49's and the data](fig_targets.png)

*Each target's posterior by arm, with exp 49's and the data's 95% interval.*

![Posterior of each parameter by arm, against exp 49's and the prior](fig_parameters.png)

*Each parameter's posterior by arm, with exp 49's.*

**Question 1: which way of weakening fits, and how far does it bring the early burden down?**

- **The arms fit about equally, and none better than arm 0.** Each data point is matched as well in every arm, and arm 0 has the best log evidence (−9.44).
- **The burden before 2010 halves in every arm against exp 49's.** 15+ prevalence in 1995 is 620–730 per 100,000, against 1,560. TB mortality in 2000 is still above WHO's pulmonary-scaled, HIV-negative estimate in every arm, though inside the bounds of its estimate for every form and HIV status; incidence is above the pulmonary-scaled estimate but inside WHO's wide bounds.

![Trajectories by arm, 1995–2041, against WHO's estimates and the targets](fig_trajectories.png)

*Posterior medians by arm (100 draws an arm), arm 0's 95% band and exp 49's median, against WHO's estimates (both series, 95% bounds), notifications, and the targets' 95% intervals in red, including the 2040 prevalence anchor.*

**Question 2: do lower effectiveness and a lower level separate?**

- **No.** In arm 4, with both open, the posterior lowers both: ζ 0.60 and u_pre 0.44.
- **The previously treated shares don't tell them apart:** 0.145–0.155 of notifications and 0.094–0.102 of prevalent TB in every arm. The prevalence share stays far below the survey's 0.265, as in exp 49.

![True outcomes of a notified course by arm, and cure shares of notified and private courses](fig_outcomes.png)

*True outcomes of notified courses started in 2019–2023 by arm (posterior means), and the cure shares of notified and private courses (medians and 95%).*

**Question 3: how do the posteriors move against exp 49's?**

- **Up:** f, to its bound.
- **Down:**
  - notified coverage in 2024 (0.57 → 0.47–0.51) and in 2010 relative to 2024 in arm 0 (0.75 → 0.59);
  - adherence, in arms 0, 2 and 3.
- **Relapse within 12 months** rises from 0.077 to 0.09–0.12.

The lower coverage is why Prev_to_Notif leaves its interval.

## The two analyses behind "why"

### Reweighting each posterior without one target

[summary.out](summary.out), section 6. Each arm's posterior is reweighted with one target's likelihood (or a group's) taken out, to show how far that target holds the posterior back. With few effective draws these are directions, not estimates: ESS is the effective number of draws left.

- **Without Prev_to_Notif:** the ratio rises to 3.9–4.3 years, and the 2005 ratios move to the data (incidence 0.73–0.80, mortality 0.50–0.56), with lower coverage. ESS is 2–32.
- **Without the 2005 ratios:** Prev_to_Notif falls back to 2.8, and adherence returns to 0.85–0.91. ESS is 9–53.
- **Without relapse within 12 months:** adherence falls further, to 0.77–0.84, and relapse rises to 0.12–0.17, improving the 2005 ratios slightly.
- **Without Notif_Ratio:** arms 3 and 4 lower u_pre to 0.30–0.31.

### One lever at a time from arm 0's best point

[levers.out](levers.out); [fig_levers.png](fig_levers.png). Starting from arm 0's best point (log-likelihood 13.5), one parameter is moved at a time. `beta` is retuned each time so that 2020's 15+ prevalence is unchanged, as calibration would.

| Lever (best point's value) | Value | Prev_to_Notif | Inc. 2015 ÷ 2005 | Deaths 2015 ÷ 2005 | Previously treated share | Log-likelihood change | Main costs |
|---|---|---|---|---|---|---|---|
| Best point | | 2.81 | 0.70 | 0.43 | 0.152 | 0 | |
| Adherence α (0.81) | 0.70 | 2.77 | 0.74 | 0.46 | 0.210 | −10 | previously treated share, relapse within 12 months |
| | 0.60 | 2.76 | 0.79 | 0.50 | 0.260 | −30 | the same |
| Coverage 2024 (0.48) | 0.60 | 2.18 | 0.64 | 0.37 | 0.174 | −4 | deaths 2015 ÷ 2005 |
| Coverage 0.6 and α 0.75 | | 2.15 | 0.67 | 0.39 | 0.210 | −10 | previously treated share |
| u_pre (0.58) | 0 | 2.82 | 0.81 | 0.56 | 0.122 | −7 | deaths 2024 ÷ 2015, notifications 2024 ÷ 2015 |
| ζ (0.12) | 1 | 2.82 | 0.83 | 0.56 | 0.239 | −17 | previously treated share |
| Coverage 2010 ÷ 2024 (0.63) | 0.35 | 3.24 | 0.80 | 0.51 | 0.134 | −6 | Prev_to_Notif, deaths 2024 ÷ 2015 |
| Fall in TB death rate (0.73) | 0.3 | 2.91 | 0.66 | 0.49 | 0.146 | −15 | TB deaths ÷ incidence 2024 |
| Relapse half-life (7 months) | 24 months | 2.81 | 0.70 | 0.43 | 0.154 | +1 | none |

Relapse σ, hidden failure κ and the relapse half-life barely move the 2005 ratios or Prev_to_Notif: they shift people between outcomes that all come back. Each lever that brings the 2005 ratios to the data breaks a target after 2015 or the previously treated share.

![Targets as each lever moves from arm 0's best point](fig_levers.png)

*Each column moves one lever from arm 0's best point (dotted line), with `beta` retuned to hold 2020's prevalence. Top: Prev_to_Notif and the 2005 ratios; middle: the treatment targets; both ÷ the data's centre (1 = on the data). Bottom: change in total log-likelihood.*

### Counting false positives in the previously treated share

[false_positives.py](false_positives.py), [false_positives.out](false_positives.out). Over-detection adds notifications that aren't people in the model: reported notifications are true starts × (1 + od), but nobody without TB starts a course. The model's previously treated share is previously treated starts ÷ true starts, while the data's is of reported notifications. Three mismatches follow:

1. false positives are missing from the denominator, which makes the model's share too high;
2. false positives treated before (for example people with lung damage after TB) are missing from the numerator, which makes it too low;
3. people treated earlier for something that wasn't TB and who later get TB are counted as new, which also makes it too low.

The analysis tests the simple correction for 1 and 2 together, with no rerun: the model's share becomes (pt + g·od) ÷ (1 + od), where g is the share of false positives reported as previously treated and od is 2019's over-detection (about 0.5). g ≈ 0.15, the true cases' share, changes nothing. The notif_pt likelihood term is recomputed this way; the posteriors are reweighted by the change, and the lever runs are re-scored.

| g | Model's share at arm 0's best point (data 0.154) | Adherence α: lever run with the best log-likelihood | α 0.6 against the best point | ζ 0.75 against the best point | Coverage 0.6 + α 0.75 against the best point | Reweighted posteriors: α (arms 0–4) | ESS |
|---|---|---|---|---|---|---|---|
| As run | 0.152 | 0.81 (the best point) | −30 | −8 | −9 | 0.82–0.88 | 1,000–2,000 |
| 0 | 0.099 | 0.75 (+3.2) | −5 | +6 | +3 | 0.75–0.82 | 5–11 |
| 0.05 | 0.116 | 0.75 (+0.8) | −11 | +2 | −0.5 | 0.79–0.84 | 17–39 |
| 0.10 | 0.134 | 0.80 (+0.1) | −16 | −1 | −4 | 0.81–0.86 | 121–603 |
| 0.20 | 0.169 | 0.81 (the best point) | −24 | −6 | −8 | 0.86–0.90 | 82–514 |

Log-likelihood changes are against the best point under the same g. The lever runs hold f at the best point's value (0.88, od = 0.54).

- **If false positives are reported mostly as new (g below about 0.05), the correction does push treatment to be less effective.** At g = 0, adherence 0.75 fits better than the best point, private treatment half as effective (ζ 0.5–0.75) fits better by about 6, and coverage 0.6 with adherence 0.75 meets Prev_to_Notif (2.15 years) at no cost. The reweighted posteriors move adherence down by 0.04–0.09 and Prev_to_Notif into its interval in arms 0, 3 and 4, but on 5–11 effective draws, so these are directions only.
- **Relapse within 12 months becomes the next limit.** At adherence 0.6 it is 0.24 against the data's 0.068 (interval up to 0.135), which accounts for most of the remaining cost.
- **At g of 0.10 or more, the gain is small or reversed.** The answer depends on g, which neither the model nor the data used here pins down.

## What this means

- **The tension is between Prev_to_Notif and the 2005 ratios.** Prev_to_Notif needs many notifications per prevalent case, so high notified coverage. The 2005 ratios need a slow fall in burden. In v14, every notified course either cures or brings the person back as a previously treated case. So high coverage can only coexist with a slow fall if many people return, and the previously treated share of notifications (15%) rules that out.
- **What could relieve it:** notifications that neither cure nor come back.
  - **Counting over-detected notifications in the previously treated share**, with an assumed share g reported as previously treated. It helps if g is well below the true cases' 0.15 (previous section), so g needs evidence first.
  - **Previously treated people notified as new**, so they don't count in the previously treated share.
  - **Treatment before 1995**, which would lower the burden before 2005 without steepening the fall after it.

  These are model changes, for you to decide on.
- **Weakening private treatment isn't the missing piece.** Arm 0 already lowers private cures through f. Removing private treatment would fit 2005 but not the trends after 2015.

## Not covered

- **Arms 0 and 2 ran one seed each,** so their convergence wasn't checked.
- **Arms 1 and 4 weren't rerun with longer moves.**
- **The levers start from one point,** arm 0's best. Elsewhere in the posterior the costs differ in size, though the reweighting points the same way.

## Files

- **Runs:**
  - `smc_arm<a>_seed<s>.obj`: SMC results, collected from Coiled;
  - `coiled/logs/prod1/`: the runs' logs;
  - `coiled/jobs.jsonl`: the submissions.
- **Tables:**
  - [summary.out](summary.out), with `summary_*.csv`: runs, agreement, targets, parameters, criteria, reweighting, correlations;
  - [reruns.out](reruns.out): true treatment outcomes and prevalence by year;
  - [private.out](private.out): private treatment and previously treated shares;
  - [levers.out](levers.out), with `levers.csv` and `levers.obj`;
  - [false_positives.out](false_positives.out), with `false_positives_posteriors.csv` and `false_positives_levers.csv`.
- **Figures:** shown above. The raw data behind them are in `summary_figdata.obj`, `reruns_trajectories.csv`, `reruns_outcomes.csv` and `levers.csv`.
- **Code:** [analysis.py](analysis.py), with commands `tables`, `reruns`, `levers`, `private` and `figures`; [false_positives.py](false_positives.py).
