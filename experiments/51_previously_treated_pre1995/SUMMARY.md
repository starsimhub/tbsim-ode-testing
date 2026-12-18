# 51: summary — the previously treated share, wider priors, and treatment before 1995

**Track:** v4 (tbsim `1fa92cf`, starsim `784457c8`). SMC on Coiled: one seed per arm at commit `14480e3`, and a second seed for arm 3 at `98b0242` (the same model; only the analysis changed). Each run had its own 32-core spot VM (`F32als_v7` or `F32als_v6`) and took 2.5–3.3 hours. Every VM was spot and arrived within 5 minutes; none was reclaimed.

## Result

**The common changes ease the tension between Prev_to_Notif and the 2005 ratios.** Arm 0 has exp 50's model with TB deaths on private treatment, plus the broadened previously treated target and six wider priors. Against exp 50's arm 1, the same model before these changes:

- **Prev_to_Notif** comes into its interval: 2.70 years against 3.00 (data 2.25, 1.77–2.88).
- **The 2005 ratios** move most of the rest of the way to the data:
  - incidence 2015 ÷ 2005: 0.77 against 0.70 (data 0.79);
  - TB mortality 2015 ÷ 2005: 0.51 against 0.47 (data 0.55).
- **Treatment gets weaker:**
  - adherence α 0.85 against 0.88 (α, with the course's efficacy, sets the share of notified courses that put someone on the path to cure);
  - a private course cures 24% of the people with TB it treats, against 46%.
- **The cost:** two targets now sit just outside their intervals.
  - Prev_to_inc: 1.57 against 1.61–2.73. It was 1.60 in exp 50.
  - TB mortality 2024 ÷ 2015: 0.567 against 0.578–0.927.

**Of the three additions, only treatment before 1995 (arm 3) helps:**

- **It fits best:**
  - log evidence −8.24 and −7.33 (two seeds) against arm 0's −9.17;
  - best log-likelihood 16.2 against 13.5;
  - mortality 2024 ÷ 2015 back inside its interval (0.61).
- **Its two seeds agree** on all 30 parameters (each seed's median inside the other's central 50%; largest gap 0.61 SD, for ω, which sets the reinfection risk after cure between π and 1 as π + ω(1 − π), where π is the reinfection risk of anyone with past infection relative to someone never infected). The results for arm 3 below pool them.
- **The data favour more private treatment before 1995 than the prior:** ρ₉₄, the rate of unnotified private courses per person with symptomatic TB per year reached in 1994 (rising linearly from 0 in 1980), is 0.35 (0.04–0.49) against the prior's median of 0.25.
- **It brings the burden in the late 1990s closer to WHO's:** TB mortality in 2000 is 90 per 100,000 against 112 in arms 0–2. WHO's estimates are 98 for every form and 60 for pulmonary-scaled, HIV-negative TB.

**Arms 1 and 2 add nothing:**

- **Arm 1 (false positives, r):** r is how often people notified without TB are recorded as previously treated, relative to people with TB (r = 1: equally often). Its posterior is its prior, 1.01 (0.09–1.93). Once the target is broadened, nothing pushes the share down.
- **Arm 2 (recording factor q):** q is the share of people's earlier treatment that notification records capture. The arm has the lowest log evidence (−11.06), and q moves only a little above its prior's centre, to 0.81.

**No arm meets every criterion.** Prev_to_inc sits below its interval in every arm. Arms 2 and 3 miss only that target. None has a stage at the cap on moves, and none puts weight more than 20 below its best log-likelihood.

**The previously treated share of prevalent TB stays at 10–12%** in every arm, against the survey's 26.5%.

## Runs and criteria

Five SMC runs (one seed per arm, two for arm 3), 1,000 draws each, `moved=0.9999`, `max_moves=100`. No stage reached the cap on moves (at most 39 steps), and no run crashed or restarted.

| Arm | Adds | Targets whose median is outside their interval | Draws more than 20 below the best log-likelihood | Log evidence | Best log-likelihood |
|---|---|---|---|---|---|
| 0 | Common changes only | Prev_to_inc, Mort_Ratio | 0% | −9.17 | 13.5 |
| 1 | False positives in the previously treated share (r) | Prev_to_inc, Mort_Ratio | 0% | −9.11 | 13.0 |
| 2 | A recording factor on previous treatment (q) | Prev_to_inc | 0% | −11.06 | 11.5 |
| 3 | Unnotified private treatment from 1980 (ρ₉₄) | Prev_to_inc | 0.05% | **−8.24 / −7.33** | **16.2** |

Log evidence is SMC's estimate of the model's overall fit: higher is better. Arm 3's two seeds differ by 0.9, as exp 50's did, so its lead of 0.9–1.8 over arm 0 is about one to two times run-to-run noise. Its higher best log-likelihood, and Mort_Ratio inside its interval, point the same way.

Mort_Ratio misses narrowly in arms 0 and 1 (medians 0.567 and 0.578 against the interval's lower end of 0.578).

## Targets and posteriors

![Each target's posterior predictive distribution by arm, against the data's 95% interval](fig_targets.png)
*Each target's posterior predictive distribution by arm and for exp 50's arm 1 (dashed), against the data's 95% interval (grey). Exp 50 arm 1's previously treated share is against its own narrower target.*

Posterior medians (95% intervals); * = median outside the data's 95% interval:

| Target | Data | Exp 50 arm 1 | Arm 0 | Arm 1 | Arm 2 | Arm 3 |
|---|---|---|---|---|---|---|
| Prev_to_Notif (years) | 2.25 (1.77–2.88) | 3.00 (2.51–3.66) | 2.70 (2.21–3.33) | 2.80 (2.31–3.44) | 2.74 (2.27–3.39) | 2.72 (2.26–3.36) |
| Incidence 2015 ÷ 2005 | 0.79 (0.60–1.03) | 0.70 (0.61–0.79) | 0.77 (0.66–0.89) | 0.77 (0.65–0.89) | 0.77 (0.65–0.88) | 0.77 (0.65–0.89) |
| Mortality 2015 ÷ 2005 | 0.55 (0.42–0.72) | 0.47 (0.39–0.56) | 0.51 (0.42–0.59) | 0.51 (0.42–0.60) | 0.50 (0.41–0.59) | 0.52 (0.43–0.61) |
| Prev_to_inc (years) | 2.10 (1.61–2.73) | 1.60 (1.32–1.95) | 1.57 (1.29–1.94) * | 1.53 (1.26–1.87) * | 1.50 (1.24–1.83) * | 1.59 (1.29–1.90) * |
| Mort_Ratio, 2024 ÷ 2015 | 0.73 (0.58–0.93) | 0.60 (0.51–0.70) | 0.57 (0.48–0.67) * | 0.58 (0.49–0.69) * | 0.58 (0.49–0.68) | 0.61 (0.50–0.73) |
| Relapse within 12 months | 0.068 (0.027–0.135) | 0.087 (0.046–0.14) | 0.087 (0.043–0.16) | 0.095 (0.045–0.16) | 0.099 (0.049–0.18) | 0.090 (0.047–0.15) |
| Previously treated share of notifications, as compared | 0.204 (0.124–0.305) | 0.155 (0.129–0.185) | 0.173 (0.115–0.24) | 0.168 (0.111–0.26) | 0.156 (0.100–0.23) | 0.169 (0.115–0.24) |

The other ten targets are inside their intervals in every arm ([summary.out](summary.out), section 2).

![Each parameter's posterior by arm, with exp 50's arm 1 and exp 51's prior](fig_parameters.png)
*Each parameter's posterior by arm, with exp 50's arm 1 (dashed) and exp 51's prior (grey); * marks the priors widened in exp 51.*

| Parameter | Exp 50 arm 1 | Arm 0 | Arm 1 | Arm 2 | Arm 3 |
|---|---|---|---|---|---|
| TB death rate, 1995 (per year) | 0.43 (0.31–0.50) | 0.62 (0.28–0.94) | 0.62 (0.30–0.92) | 0.66 (0.32–0.94) | 0.50 (0.19–0.85) |
| Notified coverage, 2024 | 0.49 (0.41–0.59) | 0.53 (0.42–0.65) | 0.54 (0.43–0.65) | 0.54 (0.43–0.67) | 0.53 (0.43–0.65) |
| Adherence α | 0.88 (0.80–0.94) | 0.85 (0.74–0.94) | 0.85 (0.73–0.94) | 0.84 (0.70–0.93) | 0.86 (0.76–0.94) |
| Relapse half-life (months) | 5.8 (2.9–7.4) | 8.1 (3.6–9.9) | 6.9 (2.7–9.9) | 7.3 (3.0–9.9) | 7.8 (3.2–9.9) |
| u_pre, unnotified share before 2015 | 0.57 (0.45–0.67) | 0.41 (0.18–0.64) | 0.45 (0.16–0.65) | 0.44 (0.19–0.66) | 0.45 (0.18–0.65) |
| ζ, extra return after private treatment | 0.45 (0.22–0.80) | 0.64 (0.26–0.97) | 0.55 (0.23–0.95) | 0.69 (0.28–0.97) | 0.50 (0.22–0.92) |
| f, private diagnoses that aren't TB | 0.85 (0.69–0.90) | 0.81 (0.52–0.90) | 0.80 (0.47–0.90) | 0.75 (0.34–0.89) | 0.79 (0.47–0.90) |
| Added parameter | | | r 1.01 (0.09–1.93) | q 0.81 (0.56–0.99) | ρ₉₄ 0.35 (0.04–0.49) |

**What moved, and why:**

- **The 1995 TB death rate was held down by exp 50's upper bound of 0.5.** Freed, it moves to about 0.6. A higher death rate in 1995 shortens TB episodes before treatment took hold. That lowers the burden before 2005 without steepening the fall after it: with the fall in the TB death rate by 2024, it is the parameter most correlated with incidence 2015 ÷ 2005 (rank correlation 0.41–0.57). In exp 50 the posterior could only get there through private treatment (f, u_pre).
- **Notified coverage rises** (0.53 against 0.49), which brings Prev_to_Notif down (rank correlation −0.34 to −0.47).
- **Private treatment is less effective but more common** in arm 0: ζ 0.64 against 0.45, with u_pre 0.41 against 0.57. ζ is the share of a notified course's cures that a private course misses (0: as effective; 1: cures nobody). u_pre is the unnotified private share of courses for people with TB before 2015.
- **The broadened previously treated target hardly binds.** The model's share is 17%. Taking that target's likelihood out of the posterior leaves 245–310 of 1,000 effective draws in arms 0, 1 and 3, and moves adherence by at most 0.03.
- **Relapse within 12 months is now what holds adherence up.** Taking it out of arm 0's posterior moves adherence from 0.85 to 0.74. Prev_to_Notif still binds hard: without it, under 20 effective draws remain in any arm ([summary.out](summary.out), section 6).
- **Parameters still crowding an end of their prior** (more than 15% of draws in the prior's bottom or top 5%, where a prior with no pull puts 5%):
  - f, the share of clinical diagnoses that aren't TB (it sets over-detection and the share of private courses for people with TB), at its upper end, 0.9, in every arm (14–26%);
  - π, the reinfection risk, at its lower end, 0.1, in arms 0 and 3 (18–19%).

  The relapse half-life reaches its new upper end of 10 months in arm 0 (11% in the top 5%).

## The burden before 2010 and the previously treated share

![Posterior trajectories by arm, 1980–2041, against WHO and the targets](fig_trajectories.png)
*Posterior trajectories by arm (100 draws each; 95% bands for arms 0 and 3) and exp 50 arm 1's median, against WHO's estimates and the targets' intervals. The bottom row shows treatment coverage (medians; colour = arm, line style = sector: solid overall, dashed public, dotted private) and the previously treated share of prevalent TB.*

Posterior medians per 100,000:

| | Exp 50 arm 1 | Arm 0 | Arm 1 | Arm 2 | Arm 3 | WHO: every form / pulmonary-scaled, HIV-negative |
|---|---|---|---|---|---|---|
| Prevalence 15+, 1995 | 674 | 532 | 564 | 527 | 532 | |
| Incidence, 2000 | 356 | 304 | 317 | 313 | 292 | 321 / 208 |
| TB mortality, 2000 | 106 | 112 | 112 | 113 | 90 | 98 / 60 |
| Unnotified courses for people with TB, 1994 | 0 | 0 | 0 | 0 | 72 | |

- **Incidence before 2010 matches WHO's estimate for every form,** not the pulmonary-scaled one the targets use. It did in exp 50 too.
- **TB mortality in 2000 is about twice WHO's pulmonary-scaled estimate** in arms 0–2 (112 against 60), and 1.5 times in arm 3 (90).
- **In arm 3, private treatment before 1995 brings the burden down from 1980:**
  - 15+ prevalence falls from 635 per 100,000 in 1980 to 532 in 1995;
  - private courses peak at 72 per 100,000 a year in 1994, then fade by 2005 as treatment linked to notifications grows.
- **Treatment coverage** (below): public coverage rises from 1995 to 0.44–0.46 in 2015 and 0.52–0.54 by 2024 in every arm. Private coverage of people with TB grows alongside it to 0.24–0.34 in 2015, then falls to 0.08–0.12 by 2019 and 0.03–0.07 by 2024, as the unnotified share of treatment falls from u_pre. So overall coverage peaks at about 0.6 around 2015 and settles at 0.55–0.58. In arm 3, private coverage reaches 0.29 by 1994, fades to 0.16 by 2005, then follows the other arms.

![Public, private and overall treatment coverage by arm](fig_coverage.png)
*Treatment coverage of people with symptomatic TB by arm, 1980–2041 (100 draws each; medians, with 95% bands for arms 0 and 3). Coverage is 1 − e^(−courses for people with TB per person with symptomatic TB per year), the model's scale for notified coverage: the chance that someone who stays symptomatic for a year starts a course in it. Private counts only courses for people with TB. Overall comes from the summed rates, so it is less than public + private. Values in [reruns.out](reruns.out).*

- **The previously treated share of prevalent TB** is 10–12% in 2020 in every arm, against the survey's 26.5%. Arm 3 reaches 11% by 1995, but it doesn't rise further. The cause is structural (exp 50): previously treated episodes return straight to symptomatic TB, skipping the asymptomatic phase where most prevalent time is spent.

## True treatment outcomes

![True outcomes of a notified course by arm](fig_outcomes.png)
*True outcomes of a notified course started in 2019–2023, by arm (100 draws each; posterior means), and the share cured by a notified course and by a private course for someone with TB.*

| | Exp 50 arm 1 | Arm 0 | Arm 1 | Arm 2 | Arm 3 |
|---|---|---|---|---|---|
| Notified course on the cure track (c) | 0.83 | 0.80 | 0.83 | 0.81 | 0.81 |
| Notified courses returning to TB (r_n) | 0.15 | 0.18 | 0.16 | 0.17 | 0.17 |
| Private course for someone with TB: share cured | 0.46 | 0.24 | 0.40 | 0.22 | 0.39 |
| Private cures per reported notification, 2019 | | 0.022 | 0.037 | 0.026 | 0.031 |

Medians of 100 draws per arm ([reruns.out](reruns.out)). A private course for someone with TB: a share d_u dies (the notified course's TB deaths, about 3.6%); of the rest, the notified course's returns and a share ζ of the remainder come back with TB; the others are cured, (1 − r_n − d_u)(1 − ζ). Exp 50 arm 1's value is recomputed the same way.

**Against what WHO records, for the adopted model (arm 3):**

![True outcomes of a notified course against WHO's recorded outcomes, arm 3](fig_recorded_arm3.png)
*Arm 3 (both seeds pooled): true outcomes of notified courses started in 2019–2023, grouped by the category WHO records them in, against WHO's reported shares by cohort year (hatched); and a notified course against a private course for someone with TB. 100 posterior draws; error bars are 95% intervals.*

- **Recorded success** is 92.8% against WHO's 92.3%, but only 77.1% (69.7–85.0%) are truly cured: 12.4% relapse after an apparent cure and 3.3% are hidden failures.
- **Recorded deaths and losses** match the shares the model is solved to (died 3.88%, the 1999–2023 mean, against 4.41% for 2019–2023; lost 2.76%). Recorded failure is 0.55%, against WHO's 0.54%.
- **A private course for someone with TB** cures 39% (7–64%), mostly because a share ζ comes back with TB (40%). Only τ = 25% (18–57%) of unnotified private courses are for people with TB; the model counts only those. Values in [recorded_arm3.csv](recorded_arm3.csv).

## What this means

- **The tension in exp 50 came partly from narrow priors.** With the 1995 TB death rate free, the burden before 2005 can be lower without a steeper fall afterwards. That leaves room for more notified coverage, which brings Prev_to_Notif into its interval.
- **The previously treated share is no longer the limit,** once its target allows for the survey's share. Relapse within 12 months is, so neither arm 1 nor arm 2 has anything to fix. Counting false positives would matter only against the narrow target.
- **Treatment before 1995 is the one addition the data support,** with ρ₉₄ in the upper half of its prior. It also gives a more plausible burden in the late 1990s.
- **Prev_to_inc is the remaining miss.** Incidence in 2020 is high relative to prevalence (193–205 per 100,000 against WHO's 148, pulmonary-scaled with HIV included), and no arm changes that. It has been at or below its interval's lower end since exp 49 (1.63 there).

**Decision (user, 2026-12-18): arm 3's model is adopted.** Its second seed agrees with the first on every parameter. Prev_to_inc just outside its interval (1.59 against 1.61) is accepted. It is probably due to how incidence is defined here: every first entry to asymptomatic TB counts, including short subclinical episodes that resolve, which WHO's estimates probably don't capture.

## Questions on the posterior (arm 3)

All values are arm 3's posterior medians, with both seeds pooled. "Without a target" means the posterior reweighted to remove that target's likelihood. Reweighting shows which way a target pulls, but it rests on few effective draws and can't reach values the posterior never sampled.

**Why does the posterior favour slower regression from asymptomatic to non-infectious TB?** The posterior regression rate is 0.93 per year, against a prior median of 1.37 (prior range 0.71–2.0), so the posterior sits in the bottom fifth of the prior. The recovery rate from non-infectious TB moves little (0.17 against 0.19). The Prev_to_inc target causes the pull:

- Faster regression shortens the time each TB episode spends prevalent (asymptomatic or symptomatic), which lowers prevalence ÷ incidence. The model's Prev_to_inc is already below the target's interval, so the posterior slows regression. The rank correlation between the regression rate and Prev_to_inc is −0.47, the strongest of any natural-history parameter.
- Without Prev_to_inc, the regression rate would be 1.75 rather than 0.93 (3 effective draws of 2,000: direction only).
- The Prev_to_inc miss may come from the incidence definition: incidence counts every first entry to asymptomatic TB, including short subclinical episodes that WHO's estimates probably miss. If so, the posterior is partly compensating for the definition, and the regression rate may be biased low.

**Why does the posterior favour faster direct progression from recent infection to asymptomatic TB?** The posterior rate is 0.29 per year (0.14–0.49). The prior is log-uniform on 0.01–0.6, with a median of 0.077, so 0.29 is high on a linear scale but lies at the prior's 82nd percentile, not at its edge.

- The progression targets require fast, front-loaded progression: two-thirds of 10-year progression happens in the first year. The indirect route, recent infection → non-infectious → asymptomatic, is slow (the non-infectious → asymptomatic rate is about 0.25 per year), so front-loading needs the direct route. The rank correlation between the direct rate and ProgressionRatio is 0.34.
- However, without the progression targets the direct rate barely moves (0.29 to 0.27, 79 effective draws). Few posterior draws have a direct rate below 0.14, so these runs can't show what lower rates would cost.

**Why does the TB death rate fall so far by 2024 when TB mortality already falls too fast after 2015?** The parameter for the fall in the TB death rate (deaths per person with symptomatic TB per year) has a posterior median of 71% (32–83%) between 1995 and 2024, against a prior median of 50%. The death rate reaches about 0.15 per year in 2024. Meanwhile, the model's TB mortality 2024 ÷ 2015 is 0.61 against the data's 0.73, so modelled mortality falls faster than WHO's estimates. Targets pull the fall in the death rate in both directions:

- **Mort_Ratio (mortality 2024 ÷ 2015) pulls the fall smaller:** a larger fall in the death rate makes mortality fall faster in 2015–2024 (rank correlation −0.68). Without Mort_Ratio, the fall in the death rate would be 80% rather than 71%, and Mort_Ratio would drop from 0.61 to 0.50.
- **Mort_to_inc (TB deaths ÷ incidence in 2024) pulls the fall larger:** the model's Mort_to_inc (0.124) is already above the data's 0.112, even though modelled incidence runs high, so the death rate must be low by 2024. Without Mort_to_inc, the fall in the death rate would be 65% rather than 71%, and Mort_to_inc would rise to 0.152, above the target's interval (0.088–0.144).
- **The incidence ratio 2024 ÷ 2015 also pulls the fall smaller:** a lower death rate lengthens TB episodes, which slows the fall in incidence (rank correlation +0.67 between the fall in the death rate and the incidence ratio). The model's incidence ratio is already 0.86 against the data's 0.81.
- **Incidence 2015 ÷ 2005 and the notification ratio 2024 ÷ 2015 pull the fall larger, more weakly:** a larger fall in the death rate raises both ratios towards the data (rank correlations +0.53 and +0.29; model 0.77 and 1.27 against the data's 0.79 and 1.42). Without the two 2005 ratio targets, the fall in the death rate would be 67% rather than 71%.
- **The linear decline links the two decades.** The death rate falls in a straight line from 1995 to 2024, so a death rate low enough for Mort_to_inc in 2024 is still falling steeply during 2015–2024, and mortality then falls too fast. A decline that comes earlier and then levels off could meet Mort_to_inc and Mort_Ratio together. Replacing Mort_to_inc with a mortality ÷ prevalence target (README Plan) would also change the pull.

## Not covered

- **One seed for arms 0–2,** so their convergence isn't checked, and the log evidence differences are within about two times run-to-run noise.
- **The widened priors weren't separated:** which of the six changes does the work was inferred from correlations and reweighting, not tested one at a time.
- **Treatment before 1995 through the national programme,** or before 1980.

## Files

- **Runs:**
  - `smc_arm<a>_seed1.obj` and `smc_arm3_seed2.obj`: SMC results, collected from Coiled;
  - `coiled/logs/prod1/` and `coiled/logs/seed2/`: the runs' logs;
  - `coiled/jobs.jsonl` and `coiled/watch_*.log`: the submissions and the watcher's logs.
- **Tables:**
  - [summary.out](summary.out), with `summary_*.csv`: runs, agreement between arm 3's seeds (`summary_agreement.csv`), targets, parameters, prior edges, previously treated shares, criteria, reweighting, correlations;
  - [reruns.out](reruns.out): true treatment outcomes, the burden by year, private courses and previously treated shares;
  - [recorded_arm3.csv](recorded_arm3.csv): arm 3's true outcomes against WHO's recorded ones.
- **Figures:** shown above. The raw data behind them are in `summary_figdata.obj`, `reruns_trajectories.csv` and `reruns_outcomes.csv`.
- **Code:** [analysis.py](analysis.py), with commands `tables`, `reruns`, `reruns_text`, `recorded` and `figures`.
