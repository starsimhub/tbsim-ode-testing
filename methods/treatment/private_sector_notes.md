# Unnotified private-sector treatment and over-detection by sector

**Status:** decided (user, 2026-12-14), not yet built. The parameters, equations and decisions are in [treatment_parameters_v14.docx](treatment_parameters_v14.docx) (decisions 13–16). This note gives the reasoning and how the evidence review maps onto the model. The evidence is in [claude_science/private_sector_review.md](claude_science/private_sector_review.md), with per-study values in [claude_science/private_sector_extraction.csv](claude_science/private_sector_extraction.csv). The data on over-detection by sector are in [claude_science/private_share_and_clinical_dx.md](claude_science/private_share_and_clinical_dx.md).

**Decided (user):**

- **Unnotified private treatment is a fudge factor** (2026-12-11; decision 13): far less explicit than notified treatment, with no course, phases or exits on treatment.
- **Coverage means notified coverage only,** and there is no private treatment before 1995 (2026-12-11).
- **Over-detection by sector, through one f** (2026-12-14; decision 14), with the private share of notifications from the second review's smoothed series and the clinically diagnosed shares fixed at 0.30 (public) and 0.65 (private).
- **No recording probability for previous treatment for now** (2026-12-14; decision 15); a possible fix if the previously treated share can't be fitted.
- **Notifications over time: one ratio target, Notif_Ratio, 2024 ÷ 2015** (2026-12-14; decision 16).
- **The conflict between the two direct measures of the private contribution** is a flag, met by broad priors (2026-12-11).

Symbols: θ(t) is the rate at which people with symptomatic TB start notified treatment, from the calibrated notified coverage; od is over-detection, reported notifications ÷ true notified starts − 1.

## Why add it

- **The previously treated share of notifications.** The model gives 10–12.5% where the treatment targets fit, against WHO's 15.5% for 2019 (exp 41; [previously_treated_share_note.md](previously_treated_share_note.md)). People treated privately, unnotified, who later return to TB and are notified are recorded as previously treated. The review's hand calculation puts the net rise between about 1 and 7 percentage points; only the model can say where.
- **Notifications over time.** The data's notifications rise to 2024, much of it private notification of courses that were already happening, and over-detection rising with the private share. Without either, the model must read every extra notified course as extra treatment, which makes burden fall faster, the direction of the existing tension (exp 24). So notifications over time are a target (decision 16): one ratio, Notif_Ratio, pulmonary notifications 2024 ÷ 2015 (1.42, log-Normal σ = 0.10), counted as Prev_to_Notif's are. It constrains the trend in notified coverage, which nothing else does, and, with Inc_Ratio and Mort_Ratio, which respond to all treatment, the shift from unnotified to notified treatment. A yearly series would fit reporting noise and outweigh the burden targets, which have no yearly values.
- **Private-sector engagement:** without it, notifying courses that were already happening looks like new treatment, overstating its impact.

## Structure

One branching transition, from symptomatic TB only, in `TBTreat` (both solvers):

- **Starts:** at rate P(t) (1 + od(t)) θ(t), with P = u/(1 − u) the review's unnotified true-TB courses per notification. Notified and unnotified starts leave the same pool, so there are exactly P unnotified courses per notification. They aren't notified. Tied to θ, they are 0 before 1995.
- **Outcome, at once:** no time on treatment, TB death, loss to follow-up or failure. A share 1 − r_u is cured, to `treated`; a share r_u goes to `relapsing` and returns to symptomatic TB at the relapse rate. Both states are previously treated, so a later notified start counts as previously treated, as India's definition (any month of past treatment, any sector) counts it.
- **Total treatment** is (1 + P(1 + od)) θ; θ is calibrated to notifications as now.

| Parameter | Prior in v14 | From the review |
|---|---|---|
| u_pre, unnotified courses ÷ (unnotified courses + notifications), 1995–2015, the review's u | Beta(18.5, 15): median 0.55, 95% interval 0.39–0.72 | Drug sales, roughly constant over 2004–2015 |
| u_2019 ÷ u_pre, linear over 2015–2019 | U(0.25, 0.7) | Central 0.49 |
| u_2024 ÷ u_2019, linear over 2019–2024, constant after | U(0, 1) | Central 0.41; no data after 2019 |
| ζ: r_u = r_n(t) + ζ (1 − r_n(t)) | Beta(2.5, 15), fitted so r_u is 0.27 (0.145–0.45) over exp 41's draws | r_u 0.27 (0.13–0.45) |

r_n(t) is the share of notified courses starting in year t that return to TB (fail-track completers, and losses not cured; equation in v14), about 0.15 (0.10–0.22) in exp 41's draws meeting the treatment targets. Writing r_u relative to it keeps unnotified treatment from doing better than notified, as the review recommends; drawn directly from the review's range, r_u would fall below r_n in some draws. ζ's prior is matched to the review's r_u instead (user, 2026-12-14).

**First, a quick test** (the review's suggestion): central priors, recalibrate coverage only, and see how far the previously treated share moves. Report the share both raw and × q over the review's range of recording probabilities (decision 15).

**Accepted simplifications:**

- **No time on a private course:** people treated privately stop transmitting and dying of TB at once; those who return spend the relapse delay out of symptomatic TB. The review's r excludes deaths on treatment, so this slightly overstates private benefit.
- **No course length:** it enters only through the prior on u (drug sales ÷ course length). The model can't give the share of people on treatment who are in private care, so it can't be compared with the 2019–21 prevalence survey's 28.4%.
- **Sector of the last course isn't tracked:** no separate recording probability for private returns, and no target on the 44% of 2010 retreatment registrations last treated outside the programme (Sachdeva 2011). The review lists both as optional.

## Over-detection by sector

Private notifications are much more often clinically diagnosed, and clinical diagnoses are less often true TB. As the private share of notifications rose, from 0 before notification became mandatory in 2012 to 0.28 in 2019 and 0.33 in 2024, over-detection overall rose too, so part of the rise in notifications is false positives, not treatment.

**Structure:** a single notified treatment rate, with over-detection a function of time through the private share of notifications s(t) (data):

1/(1 + od(t)) = (1 − s(t))/(1 + od_pub) + s(t)/(1 + od_priv),

i.e. true notified starts = public notifications ÷ (1 + od_pub) + private notifications ÷ (1 + od_priv). No new states: it changes how notifications are read from starts, and the factor 1 + od(t) in the unnotified start rate.

**Each sector's od** follows the derivation behind the current prior (CONVENTIONS.md 11): od_k = x_k f / (1 − x_k f), with x_k the clinically diagnosed share of the sector's pulmonary notifications (data, below) and f the share of clinical diagnoses that aren't TB. One calibrated f replaces `over_detection`'s prior, and the sectors differ through x_k, which is measured. One f for both sectors (user, 2026-12-14): notifications alone could hardly separate two over-detection parameters, which would differ only through the change over time in s(t). A second parameter, f_priv ≥ f, for less specific private clinical diagnosis is kept in reserve if one f can't fit notifications.

**Prior on f** (U(0, 0.9)): the review's split of van Lieshout Titan 2026 (true TB in about 37% of clinical diagnoses) puts f near 0.6. With x fixed as below, f = 0.6 gives od_pub = 0.22 and od_priv = 0.64, and od(t) = 0.22 in 2010, 0.25 in 2015, 0.32 in 2019 and 0.33 in 2024, so over-detection alone raises notifications by about 8% over 2010–2019. Exp 37's posterior on `over_detection` (median 0.34–0.36, 95% interval to 0.49, against a prior bound of 0.5) corresponds to f ≈ 0.65. The upper bound lets od(2019) exceed 0.5: f = 0.8 gives 0.47, 0.9 gives 0.56 and 1 (no clinical diagnosis is TB) 0.66. The derivation treats every confirmed diagnosis as true TB, against the review's 90%.

**Data** (from a second evidence review, [private_share_and_clinical_dx.md](claude_science/private_share_and_clinical_dx.md); its national WHO values match `../data`'s notifications file):

- **s(t):** the share of all notifications (every form) made by private facilities. No national source splits private notifications by site or case type. Private notification began with the government order of May 2012; WHO's earlier private counts are patients referred into the public programme. The series uses the India TB Reports' counts by diagnosing facility, with WHO's filling the gaps, smoothed by a logistic curve: s(t) = K [L(t) − L(t_s)] / [1 − L(t_s)] from t_s = 2012.35, 0 before, with L(t) = 1/(1 + exp(−r(t − t_0))), K = 0.330, r = 0.595 per year, t_0 = 2016.3. It gives 0.107 in 2015, 0.283 in 2019 and 0.327 in 2024, constant after. It probably reads a few points low for pulmonary new and relapse cases: WHO's counts give s 0–4 points higher from 2017, and s for new and relapse cases is 2–3.5 points above s for all forms. Over-detection moves little with it.
- **x_pub = 0.30, x_priv = 0.65,** fixed and constant (user, 2026-12-14). Sector data exist for all forms only (2018, 2020, 2022, 2023), and overstate x, since extrapulmonary TB is mostly clinically diagnosed. So the review took the gap between sectors from them as an odds ratio (3.5–6.8) and the level from WHO's national share of pulmonary new and relapse notifications. Yearly values move mainly with changes in reporting, hence constant. The review's ranges are 0.22–0.38 and 0.50–0.80, and it suggested calibrating both. They are fixed instead because over-detection depends only on x_k f, so f absorbs x's level: given od(2019), od(t) over 2010–2024 changes by under 0.01 across those ranges. At these values the model's national clinically diagnosed share is 0.30 before 2012, 0.40 in 2019 and 0.41 in 2024, against WHO's 0.39 average over 2018–2024.

## Recording of previous treatment

WHO's 15.5% counts notified people recorded as previously treated; the model counts everyone with a past course. Recording misses many: 11% of smear-positive patients registered as new reported at least a month of earlier treatment at a home interview (Shewade 2019), and only 3–5% of private notifications are recorded as previously treated. So the true previously treated share is probably above 15.5%.

Left out for now (decision 15): the model's share is compared with the 15.5% directly. This biases returns to TB (relapse, r_u) low and makes the target easier to meet. **A possible fix if the share can't be fitted:** multiply the model's previously treated notifications by a recording probability q. The evidence on q is thin (the review's 0.75, 0.6–0.9, after a public course has a placeholder centre chosen by the reviewer; 0.5, 0.3–0.8, after a private course); the model can take only one q for both sectors; q and r_u are hardly separable in the target; and at q = 0.75 the shortfall widens from 3–6 to 4.5–9.5 points. If it is needed, a single q weighting the review's two values by the share of previously treated notifications following a private course (44% in 2010 registers; 57–68% implied by the review's priors) is about 0.6 (0.4–0.85), so q ~ U(0.4, 0.9) (decision 15).

## Where the review and the model differ

- **P is per notification, not per true notified start.** The review divides unnotified true-TB courses by all notifications, which include false positives. θ applies to true starts, so the start rate carries the factor 1 + od(t).
- **Notifications of all forms and ages against pulmonary disease** (minor). P's denominator is all notifications; the model represents pulmonary TB and its targets use pulmonary notifications (exps 36–37). P is a ratio, so this is consistent if unnotified courses are spread across forms as notified ones are, which is untested.
- **r within 2 years against returns eventually** (minor). In the model every `relapsing` person returns, nearly all within 2 years at the calibrated half-lives, unless they die first.
- **The relapse target looks lower than the review's evidence, but isn't** (no action). The review compares the model's 7.1% (2.7–13.5%) relapse by 12 months with 10.9–13% recurrence in cohorts. The model's 7.1% is per true cure, and hidden failures (η, about 3% of starts) are separate. The cohort figures are per recorded success, which includes hidden failures, so the two are of similar size.
- **Notified private outcomes, "not evaluated"** (minor). The review counts a quarter of not-evaluated patients as returning, and 19% of notified private patients were not evaluated in 2018. The model leaves "not evaluated" out of WHO's denominator (CONVENTIONS.md 9). The review finds notified private returns (0.15) close to public ones, so there is no separate prior for notified private care.
- **The two direct measures conflict** (a flag): 2010 registers agree with the priors; the 2019–21 prevalence survey implies about half the private contribution. Unresolved; the priors on u and ζ are broad. The 2019 data point is itself unstable (relapse and other retreatment were reclassified over 2016–2019).

**Numbers in the review that are its own calculations, not values in the CSV** (the CSV holds their inputs): the prior-implied comparisons with the 2010 registers and the 2019–21 survey, the competing-risks table, and the split of van Lieshout Titan 2026's estimates into true-TB shares of clinical and confirmed diagnoses.
