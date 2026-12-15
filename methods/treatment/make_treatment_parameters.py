""" Builds the current version of the treatment parameters document (parameters, targets, decisions) for the recalibration; earlier versions, with the user's comments, are in versions/ """
import sys
from docx import Document
from docx.enum.section import WD_ORIENT
from docx.enum.table import WD_TABLE_ALIGNMENT
from docx.oxml import OxmlElement
from docx.oxml.ns import qn
from docx.shared import Inches, Pt, RGBColor

out = sys.argv[1]
fig_qf = sys.argv[2]
fig_diagram = sys.argv[3]
version = 'v14'
prev = 'v13'
na = '—'
body = 9.5 # Usable page width, inches

def todo(text=''):
    """ An input cell still to review (yellow), keeping the user's comment if any """
    return ('todo', text)

trial_arms = 'Control arms of phase 3 trials, which report failures and relapses separately: REMoxTB (Gillespie et al. 2014), RIFAQUIN (Jindani et al. 2014), Study 31/A5349 (Dorman et al. 2021).'
posterior = 'exp 32: median (95% interval), IMIS seed 1 / seed 2'
psr = 'claude_science/private_sector_review.md'
psd = 'claude_science/private_share_and_clinical_dx.md'

# Parameters table: every row ends with the "Your input" cell (text: accepted, green; todo(): to review, yellow)
pcols = ['Symbol', 'Name', 'Description', 'Period', 'Type', 'Value or prior', 'Suggested sources', 'Notes', 'Your input']
pw = [0.6, 0.95, 1.45, 0.8, 0.75, 1.15, 1.4, 1.75, 1.0]

params = []
params.append(('A. Calibrated', 'a prior, sampled in each draw. All to be recalibrated; values from exp 32 are its posterior.', [
    ['σ', 'Relapse share of non-durable outcomes', 'Among people who complete the fail track, the share who relapse; the rest fail.',
     'All years', 'Calibrated', 'U(0.5, 0.9)',
     [trial_arms, 'Fox, Ellard & Mitchison 1999 (IJTLD): BMRC trials.', 'Johnston et al. 2017 (Clin Infect Dis): daily-regimen trial arms, relapse 2.4%, failure 0.2–1.4%, so σ ≈ 0.6–0.9 in trials.'],
     ['Pinned, with α, by the targets for recorded failure, hidden failure (η) and relapse: σ = relapses ÷ (relapses + all failures) among completers.',
      'Rough check (completers\' survival on treatment 0.96 on the cure track, 0.88 on the fail track): over η\'s range (0–10%) and the relapse target\'s 95% interval, the implied σ runs from 0.2 (η = 10%, relapse 2.7%) to 0.97 (η = 0, relapse 13.5%); 0.6–0.75 at η = 2–4% and the target\'s median. With α ≤ 0.95, σ ≥ 0.5 means relapse by 12 months of at least about 4.5% and failures no more than relapses, which caps η (about 6.5% at the target\'s median). Trials, which find hidden failures by culture, show far more relapse than failure, so the low-relapse corner this excludes is unlikely (decision 3).',
      'Constant, so a course\'s outcome is fixed by its start.'],
     'Agreed on v6; kept on v10 (decision 3).'],
    ['α', 'Adherence factor', 'Scales the trial efficacy e for people who complete the daily regimen: the cure-track share is α × e. A regimen that is easier to adhere to raises α, which lowers both failures and relapses.',
     '1995 on (one value)', 'Calibrated', 'U(0.6, 0.95)',
     'Imperial et al. 2018 (Nat Med): outcomes by doses missed, in pooled phase 3 trials.',
     ['Pinned, with σ, by the targets for recorded failure, hidden failure (η) and relapse: 1 − c is relapses plus all failures among completers.',
      'Set mainly by the relapse target (exp 40: rank correlation −0.94 between α and relapse by 12 months across the prior), which needs α near 0.9.',
      'Rough check as for σ: α ≈ 0.92–0.94 at η = 2–4% and the relapse target\'s median (6.8% by 12 months); above 0.95 when η or relapse is low (0.97 at η = 4% and relapse 2.7%; 1.01 at η = 0). The upper bound of 0.95 needs η of at least about 1% at the target\'s median, and 5.5% at its low end (decision 3).',
      'So poorer adherence outside trials shows up mainly as loss to follow-up (ℓ, from data), not as α.',
      'A lower α eases the deaths rule (μ_0).'],
     'Your prior on v6; kept on v10 (decision 3).'],
    ['κ', 'Failures recorded as completed', 'Share of fail-track completers who fail that WHO\'s data record as "treatment completed" (a success), because no test showed failure. They return to symptomatic TB.',
     '1995 on (one value)', 'Calibrated', 'U(0, 1)', na,
     ['Every value is possible, so no draw is rejected for κ (decision 2).',
      'Pinned, given α and σ, by the recorded-failure target: recorded failure = (1 − κ) F, so κ ≈ 1 − 0.0054 ÷ F. Exp 40\'s prior draws have F of at least 0.67% of starts, so every draw can reach the target. Where the relapse target fits, the κ that meets it is 0.87 (5–95%: 0.60–0.94), and implies η of 3.8% (0.9–9.3%), in line with the evidence (exp 41, change 1).',
      'The evidence on hidden failure enters through η, an output with a weak target (targets, section B). It is what separates α from recorded failure: with both targets, F ≈ recorded failure + η × success.',
      'A uniform prior on κ gives more weight to small F (high α and σ). The relapse and η targets should outweigh it; check that α\'s posterior doesn\'t move when the η target is widened.',
      'Rough check: at η = 4%, programmes record about 15% of true failures (κ ≈ 0.87).',
      'Also affects dynamics: failures recorded as completed aren\'t known to need retreatment, so they return to symptomatic TB and are treated again at the coverage rate; recorded failures restart at once.'],
     'Your choice on v12: a prior on κ, with η as a weak target (decision 2).'],
    ['ψ', 'Slope of cure after loss to follow-up', 'Sets q(f), the chance that someone on the cure track who is lost after completing a fraction f of the course is cured, relative to completing it: q(f) = [1 − expit(logit r − ψ ln f)] ÷ (1 − r), with r = 0.05.',
     'All years', 'Calibrated', 'Normal(2.5, 0.3), truncated at 0. r = 0.05 fixed (relapse after a full course).',
     ['ltfu_partial_treatment_cure_note.md: Wallis et al. 2013, 2016 (meta-regression of relapse on log duration in trial arms; slope 2.5, SE 0.23); checked against 3- and 4-month trial arms (Singapore, Madras 1986, Johnson 2009, PredictTB).',
      'Ryckman et al. 2024 (Lancet Glob Health, doi:10.1016/S2214-109X(24)00284-5): the piecewise-linear curve this revises (0.70 at one third, 0.88 at two thirds).'],
     ['Applied by phase: q_k is q\'s average over phase k (equations), not q at the midpoint, since the curve is steep in months 0–2. At ψ = 2.5: q_k = 0.22 / 0.79 / 0.97 for losses in months 0–2 / 2–4 / 4–6 (range over the prior\'s 95% interval: 0.12–0.38 / 0.70–0.87 / 0.96–0.98). Figure at the end.',
      'Averaging over the phase is exact if losses within a phase are spread evenly. With the loss hazard h ≤ 0.5 per year they nearly are (phase 1: 0.219 against 0.223), so finer phases aren\'t needed for q.',
      'The data inform ψ little, so it mainly carries the curve\'s uncertainty into the posterior.',
      'Those cured go on as cure-track completers (to treated), but WHO\'s data record them as lost, not as successes. Those not cured, and everyone lost from the fail track, return to symptomatic TB and are treated again at the coverage rate.'],
     'Your proposal on v9 (Ryckman et al. 2024\'s approach with the revised curve); averaging over each phase accepted on v10 (decision 5).'],
    ['dur_relapse_tx', 'Time from cure to relapse', 'Exponential delay in relapsing, for fail-track completers who relapse (σ). Rate ln 2 ÷ half-life; mean dur_relapse_tx = half-life ÷ ln 2.',
     'All years', 'Calibrated', 'Half-life U(2.5, 7.5) months (mean 3.6–10.8 months)',
     ['relapse_hidden_failure_summary.md, section 3: relapse after 12 months in cohorts followed 18–24 months (Thomas 2005, Nunn 2010, Velayutham 2020, TB Aftermath, Johnson and Thiel 2012, Jawahar 2013) and Marx 2014; section 4: timing of first-year relapse (Velayutham 2018, 2020; Jawahar 2013; Nunn 2010; RePORT India).'],
     ['Eventual relapse ÷ relapse by 12 months is 1 ÷ (1 − 2^(−12 ÷ half-life)): 1.04 at 2.5 months, 1.49 at 7.5, spanning the evidence\'s 1.1–1.5 (decision 4).',
      'Share of first-year relapses in months 0–6: 84% at 2.5 months, 64% at 7.5, against 75–85% in most sources and 51% in RePORT India. The prior trades some front-loading for the tail; the timing within the year matters little to the targets.',
      'Calibrated so the relapse target and the previously treated share of notifications can fit together: for a given relapse by 12 months, a longer half-life means more relapse overall, so more treated people return (exp 41).',
      'People waiting to relapse can\'t be reinfected (CONVENTIONS.md 9).'],
     'Your choices on v13: calibrate relapse timing with one exponential, not two phases (decision 4), with these bounds.'],
    ['ω', 'Risk of new disease after cure', 'Where the reinfection risk ratio of people cured (treated state) falls between the natural history\'s reinfection risk ratio rr (every other state, π in exp 37) and 1: rr_reinfection_treat = rr + ω (1 − rr).',
     '1995 on (nobody is cured before)', 'Calibrated', 'U(0, 1)',
     ['Verver et al. 2005 (Cape Town): reinfection after treatment at several times the rate of first infection (not checked here).'],
     ['ω = 0 gives the protection of every other previously infected state (rr ≈ 0.3), ω = 1 a susceptible\'s risk. Higher risks after cure, as Verver suggests, are left out (decision 12).',
      'Raises the previously treated share of notifications without raising relapse: in exp 41\'s quick test, about +0.6 points at rr_reinfection_treat = 1 against π. Prevalence rises about 2%, which the calibration absorbs.'],
     'Your proposal on v13 (decision 12).'],
    ['μ_0', 'Early-death hazard', 'TB death hazard in the first phase (2 months) on both tracks, per year: deaths the regimen can\'t prevent. The cure track has no TB death after month 2; on the fail track, μ_f adds to μ_0 in phase 1 and continues after it.',
     'All years', 'Calibrated', 'μ_0 = u × sym_dead_2024, u ~ U(0, 1)',
     ['Waitt & Squire 2011 (IJTLD): deaths during and after treatment.', 'Indian cohort studies of when deaths on treatment happen.'],
     ['Rule (decision 10): starting treatment never raises a person\'s risk of TB death. In every phase, the TB death hazard among people on treatment, averaged over the two tracks, is at most sym_dead(t): μ_0 + (1 − c) μ_f(t) ≤ sym_dead(t) in phase 1, and π_k μ_f(t) ≤ sym_dead(t) in phases 2–3, with π_k the fail track\'s share of those still on treatment at the start of phase k (equations). The fail track alone may die faster than untreated TB.',
      'A fixed hazard, not a multiple of each year\'s sym_dead. sym_dead falls to its 2024 value and stays there, so the prior keeps μ_0 ≤ sym_dead in every year.',
      'Draws are rejected (zero likelihood) where, in any year, μ_f < 0 (μ_0 too high for WHO\'s died share) or the rule is broken.',
      'Expect the rule to bind from 2024 on: at exp 32\'s posterior, 66% of draws break it at α = 1, 32% at α = 0.9 (deaths_on_treatment_note.md).',
      'Exp 40\'s prior draws: the rule holds at every knot in 88.7% (89.3% where the relapse target fits); the draws breaking it are mostly at high u (median 0.92). The earlier per-track rule (μ_0 + μ_f ≤ sym_dead) held in 7.4% (decision 10).'],
     'Your choices on v5: a fixed hazard, cure-track TB deaths in months 0–2 only. On v12: the rule judged for the person starting treatment (decision 10).'],
    ['cov(t)', 'Annual notified treatment coverage', 'Share of people with symptomatic TB starting notified treatment within a year (rate −ln(1 − cov)). Unnotified private treatment is separate, at P(t) unnotified courses per notification (private_sector_notes.md; user, 2026-12-11).',
     '2010', 'Calibrated', f'Prior on the fraction of the 2024 value U(0, 1). {posterior}: 0.87 (0.54–0.99) / 0.80 (0.46–0.98); coverage ≈ 0.50 / 0.49.', na,
     'Linear between knots, constant after 2024. Other shapes over time: a later experiment.', 'Accepted in v1 (to recalibrate). Notified coverage only: your choice, 2026-12-11 (decision 13).'],
    ['cov(t)', 'Annual notified treatment coverage', 'As above.', '2024', 'Calibrated', f'U(0.30, 0.95): exp 37\'s prior (user, 2026-12-02), widened from exp 32\'s U(0.50, 0.95), at whose bound exp 36\'s posterior sat. {posterior}: 0.57 (0.51–0.65) / 0.61 (0.53–0.71).', na, 'As above.', 'Accepted in v1 (to recalibrate). Prior widened in exp 37.'],
    ['f', 'Share of clinical diagnoses without TB', 'Share of clinically diagnosed pulmonary notifications that aren\'t TB, the same in both sectors. Sets each sector\'s over-detection, od_k = x_k f ÷ (1 − x_k f), and with the private share of notifications s(t), the over-detection of all notifications, od(t) (derived; decision 14).',
     '1995 on', 'Calibrated', 'U(0, 0.9). Replaces over_detection\'s prior, U(0, 0.5), which corresponds to f up to 0.73 at x = 0.456 (exp 36). Exp 32\'s posterior on over_detection: 0.12 (0.05–0.18) / 0.14 (0.06–0.19); exp 37\'s: 0.36 (0.13–0.49) / 0.34 (0.12–0.49).',
     [f'{psr}, "True-TB proportion of private diagnoses": van Lieshout Titan et al. 2026 (Nat Med), split by the review into about 37% of clinical and 90% of confirmed diagnoses being TB (the review\'s calculation from the paper\'s global totals), so f ≈ 0.6; Shewade et al. 2021: 62% of Indian diagnoses TB (as cited there).'],
     ['Private notifications are far more often clinically diagnosed (x_priv = 0.65 against x_pub = 0.30, pulmonary), so over-detection is higher there, and od(t) rises with the private share of notifications. At f = 0.6: od_pub = 0.22, od_priv = 0.64; od(t) = 0.22 in 2010, 0.25 in 2015, 0.32 in 2019 and 0.33 in 2024, so over-detection alone raises notifications about 8% over 2010–2019 (private_sector_notes.md).',
      'So part of the rise in notifications is false positives, not more treatment.',
      'Treats every confirmed diagnosis as TB (the review: about 90%).',
      'Exp 37\'s posterior on over_detection reached its upper bound (0.5), so the prior on f should allow od(2019) above 0.5. With x fixed at 0.30 and 0.65: f = 0.8 gives od(2019) = 0.47, f = 0.9 gives 0.56, f = 1 (no clinical diagnosis is TB) 0.66. Exp 37\'s posterior median, 0.35, is f ≈ 0.65.'],
     'Your choices (2026-12-14): over-detection by sector, through one f (decision 14); prior U(0, 0.9) approved.'],
    ['u_pre', 'Unnotified share of courses, 1995–2015', 'Unnotified private courses for people with TB ÷ (those courses + notifications), as the review defines it, so that P = u ÷ (1 − u) is unnotified courses per notification. Not quite the unnotified share of courses for people with TB, since notifications include false positives (od). u_pre is u at the review\'s central true-TB share, 0.45; each draw scales P by τ(f) ÷ 0.45 (decision 14).',
     '1995–2015', 'Calibrated', 'Beta(29.7, 23.1): median 0.56, 95% interval 0.43–0.69 (the review\'s drug-sales calculation with the true-TB share held at 0.45; exp 48)',
     [f'{psr}, Tables A–B: private drug sales (Wells et al. 2011; Arinaminpathy et al. 2016, 2019; Mandal et al. 2023), converted to courses with an assumed course length (2–6 months). Per-study values: claude_science/private_sector_extraction.csv. The prior: experiments/48_true_tb_share_from_f/u_prior.py.'],
     ['Drug sales were roughly constant over 2004–2015; held back to 1995. Course length sets the level and applies every year, so the level is uncertain and the trend much less so. The review also drew the true-TB share, τ ~ U(0.3, 0.6), into u; τ comes from f instead (decision 14), so u\'s prior leaves it out (v14 first had Beta(18.5, 15), with it).',
      'The 2019–21 prevalence survey suggests less unnotified private treatment than drug sales do (21.8% of recurrent TB after private care, against 68% implied by these priors): accepted as a flag, with broad priors (your choice, 2026-12-11; private_sector_notes.md). Not a target.',
      'Course length enters only here: unnotified courses have no duration in the model (decision 13).'],
     'Your choices: approved (2026-12-14); without the true-TB share, which comes from f (2026-12-15; exp 48).'],
    ['u_2019 ÷ u_pre', 'Fall in the unnotified share, 2015–2019', 'u is linear from u_pre in 2015 to u_2019.', '2015–2019', 'Calibrated', 'U(0.25, 0.7) (the review: central 0.49)',
     f'{psr}: private drug sales fell 44% over 2016–2019 while private notification rose (Arinaminpathy et al. 2019; Mandal et al. 2023).',
     ['Depends most on the share of notified private patients buying their own drugs (assumed: 30–90% in 2019).', 'The review\'s yearly estimates for 2010–2019 lie within 0.04 of this shape.'], 'Your choice (2026-12-14): approved.'],
    ['u_2024 ÷ u_2019', 'Fall in the unnotified share, 2019–2024', 'u is linear from u_2019 to u_2024, constant after.', '2019–2024', 'Calibrated', 'U(0, 1) (the review: central 0.41)',
     f'{psr}: no drug-sales data after 2019; an extrapolation.', 'Thin evidence.', 'Your choice (2026-12-14): approved.'],
    ['ζ', 'Excess return to TB after unnotified treatment', 'r_u, the share of unnotified courses after which the person returns to symptomatic TB, is r_n(t) + ζ (1 − r_n(t)), with r_n(t) the share of notified courses starting in the same year that return to TB (equations). So unnotified treatment is never better than notified.',
     '1995 on', 'Calibrated', 'Beta(2.5, 15): median 0.13 (95% interval 0.03–0.34). Fitted so that, over exp 41\'s 56 draws meeting the treatment targets (r_n 0.15, 95% interval 0.09–0.23), r_u has the review\'s median and upper end: 0.27 (0.145–0.45), against the review\'s 0.27 (0.13–0.45).',
     [f'{psr}, "Construction of r": built from failure, loss to follow-up (20–32% in unsupported private care) and relapse; Floyd et al. 2006, Kunoor et al. 2019 (abstract only), Udwadia et al. 2010, Das et al. 2015, Kwan et al. 2018. No Indian cohort follows unnotified courses.'],
     ['How the prior was obtained (your choice, 2026-12-14): (1) The review gives r_u directly, 0.27 (0.13–0.45) within 2 years for unsupported private care, built from failure, loss to follow-up not cured and relapse after success. '
      '(2) Its range overlaps the model\'s r_n, 0.15 (0.09–0.23) over 2015–2019 at exp 41\'s 56 draws meeting the treatment targets (private_sector_check.csv), so r_u drawn directly would make private treatment better than notified in some draws. The review itself recommends parameterising unnotified outcomes relative to notified ones, as a non-negative excess. '
      '(3) So ζ, the excess, is calibrated instead, and its prior is fitted (by simulation over those 56 draws\' r_n) so that the implied r_u has the review\'s median (0.27) and upper 97.5% point (0.45).',
      'Result: r_u 0.27 (0.145–0.45), against the review\'s 0.27 (0.13–0.45). Only the lower end differs: r_u can\'t fall below r_n, by design. The uniform U(0, 0.35) first suggested gave r_u 0.305 (0.13–0.46), centred too high.',
      'r_n is higher in the 1990s, with more loss to follow-up, and r_u rises with it; the review\'s evidence is mostly from the 2000s–2010s.',
      'The review counts returns within 2 years; in the model everyone in relapsing returns eventually, nearly all within 2 years.',
      'The review\'s r leaves out deaths on treatment, which unnotified treatment doesn\'t have in the model (decision 13).'],
     'Your choice (2026-12-14): approved.'],
]))

params.append(('B. Solved in each draw', 'no prior: solved from the draw\'s other parameters so that the model gives WHO\'s died and lost shares exactly (targets, section A).', [
    ['h(t)', 'Loss-to-follow-up hazard', 'Rate of loss to follow-up, both tracks and every phase.',
     '1995–1999 / 2003 / 2014 / 2023 on', 'Solved from ℓ(t)', 'About 0.44 / 0.15 / 0.12 / 0.04 per year (exp 35\'s, adjusted to the unscaled 1999 and 2003 lost shares)', na,
     'Solved so that each course gives the lost share exactly; values change little between draws. Knots as for ℓ(t).', 'Accepted in v1.'],
    ['μ_f(t)', 'Excess death hazard on the fail track', 'TB death rate on the fail track in every phase, added to the early deaths (μ_0) in phase 1; replaces sym_dead on treatment.',
     '1995 on', 'Solved from d(t)', 'Exp 35: median 0.20 per year (1995), 0.21 (2023), without early deaths on the fail track', na,
     ['Solved so that each course gives the died share exactly. Moves with α and μ_0 in each draw.',
      'Must satisfy μ_f ≥ 0 in every year (0.9% of exp 40\'s prior draws don\'t: μ_0 alone gives more than WHO\'s died share), and the deaths rule (see μ_0; decision 10). The fail track\'s hazard may exceed sym_dead.',
      'Exp 40: median 0.156 per year in 2023 (5–95% 0.045–0.403), against sym_dead of about 0.15–0.17 by 2024; where the relapse target fits, above sym_dead in 64–79% of draws (median 1.2–1.7 × sym_dead).',
      'Solved at the knots of ℓ(t) and 2024 (sym_dead\'s last knot), linear between. The rule is checked at these years.',
      'The fail track is small (1 − c, about 5–15% of starts), so most deaths on treatment must be early deaths: μ_f is large unless μ_0 is near its upper bound.',
      'Solved by tbode4.solve_v12() (exp 40), which takes μ_f the same in every phase, with the phase-1 early-death term on the fail track.'],
     'Accepted in v1; early deaths on the fail track added from your comment on v4.'],
]))

params.append(('C. Fixed', 'CONVENTIONS.md 9.', [
    ['cov(t)', 'Annual treatment coverage', 'As above.', 'End of 1994', 'Fixed', '0 (tb_LAI_TPT)', na,
     'To revisit later: treatment existed before 1995 (the National TB Programme from 1962), with low coverage and effectiveness. Unnotified private treatment, tied to this rate, is also 0 before 1995.', 'Accepted in v1 (flagged to revisit). Unnotified private treatment 0 before 1995: your choice, 2026-12-11 (decision 13).'],
    ['e', 'Trial efficacy: durable cure', 'Chance that someone who completes the daily regimen, taking every dose, is durably cured: neither fails nor relapses during a trial\'s follow-up.',
     'All years', 'Fixed for now', '0.95 (your input)', [trial_arms],
     ['To be replaced by a narrow distribution from trials\' per-protocol unfavourable outcomes (failure and relapse together).',
      'Trials miss relapses after their follow-up (typically 12–24 months from the start), so e is slightly optimistic; calibrating α absorbs this.'],
     'Accepted in v1 (your value, 0.95), as durable cure after v3.'],
    ['T', 'Course length', 'Fixed course.', 'All years', 'Fixed', '6 months (regimen definition)', na, na, 'Accepted in v1.'],
    ['w', 'Phase width', 'Course split into phases of fixed width (M = T/w), for hazards and partial benefit by phase.', 'All years', 'Fixed', '2 months, 3 phases (exp 35)', na, na, 'Accepted in v1.'],
    ['b', 'Background death on treatment', 'Deaths from other causes: WPP\'s rate by age and sex, as in every state.', 'All years', 'Fixed (data)', 'WPP India (CONVENTIONS.md 10)', na,
     'Counted within the died share d(t), with TB deaths.', 'Accepted in v1.'],
    ['s(t)', 'Private share of notifications', 'Notifications by private facilities ÷ all notifications (all forms: no national source splits private notifications by site or case type).', '1995 on', 'Fixed (data)', 'A logistic curve from mandatory notification (May 2012), levelling off at 0.33 (equations): 0 to 2011, 0.004 (2012), 0.107 (2015), 0.283 (2019), 0.327 (2024)',
     f'{psd}, Table 1: India TB Reports\' counts by diagnosing facility for 2012–2014 and 2017–2023, WHO\'s for the gap years (2015; 2016 and 2024 scaled to the programme\'s level), smoothed by least squares. WHO\'s counts for 2010–2012 are patients referred into the public programme, not private notifications.',
     ['Probably a few points low for pulmonary new and relapse cases: WHO\'s counts give s 0–4 points higher than the programme\'s from 2017, and s for new and relapse cases is 2–3.5 points above s for all notifications. Over-detection moves little with it.',
      'Constant after 2024 (WHO\'s values were level in 2023–2024).'],
     'Your choice (2026-12-14): the review\'s smoothed series.'],
    ['x_pub, x_priv', 'Clinically diagnosed share, by sector', 'Share of each sector\'s pulmonary new and relapse notifications that is clinically diagnosed (not bacteriologically confirmed).', '1995 on', 'Fixed (data)', 'x_pub = 0.30, x_priv = 0.65, constant. Review\'s ranges: 0.22–0.38 and 0.50–0.80',
     f'{psd}, Tables 2–3: the sectors\' clinically diagnosed shares (all forms; India TB Reports 2018–2024, for 2018, 2020, 2022 and 2023) give the gap between sectors as an odds ratio (3.5–6.8); WHO\'s national share of pulmonary new and relapse notifications (0.29–0.46 by year) gives the level.',
     ['Sector data exist for all forms only, which overstate x (extrapulmonary TB is mostly clinically diagnosed), hence the derivation.',
      'Constant: yearly values move mainly with changes in reporting (e.g. clinically diagnosed relapses reported to WHO fell from 140,820 in 2016 to 9,271 in 2017).',
      'Fixed rather than calibrated: over-detection depends only on x_k f, so f absorbs x\'s level. Given od(2019), od(t) over 2010–2024 changes by under 0.01 across the review\'s ranges.',
      'At these values the model\'s national clinically diagnosed share is 0.30 before 2012, 0.40 in 2019 and 0.41 in 2024; WHO\'s data average 0.39 over 2018–2024.'],
     'Your choice (2026-12-14): fixed at the review\'s central values.'],
    ['x_u', 'Clinically diagnosed share of unnotified courses', 'Share of unnotified private courses given on a clinical diagnosis. Sets their true-TB share from f: τ(f) = 1 − x_u f (decision 14).', '1995 on', 'Fixed', '0.92',
     [f'{psr}: 0–16% of unnotified private courses bacteriologically confirmed; 0.92 is the range\'s midpoint.'],
     ['At f\'s prior centre (about 0.6), τ(f) = 0.45, the review\'s central true-TB share. At f = 0.85, τ(f) = 0.22, and unnotified true-TB courses per notification before 2015 fall from 1.28 to 0.62 (at u_pre\'s prior median).'],
     'Your choice (2026-12-14; exp 48): 0.92, fixed.'],
    ['tx_from', 'States treatment starts from', 'Which states can start a course.', 'All years', 'Fixed', 'Symptomatic TB only (exp 35)', na, 'Unnotified private treatment too (decision 13).', 'Accepted in v1.'],
]))

derived = [
    ('Cure-track share c: ', 'c = α × e, the same in every year: treatment parameters represent the daily regimen, and the 2017 switch from the thrice-weekly regimen is not modelled '
     '(treatment/claude_science/india_daily_regimen_switch_decision.md). It is the share of starts who are durably cured if they complete the course, drawn when each course starts. It replaces exp 32\'s calibrated efficacy.'),
    ('Completers\' outcomes: ', 'durably cured c, relapse (1 − c) × σ, fail (1 − c) × (1 − σ); of the failures, κ are recorded as completed (hidden) and 1 − κ as failed. '
     'The relapse share is the counterpart of exp 32\'s p_relapse (0.065 (0.030–0.092) / 0.073 (0.047–0.095)).'),
    ('Hidden failure share η: ', 'η = κ F ÷ success, the hidden failures\' share of WHO\'s recorded successes (equations), over courses started in 2019–2023; an output with a weak target.'),
    ('Relapse by 12 months among true cures: ', 'the model\'s counterpart of the relapse target (equations): about 0.91 of eventual relapse at a half-life of 3.5 months (0.84–0.96 over the prior).'),
    ('Cure after loss to follow-up: ', 'q_k, the average of q(f) over phase k (f from 0 to 1/3, 1/3 to 2/3, 2/3 to 1).'),
    ('Unnotified private treatment (decision 13): ', 'people with symptomatic TB start it at P(t) (1 + od(t)) θ(t), with P = u ÷ (1 − u) and θ the notified rate, so there are P(t) unnotified courses per notification. The outcome is immediate: a share 1 − r_u is cured (to treated), and r_u goes to relapsing and returns to symptomatic TB at the relapse rate. No time on treatment, TB death, loss to follow-up or notification. 0 before 1995, with θ.'),
    ('Over-detection by sector (decision 14): ', 'over-detection, reported notifications ÷ true notified starts − 1, comes mostly from clinically diagnosed notifications, some of which aren\'t TB. '
     'So each sector\'s over-detection is set by two quantities: x_k, the share of the sector\'s notifications that is clinically diagnosed (data, fixed: 0.30 public and 0.65 private, pulmonary new and relapse), and f, the share of clinical diagnoses that aren\'t TB (calibrated, the same in both sectors): '
     'od_k = x_k f ÷ (1 − x_k f). The private sector\'s higher over-detection then comes from measured data, its larger share of clinical diagnoses, not from a second free parameter: notifications alone could hardly tell two over-detection parameters apart, since they would be separated only through the change over time in the private share of notifications. '
     'The two sectors combine by s(t), the private share of notifications (data): 1 ÷ (1 + od(t)) = (1 − s(t)) ÷ (1 + od_pub) + s(t) ÷ (1 + od_priv), i.e. true notified starts = public notifications ÷ (1 + od_pub) + private notifications ÷ (1 + od_priv). '
     'As private notification grows, over-detection rises, so part of the rise in notifications is false positives. od(t) enters wherever the model\'s notifications are compared with data (notifications = (1 + od(t)) × notified starts, as in Prev_to_Notif) and in the unnotified start rate. '
     'v13\'s prior on over_detection, U(0, 0.5), was derived the same way (its bound is f = 0.73 at x = 0.456); f makes that explicit. Assumes private clinical diagnosis is no less specific than public; decision 14\'s option (c) would relax that.'),
]

# Targets table
tcols = ['Target', 'Description', 'Years', 'Value', 'Source', 'How it is matched', 'Notes', 'Your input']
tw = [0.9, 1.5, 0.8, 1.05, 1.3, 1.0, 2.0, 1.25]
scaling = ('1999–2003: WHO reported only smear-positive cohorts. Their shares are scaled to all new cases by the ratio of the two in 2004–2006, '
           'when both were reported: {} ({}).')

targets = []
targets.append(('A. Matched exactly in each draw', 'WHO\'s treatment outcomes for India, all new cases, as shares of evaluated cases (exp 35\'s data). Not calibration targets with a likelihood: h and μ_f are solved so that the model gives these shares exactly.', [
    ['d(t): died share', 'Share of notified starts who die on treatment, from any cause.', '1995 on', '3.9%, constant', 'WHO outcome data; mean of 1999–2023 (exp 35)', 'Exactly, by μ_f(t)',
     ['The model\'s TB and background deaths together.', 'The year-to-year changes (SD 0.55 points) look like noise.',
      scaling.format('× 0.85', 'smear-negative and extrapulmonary cases die less often')],
     'Accepted in v1, with your change applied (share of notified starts).'],
    ['ℓ(t): lost share', 'Share of starts lost to follow-up (treatment interrupted for 2 months or more).', '1995–1999', '19.5%', 'WHO outcome data; least-squares knot at 1999 (exp 35\'s fit, without the scaling)', 'Exactly, by h(t)',
     ['Held at the 1999 value before 1999 (under 30% of each cohort evaluated during the rollout of DOTS).',
      '1999–2003: WHO reported only smear-positive cohorts; their lost shares are used as reported, not scaled to all new cases (your choice on v7).',
      'For other countries, the knots are an input: choose them by piecewise-linear regression (e.g. the number of knots by BIC), in a general function.'],
     'Accepted in v1 (flexible knots for other countries noted).'],
    ['ℓ(t): lost share', 'As above.', '2003', '6.8%', 'As above', 'As above', 'Linear between knots.', 'Accepted in v1.'],
    ['ℓ(t): lost share', 'As above.', '2014', '5.6%', 'As above', 'As above', 'Linear between knots.', 'Accepted in v1.'],
    ['ℓ(t): lost share', 'As above.', '2023 on', '1.9%', 'As above', 'As above', 'Constant after 2023. Residual SD of the fit 0.4 points.', 'Accepted in v1.'],
]))
targets.append(('B. Calibration targets', 'with a likelihood, added to exp 32\'s.', [
    ['Notif_Ratio', 'Pulmonary notifications, 2024 ÷ 2015: new and relapse cases plus other previously treated cases scaled to pulmonary (ret_nrel_pulm), as Prev_to_Notif\'s under decision 9.', '2024 ÷ 2015 (one target)', '1.42', 'WHO notifications (TB_notifications_2026-03-26): 1,442,000 (2015) and 1,960,000 (2024) as reported, ratio 1.36; 1.475 without clinically diagnosed relapses', 'Likelihood: log-Normal, σ = 0.10 (95% interval 1.16–1.72)',
     ['Model counterpart: notified starts × (1 + od(t)) over each calendar year, the same count as Prev_to_Notif\'s.',
      'Central value 1.42, the geometric mean of 1.36 and 1.475. Clinically diagnosed pulmonary relapses were 112,000–141,000 a year in 2014–2016 and about 10,000 from 2017, a change in reporting rather than in TB, so including 2015\'s understates the rise and leaving them out understates 2015.',
      'σ = 0.10: notifications\' relative error (CV 0.051 each year, as in Prev_to_Notif) gives about 0.07 for a ratio of two years; the definition spread adds about 0.04. As wide as Inc_Ratio and Mort_Ratio (σ 0.112, 0.120), so it carries the same weight as the other trends.',
      'One ratio, not a yearly series: year-on-year changes are mostly reporting noise and COVID (2020), and the model has no yearly targets for burden. Same years as Inc_Ratio and Mort_Ratio.',
      'What it informs: mainly the trend in notified coverage (cov(t)\'s 2010 knot), which nothing else constrains; with Inc_Ratio and Mort_Ratio, which respond to all treatment, the shift from unnotified to notified treatment (u\'s declines); f a little, through od(t). At exp 37\'s posterior the model\'s ratio is about 0.95 (rough), against 1.36–1.475.'],
     'Your choice (2026-12-14): add it (decision 16), with this value and σ.'],
    ['Recorded failure', 'Share of evaluated starts recorded by WHO as treatment failed.', '2019–2023 (one target: the mean)', '0.54%', 'WHO outcome data (exp 35)', 'Likelihood: the Beta(11, 2034) density at the model\'s value (mean 0.54%, CV 0.30; 95% interval 0.27–0.90%), decision 1\'s overdispersed form',
     ['Model counterpart: (1 − κ) × (1 − σ) × (1 − c) × the fail track\'s share still on treatment at the end (equations), in courses started over 2019–2023.',
      'Takes the place of a success target. Success, died, lost and failed add up to 1, and died and lost are matched exactly, so success and failure carry the same information. Failure is the quantity it constrains.',
      'One value, not a series: the treatment parameters are constant (the daily regimen), so the model\'s recorded failure changes over time only through loss to follow-up. The daily-regimen years only (0.63%, 0.55%, 0.52%, 0.50%, 0.51%). Earlier recorded failure was higher (1.4% in 2005, 1.1% in 2014), probably through recording and programme practice, since trials show no difference in failure between the regimens.'],
     'Your choice on v9: one daily-era value (2019–2023 mean), not a time series. Your choice on v12: CV 0.30, three times the year-to-year CV (0.10), for recording error.'],
    ['Relapse by 12 months', 'Share of true (culture-negative) cures who relapse within 12 months of ending treatment, on the daily regimen; reinfections and hidden failures excluded.', 'Daily regimen (2017 on)', 'Beta(6, 78): median 6.8%, 95% interval 2.7–13.5%',
     'relapse_hidden_failure_summary.md, sections 2–4: Indian cohorts and trial arms (Velayutham 2018, 2020; RePORT India; Jawahar 2013; Johnston 2017)',
     'Likelihood: the Beta(6, 78) density at the model\'s value (∝ p⁵(1 − p)⁷⁷, a binomial with 5 relapses among 82 cures)',
     ['Model counterpart, per draw: relapses within 12 months of completing ÷ true cures, i.e. σ(1 − c) S_fail × (1 − 2^(−12 / half-life)) ÷ (c S_cure + σ(1 − c) S_fail), with S the tracks\' shares completing (equations). People cured after loss to follow-up aren\'t counted: WHO records them as lost, so they aren\'t in the studies.',
      'Hidden failures are excluded on both sides: the best relapse cohorts required a negative culture at the end of treatment, and the model\'s hidden failures (κ) return to symptomatic TB rather than relapsing.',
      'Already allows for the regimen: thrice-weekly-era estimates (4–13%) are divided by a relapse ratio of up to 1.9 in setting the range, and for later relapse (×1.1–1.5) and the model\'s timing (×0.84–0.96).',
      'Deliberately wider than the evidence (2.5–10%): judgement-based, not a pooled estimate.'],
     'Your target on v9 (Beta(6, 78); relapse_hidden_failure_summary.md).'],
    ['Hidden failure share η', 'Share of WHO\'s recorded treatment successes who are still culture-positive at the end of treatment: failures recorded as cured or completed.', '2019–2023 (one target, as recorded failure)', 'Beta(2.5, 60): median 3.5%, 95% interval 0.7–10.0%',
     'relapse_hidden_failure_summary.md, section 1: Karnataka 2024 (Cureus 2026) and Velayutham 2018 imply 6–7%; research cohorts and trials cap it at 1–5%; bacteriologically confirmed about 4%, all pulmonary about 3.7% (roughly 1–8%).',
     'Likelihood: the Beta(2.5, 60) density at the model\'s value',
     ['Model counterpart: κ F ÷ success (equations), in courses started over 2019–2023.',
      'Weak by design: as wide as v12\'s prior on η, U(0, 0.1), so as not to over-constrain the model, but centred on the evidence. The narrower Beta(3, 75), 95% interval 0.8–9.1%, was considered.',
      'Constant over time: programme estimates from the thrice-weekly and daily eras are similar.',
      'Exp 40\'s prior draws, with κ set to meet the recorded-failure target, give η of 3.8% (0.9–9.3%) where the relapse target fits, so the targets agree.',
      'The evidence is for pulmonary TB; WHO\'s outcome shares (recorded failure, d, ℓ) are for all new cases, extrapulmonary included. A small mismatch, probably within the target\'s width.'],
     'Your choice on v13 (decision 2): Beta(2.5, 60), the broader of the two proposed.'],
]))
targets.append(('C. Unchanged', None, [
    ['Exp 32\'s targets', 'Burden, notifications, mortality and its trend, and progression (experiments/32_demography_calibration/README.md).', 'As exp 32', 'As exp 32', 'As exp 32', 'As exp 32',
     ['Progression (ProgressionY1, ProgressionRatio) is computed exactly from the ODE (tbode4.progression_targets), as in exp 32; it doesn\'t involve treatment.',
      'Prev_to_Notif\'s notifications are the model\'s notified starts × (1 + od(t)), od(t) from decision 14. Notifications over time: Notif_Ratio (section B; decision 16).'],
     'Your choice on v6: as currently done.'],
]))
targets.append(('D. Previous treatment (decision 11)', 'the model can\'t fit both shares (exp 40), so the notifications share is the target and the prevalence share an output. Both need the model to track who has been treated before (decision 6). Retreatment outcomes need the same split (retreatment_notes.md).', [
    ['Previously treated share of notifications', 'Share of notified pulmonary cases with a previous course of TB treatment.', '2019', '15.5% (2019, pulmonary; range 13.6–16.1% by the form of ret_nrel). All forms: 13.1%. Pulmonary in other years: 17.7% (2018), 18.1% (2020), 15.0% (2021), 12.5% (2023), 10.4% (2024)',
     'WHO notifications file (2026-03-26 release; ../data): pulmonary relapses plus ret_nrel scaled to pulmonary, ÷ pulmonary new and relapse cases plus the same scaled ret_nrel (formula in "Previously treated share of notifications", below)', 'Likelihood: the Beta(84, 460) density at the model\'s value (mean 15.5%, CV 0.10; 95% interval 12.5–18.6%) (decisions 7 and 11)',
     ['Model counterpart: treatment starts by people with a previous course ÷ all starts (recorded failures restarting at once included), over calendar 2019.',
      'Constrains relapse and the return of hidden failures and people lost to follow-up, which the other targets barely inform; helps separate α, σ and η.',
      'WHO\'s categories: c_newinc = new + relapse cases; cases with unknown treatment history are counted as new (in new_labconf, new_clindx, new_ep). Relapse (ret_rel_*) = a recurrence (relapse or reinfection) after a course recorded as cured or completed. ret_nrel = all other previously treated: after failure, after loss to follow-up, and previous outcome unknown or undocumented. It is outside c_newinc and isn\'t split by form.',
      'In 2019 ret_nrel was 10.1% of c_newinc + ret_nrel (all forms), or 12.0% of the pulmonary total here; relapses were 3.5%. Relapses alone aren\'t usable: they fell from 17.8% of pulmonary new + relapse (2015) to 4.0% (2019) while ret_nrel tripled, which looks like a change in classification.',
      'Pulmonary only, as Prev_to_Notif and the model: extrapulmonary TB is 22.8% of new cases but 5.4% of relapses (2019), so the all-forms share understates the pulmonary one. ret_nrel\'s form is unknown; scaled by the relapses\' EP share (5.4%): 15.5%; if all pulmonary: 16.1%; if EP as often as among new cases (22.8%): 13.6%.',
      '2019: the year of Prev_to_Notif\'s notifications (exp 37), before COVID. The series jumps between years (25.6% in 2016, 13.9% in 2017) and falls after 2020, so a single year carries reporting noise, which the likelihood\'s width allows for.',
      'Recording: WHO counts recorded history only, and recording misses many past courses (11% of smear-positive patients registered as new reported earlier treatment at a home interview, Shewade et al. 2019; 3–5% of private notifications are recorded as previously treated). The model counts every past course, notified or not. A recording probability is left out for now; the review\'s evidence on it and a prior to use if needed are in decision 15.',
      'Unnotified private courses count as previous treatment: by rule, India uses WHO\'s definition (at least a month of past treatment), with no sector qualifier.'],
     'Your choices on v10 and v11: 2019; pulmonary with ret_nrel scaled by the relapses\' EP share, and Beta(84, 460) (decision 7). On v12 and v13, the broadened target in its place; from 2026-12-08, Beta(84, 460) again, as the target (decision 11), confirmed 2026-12-14.'],
    ['Previously treated share of prevalent TB', 'Share of survey TB cases not on treatment who report previous TB treatment.', '2019–2021 (survey)', '26.5% crude: 229 of the 863 cases not on treatment (ages 15+; binomial 95% interval 23.7–29.6%)',
     'India\'s national TB prevalence survey, 2019–2021, report (ICMR-NIRT 2022), section 5.22 and Figure 30. Giridharan et al. 2023 (PLoS One, doi:10.1371/journal.pone.0294254) analyses the same survey with a different case definition (below)', 'An output, reported against 26.5% with its odds ratio against the notifications share (data: 2.0) (decision 11). Its interval as a target: Binomial with a design effect of 2 (effectively 114.5 of 431.5; 95% interval 22.5–30.8%)',
     ['Model counterpart: prevalent TB (15+, asymptomatic and symptomatic) among people with a previous course ÷ all prevalent TB, 1 January 2020. People on treatment are outside both.',
      'Complements the notifications share: it counts people not yet treated again, so it informs relapse and the return to TB after failure or loss to follow-up without depending on who is notified.',
      'Survey cases: the 981 microbiologically confirmed pulmonary TB cases (crude 304, weighted 316 per 100,000, 15+). 118 (12%) were already on treatment and still bacteriologically positive; of the 863 not on treatment, 634 were new and 229 had a past course. Everyone reporting past or current treatment was tested, whatever their symptoms or X-ray.',
      'Past treatment is self-reported ("history of anti-TB treatment (previous/current)"). Among the 863 not on treatment, a past course can only be an earlier one, so the current-course ambiguity doesn\'t arise.',
      'Not used: Giridharan et al.\'s 27.1% (381 of 1,402). Their "recurrent TB" counts people with a past course who were confirmed in the survey and/or on treatment, so it includes 151 on treatment whether or not they were positive, and their 1,402 isn\'t the survey\'s 981 confirmed cases. Their own counts don\'t reconcile (160 + 70 + 151 = 381, but 191 "not on any treatment").',
      'Crude, not weighted for the survey design: the report gives no weighted share. Self-reported history may miss short or private-sector courses.',
      'Exp 40, across the prior: the model gives 4–13%, never near 26.5%, and its odds ratio against the notifications share is at most 0.63, against the data\'s 2.0. Previously treated people return to symptomatic TB and are treated quickly, skipping the asymptomatic phase that makes up most of prevalence. Possible fixes, to revisit after drug resistance is added: previously_treated_share_note.md.'],
     'Your choice on v11: 229 of 863, the cases not on treatment, as the prevalence target excludes them (decision 8). On v12: an output, not a target, for now (decision 11).'],
]))

changes = [
    f'Unnotified private-sector treatment (decision 13, your choices, 2026-12-11): a simple adjustment, without courses, phases or exits. People with symptomatic TB start it at P(t) unnotified courses per notification, and are cured or return to TB at once. Coverage counts notified treatment only, and there is none before 1995. New rows u_pre, u_2019 ÷ u_pre, u_2024 ÷ u_2019 and ζ, with priors from the evidence review ({psr}).',
    f'Over-detection by sector (decision 14, your choice, 2026-12-14): f, the share of clinical diagnoses without TB, replaces over_detection\'s prior, and over-detection follows the private share of notifications, s(t), and each sector\'s clinically diagnosed share, x_k, from a second evidence review ({psd}): s(t) a smoothed series from 2012, x fixed at 0.30 (public) and 0.65 (private). f\'s prior widened to U(0, 0.9), since pulmonary x is lower than the all-forms values it was set on.',
    'Recording of previous treatment (decision 15, your choice, 2026-12-14): left out for now; a possible fix if the previously treated share of notifications can\'t be fitted.',
    'Returns after unnotified treatment split (decision 13, your choice, 2026-12-14; exp 47): relapses through relapsing_unnotified, counted as incidence; failures and losses not cured stay in symptomatic TB and aren\'t a new episode.',
    'The true-TB share of unnotified courses from f (decision 14, your choice, 2026-12-15; exp 48): τ(f) = 1 − x_u f, x_u = 0.92 (new row); u_pre\'s prior re-derived without the true-TB share, Beta(29.7, 23.1).',
    'Notifications over time as a target (decision 16, your choice, 2026-12-14): one ratio, Notif_Ratio (2024 ÷ 2015), in section B.',
    'The previously treated share of notifications (decision 11, your choice, 2026-12-08, confirmed 2026-12-14): WHO\'s 15.5% as the target, Beta(84, 460) (95% interval 12.5–18.6%), replacing the broadened Beta(15.5, 59.5) of v12–v13; the prevalence share an output (section D).',
]

decisions = [
    ['1', 'Likelihood for WHO\'s outcome shares (success, failed, died, lost add to 1)',
     ['(a) Died and lost matched exactly (μ_f and h solved); recorded failure the only target, Beta-binomial (overdispersed). This is the multinomial with died and lost fixed: given them, the remaining shares are success and failure only.',
      '(b) A Dirichlet-multinomial on all four shares in each target year; died and lost no longer matched exactly, so μ_f and h become calibrated (with priors) or are solved and clipped.',
      'Either way, an overdispersed form with an effective sample size: WHO\'s cohorts are about a million people a year, so a plain multinomial would fit these shares far more tightly than the burden targets, though their error is in reporting, not sampling.'],
     ['(a), and keep (b) in reserve for the deaths rule: if it rejects most draws, solve μ_f capped at the rule and let the died share\'s shortfall enter a likelihood. That is (b) for died alone, a soft version of the rule.'],
     'Your choice on v9: (a) for now; (b) eventually, so that everything is calibrated with its uncertainty propagated (flagged in README\'s plan).'],
    ['2', 'How the hidden-failure prior enters',
     ['(a) Calibrate η (hidden share of recorded successes, U(0, 0.1)) and solve κ from it; draws with κ > 1 get zero likelihood.',
      '(b) Keep κ calibrated, with a prior on κ that roughly matches η\'s range (κ ≈ 0.6–0.95), and check η as an output.',
      '(c) κ calibrated, U(0, 1), with η an output and the evidence on it a weak target, Beta(2.5, 60) (95% interval 0.7–10.0%).'],
     ['(c), from exp 40. Under (a), κ > 1 rejected 35% of prior draws: 63% at α ≥ 0.85 and 72% at α ≥ 0.9, where the relapse target fits. There, the largest possible η has a median of 2.9%, so most of η\'s prior can\'t occur, and cutting it at κ = 1 tilts the prior against high α. '
      'With κ free, every draw can reach the recorded-failure target, and the implied η (3.8%, 0.9–9.3%, where relapse fits) agrees with the evidence. Only 2.4% of draws met both the recorded-failure and relapse targets under (a); with κ free, relapse (36.7%) is the binding constraint. '
      '(c) keeps the evidence on η, which (b) would drop, as an explicit likelihood term (experiments/41_treatment_design_revisions/README.md, change 1).'],
     'Your choice on v10: (a), as something to watch. On v12, after exp 40: (c).'],
    ['3', 'Priors for α and σ',
     ['(a) Widen: α ~ U(0.6, 1), σ ~ U(0.1, 1).',
      '(b) Keep α ~ U(0.6, 0.95), σ ~ U(0.5, 0.9): this rules out low hidden failure with low relapse (α > 0.95), and much of η\'s range (σ outside 0.5–0.9).'],
     ['(a): with η and the two targets, α and σ are pinned by data, so their priors shouldn\'t cut into η\'s range or the relapse target. Rough implied ranges: α 0.77–1.01, σ 0.2–0.97 (parameter notes).'],
     'Your choice on v10: (b). Together the bounds need relapse by 12 months of at least about 4.5%, cutting the lowest 7% of the relapse target, and η between about 1% and 6.5% at its median. Trials show far more relapse than failure, so that corner is unlikely. To watch: posterior relapse piling up near 4.5%, or η at the edges of that range. Reason to reopen σ\'s lower bound if they do: trials have better adherence and supervision than programmes, and failure rises with doses missed (Imperial et al. 2018), so under programme conditions failures can be a larger share of non-durable outcomes than trials suggest. The two programme studies imply hidden failure of 6–7% (Karnataka 2024, Velayutham 2018), against failure of 0.2–1.4% in trials\' daily arms (Johnston et al. 2017); with relapse near the target\'s low end, that puts σ near 0.3.'],
    ['4', 'Shape of relapse timing',
     ['(a) One exponential delay, half-life 2.5–4.5 months: eventual relapse 1.04–1.14 × relapse by 12 months.',
      '(b) Two phases (54% with a half-life of 2 months, 46% with 9.8 months; Velayutham 2018), or (a) plus a small late rate: about 1.26 ×, nearer cohorts with follow-up to 18–24 months (1.1–1.25).',
      '(c) One exponential delay over a wider prior, half-life 2.5–7.5 months: 1.04–1.49 ×, the evidence\'s range (1.1–1.5), with 64–84% of first-year relapses in months 0–6.'],
     ['(c). With the relapse target at 12 months, a longer tail means more relapse overall (σ is the share who ever relapse), and exp 41 found the relapse target holds the previously treated share of notifications near 10%, below WHO\'s 15.5%. Within the evidence, the tail adds about a point to the share (exp 41\'s quick test). One exponential can\'t match both the tail and the front-loading at once, but timing within the first year matters little to the targets.'],
     'Your choice on v10: (a). On v13: (c), calibrated; more relapse rather than more cures, and not the two-phase shape, to keep the model simple.'],
    ['5', 'How q(f) applies with 2-month phases',
     ['(a) q_k = q\'s average over phase k: 0.22 / 0.79 / 0.97 at ψ = 2.5.',
      '(b) q at each phase\'s midpoint: 0.19 / 0.81 / 0.97.',
      '(c) Finer phases (e.g. 1 month), for q only.'],
     ['(a): it gives the expected cure for losses spread over the phase, as they nearly are, with no extra states. Options to note: r = 0.065 for a mainly smear-positive population (lower q early), and no cure for losses in the first 2 weeks (the curve gives 0.04 there).'],
     'Your choice on v10: (a).'],
    ['6', 'Tracking previous treatment (for section D\'s targets)',
     ['(a) A "previously treated" copy of every TB state (latent, asymptomatic, symptomatic; treated is already the susceptible one), so a past course is remembered through reinfection and latency, as WHO and the survey count it. Adds 8 compartments for people (25 to 33 per age group) and a counter.',
      '(b) Flag only people returning to TB straight from treatment: relapses, hidden and recorded failures, and losses not cured. Misses people treated, reinfected and progressing again.'],
     ['(a), if the targets are added: (b) undercounts by an unknown share. Check its cost in fastode_age first.'],
     'Your choice on v10: (a). Cost in fastode_age: about +35% per draw (1.1 s to about 1.5 s), estimated from the matrix operations\' timings, not a full run. (b) would save only the 4 latent and cleared copies. In tbsim v4 it would be a stratification (ss.Strat), with move= on starting treatment, read by agents as a level each agent holds and by Starsim\'s ODE as groups of compartments.'],
    ['7', 'Previously treated share of notifications: definition and likelihood',
     ['Definition: (a) pulmonary only, ret_nrel scaled by the relapses\' EP share: 15.5% (13.6–16.1% by ret_nrel\'s form). (b) All forms (c_newinc + ret_nrel): 13.1%.',
      'Likelihood, as for notifications: tb_LAI_TPT gives notifications a fixed relative error, CV = 1/19.6 = 0.051 (a 95% interval of ±10%), not a sampling one, since counts of millions would imply almost none; exps 24–37 carry it into Prev_to_Notif\'s log-Normal σ (0.125, combined with the prevalence survey\'s). The same here, as a Beta with that mean and CV:',
      '(i) CV 0.051, as notifications: Beta(324, 1769), 95% interval 14.0–17.1%.',
      '(ii) CV 0.10: Beta(84, 460), 12.5–18.6%.'],
     ['(a) with (ii). The form of ret_nrel alone spans 13.6–16.1%, and the share moves 2–3 points between adjacent years (17.7%, 15.5%, 18.1%, 15.0% over 2018–2021), so a ±10% interval would be tighter than the data\'s own noise. A Beta, not a log-Normal, since it is a share.'],
     'Your choice on v11: (a) with (ii). Formula in "Previously treated share of notifications", below.'],
    ['8', 'Previously treated share of prevalent TB: which form',
     ['(a) Cases not on treatment: 229 of 863 (26.5%) against the model\'s prevalence, which excludes people on treatment. Exactly matched.',
      '(b) All cases, on treatment included: (229 + those of the 118 on treatment with a past course) ÷ 981. The report doesn\'t split the 118 by history, and the model would need the share of people on treatment still bacteriologically positive, by course number (12% of cases at the survey; it depends on time on treatment and on failure).',
      '(c) Giridharan et al.\'s 381 of 1,402 (27.1%): its case definition differs from the survey\'s and its counts don\'t reconcile.',
      'Likelihood for (a): Binomial(863, model share), 95% interval 23.7–29.6%; or with a design effect of 2 for the cluster sampling (effectively 114.5 of 431.5), 22.5–30.8%. The report gives no weighted share or design effect for it; the prevalence target is Binomial without one.'],
     ['(a), Binomial with a design effect of 2: cases cluster within the survey\'s clusters, and self-reported history adds error that the crude count doesn\'t show. (b) needs a model of positivity on treatment that nothing else here constrains.'],
     'Your choice on v11: (a), Binomial with a design effect of 2.'],
    ['9', 'Prev_to_Notif\'s notifications and ret_nrel (found in checking section D)',
     ['Prev_to_Notif: its notifications are pulmonary new + relapse cases, so they leave out ret_nrel, but the model\'s counterpart counts all treatment starts, restarts after failure or loss included. ret_nrel (pulmonary-scaled) adds 13.6% to 2019\'s notifications. (a) Add it to the data: Prev_to_Notif 2.56 → 2.25 years. (b) Count only starts WHO would record as new or relapse in the model (needs decision 6\'s tracking, and WHO\'s recording of outcomes, which is noisy). (c) Leave it: over_detection absorbs the level, biased by about 14%.',
      'Prevalence needs no change: the target (310.3 per 100,000, 15+) already excludes the 118 cases on treatment. tb_LAI_TPT builds it from the 863 cases not on treatment ÷ 313,112 participants screened by both methods (utils.make_components_full), inflated for the cases the survey misses.'],
     ['(a): a simple change on the data side that makes the target match what the model counts. It shortens Prev_to_Notif by 12%, so recalibrate rather than carry over exp 37\'s posterior.'],
     'Your choice on v11: (a). For the treatment recalibration (README, Plan).'],
    ['10', 'The deaths rule: no TB death hazard on treatment above sym_dead (found in exp 40)',
     ['Exp 40: judged per track and phase (μ_0 ≤ sym_dead, μ_0 + μ_f ≤ sym_dead), below sym_dead ≈ 0.2 in 2023 the rule can\'t give WHO\'s 3.9% at any treatment parameters: with the cure track dying only in months 0–2, deaths are at most about sym_dead × 2 months ≈ 2.5–3% at high c, plus 0.3% background. It holds in 7.4% of draws, and 0.7% where the relapse target fits; as a hard rule it would push the calibration towards higher sym_dead and lower α.',
      '(a) Keep it per track and phase, as a hard rule.',
      '(b) A soft penalty on the hazard ratio (μ_0 + μ_f) ÷ sym_dead. (c) Count part of the deaths on treatment as non-TB deaths. (d) The died share d as a soft target.',
      '(e) Judge it for the person starting treatment, whose track isn\'t known: in each phase, the hazard averaged over the tracks among those on treatment is at most sym_dead (equations). The fail track alone may exceed it. Holds in 88.7% of draws (89.3% where relapse fits), failures mostly at high u.',
      '(f) Keep it per track and phase, with TB death on the cure track after month 2 too. With equal hazards on both tracks, always feasible, but a regimen with higher efficacy couldn\'t lower deaths on treatment. With the fail track r times the cure track (and m μ_0 after month 2): feasible in 54% of draws (46% where relapse fits), needing m ≥ about 0.6 and r below about 2.',
      'Requirement: treated TB never has a higher death rate than untreated, or raising coverage could raise deaths; and cutting loss to follow-up mustn\'t raise deaths on the fail track. Under (e), keeping someone on the fail track keeps them at μ_f, above sym_dead in most draws, but a rough simulation finds TB deaths per fail-track start over 3 years change by −0.0003 to +0.0029 (against 0.31–0.47) with h halved: relapsing and immediate restarts after completion offset the extra time (exp 41, ltfu_check.py).'],
     ['(e): it meets the requirement for anyone starting treatment, lets the fail track die faster so better regimens lower deaths, and adds no parameters. (f)\'s second form if exp 41\'s scenario check finds that halving h raises fail-track deaths. sym_dead needn\'t rise under either.'],
     'Your choice on v12: (e), with exp 41\'s scenario check (stage 1b). On v13: kept after the check, with the rise of up to 0.33% in fail-track TB deaths when loss to follow-up is halved accepted as negligible.'],
    ['11', 'The previously treated shares of notifications and of prevalent TB (found in exp 40)',
     ['Exp 40: the model gives a prevalence share of 4–13% (at most 16%) against 26.5%, and an odds ratio against the notifications share of at most 0.63 against 2.0. Previously treated people return to symptomatic TB and are treated quickly, skipping the asymptomatic phase that is most of prevalence (previously_treated_share_note.md).',
      '(a) Keep both targets, with wider uncertainty. (b) Weight the notifications share less, as a lower bound. (c) Give previously treated people their own rate of starting treatment. (d) Fix the structure: e.g. relapse into asymptomatic TB (note, fix 1).',
      '(e) For now: one target spanning both shares\' 95% intervals, Beta(15.5, 59.5) (12.4–30.5%), applied once, to the notifications share or to the prevalence share; the other an output.',
      '(f) The notifications share alone as the target, at WHO\'s value, Beta(84, 460) (12.5–18.6%); the prevalence share and the odds ratio reported as outputs.'],
     ['(e) on the notifications share: 81% of exp 40\'s runs fall within it there, 8% on the prevalence share, where it would pull against the relapse and recorded-failure targets. The notifications share depends mainly on the treatment parameters, the prevalence share also on how long previously treated people stay undiagnosed, the part of the structure in question.'],
     'Your choices on v12 and v13: (e), on the notifications share. From 2026-12-08, confirmed 2026-12-14: (f), Beta(84, 460) on the notifications share, the prevalence share an output, until drug resistance is added (it correlates failure across a person\'s courses). In exp 46\'s prior coverage check, 13.5% of usable draws fall within it (50% within (e)), and where the treatment targets fit at exp 37\'s posterior the share is 13.8% (9.4–20.5%).'],
    ['12', 'Risk of new disease after cure (found in exp 41)',
     ['Cured people (treated state) are reinfected at the natural history\'s reinfection risk ratio, π ≈ 0.3 (CONVENTIONS.md 9), so cure protects. Evidence from Cape Town (Verver et al. 2005) points to higher risk after treatment. More new disease after cure raises the previously treated share of notifications without raising relapse.',
      '(a) Keep rr_reinfection_treat = π. (b) Calibrate it between π and 1: rr_reinfection_treat = π + ω (1 − π), ω ~ U(0, 1). (c) Calibrate it on a wider range, above 1.'],
     ['(b): it lets cure protect less, up to a susceptible\'s risk, without assuming that treatment raises risk. In exp 41\'s quick test, rr_reinfection_treat = 1 adds about 0.6 points to the notifications share, 4 about 1.5.'],
     'Your proposal on v13: (b).'],
    ['13', 'Unnotified private-sector treatment (private_sector_notes.md)',
     ['Drug sales imply about one unnotified private course for every notified course until 2015, falling since, with poorer outcomes. People returning to TB after them are notified as previously treated (the previously treated share is short of WHO\'s by 3–6 points), and notifying courses that were already happening reads as new treatment.',
      '(a) Explicit unnotified courses, as notified ones (course length, phases, loss to follow-up), with outcomes scaled by a quality factor.',
      '(b) Adjustment factors: notified outcomes as a public–private mix, and a notified share of starts.',
      '(c) A simple adjustment: unnotified starts from symptomatic TB at P(t) per notification (u(t) from drug sales), with an immediate outcome: cured, or to relapsing with share r_u. Coverage counts notified treatment only.'],
     ['(c): it represents what matters for the targets (treatment that isn\'t notified, and returns to TB after it) with four parameters, and the evidence on private courses is too thin for (a)\'s detail. Costs: no time on treatment (no comparison with the prevalence survey\'s 28.4% of people on treatment in private care), and no record of the sector of the last course.'],
     'Your choices (2026-12-11): (c), a fudge factor rather than explicit courses; coverage counts notified treatment only; none before 1995. Returns split (2026-12-14; exp 47): of r_u, the relapse share of notified courses goes through relapsing_unnotified and counts in incidence as a relapse; failures and losses not cured stay in symptomatic TB, previously treated, and aren\'t a new episode.'],
    ['14', 'Over-detection by sector',
     ['Private notifications are much more often clinically diagnosed (0.65 against 0.30 of pulmonary notifications), and the private share of notifications rose from 0 before notification was mandatory (2012) to 0.28 (2019) and 0.33 (2024).',
      '(a) One over_detection, constant, as now.',
      '(b) By sector, with one f: od_k = x_k f ÷ (1 − x_k f), x_k from data, combined by the private share s(t) (derived). One parameter, as now.',
      '(c) As (b), with a second parameter for less specific private clinical diagnosis, f_priv ≥ f.'],
     ['(b) first: the sectors then differ through x_k, which is measured, and the rise in over-detection over time comes from data. (c) if (b) can\'t fit notifications.'],
     'Your choices (2026-12-14): by sector, (b), with (c) kept in reserve if (b) can\'t fit notifications; x fixed at 0.30 and 0.65, as calibrating them would only trade off against f. The true-TB share of unnotified courses from f too (2026-12-15; exp 48): τ(f) = 1 − x_u f, x_u = 0.92, in place of the review\'s independent τ ~ U(0.3, 0.6), so one quantity, how often a clinical diagnosis is TB, sets both.'],
    ['15', 'Recording of previous treatment',
     ['WHO\'s 15.5% counts recorded history only; recording misses many past courses, so the true share is probably higher.',
      '(a) Leave it out: compare the model\'s share of starts by people with any past course with the 15.5%. Biases returns to TB low and makes the target easier to meet.',
      f'(b) Multiply the model\'s previously treated notifications by a recording probability q, before comparing with the 15.5%. Observation only; dynamics unchanged.',
      f'Evidence for (b), already in the review ({psr}, suggested priors and "Recording of private courses as previous treatment"): q_pub, after a public course, 0.75 (0.6–0.9), whose centre is a placeholder midpoint chosen by the reviewer; q_priv, after a private course, 0.5 (0.3–0.8), thinner. Sources: Shewade et al. 2019 (11% of smear-positive patients registered as new reported a month or more of earlier treatment at a home interview); 3.4% (national, 2019, provisional) and 5.2% (West Bengal, 2018; Sharma et al. 2021) of private notifications recorded as previously treated, against about 13% in public cohorts; Sachdeva et al. 2011 (44% of 2010 retreatment registrations last treated outside the programme).',
      'The model doesn\'t record the sector of the last course, so it can take one q. Weighting the review\'s two values by the share of previously treated notifications following a private course (44% in 2010 registers; 57–68% implied by the review\'s priors) gives about 0.6 (0.4–0.85); a prior U(0.4, 0.9) would cover it.',
      'Costs: q multiplies returns to TB in the target, so it is hardly separable from r_u, relapse and ω, and its posterior would mostly follow its prior. At q = 0.5 the model\'s 10–12.5% reads as 5–6% recorded.'],
     ['(a) for now; report the model\'s share both raw and × q over q\'s range.'],
     'Your choice (2026-12-14): (a). (b), with q ~ U(0.4, 0.9) from the review\'s evidence, is the fix to try if the previously treated share can\'t be fitted.'],
    ['16', 'Notifications over time as a target',
     ['The data\'s notifications rise to 2024, much of it private notification of courses that were already happening; the model\'s fall after about 2009 (exp 32). With unnotified treatment shrinking and over-detection rising (decisions 13–14), the rise can be fitted without forcing burden to fall faster.',
      '(a) As now: notifications only in Prev_to_Notif (2019).',
      '(b) One ratio, Notif_Ratio: pulmonary notifications 2024 ÷ 2015, alongside Inc_Ratio and Mort_Ratio and as wide. Not a yearly series, which would fit reporting noise and outweigh the burden targets, which have no yearly values.',
      '(c) Notifications as a direct input: notified starts = notifications ÷ (1 + od(t)). Matches exactly, but needs a cap where modelled prevalence is low, and leaves Prev_to_Notif constraining prevalence only.'],
     ['(b): it constrains the notified coverage trend, which nothing else does, and with the burden ratios the shift from unnotified to notified treatment that decisions 13–14 add.'],
     'Your choice (2026-12-14): (b), one ratio (section B).'],
]

# Document
doc = Document()
sec = doc.sections[0]
sec.orientation = WD_ORIENT.LANDSCAPE
sec.page_width, sec.page_height = Inches(11), Inches(8.5)
for side in ['left_margin', 'right_margin', 'top_margin', 'bottom_margin']:
    setattr(sec, side, Inches(0.75))
doc.styles['Normal'].font.name = 'Calibri'
doc.styles['Normal'].font.size = Pt(10)
for name, size in [('Title', 18), ('Heading 1', 13), ('Heading 2', 11)]:
    s = doc.styles[name]
    s.font.name = 'Calibri'
    s.font.size = Pt(size)
    s.font.color.rgb = RGBColor(0x1F, 0x3A, 0x5F)

def shade(cell, fill):
    shd = OxmlElement('w:shd')
    shd.set(qn('w:val'), 'clear')
    shd.set(qn('w:color'), 'auto')
    shd.set(qn('w:fill'), fill)
    cell._tc.get_or_add_tcPr().append(shd)

def fill_cell(cell, value, size=8.5, bold=False):
    cell.text = ''
    for i, text in enumerate(value if isinstance(value, list) else [value]):
        p = cell.paragraphs[0] if i == 0 else cell.add_paragraph()
        p.paragraph_format.space_after = Pt(2)
        p.paragraph_format.space_before = Pt(0)
        r = p.add_run(text)
        r.font.size = Pt(size)
        r.bold = bold

def make_table(header, rows_by_section, widths, input_col=True):
    """ Rows end with the input cell: a string (accepted, green) or todo(text) (to review, yellow) """
    widths = [w*body/sum(widths) for w in widths]
    t = doc.add_table(rows=1, cols=len(header))
    t.style = 'Table Grid'
    t.alignment = WD_TABLE_ALIGNMENT.CENTER
    t.autofit = False
    for i, h in enumerate(header):
        fill_cell(t.rows[0].cells[i], h, bold=True)
        shade(t.rows[0].cells[i], 'D9E2F3')
    el = OxmlElement('w:tblHeader')
    el.set(qn('w:val'), 'true')
    t.rows[0]._tr.get_or_add_trPr().append(el)
    for title, note, rows in rows_by_section:
        if title:
            m = t.add_row().cells
            m = m[0].merge(m[-1])
            fill_cell(m, title + (f': {note}' if note else ''), size=9, bold=True)
            shade(m, 'EDEDED')
        for row in rows:
            assert len(row) == len(header), f'Row {row[0]} has {len(row)} cells, not {len(header)}'
            r = t.add_row()
            last = row[-1]
            for i, v in enumerate(row[:-1] + [last[1] if isinstance(last, tuple) else last]):
                fill_cell(r.cells[i], v, bold=(i == 0))
            if input_col:
                shade(r.cells[-1], 'FFF8DC' if isinstance(last, tuple) else 'E2EFDA') # Yellow: to review; green: accepted
    layout = OxmlElement('w:tblLayout')
    layout.set(qn('w:type'), 'fixed')
    t._tbl.tblPr.append(layout)
    for i, gc in enumerate(t._tbl.tblGrid.findall(qn('w:gridCol'))):
        gc.set(qn('w:w'), str(int(widths[i]*1440)))
    for row in t.rows:
        k = 0
        for tc in row._tr.findall(qn('w:tc')): # Merged cells span several grid columns
            span = tc.tcPr.find(qn('w:gridSpan')) if tc.tcPr is not None else None
            n = int(span.get(qn('w:val'))) if span is not None else 1
            w = tc.get_or_add_tcPr().get_or_add_tcW()
            w.type, w.w = 'dxa', int(sum(widths[k:k + n])*1440)
            k += n
    return t

def para(text, bold_lead=None):
    p = doc.add_paragraph()
    if bold_lead:
        p.add_run(bold_lead).bold = True
    p.add_run(text)
    return p

def bullets(items):
    for item in items:
        p = doc.add_paragraph(style='List Bullet')
        if isinstance(item, tuple):
            p.add_run(item[0]).bold = True
            p.add_run(item[1])
        else:
            p.add_run(item)

def equation(text):
    p = doc.add_paragraph()
    p.paragraph_format.left_indent = Inches(0.4)
    r = p.add_run(text)
    r.font.name = 'Cambria Math'
    r.font.size = Pt(10.5)

doc.add_paragraph(f'Treatment parameters for the recalibration ({version})', style='Title')
para('The parameters, calibration targets and open decisions for the planned recalibration with treatment outcomes. Retreatment outcomes are left out of this calibration (notes for later in retreatment_notes.md). '
     'Unnotified private-sector treatment is included as a simple adjustment (decision 13; private_sector_notes.md, with the evidence in claude_science/private_sector_review.md). deaths_on_treatment_note.md explains a constraint on deaths on treatment to check after recalibration. '
     'Please fill in the yellow cells of the "Your input" columns; green cells are rows you have already accepted. Earlier versions, with your comments, are in versions/.')
para('Current values are from exp 35 (death and loss to follow-up on treatment) and exp 32\'s calibrated posterior. Sources marked ✓ were checked by web search; the others were written from my background knowledge and still need checking (authors, years and values).')
doc.add_heading(f'Changes from {prev}', level=2)
bullets(changes)

doc.add_heading('Transitions from the start of a course', level=1)
doc.add_picture(fig_diagram, width=Inches(body))
para('A draft: the parameters are defined in the table, the outcomes in the equations below. (Script: make_tx_diagram.py.)')

doc.add_heading('Parameters', level=1)
make_table(pcols, params, pw)
doc.add_heading('Derived from the parameters', level=2)
bullets(derived)

doc.add_heading('Targets', level=1)
make_table(tcols, targets, tw)

doc.add_heading('Open decisions', level=1)
make_table(['#', 'Decision', 'Options', 'Suggestion', 'Your choice'], [(None, None, decisions)], [0.3, 1.5, 3.6, 2.8, 1.3])

doc.add_heading('Outcome equations', level=1)
para('A course is drawn at its start onto the cure track, with probability c (the cure-track share at the start date), or the fail track. Cure-track completers go to treated; fail-track completers relapse (σ) or fail (1 − σ). '
     'So completers are durably cured with probability c, relapse with (1 − c) × σ, and fail with (1 − c) × (1 − σ).')
equation('c = α × e')
para('A course has M phases of width τ = T/M (T the course length; here 3 phases of 2 months). Write c_cure = c and c_fail = 1 − c for the tracks\' shares. In phase k on track j, TB death (μ_jk), background death (b, the age-weighted rate of people starting treatment) and loss to follow-up (h) compete, with total exit rate:')
equation('λ_jk = μ_jk + b + h')
para('The share of the track still on treatment at the start of phase k, and the shares dying and lost, are:')
equation('S_jk = exp(−τ × (λ_j1 + … + λ_j,k−1)),   S_j1 = 1')
equation('d = Σ_j c_j Σ_k S_jk × (μ_jk + b) / λ_jk × (1 − exp(−λ_jk τ))')
equation('ℓ = Σ_j c_j Σ_k S_jk × h / λ_jk × (1 − exp(−λ_jk τ))')
para('TB death on treatment:')
equation('μ_cure,1 = μ_0,   μ_cure,k = 0 (k > 1);      μ_fail,1 = μ_0 + μ_f,   μ_fail,k = μ_f (k > 1)')
para('Given d, ℓ, c, μ_0 and b, the equations for d and ℓ are solved for μ_f and h (tbode4.solve_v12() and outcome_shares_v12(), exp 40).')
para('Starting treatment never raises a person\'s risk of TB death (decision 10). The track is drawn at the start, so the comparison is for someone whose track isn\'t known: in each phase k, the TB death hazard among people on treatment, averaged over the tracks, is at most sym_dead s(t) in the year the course starts:')
equation('m̄_k = [c S_cure,k μ_cure,k + (1 − c) S_fail,k μ_fail,k] ÷ [c S_cure,k + (1 − c) S_fail,k] ≤ s(t),   k = 1, 2, 3')
para('That is, with π_k = (1 − c) S_fail,k ÷ (c S_cure,k + (1 − c) S_fail,k) the fail track\'s share of those on treatment at the start of phase k (the conservative point: the share falls within a phase, as the fail track dies faster), and μ_f ≥ 0:')
equation('μ_0 + (1 − c) μ_f(t) ≤ s(t)   (phase 1);      π_k μ_f(t) ≤ s(t)   (k = 2, 3)')
para('A draw that breaks it, or needs μ_f < 0 (μ_0 alone gives more deaths than WHO\'s died share), gets zero likelihood. The fail track alone may die faster than untreated TB: the people treatment doesn\'t cure are taken to be disproportionately those who would die fastest anyway.')
para('Where people go: those lost on the cure track in phase k are cured with probability q_k, q(f) averaged over the phase, and then go on as cure-track completers (to treated). '
     'Those not cured, everyone lost on the fail track, and failures recorded as "treatment completed" (κ) return to symptomatic TB, where they start treatment again at the coverage rate. Failures recorded as failures (1 − κ) restart at once. '
     'Fail-track completers who relapse wait in relapsing, leaving at rate ln 2 ÷ half-life for symptomatic TB.')
equation('q(f) = [1 − expit(logit r − ψ ln f)] ÷ (1 − r),   q_k = (1/τ) ∫ q(t/T) dt over phase k')
para('WHO records as failed only fail-track completers who fail and are found to (1 − κ). Everyone else completing is a success, including fail-track completers who relapse, since relapses come after the cohort is closed. People cured after loss to follow-up are recorded as lost. '
     'With F the failures among completers:')
equation('F = (1 − σ) × (1 − c) × S_fail,M+1')
equation('recorded failure = (1 − κ) × F')
equation('success = 1 − d − ℓ − recorded failure')
para('κ is drawn from its prior. The hidden failures\' share of recorded successes, η, follows from it, and is compared with its target:')
equation('η = κ F ÷ success')
para('Since d and ℓ are matched exactly, the failure and η targets together give F ≈ recorded failure + η × success: all failures among completers. The relapse target, relapse within 12 months among true cures, then gives the relapses:')
equation('relapse_12 = σ (1 − c) S_fail,M+1 × (1 − 2^(−12 / half-life)) ÷ (c S_cure,M+1 + σ (1 − c) S_fail,M+1)')
para('Together they pin 1 − c (relapses plus failures, so α), σ (the relapse share) and κ. Background deaths in the 12 months after treatment are left out of relapse_12 (under 1%).')

para('The share of notified starts returning to TB, used for unnotified treatment\'s r_u: fail-track completers (relapses and failures, recorded or not) and people lost and not cured, with ℓ_cured the cure track\'s losses who are cured (q_k):')
equation('r_n = (1 − c) S_fail,M+1 + ℓ − ℓ_cured,   ℓ_cured = c Σ_k S_cure,k × h q_k / λ_cure,k × (1 − exp(−λ_cure,k τ))')

doc.add_heading('Unnotified private treatment and over-detection', level=1)
para('People with symptomatic TB start notified treatment at θ(t) = −ln(1 − cov(t)). They start unnotified private treatment at a multiple of it, so that there are P(t) unnotified courses per notification (decision 13):')
equation('P(t) = [u(t) ÷ (1 − u(t))] × τ(f) ÷ 0.45,   τ(f) = 1 − x_u f,   unnotified start rate = P(t) (1 + od(t)) θ(t)')
para('u(t) is u_pre to 2015, linear to u_2019 (2019) and u_2024 (2024), constant after; 0 before 1995, with θ. u_pre is set at the review\'s central true-TB share, 0.45; τ(f) replaces it (decision 14). An unnotified start returns to TB with probability r_u: the relapse share of notified courses starting that year, σ × (1 − c) S_fail,M+1, goes to relapsing_unnotified and returns to symptomatic TB at rate ln 2 ÷ half-life; the rest of r_u stays in symptomatic TB, previously treated. The others are cured at once (to treated):')
equation('r_u(t) = r_n(t) + ζ (1 − r_n(t))')
para('Over-detection by sector (decision 14), with x_k the clinically diagnosed share of the sector\'s notifications and s(t) the private share of notifications:')
equation('od_k = x_k f ÷ (1 − x_k f),   k = pub, priv')
equation('1 ÷ (1 + od(t)) = (1 − s(t)) ÷ (1 + od_pub) + s(t) ÷ (1 + od_priv),   notifications = (1 + od(t)) × notified starts')
para('s(t) is a logistic curve starting at zero when notification became mandatory (t_s = 2012.35), fitted to the review\'s yearly series (K = 0.330, r = 0.595 per year, t_0 = 2016.3):')
equation('s(t) = K [L(t) − L(t_s)] ÷ [1 − L(t_s)] for t ≥ t_s, 0 before,   L(t) = 1 ÷ (1 + exp(−r (t − t_0)))')

doc.add_heading('Previously treated share of notifications', level=1)
para('In WHO\'s variable names (India, one year). WHO doesn\'t split other previously treated cases (ret_nrel: after failure, after loss to follow-up, previous outcome unknown) by form, so they are scaled to pulmonary by the extrapulmonary share of relapses, e:')
equation('e = ret_rel_ep ÷ (ret_rel_labconf + ret_rel_clindx + ret_rel_ep)')
equation('ret_nrel_pulm = ret_nrel × (1 − e)')
equation('share = (ret_rel_labconf + ret_rel_clindx + ret_nrel_pulm) ÷ (new_labconf + new_clindx + ret_rel_labconf + ret_rel_clindx + ret_nrel_pulm)')
para('In 2019: e = 3,862 ÷ 71,540 = 0.054; ret_nrel_pulm = 242,492 × 0.946 = 229,402; share = 297,080 ÷ 1,911,812 = 15.5%. '
     'The denominator is Prev_to_Notif\'s pulmonary notifications (new_labconf + new_clindx + ret_rel_labconf + ret_rel_clindx) plus ret_nrel_pulm, which is also Prev_to_Notif\'s denominator under decision 9: 1,911,812 in 2019, 13.6% above the 1,682,410 new and relapse cases alone.')

doc.add_heading('Partial benefit after loss to follow-up', level=1)
doc.add_picture(fig_qf, width=Inches(6.5))
para('q(f), the chance of cure after loss to follow-up relative to completing, for the slope ψ across its prior (shaded: 95% interval, 1.9 to 3.1), with Ryckman et al. 2024\'s piecewise-linear curve for comparison. '
     'The steps are what the model applies at ψ = 2.5, q averaged over each 2-month phase: someone lost in months 0–2 is cured with probability 0.22 of a completer\'s, in months 2–4 0.79, and in months 4–6 0.97. (Script: make_qf_figure.py.)')

doc.save(out)
print('saved', out)
