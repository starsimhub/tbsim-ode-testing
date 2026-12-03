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
version = 'v9'
prev = 'v8'
na = '—'
body = 9.5 # Usable page width, inches

def todo(text=''):
    """ An input cell still to review (yellow), keeping the user's comment if any """
    return ('todo', text)

trial_arms = 'Control arms of phase 3 trials, which report failures and relapses separately: REMoxTB (Gillespie et al. 2014), RIFAQUIN (Jindani et al. 2014), Study 31/A5349 (Dorman et al. 2021).'
posterior = 'exp 32: median (95% interval), IMIS seed 1 / seed 2'

# Parameters table: every row ends with the "Your input" cell (text: accepted, green; todo(): to review, yellow)
pcols = ['Symbol', 'Name', 'Description', 'Period', 'Type', 'Value or prior', 'Suggested sources', 'Notes', 'Your input']
pw = [0.6, 0.95, 1.45, 0.8, 0.75, 1.15, 1.4, 1.75, 1.0]

params = []
params.append(('A. Calibrated', 'a prior, sampled in each draw. All to be recalibrated; values from exp 32 are its posterior.', [
    ['σ', 'Relapse share of non-durable outcomes', 'Among people who complete the fail track, the share who relapse; the rest fail.',
     'All years', 'Calibrated', 'U(0.5, 0.9)',
     [trial_arms, 'Fox, Ellard & Mitchison 1999 (IJTLD): BMRC trials.'],
     ['Relapses probably outnumber failures among completers in trials (to check).',
      'Informed, with α, by the relapse targets.',
      'Constant, so a course\'s outcome is fixed by its start.'],
     'Agreed on v6: the prior is reasonable; revisit the evidence if it needs narrowing.'],
    ['α', 'Adherence factor', 'Scales the trial efficacy e for people who complete the daily regimen: the cure-track share is α × e. A regimen that is easier to adhere to raises α, which lowers both failures and relapses.',
     '1995 on (one value)', 'Calibrated', 'U(0.6, 0.95)',
     'Imperial et al. 2018 (Nat Med): outcomes by doses missed, in pooled phase 3 trials.',
     ['Identified by the relapse targets, the failure target and κ\'s prior together.',
      'A low α means many relapses unless σ is low: at α = 0.6 and σ = 0.75, 32% of completers relapse on the daily regimen. The relapse targets rule such draws out.',
      'In practice the data pin α near 0.9 or above (e = 0.95). If the daily target is near TB Aftermath\'s 7% within 18 months, it can\'t be reached, with recorded failure of 0.5%, at α below about 0.9: a lower α leaves more completers with a non-durable outcome than relapses and failures together allow, whatever σ and κ (failures recorded as completed show up as recurrences in the studies\' follow-up).',
      'So poorer adherence outside trials shows up mainly as loss to follow-up (ℓ, from data), not as α.',
      'A lower α eases the deaths rule (μ_0).'],
     'Your prior on v6: U(0.6, 0.95).'],
    ['κ', 'Failures recorded as completed', 'Share of fail-track completers who fail that WHO\'s data record as "treatment completed" (a success), because no test showed failure.',
     '1995 on (one value)', 'Calibrated', 'Suggested: a prior built from data, κ = 1 − b × t × s, with b the bacteriologically confirmed share, t the share tested at the end and s the test\'s sensitivity for failure, each with its own range. Otherwise U(0.2, 0.9).',
     ['India TB Reports: share of new cases bacteriologically confirmed; share with an end-of-treatment follow-up test.',
      'Studies of culture at the end of treatment among patients recorded as completed (Indian cohorts).'],
     ['A prior from data matters: the failure target pins only (1 − κ) × (1 − σ) × (1 − c), so κ is what separates α from recorded failure.',
      'Rough check against recorded failure in 2023 (0.5%): at α = 1 and σ = 0.75, κ ≈ 0.57; at α = 0.9, κ ≈ 0.85. A lower α needs a higher κ.',
      'Also affects dynamics: failures recorded as completed aren\'t known to need retreatment, so they return to symptomatic TB and are treated again at the coverage rate; recorded failures restart at once.'],
     todo('Suggest some further lit review on this one. We will likely need to constrain beyond 0.2 to 0.9. I need to review further – keep yellow with this comment in.')],
    ['q(f)', 'Partial benefit after loss to follow-up', 'Chance that someone on the cure track lost after completing a fraction f of the course is cured, relative to completing it.',
     'All years', 'Calibrated (prior to set)', 'Suggested q(f) = f^a, a ~ U(0.3, 1). Exp 35\'s placeholder: q(f) = f.',
     ['Truncated-regimen trials: BMRC 2-, 3- and 4-month regimens (Fox, Ellard & Mitchison 1999).',
      'Failed 4-month trials (REMoxTB, OFLOTUB, RIFAQUIN): relapse at f ≈ 2/3.',
      'Chang et al. (Hong Kong): relapse by doses taken.'],
     ['Figure at the end.',
      'Those cured go on as cure-track completers (to treated), but WHO\'s data record them as lost, not as successes.',
      'Those not cured, and everyone lost from the fail track, return to symptomatic TB and are treated again at the coverage rate.'],
     todo('Take this from Pan work. Keep yellow with this comment in.')],
    ['μ_0', 'Early-death hazard', 'TB death hazard in the first phase (2 months) on both tracks, per year: deaths the regimen can\'t prevent. The cure track has no TB death after month 2; on the fail track, μ_f adds to μ_0 in phase 1 and continues after it.',
     'All years', 'Calibrated', 'μ_0 = u × sym_dead_2024, u ~ U(0, 1)',
     ['Waitt & Squire 2011 (IJTLD): deaths during and after treatment.', 'Indian cohort studies of when deaths on treatment happen.'],
     ['Rule: treatment never raises the risk of death, in any phase. No TB death hazard on treatment exceeds sym_dead: μ_0 ≤ sym_dead(t) on both tracks, and μ_0 + μ_f(t) ≤ sym_dead(t) on the fail track.',
      'A fixed hazard, not a multiple of each year\'s sym_dead. sym_dead falls to its 2024 value and stays there, so the prior keeps μ_0 ≤ sym_dead in every year.',
      'Draws are rejected (zero likelihood) where, in any year, μ_f < 0 (μ_0 too high for WHO\'s died share) or μ_0 + μ_f > sym_dead (too low).',
      'Expect the rule to bind from 2024 on: at exp 32\'s posterior, 66% of draws break it at α = 1, 32% at α = 0.9 (deaths_on_treatment_note.md).'],
     'Your choices on v5: a fixed hazard, cure-track TB deaths in months 0–2 only, and no hazard on treatment above sym_dead.'],
    ['cov(t)', 'Annual treatment coverage', 'Share of people with symptomatic TB starting treatment within a year (rate −ln(1 − cov)). Every course in the model is notified.',
     '2010', 'Calibrated', f'Prior on the fraction of the 2024 value U(0, 1). {posterior}: 0.87 (0.54–0.99) / 0.80 (0.46–0.98); coverage ≈ 0.50 / 0.49.', na,
     'Linear between knots, constant after 2024. Other shapes over time: a later experiment.', 'Accepted in v1 (to recalibrate).'],
    ['cov(t)', 'Annual treatment coverage', 'As above.', '2024', 'Calibrated', f'U(0.50, 0.95). {posterior}: 0.57 (0.51–0.65) / 0.61 (0.53–0.71).', na, 'As above.', 'Accepted in v1 (to recalibrate).'],
    ['over_detection', 'Over-detection of notifications', 'Clinically diagnosed notifications without TB: reported notifications = (1 + over_detection) × treatment starts.',
     '1995 on', 'Calibrated', f'U(0, 0.20). {posterior}: 0.12 (0.05–0.18) / 0.14 (0.06–0.19).', na,
     'The upper bound is the share of notifications clinically diagnosed.', 'Accepted in v1 (kept as is).'],
]))

params.append(('B. Solved in each draw', 'no prior: solved from the draw\'s other parameters so that the model gives WHO\'s died and lost shares exactly (targets, section A).', [
    ['h(t)', 'Loss-to-follow-up hazard', 'Rate of loss to follow-up, both tracks and every phase.',
     '1995–1999 / 2003 / 2014 / 2023 on', 'Solved from ℓ(t)', 'About 0.44 / 0.15 / 0.12 / 0.04 per year (exp 35\'s, adjusted to the unscaled 1999 and 2003 lost shares)', na,
     'Solved so that each course gives the lost share exactly; values change little between draws. Knots as for ℓ(t).', 'Accepted in v1.'],
    ['μ_f(t)', 'Excess death hazard on the fail track', 'TB death rate on the fail track in every phase, added to the early deaths (μ_0) in phase 1; replaces sym_dead on treatment.',
     '1995 on', 'Solved from d(t)', 'Exp 35: median 0.20 per year (1995), 0.21 (2023), without early deaths on the fail track', na,
     ['Solved so that each course gives the died share exactly. Moves with α and μ_0 in each draw.',
      'Must satisfy 0 ≤ μ_f ≤ sym_dead − μ_0 in every year (the deaths rule; see μ_0).',
      'Solved at the knots of ℓ(t) and 2024 (sym_dead\'s last knot), linear between. Between these years both μ_0 + μ_f and sym_dead are linear, so checking the rule at them is enough.',
      'The fail track is small (1 − c, about 5–10% of starts at α = 1), so most deaths on treatment must be early deaths: μ_f is large unless μ_0 is near its upper bound.',
      'A small code change: carve_out() takes μ_f the same in every phase, and needs the phase-1 early-death term on the fail track.'],
     'Accepted in v1; early deaths on the fail track added from your comment on v4.'],
]))

params.append(('C. Fixed', 'CONVENTIONS.md 9.', [
    ['cov(t)', 'Annual treatment coverage', 'As above.', 'End of 1994', 'Fixed', '0 (tb_LAI_TPT)', na,
     'To revisit later: treatment existed before 1995 (the National TB Programme from 1962), with low coverage and effectiveness.', 'Accepted in v1 (flagged to revisit).'],
    ['e', 'Trial efficacy: durable cure', 'Chance that someone who completes the daily regimen, taking every dose, is durably cured: neither fails nor relapses during a trial\'s follow-up.',
     'All years', 'Fixed for now', '0.95 (your input)', [trial_arms],
     ['To be replaced by a narrow distribution from trials\' per-protocol unfavourable outcomes (failure and relapse together).',
      'Trials miss relapses after their follow-up (typically 12–24 months from the start), so e is slightly optimistic; calibrating α absorbs this.'],
     'Accepted in v1 (your value, 0.95), as durable cure after v3.'],
    ['T', 'Course length', 'Fixed course.', 'All years', 'Fixed', '6 months (regimen definition)', na, na, 'Accepted in v1.'],
    ['w', 'Phase width', 'Course split into phases of fixed width (M = T/w), for hazards and partial benefit by phase.', 'All years', 'Fixed', '2 months, 3 phases (exp 35)', na, na, 'Accepted in v1.'],
    ['dur_relapse_tx', 'Mean time from cure to relapse', 'Exponential delay in relapsing.', 'All years', 'Fixed', '1.5 years (tb_LAI_TPT)', na,
     'People waiting to relapse can\'t be reinfected (CONVENTIONS.md 9).', 'Accepted in v1.'],
    ['b', 'Background death on treatment', 'Deaths from other causes: WPP\'s rate by age and sex, as in every state.', 'All years', 'Fixed (data)', 'WPP India (CONVENTIONS.md 10)', na,
     'Counted within the died share d(t), with TB deaths.', 'Accepted in v1.'],
    ['tx_from', 'States treatment starts from', 'Which states can start a course.', 'All years', 'Fixed', 'Symptomatic TB only (exp 35)', na, na, 'Accepted in v1.'],
]))

derived = [
    ('Cure-track share c: ', 'c = α × e, the same in every year: treatment parameters represent the daily regimen, and the 2017 switch from the thrice-weekly regimen is not modelled '
     '(treatment/claude_science/india_daily_regimen_switch_decision.md). It is the share of starts who are durably cured if they complete the course, drawn when each course starts. It replaces exp 32\'s calibrated efficacy.'),
    ('Completers\' outcomes: ', 'durably cured c, relapse (1 − c) × σ, fail (1 − c) × (1 − σ). The relapse share is the counterpart of exp 32\'s p_relapse '
     '(0.065 (0.030–0.092) / 0.073 (0.047–0.095)). At σ = 0.75 it is 3.8% at α = 1 and 11% at α = 0.9: the relapse target decides how low α can go.'),
    ('Cure after loss to follow-up: ', 'q_k = q(f_k), at the midpoint of phase k (f_k = 1/6, 1/2, 5/6).'),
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
    ['Recorded failure', 'Share of evaluated starts recorded by WHO as treatment failed.', '2019–2023 (one target: the mean)', '0.54%', 'WHO outcome data (exp 35)', 'Likelihood (form to set)',
     ['Model counterpart: (1 − κ) × (1 − σ) × (1 − c) × the fail track\'s share still on treatment at the end (equations), in courses started over 2019–2023.',
      'Takes the place of a success target. Success, died, lost and failed add up to 1, and died and lost are matched exactly, so success and failure carry the same information. Failure is the quantity it constrains.',
      'One value, not a series: the treatment parameters are constant (the daily regimen), so the model\'s recorded failure changes over time only through loss to follow-up. The daily-regimen years only (0.63%, 0.55%, 0.52%, 0.50%, 0.51%). Earlier recorded failure was higher (1.4% in 2005, 1.1% in 2014), probably through recording and programme practice, since trials show no difference in failure between the regimens.'],
     'Your choice on v9: one daily-era value (2019–2023 mean), not a time series.'],
    ['Relapse', 'Recurrence among patients recorded as cured or completed, within a study\'s follow-up, on the daily regimen or scaled to it.', 'Daily regimen (2017 on)', 'To set: one pooled value', 'Indian cohort studies',
     'Likelihood: wide log-Normal',
     ['Sources to check: TB Aftermath (Pune; your suggestion): about 1,076 adults who completed treatment at public TB units, followed 18 months after completion; 7% had recurrent TB, at a median of under 6 months (Lancet Global Health, 2026; from a web search, not yet read). Pooled Pune and Chennai cohorts (Front Tuberc 2024): recurrence 8.2 per 100 person-years on daily treatment (11/181), 8.4 on thrice-weekly (82/976). Velayutham 2018 (thrice-weekly era): 13% recurrence within 12 months (158/1,210).',
      'Thrice-weekly-era values are scaled to the daily regimen: divided by a relapse ratio with prior range 1.0–1.9 (trials: 1.88; the Indian cohorts: about 1.0). From the decision note on the 2017 switch.',
      'Model counterpart, computed per draw as the studies measure it: recurrences within the follow-up ÷ everyone recorded as a success. Recurrences are relapses (fail-track completers × σ) occurring within the follow-up, 1 − exp(−follow-up ÷ dur_relapse_tx) of them (63% at 18 months), plus failures recorded as completed (κ), who are still ill and are found at follow-up.',
      'TB Aftermath\'s median time to recurrence (under 6 months) is shorter than dur_relapse_tx (1.5 years) suggests; failures recorded as completed may be part of the reason.',
      'Recurrences in the studies include reinfections: use the genotyped relapse share where reported; otherwise widen the target\'s uncertainty.',
      'One pooled value (your choice on v6).'],
     todo('Look at TB Aftermath. 1 pooled value – I will work on this.')],
]))
targets.append(('C. Unchanged', None, [
    ['Exp 32\'s targets', 'Burden, notifications, mortality and its trend, and progression (experiments/32_demography_calibration/README.md).', 'As exp 32', 'As exp 32', 'As exp 32', 'As exp 32',
     'Progression (ProgressionY1, ProgressionRatio) is computed exactly from the ODE (tbode4.progression_targets), as in exp 32; it doesn\'t involve treatment.',
     'Your choice on v6: as currently done.'],
]))
targets.append(('D. Possible targets', 'not yet in the model: both need symptomatic TB split by previous treatment (a "previously treated" copy of the TB states, for people who relapsed, failed, or were lost and not cured; the same split as retreatment outcomes need, retreatment_notes.md).', [
    ['Previously treated share of notifications', 'Share of notified cases with a previous course of TB treatment.', 'For example 2020, or 2021–2024', '14.1% (2020); 18.3% (2015), 8.4% (2024)',
     'WHO notifications: relapses (ret_rel) plus other previously treated (ret_nrel: after failure, after loss to follow-up, unknown history), ÷ all notifications', 'Likelihood (form to set)',
     ['Model counterpart: treatment starts by people with a previous course ÷ all starts.',
      'Constrains relapse, the return of failures and people lost to follow-up, and their share of notifications: parts of treatment the other targets barely inform. Would help separate α, σ and κ.',
      'Use the total previously treated share, not relapses alone: relapses fell from 14.7% (2015) to 6.4% (2018) while other previously treated more than doubled, which looks like a change in classification.',
      'Caveats: "unknown history" is counted as previously treated; WHO doesn\'t split ret_nrel by form, so the share can\'t be restricted to pulmonary TB as Prev_to_Notif is; the share falls steadily (18% to 8% over 2015–2024), so its year matters.'],
     todo()],
    ['Previously treated share of prevalent TB', 'Share of people with TB in the national prevalence survey who report previous TB treatment.', '2019–2021 (survey)', 'To check (survey report)',
     'India\'s national TB prevalence survey, 2019–2021', 'Likelihood: Binomial (survey counts)',
     ['Model counterpart: prevalent TB (15+, asymptomatic and symptomatic) among people with a previous course ÷ all prevalent TB, 1 January 2020.',
      'Complements the notifications share: it counts people not yet on treatment, so it informs relapse and the return to TB after failure or loss to follow-up without depending on who gets notified.',
      'Self-reported history: recall may miss short or private-sector courses.'],
     todo()],
]))

changes = [
    'R_tiw removed: treatment parameters represent the daily regimen in every year, and the 2017 switch from the thrice-weekly regimen is not modelled (your decision; rationale in treatment/claude_science/india_daily_regimen_switch_decision.md). The cure-track share is c = α × e throughout, with no ramp over 2017.',
    'The thrice-weekly relapse target is dropped. The one relapse target is for the daily regimen; thrice-weekly-era studies can enter it scaled by a relapse ratio of 1.0–1.9.',
    'μ_f is solved at fewer years (no regimen change to bracket), and the deaths-on-treatment check is rerun with one cure-track share.',
    'Two possible targets, not yet in the model: the previously treated share of notifications and of prevalent TB (targets, section D).',
    'Recorded failure is one target, the 2019–2023 mean (0.54%), not a series: with constant treatment parameters, the model can\'t produce its earlier fall, which is probably in recording rather than in what the model represents (your choice).',
]

decisions = [
    ['1', 'Likelihood for WHO\'s outcome shares (success, failed, died, lost add to 1)',
     ['(a) As now: died and lost matched exactly (μ_f and h solved); recorded failure the only target, Beta-binomial (overdispersed). This is the multinomial with died and lost fixed: given them, the remaining shares are success and failure only.',
      '(b) A Dirichlet-multinomial on all four shares in each target year; died and lost no longer matched exactly, so μ_f and h become calibrated (with priors) or are solved and clipped.',
      'Either way, an overdispersed form with an effective sample size: WHO\'s cohorts are about a million people a year, so a plain multinomial would fit these shares far more tightly than the burden targets, though their error is in reporting, not sampling.'],
     ['(a), and keep (b) in reserve for the deaths rule: if it rejects most draws, solve μ_f capped at the rule and let the died share\'s shortfall enter a likelihood. That is (b) for died alone, a soft version of the rule.']],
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
para('The parameters, calibration targets and open decisions for the planned recalibration with treatment outcomes. Retreatment outcomes and private-sector treatment are left out of this calibration; '
     'notes for later experiments are in retreatment_notes.md and private_sector_notes.md. deaths_on_treatment_note.md explains a constraint on deaths on treatment to check after recalibration. '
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
make_table(['#', 'Decision', 'Options', 'Suggestion', 'Your choice'], [(None, None, [d + [todo()] for d in decisions])], [0.3, 1.5, 3.6, 2.8, 1.3])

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
para('Given d, ℓ, c, μ_0 and b, the equations for d and ℓ are solved for μ_f and h (tbode4.outcome_shares() and carve_out(), with the early-death term added on the fail track).')
para('Treatment never raises the risk of death: no TB death hazard on treatment exceeds sym_dead, in any phase. With μ_0 = u × sym_dead_2024 (u in [0, 1]) the cure track satisfies this by construction; each draw must also satisfy, in every year a course starts:')
equation('0 ≤ μ_f(t) ≤ sym_dead(t) − μ_0')
para('A draw that doesn\'t has no solution and gets zero likelihood. The lower bound fails when μ_0 alone gives more deaths than WHO\'s died share; the upper bound when the cure track (deaths in months 0–2 only) and the small fail track together can\'t reach it.')
para('Where people go: those lost on the cure track in phase k are cured with probability q_k = q(f_k), at the phase\'s midpoint f_k, and then go on as cure-track completers (to treated). '
     'Those not cured, everyone lost on the fail track, and failures recorded as "treatment completed" (κ) return to symptomatic TB, where they start treatment again at the coverage rate. Failures recorded as failures (1 − κ) restart at once.')
para('WHO records as failed only fail-track completers who fail and are found to (1 − κ). Everyone else completing is a success, including fail-track completers who relapse, since relapses come after the cohort is closed. People cured after loss to follow-up are recorded as lost:')
equation('recorded failure = (1 − κ) × (1 − σ) × (1 − c) × S_fail,M+1')
equation('success = 1 − d − ℓ − recorded failure')
para('Since d and ℓ are matched exactly, the failure target constrains (1 − κ) × (1 − σ) × (1 − c): α through c, given κ and σ.')

doc.add_heading('Partial benefit after loss to follow-up: suggested shapes', level=1)
doc.add_picture(fig_qf, width=Inches(6.5))
para('q(f) = f^a for a across the suggested prior (0.3 to 1). The model applies q at the midpoint of each 2-month phase, so with a = 0.5 someone lost in months 0–2 is cured with probability 0.41 of a completer\'s, in months 2–4 0.71, and in months 4–6 0.91. (Script: make_qf_figure.py.)')

doc.save(out)
print('saved', out)
