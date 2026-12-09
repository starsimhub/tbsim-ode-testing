# Private-sector treatment: notes for a later experiment

The treatment recalibration ([treatment_parameters_v13.docx](treatment_parameters_v13.docx)) leaves private-sector treatment out: every course in the model is notified and follows the outcomes in that document. These notes keep the thinking so far for an experiment that adds unnotified private treatment. Symbols are those of the treatment parameters document (c the cure-track share, μ_f the fail track's death hazard, over_detection, cov(t) coverage).

## Could it explain the previously treated share?

The model gives about 10–12.5% of notifications previously treated where the treatment targets fit, against WHO's 15.5% (exp 41; [previously_treated_share_note.md](previously_treated_share_note.md)). With P unnotified courses per notified course and a fraction r_priv of them returning to TB, the share rises by about P × r_priv × g, with notifications held at the data, where g is the chance a return is notified again. From exp 41's runs at the draws meeting all three treatment targets (`private_sector_check.py`, 2015–2019), g = 0.62 (0.55–0.71), and public courses return 15% of starts to TB (10–22%; relapse 10%, hidden failure 3%, loss to follow-up not cured 2%, recorded failure 0.5%). Closing a gap of 3–6 points then needs P × r_priv ≈ 0.05–0.10, e.g. P = 0.4 with r_priv = 0.25. The evidence on P and r_priv is to be reviewed ([claude_science/private_sector_review_prompt.md](claude_science/private_sector_review_prompt.md)).

## Structure

Courses are notified or unnotified. An unnotified share u(t) of courses shrinks over time. Unnotified courses have the same loss to follow-up as notified ones, but outcomes scaled by a quality z, from those of notified courses (z = 0) to no benefit (z = 1).

| Symbol | Name | Description | Period | Suggested value or prior | Suggested sources | Notes |
|---|---|---|---|---|---|---|
| z | Quality of unnotified treatment | Scales unnotified courses' outcomes: cure-track share (1 − z) × c, death hazard moved toward sym_dead by z. Same loss to follow-up. | All years | Calibrated with a wide prior, or swept | Udwadia et al. 2010 (PLoS One); Das et al. 2015 (Lancet Infect Dis): private prescribing quality. India TB Reports: outcomes of notified private patients. | z = 1 is the same model as having no unnotified sector, except that people on a useless course would stop transmitting; leaving the sector out avoids that. |
| u(t) | Unnotified share of courses | Share of all courses not notified. | 1995–2014; 2024 | About 0.55 in 2014, held back to 1995; 0 in 2024 (your suggestion); linear between | Arinaminpathy et al. 2016 (Lancet Infect Dis): about 2.2 million private treatment episodes in 2014, from drug sales, against about 1.6 million notifications (to verify). Ni-kshay private notifications (India TB Reports). | Course length T is the same (6 months) for private courses. |

Sources were written from background knowledge and still need checking (authors, years and values).

## What leaving it out misses

- **Natural history absorbs it.** Whatever unnotified treatment really does to burden is attributed to TB death, self-cure and the duration of disease.
- **Private-sector engagement.** Notifying courses that were already happening looks like new treatment, overstating its impact.
- **The rise in notifications** is read as more treatment (below).

## Fitting notifications over time

Notifications rise in the data to 173 per 100,000 in 2024, while the model's peak around 2009 and fall (exp 32). Much of the rise is private notification. Without an unnotified sector (or with z = 1), every extra notified course is extra effective treatment, so fitting the rise would make burden fall faster: the same direction as the existing tension (mortality and prevalence already fall too fast). The rise can be fitted without speeding the decline only if unnotified treatment worked (z well below 1) and u fell, so that the extra notifications are mostly courses that were already happening. So notifications over time as a target belong with this experiment, not with the treatment recalibration, which keeps coverage calibrated to the 2020 notifications target.

## Notifications as a direct input

Treatment starts could instead be forced from the data: starts = notifications ÷ (1 + over_detection), i.e. a per-person rate of starts ÷ the model's symptomatic TB each step. This replaces the coverage knots with data and matches notifications exactly. But:

- It is a count per population, so the rate per person with symptomatic TB depends on the model's own prevalence. It runs out of people to treat where modelled prevalence is low, and needs a cap.
- Without effective unnotified treatment, it builds the rise in notifications in as new treatment, which forces the fast decline rather than testing it.
- Notifications must be defined as model starts are: the model counts every start, including restarts after failure, loss to follow-up and relapse, so the data series must include retreatment.
- The prevalence ÷ notifications target then constrains only prevalence.

**Suggestion:** add notifications over time as a target in this experiment, and consider forcing notified starts from the data then, with u and z calibrated.
