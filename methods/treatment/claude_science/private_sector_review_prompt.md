# Prompt for Claude Science: private-sector TB treatment in India

*Drafted December 2026 for a literature review to inform whether to add unnotified private-sector treatment to the model ([private_sector_notes.md](../private_sector_notes.md)). The model-side numbers it refers to are from exp 41's `private_sector_check.py`.*

---

I'm calibrating a compartmental TB transmission model for India. I need a literature review to help decide whether unnotified private-sector treatment is worth adding to the model. Please produce an evidence summary in Markdown and an extraction table as CSV, with one row per source and estimate.

**Background.** In the model, everyone treated is notified, and treatment outcomes follow WHO's public-programme cohort data. The model then underpredicts the previously treated share of notified TB cases. It gives about 10–12.5%, against WHO's 15.5% for pulmonary cases in India in 2019. Within the evidence on relapse after public-sector treatment, too few treated people return to TB to make up the difference.

One possible explanation is a large pool of private-sector courses with poorer outcomes. They aren't notified, and the people whose treatment fails, who are lost to follow-up or who relapse later turn up as previously treated notifications. As a first-order check, the share would rise by about P × r × g. Here P is unnotified private courses per notified course, r is the fraction of private courses after which the person returns to TB disease, and g is the fraction of those returns later notified. I'll get g from the model. I need evidence on P and r, and on the questions below.

**Questions, in order of priority:**

1. **P: how many people are treated for TB in India's private sector without being notified?** Give estimates for each year you can find, 2010–2024, with 2019 the key year. I need both the number and the ratio to total notifications (in 2019, about 2.40 million, of which about 0.68 million were private notifications).
   - Include drug-sales estimates (Arinaminpathy et al. 2016, Lancet Infect Dis; the 2019 BMC Infect Dis update; IQVIA reports), India TB Report estimates of "missing" or under-reported cases, the patient-pathway analyses, and inventory studies of under-reporting.
   - State whether each estimate counts patients, treatment episodes or patient-months, and how any conversion was made. Note any double counting with notified private cases.
2. **r: what are treatment outcomes in India's private sector?** Give each outcome as a share of people starting treatment: completion, loss to follow-up, failure, death on treatment, and recurrence or relapse after treatment (with follow-up length and definition).
   - Separate unnotified or unsupported private care from notified or supported private care. Examples of the latter are the PPIA programmes in Mumbai and Patna (case fatality and recurrence cohorts), and JEET. Include the evidence on prescribing quality (Udwadia et al. 2010, Das et al. 2015) where it bears on outcomes.
   - Where possible, give the fraction who return to TB disease within about 2 years. Explain how you combine failure, loss to follow-up before cure and relapse into that fraction.
   - Compare with public-sector programme outcomes in the same studies where available.
3. **Does India's "previously treated" category in notifications include treatment received in the private sector?**
   - How is treatment history recorded in Ni-kshay and on the programme's forms: is it self-reported, and does it count any past anti-TB treatment?
   - Is there evidence that people misreport a past private course, or that it goes unrecorded?
   - Is there any breakdown of previously treated notifications by the sector of the previous course?
4. **Supporting data, if readily found:**
   - The previously treated share among private-sector notifications against public-sector ones.
   - From India's national TB prevalence survey (2019–2021), the share of prevalent cases reporting previous treatment, and anything on the sector where they were treated.
   - Prescribing of non-standard or shorter regimens in the private sector over time.
5. **Lower priority:** treatment before India's DOTS programme (before about 1995–2005). Cover its scale, its outcomes (cure, failure, default) and how long previously treated people from that era would still appear among cases in 2019. This is a second candidate explanation. Keep it brief.

**What I need from you:**

- For each quantity (P by year, r, and the definitions in question 3), suggest a central value and a plausible range for a prior. Explain the reasoning, and flag where the evidence is thin or conflicting.
- Verify every source and number against the original paper or report. Mark anything you couldn't check as unverified. Don't fill gaps from memory.
- Give the exact source (author, year, journal or report, table or page) for each number.
- Note any limitations that would bias P or r for the use above, such as urban-only cohorts, survivorship in retrospective cohorts, or episodes against patients.
- Keep the summary concise: a short answer to each question first, then the evidence. Put per-study details in the CSV, with columns for study, setting, years, design, population, measure, value, denominator, definition, location in the source, access (full text or abstract only) and caveats.
