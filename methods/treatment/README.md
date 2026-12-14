# Treatment methods

These files support the treatment model's recalibration: how a course of first-line TB treatment works in the model, which parameters are calibrated or fixed, which targets they're fitted to, and the evidence behind each.

## Start here: the treatment parameters document

**[treatment_parameters_v14.docx](treatment_parameters_v14.docx)** is the reference for the treatment design. It holds:

- **Parameters:** every treatment parameter, calibrated or fixed, with its prior or value, sources and notes.
- **Targets:** what the parameters are fitted to, with each target's likelihood.
- **Decisions:** the design choices, numbered (e.g. decision 10, the deaths rule), with the options considered and the choice made. Other documents in this repo cite them by number.

In its last column, green cells are agreed and yellow cells are still to review. The document is built by [make_treatment_parameters.py](make_treatment_parameters.py), with figures from [make_qf_figure.py](make_qf_figure.py) and [make_tx_diagram.py](make_tx_diagram.py), saved in [figures/](figures/). Edit the script, not the .docx, then rebuild from this folder:

```
uv run --no-project --with python-docx python make_treatment_parameters.py treatment_parameters_v14.docx figures/qf_shapes.png figures/tx_diagram.png
```

[versions/](versions/) keeps earlier versions (v1–v12), some with the user's comments. The experiments that build and check the design are [exp 40](../../experiments/40_treatment_v12_build/SUMMARY.md) (v12) and [exp 41](../../experiments/41_treatment_design_revisions/README.md) (v13).

## Notes on specific questions

| File | What it covers |
|---|---|
| [deaths_on_treatment_note.md](deaths_on_treatment_note.md) | The rule that starting treatment never raises a person's risk of TB death, and how it constrains the death hazards on treatment (decision 10). Check script: [check_deaths_on_treatment.py](check_deaths_on_treatment.py), with its output in `check_deaths_on_treatment.obj`. |
| [previously_treated_share_note.md](previously_treated_share_note.md) | Why the model can't fit both previously treated shares (of notifications and of prevalent TB), how that conflicts with the relapse target, and fixes to try (decision 11). |
| [private_sector_notes.md](private_sector_notes.md) | Unnotified private-sector treatment (a fudge factor: starts at a rate, outcome at once) and over-detection by sector: the reasoning, the data on over-detection by sector, and where the evidence review and the model differ (decisions 13–16). |
| [retreatment_notes.md](retreatment_notes.md) | Ideas for giving restarted courses their own outcomes, later. |
| [from_tess/](from_tess/) | The user's own notes: the approach to loss to follow-up. |

## Evidence reviews: [claude_science/](claude_science/)

Literature reviews written with Claude to set priors and targets. Each review's numbers feed the parameters document, which cites the review in its sources column. In the reviews, links written as `{{artifact:…}}` refer to the extraction tables in this folder.

| File | What it covers | Used for |
|---|---|---|
| [relapse_hidden_failure_summary.md](claude_science/relapse_hidden_failure_summary.md) | Relapse and hidden treatment failure after treatment in India: the share of recorded successes still culture-positive at the end of treatment (section 1); relapse by 12 months after true cure (2); relapse after 12 months and the eventual total (3); when relapses happen in the first year (4). | The hidden-failure target η, the relapse-by-12-months target, and the prior on relapse timing. |
| [recurrence_timing_extraction.csv](claude_science/recurrence_timing_extraction.csv) | Per study: setting, follow-up, counts and cumulative recurrence at 3–24 months, with definitions and caveats. | The source table for the relapse review. |
| [ltfu_partial_treatment_cure_note.md](claude_science/ltfu_partial_treatment_cure_note.md) | The chance of cure after loss to follow-up, by the fraction of the course completed: the sources behind Ryckman et al. 2024's curve, re-read, and a revised curve based on a meta-regression of relapse on treatment duration. | q(f) and its slope ψ. |
| [ltfu_cure_curve_interactive.html](claude_science/ltfu_cure_curve_interactive.html) | An interactive plot of the existing and proposed curves against the trial arms. Open it in a browser. | Checking the review above. |
| [india_daily_regimen_switch_decision.md](claude_science/india_daily_regimen_switch_decision.md) | Whether to model India's 2017 switch from thrice-weekly to daily treatment. Decided not to: parameters are constant and represent the daily regimen. | Treating outcomes as constant over time. |
| [private_sector_review.md](claude_science/private_sector_review.md) | Unnotified private-sector treatment in India: how much (from drug sales, by year), its outcomes, whether private courses are recorded as previous treatment, and the hand calculations of its effect on the previously treated share. Some numbers are the review's own calculations, not values in its CSV (listed in private_sector_notes.md); q_pub's central 0.75 is a placeholder. | Priors on u(t) and r_u (private_sector_notes.md). |
| [private_sector_extraction.csv](claude_science/private_sector_extraction.csv) | Per source and estimate (139 rows): setting, design, value, denominator, definition, location in the source, access and verification. | The source table for the private-sector review. |
| [private_sector_review_prompt.md](claude_science/private_sector_review_prompt.md) | The prompt for the private-sector review. | |
| [private_share_and_clinical_dx.md](claude_science/private_share_and_clinical_dx.md) | The private share of notifications in India, 2010–2024 (zero before mandatory notification in 2012; a smoothed series), and the clinically diagnosed share of pulmonary new and relapse notifications by sector (derived from all-forms sector data and WHO's national share). | s(t), x_pub and x_priv (decision 14). The review suggests calibrating x; it is fixed instead (private_sector_notes.md). |
| [private_share_and_clinical_dx_extraction.csv](claude_science/private_share_and_clinical_dx_extraction.csv) | Per source and year (120 rows): extracted counts and shares, with table and page. | The source table for the review above. |
| [x_pub_x_priv_derived.csv](claude_science/x_pub_x_priv_derived.csv) | By year: the suggested s, WHO's national clinically diagnosed share, and the derived x_pub and x_priv with ranges. | |
| [s_suggested_smoothed.png](claude_science/s_suggested_smoothed.png) | The two sources' s by year and the smoothed curve. | |
| [intermittent_vs_daily_extraction.csv](claude_science/intermittent_vs_daily_extraction.csv) | Trials and programme comparisons of thrice-weekly against daily dosing: relapse, failure and other outcomes. | The source table for the regimen decision. |
