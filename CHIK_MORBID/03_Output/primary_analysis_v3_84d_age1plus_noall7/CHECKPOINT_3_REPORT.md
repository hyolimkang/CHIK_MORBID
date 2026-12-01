# Checkpoint 3: final figures, tables, supplementary materials and validation (v3)

**Status: approved 2026-12-01.** The proposed commit (section 7) was made and pushed to `revision-v3-age1plus-noall7`. No branch has been merged into `main`.

**Since Checkpoint 2 approval (2026-12-01):**
- Phases 5–7 were run from the existing validated models, coefficient draws and marginal estimates. No model was refitted, and no exploratory analysis was added.
- Table 1 was preserved, not regenerated, and verified independently.
- ≥ 60-year standardisation was deferred, as instructed.

**Read with this report:**
- `FINAL_ANALYSIS_REPORT_V3.md`: methods, results and limitations;
- `MANUSCRIPT_UPDATE_SUMMARY_V3.md`: section-by-section manuscript changes;
- `FINAL_REVISION_CHECKLIST_V3.md`: status of every task.

## 1. Main manuscript items (landscape, 240 mm wide; vector PDF + 600-dpi PNG; plotted-value CSV; legend in docx + md)

| Item | File | What was verified |
|---|---|---|
| **Figure 1** | `figures/Figure1_Marginal_Risk_RR_RD_v3` (240 × 160 mm) | Approved two-panel layout and typography. Columns: marginal absolute risk, RR and RD (95% CI), one decimal place; hospitalisation in % / pp, death per 10,000. Sparse marker on DM + CKD death (4 deaths). Plotted values and displayed text equal the estimates (scripts 98 and 99). |
| **Figure 2** | `figures/Figure2_Age_Specific_Marginal_Absolute_Risk_v3` (240 × 160 mm) | Approved three-panel layout; six age groups. A and B share axes and None estimates. None is shown in every group; other cells need ≥ 10 events and ≥ 10 non-events (32 hospitalisation, 17 mortality cells). Lines join adjacent displayed groups only. DM + CKD is never displayed. |
| **Figure 3** | `figures/Figure3_Within_Count_Marginal_RD_v3` (240 × 110 mm) | Every RD equals the Figure 1 risk difference. Pointwise intervals are plotted. The legend gives the Monte Carlo caveat for the death DM vs HTN simultaneous limit, and the pointwise-only, sparse caveat for hospitalisation DM + CKD vs DM + HTN. |
| **Table 1** | `tables/Table1_v3.{docx,png,csv}` (from 2026-12-01; preserved) | Counts, percentages, medians and IQRs equal the cohorts rebuilt independently by script 99 |
| **Flowchart (final)** | `figures/SuppFigure_Cohort_Flowchart_v3_FINAL` = `supplementary/figures/SF_Cohort_Flowchart_v3` | Separate late-death box removed; the 16 late deaths appear in the footnote. Data-quality exclusion box with overlap counted once. Counts equal `cohorts/1_3c`. |
| Study population paragraph | `tables/Study_population_paragraph_v3.md` | Built from the Table 1 values |

## 2. Supplementary materials (`supplementary/`, `legends/`; inventory `supplementary/SUPPLEMENTARY_INVENTORY_files.csv`)

**Tables** (csv; docx for display):

| Table | Content |
|---|---|
| ST1 | Overall marginal estimates with observed cases, events and crude risks |
| ST2 | Age-specific estimates (96 cells), support class, display flag |
| ST3 | Within-count RD / RR, pointwise and simultaneous |
| ST4 | All sensitivity analyses: overall RRs across 2 × 2, endpoint and specification, all-fourteen and non-core |
| ST5 | 2 × 2 decomposition; ST5b: age strata behind the DM + HTN + CKD change |
| ST6 | Model specifications, diagnostics, calibration (ST6a, ST6b) |
| ST7 | Data quality: recorded conditions by detailed age (infants); ST7b: all-seven, one-day code, outcome missingness, municipality concentration |
| **ST8** | **Support contributions: (a) share of each overall risk from adequately or poorly supported cells vs (b) share of the change after all-seven exclusion; ≥ 40-year target** |
| ST9 | Non-core completeness, Model B odds ratios, decomposition; all-fourteen reconciliation |
| ST10 | All-age descriptive severity including infants (historical v2 analysis; clearly separated from the primary analysis) |
| ST11 | Monte Carlo, 4,000 vs 20,000 draws |

**Figures:**
- **Cohort and data quality:** flowchart; SF_DQ1 (infant recording); SF_DQ2 (all-seven pattern).
- **Endpoint audits:** mortality timing audit, mortality timing by year, hospitalisation timing audit. These were produced on the v2 population; the note is in `legends/SF_Timing_Audits_v3_population_note.md`.
- **Model fit:** calibration; smooths; age curves and extrapolation.
- **Results:**
  - age-specific RRs, hospitalisation and death;
  - **SF_Support_Contribution_Overall_and_Change** (new; answers the request to distinguish the two contributions);
  - sensitivity forests, death and hospitalisation.

**Legends:** in `legends/` for all main and supplementary figures.

**Visual inspection:** every main figure, the flowchart, the data-quality figures, the support-contribution figure and the sensitivity forests were inspected. Fixes made during inspection:
- flowchart footnote wrapping;
- age order and facet-label overlap in the support figure;
- table label wrapping (earlier).

## 3. Contribution of sparse cells: overall risk vs change (ST8, SF_Support_Contribution)

| DM + HTN + CKD | Hospitalisation | Death |
|---|---|---|
| Share of the **overall** marginal risk from age groups without adequate support | 55% | 70% |
| Share of the **change** after all-seven exclusion (C → D) from such age groups | 70% (15–39 years alone: 47%) | 74% |
| RR, full v3 target → ≥ 40-year target | 5.72 → 6.09 | 22.1 → 21.6 |

**Why the two shares differ**
- **Hospitalisation:** the overall risk draws substantially on the adequately supported older groups. The *increase* after all-seven exclusion arises mainly in young, sparsely supported groups, through extrapolation of the H2 age curve.
- **Mortality:** the model has no interaction, so the increase is proportional across ages. Most mortality cells are sparse for every non-None profile.

## 4. Validation

**`VALIDATION_RESULTS.csv`: 311 / 311 checks pass.**

| Component | Checks passed |
|---|---|
| Scripts 90, 91, 92, 93 | 32, 46, 19, 27 |
| Scripts 94, 95, 96 | 28, 23, 17 |
| Table 1 script (97) | 22 |
| Figures and tables (98) | 23 |
| Independent verification (99) | 57 |
| Aggregate | 2 |
| Regression tests | 15 |

**Independent verification (script 99).** These checks use code separate from the analysis pipeline:
- **Flags:** the all-seven rule re-derived from the cleaned values; historical counts; the record-level file unchanged.
- **Cohorts:** rebuilt in base R. Restriction categories, 84-day classification, profiles, the 48 age × profile cells and all Table 1 values match.
- **Models:** fitting populations row by row; formulas; 4,000 draws regenerated from their seeds are identical.
- **Estimates:**
  - point estimates by an individual-level `predict()` path;
  - one draw × age × profile recomputed from its coefficient vector;
  - every overall, age-specific and contrast CI, pointwise and simultaneous, recomputed from the saved draws.
- **Figures and tables:** Figures 1–3 and ST1–ST3 against the estimates, including the displayed rounded text.
- **Sensitivity analyses:** 2 × 2 Scenario A equals the v2 published values; D equals v3; the decomposition multiplies out; all-fourteen removal counts; non-core sample identity; no Monte Carlo inference changes.
- **Preservation:** git status is clean for every earlier validated output and for `primary_models_functions.R`. The historical noncore-branch outputs are blob-identical to 82bb6db.
- **Regression tests:** v3 percentage and flag helpers (including the v3 scalar-denominator case), and the v2 within-count RR CI and shadowing detector.

**`MODEL_PROVENANCE.csv`:** 32 entries covering 28 distinct model objects. All are present locally (git-ignored), with formulas, fitting n and events, targets, draws and seeds, and the dataset and flag md5s.

**Entry point:** `run_all_v3.R` with checkpoint gates. The `phase5_7` block was re-run through it, and both scripts exited 0.

## 5. Manuscript update requirements

See `MANUSCRIPT_UPDATE_SUMMARY_V3.md`. The key points:
1. State that the primary analysis concerns ages ≥ 1 year without the all-seven pattern. Both restrictions were post hoc and data-quality-informed; flagged records are not proven erroneous; maternal immunity is not the justification.
2. **None** means no recorded DM, HTN or CKD; it does not mean no underlying condition.
3. Replace every v2 number with the v3 values.
4. Remove infant profile results from the main text.
5. Report rankings without definitive claims. Present the DM + HTN + CKD magnitude as dependent on data-quality handling and extrapolation.
6. Do not claim a multiplicity-adjusted difference for death DM vs HTN, and do not emphasise hospitalisation DM + CKD vs DM + HTN.
7. Describe the year covariate as calendar year of symptom onset (notification year when onset was missing).

## 6. Unresolved limitations (reported, not resolved)

1. **Post hoc restrictions:** the population is restricted to ages ≥ 1 year; flagged records are not verified individually.
2. **Rare-profile extrapolation:** DM + HTN + CKD and DM + CKD estimates rely substantially on poorly supported age groups.
3. **Model dependence:** mortality multimorbidity magnitudes under age × profile interaction (up to 49%); the hospitalisation profile ranking depends on the all-seven exclusion.
4. **Non-core co-recording:** the conditions are co-recorded with CKD profiles, and the peptic-ulcer odds ratio is implausible, suggesting residual recording artefacts.
5. **Hospitalisation age scale:** H2 misfits single years within 1–4 (H2 log-age is a sensitivity analysis; overall RRs change by ≤ 3.4%).
6. **Recorded mortality and outcome missingness:** hospitalisation 27.8%, mortality 8.4%.
7. **Monte Carlo:** two simultaneous limits sit at the Monte Carlo boundary.
8. **Timing audits:** shown on the v2 population.
9. **Raw data:** `CHIKBR25.csv.zip` is a re-packaged copy of the historical file (content identical).

## 7. Proposed commit (on approval)

| Will commit | Will NOT commit (git-ignored or excluded) |
|---|---|
| `02_Script/90`–`99`, `v3_functions.R`, `v3_flowchart.R`, `run_all_v3.R`, `tests/test_v3_functions.R` | Individual-level data (`01_Data/`), cohort cache (`03_Output/cache/`) |
| `03_Output/primary_analysis_v3_84d_age1plus_noall7/` aggregates: flags summaries, cohorts, data quality, diagnostics, estimates (including coefficient draws), sensitivity tables, figures, tables, supplementary, legends, validation, logs, reports, `CHECKPOINT_APPROVALS.csv` | `record_level/` (record-level flags); `models/*.rds`, `sensitivity/models/` (model objects contain individual-level model frames); `*_draws.rds` (standardised draws) |
| Historical noncore-branch aggregate outputs, restored read-only (`noncore_adjustment_sensitivity/`, `all_seven_yes_restricted_sensitivity/`, `all14_clinical_signs_sensitivity/`), so the v3 branch is self-contained | The pre-existing `03_relative_risk.R` modification and `ref/` |
| `.gitignore` additions for v3 | Merging any branch into `main` (only on your explicit approval) |

Commit messages will carry no Claude attribution, as before.
