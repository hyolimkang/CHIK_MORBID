# FINAL_REVISION_CHECKLIST: revised primary analysis (84-day mortality endpoint)

- **Output directory:** `03_Output/primary_analysis_v2_84d/`.
- **Preserved unchanged:** the validated outputs in `03_Output/primary_models_H2_H0_final/`, `03_Output/primary_models_H2_H0_revision1/`, `03_Output/tables/` and `03_Output/figures/` (verified by script 78).
- **Last updated:** 2026-12-01.
- **Status: Checkpoint 3 approved (2026-12-01); final revision committed** on branch `revision-84d-interim-checkpoints`. See `../interim_checkpoint_review/CHECKPOINT_3_REPORT.md`.

Status key: ✅ done and validated · ⏸ awaiting approval · ➖ not done by design

**Validation overall:** `VALIDATION_RESULTS.csv`, 286/286 checks pass.

| Script | Checks |
|---|---|
| 72 | 33 |
| 73 | 21 |
| 74 | 24 |
| 75 | 10 |
| 76 | 17 |
| 77 | 19 |
| 78 | 66 |
| Regression tests | 9 |
| Timing audits 66 / 70 | 52 / 35 |

## Phase 1. Outcome definition and analytical cohorts

| Item | Status | Script | Output | Validation | Unresolved issues |
|---|---|---|---|---|---|
| 84-day mortality endpoint (`died_from_chik_84d`; `died_from_chik` preserved) | ✅ | `primary_models_functions.R`, 72 | `cohorts/1_1a` | 983,946 / 1,033; 16 late reclassified; 1 invalid excluded | — |
| Reconciliation with the timing audit | ✅ | 72 | `cohorts/1_1b` | identical except 3 EVOLUCAO 4 records (excluded by definition) | — |
| Administrative observation windows | ✅ | 72 | `cohorts/1_1c` | 0 records < 84 days (minimum 157) | — |
| Hospitalisation cohort unchanged | ✅ | 72, 78 | `cohorts/1_3a` | 776,072 / 25,363 | — |
| Flowchart (16 reclassified ≠ 1 excluded) | ✅ | 72 (reviewed; not rebuilt) | `figures/SuppFigure_Cohort_Flowchart_84d`; `supplementary/figures/SF_Cohort_Flowchart_84d` | attrition = cohorts (78) | — |
| Table 1 | ✅ | 72 (reviewed; not rebuilt) | `tables/Table1_REVISED_84d.*` | N, events and profiles = cohorts (78) | — |
| Profile and age-specific descriptives | ✅ | 72 | `cohorts/1_3a`, `1_3b` | partitions | — |

## Phase 2. Paediatric age groups and model adequacy

| Item | Status | Script | Output | Validation | Unresolved issues |
|---|---|---|---|---|---|
| Age × profile tables (six- and seven-group schemes) | ✅ | 73 | `age_groups/2_1b`, `2_1c` | partitions; exact nesting | — |
| NU_IDADE_N age validity | ✅ | 73 | `age_groups/2_1a` | exact decode; 100% birth-year consistency at ≥1 year | 2,645 records coded exactly 1 day (anomalous) |
| Final age groups: seven (D1) | ✅ | 74–78 | all outputs | — | — |
| Paediatric calibration | ✅ | 73, 74, 76 | `diagnostics/2_2*`, `2_3c`, `2_4*`; `supplementary/figures/SF_Model_Calibration_*` | log-age H0: paediatric χ² 4.0 (p = 0.91) | — |
| Infant HTN investigation | ✅ | 73 | `diagnostics/2_2d`–`2_2h` | 2_2f corrected (shares sum to 100) | — |
| Infant data quality (age bands and codes, geography, confirmation, seven-condition co-recording, missingness, birth year) | ✅ | 76 | `diagnostics/infant_data_quality/C0`–`C6`; ST7 | 421 infant HTN records = 4.84% of 8,696 eligible infants | No independent evidence to change the population; infants retained |
| H2 reused with original draws (D3) | ✅ | 74 | `diagnostics/2_3b` | reproduces canonical CIs < 1e-9 | — |
| Final mortality model H0, s(log(1 + age), k = 10) (D2) | ✅ | 74 | `models/` (git-ignored), `diagnostics/2_3a`–`2_3c` | AIC comparisons verified | k-check 0.90 (p = 0.01): k = 20 changes ≤ 0.6% (overall), ≤ 1.5% (displayed age cells) |
| Log-age k = 10 vs k = 20 calibration | ✅ | 76 | `diagnostics/2_4a`, `2_4b` | identical calibration; AIC 13,544 vs 13,545 | k = 10 retained |
| Draws, seeds, provenance | ✅ | 74, 78 | `estimates/coefficient_draws_mortality_84d.rds`; `MODEL_PROVENANCE.csv` | 18/18 model objects present locally | — |

## Phase 3. G-computation

| Item | Status | Script | Output | Validation | Unresolved issues |
|---|---|---|---|---|---|
| Overall marginal absolute risks, RRs and RDs | ✅ | 74 | `estimates/overall_marginal_*` | CIs = draw quantiles (78) | — |
| Age-specific estimates (seven groups) | ✅ | 74 | `estimates/age_specific_marginal_estimates.csv` | CIs = draw quantiles (78) | — |
| Within-count contrasts (pointwise + Bonferroni; RR CIs corrected) | ✅ | 74, 76 | `estimates/within_count_marginal_RDs.csv` | RR CIs = paired-draw quantiles; non-degenerate | Mortality DM vs HTN simultaneous limit ≈ 0 (within Monte Carlo error) |
| Identities (point and every draw), RR/RD, probabilities | ✅ | 74, 78 | `validation/74_*`, `78_*` | < 1e-12 | — |
| Draw adequacy (order-statistic bounds; 20,000-draw extension without refit) | ✅ | 76 | `diagnostics/draw_adequacy/` | limits change ≤ 3.1% (pointwise), ≤ 5.2% (simultaneous) of CI width | 4,000 draws retained |

## Phase 4. Sensitivity analyses

| Item | Status | Script | Output | Validation | Unresolved issues |
|---|---|---|---|---|---|
| 2 × 2 endpoint × age scale | ✅ | 75 | `sensitivity/mortality_2x2_*`; ST5 | original cell reproduces canonical CIs | — |
| Identical-cohort comparison | ✅ | 75 | `sensitivity/` (`M_unr_log_identical`) | rows identical | — |
| Mortality k = 20 and interaction models (log-age scale) | ✅ | 75 | ST4, `SF_Sensitivity_Overall_RR_Death84d` | identities | Interaction models: AIC −19 to −24; RRs vary by up to 42% (magnitude is model-dependent) |
| H2 on log(1 + age) | ✅ | 75 | ST4, `SF_Sensitivity_Overall_RR_Hospitalisation` | RR ≤ 3.5%; displayed cells ≤ 9.1% | H2 retained |
| Exclusion of ages coded exactly 1 day (both outcomes) | ✅ | 75 | ST4 | vs primary on the same target: ≤ 2.0% / ≤ 2.7% | — |
| Exclusion of infants (both outcomes; same ≥ 1-year target) | ✅ | 75 | ST4 | death +3.8 to +6.9%; hospitalisation +0.4 to +10.6% | — |
| Hospitalisation sensitivities of script 63 (unaffected) | ✅ | 63 | `primary_models_H2_H0_final/supplementary/` | unchanged | — |
| Model registry: fitting n vs target n | ✅ | 76, 78 | `sensitivity/sensitivity_model_registry.csv`, `MODEL_PROVENANCE.csv` | target n = target rows | — |
| 168-day endpoint | ➖ | — | — | — | Not performed (instruction) |

## Phase 5. Figures and tables

| Item | Status | Script | Output | Validation | Unresolved issues |
|---|---|---|---|---|---|
| Figure 1 (marginal RR forest + risk / RR / RD columns; one decimal place; death per 10,000; landscape 240 × 160 mm) | ✅ | 77 | `figures/Figure1_Marginal_Risk_RR_RD_FINAL.{pdf,png}` + plotted values + legend | = estimates; displayed text = rounded estimates (78) | — |
| Figure 2 (three panels, seven groups, None only at < 1 year) | ✅ | 77 | `figures/Figure2_Age_Specific_Marginal_Absolute_Risk_FINAL.*` | A/B identical axes and None; no provisional label | — |
| Figure 3 (within-count RDs, 84-day; one decimal; death per 10,000; landscape 240 × 110 mm) | ✅ | 77 | `figures/Figure3_Within_Count_Marginal_RD_FINAL.*` | RD = Figure 1 risk differences; displayed text = rounded RDs (78) | Legend: no multiplicity-adjusted claim for DM vs HTN |
| Supplementary tables ST1–ST7 (csv + docx) | ✅ | 77 | `supplementary/tables/` | = estimates (78) | — |
| Supplementary figures (flowchart, audits, calibration, age RRs, sensitivity) | ✅ | 72, 66, 70, 77 | `supplementary/figures/` | inspected; terminology/overlap/clipping fixed | — |
| Timing-audit figures corrected | ✅ | 66, 70 | audit `figures/` (tables byte-identical; hospitalisation audit moved to seven age groups) | 52/52, 35/35 | — |
| Table 2 removal | ✅ | 77 | `supplementary/Table2_to_Figure1_ST1_crosswalk.csv` | every column mapped | Remove from the manuscript set on approval |
| Legends (docx + md) | ✅ | 77 | `legends/` | present (78) | — |

## Phase 6. Terminology and manuscript consistency

| Item | Status | Script | Output | Validation | Unresolved issues |
|---|---|---|---|---|---|
| Consistent terminology | ✅ | 66, 70, 77 | figures and legends | checked | — |
| `MANUSCRIPT_UPDATE_SUMMARY.md` | ✅ | — | `MANUSCRIPT_UPDATE_SUMMARY.md` | values from the estimate files | Manuscript text itself not in the repository |

## Phase 7. Validation and reproducibility

| Item | Status | Script | Output | Validation | Unresolved issues |
|---|---|---|---|---|---|
| Independent final verification | ✅ | 78 | `validation/78_final_verification.csv` | 66/66 | — |
| Regression tests (name shadowing etc.) | ✅ | `tests/test_primary_models_functions.R` | — | 9/9 | — |
| `VALIDATION_RESULTS.csv`, `MODEL_PROVENANCE.csv` | ✅ | 78 | root | 286/286 | — |
| `FINAL_ANALYSIS_REPORT.md`, `CHECKPOINT_3_REPORT.md` | ✅ | — | root; `../interim_checkpoint_review/` | — | — |
| Corrections documented | ✅ | 76 | `corrections/` | before/after logs | Original validated within-count RR CIs were degenerate (file not modified) |
| Commit | ✅ | — | branch `revision-84d-interim-checkpoints` | — | Push and merge into `main` on request |

## Checkpoints

| Checkpoint | Status |
|---|---|
| 1. Cohorts, age groups, preliminary calibration | ✅ approved 2026-11-30 (D1–D5) |
| 2. Models, g-computation, sensitivity, validation | ✅ approved 2026-12, with corrections (all completed) |
| 3. Figures, tables, cross-output validation, before commit | ✅ approved 2026-12-01 (Figures 1–3 sized for landscape pages, larger text, one-decimal display with death per 10,000) |
