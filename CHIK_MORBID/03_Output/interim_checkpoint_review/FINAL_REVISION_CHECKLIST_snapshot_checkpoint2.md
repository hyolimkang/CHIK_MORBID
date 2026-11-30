# FINAL_REVISION_CHECKLIST (snapshot at Checkpoint 2, 2026-11-30)

> Snapshot copy. The live checklist is `03_Output/primary_analysis_v2_84d/FINAL_REVISION_CHECKLIST.md`; relative output paths refer to that folder.

Output directory: `03_Output/primary_analysis_v2_84d/`. The previously validated outputs (`03_Output/primary_models_H2_H0_final/`, `03_Output/primary_models_H2_H0_revision1/`, the timing audits) are preserved unchanged.
Last updated: 2026-11-30. **Current status: paused at Checkpoint 2** (see `../interim_checkpoint_review/CHECKPOINT_2_REPORT.md`; Checkpoint 1 approved 2026-11-30, D1–D5).

Status key: ✅ done and validated · ⏸ awaiting approval · ⬜ not started · ➖ not done by design

## Phase 1. Outcome definition and analytical cohorts

| Item | Status | Script | Output | Validation | Unresolved issues |
|---|---|---|---|---|---|
| 1.1 84-day mortality endpoint (`died_from_chik_84d`; original `died_from_chik` preserved) | ✅ | `primary_models_functions.R` (`pm_build_cohorts(extra=)`, `primary_models_v2`); `72_v2_cohorts_tables.R` | `cohorts/1_1a_outcome_classification_84d.csv` | 72: 13 checks (N 983,946; 1,033 events; 16 late; 1 invalid; day 0 retained; cured retained) | — |
| 1.1 Reconciliation with the mortality timing audit | ✅ | 72 | `cohorts/1_1b_reconciliation_with_timing_audit.csv` | 72: 3 checks | Audit D2 analysed 983,949 because it kept 3 EVOLUCAO 4 records as non-events. Resolved by applying the agreed definition (exclude all EVOLUCAO 4). |
| 1.1 Administrative observation windows | ✅ | 72 | `cohorts/1_1c_administrative_observation_windows.csv` | 0 records with < 84 days of potential follow-up (minimum 157 days) | — |
| 1.2 Hospitalisation cohort unchanged | ✅ | 72 | `cohorts/1_3a_profile_cases_events_nonevents.csv` | 776,072 / 25,363 | — |
| 1.3 Flowchart (late deaths reclassified ≠ excluded) | ✅ | 72 | `figures/SuppFigure_Cohort_Flowchart_84d.{pdf,png}`; `cohorts/1_3c_flowchart_attrition.csv` | 2 checks | — |
| 1.3 Table 1 | ✅ | 72 | `tables/Table1_REVISED_84d.{docx,png}`, `Table1_REVISED_84d_Values.csv` | 4 checks | — |
| 1.3 Profile cases/events/non-events | ✅ | 72 | `cohorts/1_3a_profile_cases_events_nonevents.csv` | sums checked | — |
| 1.3 Age-specific descriptives | ✅ | 72 | `cohorts/1_3b_age_group_descriptives.csv` | 6 partition checks | — |
| 1.3 Cohort validation report | ✅ | 72 | `validation/72_cohort_validation.csv` | 33/33 pass | — |

## Phase 2. Paediatric age stratification and model adequacy

| Item | Status | Script | Output | Validation | Unresolved issues |
|---|---|---|---|---|---|
| 2.1 Age × profile tables, six- and seven-group schemes, both cohorts | ✅ | `73_v2_age_groups_calibration.R` | `age_groups/2_1b_age_by_profile_support_A_B.csv`, `2_1c_support_summary_by_age_group.csv` | 4 partition checks + exact nesting | — |
| 2.1 Validity of NU_IDADE_N-decoded ages | ✅ | 73 | `age_groups/2_1a_age_code_validity.csv` | exact decode; 0 unparseable; 100% birth-year consistent at ≥1 year | 2,645 records coded "exactly 1 day" are implausible; sensitivity proposed (Phase 4) |
| 2.1 Why revision 1 chose 1–14 | ✅ | — | `../interim_checkpoint_review/CHECKPOINT_1_REPORT.md` §2 | — | — |
| 2.1 Final categorisation: seven groups (approved D1) | ✅ | `primary_models_functions.R` (`age_schemes$B`) | used in 74–75 | — | — |
| 2.2 Paediatric calibration (individual fitted risks) | ✅ | 73, 74 | `diagnostics/2_2a`–`2_2c`, `2_2i`, `2_3c`; `diagnostics/Preliminary_Paediatric_Calibration_and_Infant_HTN.{pdf,png}` | O = E overall per fit; final log-age H0 paediatric χ² 4.0 (p = 0.91) | — |
| 2.2 Infant HTN investigation | ✅ | 73 | `diagnostics/2_2d`–`2_2h` | refit-excluded rows check | D4 approved: None only at <1 in Figure 2; flagged in supplement |
| 2.3 Hospitalisation model (reuse H2 + original draws, approved D3) | ✅ | 74 | `diagnostics/2_3b_final_model_diagnostics.csv` | reproduces canonical CIs < 1e-9 | k-index 0.889 (p = 0.05), as originally |
| 2.3 Final mortality model: H0, s(log(1 + age), k = 10), 84-day endpoint (approved D2) | ✅ | 74 | `diagnostics/2_3a`–`2_3c`; `models/mortality_H0_84d_primary.rds` (git-ignored) | converged; vcov PD; AIC comparisons verified (identical cohorts, recomputed likelihoods) | k-index 0.903 (p = 0.01): see k = 20 sensitivity |
| 2.3 4,000 draws, seeds, model objects, provenance | ✅ | 74 | `estimates/coefficient_draws_mortality_84d.rds` (seed 7202); `models/model_provenance_primary_v2.csv` | draws × names checked | — |

## Phase 3. G-computation

| Item | Status | Script | Output | Validation | Unresolved issues |
|---|---|---|---|---|---|
| Overall marginal absolute risks, RRs and RDs (95% CI) | ✅ | 74 | `estimates/overall_marginal_risks.csv`, `overall_marginal_RR_RD.csv` | RR/RD identities < 1e-12 | — |
| Age-specific marginal estimates (seven groups) | ✅ | 74 | `estimates/age_specific_marginal_estimates.csv` | RR/RD identities < 1e-10 | — |
| Within-count contrasts (pointwise + Bonferroni) | ✅ | 74 | `estimates/within_count_marginal_RDs.csv` | RD = risk difference < 1e-10 | Mortality DM vs HTN simultaneous interval now just includes 0 |
| Identities: overall = weighted age-specific (point + every draw); RR/RD; probabilities | ✅ | 74 | `validation/74_*.csv` | 24/24 pass; max diff < 1e-12 | — |

## Phase 4. Sensitivity analyses

| Item | Status | Script | Output | Validation | Unresolved issues |
|---|---|---|---|---|---|
| 4.1 Endpoint × age-scale 2 × 2 (84-day/unrestricted × age/log-age; 4,000 draws each) | ✅ | 75 | `sensitivity/mortality_2x2_overall.csv`, `_RR_decomposition.csv`, `_age_specific.csv` | Original-H0 cell reproduces canonical CIs < 1e-9; identities < 1e-12 | — |
| 4.1 Identical-cohort comparison (exclude invalid record) | ✅ | 75 | `sensitivity/sensitivity_overall_estimates.csv` (`M_unr_log_identical`) | rows identical to the 84-day cohort (checked) | — |
| 4.2 Mortality sensitivities on the 84-day endpoint, log-age scale (k = 20, fs_global, fs_original) | ✅ | 75 | `sensitivity/sensitivity_summary.csv` | identities | Interaction models: ΔAIC −19 to −24, RR changes up to 42% (as in the original analysis); not adopted (D2) |
| 4.2 Hospitalisation sensitivities preserved (unaffected); H2 log-age added (D3) | ✅ | 63 (unchanged), 75 | `primary_models_H2_H0_final/supplementary/`; `sensitivity/` (`H_H2_log`) | H2 log-age: RR ≤ 3.5%, displayed cells ≤ 9% | Primary H2 retained |
| 4.2 Exclusion of ages coded as exactly 1 day (both outcomes) | ✅ | 75 | `sensitivity/` (`*_excl1day`) | vs primary on same target: ≤ 2.0% (death), ≤ 2.7% (hosp) | — |
| 4.2 Exclusion of infants < 1 year (both outcomes; same ≥ 1-year target) | ✅ | 75 | `sensitivity/` (`*_age1plus`) | RRs +3.8 to +6.9% (death), +0.4 to +10.6% (hosp); ordering unchanged | — |
| 4.2 168-day endpoint | ➖ | — | — | — | Lower priority; administrative truncation (timing audit) |

## Phase 5. Figures and tables

| Item | Status | Script | Output | Validation | Unresolved issues |
|---|---|---|---|---|---|
| Figure 1 (risk / RR / RD columns; 84-day death panel) | ⬜ | | | | |
| Figure 2 (three panels; final age groups; no provisional label) | ⬜ | | | | D4 |
| Figure 3 (within-count RDs, 84-day) | ⬜ | | | | |
| Supplementary: flowchart | ✅ | 72 | `figures/SuppFigure_Cohort_Flowchart_84d` | | |
| Supplementary: timing-audit figures (fix clipping/terminology) | ⬜ | | | | |
| Supplementary: support table; overall table with counts; age-specific estimates; age-specific RR figures; calibration; sensitivity comparison; provenance/validation tables | ⬜ | | | | |
| Table 2 removal (after verification) | ⬜ | | | | |

## Phase 6. Terminology and manuscript consistency

| Item | Status | Script | Output | Validation | Unresolved issues |
|---|---|---|---|---|---|
| Terminology (marginal absolute risk / RR / RD; g-computation; "SINAN-recorded chikungunya-attributed death within 84 days") | ⬜ | | | | |
| `MANUSCRIPT_UPDATE_SUMMARY.md` | ⬜ | | | | |

## Phase 7. Validation and reproducibility

| Item | Status | Script | Output | Validation | Unresolved issues |
|---|---|---|---|---|---|
| Versioned output directory | ✅ | — | `03_Output/primary_analysis_v2_84d/` | | |
| Independent verification pipeline | ⬜ | | | | |
| `FINAL_ANALYSIS_REPORT.md`, `MODEL_PROVENANCE.csv`, `VALIDATION_RESULTS.csv` | ⬜ | | | | |
| Commit (scripts, aggregate outputs, docs; no individual-level data) | ⬜ | | | | After Checkpoint 3 |

## Checkpoints

| Checkpoint | Status |
|---|---|
| 1. Cohorts, age groups, preliminary calibration | ✅ approved 2026-11-30 (D1 seven groups; D2 log-age H0; D3 H2 retained; D4 None only at <1; D5 sensitivity set) |
| 2. Models, g-computation, sensitivity, numerical validation | ⏸ presented 2026-11-30 (`../interim_checkpoint_review/CHECKPOINT_2_REPORT.md`); awaiting approval |
| 3. Figures, tables, cross-output validation, before commit | ⬜ |
