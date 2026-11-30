# Interim checkpoint review 

This folder records the review stages of the 2026-11/12 co-author revision, up to Checkpoint 3.
- Final figures and tables have been generated and validated (286/286 checks).
- Checkpoint 3 was approved and the final revision committed on 2026-12-01.
- The previously validated primary analysis (`03_Output/primary_models_H2_H0_final/`) is unchanged.

| # | Stage | Scripts | Report | Status |
|---|---|---|---|---|
| 1 | Mortality timing audit: feasibility of an 84-day endpoint | `66_mortality_timing_audit.R` | [`../mortality_timing_audit/REPORT.md`](../mortality_timing_audit/REPORT.md) | Complete |
| 2 | Co-author revision 1: model reconstruction, paediatric age groups, Figure 1 | `67`–`69` | [`../primary_models_H2_H0_revision1/REVISION_REPORT.md`](../primary_models_H2_H0_revision1/REVISION_REPORT.md) | Complete (superseded by stages 4–5) |
| 3 | Hospitalisation timing audit; three-panel Figure 2 draft | `70`, `71` | [`../hospitalisation_timing_audit/REPORT.md`](../hospitalisation_timing_audit/REPORT.md); REVISION_REPORT §5 | Complete |
| 4 | **Checkpoint 1:** 84-day cohorts, seven-group age assessment, preliminary calibration, infant HTN investigation | `72`, `73` | [`CHECKPOINT_1_REPORT.md`](CHECKPOINT_1_REPORT.md) | Approved 2026-11-30 (D1–D5) |
| 5 | **Checkpoint 2:** final models, g-computation, sensitivity analyses, numerical validation | `74`, `75` | [`CHECKPOINT_2_REPORT.md`](CHECKPOINT_2_REPORT.md) | Approved 2026-12, with corrections |
| 6 | **Checkpoint 3:** corrections, outstanding diagnostics, final figures and tables, independent verification | `76`–`78`, `tests/` | [`CHECKPOINT_3_REPORT.md`](CHECKPOINT_3_REPORT.md) | Approved and committed 2026-12-01 |

## Decisions approved at Checkpoint 1

- **D1. Age groups:** seven groups: <1, 1–4, 5–14, 15–39, 40–59, 60–74, ≥75 years.
- **D2. Mortality outcome and model:**
  - Outcome: SINAN-recorded chikungunya-attributed death within 84 days of symptom onset (983,946 cases; 1,033 events).
  - Model: H0 with `s(log1p(age), k = 10)`, with no infant term and no age × profile interaction.
- **D3. Hospitalisation model:** the validated H2 and its original 4,000 draws are retained. H2 on log(1 + age) is a sensitivity analysis.
- **D4. Infant cells:** only None is displayed at <1 year in the age-specific figure. Infant profile estimates are kept, with flags, in the supplementary tables.
- **D5. Sensitivity analyses:**
  - mortality endpoint × age-scale 2 × 2;
  - identical-cohort comparison;
  - interaction and k models on log-age;
  - H2 on log-age;
  - exclusions of ages coded as exactly 1 day and of infants;
  - no 168-day analysis.

## Checklist

[`FINAL_REVISION_CHECKLIST_snapshot_checkpoint2.md`](FINAL_REVISION_CHECKLIST_snapshot_checkpoint2.md) is a snapshot at Checkpoint 2. The live checklist is `../primary_analysis_v2_84d/FINAL_REVISION_CHECKLIST.md`.

Fitted model objects, standardised-risk draws and record-level review lists are git-ignored and stay local.
