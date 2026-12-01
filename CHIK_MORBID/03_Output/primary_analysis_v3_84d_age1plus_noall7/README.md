# v3 primary analysis: reading guide

**Population:** confirmed chikungunya cases aged ≥ 1 year, without the all-seven underlying-condition recording pattern. Both restrictions are post hoc and informed by data-quality assessment.

**Outcomes:**
- unrestricted SINAN-recorded hospitalisation;
- chikungunya-attributed death within 84 days of symptom onset.

**Read in this order:**
1. `CHECKPOINT_3_REPORT.md`: final outputs, validation, limitations, proposed commit.
2. `FINAL_ANALYSIS_REPORT_V3.md`: methods and results in one place.
3. `MANUSCRIPT_UPDATE_SUMMARY_V3.md`: section-by-section manuscript changes.
4. `figures/` (Figures 1–3, flowchart) and `tables/Table1_v3`; legends in `legends/`.
5. `supplementary/`: ST1–ST11 and the supplementary figures (`SUPPLEMENTARY_INVENTORY_files.csv`).
6. Background:
   - `CHECKPOINT_1_REPORT.md`: cohorts, data quality, empirical support;
   - `CHECKPOINT_2_REPORT.md`: models, g-computation, sensitivity analyses;
   - `FINAL_REVISION_CHECKLIST_V3.md`: every task and its status.

**Records:**
- Validation: `VALIDATION_RESULTS.csv` (311 / 311).
- Provenance: `MODEL_PROVENANCE.csv`.
- Logs: `logs/`.
- Entry point: `02_Script/run_all_v3.R`, gated by `CHECKPOINT_APPROVALS.csv`.

**Never committed:** individual-level data, `record_level/`, model objects and `*_draws.rds`.
