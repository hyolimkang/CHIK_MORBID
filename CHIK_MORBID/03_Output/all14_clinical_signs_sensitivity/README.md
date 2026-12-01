# Audit and data-quality sensitivity analysis: records with all 14 clinical sign and symptom fields recorded "yes"

This is a **post hoc** audit and sensitivity analysis of the harmonised primary models (hospitalisation H2, mortality H0). It does **not** replace the primary analysis, and no scenario is designated as a new primary analysis.

Interpretation and manuscript text: **`ALL14_CLINICAL_SIGNS_SENSITIVITY_REPORT.md`**.

## Definitions (raw SINAN codes)

| Flag | Definition |
|---|---|
| `all14_yes` | All 14 clinical sign and symptom fields (data-dictionary items 24–37) have raw code `1` |
| `all14_recorded` | All 14 fields coded explicitly `1` or `2` |
| `n_signs_yes` | Number of the 14 fields coded `1` |
| `n_signs_recorded` | Number of the 14 fields coded `1` or `2` |
| `all7_yes` | All seven underlying-condition fields have raw code `1` |

Code `9`, blank, malformed rows and fields absent from a source file are unknown/missing and are never counted as "yes". The 2015 and 2016 files have no sign fields (structurally unavailable); no record from them enters the analytic cohorts.

## Scenarios and estimate sets

| Scenario | Exclusion from the primary outcome cohort | Model |
|---|---|---|
| **A** | none | primary H2 / H0 (script 62), reused |
| **B** | all-seven-positive comorbidity records | earlier all-seven analysis (scripts 71–72), reused |
| **C** | records with all 14 clinical sign and symptom fields "yes" | identical formula, refitted (script 85) |
| **D** | all-seven-positive OR all-fourteen-positive records (removed once) | identical formula, refitted (script 85) |

Every scenario cohort is built directly from the original primary cohort.

| Estimate set | Model | Standardisation target | Purpose |
|---|---|---|---|
| `A_TA`, `B_TB`, `C_TC`, `D_TD` | A, B, C, D | own scenario cohort | scenario estimates (reported in Figures 3–4, Tables 2–3) |
| `A_TB`, `A_TC`, `A_TD` | A | cohort of B, C, D | change of standardisation target only |
| `B_TA`, `C_TA`, `D_TA` | B, C, D | primary cohort (A) | change of fitted sample only (common target) |

Columns: `model_scenario`, `model_label`, `model_fit_n`, `model_fit_events` describe the fitted model; `target_population`, `target_label`, `target_n` describe the standardisation population. `fit_n_cases` / `fit_n_events` are support counts from the model's fitted cohort. In the wide comparison, robustness and table CSVs the estimate set is a column suffix (e.g. `rr__C_TC`); `estimates/estimate_set_key.csv` decodes every suffix (model, target, labels and N).

**Reporting sites.** The notifying-unit code (`ID_UNIDADE`) is blank in every row of the 2019 file (CHIKBR19), so unit-level statistics cover the other files only; the notifying municipality (`ID_MUNICIP`, complete in every file) is analysed as well (`audit/raw_reporting_site_fields_by_file.csv`, `audit/notifying_unit_concentration.csv`, `audit/cluster_profile_top_notifying_municipality.csv`). Unit and municipality codes are masked in all outputs.

## Pipeline

Run from `CHIK_MORBID/`. Requires the raw files in `01_Data/sinan_chik_csv/`, the cleaned file `01_Data/chik_sinan_individual_2015_2025.rds`, the primary objects in `../primary_models_H2_H0_final/` and the all-seven objects in `../all_seven_yes_restricted_sensitivity/models/`.

| Script | Role | Runtime |
|---|---|---|
| `02_Script/all14_clinical_signs_functions.R` | Helpers; re-uses the primary, non-core and all-seven helpers read-only | — |
| `02_Script/84_all14_clinical_signs_raw_audit.R` | Dictionary check, raw parse (readr), record alignment (24 row-by-row checks), flags, descriptive audit, overlap, selection diagnostics | ~4 min |
| `02_Script/85_all14_clinical_signs_refit.R` | Cohort reconciliation, refit C and D, 10 estimate sets per outcome (4,000 draws), comparisons, diagnostics | ~25 min |
| `02_Script/86_all14_clinical_signs_figures_tables.R` | Figures 1–4, Tables 1–3 (DOCX/XLSX/CSV), cross-checks | ~1 min |
| `02_Script/87_all14_clinical_signs_verification.R` | Independent verification (fread re-parse, base-R cohorts, draw recomputation, Word-table text, protected files) | ~4 min |

Scripts 75–83 already exist on this branch for other purposes, so this analysis is numbered 84–87.

## Folders

| Folder | Content |
|---|---|
| `audit/` | Aggregate audit tables (script 84) |
| `estimates/` | Overall, age-specific and within-count estimates for every set; comparisons (script 85) |
| `figures/` | Figures 1–4 (PDF, PNG, SVG) and plotted values (script 86) |
| `tables/` | Tables 1–3 (DOCX primary; XLSX, CSV) (script 86) |
| `validation/` | Alignment, reconciliation, parameterisation, diagnostics, identities, provenance, verification (scripts 84–87) |
| `models/` | Fitted models, coefficient draws, standardised draws. **Git-ignored; never commit** |
| `record_level/` | Record-level flags (one row per cleaned record). **Git-ignored; never commit** |
