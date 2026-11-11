# Non-core comorbidity adjustment sensitivity analysis

This is a supplementary sensitivity analysis of the harmonised primary models (`../primary_models_H2_H0_final/`). It does not replace them. It asks whether adjusting for four additional SINAN underlying conditions changes the profile-specific standardised risks, RRs and within-count risk differences for the eight DM–HTN–CKD multimorbidity profiles. The four conditions are hepatopathy, haematological disease, peptic ulcer disease and autoimmune disease.

The interpretation is in **`SENSITIVITY_ANALYSIS_REPORT.md`**.

## Models

| Model | Sample | Formula | Standardisation target |
|---|---|---|---|
| Primary (H2 / H0) | Full outcome cohort | As in the primary pipeline | Full cohort: age × sex × year × state |
| **Model A** | Complete cases (all four conditions recorded yes/no) | Primary formula, unchanged | Complete cases: age × sex × year × state × four conditions |
| **Model B** | Same patients as Model A | Primary formula `+ hepatopathy + hematologic + peptic_ulcer + autoimmune` | Same target as Model A |

The two comparisons answer different questions and are kept separate:

- **Selection effect:** primary vs Model A.
- **Adjustment effect:** Model A vs Model B.

The analysis also includes three separately labelled extras:

- **Bounding analysis:** checks the 14 / 13 patients with an unrecorded value.
- **Leave-one-covariate-out stability check:** tests how sensitive Model B is to each condition.
- **Exploratory refit (post hoc):** refits the models after excluding records with all four conditions recorded as "yes". This was prompted by the audit (section D).

## Pipeline

Run from `CHIK_MORBID/`, in order. Requirements:

- `01_Data/chik_sinan_individual_2015_2025.rds`.
- The primary model objects in `../primary_models_H2_H0_final/models/`, produced by script 62.

| Script | Role | Runtime |
|---|---|---|
| `02_Script/noncore_adjustment_functions.R` | Shared helpers: cohort reconstruction, reconciliation, extended g-computation, contrasts. Sourced; uses `primary_models_functions.R` read-only | — |
| `02_Script/66_noncore_covariate_audit.R` | Recording / distribution audit, complete-case audit, all-"yes" pattern audit | ~2 min |
| `02_Script/67_noncore_adjustment_sensitivity.R` | Models A and B, standardisation, comparisons, bounding, leave-one-covariate-out, exploratory refit, Monte Carlo check | ~20 min (18 min on a 28-core workstation) |
| `02_Script/68_noncore_adjustment_figures_tables.R` | Figures S1–S5 and Tables S1–S5 from the CSV outputs only | ~1 min |
| `02_Script/69_noncore_adjustment_verification.R` | Independent verification; stops on any failed required check | ~2 min |
| `02_Script/70_all_yes_raw_trace.R` | Traces the all-seven-"yes" records to the raw SINAN CSVs (`01_Data/sinan_chik_csv/`): two-parser loading check, record-by-record raw-vs-cleaned comparison, distribution by file, year, state and age → `raw_trace/` | ~2 min |

```sh
RS="/c/Program Files/R/R-4.3.3/bin/Rscript.exe"   # or Rscript on PATH
OUT=03_Output/noncore_adjustment_sensitivity
"$RS" 02_Script/66_noncore_covariate_audit.R          > $OUT/run_66.log 2>&1
"$RS" 02_Script/67_noncore_adjustment_sensitivity.R   > $OUT/run_67.log 2>&1
"$RS" 02_Script/68_noncore_adjustment_figures_tables.R > $OUT/run_68.log 2>&1
"$RS" 02_Script/69_noncore_adjustment_verification.R  > $OUT/run_69.log 2>&1
```

To check the code quickly, set `NC_SMOKE_TEST=1` before script 67. This uses 60 draws, and its outputs are not final.

## Contents

| Folder | Contents |
|---|---|
| `audit/` | **A:** recording completeness by condition and cohort, all-four-recorded counts, missingness patterns, block-level recording context. **B:** prevalence and recording by core profile, number of conditions, joint patterns, CKD-containing vs other profiles, completeness by age / year / state / outcome status. **C:** complete-case retention by profile, retained-vs-excluded composition, crude risk by condition status, sparse-cell screen, `C_complete_case_assessment.md`. **D:** the all-"yes" recording pattern |
| `estimates/` | Model A / B risks, RRs, RDs vs None, within-count RDs, standardised-risk draws (`.rds`, aggregate only), selection and adjustment comparisons, rank probabilities, non-core coefficients, bounding, leave-one-covariate-out, exploratory refit, findings metrics |
| `figures/` | Figures S1–S5 as PDF and SVG (vector) and PNG (600 dpi), each with a `_plotted_values.csv` |
| `tables/` | Tables S1–S5 as `.csv` (UTF-8 with BOM), `.xlsx` (formatted sheet + numeric values) and `.docx` |
| `validation/` | Cohort reconciliation, identical-sample and standardisation checks, model diagnostics, coefficient stability, Monte Carlo check, figure–table consistency, protected-file checksums, provenance, session info, `verification_checks.csv` |
| `raw_trace/` | Raw-vs-cleaned trace of the all-seven-"yes" pattern (script 70): `ALL_YES_RAW_TRACE_REPORT.md`, parser and alignment checks, distribution tables. `raw_trace/record_level/` holds the record-level trace and is git-ignored |
| `models/` | Fitted Models A and B and coefficient draws. **These contain the individual-level model frame. They are git-ignored via `models/.gitignore`; do not share.** `model_provenance_noncore.csv` (no patient data) |

## Coding rules

- "Recorded" means explicitly "yes" or "no".
- SINAN "unknown" (code 9) and blank are kept distinct and are never treated as absence of a condition.
- Complete case means all four conditions are recorded.
- Within the primary cohorts this excludes 14 patients (hospitalisation) and 13 patients (mortality).
- Non-core covariates are factors with levels `no` (reference) and `yes`, entered as main effects only.
- DM, HTN and CKD are not re-entered as separate covariates; `core_profile` already encodes them.

## What is not changed

- Nothing in `../primary_models_H2_H0_final/`.
- No existing script.
- Nothing in `01_Data/`.
- No manuscript figure or table.

Script 69 re-hashes every protected file against the checksums taken before the analysis.
