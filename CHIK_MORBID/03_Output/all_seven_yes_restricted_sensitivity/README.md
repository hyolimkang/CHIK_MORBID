# Data-quality sensitivity analysis: exclusion of all-seven-"yes" records

This is a post hoc sensitivity analysis of the harmonised primary models: hospitalisation H2 and mortality H0. It is **not** a replacement for the primary analysis.

- **Exclusion rule:** only records whose seven SINAN underlying-condition fields are all exactly "yes" are excluded. The fields are diabetes, hypertension, renal disease, hepatopathy, haematological disease, peptic ulcer and autoimmune disease.
- **What does not change:** model formulas, covariates, fitting method, standardisation and every other eligibility rule are as in the primary analysis.
- **Interpretation:** see **`ALL_SEVEN_SENSITIVITY_REPORT.md`**.

## Comparisons

| | Model | Standardisation target | Purpose |
|---|---|---|---|
| **A** | Primary model (script 62) | Primary cohort | Manuscript estimates (recomputed from the primary draws; checked to equal the canonical CSVs) |
| **B** | Primary model, primary saved draws (seeds 6201/6202) | Restricted cohort | B vs A: effect of the target change only |
| **C** | Identical formula refitted to the restricted cohort; draws with seeds 7211/7212 | Restricted cohort | C vs B: effect of refitting only. C vs A: overall sensitivity |

## Pipeline

Run from `CHIK_MORBID/`. Requirements:

- `01_Data/chik_sinan_individual_2015_2025.rds`.
- The primary model objects and draws in `../primary_models_H2_H0_final/`.

| Script | Role | Runtime |
|---|---|---|
| `02_Script/all_seven_yes_functions.R` | Helpers. Re-uses `primary_models_functions.R` and `noncore_adjustment_functions.R` read-only | — |
| `02_Script/71_all_seven_yes_restricted_cohorts.R` | Cohort reconstruction, flag, 58 reconciliation checks (stops on failure), aggregated audit | ~1 min |
| `02_Script/72_all_seven_yes_refit.R` | Refit H2/H0; A/B/C standardisation (overall, age-specific, within-count); diagnostics; age curves; Monte Carlo error | ~9 min |
| `02_Script/73_all_seven_yes_figures_tables.R` | DQ Figures 1–6, DQ Tables 1–5, figure–table cross-checks | ~1 min |
| `02_Script/74_all_seven_yes_verification.R` | Independent verification (76 required checks); stops on failure | ~2 min |

```sh
RS="/c/Program Files/R/R-4.3.3/bin/Rscript.exe"; OUT=03_Output/all_seven_yes_restricted_sensitivity
"$RS" 02_Script/71_all_seven_yes_restricted_cohorts.R > $OUT/run_71.log 2>&1
"$RS" 02_Script/72_all_seven_yes_refit.R              > $OUT/run_72.log 2>&1
"$RS" 02_Script/73_all_seven_yes_figures_tables.R     > $OUT/run_73.log 2>&1
"$RS" 02_Script/74_all_seven_yes_verification.R       > $OUT/run_74.log 2>&1
```

To check the code quickly, set `DQ_SMOKE_TEST=1` before script 72. This uses 60 draws, and its outputs are not final.

## Contents

| Folder | Contents |
|---|---|
| `audit/` | Retention summary and by profile; by age group × profile with support categories; crude risks by 10-year band; excluded records by year and state; excluded vs retained characteristics; all-seven vs all-four-non-core comparison; number of "yes" fields; `RESTRICTED_COHORTS_SUMMARY.md`. Aggregates only |
| `estimates/` | A/B/C overall risks, RRs and RDs; age-specific estimates; within-count contrasts (correct draw-based contrast-RR intervals); wide comparison tables; robustness and rank metrics; single-year age curves |
| `figures/` | DQ Figures 1–6 as PDF and SVG (vector) and PNG (600 dpi), each with plotted-value CSVs. Numbering is provisional |
| `tables/` | DQ Tables 1–5 as CSV (UTF-8 with BOM), formatted XLSX and DOCX |
| `validation/` | Reconciliation (scripts 71 and 72), parameterisation checks, diagnostics, smooth and coefficient comparisons, A = canonical check, standardisation identities, Monte Carlo error, draw provenance, model provenance, figure–table consistency, protected-file checksums, session info, `verification_checks.csv` |
| `models/` | Restricted model objects, coefficient draws and standardised-risk draws. **These contain or derive from individual-level data. They are git-ignored via `models/.gitignore`; do not share** |

## Not changed

Script 74 re-hashes the following against checksums taken when script 71 started:

- `../primary_models_H2_H0_final/`;
- `../noncore_adjustment_sensitivity/`;
- all existing scripts;
- the cleaned RDS;
- the raw SINAN CSVs.
