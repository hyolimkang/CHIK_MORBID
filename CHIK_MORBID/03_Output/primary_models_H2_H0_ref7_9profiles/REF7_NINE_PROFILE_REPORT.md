# Nine-profile refit with a seven-condition reference (ref7): hospitalisation H2 and mortality H0

Generated 2026-12-23 10:18 by `02_Script/ref7_9profiles/r9_66_report.R`. Every number below is read from the stored output files of this run.

**Status.** Candidate main analysis for this run. The eight-profile results in `03_Output/primary_models_H2_H0_final/` are retained unchanged as the comparator. The manuscript and its publication status are not changed. PNS, population-burden and vaccine models are not touched. Nothing was pushed or published.

## 1. What changed

One design change: the original reference **None** (no DM, HTN or CKD) is split using the four additional SINAN comorbidity fields (`hepatopathy`, `hematologic`, `peptic_ulcer`, `autoimmune`; cleaned codes `yes` / `no` / `unknown` / missing, from SINAN 1 / 2 / 9 / blank).

| ID | Label for reporting | Definition |
|---|---|---|
| none7 | No recorded underlying conditions (reference) | DM, HTN, CKD = no and all four other fields explicitly no |
| other_only | Other conditions only | DM, HTN, CKD = no and at least one other field = yes |
| DM | DM | Defined by DM, HTN and CKD only; other four fields may take any status |
| HTN | HTN | Defined by DM, HTN and CKD only; other four fields may take any status |
| CKD | CKD | Defined by DM, HTN and CKD only; other four fields may take any status |
| DM+HTN | DM + HTN | Defined by DM, HTN and CKD only; other four fields may take any status |
| DM+CKD | DM + CKD | Defined by DM, HTN and CKD only; other four fields may take any status |
| HTN+CKD | HTN + CKD | Defined by DM, HTN and CKD only; other four fields may take any status |
| DM+HTN+CKD | DM + HTN + CKD | Defined by DM, HTN and CKD only; other four fields may take any status |

- Old-None records with no additional yes and at least one additional field missing / unknown / invalid are **unclassifiable**: kept in the audit and in the eight-profile analysis, excluded from the nine-profile fit (4 eligible records; 4 in the hospitalisation cohort, 4 in the mortality cohort). Missing values are never converted to no.
- Model structure, covariate coding, fitting method, draws, seeds, standardisation, age bands and the six within-count contrasts are unchanged. The four other conditions are **not** adjustment covariates; they only split the reference.
- "No recorded underlying conditions" means all seven fields explicitly recorded as absent; it does not mean healthy.

## 2. How to reproduce

```
cd CHIK_MORBID            # R project directory containing 01_Data/, 02_Script/, 03_Output/
Rscript 02_Script/run_ref7_9profiles.R                 # everything
Rscript 02_Script/run_ref7_9profiles.R --from=64       # restart at a stage (tests, 62, 62b, 63, 59, 64, 65, report)
Rscript 02_Script/ref7_9profiles/tests/test_r9_functions.R   # synthetic tests only (no line list needed)
```

| Stage | Script | Role |
|---|---|---|
| tests | ref7_9profiles/tests/test_r9_functions.R | Synthetic tests of the nine assignments, missing-value edge cases and summary tables |
| 62 | ref7_9profiles/r9_62_fit_standardise.R | Cohorts and audit; fits A, B, C from individual records; 4,000 draws; g-computation; identities |
| 62b | ref7_9profiles/r9_62b_comparison.R | A vs B (cohort) and B vs C (reference split) comparison tables |
| 63 | ref7_9profiles/r9_63_sensitivity.R | Ten script-63 sensitivity refits, 1,000 draws |
| 59 | ref7_9profiles/r9_59_table1.R | Table 1 with nine profiles |
| 64 | ref7_9profiles/r9_64_figures_tables.R | Figures 1-3, Table 2, supplementary RR figures, legends, cross-figure checks |
| flow | ref7_9profiles/r9_67_flowchart.R | Cohort-selection flowchart with the unclassifiable exclusion step; attrition CSV; title and legend |
| 65 | ref7_9profiles/r9_65_verification.R | Independent verification from stored outputs (fresh R process) |
| report | ref7_9profiles/r9_66_report.R | This report |

Shared functions: `02_Script/ref7_9profiles/r9_functions.R` (sources the validated `primary_models_functions.R`; the original scripts 62-65 and their outputs are not modified).

### Provenance of this run

- Input: `01_Data/chik_sinan_individual_2015_2025.rds`; md5 `b19d870043db6214b5841c1a10e6d5dd`; sha256 `306025638a1a1d918431c5df2db8983060f4f0e55920045e5e60f085e2971031`.
- The md5 differs from the one in the original `model_provenance.csv` (`f243cff8...`, Windows build). The file is a regenerated copy of the same extract: the eligible population, both outcome cohorts, every profile count and every event count reproduce the original benchmarks exactly (section 3), and the refitted eight-profile models reproduce the original point estimates (section 7).
- Repository: revision `8975cbb1fe183d3d88a7085eec0041cd5d3c8d1b`, branch `revision-v4-age1plus-all7`; the harmonised pipeline revision 39046a6 is an ancestor. Local changes at run time are listed in `logs/run_environment.txt` (new `02_Script/ref7_9profiles/`, `02_Script/run_ref7_9profiles.R`, one `.gitignore` rule; pre-existing uncommitted v4 work is unrelated).
- un started: 2026-12-22 17:09:23 KST. mgcv 1.9.3; MASS 7.3.65; dplyr 1.2.1; tidyr 1.3.1; tibble 3.3.1; purrr 1.1.0; readr 2.1.5; lubridate 1.9.5; ggplot2 4.0.3; patchwork 1.3.2; officer 0.7.3; flextable 0.9.10; ragg 1.5.0; svglite 2.2.2.
- coefficient draws 6201 (hospitalisation H2) and 6202 (mortality H0), 4,000 draws; sensitivity 6300 + i and 6350 + i, 1,000 draws; k.check 62.
- Runtime by stage (s): tests 1; 62 750; 62b 0; 63 2056; 59 10; 64 5; flow 16; 65 4; report 0. Total about 47.4 min. The report stage is timed after this file is written.
- Fit warnings (all analyses): "openMP not available: single threaded computation only"; "model has repeated 1-d smooths of same variable.". The first means mgcv ran single-threaded on this machine (no effect on estimates); the second is the expected message for the H2 structure (common age smooth plus factor-smooth deviations) and was present in the original fit. Other log warnings are package-build notices.

## 3. Cohort reconstruction and audit

All 26 cohort and mapping checks passed (`validation/cohort_reconciliation.csv`). The cohorts are row-identical to `pm_build_cohorts()`.

| Outcome | Step | N | Events |
|---|---|---|---|
| hosp | Eligible core-3 population (both analyses) | 1,074,796 |  |
| hosp | Outcome status not explicit / unknown (excluded, both analyses) | 298,724 |  |
| hosp | Original outcome cohort (eight profiles) | 776,072 | 25,363 |
| hosp | Excluded from nine-profile fit: old None, additional-condition status unclassifiable | 4 | 0 |
| hosp | Nine-profile outcome cohort | 776,068 | 25,363 |
| hosp | Rows used by fit A (eight profiles, original cohort) | 776,072 | 25,363 |
| hosp | Rows used by fit B (eight profiles, nine-profile records) | 776,068 | 25,363 |
| hosp | Rows used by fit C (nine profiles) | 776,068 | 25,363 |
| hosp | Rows dropped by the model for missing predictors (A / B / C) | 0 |  |
| death | Eligible core-3 population (both analyses) | 1,074,796 |  |
| death | Outcome status not explicit / unknown (excluded, both analyses) | 90,849 |  |
| death | Original outcome cohort (eight profiles) | 983,947 | 1,050 |
| death | Excluded from nine-profile fit: old None, additional-condition status unclassifiable | 4 | 0 |
| death | Nine-profile outcome cohort | 983,943 | 1,050 |
| death | Rows used by fit A (eight profiles, original cohort) | 983,947 | 1,050 |
| death | Rows used by fit B (eight profiles, nine-profile records) | 983,943 | 1,050 |
| death | Rows used by fit C (nine profiles) | 983,943 | 1,050 |
| death | Rows dropped by the model for missing predictors (A / B / C) | 0 |  |

- Benchmarks at revision 39046a6 reproduced: 1,074,796 eligible; 776,072 hospitalisation cases with 25,363 admissions; 983,947 mortality cases with 1,050 deaths.
- Death totals. This run uses the original endpoint (EVOLUCAO 2 = event, 1/3 = non-event, others excluded): 1,050 deaths. The alternative total 1,033 deaths among 983,946 cases belongs to the 84-day endpoint of the later v2-v4 analyses (16 deaths after day 84 reclassified as non-events, 1 record with invalid timing excluded); it was recomputed here for reconciliation only and is not used.
- The only loss relative to the original cohorts is the unclassifiable records. No rows were lost to predictors: every fit used all rows of its cohort. No event was lost.
- Old None = none7 + other_only + unclassifiable in every population and age band (counts and events). The seven core-positive profiles keep identical membership, denominators and events (row-level and by age band).

### Old profile by new profile (all ages)

| Population | Old profile | none7 | other_only | DM | HTN | CKD | DM+HTN | DM+CKD | HTN+CKD | DM+HTN+CKD | unclassifiable |
|---|---|---|---|---|---|---|---|---|---|---|---|
| Eligible | None | 923,915 | 11,119 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 4 |
| Eligible | DM | 0 | 0 | 16,688 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| Eligible | HTN | 0 | 0 | 0 | 87,125 | 0 | 0 | 0 | 0 | 0 | 0 |
| Eligible | CKD | 0 | 0 | 0 | 0 | 1,826 | 0 | 0 | 0 | 0 | 0 |
| Eligible | DM+HTN | 0 | 0 | 0 | 0 | 0 | 31,046 | 0 | 0 | 0 | 0 |
| Eligible | DM+CKD | 0 | 0 | 0 | 0 | 0 | 0 | 340 | 0 | 0 | 0 |
| Eligible | HTN+CKD | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1,040 | 0 | 0 |
| Eligible | DM+HTN+CKD | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1,693 | 0 |
| Hospitalisation cohort | None | 659,839 | 8,267 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 4 |
| Hospitalisation cohort | DM | 0 | 0 | 12,791 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| Hospitalisation cohort | HTN | 0 | 0 | 0 | 67,094 | 0 | 0 | 0 | 0 | 0 | 0 |
| Hospitalisation cohort | CKD | 0 | 0 | 0 | 0 | 1,379 | 0 | 0 | 0 | 0 | 0 |
| Hospitalisation cohort | DM+HTN | 0 | 0 | 0 | 0 | 0 | 24,338 | 0 | 0 | 0 | 0 |
| Hospitalisation cohort | DM+CKD | 0 | 0 | 0 | 0 | 0 | 0 | 262 | 0 | 0 | 0 |
| Hospitalisation cohort | HTN+CKD | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 828 | 0 | 0 |
| Hospitalisation cohort | DM+HTN+CKD | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1,270 | 0 |
| Mortality cohort | None | 846,427 | 9,911 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 4 |
| Mortality cohort | DM | 0 | 0 | 15,302 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| Mortality cohort | HTN | 0 | 0 | 0 | 79,512 | 0 | 0 | 0 | 0 | 0 | 0 |
| Mortality cohort | CKD | 0 | 0 | 0 | 0 | 1,640 | 0 | 0 | 0 | 0 | 0 |
| Mortality cohort | DM+HTN | 0 | 0 | 0 | 0 | 0 | 28,379 | 0 | 0 | 0 | 0 |
| Mortality cohort | DM+CKD | 0 | 0 | 0 | 0 | 0 | 0 | 313 | 0 | 0 | 0 |
| Mortality cohort | HTN+CKD | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 924 | 0 | 0 |
| Mortality cohort | DM+HTN+CKD | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1,535 | 0 |

### Split of the old None group (unique cases)

| Population | Age group | Old None, N | none7, N | other_only, N | Unclassifiable, N | other_only, % of old None | Unclassifiable, % of old None | other_only, % of classifiable |
|---|---|---|---|---|---|---|---|---|
| Eligible | All ages | 935,038 | 923,915 | 11,119 | 4 | 1.19 | 0.0004 | 1.19 |
| Eligible | 0-14 | 117,852 | 116,719 | 1,132 | 1 | 0.96 | 0.0008 | 0.96 |
| Eligible | 15-39 | 407,805 | 403,486 | 4,318 | 1 | 1.06 | 0.0002 | 1.06 |
| Eligible | 40-59 | 282,172 | 278,235 | 3,937 | 0 | 1.40 | 0.0000 | 1.40 |
| Eligible | 60-74 | 98,683 | 97,307 | 1,374 | 2 | 1.39 | 0.0020 | 1.39 |
| Eligible | 75+ | 28,526 | 28,168 | 358 | 0 | 1.25 | 0.0000 | 1.25 |
| Hospitalisation cohort | All ages | 668,110 | 659,839 | 8,267 | 4 | 1.24 | 0.0006 | 1.24 |
| Hospitalisation cohort | 0-14 | 84,738 | 83,908 | 829 | 1 | 0.98 | 0.0012 | 0.98 |
| Hospitalisation cohort | 15-39 | 293,837 | 290,659 | 3,177 | 1 | 1.08 | 0.0003 | 1.08 |
| Hospitalisation cohort | 40-59 | 200,502 | 197,571 | 2,931 | 0 | 1.46 | 0.0000 | 1.46 |
| Hospitalisation cohort | 60-74 | 69,404 | 68,333 | 1,069 | 2 | 1.54 | 0.0029 | 1.54 |
| Hospitalisation cohort | 75+ | 19,629 | 19,368 | 261 | 0 | 1.33 | 0.0000 | 1.33 |
| Mortality cohort | All ages | 856,342 | 846,427 | 9,911 | 4 | 1.16 | 0.0005 | 1.16 |
| Mortality cohort | 0-14 | 107,764 | 106,771 | 992 | 1 | 0.92 | 0.0009 | 0.92 |
| Mortality cohort | 15-39 | 374,825 | 370,965 | 3,859 | 1 | 1.03 | 0.0003 | 1.03 |
| Mortality cohort | 40-59 | 257,921 | 254,412 | 3,509 | 0 | 1.36 | 0.0000 | 1.36 |
| Mortality cohort | 60-74 | 89,825 | 88,591 | 1,232 | 2 | 1.37 | 0.0022 | 1.37 |
| Mortality cohort | 75+ | 26,007 | 25,688 | 319 | 0 | 1.23 | 0.0000 | 1.23 |

| Cohort | Age group | Old None: events / N (crude %) | none7: events / N (crude %) | other_only: events / N (crude %) | Unclassifiable: events / N |
|---|---|---|---|---|---|
| Hospitalisation cohort | All ages | 20,134 / 668,110 (3.014) | 19,511 / 659,839 (2.957) | 623 / 8,267 (7.536) | 0 / 4 |
| Hospitalisation cohort | 0-14 | 6,492 / 84,738 (7.661) | 6,332 / 83,908 (7.546) | 160 / 829 (19.300) | 0 / 1 |
| Hospitalisation cohort | 15-39 | 6,876 / 293,837 (2.340) | 6,673 / 290,659 (2.296) | 203 / 3,177 (6.390) | 0 / 1 |
| Hospitalisation cohort | 40-59 | 4,106 / 200,502 (2.048) | 3,948 / 197,571 (1.998) | 158 / 2,931 (5.391) | 0 / 0 |
| Hospitalisation cohort | 60-74 | 1,720 / 69,404 (2.478) | 1,652 / 68,333 (2.418) | 68 / 1,069 (6.361) | 0 / 2 |
| Hospitalisation cohort | 75+ | 940 / 19,629 (4.789) | 906 / 19,368 (4.678) | 34 / 261 (13.027) | 0 / 0 |
| Mortality cohort | All ages | 522 / 856,342 (0.061) | 492 / 846,427 (0.058) | 30 / 9,911 (0.303) | 0 / 4 |
| Mortality cohort | 0-14 | 83 / 107,764 (0.077) | 82 / 106,771 (0.077) | 1 / 992 (0.101) | 0 / 1 |
| Mortality cohort | 15-39 | 113 / 374,825 (0.030) | 105 / 370,965 (0.028) | 8 / 3,859 (0.207) | 0 / 1 |
| Mortality cohort | 40-59 | 98 / 257,921 (0.038) | 89 / 254,412 (0.035) | 9 / 3,509 (0.256) | 0 / 0 |
| Mortality cohort | 60-74 | 91 / 89,825 (0.101) | 85 / 88,591 (0.096) | 6 / 1,232 (0.487) | 0 / 2 |
| Mortality cohort | 75+ | 137 / 26,007 (0.527) | 131 / 25,688 (0.510) | 6 / 319 (1.881) | 0 / 0 |

### Other recorded conditions inside the remaining profiles (unique cases)

| Profile | Hospitalisation cohort: with >= 1 other condition | Mortality cohort: with >= 1 other condition |
|---|---|---|
| Other conditions only | 8,267 / 8,267 (100.0%) | 9,911 / 9,911 (100.0%) |
| DM | 754 / 12,791 (5.9%) | 916 / 15,302 (6.0%) |
| HTN | 2,150 / 67,094 (3.2%) | 2,559 / 79,512 (3.2%) |
| CKD | 215 / 1,379 (15.6%) | 276 / 1,640 (16.8%) |
| DM + HTN | 1,103 / 24,338 (4.5%) | 1,218 / 28,379 (4.3%) |
| DM + CKD | 87 / 262 (33.2%) | 96 / 313 (30.7%) |
| HTN + CKD | 172 / 828 (20.8%) | 194 / 924 (21.0%) |
| DM + HTN + CKD | 793 / 1,270 (62.4%) | 983 / 1,535 (64.0%) |

The seven core-positive profiles therefore include cases with other conditions, most often in the profiles containing CKD. This is by design and is stated in every table note and legend.

## 4. Models

```
Hospitalisation H2: y ~ profile9 + sex + year + s(uf_residence, bs = 're') + s(age_years, k = 10, bs = 'ts') + s(age_years, profile9, bs = 'fs', k = 10, m = 1)
Death H0:           y ~ profile9 + sex + year + s(uf_residence, bs = 're') + s(age_years, k = 10, bs = 'ts')
mgcv::bam(family = binomial(link = 'logit'), method = 'fREML', discrete = TRUE); year as factor; state random effect
```

A = eight profiles on the original cohort; B = eight profiles on the nine-profile records; C = nine profiles (candidate main analysis).

| Analysis | Model | N | Events | Coefficients | Design rank | AIC | Total EDF | Smooth EDF | k' / EDF | k-index | Max |profile coef| (max SE) | Converged | Fit time, s |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| A8 | hospitalisation_H2 | 776,072 | 25,363 | 133 | 133 | 204302.1 | 81.89 | 25.72; 6.84; 32.33 | 27/25.72; 9/6.84; 80/32.33 | NA; 0.901; 0.901 | 0.96 (0.37) | TRUE | 2.4 |
| A8 | mortality_H0 | 983,947 | 1,050 | 53 | 53 | 13738.6 | 43.63 | 18.27; 8.36 | 27/18.27; 9/8.36 | NA; 0.935 | 2.84 (0.52) | TRUE | 2.4 |
| B8 | hospitalisation_H2 | 776,068 | 25,363 | 133 | 133 | 204301.9 | 81.89 | 25.72; 6.84; 32.33 | 27/25.72; 9/6.84; 80/32.33 | NA; 0.908; 0.908 | 0.96 (0.37) | TRUE | 2.4 |
| B8 | mortality_H0 | 983,943 | 1,050 | 53 | 53 | 13738.6 | 43.63 | 18.27; 8.36 | 27/18.27; 9/8.36 | NA; 0.916 | 2.84 (0.52) | TRUE | 2.5 |
| C9 | hospitalisation_H2 | 776,068 | 25,363 | 144 | 144 | 203890.1 | 86.63 | 25.72; 6.86; 36.05 | 27/25.72; 9/6.86; 90/36.05 | NA; 0.910; 0.910 | 1.05 (0.35) | TRUE | 3.0 |
| C9 | mortality_H0 | 983,943 | 1,050 | 54 | 54 | 13691.1 | 44.58 | 18.23; 8.35 | 27/18.23; 9/8.35 | NA; 0.918 | 2.89 (0.52) | TRUE | 2.3 |

- All fits converged with full-rank design matrices, finite coefficients and positive-definite unconditional covariance matrices. The nine-level factor and the nine-level factor smooth were fitted as specified (`validation/primary_model_verification.csv`).
- Mortality H0: the common age smooth uses most of its basis (EDF close to k'), as in the original model, and the `k.check` p-value is unstable across near-identical fits because it is based on a 5,000-row subsample of a very rare outcome. The k = 20 sensitivity model addresses this directly (section 8).

## 5. Results

Risks are among reported confirmed chikungunya cases with known outcome, standardised to the exact age, sex, year and state distribution of the nine-profile outcome cohort. They are not infection-level or population-level risks and carry no causal interpretation. Intervals are 2.5th and 97.5th percentiles of 4,000 coefficient draws, with RR and RD derived within each draw.

### 5.1 Reference risks: old None, none7 and other_only

| Outcome | Age group | Old None, eight profiles (B), % | none7 (C), % | Change in reference risk, pp (relative %) | other_only (C), % | other_only events / N | RR other_only vs none7 | RD other_only vs none7, pp |
|---|---|---|---|---|---|---|---|---|
| Hospitalisation (H2) | All ages | 2.963 (2.925 to 3.005) | 2.907 (2.870 to 2.950) | -0.0562 (-1.9%) | 7.321 (6.830 to 7.936) | 623 / 8,267 | 2.52 (2.34 to 2.73) | 4.41 (3.92 to 5.03) |
| Hospitalisation (H2) | 0-14 | 7.617 (7.458 to 7.797) | 7.516 (7.351 to 7.686) | -0.1012 (-1.3%) | 16.729 (14.702 to 19.055) | 160 / 829 | 2.23 (1.95 to 2.54) | 9.21 (7.17 to 11.58) |
| Hospitalisation (H2) | 15-39 | 2.363 (2.313 to 2.415) | 2.318 (2.269 to 2.372) | -0.0452 (-1.9%) | 6.496 (5.779 to 7.350) | 203 / 3,177 | 2.80 (2.49 to 3.17) | 4.18 (3.46 to 5.02) |
| Hospitalisation (H2) | 40-59 | 2.033 (1.976 to 2.095) | 1.987 (1.932 to 2.048) | -0.0468 (-2.3%) | 4.871 (4.226 to 5.595) | 158 / 2,931 | 2.45 (2.12 to 2.81) | 2.88 (2.24 to 3.59) |
| Hospitalisation (H2) | 60-74 | 2.482 (2.382 to 2.591) | 2.424 (2.324 to 2.536) | -0.0579 (-2.3%) | 6.108 (5.061 to 7.364) | 68 / 1,069 | 2.52 (2.06 to 3.06) | 3.68 (2.60 to 4.96) |
| Hospitalisation (H2) | 75+ | 4.877 (4.594 to 5.179) | 4.773 (4.512 to 5.065) | -0.1043 (-2.1%) | 12.613 (9.750 to 16.170) | 34 / 261 | 2.64 (2.03 to 3.39) | 7.84 (4.93 to 11.40) |
| Chikungunya-attributed death (H0) | All ages | 0.0679 (0.0636 to 0.0756) | 0.0647 (0.0601 to 0.0721) | -0.0032 (-4.7%) | 0.3376 (0.2380 to 0.4905) | 30 / 9,911 | 5.22 (3.57 to 7.50) | 0.273 (0.171 to 0.424) |
| Chikungunya-attributed death (H0) | 0-14 | 0.0747 (0.0623 to 0.0943) | 0.0716 (0.0592 to 0.0894) | -0.0031 (-4.2%) | 0.3765 (0.2544 to 0.5811) | 1 / 992 | 5.26 (3.59 to 7.60) | 0.305 (0.186 to 0.498) |
| Chikungunya-attributed death (H0) | 15-39 | 0.0305 (0.0264 to 0.0366) | 0.0292 (0.0252 to 0.0352) | -0.0013 (-4.2%) | 0.1549 (0.1055 to 0.2337) | 8 / 3,859 | 5.31 (3.62 to 7.69) | 0.126 (0.077 to 0.202) |
| Chikungunya-attributed death (H0) | 40-59 | 0.0382 (0.0334 to 0.0454) | 0.0363 (0.0316 to 0.0430) | -0.0020 (-5.1%) | 0.1925 (0.1308 to 0.2845) | 9 / 3,509 | 5.31 (3.62 to 7.69) | 0.156 (0.095 to 0.246) |
| Chikungunya-attributed death (H0) | 60-74 | 0.0943 (0.0825 to 0.1110) | 0.0895 (0.0783 to 0.1054) | -0.0048 (-5.1%) | 0.4729 (0.3245 to 0.7000) | 6 / 1,232 | 5.28 (3.61 to 7.65) | 0.383 (0.237 to 0.606) |
| Chikungunya-attributed death (H0) | 75+ | 0.5373 (0.4820 to 0.6192) | 0.5114 (0.4551 to 0.5919) | -0.0259 (-4.8%) | 2.5914 (1.8203 to 3.7298) | 6 / 319 | 5.07 (3.50 to 7.18) | 2.080 (1.304 to 3.196) |

The change in the reference risk is a difference between two separately fitted models and has no interval.

### 5.2 Nine-profile estimates, overall

| Outcome | Profile | N | Events | Crude risk, % | Standardised risk, % (95% CI) | Per 10,000 cases (95% CI) | RR vs none7 (95% CI) | RD vs none7, pp (95% CI) | Support |
|---|---|---|---|---|---|---|---|---|---|
| Hospitalisation (H2) | No recorded underlying conditions (reference) | 659,839 | 19,511 | 2.96 | 2.91 (2.87 to 2.95) | 290.7 (287.0 to 295.0) | 1 (reference) | 0 (reference) | adequate |
| Hospitalisation (H2) | Other conditions only | 8,267 | 623 | 7.54 | 7.32 (6.83 to 7.94) | 732.1 (683.0 to 793.6) | 2.52 (2.34 to 2.73) | 4.41 (3.92 to 5.03) | adequate |
| Hospitalisation (H2) | DM | 12,791 | 598 | 4.68 | 5.26 (4.75 to 5.91) | 526.4 (475.3 to 591.0) | 1.81 (1.63 to 2.03) | 2.36 (1.85 to 3.00) | adequate |
| Hospitalisation (H2) | HTN | 67,094 | 2,756 | 4.11 | 4.39 (4.05 to 4.80) | 438.7 (405.4 to 480.1) | 1.51 (1.39 to 1.65) | 1.48 (1.14 to 1.89) | adequate |
| Hospitalisation (H2) | CKD | 1,379 | 124 | 8.99 | 8.49 (7.23 to 10.15) | 848.8 (722.9 to 1015.0) | 2.92 (2.48 to 3.49) | 5.58 (4.32 to 7.24) | adequate |
| Hospitalisation (H2) | DM + HTN | 24,338 | 1,447 | 5.95 | 6.02 (5.19 to 7.16) | 602.3 (518.7 to 715.9) | 2.07 (1.78 to 2.46) | 3.12 (2.27 to 4.25) | adequate |
| Hospitalisation (H2) | DM + CKD | 262 | 27 | 10.31 | 9.63 (6.22 to 15.16) | 963.1 (622.0 to 1516.1) | 3.31 (2.13 to 5.20) | 6.72 (3.32 to 12.23) | adequate |
| Hospitalisation (H2) | HTN + CKD | 828 | 131 | 15.82 | 10.92 (8.49 to 14.47) | 1092.4 (849.0 to 1447.4) | 3.76 (2.92 to 4.97) | 8.02 (5.58 to 11.55) | adequate |
| Hospitalisation (H2) | DM + HTN + CKD | 1,270 | 146 | 11.50 | 8.52 (7.21 to 10.35) | 851.7 (721.1 to 1034.7) | 2.93 (2.47 to 3.55) | 5.61 (4.30 to 7.43) | adequate |
| Chikungunya-attributed death (H0) | No recorded underlying conditions (reference) | 846,427 | 492 | 0.058 | 0.065 (0.060 to 0.072) | 6.5 (6.0 to 7.2) | 1 (reference) | 0 (reference) | adequate |
| Chikungunya-attributed death (H0) | Other conditions only | 9,911 | 30 | 0.303 | 0.338 (0.238 to 0.490) | 33.8 (23.8 to 49.0) | 5.22 (3.57 to 7.50) | 0.273 (0.171 to 0.424) | adequate |
| Chikungunya-attributed death (H0) | DM | 15,302 | 53 | 0.346 | 0.262 (0.204 to 0.349) | 26.2 (20.4 to 34.9) | 4.05 (3.07 to 5.38) | 0.197 (0.137 to 0.283) | adequate |
| Chikungunya-attributed death (H0) | HTN | 79,512 | 228 | 0.287 | 0.172 (0.151 to 0.201) | 17.2 (15.1 to 20.1) | 2.65 (2.23 to 3.15) | 0.107 (0.085 to 0.135) | adequate |
| Chikungunya-attributed death (H0) | CKD | 1,640 | 12 | 0.732 | 0.543 (0.315 to 0.973) | 54.3 (31.5 to 97.3) | 8.39 (4.77 to 14.77) | 0.478 (0.249 to 0.905) | adequate |
| Chikungunya-attributed death (H0) | DM + HTN | 28,379 | 181 | 0.638 | 0.343 (0.299 to 0.409) | 34.3 (29.9 to 40.9) | 5.31 (4.39 to 6.42) | 0.279 (0.233 to 0.345) | adequate |
| Chikungunya-attributed death (H0) | DM + CKD | 313 | 4 | 1.278 | 0.673 (0.258 to 1.771) | 67.3 (25.8 to 177.1) | 10.40 (3.84 to 27.44) | 0.608 (0.191 to 1.704) | SPARSE (< 10 events) |
| Chikungunya-attributed death (H0) | HTN + CKD | 924 | 22 | 2.381 | 0.857 (0.563 to 1.298) | 85.7 (56.3 to 129.8) | 13.24 (8.48 to 20.02) | 0.792 (0.498 to 1.235) | adequate |
| Chikungunya-attributed death (H0) | DM + HTN + CKD | 1,535 | 28 | 1.824 | 1.089 (0.767 to 1.602) | 108.9 (76.7 to 160.2) | 16.83 (11.39 to 24.82) | 1.025 (0.699 to 1.536) | adequate |

Age-specific estimates for all 45 age x profile cells per outcome: `supplementary/age_specific_profile_estimates.csv` and `tables/TableS_All_Profile_Estimates_Overall_and_Age_ref7.csv`.

### 5.3 Seven shared profiles, old (B) and new (C) definitions, overall

B and C use exactly the same records and the same standardisation target. Counts and events of these profiles are identical under both definitions.

| Outcome | Profile | Events / N | Risk %, old (B) | Risk %, new (C) | Risk change, pp | RR vs None, old (B) | RR vs none7, new (C) | RR change | RD vs None pp, old (B) | RD vs none7 pp, new (C) | RD change, pp |
|---|---|---|---|---|---|---|---|---|---|---|---|
| Hospitalisation (H2) | DM | 598 / 12,791 | 5.27 (4.78 to 5.92) | 5.26 (4.75 to 5.91) | -0.007 | 1.78 (1.61 to 2.00) | 1.81 (1.63 to 2.03) | 1.8% | 2.31 (1.81 to 2.95) | 2.36 (1.85 to 3.00) | 0.049 |
| Hospitalisation (H2) | HTN | 2,756 / 67,094 | 4.40 (4.07 to 4.83) | 4.39 (4.05 to 4.80) | -0.015 | 1.49 (1.37 to 1.63) | 1.51 (1.39 to 1.65) | 1.6% | 1.44 (1.10 to 1.87) | 1.48 (1.14 to 1.89) | 0.041 |
| Hospitalisation (H2) | CKD | 124 / 1,379 | 8.48 (7.24 to 10.13) | 8.49 (7.23 to 10.15) | 0.003 | 2.86 (2.43 to 3.43) | 2.92 (2.48 to 3.49) | 2.0% | 5.52 (4.27 to 7.18) | 5.58 (4.32 to 7.24) | 0.059 |
| Hospitalisation (H2) | DM + HTN | 1,447 / 24,338 | 6.07 (5.21 to 7.25) | 6.02 (5.19 to 7.16) | -0.051 | 2.05 (1.75 to 2.45) | 2.07 (1.78 to 2.46) | 1.1% | 3.11 (2.24 to 4.28) | 3.12 (2.27 to 4.25) | 0.005 |
| Hospitalisation (H2) | DM + CKD | 27 / 262 | 9.53 (6.20 to 15.44) | 9.63 (6.22 to 15.16) | 0.102 | 3.22 (2.10 to 5.22) | 3.31 (2.13 to 5.20) | 3.0% | 6.57 (3.24 to 12.46) | 6.72 (3.32 to 12.23) | 0.158 |
| Hospitalisation (H2) | HTN + CKD | 131 / 828 | 10.85 (8.43 to 14.44) | 10.92 (8.49 to 14.47) | 0.070 | 3.66 (2.85 to 4.87) | 3.76 (2.92 to 4.97) | 2.6% | 7.89 (5.46 to 11.47) | 8.02 (5.58 to 11.55) | 0.126 |
| Hospitalisation (H2) | DM + HTN + CKD | 146 / 1,270 | 8.47 (7.19 to 10.25) | 8.52 (7.21 to 10.35) | 0.043 | 2.86 (2.42 to 3.46) | 2.93 (2.47 to 3.55) | 2.4% | 5.51 (4.22 to 7.27) | 5.61 (4.30 to 7.43) | 0.099 |
| Chikungunya-attributed death (H0) | DM | 53 / 15,302 | 0.261 (0.204 to 0.347) | 0.262 (0.204 to 0.349) | 0.0009 | 3.84 (2.92 to 5.08) | 4.05 (3.07 to 5.38) | 5.3% | 0.193 (0.135 to 0.278) | 0.197 (0.137 to 0.283) | 0.0041 |
| Chikungunya-attributed death (H0) | HTN | 228 / 79,512 | 0.171 (0.151 to 0.200) | 0.172 (0.151 to 0.201) | 0.0005 | 2.52 (2.12 to 2.96) | 2.65 (2.23 to 3.15) | 5.3% | 0.103 (0.081 to 0.131) | 0.107 (0.085 to 0.135) | 0.0037 |
| Chikungunya-attributed death (H0) | CKD | 12 / 1,640 | 0.543 (0.314 to 0.961) | 0.543 (0.315 to 0.973) | 0.0002 | 7.99 (4.55 to 14.03) | 8.39 (4.77 to 14.77) | 5.0% | 0.475 (0.247 to 0.892) | 0.478 (0.249 to 0.905) | 0.0034 |
| Chikungunya-attributed death (H0) | DM + HTN | 181 / 28,379 | 0.342 (0.299 to 0.406) | 0.343 (0.299 to 0.409) | 0.0013 | 5.04 (4.21 to 6.04) | 5.31 (4.39 to 6.42) | 5.4% | 0.274 (0.229 to 0.339) | 0.279 (0.233 to 0.345) | 0.0045 |
| Chikungunya-attributed death (H0) | DM + CKD | 4 / 313 | 0.672 (0.253 to 1.718) | 0.673 (0.258 to 1.771) | 0.0015 | 9.89 (3.64 to 24.98) | 10.40 (3.84 to 27.44) | 5.2% | 0.604 (0.184 to 1.649) | 0.608 (0.191 to 1.704) | 0.0048 |
| Chikungunya-attributed death (H0) | HTN + CKD | 22 / 924 | 0.855 (0.573 to 1.332) | 0.857 (0.563 to 1.298) | 0.0025 | 12.58 (8.18 to 19.34) | 13.24 (8.48 to 20.02) | 5.3% | 0.787 (0.505 to 1.264) | 0.792 (0.498 to 1.235) | 0.0057 |
| Chikungunya-attributed death (H0) | DM + HTN + CKD | 28 / 1,535 | 1.087 (0.758 to 1.599) | 1.089 (0.767 to 1.602) | 0.0027 | 16.00 (10.79 to 23.59) | 16.83 (11.39 to 24.82) | 5.2% | 1.019 (0.687 to 1.532) | 1.025 (0.699 to 1.536) | 0.0060 |

### 5.4 Six within-count contrasts

| Outcome | Contrast | RD pp, original A | RD pp, old B | RD pp, new C | C - B, pp | 95% CI excludes 0 (B / C) | Sparse |
|---|---|---|---|---|---|---|---|
| Hospitalisation (H2) | DM vs HTN | 0.87 (0.21 to 1.59) | 0.87 (0.22 to 1.58) | 0.88 (0.22 to 1.59) | 0.0081 | yes / yes | no |
| Hospitalisation (H2) | CKD vs HTN | 4.08 (2.82 to 5.75) | 4.08 (2.84 to 5.77) | 4.10 (2.74 to 5.75) | 0.0180 | yes / yes | no |
| Hospitalisation (H2) | CKD vs DM | 3.21 (1.84 to 4.94) | 3.21 (1.81 to 4.95) | 3.22 (1.82 to 4.91) | 0.0099 | yes / yes | no |
| Hospitalisation (H2) | DM+CKD vs DM+HTN | 3.46 (-0.09 to 9.38) | 3.46 (-0.07 to 9.36) | 3.61 (0.05 to 9.12) | 0.1531 | no / yes | no |
| Hospitalisation (H2) | HTN+CKD vs DM+HTN | 4.78 (2.14 to 8.45) | 4.78 (2.19 to 8.41) | 4.90 (2.22 to 8.52) | 0.1204 | yes / yes | no |
| Hospitalisation (H2) | HTN+CKD vs DM+CKD | 1.33 (-5.02 to 6.30) | 1.33 (-5.00 to 6.34) | 1.29 (-4.66 to 6.21) | -0.0327 | no / no | no |
| Chikungunya-attributed death (H0) | DM vs HTN | 0.090 (0.023 to 0.172) | 0.090 (0.026 to 0.174) | 0.090 (0.024 to 0.176) | 0.0003 | yes / yes | no |
| Chikungunya-attributed death (H0) | CKD vs HTN | 0.372 (0.135 to 0.799) | 0.372 (0.139 to 0.785) | 0.371 (0.138 to 0.801) | -0.0003 | yes / yes | no |
| Chikungunya-attributed death (H0) | CKD vs DM | 0.282 (0.031 to 0.705) | 0.282 (0.037 to 0.688) | 0.281 (0.024 to 0.705) | -0.0006 | yes / yes | no |
| Chikungunya-attributed death (H0) | DM+CKD vs DM+HTN | 0.329 (-0.098 to 1.363) | 0.329 (-0.108 to 1.354) | 0.330 (-0.096 to 1.428) | 0.0002 | no / no | yes (a profile with < 10 events) |
| Chikungunya-attributed death (H0) | HTN+CKD vs DM+HTN | 0.512 (0.213 to 0.954) | 0.512 (0.225 to 0.979) | 0.514 (0.211 to 0.943) | 0.0012 | yes / yes | no |
| Chikungunya-attributed death (H0) | HTN+CKD vs DM+CKD | 0.183 (-0.871 to 0.788) | 0.183 (-0.903 to 0.794) | 0.184 (-0.904 to 0.799) | 0.0010 | no / no | yes (a profile with < 10 events) |

One interval changes side of zero: DM+CKD vs DM+HTN (Hospitalisation (H2)): lower limit -0.067 under B and 0.048 under C, point estimate 3.46 and 3.61 pp. The lower limit lies at zero under both definitions and moved by about a tenth of a percentage point, against an interval roughly nine percentage points wide, so this is a borderline contrast under both definitions and not a change in the finding. The Bonferroni-simultaneous interval includes zero under both.

### 5.5 Age-specific estimates

| Outcome | Adequate (>=10 events and >=10 non-events) | Sparse (1-9 events) | No observed events |
|---|---|---|---|
| Hospitalisation (H2) | 39 | 6 | 0 |
| Chikungunya-attributed death (H0) | 16 | 17 | 12 |

| Outcome | Metric | Adequate cells (of 35) | Relative change C vs B, all 35 cells | Relative change C vs B, adequate cells |
|---|---|---|---|---|
| Hospitalisation (H2) | RD vs reference (percentage points) | 29 | -64.8% to 22.2% | -64.8% to 22.2% |
| Hospitalisation (H2) | RR vs reference | 29 | -0.5% to 7.4% | -0.5% to 5.1% |
| Hospitalisation (H2) | Standardised risk (%) | 29 | -2.4% to 6.0% | -2.4% to 3.7% |
| Chikungunya-attributed death (H0) | RD vs reference (percentage points) | 11 | 0.2% to 4.3% | 0.5% to 4.2% |
| Chikungunya-attributed death (H0) | RR vs reference | 11 | 5.0% to 5.4% | 5.0% to 5.4% |
| Chikungunya-attributed death (H0) | Standardised risk (%) | 11 | -0.4% to 1.0% | -0.1% to 0.9% |

Large relative changes in age-specific RDs occur only where the RD itself is close to zero; the absolute changes are in `comparison/shared_profiles_eight_vs_nine.csv`.

Estimates for other_only by age:

| Outcome | Age group | Events / N | Standardised risk, % | RR vs none7 | Support |
|---|---|---|---|---|---|
| Hospitalisation (H2) | 0-14 | 160 / 829 | 16.73 (14.70 to 19.05) | 2.23 (1.95 to 2.54) | Adequate |
| Hospitalisation (H2) | 15-39 | 203 / 3,177 | 6.50 (5.78 to 7.35) | 2.80 (2.49 to 3.17) | Adequate |
| Hospitalisation (H2) | 40-59 | 158 / 2,931 | 4.87 (4.23 to 5.59) | 2.45 (2.12 to 2.81) | Adequate |
| Hospitalisation (H2) | 60-74 | 68 / 1,069 | 6.11 (5.06 to 7.36) | 2.52 (2.06 to 3.06) | Adequate |
| Hospitalisation (H2) | 75+ | 34 / 261 | 12.61 (9.75 to 16.17) | 2.64 (2.03 to 3.39) | Adequate |
| Chikungunya-attributed death (H0) | 0-14 | 1 / 992 | 0.377 (0.254 to 0.581) | 5.26 (3.59 to 7.60) | Sparse |
| Chikungunya-attributed death (H0) | 15-39 | 8 / 3,859 | 0.155 (0.106 to 0.234) | 5.31 (3.62 to 7.69) | Sparse |
| Chikungunya-attributed death (H0) | 40-59 | 9 / 3,509 | 0.192 (0.131 to 0.285) | 5.31 (3.62 to 7.69) | Sparse |
| Chikungunya-attributed death (H0) | 60-74 | 6 / 1,232 | 0.473 (0.324 to 0.700) | 5.28 (3.61 to 7.65) | Sparse |
| Chikungunya-attributed death (H0) | 75+ | 6 / 319 | 2.591 (1.820 to 3.730) | 5.07 (3.50 to 7.18) | Sparse |

In the mortality model there is no profile-by-age interaction, so the age-specific RRs of a profile differ only through the standardisation and are close to the overall RR by construction; they are not independent age-specific evidence.

## 6. Where sparse data limit interpretation

- Overall: DM + CKD in the mortality analysis (4 events). The two within-count mortality contrasts involving DM + CKD are flagged sparse.
- other_only: 623 hospitalisations and 30 deaths overall. By age the mortality cells have 1, 8, 9, 6, 6 deaths (0-14, 15-39, 40-59, 60-74, 75+): all five are sparse and are not displayed in Figure 2B.
- Age x profile cells: hospitalisation 39 of 45 adequate; mortality 16 of 45 adequate, 12 with no observed deaths. Sparse cells are retained and flagged in every file and hidden only in Figure 2, by the existing rule.
- other_only is a heterogeneous group (liver, haematological, acid-peptic or autoimmune disease). Its estimate describes that mixture and not any single condition.

## 7. Separating the reference change from cohort changes

- **A0 vs A (reproduction).** Refitting the eight-profile models on this machine reproduces the stored original point estimates to a maximum relative difference of 1.4e-07, with identical counts. AIC, EDF and coefficient counts equal the original values. Interval limits differ by up to 3.5% (relative): they are Monte Carlo percentiles and the coefficient draws are not bit-identical across platforms. An earlier reconstruction with the original draws reproduced the original limits to < 1e-9 (`03_Output/primary_models_H2_H0_revision1/reconstruction/reconstruction_checks.csv`).
- **A vs B (cohort).** Removing the 4 (hospitalisation) and 4 (mortality) unclassifiable records, all without the event, changes no estimate by more than 0.004% (relative). A and B are not identical but are indistinguishable at reporting precision (`comparison/A_vs_B_cohort_effect_summary.csv`).
- **B vs C (reference split).** Hospitalisation: reference risk 2.96% to 2.91% (-1.9%); shared-profile absolute risks change by -0.84% to 1.07%; RRs change by 1.1% to 3.0%. Mortality: reference risk 0.0679% to 0.0647% (-4.7%); shared-profile absolute risks change by 0.04% to 0.38%; RRs change by 5.0% to 5.4%.
- These are numerical differences between separate fits. Shared draw indices do not give paired uncertainty, so no interval is attached to any between-model difference. Full table: `comparison/comparison_eight_vs_nine_profiles.csv`.

## 8. Sensitivity analyses (script 63 under nine profiles)

| Outcome | Model | Target | Max |log RR ratio| vs primary, nine profiles | Profile | Same, original eight profiles | RR other_only vs none7 | Non-reference RRs excluding 1 (of 8) |
|---|---|---|---|---|---|---|---|
| death | death_H0_k20 | full | 0.009 | DM+CKD | 0.009 | 5.21 (3.58 to 7.47) | 8 |
| death | death_fs_global | full | 0.296 | DM+CKD | 0.323 | 5.10 (3.72 to 7.87) | 8 |
| death | death_fs_original | full | 0.364 | HTN+CKD | 0.373 | 5.07 (3.78 to 7.91) | 8 |
| hosp | hosp_H0 | full | 0.233 | DM+HTN+CKD | 0.236 | 2.50 (2.33 to 2.67) | 8 |
| hosp | hosp_H2_C1_completeness70 | c1 | 0.066 | CKD | 0.070 | 2.59 (2.36 to 2.86) | 8 |
| hosp | hosp_H2_age15plus | age15 | 0.108 | HTN+CKD | 0.103 | 2.62 (2.39 to 2.87) | 8 |
| hosp | hosp_H2_k15 | full | 0.010 | DM+HTN | 0.013 | 2.52 (2.35 to 2.73) | 8 |
| hosp | hosp_H2_k5 | full | 0.036 | HTN | 0.041 | 2.52 (2.35 to 2.72) | 8 |
| hosp | hosp_H2_sp_x0.25 | full | 0.038 | DM+HTN | 0.037 | 2.52 (2.33 to 2.70) | 8 |
| hosp | hosp_H2_sp_x4 | full | 0.049 | DM+HTN+CKD | 0.055 | 2.52 (2.34 to 2.72) | 8 |

- State-year completeness was derived from the full eligible population, as in the original analysis: 120 of 242 state-years qualify, and the set is identical if unclassifiable records are removed first. The restricted cohorts differ from the original definitions only by unclassifiable records (C1: 510,051 to 510,047; age 15+: 690,232 to 690,229).
- The pattern of sensitivity to model specification matches the original eight-profile run. As before, the largest departures are for the alternative age-interaction structures and concern the sparsest profiles.

## 9. Verification

- Independent verification (`validation/final_verification_checks.csv`): **130 of 130 checks passed**.
- Synthetic tests: 27 nine-profile tests passed (27 checks: nine assignments, missing / unknown / invalid edge cases, exhaustive enumeration of 78,125 code combinations, table identities, original regression tests).
- Covered: 9 overall and 45 age x profile rows per outcome before display filters; reference RR = 1 and RD = 0 (tables and every draw); RR, RD and all limits recomputed from stored draws; risks within bounds and finite; ordered intervals; event totals; table-figure agreement; overall risk = target-weighted mean of age-specific risks at point and draw level (tolerance 1e-12); frequency-weighted = individual-level standardisation (tolerance 1e-8); draws regenerate from saved model, covariance and seed; original outputs and scripts unmodified.
- Monte Carlo check (first 1,000 vs 4,000 draws): interval limits within 2.5% for profiles with at least 10 events (tolerance 5%); 4.4% for the sparse profile (reported, not tested, as in the original).
- Rendered Figures 1-3, the supplementary RR figures and Tables 1-2 were inspected: nine profiles present where applicable, no clipped interval among displayed cells, no overlapping labels. Figure 2 legend was rebuilt as a single two-row legend.
- Failed or unavailable checks: none failed. The historical caches `01_Data/core_profile_rr_hosp.RData` and `core_profile_rr_death.RData` are absent on this machine; the checks that used them were replaced by comparisons with the stored original estimate and support files and with the original Table 1.

## 10. Remaining issues and changes to conclusions

- **Conclusions about DM, HTN and CKD are unchanged in direction and ordering.** Absolute risks of the seven shared profiles are essentially unchanged; RRs are 1.1% to 3.0% (hospitalisation) and 5.0% to 5.4% (mortality) relative to the old values because the reference risk changed. The six direct within-count RDs change by at most 0.15 pp (hospitalisation) and 0.0012 pp (mortality), with the same signs.
- **New finding to be decided on by the authors:** cases with other conditions only have a standardised hospitalisation risk of 7.32 (6.83 to 7.94)% and death risk of 0.338 (0.238 to 0.490)%, i.e. RR 2.52 (2.34 to 2.73) and 5.22 (3.57 to 7.50) versus no recorded underlying conditions. The mortality estimate rests on 30 deaths.
- Recording of the four other conditions may be differential (more complete in hospitalised or severe cases); this would inflate the other_only risk and slightly lower the reference risk. It cannot be assessed from these fields alone.
- The other four conditions are not adjusted for within the core-positive profiles. A covariate-adjusted analysis should remain separate.
- This run uses the original mortality endpoint (all recorded chikungunya-attributed deaths) and ages 0-100, as instructed. The later v2-v4 analyses use an 84-day endpoint and other age restrictions; the nine-profile split has not been applied to them.
- Table 2 keeps the original four-column format. RD, crude risk and risk per 10,000 are in the CSV tables; the title, legend and note texts are drafts for author review.
- Fitted model objects embed the individual-level model frame, are confined to `models/` and are git-ignored (never shared); all other outputs are aggregate. Stages rerun with `--from` write their environment to `logs/run_environment_from_<stage>.txt`; `logs/run_environment.txt` describes the full run that fitted the models.

## 11. Output locations

| Folder | Contents |
|---|---|
| models/ | `model_provenance.csv`; two fitted nine-profile GAMs (git-ignored, do not share) |
| estimates/ | Overall and age-specific risks, RRs and RDs; `overall_profile_estimates_full.csv`; within-count contrasts; support counts; coefficient draws; standardised-risk draws |
| supplementary/ | All 45 age x profile estimates per outcome with support flags; sensitivity estimates; age-specific RR figures |
| figures/ | Figures 1-3 (PDF, PNG 600 dpi, SVG) and plotted-value CSVs; cohort-selection flowchart `SuppFigure_Cohort_Flowchart_ref7` and its attrition CSV |
| tables/ | Table 1 and Table 2 (DOCX, PNG, validated CSV); full overall-and-age estimates table |
| legends/ | Title and legend DOCX for Figures 1-3 and the flowchart; Markdown copy of all legends and notes |
| validation/ | Cohort reconciliation; old-by-new cross-tabulations; split summary; inclusion comparison; model diagnostics; identities; Monte Carlo check; cross-figure checks; sensitivity fits; `final_verification_checks.csv` |
| comparison/ | `comparison_eight_vs_nine_profiles.csv` (main comparison CSV); reference risks; shared profiles; within-count RDs; A vs stored original; A vs B; estimates of A and B |
| logs/ | Stage logs, `run_environment.txt`, `run_summary.csv` |
