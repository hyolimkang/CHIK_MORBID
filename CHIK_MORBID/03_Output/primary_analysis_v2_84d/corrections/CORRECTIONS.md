# Correction log (2026-12)

## 1. Within-count RR confidence intervals (`pm_contrasts()`)

- **Error.** In `primary_models_functions.R`, the RR draw vector was named `rr`. Inside `dplyr::tibble()`, the point-estimate column `rr` was created first, so `qq(rr, 0.025)` and `qq(rr, 0.975)` took quantiles of the scalar point estimate. As a result, `rr_lower = rr = rr_upper` for every within-count contrast.
- **Affected.**
  - Columns `rr_lower` and `rr_upper` of `estimates/within_count_marginal_RDs.csv` (12 rows) and `sensitivity/sensitivity_within_count_contrasts.csv` (108 rows).
  - The same columns of the original validated `03_Output/primary_models_H2_H0_final/estimates/within_count_standardised_RDs.csv` (12 rows). That file is not modified.
  - The within-count RRs are not shown in any figure. Figure 3 uses RDs only.
- **Not affected.** RR point estimates, all RD columns (pointwise and Bonferroni-simultaneous), and the overall and age-specific estimates.
- **Fix.**
  - Draw vectors are renamed `rd_draws` and `rr_draws`, and simultaneous RR limits are added.
  - The tables were regenerated from the saved standardised-risk draws.
  - Pre-correction copies are kept in this folder, and `within_count_RR_CI_correction_log.csv` lists the before and after values.
  - Corrected RR CIs for the original analysis are in `original_analysis_within_count_RR_CI_corrected.csv`. They are computed from its original models and original draws, and the recomputed RD CIs equal the validated file.
- **Regression tests.** `02_Script/tests/test_primary_models_functions.R` includes a static check against column/local-variable shadowing in all `pm_*` functions (with a positive control), plus functional CI-equals-draw-quantile tests.

## 2. Infant HTN concentration percentages (script 73, `2_2f`)

- **Error.** The `ifelse()`-based `pct()` returned `length(n)` values. With a vector of counts over a scalar total, the first share was recycled, so every row repeated it.
- **Fix.** `pct()` is now vectorised (`rep_len`), and `2_2f` uses `100 * n / sum(n)`. The counts were already correct: 214 coded exactly 1 day and 207 otherwise, 421 in total. Shares now sum to 100% within each dimension.
- **Checked.** No other output of scripts 72–73 changed. Every other `pct()` call there has a numerator and denominator of the same length, or scalar ones.
