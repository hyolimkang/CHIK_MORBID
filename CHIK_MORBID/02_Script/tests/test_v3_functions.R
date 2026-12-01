# ---------------------------------------------------------------------------
# tests/test_v3_functions.R
#
# Regression tests for v3_functions.R.
#   V1  v3_pct(): vectorised, incl. a scalar denominator (the 2026-12-01 v3
#       error: ifelse() took its length from the scalar test, so
#       v3_pct(n, sum(n)) returned one value recycled over every row),
#       zero / NA denominators, and the v2 2_2f case (shares sum to 100).
#   V2  v3_wilson(): same recycling with a scalar denominator.
#   V3  v3_code_flags(): only "1" is yes, only "1"/"2" recorded; 9, blank,
#       NA (absent field) never yes; all-yes requires every field.
#   V4  v3_restriction(): four mutually exclusive categories.
#   V5  The v2 regression tests (pm_contrasts() RR intervals, shadowing
#       detector) still pass with v3_functions.R sourced.
# Run: Rscript 02_Script/tests/test_v3_functions.R
# ---------------------------------------------------------------------------

suppressPackageStartupMessages({ library(dplyr) })
source("02_Script/v3_functions.R")
vt <- list()
vcheck <- function(test, check, pass) vt[[length(vt) + 1]] <<- tibble::tibble(test = test, check = check, pass = isTRUE(pass))

## V1
n <- c(214, 207)
vcheck("V1", "Scalar denominator: one value per numerator", length(v3_pct(n, sum(n))) == 2)
vcheck("V1", "Scalar denominator: shares sum to 100 (v2 2_2f case: 214 + 207 = 421)", abs(sum(v3_pct(n, sum(n))) - 100) < 1e-12)
vcheck("V1", "Scalar denominator: values", isTRUE(all.equal(v3_pct(n, sum(n)), 100 * n / 421)))
vcheck("V1", "Vector denominators element-wise", isTRUE(all.equal(v3_pct(c(1, 2, 3), c(10, 20, 0)), c(10, 10, NA_real_))))
vcheck("V1", "NA denominator gives NA", is.na(v3_pct(1, NA)))
vcheck("V1", "Inside mutate() with sum()", {
  d <- dplyr::tibble(k = c(5, 15, 30)) |> dplyr::mutate(p = v3_pct(k, sum(k)))
  isTRUE(all.equal(d$p, c(10, 30, 60)))
})
## V2
w <- v3_wilson(c(1, 5, 50), 100)
vcheck("V2", "Wilson with scalar denominator returns one interval per numerator", length(w$lo) == 3 && length(w$hi) == 3)
vcheck("V2", "Wilson limits bracket the proportion", all(w$lo <= c(1, 5, 50) & w$hi >= c(1, 5, 50)))
vcheck("V2", "Wilson lower limit increases with k", all(diff(w$lo) > 0))
## V3
codes <- rbind(rep("1", 3), c("1", "1", "9"), c("1", "1", ""), c("1", "1", NA), c("2", "1", "1"), c("1", "1", "2"))
f <- v3_code_flags(codes, "x")
vcheck("V3", "Only all-'1' row is all-yes", identical(f$x_all_yes, c(TRUE, FALSE, FALSE, FALSE, FALSE, FALSE)))
vcheck("V3", "Recorded = codes 1/2 only", identical(f$x_n_recorded, c(3L, 2L, 2L, 2L, 3L, 3L)))
vcheck("V3", "NA = structurally absent field (not available)", identical(f$x_n_available, c(3L, 3L, 3L, 2L, 3L, 3L)))
vcheck("V3", "Cleaned-value rule: unknown and NA never yes",
       identical(v3_flag_all7_cleaned(as.data.frame(setNames(as.list(c(rep("yes", 6), "unknown")), unname(v3_comorb)))), FALSE))
## V4
r <- v3_restriction(c(TRUE, TRUE, FALSE, FALSE), c(TRUE, FALSE, TRUE, FALSE))
vcheck("V4", "Four mutually exclusive categories", identical(as.character(r), v3_restriction_levels[c(4, 2, 3, 1)]))
## V5
source("02_Script/tests/test_primary_models_functions.R")
vcheck("V5", "v2 regression tests pass", all(test_results$pass))

v3_test_results <- dplyr::bind_rows(vt)
print(as.data.frame(v3_test_results), right = FALSE)
dir.create(file.path(pm3_dir, "validation"), recursive = TRUE, showWarnings = FALSE)
readr::write_csv(v3_test_results, file.path(pm3_dir, "validation", "tests_v3_functions.csv"))
if (!all(v3_test_results$pass)) stop("v3 regression tests failed")
