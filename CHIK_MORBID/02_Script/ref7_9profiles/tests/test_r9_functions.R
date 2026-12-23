# ---------------------------------------------------------------------------
# ref7_9profiles/tests/test_r9_functions.R
#
# Tests for r9_functions.R on EXPLICITLY SYNTHETIC examples (no SINAN records).
#   R1  each of the nine assignments, one synthetic case per profile
#   R2  missing / unknown / invalid edge cases of the four additional fields
#   R3  core-positive profiles ignore the four additional fields
#   R4  exhaustive enumeration of {yes, no, unknown, NA, invalid}^7 against an
#       independently written row-wise reference implementation
#   R5  exactly one profile per classified row; no missing value becomes "no"
#   R6  summary tables: reference RR = 1 / RD = 0, limits = draw quantiles,
#       formula identities, six contrasts unchanged and free of the two
#       zero-core-condition profiles
#   R7  no tibble/mutate/summarise column shadows a local variable in r9_*
#       (detector of tests/test_primary_models_functions.R)
# Run: Rscript 02_Script/ref7_9profiles/tests/test_r9_functions.R
# ---------------------------------------------------------------------------

suppressPackageStartupMessages({ library(dplyr); library(purrr) })
if (!exists("r9_classify")) source("02_Script/ref7_9profiles/r9_functions.R")

r9_tr <- list()
r9_check <- function(test, check, pass, detail = "") {
  r9_tr[[length(r9_tr) + 1]] <<- tibble::tibble(test = test, check = check, pass = isTRUE(pass),
                                                detail = as.character(detail))
}
cls <- function(dm, htn, ckd, hep = "no", hem = "no", pep = "no", aut = "no")
  r9_classify(dm, htn, ckd, hep, hem, pep, aut)

## ---- R1 nine assignments (synthetic) ----
syn <- tibble::tribble(
  ~dm,  ~htn, ~ckd, ~hep, ~hem, ~pep, ~aut, ~expected,
  "no", "no", "no", "no", "no", "no", "no", "none7",
  "no", "no", "no", "yes", "no", "no", "no", "other_only",
  "yes", "no", "no", "no", "no", "no", "no", "DM",
  "no", "yes", "no", "no", "no", "no", "no", "HTN",
  "no", "no", "yes", "no", "no", "no", "no", "CKD",
  "yes", "yes", "no", "no", "no", "no", "no", "DM+HTN",
  "yes", "no", "yes", "no", "no", "no", "no", "DM+CKD",
  "no", "yes", "yes", "no", "no", "no", "no", "HTN+CKD",
  "yes", "yes", "yes", "no", "no", "no", "no", "DM+HTN+CKD")
got <- with(syn, r9_classify(dm, htn, ckd, hep, hem, pep, aut))
r9_check("R1", "Nine synthetic cases map to the nine profiles in the specified order",
         identical(got, syn$expected) && identical(syn$expected, profile9_levels), paste(got, collapse = ","))

## ---- R2 edge cases of the additional fields (old None group) ----
edge <- list(
  list("each single additional yes -> other_only",
       identical(c(cls("no", "no", "no", hep = "yes"), cls("no", "no", "no", hem = "yes"),
                   cls("no", "no", "no", pep = "yes"), cls("no", "no", "no", aut = "yes")), rep("other_only", 4))),
  list("yes + unknown elsewhere -> other_only (a definite yes suffices)",
       cls("no", "no", "no", hep = "yes", hem = "unknown") == "other_only"),
  list("yes + NA elsewhere -> other_only", cls("no", "no", "no", aut = "yes", pep = NA) == "other_only"),
  list("yes + invalid code elsewhere -> other_only", cls("no", "no", "no", hem = "yes", hep = "0") == "other_only"),
  list("all four yes -> other_only", cls("no", "no", "no", "yes", "yes", "yes", "yes") == "other_only"),
  list("no yes, one unknown -> unclassifiable", cls("no", "no", "no", aut = "unknown") == "unclassifiable"),
  list("no yes, one NA -> unclassifiable (not none7)", cls("no", "no", "no", hep = NA) == "unclassifiable"),
  list("no yes, invalid code -> unclassifiable", cls("no", "no", "no", pep = "0") == "unclassifiable" &&
         cls("no", "no", "no", pep = "") == "unclassifiable"),
  list("all four missing -> unclassifiable", cls("no", "no", "no", NA, NA, NA, NA) == "unclassifiable"),
  list("core unknown -> NA (outside the eligible population)", is.na(cls("unknown", "no", "no")) &&
         is.na(cls("no", NA, "no")) && is.na(cls("yes", "yes", "unknown", "yes"))))
for (e in edge) r9_check("R2", e[[1]], e[[2]])

## ---- R3 core-positive profiles ignore the additional fields ----
r9_check("R3", "DM + liver disease, no HTN/CKD -> DM", cls("yes", "no", "no", hep = "yes") == "DM")
r9_check("R3", "All seven conditions -> DM+HTN+CKD", cls("yes", "yes", "yes", "yes", "yes", "yes", "yes") == "DM+HTN+CKD")
r9_check("R3", "Core-positive with missing/unknown/invalid additional fields keeps its profile",
         identical(c(cls("no", "yes", "no", hep = NA), cls("no", "no", "yes", hem = "unknown"),
                     cls("yes", "yes", "no", NA, NA, NA, NA), cls("no", "yes", "yes", pep = "0"),
                     cls("yes", "no", "yes", aut = "unknown")),
                   c("HTN", "CKD", "DM+HTN", "HTN+CKD", "DM+CKD")))

## ---- R4 exhaustive enumeration vs independent row-wise reference ----
vals <- c("yes", "no", "unknown", NA, "0")
grid <- expand.grid(rep(list(vals), 7), stringsAsFactors = FALSE)
names(grid) <- c("dm", "htn", "ckd", "hep", "hem", "pep", "aut")
ref_one <- function(r) {            # deliberately written differently from r9_classify
  core <- r[1:3]; oth <- r[4:7]
  if (any(is.na(core)) || !all(core %in% c("yes", "no"))) return(NA_character_)
  key <- paste(c("DM", "HTN", "CKD")[core == "yes"], collapse = "+")
  if (nzchar(key)) return(key)
  if (any(!is.na(oth) & oth == "yes")) return("other_only")
  if (all(!is.na(oth) & oth == "no")) return("none7")
  "unclassifiable"
}
ref_out <- apply(as.matrix(grid), 1, ref_one)
fast <- with(grid, r9_classify(dm, htn, ckd, hep, hem, pep, aut))
r9_check("R4", sprintf("All %d combinations of {yes,no,unknown,NA,invalid}^7 match the reference implementation",
                       nrow(grid)), identical(fast, unname(ref_out)), sum(!(fast %in% ref_out | is.na(fast))))

## ---- R5 partition properties on the enumeration ----
elig <- grid$dm %in% c("yes", "no") & grid$htn %in% c("yes", "no") & grid$ckd %in% c("yes", "no")
r9_check("R5", "Every eligible combination gets exactly one of nine profiles or 'unclassifiable'",
         all(fast[elig] %in% c(profile9_levels, "unclassifiable")) && !anyNA(fast[elig]) && all(is.na(fast[!elig])))
none7_rows <- grid[which(fast == "none7"), ]
r9_check("R5", "none7 only when all seven fields are explicitly 'no' (no missing value treated as no)",
         nrow(none7_rows) == 1 && all(none7_rows == "no"))
old <- ifelse(!elig, NA, ifelse(grid$dm == "no" & grid$htn == "no" & grid$ckd == "no", "None", "core+"))
r9_check("R5", "Old None = none7 + other_only + unclassifiable; core-positive rows keep their profile",
         all(fast[which(old == "None")] %in% c("none7", "other_only", "unclassifiable")) &&
           all(fast[which(old == "core+")] %in% core_positive_levels))

## ---- R6 summary tables on synthetic draws ----
set.seed(20261222)
B <- 2000; groups <- c("g1", "g2")
base_risk <- setNames(c(0.02, 0.03, 0.04, 0.03, 0.08, 0.05, 0.09, 0.10, 0.07), profile9_levels)
draws_age <- array(NA_real_, c(B, 2, 9), dimnames = list(NULL, groups, profile9_levels))
for (g in 1:2) for (p in 1:9) draws_age[, g, p] <- stats::plogis(stats::qlogis(base_risk[p] * g) + stats::rnorm(B, 0, 0.15))
n_age <- c(g1 = 600, g2 = 400); wa <- n_age / sum(n_age)
point_age <- t(sapply(groups, function(g) stats::plogis(stats::qlogis(base_risk * which(groups == g)))))
dimnames(point_age) <- list(groups, profile9_levels)
s <- list(point = colSums(point_age * wa), draws = apply(draws_age, c(1, 3), function(v) sum(v * wa)),
          point_age = point_age, draws_age = draws_age, n_target = sum(n_age), n_age = n_age)
support <- tibble::tibble(profile = profile9_levels, n_cases = 100L, n_events = c(50L, 5L, rep(20L, 7)),
                          n_nonevents = 100L - c(50L, 5L, rep(20L, 7)))
ov <- r9_overall_table(s, "test", "test", support, "none7")
r9_check("R6", "Overall table: 9 rows; reference RR = 1 and RD = 0 with zero-width intervals",
         nrow(ov) == 9 && with(ov[ov$profile == "none7", ], rr == 1 && rr_lower == 1 && rr_upper == 1 &&
                                 rd_pp == 0 && rd_lower_pp == 0 && rd_upper_pp == 0))
r9_check("R6", "Overall table: RR = risk / risk(none7); RD = 100 x [risk - risk(none7)]; per 10,000 = 1e4 x risk",
         isTRUE(all.equal(ov$rr, ov$risk / ov$risk[1], tolerance = 0)) &&
           isTRUE(all.equal(ov$rd_pp, 100 * (ov$risk - ov$risk[1]), tolerance = 0)) &&
           isTRUE(all.equal(ov$risk_per_10000, 1e4 * ov$risk, tolerance = 0)))
r9_check("R6", "Overall table: limits equal quantiles of draw-level risks, ratios and differences; non-zero width",
         isTRUE(all.equal(ov$risk_lower, unname(apply(s$draws, 2, qq, 0.025)), tolerance = 0)) &&
           isTRUE(all.equal(ov$rr_upper, unname(apply(s$draws / s$draws[, "none7"], 2, qq, 0.975)), tolerance = 0)) &&
           isTRUE(all.equal(ov$rd_lower_pp, 100 * unname(apply(s$draws - s$draws[, "none7"], 2, qq, 0.025)), tolerance = 0)) &&
           all((ov$rr_upper - ov$rr_lower)[ov$profile != "none7"] > 0))
ag <- r9_age_table(s, "test", "test", "none7")
g2 <- dplyr::filter(ag, age_group == "g2", profile == "other_only")
r9_check("R6", "Age table: 2 x 9 rows; other_only vs none7 limits equal draw quantiles",
         nrow(ag) == 18 &&
           isTRUE(all.equal(g2$rr_upper, qq(draws_age[, "g2", "other_only"] / draws_age[, "g2", "none7"], 0.975), tolerance = 0)) &&
           isTRUE(all.equal(g2$rd_lower_pp, 100 * qq(draws_age[, "g2", "other_only"] - draws_age[, "g2", "none7"], 0.025), tolerance = 0)) &&
           g2$rr_upper > g2$rr_lower)
con <- r9_contrasts(s, "test", "test", support)
exp_con <- purrr::pmap_dfr(contrast_defs, function(group, profile_a, profile_b) {
  rrd <- s$draws[, profile_a] / s$draws[, profile_b]; rdd <- 100 * (s$draws[, profile_a] - s$draws[, profile_b])
  tibble::tibble(lo = qq(rrd, 0.025), hi = qq(rrd, 0.975), rd_lo = qq(rdd, 0.025), rd_hi = qq(rdd, 0.975),
                 rd_s = qq(rdd, 0.05 / 12))
})
r9_check("R6", "Contrasts: the original six, in order, without none7 / other_only",
         nrow(con) == 6 && identical(con$profile_a, contrast_defs$profile_a) &&
           identical(con$profile_b, contrast_defs$profile_b) &&
           !any(c(con$profile_a, con$profile_b) %in% c("none7", "other_only", "None")))
r9_check("R6", "Contrasts: RD/RR limits equal quantiles of paired draws; Bonferroni level 1 - 0.05/6",
         isTRUE(all.equal(con$rr_lower, exp_con$lo, tolerance = 0)) && isTRUE(all.equal(con$rr_upper, exp_con$hi, tolerance = 0)) &&
           isTRUE(all.equal(con$rd_lower_pp, exp_con$rd_lo, tolerance = 0)) &&
           isTRUE(all.equal(con$rd_upper_pp, exp_con$rd_hi, tolerance = 0)) &&
           isTRUE(all.equal(con$rd_lower_simult_pp, exp_con$rd_s, tolerance = 0)))
## Generic functions reproduce the validated eight-profile functions.
s8 <- list(point = s$point[-2], draws = s$draws[, -2], point_age = s$point_age[, -2], draws_age = s$draws_age[, , -2],
           n_target = s$n_target, n_age = s$n_age)
for (nm in c("point", "draws", "point_age", "draws_age")) {
  if (is.null(dim(s8[[nm]]))) names(s8[[nm]]) <- core_profile_levels
  else dimnames(s8[[nm]])[[length(dim(s8[[nm]]))]] <- core_profile_levels
}
sup8 <- tibble::tibble(core_profile = core_profile_levels, n_cases = 100L, n_events = 20L, n_nonevents = 80L)
old_ov <- pm_overall_table(s8, "t", "t", sup8); new_ov <- r9_overall_table(s8, "t", "t", dplyr::rename(sup8, profile = core_profile), "None")
old_con <- pm_contrasts(s8, "t", "t", sup8); new_con <- r9_contrasts(s8, "t", "t", dplyr::rename(sup8, profile = core_profile))
old_ag <- pm_age_table(s8, "t", "t"); new_ag <- r9_age_table(s8, "t", "t", "None")
eq0 <- function(a, b) isTRUE(all.equal(unname(a), unname(b), tolerance = 0))
r9_check("R6", "Generic tables equal pm_overall_table / pm_age_table / pm_contrasts on eight profiles",
         eq0(old_ov$rr_lower, new_ov$rr_lower) && eq0(old_ov$risk_upper, new_ov$risk_upper) &&
           eq0(old_ov$rd_vs_none_upper_pp, new_ov$rd_upper_pp) && eq0(old_con$rd_lower_pp, new_con$rd_lower_pp) &&
           eq0(old_con$rr_upper_simult, new_con$rr_upper_simult) && eq0(old_ag$rr_lower, new_ag$rr_lower) &&
           eq0(old_ag$rd_upper_pp, new_ag$rd_upper_pp) && eq0(old_ag$std_risk_pct, new_ag$std_risk_pct))

## ---- R7 shadowing detector on r9_* functions ----
local({
  env <- new.env()
  sys.source("02_Script/tests/test_primary_models_functions.R", envir = env)
  funs <- ls(envir = globalenv(), pattern = "^r9_")
  funs <- funs[vapply(funs, function(f) is.function(get(f, envir = globalenv())), logical(1))]
  findings <- unlist(lapply(funs, function(f) env$shadow_findings(get(f, envir = globalenv()), f)))
  r9_check("R7", paste("No column shadows a local variable in", length(funs), "r9_* functions"),
           length(findings) == 0, paste(findings, collapse = " | "))
  r9_check("R7", "Original eight-profile regression tests still pass", all(env$test_results$pass),
           paste(sum(env$test_results$pass), "/", nrow(env$test_results)))
})

r9_test_results <- dplyr::bind_rows(r9_tr)
if (sys.nframe() == 0) {
  print(as.data.frame(r9_test_results[, c("test", "check", "pass")]), right = FALSE)
  if (!all(r9_test_results$pass)) stop("Nine-profile tests failed")
  message("All ", nrow(r9_test_results), " nine-profile tests passed")
}
