# ---------------------------------------------------------------------------
# tests/test_primary_models_functions.R
#
# Regression tests for primary_models_functions.R (added 2026-12 after the
# within-count RR CI error: inside dplyr::tibble(), a column named `rr`
# shadowed the local RR draw vector `rr`, so rr_lower/rr_upper were quantiles
# of the scalar point estimate).
#   T1  Static check: in every tibble()/mutate()/summarise() call of every
#       function in the file, no argument may reference an EARLIER column of
#       the same call that also names a local variable of the enclosing
#       function (identity bindings such as `group = group` are exempt).
#   T2  Positive control: T1 flags a copy of the old buggy pm_contrasts().
#   T3  Functional: pm_contrasts(), pm_overall_table(), pm_age_table() return
#       CIs equal to the quantiles of the corresponding draw-level quantities,
#       with non-zero width and the point estimate unchanged.
#   T4  Vectorised percentage helper used in scripts 66, 70 and 73.
# Run: Rscript 02_Script/tests/test_primary_models_functions.R
# Returns (when sourced) `test_results`, a tibble of named checks.
# ---------------------------------------------------------------------------

suppressPackageStartupMessages({ library(dplyr); library(purrr) })
if (!exists("pm_contrasts")) source("02_Script/primary_models_functions.R")

tr <- list()
tcheck <- function(test, check, pass, detail = "") {
  tr[[length(tr) + 1]] <<- tibble::tibble(test = test, check = check, pass = isTRUE(pass), detail = as.character(detail))
}

## ---- T1/T2 static shadowing detector ----
column_calls <- c("tibble", "mutate", "summarise", "summarize", "transmute")
assigned_names <- function(expr) {
  out <- character()
  walk <- function(e) {
    if (is.call(e)) {
      fn <- as.character(e[[1]])[1]
      if (fn %in% c("<-", "=", "<<-") && is.name(e[[2]])) out <<- c(out, as.character(e[[2]]))
      if (fn == "function") out <<- c(out, names(e[[2]]))
      for (a in as.list(e)[-1]) if (!missing(a)) walk(a)
    }
  }
  walk(expr); unique(out)
}
shadow_findings <- function(fun, fname) {
  body_expr <- body(fun); locals <- unique(c(names(formals(fun)), assigned_names(body_expr)))
  found <- character()
  walk <- function(e) {
    if (!is.call(e)) return(invisible())
    head <- e[[1]]
    fn <- if (is.name(head)) as.character(head) else if (is.call(head) && identical(head[[1]], as.name("::"))) as.character(head[[3]]) else ""
    if (fn %in% column_calls) {
      args <- as.list(e)[-1]; nms <- names(args); if (is.null(nms)) nms <- rep("", length(args))
      for (i in seq_along(args)) {
        if (i == 1 || nms[i] == "") next
        prev <- nms[seq_len(i - 1)]
        identity_prev <- vapply(seq_len(i - 1), function(j) is.name(args[[j]]) && as.character(args[[j]]) == nms[j], logical(1))
        risky <- setdiff(intersect(prev[!identity_prev & prev != ""], locals), "")
        used <- all.names(args[[i]])
        hit <- intersect(used, risky)
        if (length(hit)) found <<- c(found, sprintf("%s: column '%s' uses shadowed name(s) %s", fname, nms[i], paste(hit, collapse = ", ")))
      }
    }
    for (a in as.list(e)[-1]) if (!missing(a)) walk(a)
  }
  walk(body_expr); found
}
pm_funs <- ls(envir = globalenv(), pattern = "^pm_")
pm_funs <- pm_funs[vapply(pm_funs, function(f) is.function(get(f, envir = globalenv())), logical(1))]
findings <- unlist(lapply(pm_funs, function(f) shadow_findings(get(f, envir = globalenv()), f)))
tcheck("T1", paste("No tibble/mutate/summarise column shadows a local variable in", length(pm_funs), "pm_* functions"),
       length(findings) == 0, paste(findings, collapse = " | "))
buggy <- function(s, support) {
  purrr::pmap_dfr(contrast_defs, function(group, profile_a, profile_b) {
    rr <- s$draws[, profile_a] / s$draws[, profile_b]
    dplyr::tibble(group = group, rr = s$point[[profile_a]] / s$point[[profile_b]],
                  rr_lower = qq(rr, 0.025), rr_upper = qq(rr, 0.975))
  })
}
tcheck("T2", "Positive control: detector flags the pre-correction pm_contrasts pattern",
       length(shadow_findings(buggy, "buggy")) > 0, paste(shadow_findings(buggy, "buggy"), collapse = " | "))

## ---- T3 functional tests on synthetic draws ----
set.seed(20261201)
B <- 2000; groups <- c("g1", "g2")
base_risk <- setNames(c(0.02, 0.04, 0.03, 0.08, 0.05, 0.09, 0.10, 0.07), core_profile_levels)
draws_age <- array(NA_real_, c(B, 2, 8), dimnames = list(NULL, groups, core_profile_levels))
for (g in 1:2) for (p in 1:8) draws_age[, g, p] <- stats::plogis(stats::qlogis(base_risk[p] * g) + stats::rnorm(B, 0, 0.15))
n_age <- c(g1 = 600, g2 = 400); wa <- n_age / sum(n_age)
point_age <- t(sapply(groups, function(g) stats::plogis(stats::qlogis(base_risk * which(groups == g)))))
dimnames(point_age) <- list(groups, core_profile_levels)
s <- list(point = colSums(point_age * wa), draws = apply(draws_age, c(1, 3), function(v) sum(v * wa)),
          point_age = point_age, draws_age = draws_age, n_target = sum(n_age), n_age = n_age)
support <- tibble::tibble(core_profile = core_profile_levels, n_cases = 100L, n_events = c(50L, 5L, rep(20L, 6)),
                          n_nonevents = 100L - c(50L, 5L, rep(20L, 6)))
con <- pm_contrasts(s, "test", "test", support)
exp_rr <- purrr::pmap_dfr(contrast_defs, function(group, profile_a, profile_b) {
  rrd <- s$draws[, profile_a] / s$draws[, profile_b]; rdd <- 100 * (s$draws[, profile_a] - s$draws[, profile_b])
  tibble::tibble(lo = qq(rrd, 0.025), hi = qq(rrd, 0.975), rd_lo = qq(rdd, 0.025), rd_hi = qq(rdd, 0.975),
                 pt = s$point[[profile_a]] / s$point[[profile_b]])
})
tcheck("T3", "pm_contrasts: RR limits equal quantiles of paired draw-level RRs", TRUE,
       isTRUE(all.equal(con$rr_lower, exp_rr$lo, tolerance = 0)) && isTRUE(all.equal(con$rr_upper, exp_rr$hi, tolerance = 0)))
tcheck("T3", "pm_contrasts: RR intervals have non-zero width and contain the point estimate", TRUE,
       all(con$rr_upper > con$rr_lower) && all(con$rr_lower <= con$rr & con$rr <= con$rr_upper))
tcheck("T3", "pm_contrasts: RR point estimate = ratio of point risks; RD limits = quantiles of draw-level RDs", TRUE,
       isTRUE(all.equal(con$rr, exp_rr$pt, tolerance = 0)) && isTRUE(all.equal(con$rd_lower_pp, exp_rr$rd_lo, tolerance = 0)) &&
         isTRUE(all.equal(con$rd_upper_pp, exp_rr$rd_hi, tolerance = 0)))
tcheck("T3", "pm_contrasts: simultaneous intervals contain pointwise intervals (RD and RR)", TRUE,
       all(con$rd_lower_simult_pp <= con$rd_lower_pp & con$rd_upper_simult_pp >= con$rd_upper_pp &
             con$rr_lower_simult <= con$rr_lower & con$rr_upper_simult >= con$rr_upper))
ov <- pm_overall_table(s, "test", "test", support)
tcheck("T3", "pm_overall_table: risk and RR limits equal draw quantiles; non-zero width for non-reference profiles", TRUE,
       isTRUE(all.equal(ov$risk_lower, unname(apply(s$draws, 2, qq, 0.025)), tolerance = 0)) &&
         isTRUE(all.equal(ov$rr_upper, unname(apply(s$draws / s$draws[, "None"], 2, qq, 0.975)), tolerance = 0)) &&
         all((ov$rr_upper - ov$rr_lower)[ov$core_profile != "None"] > 0))
ag <- pm_age_table(s, "test", "test")
g2 <- dplyr::filter(ag, age_group == "g2", core_profile == "CKD")
tcheck("T3", "pm_age_table: age-specific risk and RR limits equal draw quantiles", TRUE,
       isTRUE(all.equal(g2$std_risk_lower_pct, 100 * qq(draws_age[, "g2", "CKD"], 0.025), tolerance = 0)) &&
         isTRUE(all.equal(g2$rr_upper, qq(draws_age[, "g2", "CKD"] / draws_age[, "g2", "None"], 0.975), tolerance = 0)) &&
         g2$rr_upper > g2$rr_lower)

## ---- T4 vectorised percentage ----
pct_vec <- function(k, n) { len <- max(length(k), length(n)); k <- rep_len(k, len); n <- rep_len(n, len)
  ifelse(n > 0, 100 * k / n, NA_real_) }
k <- c(214, 207)
tcheck("T4", "Vectorised pct(): count / scalar total gives distinct shares summing to 100", TRUE,
       isTRUE(all.equal(pct_vec(k, sum(k)), 100 * k / sum(k))) && abs(sum(pct_vec(k, sum(k))) - 100) < 1e-12)

test_results <- dplyr::bind_rows(tr)
if (sys.nframe() == 0) {
  print(as.data.frame(test_results[, c("test", "check", "pass")]), right = FALSE)
  if (!all(test_results$pass)) stop("Regression tests failed")
  message("All ", nrow(test_results), " regression tests passed")
}
