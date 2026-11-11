# ---------------------------------------------------------------------------
# all_seven_yes_functions.R
#
# Helpers for the all-seven-"yes" data-quality sensitivity analysis
# (scripts 71-74). Sourced, not run on its own.
#
# Re-uses, read-only:
#   primary_models_functions.R    primary_models (H2/H0 formulas), pm_fit(),
#                                 pm_draw_coefs(), pm_standardise() (overall +
#                                 age-specific, shared draws), pm_overall_table(),
#                                 pm_age_table(), pm_support(), pm_age_support(),
#                                 pm_individual_point(), contrast_defs, cut_age()
#   noncore_adjustment_functions.R  nc_build_cohorts() (cohorts with the four
#                                 non-core fields), nc_reconcile() (row-by-row
#                                 identity with the primary model frames),
#                                 nc_contrasts() (within-count contrasts with
#                                 correct draw-based contrast-RR intervals)
# Nothing in those files is modified.
# ---------------------------------------------------------------------------

source("02_Script/noncore_adjustment_functions.R")

dq_dir <- "03_Output/all_seven_yes_restricted_sensitivity"
seven_vars <- c("diabetes", "hypertension", "renal_disease", "hepatopathy", "hematologic", "peptic_ulcer", "autoimmune")

## Mandatory reconciliation targets (from the raw-data trace and the audit).
dq_expected <- list(universe = 1540L, confirmed = 877L, eligible_excluded = 875L,
                    hosp_excluded = 621L, hosp_excluded_events = 21L,
                    death_excluded = 796L, death_excluded_events = 0L,
                    eligible_restricted = 1073921L, hosp_n = 775451L, hosp_events = 25342L,
                    death_n = 983151L, death_events = 1050L)

## The exclusion rule, NA-safe: a field counts only if it is exactly "yes";
## "no", "unknown" and NA never count as yes.
dq_flag_seven <- function(d) rowSums(sapply(seven_vars, function(v) d[[v]] %in% "yes")) == 7

## Primary core-3 eligibility, in base R, applied to the full cleaned file
## (same conditions as pm_build_cohorts(): row order is preserved by filter()).
dq_eligible_mask <- function(ind) {
  yr <- lubridate::year(ind$event_date)
  (ind$is_confirmed_chik %in% TRUE) & !is.na(yr) & yr >= 2017 &
    !is.na(ind$age_years) & ind$age_years >= 0 & ind$age_years <= 100 &
    ind$sex %in% c("male", "female") &
    ind$diabetes %in% c("no", "yes") & ind$hypertension %in% c("no", "yes") & ind$renal_disease %in% c("no", "yes")
}

## Cohorts + flag + reconciliation. Returns the primary cohorts (identical to
## the primary model frames) with a logical column `all_seven_yes`, and a
## tibble `recon` of checks (all must pass).
dq_build <- function(primary_fits) {
  ind <- readRDS(nc_data_path)
  flag <- dq_flag_seven(ind)
  emask <- dq_eligible_mask(ind)
  universe <- tibble::tibble(
    set = c("All cleaned records", "Confirmed chikungunya", "Core-3 eligible cohort"),
    n_records = c(nrow(ind), sum(ind$is_confirmed_chik %in% TRUE), sum(emask)),
    n_all_seven_yes = c(sum(flag), sum(flag & ind$is_confirmed_chik %in% TRUE), sum(flag & emask)))
  el_check <- list(age = ind$age_years[emask], sex = as.character(ind$sex[emask]))
  flag_el <- flag[emask]
  rm(ind); invisible(gc())
  co <- nc_build_cohorts()
  co$context <- NULL
  recon <- nc_reconcile(co, primary_fits)
  aligned <- nrow(co$eligible) == length(flag_el) && identical(el_check$age, co$eligible$age_years) &&
    identical(el_check$sex, as.character(co$eligible$sex))
  if (!aligned) stop("Eligible-cohort rows do not align with the cleaned file - flag cannot be attached")
  co$eligible$all_seven_yes <- flag_el
  co$hosp$all_seven_yes <- flag_el[co$eligible$hospitalised %in% c("no", "yes")]
  co$death$all_seven_yes <- flag_el[!is.na(co$eligible$died_from_chik)]
  derived <- function(d) d$core_profile == "DM+HTN+CKD" &
    Reduce(`&`, lapply(noncore_vars, function(v) d[[paste0(v, "_raw")]] %in% "yes"))
  ck <- function(check, outcome, expected, observed) nc_chk(check, outcome, expected, observed)
  recon <- dplyr::bind_rows(
    recon,
    ck("Flag: all-seven-yes records in cleaned file", "all", dq_expected$universe, universe$n_all_seven_yes[1]),
    ck("Flag: all-seven-yes among confirmed records", "all", dq_expected$confirmed, universe$n_all_seven_yes[2]),
    ck("Flag: all-seven-yes in core-3 eligible cohort", "both", dq_expected$eligible_excluded, sum(co$eligible$all_seven_yes)),
    ck("Flag attached by row order: eligible rows aligned on exact age and sex", "both", TRUE, aligned),
    ck("Flag = DM+HTN+CKD with all four non-core 'yes' (eligible), row by row", "both", TRUE,
       identical(co$eligible$all_seven_yes, derived(co$eligible))),
    ck("Flag = derived definition (hospitalisation cohort), row by row", "hosp", TRUE, identical(co$hosp$all_seven_yes, derived(co$hosp))),
    ck("Flag = derived definition (mortality cohort), row by row", "death", TRUE, identical(co$death$all_seven_yes, derived(co$death))),
    ck("Excluded records", "hosp", dq_expected$hosp_excluded, sum(co$hosp$all_seven_yes)),
    ck("Excluded events", "hosp", dq_expected$hosp_excluded_events, sum(co$hosp$y[co$hosp$all_seven_yes])),
    ck("Excluded records", "death", dq_expected$death_excluded, sum(co$death$all_seven_yes)),
    ck("Excluded events", "death", dq_expected$death_excluded_events, sum(co$death$y[co$death$all_seven_yes])),
    ck("Restricted core-3 eligible N", "both", dq_expected$eligible_restricted, sum(!co$eligible$all_seven_yes)),
    ck("Restricted N", "hosp", dq_expected$hosp_n, sum(!co$hosp$all_seven_yes)),
    ck("Restricted events", "hosp", dq_expected$hosp_events, sum(co$hosp$y[!co$hosp$all_seven_yes])),
    ck("Restricted N", "death", dq_expected$death_n, sum(!co$death$all_seven_yes)),
    ck("Restricted events", "death", dq_expected$death_events, sum(co$death$y[!co$death$all_seven_yes])),
    ck("All excluded records are DM+HTN+CKD", "both", TRUE, all(co$eligible$core_profile[co$eligible$all_seven_yes] == "DM+HTN+CKD")))
  co$recon <- recon
  co$universe <- universe
  co
}

## Model diagnostics (same quantities as script 62's verification table).
dq_fit_diag <- function(fit, model_id, formula, kcheck_seed = 72) {
  V <- stats::vcov(fit, unconditional = TRUE)
  ev <- eigen((V + t(V)) / 2, symmetric = TRUE, only.values = TRUE)$values
  set.seed(kcheck_seed)
  kc <- tryCatch(mgcv::k.check(fit, subsample = 5000, n.rep = 200), error = function(e) NULL)
  st <- summary(fit)$s.table
  tibble::tibble(
    model_id = model_id, formula = formula, n = nrow(fit$model), events = sum(fit$y),
    family = fit$family$family, link = fit$family$link, method = fit$method, discrete = isTRUE(fit$call$discrete),
    converged = if (is.null(fit$converged)) NA else fit$converged,
    n_warnings = length(fit$audit_warnings), warnings = paste(unique(fit$audit_warnings), collapse = " | "),
    aic = stats::AIC(fit), total_edf = sum(fit$edf), deviance_explained_pct = 100 * summary(fit)$dev.expl,
    n_coef = length(coef(fit)), any_coef_na = anyNA(coef(fit)),
    vcov_min_eigen = min(ev), vcov_max_eigen = max(ev), vcov_condition = max(ev) / min(ev), vcov_positive_definite = min(ev) > 0,
    smooth_terms = paste(rownames(st), collapse = "; "), smooth_edf = paste(sprintf("%.2f", st[, "edf"]), collapse = "; "),
    smoothing_parameters = paste(sprintf("%s=%.3g", names(fit$sp), fit$sp), collapse = "; "),
    k_index = if (!is.null(kc)) paste(sprintf("%.3f", kc[, "k-index"]), collapse = "; ") else NA_character_,
    k_check_p = if (!is.null(kc)) paste(sprintf("%.3f", kc[, "p-value"]), collapse = "; ") else NA_character_,
    k_prime_vs_edf = if (!is.null(kc)) paste(sprintf("%g/%.2f", kc[, "k'"], kc[, "edf"]), collapse = "; ") else NA_character_,
    fit_seconds = fit$audit_seconds)
}

## Standardised risk by single year of age for each profile, averaged over the
## observed sex x year x state distribution of `target` (same weights for
## every model compared). Point estimate and draw-based 95% interval.
dq_age_curves <- function(fit, target, beta_draws, profiles = core_profile_levels, ages = 0:100, block = 250) {
  strata <- dplyr::count(target, sex, year, uf_residence, name = "n")
  w <- strata$n / sum(strata$n); ns <- nrow(strata); na <- length(ages)
  grid <- as.data.frame(strata[rep(seq_len(ns), times = na), c("sex", "year", "uf_residence")])
  grid$age_years <- rep(ages, each = ns)
  grid$uf_residence <- factor(as.character(grid$uf_residence), levels = levels(fit$model$uf_residence))
  grid$year <- factor(as.character(grid$year), levels = levels(fit$model$year))
  beta <- coef(fit); B <- nrow(beta_draws)
  dplyr::bind_rows(lapply(profiles, function(p) {
    nd <- grid; nd$core_profile <- factor(p, levels = core_profile_levels)
    X <- stats::predict(fit, newdata = nd, type = "lpmatrix")
    pt <- as.numeric(w %*% matrix(stats::plogis(as.numeric(X %*% beta)), nrow = ns))
    dr <- matrix(NA_real_, na, B)
    for (i in seq.int(1, B, by = block)) {
      idx <- i:min(i + block - 1, B)
      P <- stats::plogis(X %*% t(beta_draws[idx, , drop = FALSE]))
      dr[, idx] <- matrix(as.numeric(w %*% matrix(P, nrow = ns)), nrow = na)
    }
    tibble::tibble(core_profile = p, age_years = ages, risk = pt,
                   risk_lower = apply(dr, 1, qq, 0.025), risk_upper = apply(dr, 1, qq, 0.975))
  }))
}

## Robustness metrics computed within one model from its joint draws.
dq_find_metrics <- function(s) {
  nonref <- setdiff(core_profile_levels, "None")
  p <- s$point; d <- s$draws; rr <- p / p[["None"]]; rr_d <- d / d[, "None"]
  lo <- apply(rr_d, 2, qq, 0.025); hi <- apply(rr_d, 2, qq, 0.975)
  rd_d <- sapply(seq_len(nrow(contrast_defs)), function(i) 100 * (d[, contrast_defs$profile_a[i]] - d[, contrast_defs$profile_b[i]]))
  top <- nonref[apply(rr_d[, nonref], 1, which.max)]
  ckd_pairs <- list(c("CKD", "DM"), c("CKD", "HTN"), c("DM+CKD", "DM+HTN"), c("HTN+CKD", "DM+HTN"))
  c(highest_point_rr_profile = names(which.max(rr[nonref])),
    prob_htn_ckd_highest = mean(top == "HTN+CKD"), prob_dm_htn_ckd_highest = mean(top == "DM+HTN+CKD"),
    rank_htn_ckd = unname(rank(-rr[nonref])[["HTN+CKD"]]), rank_dm_htn_ckd = unname(rank(-rr[nonref])[["DM+HTN+CKD"]]),
    nonref_rr_ci_excludes_1_of7 = sum(lo[nonref] > 1 | hi[nonref] < 1),
    within_count_rd_ci_excludes_0_of6 = sum(apply(rd_d, 2, qq, 0.025) > 0 | apply(rd_d, 2, qq, 0.975) < 0),
    ckd_pairs_higher_point_risk_of4 = sum(sapply(ckd_pairs, function(x) p[[x[1]]] > p[[x[2]]])),
    min_prob_ckd_profile_higher = min(sapply(ckd_pairs, function(x) mean(d[, x[1]] > d[, x[2]]))),
    min_rr_ckd_containing = min(rr[ckd_profiles]), max_rr_non_ckd = max(rr[c("DM", "HTN", "DM+HTN")]))
}

## ---- Checksums of protected files ----------------------------------------------
## Primary outputs/scripts, cleaned data (nc_protected_files()), raw SINAN files,
## and the complete non-core sensitivity analysis (code and outputs).
dq_protected_files <- function() {
  f <- c(nc_protected_files(), list.files("01_Data/sinan_chik_csv", full.names = TRUE),
         list.files(nc_dir, recursive = TRUE, full.names = TRUE, all.files = TRUE),
         list.files("02_Script", pattern = "^(6[6-9]|70)_.*\\.R$", full.names = TRUE),
         "02_Script/noncore_adjustment_functions.R")
  sort(unique(f[file.exists(f)]))
}
## md5 with fallback to an external md5sum for files locked by another process.
dq_md5 <- function(f) {
  m <- unname(tools::md5sum(f)); how <- ifelse(is.na(m), NA_character_, "tools::md5sum"); ext <- Sys.which("md5sum")
  for (i in which(is.na(m))) if (nzchar(ext)) {
    out <- tryCatch(suppressWarnings(system2(ext, shQuote(f[i]), stdout = TRUE, stderr = FALSE)), error = function(e) "")
    h <- regmatches(out, regexpr("^\\\\?[0-9a-f]{32}", out))
    if (length(h) == 1) { m[i] <- sub("^\\\\", "", h); how[i] <- "external md5sum (file locked for R)" }
  }
  tibble::tibble(file = f, md5 = m, hash_method = ifelse(is.na(m), "unreadable (locked)", how), bytes = file.size(f),
                 modified = format(file.mtime(f), "%Y-%m-%d %H:%M:%S"))
}

## ---- Formatting and table export (conventions of script 68) ----------------------
dq_minus <- function(x) gsub("-", "−", x, fixed = TRUE)
dq_n <- function(x, d) formatC(x, format = "f", digits = d)
dq_int <- function(x) formatC(x, format = "d", big.mark = ",")
dq_ci <- function(e, lo, hi, d) paste0(dq_n(e, d), " (", dq_n(lo, d), "–", dq_n(hi, d), ")")
dq_ci_to <- function(e, lo, hi, d) dq_minus(paste0(dq_n(e, d), " (", dq_n(lo, d), " to ", dq_n(hi, d), ")"))
dq_signed <- function(x, d) {   # rounds first, so tiny changes print as 0.00 (no "-0.00")
  xr <- round(x, d); xr[!is.na(xr) & xr == 0] <- 0
  dq_minus(ifelse(is.na(xr), "—", paste0(ifelse(xr > 0, "+", ""), dq_n(xr, d))))
}
dq_ft_style <- function(ft, group_rows = NULL) {
  rule <- officer::fp_border(color = "#000000", width = 0.75); thin <- officer::fp_border(color = "#9E9E9E", width = 0.5)
  ft <- ft |> flextable::border_remove() |>
    flextable::hline_top(part = "header", border = rule) |> flextable::hline_bottom(part = "header", border = rule) |>
    flextable::hline_bottom(part = "body", border = rule) |>
    flextable::font(part = "all", fontname = "Arial") |> flextable::fontsize(part = "all", size = 7.5) |>
    flextable::bold(part = "header") |> flextable::align(part = "all", align = "center") |>
    flextable::align(j = 1:2, part = "all", align = "left") |> flextable::valign(part = "all", valign = "center") |>
    flextable::padding(part = "all", padding.top = 1.5, padding.bottom = 1.5, padding.left = 3, padding.right = 3)
  if (!is.null(group_rows) && length(group_rows)) ft <- flextable::hline(ft, i = group_rows, part = "body", border = thin)
  ft
}
dq_group_rows <- function(x) { r <- which(x[-1] != x[-length(x)]); if (length(r)) r else NULL }
dq_write_tables <- function(dir, stem, title, display, numeric_df, notes, landscape = TRUE, widths = NULL,
                            group_rows = NULL, extra = NULL) {
  readr::write_excel_csv(numeric_df, file.path(dir, paste0(stem, ".csv")))
  wb <- openxlsx::createWorkbook()
  hs <- openxlsx::createStyle(textDecoration = "bold", border = "TopBottom", wrapText = TRUE, valign = "center")
  openxlsx::addWorksheet(wb, "Table")
  openxlsx::writeData(wb, "Table", title, startRow = 1)
  openxlsx::addStyle(wb, "Table", openxlsx::createStyle(textDecoration = "bold"), 1, 1)
  openxlsx::writeData(wb, "Table", display, startRow = 3, headerStyle = hs)
  openxlsx::writeData(wb, "Table", data.frame(Notes = notes), startRow = nrow(display) + 5, colNames = FALSE)
  openxlsx::setColWidths(wb, "Table", cols = seq_len(ncol(display)), widths = "auto")
  openxlsx::freezePane(wb, "Table", firstActiveRow = 4)
  if (!is.null(extra)) for (nm in names(extra)) {
    openxlsx::addWorksheet(wb, nm); openxlsx::writeData(wb, nm, extra[[nm]]$display, headerStyle = hs)
    openxlsx::setColWidths(wb, nm, cols = seq_len(ncol(extra[[nm]]$display)), widths = "auto")
  }
  openxlsx::addWorksheet(wb, "Numeric values"); openxlsx::writeData(wb, "Numeric values", numeric_df, headerStyle = hs)
  openxlsx::saveWorkbook(wb, file.path(dir, paste0(stem, ".xlsx")), overwrite = TRUE)
  mk <- function(disp, gr, wd) {
    ft <- flextable::flextable(disp) |> dq_ft_style(gr)
    if (!is.null(wd)) for (j in seq_along(wd)) ft <- flextable::width(ft, j = j, width = wd[j])
    flextable::set_table_properties(ft, layout = if (is.null(wd)) "autofit" else "fixed")
  }
  ps <- officer::prop_section(page_size = officer::page_size(orient = if (landscape) "landscape" else "portrait"),
                              page_margins = officer::page_mar(top = 0.6, bottom = 0.6, left = 0.6, right = 0.6))
  tp <- officer::fp_text(font.family = "Arial", bold = TRUE, font.size = 9.5)
  doc <- officer::read_docx() |> officer::body_set_default_section(ps) |>
    officer::body_add_fpar(officer::fpar(officer::ftext(title, tp))) |>
    officer::body_add_par("", style = "Normal") |> flextable::body_add_flextable(mk(display, group_rows, widths), align = "left")
  if (!is.null(extra)) for (nm in names(extra)) {
    doc <- doc |> officer::body_add_par("", style = "Normal") |>
      officer::body_add_fpar(officer::fpar(officer::ftext(extra[[nm]]$title, officer::fp_text(font.family = "Arial", bold = TRUE, font.size = 8.5)))) |>
      flextable::body_add_flextable(mk(extra[[nm]]$display, extra[[nm]]$group_rows, extra[[nm]]$widths), align = "left")
  }
  for (n in notes) doc <- officer::body_add_fpar(doc, officer::fpar(officer::ftext(n, officer::fp_text(font.family = "Arial", font.size = 7.5)),
                                                                     fp_p = officer::fp_par(padding.top = 2)))
  print(doc, target = file.path(dir, paste0(stem, ".docx")))
}
