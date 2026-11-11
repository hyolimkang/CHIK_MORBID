# ---------------------------------------------------------------------------
# noncore_adjustment_functions.R
#
# Shared helpers for the non-core comorbidity adjustment sensitivity analysis
# (scripts 66-69). Sourced, not run on its own.
#
# Re-uses (read-only) the constants and helpers of the primary pipeline in
# 02_Script/primary_models_functions.R: core_profile_levels, cut_age(),
# expected_counts, primary_models (H2 / H0 formulas and seeds), contrast_defs,
# pm_fit(), pm_draw_coefs(), pm_standardise(), pm_overall_table(),
# pm_support(), qq(). Nothing in that file is modified.
#
# New here:
#   nc_build_cohorts()   reconstructs the primary cohorts directly from the
#                        cleaned SINAN file with the four non-core fields
#                        retained (pm_build_cohorts() drops them).
#   nc_reconcile()       cohort reconciliation against the primary pipeline,
#                        including row-by-row identity with the model frames
#                        of the saved primary fits.
#   nc_standardise()     g-computation over the observed joint distribution of
#                        exact age, sex, year, state AND the four non-core
#                        conditions (extension of pm_standardise()).
#   nc_contrasts()       the six within-count contrasts (RR intervals are
#                        computed from the draws; see note at the function).
# ---------------------------------------------------------------------------

source("02_Script/primary_models_functions.R")

nc_dir <- "03_Output/noncore_adjustment_sensitivity"
nc_data_path <- "01_Data/chik_sinan_individual_2015_2025.rds"

noncore_vars <- c("hepatopathy", "hematologic", "peptic_ulcer", "autoimmune")
noncore_labels <- c(hepatopathy = "Hepatopathy", hematologic = "Haematological disease",
                    peptic_ulcer = "Peptic ulcer disease", autoimmune = "Autoimmune disease")
noncore_terms <- "+ hepatopathy + hematologic + peptic_ulcer + autoimmune"

outcome_ids <- c(hosp = "hospitalisation_H2", death = "mortality_H0")
outcome_labels <- c(hosp = "Hospitalisation", death = "Chikungunya-attributed death")
std_vars <- c("age_years", "sex", "year", "uf_residence")
ckd_profiles <- c("CKD", "DM+CKD", "HTN+CKD", "DM+HTN+CKD")

nc_log <- function(tag, ...) pm_log(tag, ...)

## Recording status of a raw SINAN yes/no/unknown field (1 = yes, 2 = no,
## 9 = "unknown"; blank -> NA in 02_clean). Unknown and missing are kept
## distinct and are never treated as absence.
nc_status <- function(x) {
  s <- dplyr::case_when(x %in% "yes" ~ "yes", x %in% "no" ~ "no", x %in% "unknown" ~ "unknown",
                        is.na(x) ~ "missing", TRUE ~ "other")
  factor(s, levels = c("yes", "no", "unknown", "missing", "other"))
}

## Adds, for each non-core field v: v_raw (character, as in the cleaned file)
## and v (factor, levels no/yes, NA when unknown or missing), plus
## nc_complete (all four recorded as yes or no).
nc_add_noncore <- function(d) {
  for (v in noncore_vars) {
    raw <- d[[v]]
    if (any(!(raw %in% c("yes", "no", "unknown") | is.na(raw))))
      stop("Unexpected code in ", v, ": ", paste(setdiff(unique(raw), c("yes", "no", "unknown", NA)), collapse = ", "))
    d[[paste0(v, "_raw")]] <- raw
    d[[v]] <- factor(ifelse(raw %in% c("no", "yes"), raw, NA_character_), levels = c("no", "yes"))
  }
  d$nc_complete <- stats::complete.cases(as.data.frame(d[noncore_vars]))
  d
}

## ---- Cohorts ---------------------------------------------------------------------
## Same eligibility rules, filter conditions, recodes and row order as
## pm_build_cohorts() (scripts 12 / 62); the four non-core fields are kept.
## `context` = confirmed 2017+ cases with valid age and sex BEFORE the
## DM/HTN/CKD-recorded requirement (recording context only; not analysed).
nc_build_cohorts <- function(path = nc_data_path) {
  ind <- readRDS(path)
  base <- ind |>
    dplyr::filter(
      is_confirmed_chik,
      lubridate::year(event_date) >= 2017,
      !is.na(age_years), age_years >= 0, age_years <= 100,
      sex %in% c("male", "female"))
  context <- base |>
    dplyr::transmute(
      age_years, age_group = cut_age(age_years),
      sex = factor(sex, levels = c("female", "male")),
      year = factor(lubridate::year(event_date)),
      uf_residence = factor(dplyr::coalesce(uf_residence, "Unknown")),
      core3_recorded = diabetes %in% c("no", "yes") & hypertension %in% c("no", "yes") &
        renal_disease %in% c("no", "yes"),
      hospitalised, died_from_chik,
      dplyr::across(dplyr::all_of(noncore_vars))) |>
    nc_add_noncore()
  eligible <- base |>
    dplyr::filter(dplyr::if_all(dplyr::all_of(c("diabetes", "hypertension", "renal_disease")),
                                ~ .x %in% c("no", "yes"))) |>
    dplyr::mutate(
      year = factor(lubridate::year(event_date)),
      sex = factor(sex, levels = c("female", "male")),
      uf_residence = factor(uf_residence),
      dm = as.integer(diabetes == "yes"),
      htn = as.integer(hypertension == "yes"),
      ckd = as.integer(renal_disease == "yes"),
      core_profile = factor(dplyr::case_when(
        dm == 0 & htn == 0 & ckd == 0 ~ "None",
        dm == 1 & htn == 0 & ckd == 0 ~ "DM",
        dm == 0 & htn == 1 & ckd == 0 ~ "HTN",
        dm == 0 & htn == 0 & ckd == 1 ~ "CKD",
        dm == 1 & htn == 1 & ckd == 0 ~ "DM+HTN",
        dm == 1 & htn == 0 & ckd == 1 ~ "DM+CKD",
        dm == 0 & htn == 1 & ckd == 1 ~ "HTN+CKD",
        TRUE ~ "DM+HTN+CKD"
      ), levels = core_profile_levels),
      age_group = cut_age(age_years)) |>
    dplyr::select(age_years, age_group, sex, year, uf_residence, dm, htn, ckd, core_profile,
                  hospitalised, died_from_chik, evolution, dplyr::all_of(noncore_vars))
  rm(ind, base); invisible(gc())
  keep <- c("y", "age_years", "age_group", "sex", "year", "uf_residence", "core_profile", noncore_vars)
  hosp <- eligible |> dplyr::filter(hospitalised %in% c("no", "yes")) |>
    dplyr::mutate(y = as.integer(hospitalised == "yes")) |> dplyr::select(dplyr::all_of(keep)) |>
    nc_add_noncore()
  death <- eligible |> dplyr::filter(!is.na(died_from_chik)) |>
    dplyr::mutate(y = as.integer(died_from_chik)) |> dplyr::select(dplyr::all_of(keep)) |>
    nc_add_noncore()
  list(context = context, eligible = nc_add_noncore(eligible), hosp = hosp, death = death)
}

nc_chk <- function(check, outcome, expected, observed)
  tibble::tibble(check = check, outcome = outcome, expected = as.character(expected),
                 observed = as.character(observed),
                 pass = identical(as.character(expected), as.character(observed)))

## Reconciliation with the primary cohorts. `primary_fits` = list(hosp, death)
## of the saved primary model objects (their model frames are the exact primary
## analytic samples). Stops if any check fails.
nc_reconcile <- function(co, primary_fits) {
  sup <- readr::read_csv(file.path(pm_dir, "estimates", "profile_event_support.csv"), show_col_types = FALSE)
  same_vec <- function(a, b) {
    if (is.factor(a) || is.factor(b))
      return(identical(levels(a), levels(b)) && identical(as.character(a), as.character(b)))
    identical(as.numeric(a), as.numeric(b))
  }
  marg <- function(x) paste(names(table(x)), as.integer(table(x)), sep = "=", collapse = ";")
  out <- dplyr::bind_rows(
    nc_chk("Core-3 eligible cohort N", "both", expected_counts$eligible, nrow(co$eligible)),
    nc_chk("Cohort N", "hosp", expected_counts$hosp_n, nrow(co$hosp)),
    nc_chk("Events", "hosp", expected_counts$hosp_events, sum(co$hosp$y)),
    nc_chk("Cohort N", "death", expected_counts$death_n, nrow(co$death)),
    nc_chk("Events", "death", expected_counts$death_events, sum(co$death$y)),
    nc_chk("Mutual exclusivity: dm+htn+ckd count reproduces profile", "both", TRUE,
           all(with(co$eligible, (dm + htn + ckd) == c(0, 1, 1, 1, 2, 2, 2, 3)[as.integer(core_profile)]))),
    nc_chk("Profile DM/HTN/CKD indicators reproduce profile label", "both", TRUE, {
      lab <- with(co$eligible, sub("\\+$", "", paste0(ifelse(dm == 1, "DM+", ""), ifelse(htn == 1, "HTN+", ""),
                                                      ifelse(ckd == 1, "CKD+", ""))))
      lab[lab == ""] <- "None"
      identical(lab, as.character(co$eligible$core_profile))
    }),
    purrr::map_dfr(c("hosp", "death"), function(o) {
      d <- co[[o]]; s <- pm_support(d); ps <- sup[sup$outcome == o, ]
      ps <- ps[match(core_profile_levels, ps$core_profile), ]
      mf <- primary_fits[[o]]$model
      dplyr::bind_rows(
        nc_chk("Profile N match primary profile_event_support.csv", o,
               paste(ps$n_cases, collapse = ","), paste(s$n_cases, collapse = ",")),
        nc_chk("Profile events match primary profile_event_support.csv", o,
               paste(ps$n_events, collapse = ","), paste(s$n_events, collapse = ",")),
        nc_chk("Rows match primary model frame (N)", o, nrow(mf), nrow(d)),
        nc_chk("Outcome identical to primary model frame, row by row", o, TRUE, same_vec(mf$y, d$y)),
        nc_chk("Core profile identical to primary model frame, row by row", o, TRUE, same_vec(mf$core_profile, d$core_profile)),
        nc_chk("Exact age identical to primary model frame, row by row", o, TRUE, same_vec(mf$age_years, d$age_years)),
        nc_chk("Sex identical to primary model frame, row by row", o, TRUE, same_vec(mf$sex, d$sex)),
        nc_chk("Year identical to primary model frame, row by row", o, TRUE, same_vec(mf$year, d$year)),
        nc_chk("State identical to primary model frame, row by row", o, TRUE, same_vec(mf$uf_residence, d$uf_residence)),
        nc_chk("Sex distribution matches primary", o, marg(mf$sex), marg(d$sex)),
        nc_chk("Year distribution matches primary", o, marg(mf$year), marg(d$year)),
        nc_chk("State distribution matches primary", o, marg(mf$uf_residence), marg(d$uf_residence)),
        nc_chk("Age-group distribution matches primary", o, marg(cut_age(mf$age_years)), marg(d$age_group)),
        nc_chk("Mean exact age matches primary", o, sprintf("%.10f", mean(mf$age_years)), sprintf("%.10f", mean(d$age_years))),
        nc_chk("Eight profiles present, none missing", o, 8, dplyr::n_distinct(d$core_profile[!is.na(d$core_profile)])),
        nc_chk("Non-core raw codes limited to yes/no/unknown/NA", o, TRUE,
               all(sapply(noncore_vars, function(v) all(d[[paste0(v, "_raw")]] %in% c("yes", "no", "unknown", NA))))),
        nc_chk("Non-core factor = raw value where recorded, NA otherwise", o, TRUE,
               all(sapply(noncore_vars, function(v) {
                 r <- d[[paste0(v, "_raw")]]; f <- as.character(d[[v]])
                 identical(is.na(f), !(r %in% c("yes", "no"))) && all(f[!is.na(f)] == r[!is.na(f)])
               }))))
    }))
  out
}

## ---- Standardisation ------------------------------------------------------------
## Canonical, order-independent fingerprint of a standardisation target.
nc_target_digest <- function(combo) {
  cf <- as.data.frame(lapply(as.data.frame(combo), function(x) if (is.factor(x)) as.character(x) else x),
                      stringsAsFactors = FALSE)
  cf <- cf[do.call(order, unname(as.list(cf))), , drop = FALSE]
  rownames(cf) <- NULL
  digest::digest(cf, algo = "md5")
}

nc_target_combos <- function(target, vars = c(std_vars, noncore_vars))
  dplyr::count(as.data.frame(target)[, vars, drop = FALSE] |> tibble::as_tibble(),
               dplyr::across(dplyr::all_of(vars)), name = "n")

## g-computation over the observed joint distribution of `vars` in `target`
## (default: exact age, sex, year, state and the four non-core conditions).
## Each profile is assigned to every combination in turn; the profile-specific
## risk is the frequency-weighted mean predicted probability. The full linear
## predictor (all smooths, incl. profile-specific age deviations in H2) is
## evaluated with predict(type = "lpmatrix"). Columns not in the model are
## ignored by predict(), so Model A and Model B are standardised over exactly
## the same target. beta_draws = NULL returns point estimates only.
nc_standardise <- function(fit, target, beta_draws = NULL, vars = c(std_vars, noncore_vars),
                           profiles = core_profile_levels, block = 250) {
  combo <- nc_target_combos(target, vars)
  w <- combo$n; N <- sum(w)
  beta <- coef(fit)
  if (!is.null(beta_draws)) stopifnot(identical(colnames(beta_draws), names(beta)) || is.null(colnames(beta_draws)),
                                      ncol(beta_draws) == length(beta))
  B <- if (is.null(beta_draws)) 0L else nrow(beta_draws)
  pt <- setNames(numeric(length(profiles)), profiles)
  dr <- if (B > 0) matrix(NA_real_, B, length(profiles), dimnames = list(NULL, profiles)) else NULL
  min_p <- Inf; max_p <- -Inf
  for (p in profiles) {
    nd <- as.data.frame(combo)
    nd$core_profile <- factor(p, levels = core_profile_levels)
    nd$uf_residence <- factor(as.character(nd$uf_residence), levels = levels(fit$model$uf_residence))
    nd$year <- factor(as.character(nd$year), levels = levels(fit$model$year))
    stopifnot(!anyNA(nd$uf_residence), !anyNA(nd$year))
    X <- stats::predict(fit, newdata = nd, type = "lpmatrix")
    pr <- stats::plogis(as.numeric(X %*% beta))
    min_p <- min(min_p, pr); max_p <- max(max_p, pr)
    pt[p] <- sum(pr * w) / N
    if (B > 0) for (i in seq.int(1, B, by = block)) {
      idx <- i:min(i + block - 1, B)
      W <- stats::plogis(X %*% t(beta_draws[idx, , drop = FALSE]))
      dr[idx, p] <- as.numeric(crossprod(w, W)) / N
    }
    rm(X); invisible(gc(verbose = FALSE))
  }
  list(point = pt, draws = dr, n_target = N, n_combos = nrow(combo), vars = vars,
       target_digest = nc_target_digest(combo), min_cell_prob = min_p, max_cell_prob = max_p)
}

## Individual-level (unweighted) point standardisation, chunked: check that
## the frequency-weighted implementation reproduces averaging over patients.
nc_individual_point <- function(fit, target, vars = c(std_vars, noncore_vars),
                                profiles = core_profile_levels, chunk = 200000) {
  sapply(profiles, function(p) {
    tot <- 0
    for (i in seq.int(1, nrow(target), by = chunk)) {
      nd <- as.data.frame(target[i:min(i + chunk - 1, nrow(target)), vars])
      nd$core_profile <- factor(p, levels = core_profile_levels)
      tot <- tot + sum(stats::predict(fit, newdata = nd, type = "response"))
    }
    tot / nrow(target)
  })
}

## Six within-count contrasts from shared draws (same coefficient draw for both
## profiles). Note: pm_contrasts() in primary_models_functions.R creates the
## scalar column `rr` inside tibble() before rr_lower/rr_upper are evaluated,
## so its contrast-RR intervals collapse to the point estimate. That helper is
## left untouched; this version computes the RR interval from the draws.
## RD intervals are identical to pm_contrasts().
nc_contrasts <- function(s, model_id, outcome, support) {
  a_s <- 0.05 / nrow(contrast_defs)
  purrr::pmap_dfr(contrast_defs, function(group, profile_a, profile_b) {
    rd_draws <- 100 * (s$draws[, profile_a] - s$draws[, profile_b])
    rr_draws <- s$draws[, profile_a] / s$draws[, profile_b]
    sa <- support[support$core_profile == profile_a, ]; sb <- support[support$core_profile == profile_b, ]
    dplyr::tibble(
      outcome = outcome, model_id = model_id, group = group, profile_a = profile_a, profile_b = profile_b,
      contrast = paste(profile_a, "vs", profile_b),
      risk_a_pct = 100 * s$point[[profile_a]], risk_b_pct = 100 * s$point[[profile_b]],
      rd_pp = 100 * (s$point[[profile_a]] - s$point[[profile_b]]),
      rd_lower_pp = qq(rd_draws, 0.025), rd_upper_pp = qq(rd_draws, 0.975),
      rd_lower_simult_pp = qq(rd_draws, a_s / 2), rd_upper_simult_pp = qq(rd_draws, 1 - a_s / 2),
      rr_contrast = s$point[[profile_a]] / s$point[[profile_b]],
      rr_contrast_lower = qq(rr_draws, 0.025), rr_contrast_upper = qq(rr_draws, 0.975),
      prop_draws_rd_gt0 = mean(rd_draws > 0),
      n_cases_a = sa$n_cases, n_events_a = sa$n_events, n_cases_b = sb$n_cases, n_events_b = sb$n_events,
      sparse = min(sa$n_events, sb$n_events) < 10)
  })
}

## Wilson score interval for a binomial proportion (percent).
nc_wilson <- function(x, n, z = stats::qnorm(0.975)) {
  p <- ifelse(n > 0, x / n, NA_real_)
  den <- 1 + z^2 / n
  ctr <- (p + z^2 / (2 * n)) / den
  hw <- z * sqrt(p * (1 - p) / n + z^2 / (4 * n^2)) / den
  list(lower = 100 * pmax(0, ctr - hw), upper = 100 * pmin(1, ctr + hw))
}

## ---- Protected files -------------------------------------------------------------
## Files this analysis must not modify: all primary-model outputs, the primary
## and descriptive scripts it reads, the figure theme and the cleaned data.
nc_protected_files <- function() {
  f <- c(list.files(pm_dir, recursive = TRUE, full.names = TRUE, all.files = TRUE),
         "02_Script/primary_models_functions.R", "02_Script/figure_revision_theme.R",
         list.files("02_Script", pattern = "^(1[234]|6[0-5])_.*\\.R$", full.names = TRUE),
         nc_data_path)
  sort(unique(f[file.exists(f)]))
}
## tools::md5sum() returns NA for files locked by another process (e.g. a
## .docx open in Word on Windows). Such files are re-hashed with an external
## md5sum (Rtools / Git Bash) when available; otherwise md5 stays NA and the
## verification falls back to size + modification time for that file.
nc_protected_md5 <- function() {
  f <- nc_protected_files()
  m <- unname(tools::md5sum(f)); how <- ifelse(is.na(m), NA_character_, "tools::md5sum")
  ext <- Sys.which("md5sum")
  for (i in which(is.na(m))) if (nzchar(ext)) {
    out <- tryCatch(suppressWarnings(system2(ext, shQuote(f[i]), stdout = TRUE, stderr = FALSE)), error = function(e) "")
    h <- regmatches(out, regexpr("^\\\\?[0-9a-f]{32}", out))
    if (length(h) == 1) { m[i] <- sub("^\\\\", "", h); how[i] <- "external md5sum (file locked for R)" }
  }
  tibble::tibble(file = f, md5 = m, hash_method = ifelse(is.na(m), "unreadable (locked); size and mtime only", how),
                 bytes = file.size(f), modified = format(file.mtime(f), "%Y-%m-%d %H:%M:%S"))
}
