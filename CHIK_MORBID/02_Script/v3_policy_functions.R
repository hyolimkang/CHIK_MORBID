# ---------------------------------------------------------------------------
# v3_policy_functions.R
#
# Shared paths and helpers for the policy-translation extension of the v3
# primary analysis (scripts 100-103). Sourced, not run on its own.
#
# The extension reuses the validated v3 cohorts, the saved age x profile
# standardised risk draws of script 94 and the canonical v3 estimates. It does
# not refit, re-standardise or modify any v3 primary output: every file it
# writes goes to pol_dir.
# ---------------------------------------------------------------------------

suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(ggplot2); library(patchwork)
})
options(warn = 1, dplyr.summarise.inform = FALSE)
source("02_Script/figure_revision_theme.R")
source("02_Script/v3_functions.R")

pol_dir <- file.path(pm3_dir, "policy_translation_extension")
pol_sub <- list(data = "data", fig = "figures", sfig = "supplementary/figures", stab = "supplementary/tables",
                leg = "legends", val = "validation", logs = "logs")
pol_path <- lapply(pol_sub, function(s) file.path(pol_dir, s))
for (d in pol_path) dir.create(d, recursive = TRUE, showWarnings = FALSE)

## Canonical v3 inputs (read-only)
pol_in <- list(
  age_est = file.path(pm3_dir, "estimates", "age_specific_marginal_estimates.csv"),
  support = file.path(pm3_dir, "cohorts", "1_5a_age_profile_support_D_C_A.csv"),
  key = file.path(pm3_dir, "cohorts", "1_0_key_counts.csv"),
  std_draws = file.path(pm3_dir, "estimates", "primary_v3_standardised_risk_draws.rds"),   # git-ignored, local
  age40 = file.path(pm3_dir, "estimates", "supplementary_age40plus_vs_full_target.csv"),
  support_dec = file.path(pm3_dir, "estimates", "support_decomposition_summary.csv")
)

pol_models <- c(hosp = "hospitalisation_H2_v3", death = "mortality_H0_84d_v3")
pol_outcome_label <- c(hosp = "Hospitalisation", death = "Death within 84 days")
pol_outcome_long <- c(hosp = "Hospitalisation", death = "Chikungunya-attributed death within 84 days")
## Risk display units: hospitalisation in %, death per 10,000 cases (as in Figure 1)
pol_risk_mult <- c(hosp = 100, death = 10000)
pol_risk_unit <- c(hosp = "%", death = "per 10,000 cases")
pol_per <- 10000                      # scenario size: expected outcomes per 10,000 eligible cases
pol_min_cases <- 1000                 # minimum eligible cases per state-year (main comparison)
ckd_profiles <- c("CKD", "DM+CKD", "HTN+CKD", "DM+HTN+CKD")

state_lookup <- c(`11` = "RO", `12` = "AC", `13` = "AM", `14` = "RR", `15` = "PA", `16` = "AP", `17` = "TO", `21` = "MA",
                  `22` = "PI", `23` = "CE", `24` = "RN", `25` = "PB", `26` = "PE", `27` = "AL", `28` = "SE", `29` = "BA",
                  `31` = "MG", `32` = "ES", `33` = "RJ", `35` = "SP", `41` = "PR", `42` = "SC", `43` = "RS", `50` = "MS",
                  `51` = "MT", `52` = "GO", `53` = "DF")

## Cell index: 48 age x profile cells in a fixed order (age fastest within profile
## would be confusing; use profile within age, matching draws_age[, a, p]).
pol_cells <- tidyr::expand_grid(age_group = factor(v3_age_levels, levels = v3_age_levels),
                                core_profile = factor(core_profile_levels, levels = core_profile_levels)) |>
  dplyr::mutate(cell = paste(age_group, core_profile, sep = "|"))

## Flatten draws_age [B, age, profile] to a B x 48 matrix in pol_cells order
pol_flat_draws <- function(arr) {
  m <- matrix(NA_real_, dim(arr)[1], nrow(pol_cells), dimnames = list(NULL, pol_cells$cell))
  for (j in seq_len(nrow(pol_cells))) m[, j] <- arr[, as.character(pol_cells$age_group[j]), as.character(pol_cells$core_profile[j])]
  m
}
pol_flat_point <- function(mat) {
  vapply(seq_len(nrow(pol_cells)), function(j) mat[as.character(pol_cells$age_group[j]), as.character(pol_cells$core_profile[j])], numeric(1))
}

qq <- function(x, p) as.numeric(stats::quantile(x, p, names = FALSE))
fmt <- function(x, k) { k <- rep_len(k, length(x)); vapply(seq_along(x), function(i) formatC(x[i], format = "f", digits = k[i]), character(1)) }
ci_txt <- function(e, l, u, k) paste0(fmt(e, k), " (", fmt(l, k), " to ", fmt(u, k), ")")
pol_log <- function(tag, ...) {
  msg <- sprintf(...)
  cat(sprintf("[%s %s] %s\n", tag, format(Sys.time(), "%H:%M:%S"), msg))
}

## Validation recorder writing to the extension's own validation folder
pol_checker <- function(script) {
  env <- new.env(); env$rows <- list()
  env$add <- function(section, check, expected, observed, tol = NULL) {
    e <- paste(as.character(expected), collapse = ","); o <- paste(as.character(observed), collapse = ",")
    pass <- if (is.null(tol)) identical(e, o) else isTRUE(all(abs(as.numeric(expected) - as.numeric(observed)) <= tol))
    env$rows[[length(env$rows) + 1]] <- tibble::tibble(script = script, section = section, check = check,
                                                       expected = e, observed = o, pass = pass)
    invisible(pass)
  }
  env$table <- function() dplyr::bind_rows(env$rows)
  env$write <- function(stop_on_fail = TRUE) {
    val <- env$table()
    readr::write_csv(val, file.path(pol_path$val, paste0(script, "_validation.csv")))
    print(as.data.frame(val[!val$pass, c("section", "check", "expected", "observed")]), right = FALSE)
    if (stop_on_fail && !all(val$pass)) stop(sprintf("Script %s: %d of %d validation checks failed", script, sum(!val$pass), nrow(val)))
    pol_log(script, "%d / %d validation checks passed", sum(val$pass), nrow(val))
    invisible(val)
  }
  env
}

## Legends (docx + md) and display tables (docx), same style as script 98
pol_write_legend <- function(title, legend, stem) {
  body_text <- officer::fp_text(font.family = "Arial", font.size = 11); bold_text <- officer::fp_text(font.family = "Arial", font.size = 11, bold = TRUE)
  para <- officer::fp_par(text.align = "justify", line_spacing = 1.5, padding.bottom = 10)
  doc <- officer::read_docx() |> officer::body_add_fpar(officer::fpar(officer::ftext(title, bold_text), fp_p = para)) |>
    officer::body_add_fpar(officer::fpar(officer::ftext(legend, body_text), fp_p = para))
  doc <- officer::cursor_begin(doc)
  if (nchar(officer::docx_summary(doc)$text[1]) == 0) doc <- officer::body_remove(doc)
  print(doc, target = file.path(pol_path$leg, paste0(stem, "_Title_and_Legend.docx")))
  writeLines(c(paste0("**", title, "**"), "", legend), file.path(pol_path$leg, paste0(stem, "_Title_and_Legend.md")), useBytes = TRUE)
}
pol_write_table_docx <- function(df, title, note, stem, size = 7) {
  ft <- flextable::flextable(as.data.frame(df)) |> flextable::font(part = "all", fontname = "Arial") |>
    flextable::fontsize(part = "all", size = size) |> flextable::bold(part = "header") |>
    flextable::valign(valign = "top", part = "body") |> flextable::padding(part = "all", padding = 1.5) |> flextable::autofit()
  doc <- officer::read_docx() |> officer::body_set_default_section(officer::prop_section(
    page_size = officer::page_size(orient = "landscape"), page_margins = officer::page_mar(top = 0.5, bottom = 0.5, left = 0.5, right = 0.5))) |>
    officer::body_add_fpar(officer::fpar(officer::ftext(title, officer::fp_text(font.family = "Arial", bold = TRUE, font.size = 10)))) |>
    flextable::body_add_flextable(ft) |>
    officer::body_add_fpar(officer::fpar(officer::ftext(note, officer::fp_text(font.family = "Arial", font.size = 8))))
  print(doc, target = file.path(pol_path$stab, paste0(stem, ".docx")))
}

pol_save_figure <- function(plot, dir, stem, width, height) {
  ggplot2::ggsave(file.path(dir, paste0(stem, ".pdf")), plot, width = width, height = height, units = "mm", device = grDevices::cairo_pdf)
  ggplot2::ggsave(file.path(dir, paste0(stem, ".png")), plot, width = width, height = height, units = "mm", dpi = 600, bg = "white",
                  device = ragg::agg_png)
}

## md5 of every file in the validated v3 output tree outside this extension,
## used to show that the extension leaves earlier outputs unchanged.
pol_v3_md5 <- function() {
  f <- list.files(pm3_dir, recursive = TRUE, full.names = TRUE)
  f <- f[!startsWith(f, paste0(pol_dir, "/")) & !grepl("~\\$", basename(f))]
  tibble::tibble(file = f, md5 = unname(tools::md5sum(f)))
}
