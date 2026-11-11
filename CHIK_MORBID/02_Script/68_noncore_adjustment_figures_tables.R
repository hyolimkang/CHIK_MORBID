# ---------------------------------------------------------------------------
# 68_noncore_adjustment_figures_tables.R
#
# Non-core comorbidity sensitivity analysis, step 3: supplementary figures
# S1-S5 and tables S1-S5, drawn ONLY from the CSV outputs of scripts 66-67
# (nothing is refitted or recomputed from patient-level data). Every number
# shown is formatted from those files; none is typed by hand.
#
#   Figure S1  non-core conditions by core profile (recorded prevalence and
#              unrecorded status), both outcome cohorts
#   Figure S2  standardised RRs, Model A vs Model B (main robustness figure)
#   Figure S3  percentage change in RR, Model A -> Model B (descriptive)
#   Figure S4  within-count risk differences, Model A vs Model B
#   Figure S5  EXPLORATORY: RRs after excluding the all-"yes" recording pattern
#   Table S1   recording and prevalence of the four conditions
#   Table S2   standardised risks and RRs: primary, Model A, Model B
#   Table S3   within-count contrasts: Model A vs Model B
#   Table S4   cohort retention and model diagnostics
#   Table S5   EXPLORATORY: all-"yes" recording pattern and restricted refit
#
# Visual system: 02_Script/figure_revision_theme.R (fonts, profile order,
# condition-count colours, save_figure()). Each figure has a companion CSV of
# the exact plotted values. Tables: .csv (UTF-8 with BOM), .xlsx, .docx.
# Output: 03_Output/noncore_adjustment_sensitivity/{figures,tables}/
# ---------------------------------------------------------------------------

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(readr)
  library(ggplot2)
  library(patchwork)
  library(officer)
  library(flextable)
  library(openxlsx)
})
source("02_Script/figure_revision_theme.R")
source("02_Script/noncore_adjustment_functions.R")
fig_dir <- file.path(nc_dir, "figures"); tab_dir <- file.path(nc_dir, "tables")
for (d in c(fig_dir, tab_dir)) dir.create(d, recursive = TRUE, showWarnings = FALSE)
log68 <- function(...) nc_log("68", ...)
rd_csv <- function(...) readr::read_csv(file.path(nc_dir, ...), show_col_types = FALSE)

profB <- rd_csv("audit", "B_noncore_by_core_profile.csv")
recA <- rd_csv("audit", "A_recording_completeness_by_condition.csv")
all4 <- rd_csv("audit", "A_all_four_recorded.csv")
ccR <- rd_csv("audit", "C_complete_case_retention_by_profile.csv")
patD <- rd_csv("audit", "D_all_yes_recording_pattern_by_profile.csv")
overall <- rd_csv("estimates", "noncore_overall_standardised_risks_RRs.csv")
adjust <- rd_csv("estimates", "adjustment_effect_model_A_vs_B.csv")
adjust_rd <- rd_csv("estimates", "adjustment_effect_within_count_RDs.csv")
selection <- rd_csv("estimates", "selection_effect_primary_vs_model_A.csv")
excl_w <- rd_csv("estimates", "exploratory_all_yes_excluded_comparison.csv")
excl <- rd_csv("estimates", "exploratory_all_yes_excluded_estimates.csv")
nc_coefs <- rd_csv("estimates", "noncore_covariate_coefficients_model_B.csv")
excl_coefs <- rd_csv("estimates", "exploratory_all_yes_excluded_noncore_coefficients.csv")
diag <- rd_csv("validation", "model_diagnostics.csv")
diag_x <- rd_csv("validation", "exploratory_all_yes_excluded_model_diagnostics.csv")

out_short <- c(hosp = "Hospitalisation", death = "Chikungunya-attributed death")
out_order <- c("hosp", "death")
model_cols <- c(A = "#4D4D4D", B = "#D55E00")            # grey vs vermillion (Okabe-Ito), distinct in luminance
model_shapes <- c(A = 21, B = 23)
model_names <- c(A = "Model A: primary specification", B = "Model B: + four non-core conditions")
prof_long <- c(None = "None (no DM, HTN or CKD)", DM = "DM only", HTN = "HTN only", CKD = "CKD only",
               `DM+HTN` = "DM + HTN", `DM+CKD` = "DM + CKD", `HTN+CKD` = "HTN + CKD", `DM+HTN+CKD` = "DM + HTN + CKD")
cond_short <- c(hepatopathy = "Hepatopathy", hematologic = "Haematological", peptic_ulcer = "Peptic ulcer",
                autoimmune = "Autoimmune", all_four = "All four 'yes'")
minus <- function(x) gsub("-", "−", x, fixed = TRUE)
f_n <- function(x, d) formatC(x, format = "f", digits = d, big.mark = "")
f_int <- function(x) formatC(x, format = "d", big.mark = ",")
f_ci <- function(e, lo, hi, d, sep = "–") paste0(f_n(e, d), " (", f_n(lo, d), sep, f_n(hi, d), ")")
f_ci_to <- function(e, lo, hi, d) minus(paste0(f_n(e, d), " (", f_n(lo, d), " to ", f_n(hi, d), ")"))
f_pct_change <- function(x) minus(ifelse(is.na(x), "—", paste0(ifelse(x > 0, "+", ""), f_n(x, 1))))
risk_dp <- c(hosp = 2, death = 3)   # risk (%) and RD (pp) decimals: mortality risks are small
log_breaks_in <- function(lim, cand = c(0.5, 1, 1.5, 2, 3, 5, 7, 10, 20, 30, 50, 100, 200)) cand[cand >= lim[1] & cand <= lim[2]]

## ============================================================
## Figure S1 - non-core conditions by core profile
## ============================================================
s1a <- dplyr::bind_rows(
  profB |> dplyr::filter(cohort %in% out_order, condition %in% noncore_vars) |>
    dplyr::transmute(cohort, condition, core_profile, n_denominator = n_known, n_yes,
                     prevalence_pct = prevalence_known_pct, lower_pct = prevalence_lower_pct, upper_pct = prevalence_upper_pct),
  patD |> dplyr::transmute(cohort = outcome, condition = "all_four", core_profile, n_denominator = n_profile,
                           n_yes = n_all_four_yes, prevalence_pct = 100 * n_all_four_yes / n_profile,
                           lower_pct = nc_wilson(n_all_four_yes, n_profile)$lower,
                           upper_pct = nc_wilson(n_all_four_yes, n_profile)$upper)) |>
  dplyr::mutate(cohort_label = factor(out_short[cohort], levels = out_short),
                condition_label = factor(cond_short[condition], levels = cond_short),
                profile_label = factor(profile_display[core_profile], levels = rev(profile_display)),
                count = factor(profile_count[core_profile], levels = 0:3),
                y = as.numeric(profile_label) + ifelse(cohort == "hosp", 0.17, -0.17))
x_trans <- scales::pseudo_log_trans(sigma = 0.1, base = 10)
s1_brk <- c(0, 1, 10, 100); s1_minor <- c(0.3, 3, 30)
stopifnot(max(s1a$upper_pct) <= 100, min(s1a$lower_pct) >= 0)
p_s1a <- ggplot2::ggplot(s1a, ggplot2::aes(y = y)) +
  ggplot2::geom_segment(ggplot2::aes(x = lower_pct, xend = upper_pct, yend = y, colour = count), linewidth = 0.4) +
  ggplot2::geom_point(ggplot2::aes(x = prevalence_pct, colour = count, shape = cohort_label,
                                   fill = ifelse(cohort == "hosp", as.character(count), "white")), size = 1.5, stroke = 0.5) +
  ggplot2::facet_grid(. ~ condition_label) +
  ggplot2::scale_x_continuous(trans = x_trans, breaks = s1_brk, minor_breaks = s1_minor, labels = as.character(s1_brk),
                              limits = c(0, 100),
                              expand = ggplot2::expansion(mult = c(0.02, 0.04))) +
  ggplot2::scale_y_continuous(breaks = seq_along(levels(s1a$profile_label)), labels = levels(s1a$profile_label),
                              expand = ggplot2::expansion(add = 0.45)) +
  ggplot2::scale_colour_manual(values = count_colours, guide = "none") +
  ggplot2::scale_fill_manual(values = c(count_colours, white = "white"), guide = "none") +
  ggplot2::scale_shape_manual(values = c(21, 24), labels = c("Hospitalisation cohort", "Mortality cohort"), name = NULL) +
  ggplot2::guides(shape = ggplot2::guide_legend(override.aes = list(fill = c("#1F5FA8", "white"), colour = "#1F5FA8"))) +
  ggplot2::labs(tag = "A", title = "Recorded prevalence among patients with known status",
                x = "Patients with the condition recorded as 'yes' (%, pseudo-logarithmic axis); bars: 95% Wilson CI",
                y = NULL) +
  theme_rev(base_size = 7.5) +
  ggplot2::theme(panel.grid.major.y = ggplot2::element_line(linewidth = 0.2, colour = grid_col),
                 panel.grid.minor.x = ggplot2::element_line(linewidth = 0.15, colour = "#F3F3F3"),
                 panel.spacing.x = ggplot2::unit(2.5, "mm"), axis.text.y = ggplot2::element_text(colour = ink, size = 7),
                 legend.position = "top", legend.justification = "left", legend.margin = ggplot2::margin(0, 0, 0, 0),
                 plot.tag = ggplot2::element_text(face = "bold", size = 10))

s1b <- profB |> dplyr::filter(cohort %in% out_order, condition %in% noncore_vars) |>
  dplyr::select(cohort, condition, core_profile, n_profile, n_not_recorded, n_unknown, n_missing) |>
  dplyr::mutate(col = cond_short[condition])
s1b_head <- c("Patients (N)" = "Patients\n(N)", Hepatopathy = "Hepato-\npathy", Haematological = "Haemato-\nlogical",
              `Peptic ulcer` = "Peptic\nulcer", Autoimmune = "Auto-\nimmune")
s1b <- dplyr::bind_rows(
  s1b |> dplyr::distinct(cohort, core_profile, n_profile) |>
    dplyr::mutate(col = "Patients (N)", label = f_int(n_profile), flag = FALSE),
  s1b |> dplyr::mutate(label = as.character(n_not_recorded), flag = n_not_recorded > 0)) |>
  dplyr::mutate(cohort_label = factor(c(hosp = "Hospitalisation cohort", death = "Mortality cohort")[cohort],
                                      levels = c("Hospitalisation cohort", "Mortality cohort")),
                col = factor(col, levels = c("Patients (N)", cond_short[noncore_vars])),
                profile_label = factor(profile_display[core_profile], levels = rev(profile_display)))
p_s1b <- ggplot2::ggplot(s1b, ggplot2::aes(x = col, y = profile_label)) +
  ggplot2::geom_tile(ggplot2::aes(fill = flag), colour = "#E6E6E6", linewidth = 0.25, width = 0.98, height = 0.92) +
  ggplot2::geom_text(ggplot2::aes(label = label,
                                  colour = ifelse(col == "Patients (N)", "n", ifelse(flag, "flag", "zero"))),
                     size = 2.3, family = "Arial") +
  ggplot2::facet_grid(. ~ cohort_label) +
  ggplot2::scale_fill_manual(values = c(`FALSE` = "white", `TRUE` = "#FBE3D2"), guide = "none") +
  ggplot2::scale_colour_manual(values = c(n = ink, flag = "#A63D00", zero = ink_muted), guide = "none") +
  ggplot2::scale_x_discrete(position = "top", labels = s1b_head) +
  ggplot2::labs(tag = "B", title = "Patients whose status was not recorded (unknown or blank), n",
                x = NULL, y = NULL) +
  theme_rev(base_size = 7.5) +
  ggplot2::theme(axis.line = ggplot2::element_blank(), axis.ticks = ggplot2::element_blank(),
                 axis.text.x.top = ggplot2::element_text(size = 6.2, colour = ink_soft, lineheight = 0.9),
                 axis.text.y = ggplot2::element_text(colour = ink, size = 7),
                 panel.grid = ggplot2::element_blank(), panel.spacing.x = ggplot2::unit(5, "mm"),
                 strip.placement = "outside", plot.tag = ggplot2::element_text(face = "bold", size = 10))
## Panels are not axis-aligned (different facet structures); wrap to avoid empty alignment space.
fig_s1 <- patchwork::wrap_elements(full = p_s1a) / patchwork::wrap_elements(full = p_s1b) +
  patchwork::plot_layout(heights = c(1.45, 1))
save_figure(fig_s1, "FigureS1_noncore_distribution_by_profile", width = 183, height = 140, dir = fig_dir)
readr::write_csv(dplyr::bind_rows(
  dplyr::mutate(s1a, panel = "A", .before = 1) |> dplyr::select(-y),
  dplyr::mutate(s1b, panel = "B", .before = 1)), file.path(fig_dir, "FigureS1_plotted_values.csv"))
log68("Figure S1 saved")

## ============================================================
## Figure S2 - RR, Model A vs Model B (paired forest plot)
## ============================================================
fs2 <- adjust |>
  dplyr::select(outcome_code, core_profile, n_cases, n_events, sparse_lt10_events,
                rr_A, rr_A_lower, rr_A_upper, rr_B, rr_B_lower, rr_B_upper) |>
  tidyr::pivot_longer(c(rr_A, rr_A_lower, rr_A_upper, rr_B, rr_B_lower, rr_B_upper),
                      names_to = c(".value", "model", "bound"), names_pattern = "(rr)_([AB])_?(.*)") |>
  dplyr::mutate(bound = ifelse(bound == "", "est", bound)) |>
  tidyr::pivot_wider(names_from = bound, values_from = rr, names_prefix = "rr_") |>
  dplyr::rename(rr = rr_est) |>
  dplyr::mutate(reference = core_profile == "None",
                gi = match(core_profile, core_profile_levels),
                count = factor(profile_count[core_profile], levels = 0:3),
                count_label = factor(ifelse(count == "0", "", count_labels[as.character(count)]), levels = c("", count_labels[-1])),
                y = -gi + ifelse(reference, 0, ifelse(model == "A", 0.19, -0.19)),
                fill_col = ifelse(sparse_lt10_events, "white", model_cols[model]),
                rr_text = ifelse(reference, "1 (reference)", f_ci(rr, rr_lower, rr_upper, 2)),
                events_text = paste0(f_int(n_events), " / ", f_int(n_cases)))
fs2_plot <- dplyr::filter(fs2, !(reference & model == "B"))
blank_y <- fs2 |> dplyr::distinct(outcome_code, core_profile, gi, count_label) |>
  tidyr::crossing(dy = c(-0.5, 0.5)) |> dplyr::mutate(y = -gi + dy)
forest_s2 <- function(o, title, limits) {
  d <- dplyr::filter(fs2_plot, outcome_code == o); nr <- dplyr::filter(d, !reference)
  stopifnot(min(nr$rr_lower) >= limits[1], max(nr$rr_upper) <= limits[2])
  br <- log_breaks_in(limits)
  ggplot2::ggplot(d, ggplot2::aes(y = y)) +
    ggplot2::geom_blank(data = dplyr::filter(blank_y, outcome_code == o), ggplot2::aes(x = 1, y = y)) +
    ggplot2::geom_vline(xintercept = 1, linewidth = 0.3, colour = ink_muted) +
    ggplot2::geom_segment(data = nr, ggplot2::aes(x = rr_lower, xend = rr_upper, yend = y, colour = model), linewidth = 0.5) +
    ggplot2::geom_point(data = nr, ggplot2::aes(x = rr, colour = model, shape = model, fill = fill_col), size = 1.9, stroke = 0.6) +
    ggplot2::geom_point(data = dplyr::filter(d, reference), ggplot2::aes(x = rr), shape = 21, size = 1.9, stroke = 0.6,
                        colour = count_colours[["0"]], fill = count_colours[["0"]]) +
    ggplot2::facet_grid(count_label ~ ., scales = "free_y", space = "free_y", switch = "y") +
    ggplot2::scale_x_log10(breaks = br, labels = as.character(br), limits = limits,
                           expand = ggplot2::expansion(mult = c(0.03, 0.03))) +
    ggplot2::scale_y_continuous(breaks = -seq_along(core_profile_levels), labels = profile_display[core_profile_levels],
                                expand = c(0, 0)) +
    ggplot2::scale_colour_manual(values = model_cols, labels = model_names, name = NULL) +
    ggplot2::scale_shape_manual(values = model_shapes, labels = model_names, name = NULL) +
    ggplot2::scale_fill_identity() +
    ggplot2::guides(colour = ggplot2::guide_legend(override.aes = list(fill = unname(model_cols)))) +
    ggplot2::labs(title = title, x = "Standardised risk ratio vs None (log scale)", y = NULL) +
    theme_rev() +
    ggplot2::theme(strip.placement = "outside",
                   strip.text.y.left = ggplot2::element_text(angle = 0, hjust = 1, face = "plain", colour = ink_muted, size = 6.8),
                   axis.text.y = ggplot2::element_text(colour = ink, size = 7.5),
                   axis.ticks.y = ggplot2::element_blank(), axis.line.y = ggplot2::element_blank(),
                   panel.spacing.y = ggplot2::unit(1.6, "mm"), plot.margin = ggplot2::margin(4, 2, 4, 4))
}
table_s2 <- function(o, event_word) {
  d <- dplyr::filter(fs2_plot, outcome_code == o)
  ev <- d |> dplyr::distinct(core_profile, gi, count_label, events_text, sparse_lt10_events) |>
    dplyr::mutate(y = -gi, col = 2, text = paste0(events_text, ifelse(sparse_lt10_events, "†", "")), tcol = "muted")
  long <- dplyr::bind_rows(
    dplyr::transmute(d, y, gi, count_label, col = 1, text = rr_text, tcol = ifelse(reference, "ref", model)),
    dplyr::select(ev, y, gi, count_label, col, text, tcol))
  ggplot2::ggplot(long, ggplot2::aes(x = col, y = y, label = text)) +
    ggplot2::geom_blank(data = dplyr::filter(blank_y, outcome_code == o), ggplot2::aes(x = 1, y = y), inherit.aes = FALSE) +
    ggplot2::geom_text(ggplot2::aes(colour = tcol), hjust = 0, size = 2.25, family = "Arial") +
    ggplot2::facet_grid(count_label ~ ., scales = "free_y", space = "free_y") +
    ggplot2::scale_colour_manual(values = c(model_cols, ref = ink, muted = ink_muted), guide = "none") +
    ggplot2::scale_x_continuous(limits = c(1, 2.72), breaks = c(1, 2), labels = c("RR (95% CI)", paste0(event_word, " / cases")),
                                position = "top", expand = c(0, 0)) +
    ggplot2::scale_y_continuous(expand = c(0, 0)) +
    ggplot2::labs(title = " ", x = NULL, y = NULL) +
    theme_rev() +
    ggplot2::theme(axis.line = ggplot2::element_blank(), axis.ticks = ggplot2::element_blank(),
                   axis.text.y = ggplot2::element_blank(),
                   axis.text.x.top = ggplot2::element_text(hjust = 0, colour = ink_soft, size = 6.8, face = "bold"),
                   panel.grid.major.x = ggplot2::element_blank(), strip.text.y = ggplot2::element_blank(),
                   panel.spacing.y = ggplot2::unit(1.6, "mm"), plot.margin = ggplot2::margin(4, 4, 4, 2))
}
lim_for <- function(o) {
  d <- dplyr::filter(fs2_plot, outcome_code == o, !reference)
  c(min(0.95, min(d$rr_lower) * 0.92), max(d$rr_upper) * 1.08)
}
lim_h <- lim_for("hosp"); lim_d <- lim_for("death")
fig_s2 <- (forest_s2("hosp", "A  Hospitalisation", lim_h) | table_s2("hosp", "Hosp.")) /
  (forest_s2("death", "B  Chikungunya-attributed death", lim_d) | table_s2("death", "Deaths")) +
  patchwork::plot_layout(widths = c(1.75, 1), guides = "collect") &
  ggplot2::theme(legend.position = "bottom", legend.text = ggplot2::element_text(size = 7.2))
save_figure(fig_s2, "FigureS2_RR_model_A_vs_B", width = 183, height = 170, dir = fig_dir)
readr::write_csv(fs2 |> dplyr::transmute(panel = ifelse(outcome_code == "hosp", "A", "B"), outcome = out_short[outcome_code],
                                         core_profile, model, model_label = model_names[model], n_cases, n_events,
                                         sparse_lt10_events, rr, rr_lower, rr_upper, rr_text, events_text,
                                         axis_min = ifelse(outcome_code == "hosp", lim_h[1], lim_d[1]),
                                         axis_max = ifelse(outcome_code == "hosp", lim_h[2], lim_d[2])),
                 file.path(fig_dir, "FigureS2_plotted_values.csv"))
log68("Figure S2 axes: hosp %.2f-%.2f, death %.2f-%.2f", lim_h[1], lim_h[2], lim_d[1], lim_d[2])

## ============================================================
## Figure S3 - percentage change in RR, A -> B (descriptive)
## ============================================================
fs3 <- adjust |> dplyr::filter(core_profile != "None") |>
  dplyr::transmute(outcome_code, core_profile, n_events, sparse_lt10_events, rr_A, rr_B,
                   pct_change = rr_pct_change_B_vs_A,
                   profile_label = factor(profile_display[core_profile], levels = rev(profile_display[-1])),
                   count = factor(profile_count[core_profile], levels = 0:3),
                   label = f_pct_change(pct_change))
s3_panel <- function(o, title) {
  d <- dplyr::filter(fs3, outcome_code == o)
  rng <- range(c(0, d$pct_change)); pad <- 0.28 * max(diff(rng), 10)
  lim <- c(rng[1] - ifelse(rng[1] < 0, pad, 0.08 * pad), rng[2] + ifelse(rng[2] > 0, pad, 0.08 * pad))
  ggplot2::ggplot(d, ggplot2::aes(y = profile_label)) +
    ggplot2::geom_vline(xintercept = 0, linewidth = 0.4, colour = "#7A7A7A") +
    ggplot2::geom_segment(ggplot2::aes(x = 0, xend = pct_change, yend = profile_label, colour = count), linewidth = 0.6) +
    ggplot2::geom_point(ggplot2::aes(x = pct_change, colour = count, fill = ifelse(sparse_lt10_events, "white", as.character(count))),
                        shape = 21, size = 2, stroke = 0.6) +
    ggplot2::geom_text(ggplot2::aes(x = pct_change, label = paste0(label, "%"), hjust = ifelse(pct_change >= 0, -0.35, 1.35)),
                       size = 2.3, family = "Arial", colour = ink_soft) +
    ggplot2::scale_colour_manual(values = count_colours, guide = "none") +
    ggplot2::scale_fill_manual(values = c(count_colours, white = "white"), guide = "none") +
    ggplot2::scale_x_continuous(limits = lim, labels = function(x) minus(format(x, trim = TRUE)),
                                breaks = scales::breaks_pretty(5)) +
    ggplot2::labs(title = title, x = "Change in RR, Model A → Model B (%)", y = NULL) +
    theme_rev() +
    ggplot2::theme(axis.text.y = ggplot2::element_text(colour = ink, size = 7.5), axis.ticks.y = ggplot2::element_blank(),
                   axis.line.y = ggplot2::element_blank(),
                   panel.grid.major.y = ggplot2::element_line(linewidth = 0.2, colour = grid_col))
}
fig_s3 <- (s3_panel("hosp", "A  Hospitalisation") | s3_panel("death", "B  Chikungunya-attributed death")) +
  patchwork::plot_annotation(caption = paste0(
    "Percentage change = 100 × (RR Model B / RR Model A − 1), both on the same complete-case sample and standardisation target.\n",
    "Descriptive comparison of point estimates from two separately fitted models; no uncertainty interval is shown or implied. ",
    "Open markers: < 10 outcome events."),
    theme = ggplot2::theme(plot.caption = ggplot2::element_text(family = "Arial", size = 6.5, colour = ink_soft, hjust = 0)))
save_figure(fig_s3, "FigureS3_RR_percentage_change_A_to_B", width = 183, height = 80, dir = fig_dir)
readr::write_csv(fs3 |> dplyr::transmute(panel = ifelse(outcome_code == "hosp", "A", "B"), outcome = out_short[outcome_code],
                                         core_profile, n_events, sparse_lt10_events, rr_A, rr_B, pct_change, label),
                 file.path(fig_dir, "FigureS3_plotted_values.csv"))

## ============================================================
## Figure S4 - within-count RDs, Model A vs Model B
## ============================================================
rows <- tibble::tribble(
  ~profile_a, ~profile_b, ~group, ~y,
  NA, NA, "One condition", 8, "DM", "HTN", "One condition", 7, "CKD", "HTN", "One condition", 6,
  "CKD", "DM", "One condition", 5, NA, NA, "Two conditions", 3.4, "DM+CKD", "DM+HTN", "Two conditions", 2.4,
  "HTN+CKD", "DM+HTN", "Two conditions", 1.4, "HTN+CKD", "DM+CKD", "Two conditions", 0.4)
lab <- function(a, b) paste0(gsub("+", " + ", a, fixed = TRUE), " vs ", gsub("+", " + ", b, fixed = TRUE))
fs4 <- adjust_rd |>
  dplyr::select(outcome_code, group, profile_a, profile_b, contrast, n_events_a, n_events_b, sparse,
                rd_pp_A, rd_lower_pp_A, rd_upper_pp_A, rd_pp_B, rd_lower_pp_B, rd_upper_pp_B) |>
  tidyr::pivot_longer(c(rd_pp_A, rd_lower_pp_A, rd_upper_pp_A, rd_pp_B, rd_lower_pp_B, rd_upper_pp_B),
                      names_to = c("what", "model"), names_pattern = "^(rd_pp|rd_lower_pp|rd_upper_pp)_([AB])$") |>
  tidyr::pivot_wider(names_from = what, values_from = value) |>
  dplyr::inner_join(dplyr::filter(rows, !is.na(profile_a)), by = c("profile_a", "profile_b", "group")) |>
  dplyr::mutate(y = y + ifelse(model == "A", 0.17, -0.17), k = risk_dp[outcome_code],
                fill_col = ifelse(sparse, "white", model_cols[model]),
                text = paste0(model, ": ", mapply(f_ci_to, rd_pp, rd_lower_pp, rd_upper_pp, k)),
                comparison = lab(profile_a, profile_b))
stopifnot(nrow(fs4) == 24)
y_lim <- c(-0.25, 8.6)
base_void <- function() ggplot2::theme_void(base_family = "Arial") +
  ggplot2::theme(plot.title = ggplot2::element_text(face = "bold", size = 8.4, colour = ink, hjust = 0, margin = ggplot2::margin(b = 4)),
                 plot.title.position = "plot", plot.background = ggplot2::element_rect(fill = "white", colour = NA))
p_s4_lab <- ggplot2::ggplot() +
  ggplot2::geom_text(data = dplyr::filter(rows, is.na(profile_a)), ggplot2::aes(x = 0, y = y, label = group),
                     hjust = 0, size = 2.6, fontface = "bold", colour = ink_soft, family = "Arial") +
  ggplot2::geom_text(data = dplyr::filter(rows, !is.na(profile_a)) |>
                       dplyr::mutate(label = paste0(gsub("+", " + ", profile_a, fixed = TRUE), "\nvs ",
                                                    gsub("+", " + ", profile_b, fixed = TRUE))),
                     ggplot2::aes(x = 0.06, y = y, label = label), hjust = 0, size = 2.5, colour = ink, family = "Arial",
                     lineheight = 0.9) +
  ggplot2::scale_x_continuous(limits = c(0, 1), expand = c(0, 0)) +
  ggplot2::scale_y_continuous(limits = y_lim, expand = c(0, 0)) +
  ggplot2::coord_cartesian(clip = "off") +
  ggplot2::labs(title = "Comparison") + base_void() + ggplot2::theme(plot.margin = ggplot2::margin(6, 0, 6, 6))
s4_panel <- function(o, title, step) {
  d <- dplyr::filter(fs4, outcome_code == o)
  lim <- c(min(0, floor(min(d$rd_lower_pp) / step) * step), max(0, ceiling(max(d$rd_upper_pp) / step) * step))
  stopifnot(min(d$rd_lower_pp) >= lim[1], max(d$rd_upper_pp) <= lim[2])
  brk <- seq(lim[1], lim[2], by = step); text_x <- lim[2] + 0.05 * diff(lim)
  ggplot2::ggplot(d, ggplot2::aes(y = y)) +
    ggplot2::geom_vline(xintercept = brk, linewidth = 0.2, colour = "#EBEBEB") +
    ggplot2::geom_vline(xintercept = 0, linewidth = 0.4, colour = "#7A7A7A") +
    ggplot2::geom_segment(ggplot2::aes(x = rd_lower_pp, xend = rd_upper_pp, yend = y, colour = model), linewidth = 0.5) +
    ggplot2::geom_point(ggplot2::aes(x = rd_pp, colour = model, shape = model, fill = fill_col), size = 1.7, stroke = 0.55) +
    ggplot2::geom_text(ggplot2::aes(x = text_x, label = text, colour = model), hjust = 0, size = 2.15, family = "Arial",
                       show.legend = FALSE) +
    ggplot2::annotate("text", x = text_x, y = 8, label = "RD, pp (95% CI)", hjust = 0, size = 2.4, fontface = "bold",
                      colour = ink_soft, family = "Arial") +
    ggplot2::scale_colour_manual(values = model_cols, labels = model_names, name = NULL) +
    ggplot2::scale_shape_manual(values = model_shapes, labels = model_names, name = NULL) +
    ggplot2::scale_fill_identity() +
    ggplot2::guides(colour = ggplot2::guide_legend(override.aes = list(fill = unname(model_cols)))) +
    ggplot2::scale_x_continuous(breaks = brk, labels = function(x) minus(format(x, trim = TRUE, drop0trailing = TRUE))) +
    ggplot2::scale_y_continuous(expand = c(0, 0)) +
    ggplot2::coord_cartesian(xlim = lim, ylim = y_lim, expand = FALSE, clip = "off") +
    ggplot2::labs(title = title, x = "Standardised risk difference\n(percentage points)", y = NULL) +
    base_void() +
    ggplot2::theme(axis.line.x = ggplot2::element_line(linewidth = 0.3, colour = "#333333"),
                   axis.ticks.x = ggplot2::element_line(linewidth = 0.3, colour = "#333333"),
                   axis.ticks.length.x = ggplot2::unit(1.2, "mm"),
                   axis.text.x = ggplot2::element_text(size = 6.8, colour = "#333333", margin = ggplot2::margin(t = 2)),
                   axis.title.x = ggplot2::element_text(size = 7.2, colour = ink, margin = ggplot2::margin(t = 4), lineheight = 1.05),
                   legend.position = "bottom", plot.margin = ggplot2::margin(6, 78, 6, 4))
}
step_h <- 2; step_d <- if (max(abs(c(fs4$rd_lower_pp[fs4$outcome_code == "death"], fs4$rd_upper_pp[fs4$outcome_code == "death"]))) > 3) 1 else 0.5
fig_s4 <- (p_s4_lab | s4_panel("hosp", "A  Hospitalisation", step_h) | s4_panel("death", "B  Chikungunya-attributed death", step_d)) +
  patchwork::plot_layout(widths = c(0.5, 1, 1), guides = "collect") &
  ggplot2::theme(legend.position = "bottom", legend.text = ggplot2::element_text(size = 7, family = "Arial"))
save_figure(fig_s4, "FigureS4_within_count_RD_A_vs_B", width = 183, height = 100, dir = fig_dir)
readr::write_csv(fs4 |> dplyr::transmute(panel = ifelse(outcome_code == "hosp", "A", "B"), outcome = out_short[outcome_code],
                                         group, comparison, profile_a, profile_b, model, model_label = model_names[model],
                                         rd_pp, rd_lower_pp, rd_upper_pp, n_events_a, n_events_b,
                                         sparse_either_profile_lt10_events = sparse, displayed_text = text),
                 file.path(fig_dir, "FigureS4_plotted_values.csv"))

## ============================================================
## Figure S5 - EXPLORATORY: excluding the all-"yes" recording pattern
## ============================================================
an_lab <- c(A_full_on_restricted = "Model A (all complete cases), restricted target",
            A_restricted = "Primary specification refitted without the pattern",
            B_restricted = "Model B refitted without the pattern")
an_cols <- c(A_full_on_restricted = "#4D4D4D", A_restricted = "#0072B2", B_restricted = "#D55E00")
an_shapes <- c(A_full_on_restricted = 21, A_restricted = 22, B_restricted = 23)
fs5 <- excl |> dplyr::filter(core_profile != "None") |>
  dplyr::transmute(outcome_code, core_profile, analysis, n_cases, n_events, rr, rr_lower, rr_upper,
                   sparse = n_events < 10,
                   profile_label = factor(profile_display[core_profile], levels = rev(profile_display[-1])),
                   y = as.numeric(profile_label) + c(A_full_on_restricted = 0.24, A_restricted = 0, B_restricted = -0.24)[analysis],
                   fill_col = ifelse(sparse, "white", an_cols[analysis]))
s5_panel <- function(o, title) {
  d <- dplyr::filter(fs5, outcome_code == o)
  lim <- c(min(0.95, min(d$rr_lower) * 0.92), max(d$rr_upper) * 1.08); br <- log_breaks_in(lim)
  ggplot2::ggplot(d, ggplot2::aes(y = y)) +
    ggplot2::geom_vline(xintercept = 1, linewidth = 0.3, colour = ink_muted) +
    ggplot2::geom_segment(ggplot2::aes(x = rr_lower, xend = rr_upper, yend = y, colour = analysis), linewidth = 0.45) +
    ggplot2::geom_point(ggplot2::aes(x = rr, colour = analysis, shape = analysis, fill = fill_col), size = 1.6, stroke = 0.55) +
    ggplot2::scale_x_log10(limits = lim, breaks = br, labels = as.character(br)) +
    ggplot2::scale_y_continuous(breaks = seq_along(levels(d$profile_label)), labels = levels(d$profile_label),
                                expand = ggplot2::expansion(add = 0.5)) +
    ggplot2::scale_colour_manual(values = an_cols, labels = an_lab, name = NULL) +
    ggplot2::scale_shape_manual(values = an_shapes, labels = an_lab, name = NULL) +
    ggplot2::scale_fill_identity() +
    ggplot2::guides(colour = ggplot2::guide_legend(nrow = 3, override.aes = list(fill = unname(an_cols)))) +
    ggplot2::labs(title = title, x = "Standardised risk ratio vs None (log scale)", y = NULL) +
    theme_rev() +
    ggplot2::theme(axis.text.y = ggplot2::element_text(colour = ink, size = 7.5), axis.ticks.y = ggplot2::element_blank(),
                   axis.line.y = ggplot2::element_blank(),
                   panel.grid.major.y = ggplot2::element_line(linewidth = 0.2, colour = grid_col))
}
fig_s5 <- (s5_panel("hosp", "A  Hospitalisation") | s5_panel("death", "B  Chikungunya-attributed death")) +
  patchwork::plot_layout(guides = "collect") +
  patchwork::plot_annotation(caption = paste0(
    "Exploratory, post hoc analysis: complete cases excluding records with all four non-core conditions recorded as 'yes'.\n",
    "All three estimates are standardised to this restricted sample. Intervals: 95% CI from ", f_int(max(excl$n_draws)), " coefficient draws per model.\n",
    "Open markers: < 10 outcome events in the restricted sample."),
    theme = ggplot2::theme(plot.caption = ggplot2::element_text(family = "Arial", size = 6.5, colour = ink_soft, hjust = 0))) &
  ggplot2::theme(legend.position = "bottom", legend.text = ggplot2::element_text(size = 7, family = "Arial"))
save_figure(fig_s5, "FigureS5_exploratory_all_yes_excluded_RR", width = 183, height = 105, dir = fig_dir)
readr::write_csv(fs5 |> dplyr::transmute(panel = ifelse(outcome_code == "hosp", "A", "B"), outcome = out_short[outcome_code],
                                         core_profile, analysis, analysis_label = an_lab[analysis], n_cases, n_events, sparse,
                                         rr, rr_lower, rr_upper),
                 file.path(fig_dir, "FigureS5_plotted_values.csv"))
log68("Figures S3-S5 saved")

## ============================================================
## Table helpers (csv with BOM, xlsx, docx)
## ============================================================
ft_style <- function(ft, group_rows = NULL) {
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
write_tables <- function(stem, title, display, numeric_df, notes, landscape = FALSE, widths = NULL, group_rows = NULL,
                         extra = NULL) {
  readr::write_excel_csv(numeric_df, file.path(tab_dir, paste0(stem, ".csv")))
  wb <- openxlsx::createWorkbook()
  hs <- openxlsx::createStyle(textDecoration = "bold", border = "TopBottom", wrapText = TRUE, valign = "center")
  openxlsx::addWorksheet(wb, "Table")
  openxlsx::writeData(wb, "Table", title, startRow = 1); openxlsx::addStyle(wb, "Table", openxlsx::createStyle(textDecoration = "bold"), 1, 1)
  openxlsx::writeData(wb, "Table", display, startRow = 3, headerStyle = hs)
  openxlsx::writeData(wb, "Table", data.frame(Notes = notes), startRow = nrow(display) + 5, colNames = FALSE)
  openxlsx::setColWidths(wb, "Table", cols = seq_len(ncol(display)), widths = "auto")
  openxlsx::freezePane(wb, "Table", firstActiveRow = 4)
  if (!is.null(extra)) for (nm in names(extra)) {
    openxlsx::addWorksheet(wb, nm); openxlsx::writeData(wb, nm, extra[[nm]]$display, headerStyle = hs)
    openxlsx::setColWidths(wb, nm, cols = seq_len(ncol(extra[[nm]]$display)), widths = "auto")
  }
  openxlsx::addWorksheet(wb, "Numeric values"); openxlsx::writeData(wb, "Numeric values", numeric_df, headerStyle = hs)
  openxlsx::saveWorkbook(wb, file.path(tab_dir, paste0(stem, ".xlsx")), overwrite = TRUE)
  ft <- flextable::flextable(display) |> ft_style(group_rows)
  if (!is.null(widths)) for (j in seq_along(widths)) ft <- flextable::width(ft, j = j, width = widths[j])
  ft <- flextable::set_table_properties(ft, layout = if (is.null(widths)) "autofit" else "fixed")
  ps <- officer::prop_section(page_size = officer::page_size(orient = if (landscape) "landscape" else "portrait"),
                              page_margins = officer::page_mar(top = 0.6, bottom = 0.6, left = 0.6, right = 0.6))
  doc <- officer::read_docx() |> officer::body_set_default_section(ps) |>
    officer::body_add_fpar(officer::fpar(officer::ftext(title, officer::fp_text(font.family = "Arial", bold = TRUE, font.size = 9.5)))) |>
    officer::body_add_par("", style = "Normal") |> flextable::body_add_flextable(ft, align = "left")
  if (!is.null(extra)) for (nm in names(extra)) {
    fe <- flextable::flextable(extra[[nm]]$display) |> ft_style(extra[[nm]]$group_rows)
    if (!is.null(extra[[nm]]$widths)) for (j in seq_along(extra[[nm]]$widths)) fe <- flextable::width(fe, j = j, width = extra[[nm]]$widths[j])
    fe <- flextable::set_table_properties(fe, layout = if (is.null(extra[[nm]]$widths)) "autofit" else "fixed")
    doc <- doc |> officer::body_add_par("", style = "Normal") |>
      officer::body_add_fpar(officer::fpar(officer::ftext(extra[[nm]]$title, officer::fp_text(font.family = "Arial", bold = TRUE, font.size = 8.5)))) |>
      flextable::body_add_flextable(fe, align = "left")
  }
  for (n in notes) doc <- officer::body_add_fpar(doc, officer::fpar(officer::ftext(n, officer::fp_text(font.family = "Arial", font.size = 7.5)),
                                                                     fp_p = officer::fp_par(padding.top = 2)))
  print(doc, target = file.path(tab_dir, paste0(stem, ".docx")))
}
grp_rows <- function(x) { r <- which(x[-1] != x[-length(x)]); if (length(r)) r else NULL }

## ============================================================
## Table S1 - recording and prevalence of the four conditions
## ============================================================
t1_prof <- profB |> dplyr::filter(cohort %in% out_order, condition %in% noncore_vars)
t1_tot <- recA |> dplyr::filter(cohort %in% out_order) |>
  dplyr::transmute(cohort, condition, core_profile = "All profiles", n_profile = n_total, n_yes, n_known,
                   n_not_recorded = n_unknown + n_missing, n_unknown, n_missing, prevalence_known_pct)
t1_long <- dplyr::bind_rows(t1_prof |> dplyr::select(cohort, condition, core_profile, n_profile, n_yes, n_known, n_not_recorded,
                                                     n_unknown, n_missing, prevalence_known_pct), t1_tot)
t1_all4 <- dplyr::bind_rows(patD |> dplyr::transmute(cohort = outcome, core_profile, n_all_four_yes, n_cc = n_profile),
                            patD |> dplyr::group_by(cohort = outcome) |>
                              dplyr::summarise(core_profile = "All profiles", n_all_four_yes = sum(n_all_four_yes), n_cc = sum(n_profile), .groups = "drop"))
t1_unrec <- dplyr::bind_rows(
  ccR |> dplyr::filter(core_profile != "All profiles") |> dplyr::transmute(cohort = outcome, core_profile, n_any_unrecorded = n_excluded, n_orig = n_original),
  ccR |> dplyr::filter(core_profile == "All profiles") |> dplyr::transmute(cohort = outcome, core_profile, n_any_unrecorded = n_excluded, n_orig = n_original))
t1_num <- t1_long |>
  dplyr::select(cohort, core_profile, n_profile, condition, n_yes, n_known, prevalence_known_pct, n_not_recorded, n_unknown, n_missing) |>
  tidyr::pivot_wider(names_from = condition, values_from = c(n_yes, n_known, prevalence_known_pct, n_not_recorded, n_unknown, n_missing)) |>
  dplyr::left_join(t1_all4, by = c("cohort", "core_profile")) |>
  dplyr::left_join(t1_unrec, by = c("cohort", "core_profile")) |>
  dplyr::mutate(pct_all_four_yes = 100 * n_all_four_yes / n_cc, pct_any_unrecorded = 100 * n_any_unrecorded / n_orig,
                cohort = factor(cohort, levels = out_order),
                core_profile = factor(core_profile, levels = c(core_profile_levels, "All profiles"))) |>
  dplyr::arrange(cohort, core_profile) |>
  dplyr::mutate(cohort = as.character(cohort), core_profile = as.character(core_profile))
stopifnot(all(t1_num$n_profile == t1_num$n_orig))
cell_prev <- function(p, n) paste0(f_n(p, 2), " (", f_int(n), ")")
t1_disp <- t1_num |> dplyr::transmute(
  `Outcome cohort` = c(hosp = "Hospitalisation", death = "Mortality")[cohort],
  `Core profile` = ifelse(core_profile == "All profiles", "All profiles", prof_long[core_profile]),
  `Patients, N` = f_int(n_profile),
  `Hepatopathy, % (n)` = cell_prev(prevalence_known_pct_hepatopathy, n_yes_hepatopathy),
  `Haematological disease, % (n)` = cell_prev(prevalence_known_pct_hematologic, n_yes_hematologic),
  `Peptic ulcer disease, % (n)` = cell_prev(prevalence_known_pct_peptic_ulcer, n_yes_peptic_ulcer),
  `Autoimmune disease, % (n)` = cell_prev(prevalence_known_pct_autoimmune, n_yes_autoimmune),
  `All four recorded 'yes', % (n)` = cell_prev(pct_all_four_yes, n_all_four_yes),
  `Any of the four not recorded, n (%)` = paste0(f_int(n_any_unrecorded), " (", f_n(pct_any_unrecorded, 3), ")"))
max_unrec <- max(c(t1_num$n_not_recorded_hepatopathy, t1_num$n_not_recorded_hematologic, t1_num$n_not_recorded_peptic_ulcer,
                   t1_num$n_not_recorded_autoimmune)[t1_num$core_profile != "All profiles"])
t1_notes <- c(
  "Prevalence = patients recorded as 'yes' divided by patients whose status was recorded ('yes' or 'no'); unknown (SINAN code 9) and blank values are counted as not recorded and are never treated as absence of the condition.",
  sprintf("Patients with a status not recorded: at most %d per profile and condition; per-condition unknown and blank counts are given in the CSV/XLSX file ('Numeric values').", max_unrec),
  "All four recorded 'yes': denominator = patients with all four conditions recorded. In DM + HTN + CKD these patients have all seven SINAN comorbidity fields recorded as 'yes' (see Table S5).",
  "Profiles are mutually exclusive combinations of diabetes mellitus (DM), hypertension (HTN) and chronic kidney disease (CKD). Cohorts as in the primary analysis (hospitalisation N = 776,072; mortality N = 983,947).")
write_tables("TableS1_noncore_recording_prevalence",
             "Table S1. Recording and prevalence of four additional underlying conditions by core multimorbidity profile and outcome cohort",
             t1_disp, t1_num, t1_notes, landscape = TRUE, widths = c(0.85, 1.35, 0.75, 1.05, 1.05, 1.05, 1.05, 1.05, 1.05),
             group_rows = grp_rows(t1_disp$`Outcome cohort`))

## ============================================================
## Table S2 - standardised risks and RRs: primary, A, B
## ============================================================
t2_num <- adjust |>
  dplyr::left_join(dplyr::select(selection, outcome_code, core_profile, n_cases_full, n_events_full, rr_primary, rr_primary_lower,
                                 rr_primary_upper, risk_primary, rr_pct_change_A_vs_primary),
                   by = c("outcome_code", "core_profile")) |>
  dplyr::mutate(outcome_code = factor(outcome_code, levels = out_order), core_profile = factor(core_profile, levels = core_profile_levels)) |>
  dplyr::arrange(outcome_code, core_profile) |>
  dplyr::mutate(outcome_code = as.character(outcome_code), core_profile = as.character(core_profile)) |>
  dplyr::select(outcome_code, outcome, core_profile, n_cases_full, n_events_full, n_cases, n_events, sparse_lt10_events,
                rr_primary, rr_primary_lower, rr_primary_upper, rr_A, rr_A_lower, rr_A_upper, rr_B, rr_B_lower, rr_B_upper,
                rr_pct_change_B_vs_A, rr_pct_change_A_vs_primary, risk_primary, risk_A, risk_A_lower, risk_A_upper,
                risk_B, risk_B_lower, risk_B_upper, log_rr_shift_in_sd_A_units)
rr_cell <- function(cp, e, lo, hi) ifelse(cp == "None", "1.00 (reference)", f_ci(e, lo, hi, 2))
t2_disp <- t2_num |> dplyr::transmute(
  Outcome = out_short[outcome_code],
  `Core profile` = prof_long[core_profile],
  `Patients / events, sensitivity cohort` = paste0(f_int(n_cases), " / ", f_int(n_events), ifelse(sparse_lt10_events, "†", "")),
  `Primary RR, full cohort (95% CI)` = rr_cell(core_profile, rr_primary, rr_primary_lower, rr_primary_upper),
  `Model A RR (95% CI)` = rr_cell(core_profile, rr_A, rr_A_lower, rr_A_upper),
  `Model B RR (95% CI)` = rr_cell(core_profile, rr_B, rr_B_lower, rr_B_upper),
  `Change in RR, A → B (%)` = ifelse(core_profile == "None", "—", f_pct_change(rr_pct_change_B_vs_A)),
  `Model A risk, % (95% CI)` = mapply(function(e, lo, hi, o) f_ci(100 * e, 100 * lo, 100 * hi, risk_dp[[o]]), risk_A, risk_A_lower, risk_A_upper, outcome_code),
  `Model B risk, % (95% CI)` = mapply(function(e, lo, hi, o) f_ci(100 * e, 100 * lo, 100 * hi, risk_dp[[o]]), risk_B, risk_B_lower, risk_B_upper, outcome_code))
sel_max <- max(abs(selection$rr_pct_change_A_vs_primary), na.rm = TRUE)
t2_notes <- c(
  "Standardisation targets differ by column. Primary RR: primary model (hospitalisation H2; mortality H0) fitted to the full outcome cohort and standardised to its observed joint distribution of exact age, sex, year and state (4,000 draws; Table 2 of the manuscript). Models A and B: fitted to the complete-case sensitivity cohort (all four non-core conditions recorded 'yes' or 'no') and both standardised to the same complete-case joint distribution of exact age, sex, year, state and the four non-core conditions (4,000 draws each).",
  "Model A = primary specification refitted on the complete-case cohort. Model B = Model A + hepatopathy, haematological disease, peptic ulcer disease and autoimmune disease (binary, reference 'no'; main effects). Reference category for all RRs: None (no DM, HTN or CKD).",
  sprintf("Selection effect (primary vs Model A): largest absolute difference in any profile RR %.2f%% (see CSV). Adjustment effect: Change in RR, A → B (%%) = 100 × (RR Model B / RR Model A − 1); a descriptive comparison of point estimates, for which no confidence interval is computed.", sel_max),
  "Risks are standardised absolute risks in percent (hospitalisation, 2 decimals; chikungunya-attributed death, 3 decimals). RR, risk ratio. † Fewer than 10 outcome events in the profile (DM + CKD, mortality): estimates are imprecise.")
write_tables("TableS2_standardised_risks_RRs_sensitivity",
             "Table S2. Sensitivity of standardised risks and risk ratios to adjustment for four additional underlying conditions",
             t2_disp, t2_num, t2_notes, landscape = TRUE, widths = c(1.0, 1.35, 1.05, 1.15, 1.1, 1.1, 0.75, 1.15, 1.15),
             group_rows = grp_rows(t2_disp$Outcome))

## ============================================================
## Table S3 - within-count contrasts
## ============================================================
t3_num <- adjust_rd |>
  dplyr::mutate(outcome_code = factor(outcome_code, levels = out_order)) |>
  dplyr::left_join(dplyr::filter(rows, !is.na(profile_a)) |> dplyr::select(profile_a, profile_b, y), by = c("profile_a", "profile_b")) |>
  dplyr::arrange(outcome_code, dplyr::desc(y)) |> dplyr::mutate(outcome_code = as.character(outcome_code)) |>
  dplyr::select(outcome_code, outcome, group, profile_a, profile_b, contrast, n_events_a, n_events_b, sparse,
                rd_pp_primary, rd_lower_pp_primary, rd_upper_pp_primary, rd_pp_A, rd_lower_pp_A, rd_upper_pp_A,
                rd_pp_B, rd_lower_pp_B, rd_upper_pp_B, rd_change_B_minus_A_pp, rd_change_A_minus_primary_pp,
                prop_draws_rd_gt0_A, prop_draws_rd_gt0_B, rr_contrast_A, rr_contrast_lower_A, rr_contrast_upper_A,
                rr_contrast_B, rr_contrast_lower_B, rr_contrast_upper_B)
t3_disp <- t3_num |> dplyr::transmute(
  Outcome = out_short[outcome_code], Group = group, Contrast = lab(profile_a, profile_b),
  `Events (first / second)` = paste0(f_int(n_events_a), " / ", f_int(n_events_b), ifelse(sparse, "†", "")),
  `Primary RD, pp (95% CI)` = mapply(f_ci_to, rd_pp_primary, rd_lower_pp_primary, rd_upper_pp_primary, risk_dp[outcome_code]),
  `Model A RD, pp (95% CI)` = mapply(f_ci_to, rd_pp_A, rd_lower_pp_A, rd_upper_pp_A, risk_dp[outcome_code]),
  `Model B RD, pp (95% CI)` = mapply(f_ci_to, rd_pp_B, rd_lower_pp_B, rd_upper_pp_B, risk_dp[outcome_code]),
  `Change B − A, pp` = minus(mapply(function(x, k) paste0(ifelse(x > 0, "+", ""), f_n(x, k)), rd_change_B_minus_A_pp, risk_dp[outcome_code])))
t3_notes <- c(
  "RD = standardised risk of the first-listed profile minus that of the second-listed profile, in percentage points (pp); positive values indicate a higher risk in the first-listed profile. Both risks in each contrast are computed from the same coefficient draw; 95% CIs are pointwise percentile intervals (not adjusted for multiplicity; Bonferroni-simultaneous intervals are given in the CSV).",
  "Primary RD: full-cohort primary model and target (Figure 3 of the manuscript). Models A and B: same complete-case cohort and target (see Table S2). Change B − A is a descriptive difference between point estimates of two separately fitted models; no confidence interval is computed for it.",
  "Hospitalisation RDs to 2 decimals; chikungunya-attributed death RDs to 3 decimals. † Contrast involves a profile with fewer than 10 outcome events (DM + CKD, mortality).")
write_tables("TableS3_within_count_contrasts_sensitivity",
             "Table S3. Within-count standardised risk differences under Model A (primary specification) and Model B (additionally adjusted)",
             t3_disp, t3_num, t3_notes, landscape = TRUE, widths = c(1.15, 0.95, 1.45, 0.9, 1.45, 1.45, 1.45, 0.8),
             group_rows = grp_rows(t3_disp$Outcome))

## ============================================================
## Table S4 - retention and model diagnostics
## ============================================================
t4_num <- ccR |>
  dplyr::mutate(outcome = factor(outcome, levels = out_order), core_profile = factor(core_profile, levels = c(core_profile_levels, "All profiles"))) |>
  dplyr::arrange(outcome, core_profile) |> dplyr::mutate(outcome = as.character(outcome), core_profile = as.character(core_profile)) |>
  dplyr::select(outcome, core_profile, n_original, events_original, n_complete_case, events_complete_case, n_excluded, events_excluded,
                pct_retained, pct_events_retained, fewer_than_10_events_cc)
t4_disp <- t4_num |> dplyr::transmute(
  Outcome = out_short[outcome], `Core profile` = ifelse(core_profile == "All profiles", "All profiles", prof_long[core_profile]),
  `Original cohort, N / events` = paste0(f_int(n_original), " / ", f_int(events_original)),
  `Complete cases, N / events` = paste0(f_int(n_complete_case), " / ", f_int(events_complete_case),
                                        ifelse(fewer_than_10_events_cc %in% TRUE, "†", "")),
  `Excluded, N / events` = paste0(f_int(n_excluded), " / ", f_int(events_excluded)),
  `Patients retained, %` = f_n(pct_retained, 3),
  `Events retained, %` = f_n(pct_events_retained, 3))
diag_all <- dplyr::bind_rows(dplyr::mutate(diag, analysis = "Main sensitivity"),
                             dplyr::mutate(diag_x, analysis = "Exploratory (all-'yes' pattern excluded)"))
t4b_num <- diag_all |> dplyr::select(analysis, model_id, outcome, model, n, events, family, link, method, discrete, converged,
                                      n_warnings, warnings, aic, total_edf, deviance_explained_pct, n_coef, vcov_positive_definite,
                                      vcov_condition, smooth_edf, k_index, k_check_p, fit_seconds)
t4b_disp <- t4b_num |> dplyr::transmute(
  Analysis = analysis, Model = model_id, `N / events` = paste0(f_int(n), " / ", f_int(events)),
  Converged = ifelse(converged, "Yes", "No"),
  `Warnings` = ifelse(n_warnings == 0, "None", warnings),
  AIC = f_n(aic, 1), `Total EDF` = f_n(total_edf, 1), `Deviance explained, %` = f_n(deviance_explained_pct, 2),
  `Covariance positive definite (condition no.)` = paste0(ifelse(vcov_positive_definite, "Yes", "No"), " (", formatC(vcov_condition, format = "e", digits = 1), ")"),
  `k-index (smooths)` = ifelse(is.na(k_index), "not computed", k_index))
t4_notes <- c(
  "Complete cases: all four non-core conditions (hepatopathy, haematological disease, peptic ulcer disease, autoimmune disease) recorded 'yes' or 'no'. Original cohorts are the primary hospitalisation and mortality cohorts, reproduced exactly (row-by-row identity with the primary model frames).",
  "† Fewer than 10 outcome events (descriptive flag, not a validity threshold).",
  "All models: mgcv::bam, binomial family with logit link, fREML, discrete = TRUE. The warning 'model has repeated 1-d smooths of same variable' arises from the H2 design (common age smooth plus profile-specific age deviations) and is also produced by the primary H2 model; it does not indicate non-convergence. k-index: basis-dimension check for s(state), s(age) and, for H2, s(age, profile) (NA for the random effect).")
write_tables("TableS4_retention_and_model_diagnostics",
             "Table S4. Complete-case retention by outcome and core profile, and model diagnostics",
             t4_disp, t4_num, t4_notes, landscape = TRUE, widths = c(1.4, 1.5, 1.6, 1.6, 1.2, 1.0, 1.0),
             group_rows = grp_rows(t4_disp$Outcome),
             extra = list(`Model diagnostics` = list(title = "Model diagnostics", display = t4b_disp, group_rows = NULL,
                                                     widths = c(1.15, 1.3, 0.95, 0.6, 1.3, 0.65, 0.55, 0.65, 0.95, 0.95))))
readr::write_excel_csv(t4b_num, file.path(tab_dir, "TableS4b_model_diagnostics.csv"))

## ============================================================
## Table S5 - EXPLORATORY: all-"yes" recording pattern and restricted refit
## ============================================================
t5a_num <- patD |>
  dplyr::mutate(outcome = factor(outcome, levels = out_order), core_profile = factor(core_profile, levels = core_profile_levels)) |>
  dplyr::arrange(outcome, core_profile) |> dplyr::mutate(outcome = as.character(outcome), core_profile = as.character(core_profile))
t5a_disp <- t5a_num |> dplyr::transmute(
  Outcome = out_short[outcome], `Core profile` = prof_long[core_profile],
  `Complete cases, N` = f_int(n_profile),
  `All four non-core 'yes', n (%)` = paste0(f_int(n_all_four_yes), " (", f_n(pct_profile_all_four_yes, 1), ")"),
  `Median age (IQR), pattern` = ifelse(is.na(median_age_all_four_yes), "—",
                                       paste0(f_n(median_age_all_four_yes, 0), " (", f_n(q1_age_all_four_yes, 0), "–", f_n(q3_age_all_four_yes, 0), ")")),
  `Median age, rest of profile` = f_n(median_age_rest, 0),
  `Crude risk, pattern, % (events)` = ifelse(is.na(crude_risk_all_four_yes_pct), "—",
                                             paste0(f_n(crude_risk_all_four_yes_pct, 2), " (", events_all_four_yes, ")")),
  `Crude risk, rest of profile, %` = f_n(crude_risk_rest_pct, 2))
t5b_num <- excl_w |>
  dplyr::mutate(outcome_code = factor(outcome_code, levels = out_order), core_profile = factor(core_profile, levels = core_profile_levels)) |>
  dplyr::arrange(outcome_code, core_profile) |> dplyr::mutate(outcome_code = as.character(outcome_code), core_profile = as.character(core_profile))
t5b_disp <- t5b_num |> dplyr::transmute(
  Outcome = out_short[outcome_code], `Core profile` = prof_long[core_profile],
  `Patients / events (restricted)` = paste0(f_int(n_cases), " / ", f_int(n_events), ifelse(n_events < 10, "†", "")),
  `Model A, restricted target: RR (95% CI)` = rr_cell(core_profile, rr_A_full_on_restricted, rr_lower_A_full_on_restricted, rr_upper_A_full_on_restricted),
  `Primary spec. refitted: RR (95% CI)` = rr_cell(core_profile, rr_A_restricted, rr_lower_A_restricted, rr_upper_A_restricted),
  `Model B refitted: RR (95% CI)` = rr_cell(core_profile, rr_B_restricted, rr_lower_B_restricted, rr_upper_B_restricted),
  `Change A → B, restricted (%)` = ifelse(core_profile == "None", "—", f_pct_change(pct_change_adjustment_restricted)),
  `Change A → B, all complete cases (%)` = ifelse(core_profile == "None", "—", f_pct_change(pct_change_adjustment_full_cc)))
t5_notes <- c(
  "EXPLORATORY, post hoc analysis prompted by the recording audit; it is not part of the pre-specified Model A / Model B comparison and does not replace the primary analysis.",
  "Panel 1: complete cases with all four non-core conditions recorded 'yes' (in DM + HTN + CKD, all seven SINAN comorbidity fields 'yes') compared with the remaining patients of the same profile. Crude (unadjusted) risks.",
  "Panel 2: complete cases excluding that pattern. 'Model A, restricted target' = Model A fitted to all complete cases and standardised to the restricted sample; 'Primary spec. refitted' and 'Model B refitted' = Models A and B refitted to the restricted sample. All three are standardised to the restricted sample (exact age, sex, year, state, four non-core conditions); 95% CIs from ", f_int(max(excl$n_draws)), " draws. The last column repeats the A → B change from Table S2 for comparison. Percentage changes are descriptive.",
  "† Fewer than 10 outcome events.")
write_tables("TableS5_exploratory_all_yes_pattern",
             "Table S5. Exploratory: all-'yes' comorbidity recording pattern and risk ratios after excluding it",
             t5a_disp, dplyr::bind_rows(dplyr::mutate(t5a_num, panel = "pattern"), dplyr::mutate(t5b_num, panel = "restricted refit")),
             t5_notes, landscape = TRUE, widths = c(1.15, 1.35, 0.9, 1.1, 1.1, 0.85, 1.15, 0.95),
             group_rows = grp_rows(t5a_disp$Outcome),
             extra = list(`Restricted refit` = list(title = "Risk ratios after excluding records with all four non-core conditions recorded 'yes'",
                                                    display = t5b_disp, group_rows = grp_rows(t5b_disp$Outcome),
                                                    widths = c(1.0, 1.3, 1.0, 1.25, 1.2, 1.2, 0.9, 0.95))))
log68("Tables S1-S5 saved")

## ============================================================
## Cross-checks: figure data = table data (unrounded)
## ============================================================
f2 <- readr::read_csv(file.path(fig_dir, "FigureS2_plotted_values.csv"), show_col_types = FALSE)
f3 <- readr::read_csv(file.path(fig_dir, "FigureS3_plotted_values.csv"), show_col_types = FALSE)
f4 <- readr::read_csv(file.path(fig_dir, "FigureS4_plotted_values.csv"), show_col_types = FALSE)
f5 <- readr::read_csv(file.path(fig_dir, "FigureS5_plotted_values.csv"), show_col_types = FALSE)
t2c <- readr::read_csv(file.path(tab_dir, "TableS2_standardised_risks_RRs_sensitivity.csv"), show_col_types = FALSE)
t3c <- readr::read_csv(file.path(tab_dir, "TableS3_within_count_contrasts_sensitivity.csv"), show_col_types = FALSE)
t5c <- readr::read_csv(file.path(tab_dir, "TableS5_exploratory_all_yes_pattern.csv"), show_col_types = FALSE)
oc <- c(Hospitalisation = "hosp", `Chikungunya-attributed death` = "death")
j2 <- f2 |> dplyr::mutate(outcome_code = oc[outcome]) |>
  dplyr::inner_join(t2c, by = c("outcome_code", "core_profile"))
d2 <- with(j2, ifelse(model == "A", abs(rr - rr_A) + abs(rr_lower - rr_A_lower) + abs(rr_upper - rr_A_upper),
                      abs(rr - rr_B) + abs(rr_lower - rr_B_lower) + abs(rr_upper - rr_B_upper)))
j3 <- f3 |> dplyr::mutate(outcome_code = oc[outcome]) |> dplyr::inner_join(t2c, by = c("outcome_code", "core_profile"))
j4 <- f4 |> dplyr::mutate(outcome_code = oc[outcome]) |> dplyr::inner_join(t3c, by = c("outcome_code", "profile_a", "profile_b"))
d4 <- with(j4, ifelse(model == "A", abs(rd_pp - rd_pp_A) + abs(rd_lower_pp - rd_lower_pp_A) + abs(rd_upper_pp - rd_upper_pp_A),
                      abs(rd_pp - rd_pp_B) + abs(rd_lower_pp - rd_lower_pp_B) + abs(rd_upper_pp - rd_upper_pp_B)))
t5r <- dplyr::filter(t5c, panel == "restricted refit")
j5 <- f5 |> dplyr::mutate(outcome_code = oc[outcome]) |> dplyr::inner_join(t5r, by = c("outcome_code", "core_profile"))
d5 <- with(j5, abs(rr - ifelse(analysis == "A_full_on_restricted", rr_A_full_on_restricted,
                                 ifelse(analysis == "A_restricted", rr_A_restricted, rr_B_restricted))))
cross <- tibble::tribble(
  ~check, ~n_compared, ~max_abs_difference,
  "Figure S2 RR and CI = Table S2 (Models A and B)", nrow(j2), max(d2),
  "Figure S3 % change = Table S2 % change", nrow(j3), max(abs(j3$pct_change - j3$rr_pct_change_B_vs_A)),
  "Figure S4 RD and CI = Table S3 (Models A and B)", nrow(j4), max(d4),
  "Figure S5 RR = Table S5 restricted refit", nrow(j5), max(d5)) |>
  dplyr::mutate(expected_n = c(32, 14, 24, 42), pass = max_abs_difference < 1e-10 & n_compared == expected_n)
readr::write_csv(cross, file.path(nc_dir, "validation", "figure_table_consistency.csv"))
print(cross)
stopifnot(all(cross$pass))
sink(file.path(nc_dir, "validation", "sessionInfo_68.txt")); print(utils::sessionInfo()); sink()
log68("done")
