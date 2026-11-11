# ---------------------------------------------------------------------------
# 73_all_seven_yes_figures_tables.R
#
# Data-quality sensitivity analysis (post hoc), step 3: provisional
# supplementary figures DQ1-DQ6 and tables DQ1-DQ5, drawn ONLY from the CSV
# outputs of scripts 71-72. Nothing is refitted; no number is typed by hand.
#
#   DQ Figure 1  cohort restriction (share of each profile excluded)
#   DQ Figure 2  overall RRs: A primary / B primary model on restricted target /
#                C restricted model
#   DQ Figure 3  overall standardised absolute risks (A / B / C)
#   DQ Figure 4  within-count risk differences (A vs C)
#   DQ Figure 5  age-specific absolute risks by profile (A vs C) with support
#   DQ Figure 6  diagnostic: standardised single-year age curves of the
#                primary vs restricted fit, CKD-containing profiles, with
#                crude risks by 10-year band
#   DQ Tables 1-5 (csv with BOM, xlsx, docx)
# Visual system: 02_Script/figure_revision_theme.R.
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
source("02_Script/all_seven_yes_functions.R")
fig_dir <- file.path(dq_dir, "figures"); tab_dir <- file.path(dq_dir, "tables")
for (d in c(fig_dir, tab_dir)) dir.create(d, recursive = TRUE, showWarnings = FALSE)
log73 <- function(...) nc_log("73", ...)
rd <- function(...) readr::read_csv(file.path(dq_dir, ...), show_col_types = FALSE)
ret <- rd("audit", "retention_summary.csv"); byp <- rd("audit", "retention_by_profile.csv")
chars <- rd("audit", "excluded_vs_retained_characteristics.csv"); crude10 <- rd("audit", "crude_risk_by_10y_age_band_and_profile.csv")
ov <- rd("estimates", "overall_risks_RRs_ABC.csv"); ovw <- rd("estimates", "comparison_overall_ABC.csv")
agew <- rd("estimates", "comparison_age_specific_ABC.csv"); conw <- rd("estimates", "comparison_within_count_ABC.csv")
curves <- rd("estimates", "age_curves_primary_vs_restricted_fit.csv")
diag <- rd("validation", "model_diagnostics_primary_vs_restricted.csv"); recon <- rd("validation", "cohort_reconciliation_72.csv")
param <- rd("validation", "parameterisation_checks.csv"); achk <- rd("validation", "A_equals_canonical_primary.csv")
idchk <- rd("validation", "standardisation_identities_B_C.csv"); smooth <- rd("validation", "smooth_comparison_primary_vs_restricted.csv")

oc <- c("hosp", "death"); olab <- c(hosp = "Hospitalisation", death = "Chikungunya-attributed death")
cols3 <- c(A = "#4D4D4D", B = "#9A9A9A", C = "#D55E00"); shp3 <- c(A = 21, B = 22, C = 23)
lab3 <- c(A = "A: primary model, primary cohort (manuscript)", B = "B: primary model, restricted target",
          C = "C: restricted model, restricted target")
kdp <- c(hosp = 2, death = 3)
prof_long <- c(None = "None (no DM, HTN or CKD)", DM = "DM only", HTN = "HTN only", CKD = "CKD only", `DM+HTN` = "DM + HTN",
               `DM+CKD` = "DM + CKD", `HTN+CKD` = "HTN + CKD", `DM+HTN+CKD` = "DM + HTN + CKD")
sens_thr <- 10   # descriptive highlight threshold for |% change|, not a significance criterion
log_br <- function(lim, cand) cand[cand >= lim[1] & cand <= lim[2]]

## ============================================================
## DQ Figure 1 - cohort restriction
## ============================================================
f1 <- byp |> dplyr::mutate(profile_label = factor(profile_display[core_profile], levels = rev(profile_display)),
                           panel = factor(olab[outcome], levels = olab),
                           pct_retained = 100 - pct_excluded,
                           label = ifelse(n_excluded == 0, "none excluded",
                                          paste0(dq_int(n_excluded), " of ", dq_int(n_original), " excluded (", dq_n(pct_excluded, 1),
                                                 "%); events ", events_excluded, " of ", events_original)))
f1_long <- f1 |> dplyr::select(outcome, panel, core_profile, profile_label, pct_excluded, pct_retained) |>
  tidyr::pivot_longer(c(pct_retained, pct_excluded), names_to = "part", values_to = "pct") |>
  dplyr::mutate(part = factor(part, levels = c("pct_excluded", "pct_retained"), labels = c("Excluded (all seven 'yes')", "Retained")))
sub1 <- ret |> dplyr::filter(cohort != "Core-3 eligible") |>
  dplyr::transmute(panel = factor(ifelse(cohort == "Hospitalisation", olab[["hosp"]], olab[["death"]]), levels = olab),
                   txt = paste0("Patients ", dq_int(n_original), " → ", dq_int(n_restricted), " (−", dq_int(n_excluded), "); ",
                                ifelse(cohort == "Hospitalisation", "hospitalisations ", "deaths "), dq_int(events_original), " → ",
                                dq_int(events_restricted), ifelse(events_excluded == 0, " (none excluded)", paste0(" (−", events_excluded, ")"))))
p_f1 <- ggplot2::ggplot(f1_long, ggplot2::aes(y = profile_label)) +
  ggplot2::geom_col(ggplot2::aes(x = pct, fill = part), width = 0.62) +
  ggplot2::geom_text(data = f1, ggplot2::aes(x = 102, label = label), hjust = 0, size = 2.2, colour = ink_soft, family = "Arial") +
  ggplot2::geom_text(data = sub1, ggplot2::aes(x = 0, y = 8.85, label = txt), hjust = 0, size = 2.3, colour = ink, family = "Arial",
                     inherit.aes = FALSE) +
  ggplot2::facet_wrap(~ panel, ncol = 1) +
  ggplot2::scale_fill_manual(values = c(`Excluded (all seven 'yes')` = "#D55E00", Retained = "#C9D3DE"), name = NULL) +
  ggplot2::scale_x_continuous(breaks = seq(0, 100, 25), labels = function(x) paste0(x, "%"), expand = c(0, 0)) +
  ggplot2::scale_y_discrete(expand = ggplot2::expansion(add = c(0.6, 1.1))) +
  ggplot2::coord_cartesian(xlim = c(0, 100), clip = "off") +
  ggplot2::labs(x = "Share of patients in the profile", y = NULL) +
  theme_rev() + ggplot2::theme(legend.position = "bottom", panel.grid.major.x = ggplot2::element_blank(),
                               plot.margin = ggplot2::margin(4, 150, 4, 4),
                               axis.text.y = ggplot2::element_text(colour = ink, size = 7.3), strip.text = ggplot2::element_text(hjust = 0))
save_figure(p_f1, "DQ_Figure1_cohort_restriction", width = 183, height = 120, dir = fig_dir)
readr::write_csv(f1 |> dplyr::select(-profile_label, -panel), file.path(fig_dir, "DQ_Figure1_plotted_values.csv"))

## ============================================================
## DQ Figures 2 and 3 - overall RRs and absolute risks (A, B, C)
## ============================================================
long_abc <- ov |>
  dplyr::transmute(outcome_code, model = model_id, core_profile, n_cases, n_events, risk_pct = 100 * risk,
                   risk_lower_pct = 100 * risk_lower, risk_upper_pct = 100 * risk_upper, rr, rr_lower, rr_upper) |>
  dplyr::mutate(gi = match(core_profile, core_profile_levels), reference = core_profile == "None",
                count = factor(profile_count[core_profile], levels = 0:3),
                count_label = factor(ifelse(count == "0", "", count_labels[as.character(count)]), levels = c("", count_labels[-1])),
                y = -gi + c(A = 0.24, B = 0, C = -0.24)[model])
chg <- ovw |> dplyr::select(outcome_code, core_profile, rr_pct_change_C_vs_A_overall, risk_diff_pp_C_minus_A, n_events_C, n_cases_C)
blank_y <- long_abc |> dplyr::distinct(outcome_code, core_profile, gi, count_label) |> tidyr::crossing(dy = c(-0.5, 0.5)) |>
  dplyr::mutate(y = -gi + dy)
forest_abc <- function(o, metric, title, xlab, cand) {
  d <- dplyr::filter(long_abc, outcome_code == o)
  if (metric == "rr") { d <- dplyr::filter(d, !reference); d$est <- d$rr; d$lo <- d$rr_lower; d$hi <- d$rr_upper }
  else { d$est <- d$risk_pct; d$lo <- d$risk_lower_pct; d$hi <- d$risk_upper_pct }
  lim <- c(min(if (metric == "rr") 0.95 else Inf, min(d$lo) * 0.9), max(d$hi) * 1.1)
  stopifnot(min(d$lo) >= lim[1], max(d$hi) <= lim[2])
  br <- log_br(lim, cand)
  p <- ggplot2::ggplot(d, ggplot2::aes(y = y)) +
    ggplot2::geom_blank(data = dplyr::filter(blank_y, outcome_code == o), ggplot2::aes(x = br[1], y = y)) +
    { if (metric == "rr") ggplot2::geom_vline(xintercept = 1, linewidth = 0.3, colour = ink_muted) } +
    ggplot2::geom_segment(ggplot2::aes(x = lo, xend = hi, yend = y, colour = model), linewidth = 0.45) +
    ggplot2::geom_point(ggplot2::aes(x = est, colour = model, shape = model,
                                     fill = ifelse(model == "B", "white", cols3[model])), size = 1.7, stroke = 0.55) +
    { if (metric == "rr") ggplot2::geom_point(data = dplyr::filter(long_abc, outcome_code == o, reference, model == "A"),
                                              ggplot2::aes(x = 1, y = -gi), shape = 21, size = 1.7, colour = count_colours[["0"]],
                                              fill = count_colours[["0"]]) } +
    ggplot2::facet_grid(count_label ~ ., scales = "free_y", space = "free_y", switch = "y") +
    ggplot2::scale_x_log10(limits = lim, breaks = br, labels = function(x) format(x, drop0trailing = TRUE, trim = TRUE),
                           expand = ggplot2::expansion(mult = c(0.03, 0.03))) +
    ggplot2::scale_y_continuous(breaks = -seq_along(core_profile_levels), labels = profile_display[core_profile_levels], expand = c(0, 0)) +
    ggplot2::scale_colour_manual(values = cols3, labels = lab3, name = NULL) +
    ggplot2::scale_shape_manual(values = shp3, labels = lab3, name = NULL) + ggplot2::scale_fill_identity() +
    ggplot2::guides(colour = ggplot2::guide_legend(nrow = 3, override.aes = list(fill = c(cols3[["A"]], "white", cols3[["C"]])))) +
    ggplot2::labs(title = title, x = xlab, y = NULL) + theme_rev() +
    ggplot2::theme(strip.placement = "outside",
                   strip.text.y.left = ggplot2::element_text(angle = 0, hjust = 1, face = "plain", colour = ink_muted, size = 6.8),
                   axis.text.y = ggplot2::element_text(colour = ink, size = 7.3), axis.ticks.y = ggplot2::element_blank(),
                   axis.line.y = ggplot2::element_blank(), panel.spacing.y = ggplot2::unit(1.6, "mm"),
                   plot.margin = ggplot2::margin(4, 2, 4, 4))
  list(plot = p, lim = lim)
}
table_abc <- function(o, metric, ev_word) {
  d <- dplyr::filter(long_abc, outcome_code == o, model %in% c("A", "C")) |>
    dplyr::left_join(dplyr::filter(chg, outcome_code == o), by = c("outcome_code", "core_profile"))
  k <- if (metric == "rr") 2 else kdp[[o]]
  d <- d |> dplyr::mutate(text = if (metric == "rr") ifelse(reference, ifelse(model == "A", "1 (reference)", ""), dq_ci(rr, rr_lower, rr_upper, 2))
                                 else dq_ci(risk_pct, risk_lower_pct, risk_upper_pct, k),
                          y = -gi + ifelse(model == "A", 0.16, -0.16), col = 1, tcol = ifelse(reference & metric == "rr", "ink", model))
  side <- d |> dplyr::filter(model == "A") |>
    dplyr::transmute(y = -gi, gi, count_label, col = 2, tcol = ifelse(abs(if (metric == "rr") rr_pct_change_C_vs_A_overall else 100 * risk_diff_pp_C_minus_A / risk_pct) >= sens_thr & !reference, "flag", "muted"),
                     text = if (metric == "rr") ifelse(reference, "", paste0(dq_signed(rr_pct_change_C_vs_A_overall, 1), "%"))
                            else paste0(dq_signed(risk_diff_pp_C_minus_A, k), " pp"))
  ev <- d |> dplyr::filter(model == "C") |>
    dplyr::transmute(y = -gi, gi, count_label, col = 2.62, tcol = "muted",
                     text = paste0(dq_int(n_events_C), " / ", dq_int(n_cases_C), ifelse(n_events_C < 10, "†", "")))
  long <- dplyr::bind_rows(dplyr::select(d, y, gi, count_label, col, tcol, text), side, ev)
  ggplot2::ggplot(long, ggplot2::aes(x = col, y = y, label = text)) +
    ggplot2::geom_blank(data = dplyr::filter(blank_y, outcome_code == o), ggplot2::aes(x = 1, y = y), inherit.aes = FALSE) +
    ggplot2::geom_text(ggplot2::aes(colour = tcol, fontface = ifelse(tcol == "flag", "bold", "plain")), hjust = 0, size = 2.15, family = "Arial") +
    ggplot2::facet_grid(count_label ~ ., scales = "free_y", space = "free_y") +
    ggplot2::scale_colour_manual(values = c(cols3, ink = ink, muted = ink_muted, flag = "#A63D00"), guide = "none") +
    ggplot2::scale_x_continuous(limits = c(1, 3.55), breaks = c(1, 2, 2.62),
                                labels = c(if (metric == "rr") "RR (95% CI): A / C" else "Risk, % (95% CI): A / C",
                                           if (metric == "rr") "C vs A" else "C − A", paste0(ev_word, " / cases (C)")),
                                position = "top", expand = c(0, 0)) +
    ggplot2::scale_y_continuous(expand = c(0, 0)) + ggplot2::labs(title = " ", x = NULL, y = NULL) + theme_rev() +
    ggplot2::theme(axis.line = ggplot2::element_blank(), axis.ticks = ggplot2::element_blank(), axis.text.y = ggplot2::element_blank(),
                   axis.text.x.top = ggplot2::element_text(hjust = 0, colour = ink_soft, size = 6.4, face = "bold"),
                   panel.grid.major.x = ggplot2::element_blank(), strip.text.y = ggplot2::element_blank(),
                   panel.spacing.y = ggplot2::unit(1.6, "mm"), plot.margin = ggplot2::margin(4, 4, 4, 2))
}
cand_rr <- c(1, 1.5, 2, 3, 5, 7, 10, 20, 30, 50); cand_risk <- c(0.03, 0.05, 0.1, 0.2, 0.5, 1, 2, 3, 5, 10, 20, 30)
mk_fig <- function(metric, xlab, cand, stem, caption) {
  h <- forest_abc("hosp", metric, "A  Hospitalisation", xlab, cand); dth <- forest_abc("death", metric, "B  Chikungunya-attributed death", xlab, cand)
  fig <- (h$plot | table_abc("hosp", metric, "Hosp.")) / (dth$plot | table_abc("death", metric, "Deaths")) +
    patchwork::plot_layout(widths = c(1.45, 1), guides = "collect") +
    patchwork::plot_annotation(caption = caption, theme = ggplot2::theme(plot.caption = ggplot2::element_text(family = "Arial", size = 6.3,
                                                                                                              colour = ink_soft, hjust = 0))) &
    ggplot2::theme(legend.position = "bottom", legend.text = ggplot2::element_text(size = 6.8, family = "Arial"))
  save_figure(fig, stem, width = 183, height = 185, dir = fig_dir)
  c(h$lim, dth$lim)
}
cap_base <- paste0("Post hoc data-quality sensitivity analysis excluding records with all seven underlying-condition fields recorded 'yes'.\n",
                   "B differs from A only in the standardisation target; C differs from B only in the fitted model. ")
cap_end <- "\n† < 10 events. 95% CIs from 4,000 coefficient draws per model."
cap2 <- paste0(cap_base, "Bold red: |change| ≥ ", sens_thr, "% (descriptive highlight, not a\nsignificance criterion); ",
               "no interval is computed for between-model changes.", cap_end)
cap3 <- paste0(cap_base, "No interval is computed for between-model\nchanges. Horizontal axes are logarithmic and differ between panels.", cap_end)
lim2 <- mk_fig("rr", "Standardised risk ratio vs None (log scale)", cand_rr, "DQ_Figure2_overall_RR", cap2)
lim3 <- mk_fig("risk", "Standardised absolute risk, % (log scale)", cand_risk, "DQ_Figure3_absolute_risk", cap3)
f23 <- long_abc |> dplyr::left_join(chg, by = c("outcome_code", "core_profile")) |>
  dplyr::select(outcome_code, model, core_profile, n_cases, n_events, risk_pct, risk_lower_pct, risk_upper_pct, rr, rr_lower, rr_upper,
                rr_pct_change_C_vs_A_overall, risk_diff_pp_C_minus_A)
readr::write_csv(f23, file.path(fig_dir, "DQ_Figure2_3_plotted_values.csv"))
log73("DQ Figures 1-3 saved")

## ============================================================
## DQ Figure 4 - within-count RDs (A vs C)
## ============================================================
rows <- tibble::tribble(~profile_a, ~profile_b, ~group, ~y,
  NA, NA, "One condition", 8, "DM", "HTN", "One condition", 7, "CKD", "HTN", "One condition", 6, "CKD", "DM", "One condition", 5,
  NA, NA, "Two conditions", 3.4, "DM+CKD", "DM+HTN", "Two conditions", 2.4, "HTN+CKD", "DM+HTN", "Two conditions", 1.4,
  "HTN+CKD", "DM+CKD", "Two conditions", 0.4)
f4 <- conw |> dplyr::select(outcome_code, group, profile_a, profile_b, contrast, n_events_a_C, n_events_b_C, sparse_C,
                            rd_pp_A, rd_lower_pp_A, rd_upper_pp_A, rd_pp_C, rd_lower_pp_C, rd_upper_pp_C) |>
  tidyr::pivot_longer(c(rd_pp_A, rd_lower_pp_A, rd_upper_pp_A, rd_pp_C, rd_lower_pp_C, rd_upper_pp_C),
                      names_to = c("what", "model"), names_pattern = "^(rd_pp|rd_lower_pp|rd_upper_pp)_([AC])$") |>
  tidyr::pivot_wider(names_from = what, values_from = value) |>
  dplyr::inner_join(dplyr::filter(rows, !is.na(profile_a)), by = c("profile_a", "profile_b", "group")) |>
  dplyr::mutate(y = y + ifelse(model == "A", 0.17, -0.17), k = kdp[outcome_code], fill_col = ifelse(sparse_C, "white", cols3[model]),
                text = paste0(model, ": ", mapply(dq_ci_to, rd_pp, rd_lower_pp, rd_upper_pp, k)))
stopifnot(nrow(f4) == 24)
y_lim <- c(-0.25, 8.6)
void <- function() ggplot2::theme_void(base_family = "Arial") +
  ggplot2::theme(plot.title = ggplot2::element_text(face = "bold", size = 8.4, colour = ink, hjust = 0, margin = ggplot2::margin(b = 4)),
                 plot.title.position = "plot", plot.background = ggplot2::element_rect(fill = "white", colour = NA))
p4_lab <- ggplot2::ggplot() +
  ggplot2::geom_text(data = dplyr::filter(rows, is.na(profile_a)), ggplot2::aes(x = 0, y = y, label = group), hjust = 0, size = 2.6,
                     fontface = "bold", colour = ink_soft, family = "Arial") +
  ggplot2::geom_text(data = dplyr::filter(rows, !is.na(profile_a)) |>
                       dplyr::mutate(label = paste0(gsub("+", " + ", profile_a, fixed = TRUE), "\nvs ", gsub("+", " + ", profile_b, fixed = TRUE))),
                     ggplot2::aes(x = 0.06, y = y, label = label), hjust = 0, size = 2.5, colour = ink, family = "Arial", lineheight = 0.9) +
  ggplot2::scale_x_continuous(limits = c(0, 1), expand = c(0, 0)) + ggplot2::scale_y_continuous(limits = y_lim, expand = c(0, 0)) +
  ggplot2::coord_cartesian(clip = "off") + ggplot2::labs(title = "Comparison") + void() + ggplot2::theme(plot.margin = ggplot2::margin(6, 0, 6, 6))
p4_panel <- function(o, title, step) {
  d <- dplyr::filter(f4, outcome_code == o)
  lim <- c(min(0, floor(min(d$rd_lower_pp) / step) * step), max(0, ceiling(max(d$rd_upper_pp) / step) * step))
  brk <- seq(lim[1], lim[2], by = step); tx <- lim[2] + 0.05 * diff(lim)
  ggplot2::ggplot(d, ggplot2::aes(y = y)) +
    ggplot2::geom_vline(xintercept = brk, linewidth = 0.2, colour = "#EBEBEB") + ggplot2::geom_vline(xintercept = 0, linewidth = 0.4, colour = "#7A7A7A") +
    ggplot2::geom_segment(ggplot2::aes(x = rd_lower_pp, xend = rd_upper_pp, yend = y, colour = model), linewidth = 0.5) +
    ggplot2::geom_point(ggplot2::aes(x = rd_pp, colour = model, shape = model, fill = fill_col), size = 1.7, stroke = 0.55) +
    ggplot2::geom_text(ggplot2::aes(x = tx, label = text, colour = model), hjust = 0, size = 2.1, family = "Arial", show.legend = FALSE) +
    ggplot2::annotate("text", x = tx, y = 8, label = "RD, pp (95% CI)", hjust = 0, size = 2.4, fontface = "bold", colour = ink_soft, family = "Arial") +
    ggplot2::scale_colour_manual(values = cols3[c("A", "C")], labels = lab3[c("A", "C")], name = NULL) +
    ggplot2::scale_shape_manual(values = shp3[c("A", "C")], labels = lab3[c("A", "C")], name = NULL) + ggplot2::scale_fill_identity() +
    ggplot2::guides(colour = ggplot2::guide_legend(override.aes = list(fill = unname(cols3[c("A", "C")])))) +
    ggplot2::scale_x_continuous(breaks = brk, labels = function(x) dq_minus(format(x, trim = TRUE, drop0trailing = TRUE))) +
    ggplot2::scale_y_continuous(expand = c(0, 0)) + ggplot2::coord_cartesian(xlim = lim, ylim = y_lim, expand = FALSE, clip = "off") +
    ggplot2::labs(title = title, x = "Standardised risk difference\n(percentage points)", y = NULL) + void() +
    ggplot2::theme(axis.line.x = ggplot2::element_line(linewidth = 0.3, colour = "#333333"),
                   axis.ticks.x = ggplot2::element_line(linewidth = 0.3, colour = "#333333"), axis.ticks.length.x = ggplot2::unit(1.2, "mm"),
                   axis.text.x = ggplot2::element_text(size = 6.8, colour = "#333333", margin = ggplot2::margin(t = 2)),
                   axis.title.x = ggplot2::element_text(size = 7.2, colour = ink, margin = ggplot2::margin(t = 4), lineheight = 1.05),
                   plot.margin = ggplot2::margin(6, 80, 6, 4))
}
dmax <- max(abs(c(f4$rd_lower_pp[f4$outcome_code == "death"], f4$rd_upper_pp[f4$outcome_code == "death"])))
fig4 <- (p4_lab | p4_panel("hosp", "A  Hospitalisation", if (max(abs(c(f4$rd_lower_pp, f4$rd_upper_pp)[f4$outcome_code == "hosp"])) > 12) 5 else 2) |
           p4_panel("death", "B  Chikungunya-attributed death", if (dmax > 3) 1 else 0.5)) +
  patchwork::plot_layout(widths = c(0.5, 1, 1), guides = "collect") &
  ggplot2::theme(legend.position = "bottom", legend.text = ggplot2::element_text(size = 7, family = "Arial"))
save_figure(fig4, "DQ_Figure4_within_count_RD", width = 183, height = 100, dir = fig_dir)
readr::write_csv(f4 |> dplyr::select(-fill_col, -k), file.path(fig_dir, "DQ_Figure4_plotted_values.csv"))

## ============================================================
## DQ Figure 5 - age-specific absolute risks (A vs C), support shown
## ============================================================
f5 <- agew |> dplyr::select(outcome_code, age_group, core_profile, n_cases_A, n_events_A, support_category_A, n_cases_C, n_events_C,
                            support_category_C, std_risk_pct_A, std_risk_lower_pct_A, std_risk_upper_pct_A,
                            std_risk_pct_C, std_risk_lower_pct_C, std_risk_upper_pct_C) |>
  tidyr::pivot_longer(-c(outcome_code, age_group, core_profile), names_to = c(".value", "model"), names_pattern = "^(.*)_([AC])$") |>
  dplyr::mutate(support = dplyr::case_when(grepl("^Adequate", support_category) ~ "Adequate (≥10 events and non-events)",
                                           grepl("^Sparse", support_category) ~ "Sparse (1–9 events)", TRUE ~ "No observed events"),
                age_i = match(age_group, age_levels) + ifelse(model == "A", -0.16, 0.16),
                profile_label = factor(profile_display[core_profile], levels = profile_display))
f5_panel <- function(o, title) {
  d <- dplyr::filter(f5, outcome_code == o)
  ad <- dplyr::filter(d, grepl("^Adequate", support))
  lim <- c(min(c(ad$std_risk_lower_pct, d$std_risk_pct)) / 1.3, max(c(ad$std_risk_upper_pct, d$std_risk_pct)) * 1.3)
  d <- d |> dplyr::mutate(lo = pmax(std_risk_lower_pct, lim[1]), hi = pmin(std_risk_upper_pct, lim[2]),
                          clipped = std_risk_lower_pct < lim[1] | std_risk_upper_pct > lim[2],
                          shape_key = paste(model, support))
  br <- log_br(lim, c(0.003, 0.01, 0.03, 0.1, 0.3, 1, 3, 10, 30, 100))
  shapes <- c(21, 21, 4, 23, 23, 4); names(shapes) <- c(paste("A", c("Adequate (≥10 events and non-events)", "Sparse (1–9 events)", "No observed events")),
                                                        paste("C", c("Adequate (≥10 events and non-events)", "Sparse (1–9 events)", "No observed events")))
  list(plot = ggplot2::ggplot(d, ggplot2::aes(x = age_i, colour = model)) +
    ggplot2::geom_segment(ggplot2::aes(xend = age_i, y = lo, yend = hi, linetype = clipped), linewidth = 0.4) +
    ggplot2::geom_point(ggplot2::aes(y = std_risk_pct, shape = shape_key,
                                     fill = ifelse(grepl("^Adequate", support), cols3[model], "white")), size = 1.5, stroke = 0.5) +
    ggplot2::facet_wrap(~ profile_label, nrow = 2) +
    ggplot2::scale_x_continuous(breaks = seq_along(age_levels), labels = unname(age_labels[age_levels]), limits = c(0.5, 5.5)) +
    ggplot2::scale_y_log10(limits = lim, breaks = br, labels = function(x) paste0(format(x, drop0trailing = TRUE, scientific = FALSE, trim = TRUE), "%")) +
    ggplot2::scale_colour_manual(values = cols3[c("A", "C")], labels = lab3[c("A", "C")], name = NULL) +
    ggplot2::scale_shape_manual(values = shapes, guide = "none") +
    ggplot2::scale_linetype_manual(values = c(`FALSE` = "solid", `TRUE` = "22"), guide = "none") + ggplot2::scale_fill_identity() +
    ggplot2::labs(title = title, x = "Age group (years)", y = "Standardised risk (%, log scale)") +
    theme_rev(base_size = 7.5) +
    ggplot2::theme(panel.grid.major.y = ggplot2::element_line(linewidth = 0.2, colour = grid_col), panel.grid.major.x = ggplot2::element_blank(),
                   axis.text.x = ggplot2::element_text(size = 6.3), strip.text = ggplot2::element_text(size = 7.3)),
    data = d, lim = lim)
}
p5h <- f5_panel("hosp", "A  Hospitalisation"); p5d <- f5_panel("death", "B  Chikungunya-attributed death")
fig5 <- (p5h$plot / p5d$plot) + patchwork::plot_layout(guides = "collect") +
  patchwork::plot_annotation(caption = paste0(
    "Grey circles: A, primary model and cohort (manuscript Figure 2 estimates, all cells shown). Vermillion diamonds: C, model refitted after excluding records with all seven\n",
    "underlying-condition fields 'yes', standardised to the restricted cohort. Filled: ≥10 events and ≥10 non-events in the cell; open: 1–9 events; ×: no observed events\n",
    "(model-based extrapolation, not an observed risk). Dashed intervals are truncated at the panel limits. Standardisation is within age group over exact age, sex, year and state."),
    theme = ggplot2::theme(plot.caption = ggplot2::element_text(family = "Arial", size = 6.2, colour = ink_soft, hjust = 0))) &
  ggplot2::theme(legend.position = "bottom", legend.text = ggplot2::element_text(size = 6.8, family = "Arial"))
save_figure(fig5, "DQ_Figure5_age_specific_risks", width = 183, height = 225, dir = fig_dir)
readr::write_csv(dplyr::bind_rows(p5h$data, p5d$data) |> dplyr::select(-shape_key, -profile_label),
                 file.path(fig_dir, "DQ_Figure5_plotted_values.csv"))

## ============================================================
## DQ Figure 6 - diagnostic age curves (CKD-containing profiles)
## ============================================================
f6 <- curves |> dplyr::filter(core_profile %in% ckd_profiles) |>
  dplyr::mutate(risk_pct = 100 * risk, lo = 100 * risk_lower, hi = 100 * risk_upper,
                outcome_lab = factor(olab[outcome_code], levels = olab),
                profile_label = factor(profile_display[core_profile], levels = profile_display[ckd_profiles]),
                fit_lab = factor(ifelse(fit == "primary", "Primary fit", "Restricted fit"), levels = c("Primary fit", "Restricted fit")),
                supported = band_support == "adequate")
mid <- c(`0-9` = 5, `10-19` = 15, `20-29` = 25, `30-39` = 35, `40-49` = 45, `50-59` = 55, `60-69` = 65, `70-79` = 75, `80-89` = 85, `90-100` = 95)
c6 <- crude10 |> dplyr::filter(core_profile %in% ckd_profiles, n > 0) |>
  dplyr::mutate(x = mid[age_band], outcome_lab = factor(olab[outcome], levels = olab),
                profile_label = factor(profile_display[core_profile], levels = profile_display[ckd_profiles]),
                cohort_lab = ifelse(cohort == "original", "Crude risk, primary cohort", "Crude risk, restricted cohort"),
                zero = events == 0)
## Shade 10-year bands without adequate outcome support in the restricted cohort.
lo_b <- c(`0-9` = 0, `10-19` = 10, `20-29` = 20, `30-39` = 30, `40-49` = 40, `50-59` = 50, `60-69` = 60, `70-79` = 70, `80-89` = 80, `90-100` = 90)
shade6 <- f6 |> dplyr::filter(fit == "restricted", !supported) |> dplyr::distinct(outcome_lab, profile_label, age_band) |>
  dplyr::mutate(xmin = lo_b[age_band], xmax = pmin(lo_b[age_band] + 10, 100))
fig6 <- ggplot2::ggplot(f6, ggplot2::aes(x = age_years)) +
  ggplot2::geom_rect(data = shade6, ggplot2::aes(xmin = xmin, xmax = xmax, ymin = 0, ymax = Inf), fill = "#EFEFEF", colour = NA,
                     inherit.aes = FALSE) +
  ggplot2::geom_ribbon(ggplot2::aes(ymin = lo, ymax = hi, fill = fit_lab), alpha = 0.16) +
  ggplot2::geom_line(ggplot2::aes(y = risk_pct, colour = fit_lab), linewidth = 0.5) +
  ggplot2::geom_point(data = dplyr::filter(c6, !zero), ggplot2::aes(x = x, y = crude_risk_pct, shape = cohort_lab, size = n),
                      colour = "#1A1A1A", fill = "white", stroke = 0.45, alpha = 0.9, inherit.aes = FALSE) +
  ggplot2::facet_grid(outcome_lab ~ profile_label, scales = "free_y") +
  ggplot2::scale_y_log10(labels = function(x) paste0(format(x, drop0trailing = TRUE, scientific = FALSE, trim = TRUE), "%")) +
  ggplot2::scale_colour_manual(values = c(`Primary fit` = cols3[["A"]], `Restricted fit` = cols3[["C"]]), name = NULL) +
  ggplot2::scale_fill_manual(values = c(`Primary fit` = cols3[["A"]], `Restricted fit` = cols3[["C"]]), name = NULL) +
  ggplot2::scale_shape_manual(values = c(`Crude risk, primary cohort` = 1, `Crude risk, restricted cohort` = 16), name = NULL) +
  ggplot2::scale_size_area(max_size = 2.6, guide = "none") +
  ggplot2::labs(x = "Age (years)", y = "Standardised risk (%, log scale)",
                caption = paste0("Diagnostic. Lines: standardised risk by single year of age (sex, year and state standardised to the restricted cohort), primary vs restricted fit;\n",
                                 "bands: 95% CI (", max(curves$curve_draws), " draws). Grey shading: 10-year band with <10 events or <10 non-events in the restricted cohort ",
                                 "(prediction weakly supported by outcomes).\nPoints: crude risk per 10-year band (area ∝ cases; bands with no events omitted).")) +
  theme_rev(base_size = 7.5) +
  ggplot2::theme(legend.position = "bottom", panel.grid.major.y = ggplot2::element_line(linewidth = 0.2, colour = grid_col),
                 plot.caption = ggplot2::element_text(size = 6.2, colour = ink_soft, hjust = 0))
save_figure(fig6, "DQ_Figure6_diagnostic_age_curves", width = 183, height = 120, dir = fig_dir)
readr::write_csv(f6 |> dplyr::select(-outcome_lab, -profile_label, -fit_lab), file.path(fig_dir, "DQ_Figure6_plotted_values_curves.csv"))
readr::write_csv(c6 |> dplyr::select(-outcome_lab, -profile_label), file.path(fig_dir, "DQ_Figure6_plotted_values_crude.csv"))
log73("DQ Figures 4-6 saved")

## ============================================================
## Tables
## ============================================================
## DQ Table 1
t1n <- byp |> dplyr::mutate(outcome = factor(outcome, levels = oc), core_profile = factor(core_profile, levels = core_profile_levels)) |>
  dplyr::arrange(outcome, core_profile) |> dplyr::mutate(outcome = as.character(outcome), core_profile = as.character(core_profile))
t1n <- dplyr::bind_rows(t1n, ret |> dplyr::filter(cohort != "Core-3 eligible") |>
  dplyr::transmute(outcome = ifelse(cohort == "Hospitalisation", "hosp", "death"), core_profile = "All profiles", n_original, events_original,
                   n_excluded, events_excluded, n_restricted, events_restricted, pct_excluded, crude_risk_original_pct, crude_risk_restricted_pct)) |>
  dplyr::mutate(outcome = factor(outcome, levels = oc)) |> dplyr::arrange(outcome) |> dplyr::mutate(outcome = as.character(outcome))
ne <- function(n, e) paste0(dq_int(n), " / ", dq_int(e))
t1d <- t1n |> dplyr::transmute(Outcome = olab[outcome], `Core profile` = ifelse(core_profile == "All profiles", core_profile, prof_long[core_profile]),
  `Primary cohort, N / events` = ne(n_original, events_original), `Excluded, N / events` = ne(n_excluded, events_excluded),
  `Restricted cohort, N / events` = ne(n_restricted, events_restricted), `Excluded, % of profile` = dq_n(pct_excluded, 2),
  `Crude risk, primary, %` = mapply(dq_n, crude_risk_original_pct, kdp[outcome]),
  `Crude risk, restricted, %` = mapply(dq_n, crude_risk_restricted_pct, kdp[outcome]))
chd <- chars |> dplyr::transmute(Outcome = olab[outcome], Group = grp, `N / events` = ne(n, events), `Crude risk, %` = dq_n(crude_risk_pct, 2),
  `Age, median (IQR)` = paste0(dq_n(median_age, 0), " (", dq_n(q1_age, 0), "–", dq_n(q3_age, 0), ")"),
  `Age < 15, %` = dq_n(pct_age_lt15, 1), `Age ≥ 60, %` = dq_n(pct_age_60_74 + pct_age_75plus, 1), `Female, %` = dq_n(pct_female, 1))
dq_write_tables(tab_dir, "DQ_Table1_cohort_restriction", "DQ Table 1. Cohort restriction: records with all seven underlying-condition fields recorded 'yes'",
  t1d, t1n, c("Exclusion rule: all seven SINAN underlying-condition fields (diabetes, hypertension, chronic kidney disease, hepatopathy, haematological disease, peptic ulcer disease, autoimmune disease) exactly 'yes'. Unknown or blank values never count as 'yes'. No other criterion was applied; records with five or six 'yes' fields, or with all four non-core conditions 'yes' but not all seven, are retained.",
              "All excluded records belong to the DM + HTN + CKD profile. Crude risks are unadjusted.",
              "Post hoc data-quality sensitivity analysis; the primary cohorts and estimates are unchanged."),
  widths = c(1.2, 1.4, 1.35, 1.1, 1.35, 0.9, 0.95, 0.95), group_rows = dq_group_rows(t1d$Outcome),
  extra = list(Characteristics = list(title = "Characteristics of excluded and retained patients", display = chd,
                                      group_rows = dq_group_rows(chd$Outcome), widths = c(1.3, 1.7, 1.1, 0.8, 1.1, 0.7, 0.7, 0.7))))

## DQ Table 2
t2n <- ovw |> dplyr::mutate(outcome_code = factor(outcome_code, levels = oc), core_profile = factor(core_profile, levels = core_profile_levels)) |>
  dplyr::arrange(outcome_code, core_profile) |> dplyr::mutate(outcome_code = as.character(outcome_code), core_profile = as.character(core_profile))
rrc <- function(cp, e, l, u) ifelse(cp == "None", "1.00 (reference)", dq_ci(e, l, u, 2))
rk <- function(e, l, u, o) mapply(function(e, l, u, o) dq_ci(100 * e, 100 * l, 100 * u, kdp[[o]]), e, l, u, o)
t2d <- t2n |> dplyr::transmute(Outcome = olab[outcome_code], `Core profile` = prof_long[core_profile],
  `N / events (A)` = ne(n_cases_A, n_events_A), `N / events (C)` = paste0(ne(n_cases_C, n_events_C), ifelse(n_events_C < 10, "†", "")),
  `Risk, % (95% CI): A` = rk(risk_A, risk_lower_A, risk_upper_A, outcome_code), `Risk, % (95% CI): C` = rk(risk_C, risk_lower_C, risk_upper_C, outcome_code),
  `Risk difference C − A, pp` = mapply(function(x, o) dq_signed(x, kdp[[o]]), risk_diff_pp_C_minus_A, outcome_code),
  `RR (95% CI): A` = rrc(core_profile, rr_A, rr_lower_A, rr_upper_A), `RR (95% CI): C` = rrc(core_profile, rr_C, rr_lower_C, rr_upper_C),
  `RR change C vs A, %` = ifelse(core_profile == "None", "—", dq_signed(rr_pct_change_C_vs_A_overall, 1)),
  `of which target (B vs A), %` = ifelse(core_profile == "None", "—", dq_signed(rr_pct_change_B_vs_A_target, 2)),
  `of which refit (C vs B), %` = ifelse(core_profile == "None", "—", dq_signed(rr_pct_change_C_vs_B_refit, 1)))
dq_write_tables(tab_dir, "DQ_Table2_overall_risks_RRs", "DQ Table 2. Overall standardised risks and risk ratios: primary analysis (A) and all-seven-'yes'-restricted refit (C)",
  t2d, t2n, c("A: primary model fitted to and standardised over the primary cohort (manuscript Table 2). B: primary model standardised over the restricted cohort. C: model with the identical formula refitted to the restricted cohort and standardised over it. B and C share the same target (exact age × sex × year × state).",
              "Changes between models are descriptive comparisons of point estimates; no confidence interval is computed for them. RR change C vs A = 100 × (RR_C / RR_A − 1); target and refit components are the B vs A and C vs B changes.",
              "Risks in percent (hospitalisation 2 decimals, death 3 decimals); RR reference: None. 95% CIs from 4,000 coefficient draws per model. † Fewer than 10 events."),
  widths = c(0.95, 1.15, 1.0, 1.0, 1.05, 1.05, 0.75, 1.0, 1.0, 0.65, 0.65, 0.65), group_rows = dq_group_rows(t2d$Outcome))

## DQ Table 3
t3n <- conw |> dplyr::mutate(outcome_code = factor(outcome_code, levels = oc)) |>
  dplyr::left_join(dplyr::filter(rows, !is.na(profile_a)) |> dplyr::select(profile_a, profile_b, y), by = c("profile_a", "profile_b")) |>
  dplyr::arrange(outcome_code, dplyr::desc(y)) |> dplyr::mutate(outcome_code = as.character(outcome_code)) |> dplyr::select(-y)
t3d <- t3n |> dplyr::transmute(Outcome = olab[outcome_code], Group = group,
  Contrast = paste0(gsub("+", " + ", profile_a, fixed = TRUE), " vs ", gsub("+", " + ", profile_b, fixed = TRUE)),
  `Events (C), first / second` = paste0(n_events_a_C, " / ", n_events_b_C, ifelse(sparse_C, "†", "")),
  `RD, pp (95% CI): A` = mapply(dq_ci_to, rd_pp_A, rd_lower_pp_A, rd_upper_pp_A, kdp[outcome_code]),
  `RD, pp (95% CI): C` = mapply(dq_ci_to, rd_pp_C, rd_lower_pp_C, rd_upper_pp_C, kdp[outcome_code]),
  `Change C − A, pp` = mapply(function(x, o) dq_signed(x, kdp[[o]]), rd_change_pp_C_minus_A, outcome_code),
  `Contrast RR (95% CI): A` = dq_ci(rr_contrast_A, rr_contrast_lower_A, rr_contrast_upper_A, 2),
  `Contrast RR (95% CI): C` = dq_ci(rr_contrast_C, rr_contrast_lower_C, rr_contrast_upper_C, 2))
dq_write_tables(tab_dir, "DQ_Table3_within_count_contrasts", "DQ Table 3. Within-count standardised risk differences: primary (A) and restricted refit (C)",
  t3d, t3n, c("RD = standardised risk of the first-listed minus the second-listed profile, in percentage points; both risks from the same coefficient draw. Pointwise 95% CIs; Bonferroni-simultaneous RD intervals are in the CSV.",
              "Contrast RRs and their 95% CIs are computed from draw-level risk ratios. (The primary pipeline's pm_contrasts() reports contrast-RR intervals equal to the point estimate; the A intervals here are recomputed correctly from the primary draws. RDs are unaffected.)",
              "Change C − A is a descriptive difference between point estimates. † A profile in the contrast has fewer than 10 events."),
  widths = c(1.1, 0.9, 1.45, 0.85, 1.45, 1.45, 0.75, 1.1, 1.1), group_rows = dq_group_rows(t3d$Outcome))

## DQ Table 4
t4n <- agew |> dplyr::mutate(outcome_code = factor(outcome_code, levels = oc), age_group = factor(age_group, levels = age_levels),
                             core_profile = factor(core_profile, levels = core_profile_levels)) |>
  dplyr::arrange(outcome_code, age_group, core_profile) |>
  dplyr::mutate(dplyr::across(c(outcome_code, age_group, core_profile), as.character))
sflag <- function(s) dplyr::case_when(grepl("^Adequate", s) ~ "adequate", grepl("^Sparse", s) ~ "sparse", TRUE ~ "no events")
t4d <- t4n |> dplyr::transmute(Outcome = olab[outcome_code], `Age group` = unname(age_labels[age_group]), `Core profile` = profile_display[core_profile],
  `Events / N: A` = paste0(dq_int(n_events_A), " / ", dq_int(n_cases_A)), `Events / N: C` = paste0(dq_int(n_events_C), " / ", dq_int(n_cases_C)),
  `Risk, % (95% CI): A` = mapply(function(e, l, u, o) dq_ci(e, l, u, kdp[[o]]), std_risk_pct_A, std_risk_lower_pct_A, std_risk_upper_pct_A, outcome_code),
  `Risk, % (95% CI): C` = mapply(function(e, l, u, o) dq_ci(e, l, u, kdp[[o]]), std_risk_pct_C, std_risk_lower_pct_C, std_risk_upper_pct_C, outcome_code),
  `C − A, pp` = mapply(function(x, o) dq_signed(x, kdp[[o]]), risk_diff_pp_C_minus_A, outcome_code),
  `RR (95% CI): A` = rrc(core_profile, rr_A, rr_lower_A, rr_upper_A), `RR (95% CI): C` = rrc(core_profile, rr_C, rr_lower_C, rr_upper_C),
  `Support (A → C)` = paste0(sflag(support_category_A), ifelse(support_changed, paste0(" → ", sflag(support_category_C)), "")))
dq_write_tables(tab_dir, "DQ_Table4_age_specific", "DQ Table 4. Age-specific standardised risks and risk ratios: primary (A) and restricted refit (C)",
  t4d, t4n, c("Risks standardised within age group over exact age, sex, year and state (A: primary cohort; C: restricted cohort), from the same models and draws as the overall estimates.",
              "Support: adequate = ≥10 events and ≥10 non-events in the age × profile cell; sparse = 1–9 events; no events = model-based extrapolation, not an observed risk. Estimates for sparse and no-event cells are imprecise and should not be interpreted as observed risks.",
              "Changes between models are descriptive. 95% CIs from 4,000 coefficient draws."),
  widths = c(0.95, 0.5, 0.95, 0.9, 0.9, 1.05, 1.05, 0.6, 1.0, 1.0, 0.95), group_rows = dq_group_rows(paste(t4d$Outcome, t4d$`Age group`)))

## DQ Table 5
t5d <- diag |> dplyr::transmute(Analysis = analysis, Model = model_id, `N / events` = ne(n, events), Converged = ifelse(converged, "Yes", "No"),
  Warnings = ifelse(n_warnings == 0, "None", warnings), AIC = dq_n(aic, 1), `Total EDF` = dq_n(total_edf, 2),
  `Smooth EDF (state; age; profile × age)` = smooth_edf, `Deviance explained, %` = dq_n(deviance_explained_pct, 2),
  `Covariance PD (condition no.)` = paste0(ifelse(vcov_positive_definite, "Yes", "No"), " (", formatC(vcov_condition, format = "e", digits = 1), ")"),
  `k-index (p)` = paste0(k_index, " (", k_check_p, ")"))
checks <- dplyr::bind_rows(
  recon |> dplyr::transmute(Source = "Cohort reconciliation (script 72)", Check = check, Outcome = outcome, Expected = expected, Observed = observed, Pass = pass),
  param |> dplyr::transmute(Source = "Parameterisation", Check = check, Outcome = outcome, Expected = "TRUE", Observed = as.character(pass), Pass = pass),
  achk |> dplyr::transmute(Source = "A = canonical primary estimates", Check = check, Outcome = "both", Expected = "< 1e-10",
                           Observed = formatC(max_abs_diff, format = "e", digits = 1), Pass = pass),
  idchk |> dplyr::transmute(Source = "Standardisation identities", Check = paste("Overall = weighted age-specific (point, all draws), valid probabilities:", model),
                            Outcome = outcome, Expected = "< 1e-12",
                            Observed = formatC(pmax(max_abs_point_overall_minus_weighted_age, max_abs_draw_overall_minus_weighted_age), format = "e", digits = 1),
                            Pass = max_abs_draw_overall_minus_weighted_age < 1e-12 & all_in_0_1))
dq_write_tables(tab_dir, "DQ_Table5_model_fit_and_checks", "DQ Table 5. Model fit, diagnostics and reconciliation checks",
  t5d, dplyr::bind_rows(dplyr::mutate(diag, part = "diagnostics"), dplyr::mutate(checks, part = "checks", Pass = as.character(Pass))),
  c("All models: mgcv::bam, binomial (logit), fREML, discrete = TRUE, identical formulas (H2 hospitalisation, H0 mortality). Primary diagnostics from script 62; restricted diagnostics recomputed with the same settings.",
    "The H2 warning 'model has repeated 1-d smooths of same variable' arises from the common age smooth plus profile-specific age deviations and is also produced by the primary H2 fit.",
    "AIC and deviance explained are not comparable between primary and restricted models, which are fitted to different samples; they are shown as fit descriptors only.",
    sprintf("All %d reconciliation and consistency checks passed: %s.", nrow(checks), ifelse(all(checks$Pass), "yes", "NO"))),
  widths = c(1.4, 1.2, 1.0, 0.55, 1.3, 0.7, 0.55, 1.1, 0.65, 0.95, 1.1),
  extra = list(Checks = list(title = "Reconciliation and consistency checks", display = checks |> dplyr::mutate(Pass = ifelse(Pass, "Yes", "No")),
                             group_rows = dq_group_rows(checks$Source), widths = c(1.4, 3.4, 0.6, 1.0, 1.0, 0.5))))
log73("DQ Tables 1-5 saved")

## ============================================================
## Figure = table = estimate cross-checks
## ============================================================
t2c <- readr::read_csv(file.path(tab_dir, "DQ_Table2_overall_risks_RRs.csv"), show_col_types = FALSE)
f23c <- readr::read_csv(file.path(fig_dir, "DQ_Figure2_3_plotted_values.csv"), show_col_types = FALSE)
j <- f23c |> dplyr::filter(model %in% c("A", "C")) |> dplyr::inner_join(t2c, by = c("outcome_code", "core_profile"))
dRR <- with(j, ifelse(model == "A", abs(rr - rr_A) + abs(rr_lower - rr_lower_A) + abs(rr_upper - rr_upper_A),
                      abs(rr - rr_C) + abs(rr_lower - rr_lower_C) + abs(rr_upper - rr_upper_C)))
dRk <- with(j, ifelse(model == "A", abs(risk_pct - 100 * risk_A), abs(risk_pct - 100 * risk_C)))
f4c <- readr::read_csv(file.path(fig_dir, "DQ_Figure4_plotted_values.csv"), show_col_types = FALSE) |>
  dplyr::inner_join(readr::read_csv(file.path(tab_dir, "DQ_Table3_within_count_contrasts.csv"), show_col_types = FALSE),
                    by = c("outcome_code", "profile_a", "profile_b"))
dRD <- with(f4c, ifelse(model == "A", abs(rd_pp - rd_pp_A) + abs(rd_lower_pp - rd_lower_pp_A), abs(rd_pp - rd_pp_C) + abs(rd_upper_pp - rd_upper_pp_C)))
f5c <- readr::read_csv(file.path(fig_dir, "DQ_Figure5_plotted_values.csv"), show_col_types = FALSE) |>
  dplyr::inner_join(readr::read_csv(file.path(tab_dir, "DQ_Table4_age_specific.csv"), show_col_types = FALSE),
                    by = c("outcome_code", "age_group", "core_profile"))
dAge <- with(f5c, ifelse(model == "A", abs(std_risk_pct - std_risk_pct_A), abs(std_risk_pct - std_risk_pct_C)))
cross <- tibble::tibble(check = c("DQ Fig 2 RR/CI = DQ Table 2", "DQ Fig 3 risk = DQ Table 2", "DQ Fig 4 RD/CI = DQ Table 3", "DQ Fig 5 age risks = DQ Table 4"),
                        n = c(nrow(j), nrow(j), nrow(f4c), nrow(f5c)), expected_n = c(32, 32, 24, 160),
                        max_abs_diff = c(max(dRR), max(dRk), max(dRD), max(dAge))) |>
  dplyr::mutate(pass = n == expected_n & max_abs_diff < 1e-10)
readr::write_csv(cross, file.path(dq_dir, "validation", "figure_table_consistency.csv")); print(cross)
stopifnot(all(cross$pass))
sink(file.path(dq_dir, "validation", "sessionInfo_73.txt")); print(utils::sessionInfo()); sink()
log73("done")
