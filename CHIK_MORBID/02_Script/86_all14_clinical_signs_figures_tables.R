# ---------------------------------------------------------------------------
# 86_all14_clinical_signs_figures_tables.R
#
# All-fourteen-positive clinical-sign sensitivity analysis (post hoc), step 3:
# publication figures and Word tables, drawn ONLY from the CSV outputs of
# scripts 84-85. Nothing is refitted; no number is typed by hand.
#
#   Figure 1  distribution of the number of positive sign fields (0-14), the
#             14-vs-13 excess inside and outside the largest clusters, and
#             crude outcome risk by number of positive fields
#   Figure 2  overlap of the all-seven-positive and all-fourteen-positive
#             patterns, by core profile and age group
#   Figure 3  overall standardised RRs, scenarios A-D, both outcomes
#   Figure 4  age-specific standardised absolute risks, A vs C vs D, with
#             outcome support of every age x profile cell
#   Table 1   descriptive audit and cohort exclusions
#   Table 2   overall model comparisons (A-D)
#   Table 3   within-count contrasts and age-specific sensitivity
# Each table: .docx (primary), .xlsx and the underlying aggregate .csv.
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
source("02_Script/all14_clinical_signs_functions.R")
fig_dir <- file.path(a14_dir, "figures"); tab_dir <- file.path(a14_dir, "tables")
for (d in c(fig_dir, tab_dir)) dir.create(d, recursive = TRUE, showWarnings = FALSE)
log86 <- function(...) nc_log("86", ...)
rd <- function(...) readr::read_csv(file.path(a14_dir, ...), show_col_types = FALSE)

oc <- c("hosp", "death"); olab <- c(hosp = "Hospitalisation", death = "Chikungunya-attributed death")
own <- c(A = "A_TA", B = "B_TB", C = "C_TC", D = "D_TD")
cols4 <- c(A = "#4D4D4D", B = "#A3A3A3", C = "#D55E00", D = "#0072B2"); shp4 <- c(A = 21, B = 22, C = 23, D = 24)
lab4 <- c(A = "A  Primary analysis", B = "B  All-seven-positive excluded", C = "C  All-fourteen-positive excluded",
          D = "D  All-seven OR all-fourteen positive excluded")
kdp <- c(hosp = 2, death = 3)
vermillion <- "#D55E00"; blue7 <- "#5B7FA6"; purple <- "#7E3F8F"
prof_long <- c(None = "None", DM = "DM only", HTN = "HTN only", CKD = "CKD only", `DM+HTN` = "DM + HTN", `DM+CKD` = "DM + CKD",
               `HTN+CKD` = "HTN + CKD", `DM+HTN+CKD` = "DM + HTN + CKD")
pct_lab <- function(x) paste0(format(x, drop0trailing = TRUE, trim = TRUE, scientific = FALSE), "%")
log_br <- function(lim, cand) cand[cand >= lim[1] & cand <= lim[2]]
fs <- function(pt) pt / ggplot2::.pt   # text size in mm from points
sens_thr <- 10   # descriptive highlight threshold for |% change| (not a significance criterion)

## ---- Inputs ------------------------------------------------------------------------------
dist <- rd("audit", "positive_sign_count_distribution.csv")
spk <- rd("audit", "spike_metrics_by_universe.csv"); spk_x <- rd("audit", "spike_metrics_excluding_clusters.csv")
cbc <- rd("audit", "crude_outcome_by_positive_sign_count.csv")
prev <- rd("audit", "prevalence_by_universe.csv"); ovg <- rd("audit", "overlap_groups_by_cohort.csv")
ovp <- rd("audit", "overlap_groups_by_profile.csv"); ova <- rd("audit", "overlap_groups_by_age_group.csv")
assoc <- rd("audit", "overlap_association.csv"); chars <- rd("audit", "characteristics_all14_vs_other.csv")
agesum <- rd("audit", "characteristics_age_summary.csv"); crude <- rd("audit", "crude_outcomes_all14_vs_other.csv")
oe <- rd("audit", "selection_standardised_outcome_ratios.csv"); marg <- rd("audit", "selection_removal_by_profile_and_age_margins.csv")
ovall <- rd("estimates", "overall_estimates_all_sets.csv"); ovw <- rd("estimates", "comparison_overall.csv")
agel <- rd("estimates", "age_specific_estimates_all_sets.csv"); agew <- rd("estimates", "comparison_age_specific.csv")
conw <- rd("estimates", "comparison_within_count.csv")
el_lab <- "Core-3 eligible cohort"

## ============================================================
## Figure 1 - positive-sign counts
## ============================================================
f1a <- dist |> dplyr::filter(universe == el_lab) |>
  dplyr::mutate(hl = dplyr::case_when(n_signs_yes == 14 ~ "14", n_signs_yes == 0 ~ "0", TRUE ~ "other"))
den1 <- unique(f1a$denominator_all14_recorded); stopifnot(length(den1) == 1)
s_el <- spk |> dplyr::filter(universe == el_lab)
ylo <- 0.02
p1a <- ggplot2::ggplot(f1a) +
  ggplot2::geom_rect(ggplot2::aes(xmin = n_signs_yes - 0.36, xmax = n_signs_yes + 0.36, ymin = ylo, ymax = pct_of_all14_recorded, fill = hl)) +
  ggplot2::geom_text(ggplot2::aes(x = n_signs_yes, y = pct_of_all14_recorded * 1.12, label = dq_int(n),
                                  colour = ifelse(hl == "14", "hl", "base"), fontface = ifelse(hl == "14", "bold", "plain")),
                     vjust = 0, size = fs(6.3), family = "Arial") +
  ggplot2::annotate("text", x = 14.45, y = 22, hjust = 1, vjust = 1, size = fs(7), family = "Arial", colour = ink, lineheight = 1.05,
                    label = sprintf("Records with 14 vs 13 positive fields: ×%.2f\nwith 13 vs 12: ×%.2f; 12 vs 11: ×%.2f\n14 positive: %s (%.3f%%)",
                                    s_el$ratio_14_to_13, s_el$ratio_13_to_12, s_el$ratio_12_to_11, dq_int(s_el$n_14),
                                    100 * s_el$n_14 / s_el$denominator_all14_recorded)) +
  ggplot2::scale_fill_manual(values = c(`14` = vermillion, `0` = "#8C8C8C", other = "#A9B8C9"), guide = "none") +
  ggplot2::scale_colour_manual(values = c(hl = vermillion, base = ink_soft), guide = "none") +
  ggplot2::scale_y_log10(limits = c(ylo, 40), breaks = c(0.03, 0.1, 0.3, 1, 3, 10, 30), labels = pct_lab, expand = c(0, 0)) +
  ggplot2::scale_x_continuous(breaks = 0:14, expand = ggplot2::expansion(add = 0.4)) +
  ggplot2::labs(title = "A  Number of the 14 clinical sign and symptom fields recorded 'yes'",
                subtitle = sprintf("Core-3 eligible cohort: %s records, every one with all 14 fields recorded (1 = yes or 2 = no)", dq_int(den1)),
                x = "Number of fields recorded 'yes'", y = "Records (%, log scale)") +
  theme_rev() + ggplot2::theme(panel.grid.major.x = ggplot2::element_blank(),
                               panel.grid.major.y = ggplot2::element_line(linewidth = 0.2, colour = grid_col))

sub_lab <- c("Core-3 eligible cohort, all records" = "All records",
             "Excluding state of residence Rio de Janeiro (RJ)" = "Excluding RJ residents",
             "Excluding event year 2019" = "Excluding event year 2019",
             "Excluding RJ and event year 2019" = "Excluding RJ and 2019",
             "Excluding the notifying municipality with most all-14-positive records" = "Excluding top municipality",
             "Excluding the 10 notifying municipalities with most all-14-positive records" = "Excluding top-10 municipalities",
             "Files with unit codes (not CHIKBR19), excluding the 10 units with most all-14-positive records" = "Excluding top-10 units*",
             "Files with unit codes (not CHIKBR19), excluding units with >= 10% all-14-positive records" = "Excluding units ≥10% all-14*",
             "Excluding all-seven-positive records" = "Excluding all-seven-positive")
stopifnot(all(spk_x$subset %in% names(sub_lab)))
f1b <- spk_x |> dplyr::mutate(lab = factor(sub_lab[subset], levels = rev(unname(sub_lab))), y = as.integer(lab)) |>
  tidyr::pivot_longer(c(ratio_13_to_12, ratio_14_to_13), names_to = "ratio", values_to = "value") |>
  dplyr::mutate(ratio = factor(ratio, levels = c("ratio_13_to_12", "ratio_14_to_13"), labels = c("13 vs 12 positive", "14 vs 13 positive")))
f1b_txt <- spk_x |> dplyr::mutate(lab = factor(sub_lab[subset], levels = rev(unname(sub_lab))), y = as.integer(lab),
                                  txt = paste0(dq_int(n_14), " / ", dq_int(n_13)))
xl1b <- c(0.1, 12)
stopifnot(min(f1b$value) >= xl1b[1], max(f1b$value) <= xl1b[2])
p1b <- ggplot2::ggplot(f1b, ggplot2::aes(y = y)) +
  ggplot2::geom_vline(xintercept = 1, linewidth = 0.3, colour = ink_muted) +
  ggplot2::geom_line(ggplot2::aes(x = value, group = y), colour = "#C8C8C8", linewidth = 0.4) +
  ggplot2::geom_point(ggplot2::aes(x = value, shape = ratio, fill = ratio, colour = ratio), size = 1.7, stroke = 0.5) +
  ggplot2::geom_text(data = f1b_txt, ggplot2::aes(x = xl1b[2] * 1.15, label = txt), hjust = 0, size = fs(6.3), colour = ink_soft, family = "Arial") +
  ggplot2::annotate("text", x = xl1b[2] * 1.15, y = nrow(spk_x) + 0.9, label = "n 14 / 13", hjust = 0, size = fs(6.3), fontface = "bold",
                    colour = ink_soft, family = "Arial") +
  ggplot2::scale_x_log10(breaks = c(0.1, 0.3, 1, 3, 10), labels = function(x) format(x, drop0trailing = TRUE, trim = TRUE)) +
  ggplot2::scale_y_continuous(breaks = seq_len(nrow(spk_x)), labels = levels(f1b$lab), expand = ggplot2::expansion(add = c(0.6, 1.2))) +
  ggplot2::scale_shape_manual(values = c(21, 23), name = NULL) +
  ggplot2::scale_fill_manual(values = c("white", vermillion), name = NULL) +
  ggplot2::scale_colour_manual(values = c(ink_soft, vermillion), name = NULL) +
  ggplot2::coord_cartesian(xlim = xl1b, clip = "off") +
  ggplot2::labs(title = "B  Excess at 14 inside and outside clusters", x = "Ratio of record counts (log scale)", y = NULL) +
  theme_rev() + ggplot2::theme(legend.position = "bottom", plot.margin = ggplot2::margin(4, 42, 4, 4),
                               axis.text.y = ggplot2::element_text(colour = ink, size = 6.8), axis.ticks.y = ggplot2::element_blank())

f1c <- cbc |> dplyr::filter(n_signs_yes != "Not all 14 recorded") |>
  dplyr::mutate(k = as.integer(n_signs_yes), hl = k == 14,
                panel = factor(ifelse(cohort == "Hospitalisation cohort", "Hospitalisation", "Chikungunya-attributed death"),
                               levels = c("Hospitalisation", "Chikungunya-attributed death")))
ref1c <- crude |> dplyr::filter(group == "All records") |>
  dplyr::mutate(panel = factor(ifelse(cohort == "Hospitalisation cohort", "Hospitalisation", "Chikungunya-attributed death"), levels = levels(f1c$panel)))
lab1c <- f1c |> dplyr::filter(k == 14) |> dplyr::mutate(txt = paste0(events, "/", dq_int(n)))
p1c <- ggplot2::ggplot(f1c, ggplot2::aes(x = k)) +
  ggplot2::geom_hline(data = ref1c, ggplot2::aes(yintercept = crude_risk_pct), linetype = "22", linewidth = 0.3, colour = ink_muted) +
  ggplot2::geom_linerange(ggplot2::aes(ymin = lower_pct, ymax = upper_pct, colour = hl), linewidth = 0.4) +
  ggplot2::geom_point(ggplot2::aes(y = crude_risk_pct, colour = hl, fill = hl), shape = 21, size = 1.3, stroke = 0.4) +
  ggplot2::geom_text(data = lab1c, ggplot2::aes(y = upper_pct, label = txt), vjust = -0.5, hjust = 0.15, size = fs(6.2), colour = vermillion,
                     family = "Arial") +
  ggplot2::facet_wrap(~ panel, ncol = 1, scales = "free_y") +
  ggplot2::scale_colour_manual(values = c(`TRUE` = vermillion, `FALSE` = ink_soft), guide = "none") +
  ggplot2::scale_fill_manual(values = c(`TRUE` = vermillion, `FALSE` = ink_soft), guide = "none") +
  ggplot2::scale_x_continuous(breaks = seq(0, 14, 2), expand = ggplot2::expansion(add = c(0.6, 0.9))) +
  ggplot2::scale_y_continuous(labels = function(x) paste0(x, "%"), expand = ggplot2::expansion(mult = c(0.02, 0.18))) +
  ggplot2::coord_cartesian(clip = "off") +
  ggplot2::labs(title = "C  Crude risk by number positive", x = "Number of fields recorded 'yes'", y = "Crude risk (95% CI)") +
  theme_rev() + ggplot2::theme(panel.grid.major.y = ggplot2::element_line(linewidth = 0.2, colour = grid_col),
                               panel.grid.major.x = ggplot2::element_blank(), strip.text = ggplot2::element_text(hjust = 0, size = 7.3))
cap1 <- paste0("All panels: core-3 eligible cohort (C: its hospitalisation and mortality cohorts). Fields: fever, myalgia, headache, rash, vomiting, nausea, back pain,\n",
               "conjunctivitis, arthritis, severe arthralgia, petechiae, leukopenia, positive tourniquet test, retro-orbital pain (SINAN items 24-37). Only code 1 counts as 'yes'.\n",
               "A: vermillion, all 14 positive; dark grey, none positive. B: a ratio > 1 means more records with 14 than with 13 positive fields; RJ, Rio de Janeiro;\n",
               "municipality = notifying municipality; units = notifying health units; * files with unit codes only (the 2019 source file publishes no unit codes).\n",
               "C: dashed line, crude risk in the cohort; Wilson 95% CIs; vermillion, all 14 positive (events / patients).")
fig1 <- p1a / (p1b | p1c) + patchwork::plot_layout(heights = c(1, 1.25)) +
  patchwork::plot_annotation(caption = cap1, theme = ggplot2::theme(plot.caption = ggplot2::element_text(family = "Arial", size = 6.3, colour = ink_soft, hjust = 0)))
save_figure(fig1, "Figure1_positive_sign_count_distribution", width = 183, height = 175, dir = fig_dir)
readr::write_csv(dplyr::bind_rows(
  f1a |> dplyr::transmute(panel = "A", universe, item = as.character(n_signs_yes), n, denominator = denominator_all14_recorded, value = pct_of_all14_recorded),
  spk_x |> dplyr::transmute(panel = "B", universe = el_lab, item = subset, n = n_14, denominator = n_13, value = ratio_14_to_13),
  spk_x |> dplyr::transmute(panel = "B (13 vs 12)", universe = el_lab, item = subset, n = n_13, denominator = n_12, value = ratio_13_to_12),
  f1c |> dplyr::transmute(panel = "C", universe = cohort, item = as.character(n_signs_yes), denominator = n, n = events, value = crude_risk_pct)),
  file.path(fig_dir, "Figure1_plotted_values.csv"))
log86("Figure 1 saved")

## ============================================================
## Figure 2 - overlap of the two patterns
## ============================================================
og <- ovg |> dplyr::filter(cohort == el_lab)
gn <- function(g) og$n[og$group == g]
n7o <- gn("All-seven-positive only"); nb <- gn("Both patterns"); n14o <- gn("All-fourteen-positive only")
grp_cols <- c(`All-seven-positive only` = blue7, `Both patterns` = purple, `All-fourteen-positive only` = vermillion)
segs <- tibble::tibble(row = c(2, 2, 1, 1), xmin = c(0, n7o, n7o, n7o + nb), xmax = c(n7o, n7o + nb, n7o + nb, n7o + nb + n14o),
                       grp = c("All-seven-positive only", "Both patterns", "Both patterns", "All-fourteen-positive only"),
                       n = c(n7o, nb, nb, n14o))
as_el <- assoc |> dplyr::filter(grepl("^Core-3", universe))
p2a <- ggplot2::ggplot(segs) +
  ggplot2::geom_rect(ggplot2::aes(xmin = xmin, xmax = xmax, ymin = row - 0.34, ymax = row + 0.34, fill = grp), colour = "white", linewidth = 0.4) +
  ggplot2::geom_text(ggplot2::aes(x = (xmin + xmax) / 2, y = row, label = dq_int(n)), colour = "white", size = fs(7), fontface = "bold", family = "Arial") +
  ggplot2::annotate("text", x = -25, y = c(2, 1), hjust = 1, size = fs(7.3), colour = ink, family = "Arial",
                    label = c(sprintf("All seven underlying conditions 'yes' (n = %s)", dq_int(n7o + nb)),
                              sprintf("All 14 clinical sign and symptom fields 'yes' (n = %s)", dq_int(nb + n14o)))) +
  ggplot2::scale_fill_manual(values = grp_cols, name = NULL, breaks = names(grp_cols)) +
  ggplot2::scale_x_continuous(limits = c(-1150, n7o + nb + n14o + 60), expand = c(0, 0)) +
  ggplot2::scale_y_continuous(limits = c(0.45, 2.55), expand = c(0, 0)) +
  ggplot2::labs(title = sprintf("A  Overlap in the core-3 eligible cohort (N = %s)", dq_int(sum(og$n))),
                subtitle = sprintf("All-14-positive among all-7-positive records: %.1f%%; among other records: %.3f%%; odds ratio %s (95%% CI %s–%s).\nAll-7-positive among all-14-positive records: %.1f%%.",
                                   as_el$p_all14_given_all7_pct, as_el$p_all14_given_not_all7_pct, dq_n(as_el$odds_ratio, 0),
                                   dq_n(as_el$or_lower, 0), dq_n(as_el$or_upper, 0), as_el$p_all7_given_all14_pct)) +
  ggplot2::theme_void(base_family = "Arial") +
  ggplot2::theme(plot.title = ggplot2::element_text(face = "bold", size = 9.5, colour = ink, margin = ggplot2::margin(b = 2)),
                 plot.subtitle = ggplot2::element_text(size = 7, colour = ink_soft, margin = ggplot2::margin(b = 3)),
                 plot.title.position = "plot", legend.position = "bottom", legend.text = ggplot2::element_text(size = 7),
                 legend.key.size = ggplot2::unit(3.2, "mm"), plot.margin = ggplot2::margin(4, 4, 2, 4),
                 plot.background = ggplot2::element_rect(fill = "white", colour = NA))

flag_rate <- function(df, key) df |> dplyr::filter(cohort == el_lab) |> dplyr::group_by(dplyr::across(dplyr::all_of(key))) |>
  dplyr::summarise(N = sum(n), n14 = sum(n[group %in% c("All-fourteen-positive only", "Both patterns")]),
                   n7 = sum(n[group %in% c("All-seven-positive only", "Both patterns")]), .groups = "drop") |>
  tidyr::pivot_longer(c(n14, n7), names_to = "pattern", values_to = "k") |>
  dplyr::mutate(pattern = factor(ifelse(pattern == "n14", "All-fourteen-positive", "All-seven-positive"),
                                 levels = c("All-seven-positive", "All-fourteen-positive")), pct = 100 * k / N)
f2b <- flag_rate(ovp, "core_profile") |> dplyr::mutate(yb = 9 - match(core_profile, core_profile_levels) + ifelse(pattern == "All-seven-positive", 0.16, -0.16))
floor2 <- 0.004   # position of '0' on the log axis; below the smallest non-zero share
f2b <- f2b |> dplyr::mutate(xp = ifelse(k == 0, floor2, pct), zero = k == 0)
stopifnot(max(f2b$pct) < 100, min(f2b$pct[f2b$k > 0]) > 2.5 * floor2)
p2b <- ggplot2::ggplot(f2b, ggplot2::aes(y = yb)) +
  ggplot2::geom_segment(ggplot2::aes(x = floor2, xend = xp, yend = yb, colour = pattern), linewidth = 0.35, alpha = 0.5) +
  ggplot2::geom_point(ggplot2::aes(x = xp, colour = pattern, fill = ifelse(zero, "white", ifelse(pattern == "All-seven-positive", blue7, vermillion))),
                      shape = 21, size = 1.6, stroke = 0.5) +
  ggplot2::geom_text(ggplot2::aes(x = xp * 1.3, label = paste0(dq_int(k), "/", dq_int(N)), colour = pattern), hjust = 0, size = fs(5.8),
                     family = "Arial", show.legend = FALSE) +
  ggplot2::scale_x_log10(limits = c(floor2, 500), breaks = c(floor2, 0.01, 0.1, 1, 10),
                         labels = function(x) ifelse(abs(x - floor2) < 1e-12, "0", pct_lab(x))) +
  ggplot2::scale_y_continuous(breaks = 8:1, labels = unname(profile_display[core_profile_levels]), expand = ggplot2::expansion(add = 0.5)) +
  ggplot2::scale_colour_manual(values = c(`All-seven-positive` = blue7, `All-fourteen-positive` = vermillion), name = NULL) +
  ggplot2::scale_fill_identity() +
  ggplot2::labs(title = "B  Share of each core profile flagged", x = "Records flagged (% of profile, log scale)", y = NULL) +
  theme_rev() + ggplot2::theme(legend.position = "none", axis.text.y = ggplot2::element_text(colour = ink, size = 7),
                               axis.ticks.y = ggplot2::element_blank())
f2c <- flag_rate(ova, "age_group") |> dplyr::mutate(x = match(age_group, age_levels))
p2c <- ggplot2::ggplot(f2c, ggplot2::aes(x = x, y = pct, colour = pattern)) +
  ggplot2::geom_line(linewidth = 0.45) +
  ggplot2::geom_point(ggplot2::aes(fill = pattern), shape = 21, size = 1.6, stroke = 0.5) +
  ggplot2::geom_text(ggplot2::aes(label = dq_int(k), vjust = ifelse(pattern == "All-seven-positive", -0.9, 1.9)), size = fs(5.8),
                     family = "Arial", show.legend = FALSE) +
  ggplot2::scale_x_continuous(breaks = seq_along(age_levels), labels = unname(age_labels[age_levels]), expand = ggplot2::expansion(add = 0.35)) +
  ggplot2::scale_y_continuous(limits = c(0, max(f2c$pct) * 1.3), labels = function(x) paste0(x, "%"), expand = c(0, 0)) +
  ggplot2::scale_colour_manual(values = c(`All-seven-positive` = blue7, `All-fourteen-positive` = vermillion), name = NULL) +
  ggplot2::scale_fill_manual(values = c(`All-seven-positive` = blue7, `All-fourteen-positive` = vermillion), name = NULL) +
  ggplot2::labs(title = "C  Share of each age group flagged", x = "Age group (years)", y = "Records flagged (%)") +
  theme_rev() + ggplot2::theme(legend.position = "bottom", panel.grid.major.y = ggplot2::element_line(linewidth = 0.2, colour = grid_col),
                               panel.grid.major.x = ggplot2::element_blank())
cap2 <- paste0("Core-3 eligible cohort. All-seven-positive: all seven SINAN underlying-condition fields coded 1 (yes); by definition only DM + HTN + CKD records can carry it.\n",
               "All-fourteen-positive: all 14 clinical sign and symptom fields coded 1. B: labels, flagged / profile total; open circles at '0', none flagged (log axis, '0' drawn\n",
               "at a fixed position left of the smallest non-zero share). C: labels, number flagged.")
fig2 <- p2a / (p2b | p2c) + patchwork::plot_layout(heights = c(0.62, 1)) +
  patchwork::plot_annotation(caption = cap2, theme = ggplot2::theme(plot.caption = ggplot2::element_text(family = "Arial", size = 6.3, colour = ink_soft, hjust = 0)))
save_figure(fig2, "Figure2_overlap_all7_all14", width = 183, height = 140, dir = fig_dir)
readr::write_csv(dplyr::bind_rows(segs |> dplyr::transmute(panel = "A", item = grp, row = as.character(row), k = n, N = sum(og$n), pct = NA_real_),
                                  f2b |> dplyr::transmute(panel = "B", item = as.character(pattern), row = core_profile, k, N, pct),
                                  f2c |> dplyr::transmute(panel = "C", item = as.character(pattern), row = age_group, k, N, pct)),
                 file.path(fig_dir, "Figure2_plotted_values.csv"))
log86("Figure 2 saved")

## ============================================================
## Figure 3 - overall standardised RRs, A-D
## ============================================================
nonref <- setdiff(core_profile_levels, "None")
off4 <- c(A = 0.3, B = 0.1, C = -0.1, D = -0.3)
f3 <- ovall |> dplyr::filter(set_id %in% own, core_profile != "None") |>
  dplyr::transmute(outcome_code, model = model_scenario, core_profile, rr, rr_lower, rr_upper, fit_n_events, fit_n_cases,
                   gi = match(core_profile, core_profile_levels),
                   count_label = factor(count_labels[as.character(profile_count[core_profile])], levels = count_labels[-1]),
                   y = -gi + off4[model])
stopifnot(nrow(f3) == 2 * 7 * 4)
chg3 <- ovw |> dplyr::filter(core_profile != "None") |>
  dplyr::select(outcome_code, core_profile, dplyr::starts_with("rr_pct_change_total_"), fit_n_events__A_TA, fit_n_events__C_TC, fit_n_events__D_TD)
blank3 <- f3 |> dplyr::distinct(outcome_code, core_profile, gi, count_label) |> tidyr::crossing(dy = c(-0.5, 0.5)) |> dplyr::mutate(y = -gi + dy)
forest3 <- function(o, title) {
  d <- dplyr::filter(f3, outcome_code == o)
  lim <- c(min(0.9, min(d$rr_lower) * 0.9), max(d$rr_upper) * 1.1)
  br <- log_br(lim, c(0.5, 1, 1.5, 2, 3, 5, 7, 10, 20, 30, 50))
  ggplot2::ggplot(d, ggplot2::aes(y = y)) +
    ggplot2::geom_blank(data = dplyr::filter(blank3, outcome_code == o), ggplot2::aes(x = 1, y = y)) +
    ggplot2::geom_vline(xintercept = 1, linewidth = 0.3, colour = ink_muted) +
    ggplot2::geom_segment(ggplot2::aes(x = rr_lower, xend = rr_upper, yend = y, colour = model), linewidth = 0.45) +
    ggplot2::geom_point(ggplot2::aes(x = rr, colour = model, shape = model, fill = ifelse(model == "B", "white", cols4[model])), size = 1.6, stroke = 0.5) +
    ggplot2::facet_grid(count_label ~ ., scales = "free_y", space = "free_y", switch = "y") +
    ggplot2::scale_x_log10(limits = lim, breaks = br, labels = function(x) format(x, drop0trailing = TRUE, trim = TRUE)) +
    ggplot2::scale_y_continuous(breaks = -seq_along(core_profile_levels), labels = profile_display[core_profile_levels], expand = c(0, 0)) +
    ggplot2::scale_colour_manual(values = cols4, labels = lab4, name = NULL) +
    ggplot2::scale_shape_manual(values = shp4, labels = lab4, name = NULL) + ggplot2::scale_fill_identity() +
    ggplot2::guides(colour = ggplot2::guide_legend(nrow = 2, override.aes = list(fill = c(cols4[["A"]], "white", cols4[["C"]], cols4[["D"]])))) +
    ggplot2::labs(title = title, x = "Standardised risk ratio vs None (log scale)", y = NULL) + theme_rev() +
    ggplot2::theme(strip.placement = "outside",
                   strip.text.y.left = ggplot2::element_text(angle = 0, hjust = 1, face = "plain", colour = ink_muted, size = 6.6),
                   axis.text.y = ggplot2::element_text(colour = ink, size = 7.2), axis.ticks.y = ggplot2::element_blank(),
                   axis.line.y = ggplot2::element_blank(), panel.spacing.y = ggplot2::unit(1.6, "mm"), plot.margin = ggplot2::margin(4, 2, 4, 4))
}
table3 <- function(o, ev_word) {
  d <- dplyr::filter(chg3, outcome_code == o) |>
    dplyr::mutate(gi = match(core_profile, core_profile_levels),
                  count_label = factor(count_labels[as.character(profile_count[core_profile])], levels = count_labels[-1]))
  mk <- function(col, v) d |> dplyr::transmute(y = -gi, gi, count_label, col = col, val = v,
                                               text = paste0(dq_signed(v, 1), "%"), tcol = ifelse(abs(v) >= sens_thr, "flag", "muted"))
  long <- dplyr::bind_rows(mk(1, d$rr_pct_change_total_B_vs_A), mk(1.55, d$rr_pct_change_total_C_vs_A), mk(2.1, d$rr_pct_change_total_D_vs_A),
                           d |> dplyr::transmute(y = -gi, gi, count_label, col = 2.7, val = NA_real_, tcol = "muted",
                                                 text = paste0(dq_int(fit_n_events__A_TA), " / ", dq_int(fit_n_events__C_TC), " / ",
                                                               dq_int(fit_n_events__D_TD),
                                                               ifelse(pmin(fit_n_events__C_TC, fit_n_events__D_TD) < 10, "†", ""))))
  ggplot2::ggplot(long, ggplot2::aes(x = col, y = y, label = text)) +
    ggplot2::geom_blank(data = dplyr::filter(blank3, outcome_code == o), ggplot2::aes(x = 1, y = y), inherit.aes = FALSE) +
    ggplot2::geom_text(ggplot2::aes(colour = tcol, fontface = ifelse(tcol == "flag", "bold", "plain")), hjust = 0, size = fs(6.2), family = "Arial") +
    ggplot2::facet_grid(count_label ~ ., scales = "free_y", space = "free_y") +
    ggplot2::scale_colour_manual(values = c(muted = ink_soft, flag = "#A63D00"), guide = "none") +
    ggplot2::scale_x_continuous(limits = c(1, 3.75), breaks = c(1, 1.55, 2.1, 2.7),
                                labels = c("B", "C", "D", paste0(ev_word, ": A / C / D")), position = "top", expand = c(0, 0)) +
    ggplot2::scale_y_continuous(expand = c(0, 0)) + ggplot2::labs(title = "RR change vs A, %", x = NULL, y = NULL) + theme_rev() +
    ggplot2::theme(axis.line = ggplot2::element_blank(), axis.ticks = ggplot2::element_blank(), axis.text.y = ggplot2::element_blank(),
                   axis.text.x.top = ggplot2::element_text(hjust = 0, colour = ink_soft, size = 6.4, face = "bold"),
                   plot.title = ggplot2::element_text(size = 7, face = "bold", colour = ink_soft, hjust = 0),
                   panel.grid.major.x = ggplot2::element_blank(), strip.text.y = ggplot2::element_blank(),
                   panel.spacing.y = ggplot2::unit(1.6, "mm"), plot.margin = ggplot2::margin(4, 4, 4, 2))
}
cap3 <- paste0("Post hoc data-quality sensitivity analysis. Each model uses the primary formula (hospitalisation H2, mortality H0) refitted to the scenario cohort and\n",
               "standardised over that cohort. B is the earlier all-seven analysis (reference). 95% CIs: 4,000 coefficient draws per model. Changes are descriptive\n",
               "comparisons of point estimates (bold: |change| ≥ ", sens_thr, "%, not a significance criterion). Events: in the fitted cohort; † < 10 events in C or D.")
fig3 <- (forest3("hosp", "A  Hospitalisation") | table3("hosp", "Events")) / (forest3("death", "B  Chikungunya-attributed death") | table3("death", "Deaths")) +
  patchwork::plot_layout(widths = c(1.5, 1), guides = "collect") +
  patchwork::plot_annotation(caption = cap3, theme = ggplot2::theme(plot.caption = ggplot2::element_text(family = "Arial", size = 6.3, colour = ink_soft, hjust = 0))) &
  ggplot2::theme(legend.position = "bottom", legend.text = ggplot2::element_text(size = 6.8, family = "Arial"))
save_figure(fig3, "Figure3_overall_RR_scenarios_A_to_D", width = 183, height = 175, dir = fig_dir)
set_lab <- ovall |> dplyr::distinct(set_id, model_scenario, model_label, target_population, target_label)
readr::write_csv(f3 |> dplyr::left_join(chg3 |> dplyr::select(outcome_code, core_profile, dplyr::starts_with("rr_pct_change_total_")),
                                        by = c("outcome_code", "core_profile")) |> dplyr::select(-count_label, -y) |>
                   dplyr::left_join(set_lab |> dplyr::filter(set_id %in% own), by = c(model = "model_scenario")),
                 file.path(fig_dir, "Figure3_plotted_values.csv"))
log86("Figure 3 saved")

## ============================================================
## Figure 4 - age-specific absolute risks, A vs C vs D
## ============================================================
sup_short <- function(s) dplyr::case_when(grepl("^Adequate", s) ~ "Adequate", grepl("^Sparse", s) ~ "Sparse", TRUE ~ "No events")
f4 <- agel |> dplyr::filter(set_id %in% own[c("A", "C", "D")]) |>
  dplyr::transmute(outcome_code, model = model_scenario, age_group, core_profile, std_risk_pct, std_risk_lower_pct, std_risk_upper_pct,
                   fit_n_cases, fit_n_events, support = sup_short(fit_support_category),
                   age_i = match(age_group, age_levels) + c(A = -0.24, C = 0, D = 0.24)[model_scenario],
                   profile_label = factor(profile_display[core_profile], levels = profile_display))
stopifnot(nrow(f4) == 2 * 5 * 8 * 3)
chg4 <- agew |> dplyr::transmute(outcome_code, age_group, core_profile, c_chg = risk_pct_change_total_C_vs_A, d_chg = risk_pct_change_total_D_vs_A,
                                 sup_chg = support_changed_C_vs_A | support_changed_D_vs_A, c_sup_chg = support_changed_C_vs_A)
f4_panel <- function(o, title) {
  d <- dplyr::filter(f4, outcome_code == o)
  ad <- dplyr::filter(d, support == "Adequate")
  lim <- c(min(c(ad$std_risk_lower_pct, d$std_risk_pct)) / 1.3, max(c(ad$std_risk_upper_pct, d$std_risk_pct)) * 1.3)
  d <- d |> dplyr::mutate(lo = pmax(std_risk_lower_pct, lim[1]), hi = pmin(std_risk_upper_pct, lim[2]),
                          clipped = std_risk_lower_pct < lim[1] | std_risk_upper_pct > lim[2],
                          shp = dplyr::case_when(support == "No events" ~ 4, model == "A" ~ 21, model == "C" ~ 23, TRUE ~ 24),
                          fillc = ifelse(support == "Adequate", cols4[model], "white"))
  hl <- chg4 |> dplyr::filter(outcome_code == o, abs(c_chg) >= sens_thr | abs(d_chg) >= sens_thr | sup_chg) |>
    dplyr::mutate(x = match(age_group, age_levels), profile_label = factor(profile_display[core_profile], levels = profile_display),
                  by_c = abs(c_chg) >= sens_thr | c_sup_chg)
  br <- log_br(lim, c(0.003, 0.01, 0.03, 0.1, 0.3, 1, 3, 10, 30, 100))
  p <- ggplot2::ggplot(d, ggplot2::aes(x = age_i, colour = model)) +
    ggplot2::geom_rect(data = hl, ggplot2::aes(xmin = x - 0.42, xmax = x + 0.42, ymin = lim[1], ymax = lim[2],
                                               fill = ifelse(by_c, "#F8D9C6", "#E3EDF7")), colour = NA, inherit.aes = FALSE) +
    ggplot2::geom_segment(ggplot2::aes(xend = age_i, y = lo, yend = hi, linetype = clipped), linewidth = 0.38) +
    ggplot2::geom_point(ggplot2::aes(y = std_risk_pct, shape = shp, fill = fillc), size = 1.4, stroke = 0.5) +
    ggplot2::facet_wrap(~ profile_label, nrow = 2) +
    ggplot2::scale_x_continuous(breaks = seq_along(age_levels), labels = unname(age_labels[age_levels]), limits = c(0.5, 5.5)) +
    ggplot2::scale_y_log10(limits = lim, breaks = br, labels = pct_lab) +
    ggplot2::scale_colour_manual(values = cols4[c("A", "C", "D")], labels = lab4[c("A", "C", "D")], name = NULL) +
    ggplot2::scale_shape_identity() + ggplot2::scale_fill_identity() +
    ggplot2::scale_linetype_manual(values = c(`FALSE` = "solid", `TRUE` = "22"), guide = "none") +
    ggplot2::guides(colour = ggplot2::guide_legend(override.aes = list(shape = unname(shp4[c("A", "C", "D")]), fill = unname(cols4[c("A", "C", "D")])))) +
    ggplot2::labs(title = title, x = "Age group (years)", y = "Standardised risk (%, log scale)") + theme_rev(base_size = 7.5) +
    ggplot2::theme(panel.grid.major.y = ggplot2::element_line(linewidth = 0.2, colour = grid_col), panel.grid.major.x = ggplot2::element_blank(),
                   axis.text.x = ggplot2::element_text(size = 6.2), strip.text = ggplot2::element_text(size = 7.2))
  list(plot = p, data = d, hl = hl, lim = lim)
}
p4h <- f4_panel("hosp", "A  Hospitalisation"); p4d <- f4_panel("death", "B  Chikungunya-attributed death")
any_clip <- any(c(p4h$data$clipped, p4d$data$clipped)); any_c <- any(c(p4h$hl$by_c, p4d$hl$by_c)); any_d <- nrow(p4h$hl) + nrow(p4d$hl) > 0
cap4 <- paste0("Standardised risk by age group (within-age-group standardisation over exact age, sex, year and state of the scenario cohort). Grey circles A, primary;\n",
               "vermillion diamonds C, all-fourteen-positive records excluded; blue triangles D, all-seven OR all-fourteen-positive records excluded. Filled: ≥ 10 events and\n",
               "≥ 10 non-events in the fitted cohort's age × profile cell; open: 1–9 events; ×: no observed events (model-based extrapolation, not an observed risk).",
               if (any_clip) " Dashed intervals are truncated at the panel limits." else "", "\n",
               if (any_c) paste0("Orange shading: |risk change| ≥ ", sens_thr, "% or a change in support category in C vs A. ")
               else paste0("No age × profile cell changed by ≥ ", sens_thr, "% or changed support category in C vs A. "),
               if (any_d) paste0("Blue shading: the same in D only (driven by its all-seven-positive component).") else "",
               "\nShading is descriptive. 95% CIs: 4,000 coefficient draws per model.")
fig4 <- (p4h$plot / p4d$plot) + patchwork::plot_layout(guides = "collect") +
  patchwork::plot_annotation(caption = cap4, theme = ggplot2::theme(plot.caption = ggplot2::element_text(family = "Arial", size = 6.2, colour = ink_soft, hjust = 0))) &
  ggplot2::theme(legend.position = "bottom", legend.text = ggplot2::element_text(size = 6.8, family = "Arial"))
save_figure(fig4, "Figure4_age_specific_risk_scenarios_A_C_D", width = 183, height = 230, dir = fig_dir)
readr::write_csv(dplyr::bind_rows(p4h$data, p4d$data) |> dplyr::select(-profile_label, -fillc) |>
                   dplyr::left_join(chg4, by = c("outcome_code", "age_group", "core_profile")) |>
                   dplyr::left_join(set_lab |> dplyr::filter(set_id %in% own), by = c(model = "model_scenario")),
                 file.path(fig_dir, "Figure4_plotted_values.csv"))
log86("Figure 4 saved")

## ============================================================
## Table 1 - descriptive audit and cohort exclusions
## ============================================================
pop_lab <- c(`All raw records (11 annual files, before date filter)` = "All raw records (11 annual files, before date filter)",
             `Cleaned file (event date 2015-2025)` = "Cleaned SINAN file (event date 2015–2025)", `Confirmed chikungunya` = "Confirmed chikungunya cases",
             `Core-3 eligible cohort` = "Core-3 eligible cohort", `Hospitalisation cohort` = "Hospitalisation cohort (H2)",
             `Mortality cohort` = "Mortality cohort (H0)")
## Percent with decimals chosen by magnitude, so that small shares stay distinguishable.
pfmt <- function(x) ifelse(is.na(x), "—", ifelse(x == 0, "0", ifelse(x < 0.1, dq_n(x, 3), ifelse(x < 1, dq_n(x, 2), dq_n(x, 1)))))
t1n <- prev |> dplyr::filter(universe %in% names(pop_lab)) |> dplyr::mutate(universe = factor(universe, levels = names(pop_lab))) |>
  dplyr::arrange(universe) |> dplyr::mutate(universe = as.character(universe)) |>
  dplyr::select(universe, n_total, n_signs_structurally_unavailable, n_all14_recorded, pct_all14_recorded, n_any_sign_unknown_or_missing,
                pct_any_sign_unknown_or_missing, n_all14_yes, pct_all14_yes_of_all14_recorded, pct_all14_yes_of_total, n_all14_no, n_all7_yes,
                n_both_all7_all14, n_excluded_C, events_excluded_C, n_retained_C, n_excluded_D, events_excluded_D, n_retained_D, events_total)
stopifnot(nrow(t1n) == 6, !anyNA(t1n$n_retained_C), !anyNA(t1n$n_retained_D))
ne_or <- function(n, e) ifelse(is.na(e), dq_int(n), paste0(dq_int(n), " / ", dq_int(e)))
t1d <- t1n |> dplyr::transmute(
  Population = pop_lab[universe], N = dq_int(n_total),
  `All 14 fields recorded, n (%)` = paste0(dq_int(n_all14_recorded), " (", dq_n(pct_all14_recorded, 1), ")"),
  `Any field unknown or missing, n (%)` = paste0(dq_int(n_any_sign_unknown_or_missing), " (", pfmt(pct_any_sign_unknown_or_missing), ")"),
  `All-14-positive, n (% of recorded)` = paste0(dq_int(n_all14_yes), " (", dq_n(pct_all14_yes_of_all14_recorded, 3), ")"),
  `All-7-positive, n` = dq_int(n_all7_yes), `Both, n` = dq_int(n_both_all7_all14),
  `Removed in C, N / events` = ne_or(n_excluded_C, events_excluded_C), `Removed in D, N / events` = ne_or(n_excluded_D, events_excluded_D),
  `Retained N: C / D` = paste0(dq_int(n_retained_C), " / ", dq_int(n_retained_D)))
ov_t <- ovg |> dplyr::filter(cohort %in% c("Core-3 eligible cohort", "Hospitalisation cohort", "Mortality cohort")) |>
  dplyr::mutate(kd = ifelse(cohort == "Mortality cohort", 3, 2))
ov_d <- ov_t |> dplyr::transmute(Cohort = pop_lab[cohort], Group = group, `N (% of cohort)` = paste0(dq_int(n), " (", dq_n(pct_of_cohort, 3), ")"),
                                 Events = ifelse(is.na(events), "—", dq_int(events)),
                                 `Crude risk, % (95% CI)` = ifelse(is.na(events), "—", mapply(function(e, l, u, k) dq_ci(e, l, u, k), crude_risk_pct, lower_pct, upper_pct, kd)))
pr_t <- ovp |> dplyr::filter(cohort == el_lab) |> dplyr::group_by(core_profile) |>
  dplyr::summarise(N = sum(n), n14 = sum(n[group %in% c("All-fourteen-positive only", "Both patterns")]),
                   n7 = sum(n[group %in% c("All-seven-positive only", "Both patterns")]), nb = sum(n[group == "Both patterns"]), .groups = "drop")
mg <- marg |> dplyr::filter(variable == "core_profile") |> dplyr::rename(core_profile = level) |>
  dplyr::select(outcome, scenario, core_profile, n_original, n_removed, events_removed) |>
  tidyr::pivot_wider(names_from = c(outcome, scenario), values_from = c(n_original, n_removed, events_removed))
pr_n <- pr_t |> dplyr::left_join(mg, by = "core_profile") |> dplyr::mutate(core_profile = factor(core_profile, levels = core_profile_levels)) |>
  dplyr::arrange(core_profile) |> dplyr::mutate(core_profile = as.character(core_profile))
pr_d <- pr_n |> dplyr::transmute(`Core profile` = prof_long[core_profile], `Eligible N` = dq_int(N),
  `All-14-positive, n (%)` = paste0(dq_int(n14), " (", pfmt(100 * n14 / N), ")"), `All-7-positive, n (%)` = paste0(dq_int(n7), " (", pfmt(100 * n7 / N), ")"),
  `Both, n` = dq_int(nb), `Hosp. cohort N` = dq_int(n_original_hosp_C),
  `Removed C: N / hosp.` = paste0(dq_int(n_removed_hosp_C), " / ", events_removed_hosp_C), `Removed D: N / hosp.` = paste0(dq_int(n_removed_hosp_D), " / ", events_removed_hosp_D),
  `Mortality cohort N` = dq_int(n_original_death_C), `Removed C: N / deaths` = paste0(dq_int(n_removed_death_C), " / ", events_removed_death_C),
  `Removed D: N / deaths` = paste0(dq_int(n_removed_death_D), " / ", events_removed_death_D))
## Characteristics and plausibility (core-3 eligible cohort).
ch <- function(var, lvl, grp) { r <- chars |> dplyr::filter(universe == el_lab, variable == var, level %in% lvl)
  c(n = sum(r[[paste0("n_", grp)]]), pct = sum(r[[paste0("pct_", grp)]])) }
grp_a <- "All_fourteen_positive"; grp_o <- "Other_all_14_recorded"
row_ch <- function(label, var, lvl) { a <- ch(var, lvl, grp_a); o <- ch(var, lvl, grp_o)
  tibble::tibble(Characteristic = label, `All-14-positive` = paste0(dq_int(a[["n"]]), " (", pfmt(a[["pct"]]), ")"),
                 `Other records` = paste0(dq_int(o[["n"]]), " (", pfmt(o[["pct"]]), ")"), n_all14 = a[["n"]], pct_all14 = a[["pct"]],
                 n_other = o[["n"]], pct_other = o[["pct"]]) }
ag_a <- agesum |> dplyr::filter(universe == el_lab, group == "All-fourteen-positive"); ag_o <- agesum |> dplyr::filter(universe == el_lab, group == "Other, all 14 recorded")
cr <- function(cohort, g) crude |> dplyr::filter(cohort == !!cohort, group == g)
oe_r <- function(o, g = "All-fourteen-positive (any)") oe |> dplyr::filter(outcome == o, group == g)
oe_txt <- function(o, g) with(oe_r(o, g), paste0(observed_in_matched_strata, " / ", dq_n(expected_in_matched_strata, if (o == "hosp") 1 else 2), "; ",
                                                 if (o == "hosp") dq_ci(standardised_ratio, lower, upper, 2) else paste0("upper limit ", dq_n(upper, 2))))
top_state <- chars |> dplyr::filter(universe == el_lab, variable == "State of residence") |> dplyr::arrange(dplyr::desc(.data[[paste0("n_", grp_a)]])) |> dplyr::slice(1)
top_year <- chars |> dplyr::filter(universe == el_lab, variable == "Event year") |> dplyr::arrange(dplyr::desc(.data[[paste0("n_", grp_a)]])) |> dplyr::slice(1)
ch_n <- dplyr::bind_rows(
  tibble::tibble(Characteristic = "N", `All-14-positive` = dq_int(ag_a$n), `Other records` = dq_int(ag_o$n), n_all14 = ag_a$n, n_other = ag_o$n),
  tibble::tibble(Characteristic = "Age, median (IQR), years", `All-14-positive` = paste0(dq_n(ag_a$median_age, 0), " (", dq_n(ag_a$q1_age, 0), "–", dq_n(ag_a$q3_age, 0), ")"),
                 `Other records` = paste0(dq_n(ag_o$median_age, 0), " (", dq_n(ag_o$q1_age, 0), "–", dq_n(ag_o$q3_age, 0), ")")),
  row_ch("Female, n (%)", "Sex", "female"), row_ch("Aged < 1 year, n (%)", "Age group (fine)", "<1"),
  row_ch("Aged 0–14 years, n (%)", "Age group (manuscript)", "0-14"), row_ch("Aged ≥ 60 years, n (%)", "Age group (manuscript)", c("60-74", "75+")),
  row_ch(paste0("Event year ", top_year$level, ", n (%)"), "Event year", top_year$level),
  row_ch(paste0("Resident in ", top_state$level, ", n (%)"), "State of residence", top_state$level),
  row_ch("Laboratory confirmation, n (%)", "Confirmation criterion", "laboratory"),
  row_ch("Notified by the municipality with most all-14-positive records, n (%)", "Notified by the municipality with most all-14-positive records", "TRUE"),
  row_ch("Hospitalisation field missing or 'unknown', n (%)", "Hospitalisation field", c("missing", "unknown")),
  row_ch("One underlying-condition field 'yes', n (%)", "Number of underlying-condition fields 'yes' (0-7)", "1"),
  row_ch("All seven underlying conditions 'yes', n (%)", "All seven underlying conditions 'yes'", "TRUE"),
  row_ch("HTN only profile, n (%)", "Core profile", "HTN"),
  row_ch("DM + HTN + CKD profile, n (%)", "Core profile", "DM+HTN+CKD"),
  tibble::tibble(Characteristic = "Hospitalised (hospitalisation cohort), n / N (%)",
                 `All-14-positive` = with(cr("Hospitalisation cohort", "All-fourteen-positive"), paste0(events, " / ", dq_int(n), " (", dq_n(crude_risk_pct, 2), ")")),
                 `Other records` = with(cr("Hospitalisation cohort", "Other, all 14 recorded"), paste0(dq_int(events), " / ", dq_int(n), " (", dq_n(crude_risk_pct, 2), ")"))),
  tibble::tibble(Characteristic = "Hospitalisations observed / expected; standardised ratio (95% CI): all-14-positive",
                 `All-14-positive` = oe_txt("hosp", "All-fourteen-positive (any)"), `Other records` = "1 (reference: neither pattern)"),
  tibble::tibble(Characteristic = "   … all-14-positive only (not all-7-positive)",
                 `All-14-positive` = oe_txt("hosp", "All-fourteen-positive only"), `Other records` = "1 (reference: neither pattern)"),
  tibble::tibble(Characteristic = "Chikungunya deaths (mortality cohort), n / N (%)",
                 `All-14-positive` = with(cr("Mortality cohort", "All-fourteen-positive"), paste0(events, " / ", dq_int(n), " (", dq_n(crude_risk_pct, 3), ")")),
                 `Other records` = with(cr("Mortality cohort", "Other, all 14 recorded"), paste0(dq_int(events), " / ", dq_int(n), " (", dq_n(crude_risk_pct, 3), ")"))),
  tibble::tibble(Characteristic = "Deaths observed / expected; upper 97.5% limit of ratio: all-14-positive",
                 `All-14-positive` = oe_txt("death", "All-fourteen-positive (any)"), `Other records` = "1 (reference: neither pattern)"),
  tibble::tibble(Characteristic = "   … all-14-positive only (not all-7-positive)",
                 `All-14-positive` = oe_txt("death", "All-fourteen-positive only"), `Other records` = "1 (reference: neither pattern)"))
ch_d <- ch_n |> dplyr::select(Characteristic, `All-14-positive`, `Other records`)
dq_write_tables(tab_dir, "Table1_audit_and_exclusions",
  "Table 1. Records with all 14 clinical sign and symptom fields recorded 'yes': prevalence, overlap with all-seven-positive comorbidity records and cohort exclusions",
  t1d, t1n,
  c("All-14-positive: the 14 SINAN clinical sign and symptom fields (items 24–37: fever, myalgia, headache, rash, vomiting, nausea, back pain, conjunctivitis, arthritis, severe arthralgia, petechiae, leukopenia, positive tourniquet test, retro-orbital pain) all coded 1 (yes). All-7-positive: the seven underlying-condition fields all coded 1. Codes 9, blank and fields absent from a source file are unknown/missing and never count as yes; the 2015–2016 source files have no sign or symptom fields (structurally unavailable). In the raw and cleaned rows, all-7-positive is undefined for the 2015–2016 files, which have no comorbidity fields.",
    "Scenarios: C excludes all-14-positive records; D excludes records that are all-7-positive or all-14-positive (records with both patterns are removed once). Events: hospitalisations (hospitalisation cohort) or chikungunya-attributed deaths (mortality cohort).",
    "Crude risks are unadjusted; Wilson 95% CIs. Standardised ratios: indirect standardisation to the records with neither pattern within strata of age group × sex × core profile × event year, with an exact Poisson CI that treats the expected count as known; records with both patterns are standardised to their recorded (DM + HTN + CKD) profile, so the all-14-positive-only row is the cleaner comparison. Post hoc data-quality audit; the primary cohorts and estimates are unchanged."),
  widths = c(1.75, 0.75, 1.05, 0.95, 1.1, 0.6, 0.5, 0.95, 0.95, 1.2),
  extra = list(
    Overlap = list(title = "Mutually exclusive overlap groups in the analytic cohorts", display = ov_d, group_rows = dq_group_rows(ov_d$Cohort),
                   widths = c(2.0, 2.0, 1.5, 0.9, 1.7)),
    Profiles = list(title = "Distribution across core profiles (core-3 eligible cohort) and records / events removed in each outcome cohort", display = pr_d,
                    widths = c(1.15, 0.85, 1.1, 1.0, 0.5, 0.85, 0.9, 0.9, 0.9, 0.9, 0.9)),
    Characteristics = list(title = "Characteristics of all-14-positive and other records (core-3 eligible cohort; other records: all 14 fields recorded, not all positive)",
                           display = ch_d, widths = c(3.6, 2.4, 2.4))))
readr::write_csv(ch_n, file.path(tab_dir, "Table1_characteristics_numeric.csv"))

## ============================================================
## Table 2 - overall model comparisons
## ============================================================
t2n <- ovw |> dplyr::mutate(outcome_code = factor(outcome_code, levels = oc), core_profile = factor(core_profile, levels = core_profile_levels)) |>
  dplyr::arrange(outcome_code, core_profile) |> dplyr::mutate(outcome_code = as.character(outcome_code), core_profile = as.character(core_profile))
rrc <- function(cp, e, l, u) ifelse(cp == "None", "1.00 (reference)", dq_ci(e, l, u, 2))
chg_or_dash <- function(cp, x, d = 1) ifelse(cp == "None", "—", dq_signed(x, d))
g2 <- function(v, k) t2n[[paste0(v, "__", k)]]
t2d <- t2n |> dplyr::transmute(Outcome = olab[outcome_code], `Core profile` = prof_long[core_profile],
  `Events: A / B / C / D` = paste(dq_int(fit_n_events__A_TA), dq_int(fit_n_events__B_TB), dq_int(fit_n_events__C_TC), dq_int(fit_n_events__D_TD), sep = " / "),
  `RR (95% CI): A` = rrc(core_profile, rr__A_TA, rr_lower__A_TA, rr_upper__A_TA), `RR (95% CI): B` = rrc(core_profile, rr__B_TB, rr_lower__B_TB, rr_upper__B_TB),
  `RR (95% CI): C` = rrc(core_profile, rr__C_TC, rr_lower__C_TC, rr_upper__C_TC), `RR (95% CI): D` = rrc(core_profile, rr__D_TD, rr_lower__D_TD, rr_upper__D_TD),
  `Change vs A, %: B` = chg_or_dash(core_profile, rr_pct_change_total_B_vs_A), `Change vs A, %: C` = chg_or_dash(core_profile, rr_pct_change_total_C_vs_A),
  `Change vs A, %: D` = chg_or_dash(core_profile, rr_pct_change_total_D_vs_A),
  `Common target, %: C` = chg_or_dash(core_profile, rr_pct_change_common_target_C_vs_A), `Common target, %: D` = chg_or_dash(core_profile, rr_pct_change_common_target_D_vs_A))
rk <- function(e, l, u, o) mapply(function(e, l, u, o) dq_ci(100 * e, 100 * l, 100 * u, kdp[[o]]), e, l, u, o)
t2r <- t2n |> dplyr::transmute(Outcome = olab[outcome_code], `Core profile` = prof_long[core_profile],
  `Risk, % (95% CI): A` = rk(risk__A_TA, risk_lower__A_TA, risk_upper__A_TA, outcome_code), `Risk, % (95% CI): B` = rk(risk__B_TB, risk_lower__B_TB, risk_upper__B_TB, outcome_code),
  `Risk, % (95% CI): C` = rk(risk__C_TC, risk_lower__C_TC, risk_upper__C_TC, outcome_code), `Risk, % (95% CI): D` = rk(risk__D_TD, risk_lower__D_TD, risk_upper__D_TD, outcome_code),
  `C − A, pp` = mapply(function(x, o) dq_signed(x, kdp[[o]]), risk_diff_pp_total_C_minus_A, outcome_code),
  `D − A, pp` = mapply(function(x, o) dq_signed(x, kdp[[o]]), risk_diff_pp_total_D_minus_A, outcome_code),
  `RR rank: A / B / C / D` = ifelse(core_profile == "None", "—", paste(rank_rr__A_TA, rank_rr__B_TB, rank_rr__C_TC, rank_rr__D_TD, sep = " / ")))
dq_write_tables(tab_dir, "Table2_overall_model_comparisons",
  "Table 2. Overall standardised risk ratios and absolute risks under scenarios A–D (post hoc data-quality sensitivity analysis)",
  t2d, t2n,
  c("A: primary models (hospitalisation H2, mortality H0) fitted to and standardised over the primary outcome cohorts. B: all-seven-positive comorbidity records excluded (earlier analysis, reused). C: records with all 14 clinical sign and symptom fields 'yes' excluded. D: records that are all-seven-positive OR all-fourteen-positive excluded (each removed once). In A–D the identical model formula is fitted to the scenario cohort and standardised over that cohort (exact age × sex × year × state).",
    "Change vs A = 100 × (RR_scenario / RR_A − 1), descriptive comparison of point estimates; no interval or test is computed for between-model changes. Common target: each scenario model standardised over the primary cohort (A), isolating the change in the fitted sample from the change in the standardisation population; the target-only change (primary model over the scenario cohort) is in the CSV.",
    "RR reference: None. 95% CIs: 2.5th–97.5th percentiles of 4,000 coefficient draws per model. Events are those of the fitted cohort. RR rank: rank of the seven non-reference profiles by point RR (1 = highest)."),
  widths = c(0.8, 0.95, 1.2, 0.95, 0.95, 0.95, 0.95, 0.5, 0.5, 0.5, 0.6, 0.6), group_rows = dq_group_rows(t2d$Outcome),
  extra = list(Risks = list(title = "Standardised absolute risks (%) and risk differences vs A (percentage points)", display = t2r,
                            group_rows = dq_group_rows(t2r$Outcome), widths = c(0.8, 0.95, 1.25, 1.25, 1.25, 1.25, 0.65, 0.65, 1.0))))

## ============================================================
## Table 3 - within-count contrasts and age-specific sensitivity
## ============================================================
ord3 <- paste(contrast_defs$profile_a, contrast_defs$profile_b)
t3n <- conw |> dplyr::mutate(outcome_code = factor(outcome_code, levels = oc), o3 = match(paste(profile_a, profile_b), ord3)) |>
  dplyr::arrange(outcome_code, o3) |> dplyr::mutate(outcome_code = as.character(outcome_code)) |> dplyr::select(-o3)
rdc <- function(e, l, u, o) mapply(dq_ci_to, e, l, u, kdp[o])
t3d <- t3n |> dplyr::transmute(Outcome = olab[outcome_code],
  Contrast = paste0(gsub("+", " + ", profile_a, fixed = TRUE), " vs ", gsub("+", " + ", profile_b, fixed = TRUE)),
  `Events (A): first / second` = paste0(fit_n_events_a__A_TA, " / ", fit_n_events_b__A_TA,
                                        ifelse(pmin(fit_n_events_a__C_TC, fit_n_events_b__C_TC, fit_n_events_a__D_TD, fit_n_events_b__D_TD) < 10, "†", "")),
  `RD, pp (95% CI): A` = rdc(rd_pp__A_TA, rd_lower_pp__A_TA, rd_upper_pp__A_TA, outcome_code),
  `RD, pp (95% CI): B` = rdc(rd_pp__B_TB, rd_lower_pp__B_TB, rd_upper_pp__B_TB, outcome_code),
  `RD, pp (95% CI): C` = rdc(rd_pp__C_TC, rd_lower_pp__C_TC, rd_upper_pp__C_TC, outcome_code),
  `RD, pp (95% CI): D` = rdc(rd_pp__D_TD, rd_lower_pp__D_TD, rd_upper_pp__D_TD, outcome_code),
  `C − A, pp` = mapply(function(x, o) dq_signed(x, kdp[[o]]), rd_change_pp_total_C_minus_A, outcome_code),
  `D − A, pp` = mapply(function(x, o) dq_signed(x, kdp[[o]]), rd_change_pp_total_D_minus_A, outcome_code),
  `Same direction as A: B / C / D` = paste(ifelse(same_sign_B_vs_A, "yes", "no"), ifelse(same_sign_C_vs_A, "yes", "no"), ifelse(same_sign_D_vs_A, "yes", "no"), sep = " / "))
t3an <- agew |> dplyr::mutate(outcome_code = factor(outcome_code, levels = oc), age_group = factor(age_group, levels = age_levels),
                              core_profile = factor(core_profile, levels = core_profile_levels)) |>
  dplyr::arrange(outcome_code, age_group, core_profile) |> dplyr::mutate(dplyr::across(c(outcome_code, age_group, core_profile), as.character))
sflag <- function(s) dplyr::case_when(grepl("^Adequate", s) ~ "adequate", grepl("^Sparse", s) ~ "sparse", TRUE ~ "no events")
ga <- function(v, k) t3an[[paste0(v, "__", k)]]
akr <- function(k) mapply(function(e, l, u, o) dq_ci(e, l, u, kdp[[o]]), ga("std_risk_pct", k), ga("std_risk_lower_pct", k), ga("std_risk_upper_pct", k), t3an$outcome_code)
t3ad <- t3an |> dplyr::transmute(Outcome = olab[outcome_code], Age = unname(age_labels[age_group]), `Core profile` = profile_display[core_profile],
  `Events / N: A; C; D` = paste0(dq_int(fit_n_events__A_TA), "/", dq_int(fit_n_cases__A_TA), "; ", dq_int(fit_n_events__C_TC), "/", dq_int(fit_n_cases__C_TC),
                                 "; ", dq_int(fit_n_events__D_TD), "/", dq_int(fit_n_cases__D_TD)),
  `Risk, % (95% CI): A` = akr("A_TA"), `Risk, % (95% CI): C` = akr("C_TC"), `Risk, % (95% CI): D` = akr("D_TD"),
  `RR (95% CI): A` = ifelse(core_profile == "None", "1 (ref.)", dq_ci(rr__A_TA, rr_lower__A_TA, rr_upper__A_TA, 2)),
  `RR (95% CI): C` = ifelse(core_profile == "None", "1 (ref.)", dq_ci(rr__C_TC, rr_lower__C_TC, rr_upper__C_TC, 2)),
  `RR (95% CI): D` = ifelse(core_profile == "None", "1 (ref.)", dq_ci(rr__D_TD, rr_lower__D_TD, rr_upper__D_TD, 2)),
  `Support: A → C → D` = ifelse(support_changed_C_vs_A | support_changed_D_vs_A,
                                paste(sflag(fit_support_category__A_TA), sflag(fit_support_category__C_TC), sflag(fit_support_category__D_TD), sep = " → "),
                                sflag(fit_support_category__A_TA)))
dq_write_tables(tab_dir, "Table3_within_count_and_age_specific",
  "Table 3. Within-count standardised risk differences and age-specific standardised risks under scenarios A–D",
  t3d, t3n,
  c("Within-count contrasts: standardised risk of the first-listed minus the second-listed profile (percentage points), both risks from the same coefficient draw; pointwise 95% CIs (Bonferroni-simultaneous intervals and draw-based contrast RRs with 95% CIs are in the CSV). † A profile in the contrast has fewer than 10 events in C or D.",
    "Age-specific risks are standardised within age group over exact age, sex, year and state of the scenario cohort, from the same models and draws as the overall estimates. Support (fitted cohort's age × profile cell): adequate = ≥ 10 events and ≥ 10 non-events; sparse = 1–9 events; no events = model-based extrapolation, not an observed risk.",
    "Scenarios as in Table 2. Changes between scenarios are descriptive. 95% CIs from 4,000 coefficient draws per model."),
  widths = c(0.85, 1.25, 0.85, 1.2, 1.2, 1.2, 1.2, 0.55, 0.55, 0.95), group_rows = dq_group_rows(t3d$Outcome),
  extra = list(`Age-specific` = list(title = "Age-specific standardised risks and RRs (vs None, same age group): A, C and D", display = t3ad,
                                     group_rows = dq_group_rows(paste(t3ad$Outcome, t3ad$Age)),
                                     widths = c(0.65, 0.4, 0.75, 1.5, 0.95, 0.95, 0.95, 0.9, 0.9, 0.9, 0.95))))
readr::write_csv(t3an, file.path(tab_dir, "Table3_age_specific_numeric.csv"))
log86("Tables 1-3 saved")

## ============================================================
## Figure = table = estimate cross-checks
## ============================================================
f3c <- readr::read_csv(file.path(fig_dir, "Figure3_plotted_values.csv"), show_col_types = FALSE) |>
  dplyr::inner_join(ovall |> dplyr::filter(set_id %in% own) |> dplyr::select(outcome_code, model = model_scenario, core_profile, rr_e = rr, lo_e = rr_lower, hi_e = rr_upper),
                    by = c("outcome_code", "model", "core_profile"))
t2c <- readr::read_csv(file.path(tab_dir, "Table2_overall_model_comparisons.csv"), show_col_types = FALSE)
j2 <- t2c |> dplyr::inner_join(ovall |> dplyr::filter(set_id == "C_TC") |> dplyr::select(outcome_code, core_profile, rr_e = rr, risk_e = risk),
                               by = c("outcome_code", "core_profile"))
f4c <- readr::read_csv(file.path(fig_dir, "Figure4_plotted_values.csv"), show_col_types = FALSE) |>
  dplyr::inner_join(agel |> dplyr::filter(set_id %in% own) |> dplyr::select(outcome_code, model = model_scenario, age_group, core_profile, r_e = std_risk_pct,
                                                                           u_e = std_risk_upper_pct, n_e = fit_n_events), by = c("outcome_code", "model", "age_group", "core_profile"))
t3c <- readr::read_csv(file.path(tab_dir, "Table3_within_count_and_age_specific.csv"), show_col_types = FALSE) |>
  dplyr::inner_join(readr::read_csv(file.path(a14_dir, "estimates", "within_count_contrasts_all_sets.csv"), show_col_types = FALSE) |>
                      dplyr::filter(set_id == "D_TD") |> dplyr::select(outcome_code, profile_a, profile_b, rd_e = rd_pp), by = c("outcome_code", "profile_a", "profile_b"))
f1all <- readr::read_csv(file.path(fig_dir, "Figure1_plotted_values.csv"), show_col_types = FALSE, col_types = readr::cols(item = "c"))
f1c_chk <- f1all |> dplyr::filter(panel == "A")
f1b_chk <- f1all |> dplyr::filter(panel == "B") |> dplyr::inner_join(spk_x, by = c(item = "subset"))
f1cc_chk <- f1all |> dplyr::filter(panel == "C") |>
  dplyr::inner_join(cbc |> dplyr::mutate(n_signs_yes = as.character(n_signs_yes)), by = c(universe = "cohort", item = "n_signs_yes"), suffix = c("", "_a"))
f2_chk <- readr::read_csv(file.path(fig_dir, "Figure2_plotted_values.csv"), show_col_types = FALSE)
f2_ref <- dplyr::bind_rows(flag_rate(ovp, "core_profile") |> dplyr::transmute(panel = "B", item = as.character(pattern), row = core_profile, k_ref = k, N_ref = N),
                           flag_rate(ova, "age_group") |> dplyr::transmute(panel = "C", item = as.character(pattern), row = age_group, k_ref = k, N_ref = N))
f2j <- f2_chk |> dplyr::inner_join(f2_ref, by = c("panel", "item", "row"))
f2a <- f2_chk |> dplyr::filter(panel == "A")
cross <- tibble::tibble(
  check = c("Figure 3 RR/CI = estimate file (own-target sets A-D)", "Table 2 CSV RR and risk (C) = estimate file",
            "Figure 4 age-specific risks and event support = estimate file", "Table 3 CSV RD (D) = estimate file",
            "Figure 1A counts = audit distribution (core-3 eligible)", "Table 1 CSV all-14 count = audit prevalence",
            "Figure 1B ratios and counts = spike_metrics_excluding_clusters", "Figure 1C events, N and risks = crude_outcome_by_positive_sign_count",
            "Figure 2B-C flagged counts and denominators = overlap audit files", "Figure 2A overlap segments = overlap_groups_by_cohort (eligible)"),
  n = c(nrow(f3c), nrow(j2), nrow(f4c), nrow(t3c), nrow(f1c_chk), nrow(t1n), nrow(f1b_chk), nrow(f1cc_chk), nrow(f2j), nrow(f2a)),
  expected_n = c(56, 16, 240, 12, 15, 6, nrow(spk_x), 30, 2 * 8 + 2 * 5, 4),
  max_abs_diff = c(max(abs(c(f3c$rr - f3c$rr_e, f3c$rr_lower - f3c$lo_e, f3c$rr_upper - f3c$hi_e))),
                   max(abs(c(j2$rr__C_TC - j2$rr_e, j2$risk__C_TC - j2$risk_e))),
                   max(abs(c(f4c$std_risk_pct - f4c$r_e, f4c$std_risk_upper_pct - f4c$u_e, f4c$fit_n_events - f4c$n_e))),
                   max(abs(t3c$rd_pp__D_TD - t3c$rd_e)),
                   max(abs(f1c_chk$n - dist$n[dist$universe == el_lab][match(as.integer(f1c_chk$item), dist$n_signs_yes[dist$universe == el_lab])])),
                   max(abs(t1n$n_all14_yes - prev$n_all14_yes[match(t1n$universe, prev$universe)])),
                   max(abs(c(f1b_chk$value - f1b_chk$ratio_14_to_13, f1b_chk$n - f1b_chk$n_14, f1b_chk$denominator - f1b_chk$n_13))),
                   max(abs(c(f1cc_chk$n - f1cc_chk$events, f1cc_chk$denominator - f1cc_chk$n_a, f1cc_chk$value - f1cc_chk$crude_risk_pct))),
                   max(abs(c(f2j$k - f2j$k_ref, f2j$N - f2j$N_ref))),
                   max(abs(sort(f2a$k) - sort(c(n7o, nb, nb, n14o)))))) |>
  dplyr::mutate(pass = n == expected_n & max_abs_diff < 1e-10)
readr::write_csv(cross, file.path(a14_dir, "validation", "figure_table_consistency.csv")); print(cross)
stopifnot(all(cross$pass))
sink(file.path(a14_dir, "validation", "sessionInfo_86.txt")); print(utils::sessionInfo()); sink()
log86("done")
