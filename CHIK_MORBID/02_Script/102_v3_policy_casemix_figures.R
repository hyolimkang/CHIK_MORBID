# ---------------------------------------------------------------------------
# 102_v3_policy_casemix_figures.R
#
# Policy-translation extension: Figure 4 candidate B (outbreak case-mix
# severity), supplementary figure SF P2 (age vs composition contributions for
# every retained state-year), supplementary tables STP3-STP6 and the legends
# of both candidate figures and both supplementary figures.
#
# Reads only the outputs of scripts 100-101; nothing is re-estimated.
# ---------------------------------------------------------------------------

source("02_Script/v3_policy_functions.R")
ck <- pol_checker("102")
log102 <- function(...) pol_log("102", ...)
rd <- function(f) readr::read_csv(file.path(pol_path$data, f), show_col_types = FALSE)

scen <- rd("A2_state_year_scenarios.csv")
sel <- rd("A2_selected_state_years.csv")
ov <- rd("A2_scenario_overview.csv")
cm <- rd("A2_state_year_case_mix.csv")
ret <- rd("A2_state_year_retention.csv")
strata <- rd("A1_strata_risk_burden.csv")
groups <- rd("A1_group_shares.csv")
ovv <- function(o, v) ov[[v]][ov$outcome_code == o]

## ---- Shared styling ---------------------------------------------------------------------------
div_neg <- "#2166AC"; div_mid <- "#F2F2F2"; div_pos <- "#B2182B"     # restrained diverging (ColorBrewer RdBu ends)
age_col <- "#9C9C9C"
rel_lim <- 25                                                          # colour scale limit for B2 vs B1 (%)
size_breaks <- c(1000, 10000, 50000, 100000)
size_max <- 7.5
max_n <- max(scen$n_eligible)
unit_lab <- c(hosp = "hospitalisations", death = "deaths within 84 days")

fig_theme <- theme(plot.title = element_text(face = "bold", size = 9, colour = ink, margin = margin(b = 2)),
                   plot.subtitle = element_text(size = 7.2, colour = ink_soft, margin = margin(b = 3)),
                   plot.title.position = "plot", plot.tag.position = "topleft",
                   plot.tag = element_text(face = "bold", size = 12, colour = ink, margin = margin(r = 2)),
                   legend.position = "bottom", legend.box = "vertical", legend.justification = "center",
                   legend.title = element_text(size = 7.6, face = "bold", colour = ink, margin = margin(r = 6)),
                   legend.text = element_text(size = 7.2, margin = margin(r = 5)), legend.key.size = unit(3.8, "mm"),
                   legend.spacing.y = unit(0.6, "mm"), legend.margin = margin(0, 0, 0, 0),
                   plot.margin = margin(4, 6, 2, 4))

## ---- Panels A and B: B1 vs B2 ------------------------------------------------------------------
lab_n <- 3
scatter_panel <- function(o, tag, title) {
  d <- scen |> dplyr::filter(outcome_code == o) |> dplyr::arrange(dplyr::desc(n_eligible)) |>
    dplyr::mutate(rel_fill = pmax(pmin(rel_B2_vs_B1_pct_est, rel_lim), -rel_lim))
  lab_sy <- c(d |> dplyr::slice_max(comp_contrib_est, n = lab_n) |> dplyr::pull(sy),
              d |> dplyr::slice_min(comp_contrib_est, n = lab_n) |> dplyr::pull(sy))
  d <- d |> dplyr::mutate(label = ifelse(sy %in% lab_sy, sy, ""))
  lim <- range(c(d$B1_est, d$B2_est)); pad <- diff(lim) * 0.06; lim <- c(lim[1] - pad, lim[2] + pad)
  b0 <- d$B0_est[1]
  g <- ggplot(d, aes(x = B1_est, y = B2_est)) +
    geom_abline(slope = 1, intercept = 0, linewidth = 0.35, colour = "#6E6E6E", linetype = "22") +
    geom_hline(yintercept = b0, linewidth = 0.25, colour = "#A0A0A0", linetype = "dotted") +
    geom_vline(xintercept = b0, linewidth = 0.25, colour = "#A0A0A0", linetype = "dotted") +
    geom_point(aes(size = n_eligible, fill = rel_fill), shape = 21, colour = "#4D4D4D", stroke = 0.3, alpha = 0.9) +
    ggrepel::geom_text_repel(aes(label = label, point.size = sqrt(n_eligible / max_n) * size_max), size = 2.4, family = "Arial", colour = ink,
                             min.segment.length = 0, segment.size = 0.25, segment.colour = "#7F7F7F", box.padding = 0.45,
                             point.padding = 0.15, max.overlaps = Inf, seed = 102, force = 2) +
    ggplot2::scale_continuous_identity(aesthetics = "point.size", guide = "none") +
    annotate("text", x = lim[1] + 0.97 * diff(lim), y = lim[1] + 0.97 * diff(lim), label = "B2 = B1", angle = 45,
             hjust = 1, vjust = -0.45, size = 2.3, family = "Arial", colour = ink_soft) +
    annotate("text", x = b0, y = lim[2], label = paste0(" B0 = ", fmt(b0, ifelse(o == "hosp", 0, 1))),
             hjust = 0, vjust = 1.3, size = 2.3, family = "Arial", colour = ink_soft) +
    scale_x_continuous(limits = lim, expand = c(0, 0)) + scale_y_continuous(limits = lim, expand = c(0, 0)) +
    coord_equal() +
    scale_size_area(max_size = size_max, limits = c(0, max_n), breaks = size_breaks, labels = v3_n(size_breaks),
                    name = "Eligible cases in state-year") +
    scale_fill_gradient2(low = div_neg, mid = div_mid, high = div_pos, midpoint = 0, limits = c(-rel_lim, rel_lim),
                         breaks = c(-20, -10, 0, 10, 20), labels = c("−20%", "−10%", "0", "+10%", "+20%"),
                         name = "Composition contribution (B2 vs B1)") +
    labs(tag = tag, title = title, subtitle = paste0("Expected ", unit_lab[[o]], " per 10,000 eligible cases"),
         x = "Scenario 1 (B1): age-informed", y = "Scenario 2 (B2): age- and\ncomposition-informed") +
    theme_rev(base_size = 8.2) +
    theme(panel.grid.major = element_line(linewidth = 0.2, colour = grid_col))
  list(g = g, d = d, lim = lim)
}
pA <- scatter_panel("hosp", "A", "Hospitalisation")
pB <- scatter_panel("death", "B", "Death within 84 days")

## ---- Panels C and D: decomposition for selected state-years -------------------------------------
decomp_panel <- function(o, tag, title) {
  s <- sel |> dplyr::filter(outcome_code == o) |>
    dplyr::left_join(scen |> dplyr::filter(outcome_code == o) |>
                       dplyr::select(sy, total_diff_lower, total_diff_upper, comp_contrib_lower, comp_contrib_upper,
                                     age_contrib_lower, age_contrib_upper), by = "sy") |>
    dplyr::arrange(total_diff_est) |>
    dplyr::mutate(row = dplyr::row_number(),
                  ylab = paste0(sy, "  (", v3_n(n_eligible), ")"),
                  comp_dir = ifelse(comp_contrib_est >= 0, "Composition adds (B2 − B1 > 0)", "Composition reduces (B2 − B1 < 0)"))
  g <- ggplot(s, aes(y = row)) +
    geom_vline(xintercept = 0, linewidth = 0.3, colour = "#6E6E6E") +
    geom_segment(aes(x = 0, xend = age_contrib_est, yend = row, colour = "Age distribution (B1 − B0)"), linewidth = 2.6, lineend = "butt",
                 key_glyph = "path") +
    geom_segment(aes(x = age_contrib_est, xend = total_diff_est, yend = row, colour = comp_dir), linewidth = 1.1,
                 arrow = grid::arrow(length = unit(1.3, "mm"), type = "closed"), key_glyph = "path") +
    geom_linerange(aes(xmin = total_diff_lower, xmax = total_diff_upper, y = row + 0.32), linewidth = 0.35, colour = ink) +
    geom_point(aes(x = total_diff_est, y = row + 0.32, shape = "Total difference (B2 − B0), 95% interval"), size = 1.5, colour = ink, fill = ink) +
    scale_y_continuous(breaks = s$row, labels = s$ylab, expand = expansion(add = 0.6)) +
    scale_colour_manual(values = c("Age distribution (B1 − B0)" = age_col, "Composition adds (B2 − B1 > 0)" = div_pos,
                                   "Composition reduces (B2 − B1 < 0)" = div_neg), name = NULL,
                        breaks = c("Age distribution (B1 − B0)", "Composition adds (B2 − B1 > 0)", "Composition reduces (B2 − B1 < 0)")) +
    scale_shape_manual(values = c("Total difference (B2 − B0), 95% interval" = 18), name = NULL) +
    labs(tag = tag, title = title, subtitle = "Selected state-years (eligible cases)", y = NULL,
         x = paste0("Difference from national reference B0\n(", unit_lab[[o]], " per 10,000 cases)")) +
    theme_rev(base_size = 8.2) +
    theme(panel.grid.major.x = element_line(linewidth = 0.2, colour = grid_col), axis.text.y = element_text(size = 6.9, colour = ink))
  list(g = g, d = s)
}
pC <- decomp_panel("hosp", "C", "Hospitalisation: decomposition")
pD <- decomp_panel("death", "D", "Death within 84 days: decomposition")

fig4b <- ((pA$g | pB$g) / (pC$g | pD$g)) + plot_layout(heights = c(1.25, 1), guides = "collect") & fig_theme &
  guides(size = guide_legend(order = 1, nrow = 1, override.aes = list(fill = "#BDBDBD")),
         fill = guide_colourbar(order = 2, barwidth = unit(55, "mm"), barheight = unit(2.6, "mm"), title.vjust = 0.9),
         colour = guide_legend(order = 3, nrow = 1, keywidth = unit(9, "mm"), override.aes = list(linewidth = c(2.6, 1.1, 1.1))),
         shape = guide_legend(order = 4, nrow = 1))
fig4b_w <- 180; fig4b_h <- 200
pol_save_figure(fig4b, pol_path$fig, "Figure4_CandidateB_Outbreak_Case_Mix_Severity", fig4b_w, fig4b_h)

## Plotted values + checks against the built layers
f4b_csv <- dplyr::bind_rows(
  pA$d |> dplyr::transmute(panel = "A", outcome, sy, n_eligible, x = B1_est, y = B2_est, B0 = B0_est, fill_rel_pct = rel_B2_vs_B1_pct_est,
                           fill_clipped = abs(rel_B2_vs_B1_pct_est) > rel_lim, label),
  pB$d |> dplyr::transmute(panel = "B", outcome, sy, n_eligible, x = B1_est, y = B2_est, B0 = B0_est, fill_rel_pct = rel_B2_vs_B1_pct_est,
                           fill_clipped = abs(rel_B2_vs_B1_pct_est) > rel_lim, label),
  pC$d |> dplyr::transmute(panel = "C", outcome, sy, n_eligible, selection, age_contrib = age_contrib_est, comp_contrib = comp_contrib_est,
                           total_diff = total_diff_est, total_lower = total_diff_lower, total_upper = total_diff_upper),
  pD$d |> dplyr::transmute(panel = "D", outcome, sy, n_eligible, selection, age_contrib = age_contrib_est, comp_contrib = comp_contrib_est,
                           total_diff = total_diff_est, total_lower = total_diff_lower, total_upper = total_diff_upper))
readr::write_csv(f4b_csv, file.path(pol_path$fig, "Figure4_CandidateB_plotted_values.csv"))
for (pp in list(list(p = pA, o = "hosp", nm = "A"), list(p = pB, o = "death", nm = "B"))) {
  b <- ggplot_build(pp$p$g); pts <- b$data[[4]]
  d <- pp$p$d
  ck$add("Figure 4B", paste("Panel", pp$nm, ": one point per retained state-year (96); x = B1, y = B2 as in the scenario table"), TRUE,
         nrow(pts) == 96 && nrow(d) == 96 && max(abs(pts$x - d$B1_est)) < 1e-9 && max(abs(pts$y - d$B2_est)) < 1e-9)
  ck$add("Figure 4B", paste("Panel", pp$nm, ": identical x and y ranges, fixed 1:1 aspect, no point outside"), TRUE,
         identical(b$layout$panel_params[[1]]$x.range, b$layout$panel_params[[1]]$y.range) && isTRUE(pp$p$g$coordinates$ratio == 1) &&
           all(pts$x > pp$p$lim[1] & pts$x < pp$p$lim[2] & pts$y > pp$p$lim[1] & pts$y < pp$p$lim[2]))
  ck$add("Figure 4B", paste("Panel", pp$nm, ": bubble area proportional to eligible cases"), TRUE,
         stats::sd(pts$size^2 / d$n_eligible) / mean(pts$size^2 / d$n_eligible) < 1e-9)
  ck$add("Figure 4B", paste("Panel", pp$nm, ": equality line has slope 1, intercept 0; B0 reference equals scenario B0"), TRUE,
         b$data[[1]]$slope[1] == 1 && b$data[[1]]$intercept[1] == 0 && abs(b$data[[2]]$yintercept[1] - d$B0_est[1]) < 1e-12)
}
for (pp in list(list(p = pC, o = "hosp", nm = "C"), list(p = pD, o = "death", nm = "D"))) {
  b <- ggplot_build(pp$p$g); d <- pp$p$d
  ck$add("Figure 4B", paste("Panel", pp$nm, ": age bars end at B1 - B0; composition arrows run from B1 - B0 to B2 - B0; totals and intervals match"), TRUE,
         max(abs(b$data[[2]]$xend - d$age_contrib_est)) < 1e-9 && max(abs(b$data[[3]]$x - d$age_contrib_est)) < 1e-9 &&
           max(abs(b$data[[3]]$xend - d$total_diff_est)) < 1e-9 && max(abs(b$data[[5]]$x - d$total_diff_est)) < 1e-9 &&
           max(abs(b$data[[4]]$xmin - d$total_diff_lower)) < 1e-9 && max(abs(b$data[[4]]$xmax - d$total_diff_upper)) < 1e-9)
  ck$add("Figure 4B", paste("Panel", pp$nm, ": selected state-years = the documented selection (A2_selected_state_years.csv)"), TRUE,
         setequal(d$sy, sel$sy[sel$outcome_code == pp$o]))
}

## ---- SF P2: age vs composition contribution, all retained state-years ----------------------------
sfp2_panel <- function(o, tag, title) {
  d <- scen |> dplyr::filter(outcome_code == o) |> dplyr::arrange(dplyr::desc(n_eligible))
  ggplot(d, aes(x = age_contrib_est, y = comp_contrib_est)) +
    geom_hline(yintercept = 0, linewidth = 0.3, colour = "#6E6E6E") + geom_vline(xintercept = 0, linewidth = 0.3, colour = "#6E6E6E") +
    geom_linerange(aes(ymin = comp_contrib_lower, ymax = comp_contrib_upper), linewidth = 0.3, colour = "#7F7F7F") +
    geom_linerange(aes(xmin = age_contrib_lower, xmax = age_contrib_upper), linewidth = 0.3, colour = "#7F7F7F") +
    geom_point(aes(size = n_eligible, fill = comp_contrib_est > 0), shape = 21, colour = "#4D4D4D", stroke = 0.3, alpha = 0.85) +
    scale_fill_manual(values = c(`TRUE` = div_pos, `FALSE` = div_neg), labels = c(`TRUE` = "Composition adds", `FALSE` = "Composition reduces"),
                      name = NULL) +
    scale_size_area(max_size = size_max, limits = c(0, max_n), breaks = size_breaks, labels = v3_n(size_breaks), name = "Eligible cases in state-year") +
    labs(tag = tag, title = title,
         subtitle = sprintf("SD across state-years: age %s, composition %s per 10,000.\nComposition 95%% interval excludes 0 in %d of 96 state-years.",
                            fmt(ovv(o, "sd_age_contrib"), ifelse(o == "hosp", 1, 2)), fmt(ovv(o, "sd_comp_contrib"), ifelse(o == "hosp", 1, 2)),
                            ovv(o, "n_comp_ci_excludes_0")),
         x = paste0("Age-distribution contribution, B1 − B0\n(", unit_lab[[o]], " per 10,000 cases)"),
         y = paste0("Composition contribution, B2 − B1\n(", unit_lab[[o]], " per 10,000 cases)")) +
    theme_rev(base_size = 8.2) + theme(panel.grid.major = element_line(linewidth = 0.2, colour = grid_col))
}
sfp2 <- (sfp2_panel("hosp", "A", "Hospitalisation") | sfp2_panel("death", "B", "Death within 84 days")) +
  plot_layout(guides = "collect") & fig_theme &
  guides(size = guide_legend(order = 1, nrow = 1, override.aes = list(fill = "#BDBDBD")), fill = guide_legend(order = 2, override.aes = list(size = 3)))
pol_save_figure(sfp2, pol_path$sfig, "SF_P2_Age_vs_Composition_Contributions_All_State_Years", 180, 105)
readr::write_csv(scen |> dplyr::select(outcome, sy, n_eligible, age_contrib_est, age_contrib_lower, age_contrib_upper,
                                       comp_contrib_est, comp_contrib_lower, comp_contrib_upper),
                 file.path(pol_path$sfig, "SF_P2_plotted_values.csv"))
for (k in 1:2) {
  o <- c("hosp", "death")[k]; b <- ggplot_build(sfp2[[k]]); pts <- b$data[[5]]
  d <- scen |> dplyr::filter(outcome_code == o) |> dplyr::arrange(dplyr::desc(n_eligible))
  ck$add("SF P2", paste(o, ": 96 points; x = B1 - B0, y = B2 - B1"), TRUE,
         nrow(pts) == 96 && max(abs(pts$x - d$age_contrib_est)) < 1e-9 && max(abs(pts$y - d$comp_contrib_est)) < 1e-9)
}

## ---- Supplementary tables -----------------------------------------------------------------------
stp3 <- cm |> dplyr::arrange(dplyr::desc(retained), state, year)
readr::write_csv(stp3, file.path(pol_path$stab, "STP3_State_Year_Case_Mix_and_Retention.csv"))
pol_write_table_docx(
  stp3 |> dplyr::filter(retained) |>
    dplyr::transmute(`State-year` = sy, `Eligible cases` = v3_n(n_eligible),
                     `Hosp. status recorded (%)` = fmt(pct_hosp_status_recorded, 1), `84-day status recorded (%)` = fmt(pct_death84_status_recorded, 1),
                     `1–4 (%)` = fmt(`pct_age_1-4`, 1), `5–14 (%)` = fmt(`pct_age_5-14`, 1), `15–39 (%)` = fmt(`pct_age_15-39`, 1),
                     `40–59 (%)` = fmt(`pct_age_40-59`, 1), `60–74 (%)` = fmt(`pct_age_60-74`, 1), `≥75 (%)` = fmt(`pct_age_75+`, 1),
                     `Any core condition (%)` = fmt(pct_any_core_condition, 1), `CKD-containing (%)` = fmt(pct_ckd_containing, 2)),
  "Supplementary Table P3. Case mix of the 96 state-years with ≥1,000 eligible confirmed cases",
  paste0("State of residence × event year (calendar year of symptom onset; notification year when onset was missing). ", ret$retained,
         " of ", ret$state_years_with_cases, " state-years with eligible cases were retained (", fmt(ret$pct_eligible_cases_retained, 1),
         "% of eligible cases; ", ret$states_retained, " states). The CSV gives all state-years, the eight profile shares and the exclusion flag. ",
         "State-years are surveillance case-mix units, not distinct outbreaks."),
  "STP3_State_Year_Case_Mix_and_Retention", size = 6.5)

stp4 <- scen |> dplyr::arrange(outcome_code != "hosp", dplyr::desc(total_diff_est))
readr::write_csv(stp4, file.path(pol_path$stab, "STP4_Scenario_Results_All_State_Years.csv"))
k_of <- function(o) ifelse(o == "hosp", 1, 2)
pol_write_table_docx(
  stp4 |> dplyr::transmute(Outcome = outcome, `State-year` = sy, `Eligible cases` = v3_n(n_eligible),
                           `B1 age-informed` = ci_txt(B1_est, B1_lower, B1_upper, k_of(outcome_code)),
                           `B2 age + composition` = ci_txt(B2_est, B2_lower, B2_upper, k_of(outcome_code)),
                           `Age (B1 − B0)` = ci_txt(age_contrib_est, age_contrib_lower, age_contrib_upper, k_of(outcome_code)),
                           `Composition (B2 − B1)` = ci_txt(comp_contrib_est, comp_contrib_lower, comp_contrib_upper, k_of(outcome_code)),
                           `Total (B2 − B0)` = ci_txt(total_diff_est, total_diff_lower, total_diff_upper, k_of(outcome_code)),
                           `B2 vs B1 (%)` = fmt(rel_B2_vs_B1_pct_est, 1)),
  "Supplementary Table P4. Expected severe outcomes per 10,000 eligible confirmed cases under three case-mix scenarios, all retained state-years",
  paste0("B0 (national reference case mix): hospitalisation ", fmt(ovv("hosp", "B0"), 1), " (", fmt(ovv("hosp", "B0_lower"), 1), " to ",
         fmt(ovv("hosp", "B0_upper"), 1), "); death within 84 days ", fmt(ovv("death", "B0"), 2), " (", fmt(ovv("death", "B0_lower"), 2), " to ",
         fmt(ovv("death", "B0_upper"), 2), ") per 10,000. All scenarios use the same v3 age × profile marginal risks; 95% intervals are ",
         "percentiles of 4,000 paired draws and describe model parameter uncertainty conditional on the observed case mix, not forecast ",
         "uncertainty. The decomposition is an ordered scenario decomposition, not a causal effect of age or underlying conditions."),
  "STP4_Scenario_Results_All_State_Years", size = 6)

stp5 <- ov |> dplyr::select(outcome, n_state_years, n_eligible_cases, B0, B0_lower, B0_upper, B2_min, B2_max, B2_p10, B2_p90,
                            sd_age_contrib, sd_comp_contrib, sd_total, share_var_total_from_age, share_var_total_from_comp, cor_age_vs_comp,
                            median_abs_age_contrib, median_abs_comp_contrib, max_abs_comp_contrib,
                            median_rel_B2_vs_B1_pct, min_rel_B2_vs_B1_pct, max_rel_B2_vs_B1_pct,
                            median_comp_ci_halfwidth, n_comp_ci_excludes_0,
                            abs_terms_share_ckd, cor_comp_vs_comp_without_ckd, sd_comp_without_ckd,
                            abs_terms_share_limited_support, share_B0_from_limited_cells, median_share_B2_from_limited_cells, max_share_B2_from_limited_cells,
                            abs_terms_share_ages_1_39,
                            median_tvd_outcome_mix, cor_B2_eligible_vs_outcome_mix, max_abs_B2_outcome_mix_minus_B2)
readr::write_csv(stp5, file.path(pol_path$stab, "STP5_Scenario_Robustness_Summary.csv"))
stp5_long <- stp5 |> dplyr::mutate(dplyr::across(-outcome, ~ as.character(signif(.x, 4)))) |>
  tidyr::pivot_longer(-outcome, names_to = "Quantity") |> tidyr::pivot_wider(names_from = outcome, values_from = value)
pol_write_table_docx(stp5_long, "Supplementary Table P5. Size, uncertainty and robustness of the case-mix scenario contributions",
                     paste("Per 10,000 eligible cases unless stated. abs_terms_share_*: share of the summed absolute cell terms of the composition",
                           "contribution (B2 − B1 = Σ wS(a)[wS(p|a) − wN(p|a)][r(a,p) − r(a,None)], exact) arising in CKD-containing profiles,",
                           "cells with limited empirical support, or ages 1–39 years. No cell is dropped or renormalised.",
                           "Outcome-cohort mix: the same scenario using the joint distribution of cases with a recorded outcome (selection check)."),
                     "STP5_Scenario_Robustness_Summary", size = 7)
readr::write_csv(rd("A2_national_case_mix_eligible_vs_outcome_cohorts.csv"), file.path(pol_path$stab, "STP6_National_Case_Mix_Eligible_vs_Outcome_Cohorts.csv"))
readr::write_csv(rd("A2_composition_contribution_by_cell.csv"), file.path(pol_path$stab, "STP7_Composition_Contribution_by_Cell.csv"))

## ---- Legends ---------------------------------------------------------------------------------
gs <- function(o, g, v) groups[[v]][groups$outcome == pol_outcome_label[[o]] & groups$group == g]
om <- "Strata with limited support (omitted from main landscape)"
leg4a <- paste0(
  "Each point is one of the six age groups × eight mutually exclusive core-condition profiles (None, diabetes [DM], hypertension [HTN], ",
  "chronic kidney disease [CKD] and their combinations; None means none of the three conditions was recorded). ",
  "x-axis (log scale): model-based marginal absolute risk from the v3 primary models (hospitalisation, %; chikungunya-attributed death ",
  "within 84 days of symptom onset, per 10,000 cases), g-computed over the national covariate distribution (exact age, sex, calendar ",
  "year, state) of the age group; horizontal lines, 95% intervals from 4,000 coefficient draws. y-axis (linear): observed events in the ",
  "stratum as a percentage of all observed events in the outcome cohort (hospitalisation, 24,134 events among 769,108 cases; death, 992 ",
  "deaths among 975,439 cases); the denominator includes every stratum. Bubble area is proportional to the number of cases in the stratum. ",
  "Colours follow Figure 2. Only strata with ≥10 events and ≥10 non-events are shown (32 for hospitalisation, 17 for death); the omitted ",
  "strata contain ", fmt(gs("hosp", om, "pct_of_events"), 1), "% of observed hospitalisations and ", fmt(gs("death", om, "pct_of_events"), 1),
  "% of observed deaths and are shown in Supplementary Figure P1. Marginal risks are model-based; burden shares are observed counts. ",
  "Burden shares are descriptive and are not attributable fractions or preventable events. No risk thresholds are implied. ",
  "Population: confirmed cases aged ≥1 year with recorded DM, HTN and CKD status, excluding records with all seven SINAN underlying-condition ",
  "fields recorded as yes (restrictions introduced after post hoc data-quality assessment).")
pol_write_legend("Figure 4 (candidate A). Individual severity risk and population-level burden of chikungunya across age and multimorbidity profiles",
                 leg4a, "Figure4_CandidateA")
leg4b <- paste0(
  "Expected severe outcomes per 10,000 eligible confirmed cases in ", ret$retained, " state-years (state of residence × event year, ",
  "2017–2025) with ≥1,000 eligible cases (", fmt(ret$pct_eligible_cases_retained, 1), "% of the 1,065,236 eligible cases). ",
  "Every scenario applies the same v3 age × profile marginal risks r(a,p) (national within-age-group covariate distribution held fixed) to ",
  "a different case mix. Scenario 0 (B0): national joint age × profile distribution of all eligible cases. Scenario 1 (B1): the state-year age ",
  "distribution with the national profile distribution within each age group. Scenario 2 (B2): the state-year joint age × profile distribution. ",
  "(A, B) B2 against B1; points on the dashed equality line have no composition contribution beyond age; dotted lines mark B0. Bubble area is ",
  "proportional to eligible cases; fill shows the composition contribution as B2 relative to B1 (values beyond ±", rel_lim, "% at the scale limit). ",
  "Labels: the three state-years with the largest positive and negative composition contributions. ",
  "(C, D) Ordered decomposition of the difference from B0 for selected state-years (three largest positive and three largest negative total ",
  "differences, two closest to the median, and the largest positive and negative composition contributions): grey bar, age-distribution ",
  "contribution (B1 − B0); arrow, additional composition contribution (B2 − B1); diamond and line, total difference (B2 − B0) with 95% interval. ",
  "Numbers in brackets are eligible cases. Intervals are percentiles of 4,000 paired draws and reflect model parameter uncertainty conditional ",
  "on the observed case mix. Results for all state-years are in Supplementary Table P4. The scenarios estimate severity burden for a fixed ",
  "number of confirmed cases; they are not transmission forecasts, infection estimates, causal effects or predictions of prevented outcomes. ",
  "Recorded condition prevalence also reflects local recording completeness and practice.")
pol_write_legend("Figure 4 (candidate B). Influence of age and multimorbidity composition on the expected severity burden of chikungunya outbreaks",
                 leg4b, "Figure4_CandidateB")
pol_write_legend("Supplementary Figure P1. Individual risk and observed burden across all age × core-condition profile strata",
                 paste0("As Figure 4 (candidate A), including strata with limited empirical support (open markers: <10 events or <10 non-events). ",
                        "Risks of open-marker strata rely largely on model extrapolation across ages and should not be interpreted individually. ",
                        "Strata with no cases (hospitalisation and death: DM + CKD and HTN + CKD at 1–4 years) cannot be shown. Strata with no ",
                        "observed events appear at 0% burden."),
                 "SF_P1_Risk_Burden_All_Strata")
pol_write_legend("Supplementary Figure P2. Age-distribution and composition contributions to expected severe outcomes, all retained state-years",
                 paste0("Each point is one of ", ret$retained, " state-years with ≥1,000 eligible cases. x: B1 − B0; y: B2 − B1 (per 10,000 eligible ",
                        "cases); lines, 95% paired-draw intervals. Bubble area is proportional to eligible cases. Model parameter uncertainty only."),
                 "SF_P2_Age_vs_Composition")

ck$write()
log102("done")
