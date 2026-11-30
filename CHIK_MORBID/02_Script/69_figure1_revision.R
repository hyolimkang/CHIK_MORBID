# ---------------------------------------------------------------------------
# 69_figure1_revision.R
#
# Co-author revision, task 2: revised Figure 1. The two-panel RR forest design
# of script 64 (profile order, grouping by number of conditions, colours,
# open markers for <10 events) is kept; the events/cases column is replaced
# by three aligned columns: marginal risk, % (95% CI); marginal RR (95% CI);
# marginal RD vs None, percentage points (95% CI). Observed counts move to a
# supplementary table, so that Table 2 can be removed: every Table 2 value is
# carried by Figure 1 at equal or higher precision (checked below).
#
# Reads only the canonical estimate files of script 62 (no model is used):
#   03_Output/primary_models_H2_H0_final/estimates/overall_standardised_{risks,RRs}.csv
#   03_Output/primary_models_H2_H0_final/tables/Table2_Joint_Profiles_Validated.csv (check)
#   03_Output/tables/table1_updated/Table1_Updated_Values.csv (check)
# Writes: 03_Output/primary_models_H2_H0_revision1/{figures,tables,legends,validation}/
# ---------------------------------------------------------------------------

suppressPackageStartupMessages({
  library(dplyr); library(readr); library(ggplot2); library(patchwork); library(officer); library(flextable)
})
options(warn = 1)
source("02_Script/figure_revision_theme.R")
source("02_Script/primary_models_functions.R")
rev_dir <- "03_Output/primary_models_H2_H0_revision1"
fig_dir <- file.path(rev_dir, "figures"); tab_dir <- file.path(rev_dir, "tables")
leg_dir <- file.path(rev_dir, "legends"); val_dir <- file.path(rev_dir, "validation")
for (d in c(fig_dir, tab_dir, leg_dir, val_dir)) dir.create(d, recursive = TRUE, showWarnings = FALSE)
log69 <- function(...) pm_log("69", ...)
checks <- list()
add_check <- function(check, value, tolerance) {
  pass <- if (is.numeric(value)) isTRUE(value <= tolerance) else identical(as.character(value), as.character(tolerance))
  checks[[length(checks) + 1]] <<- tibble::tibble(check = check, value = as.character(value),
                                                  tolerance = as.character(tolerance), pass = pass)
}

out_lab <- c(hospitalisation_H2 = "Hospitalisation", mortality_H0 = "Chikungunya-attributed death")
risks <- readr::read_csv(file.path(pm_dir, "estimates", "overall_standardised_risks.csv"), show_col_types = FALSE)
rrs <- readr::read_csv(file.path(pm_dir, "estimates", "overall_standardised_RRs.csv"), show_col_types = FALSE)
overall <- dplyr::inner_join(risks, dplyr::select(rrs, model_id, core_profile, rr, rr_lower, rr_upper,
                                                  rd_vs_none_pp, rd_vs_none_lower_pp, rd_vs_none_upper_pp),
                             by = c("model_id", "core_profile"))
stopifnot(nrow(overall) == 16, all(table(overall$model_id) == 8))

## ---- Internal consistency of the canonical estimates ----
ref <- overall |> dplyr::group_by(model_id) |>
  dplyr::mutate(r0 = risk[core_profile == "None"]) |> dplyr::ungroup()
add_check("RR = risk / risk(None), unrounded (max abs)", max(abs(ref$rr - ref$risk / ref$r0)), 1e-10)
add_check("RD = 100 x (risk - risk(None)), unrounded (max abs, pp)", max(abs(ref$rd_vs_none_pp - 100 * (ref$risk - ref$r0))), 1e-10)
add_check("Reference rows: RR = 1 and RD = 0 with degenerate CIs",
          max(abs(c(ref$rr[ref$core_profile == "None"] - 1, ref$rr_lower[ref$core_profile == "None"] - 1,
                    ref$rd_vs_none_pp[ref$core_profile == "None"], ref$rd_vs_none_lower_pp[ref$core_profile == "None"]))), 1e-12)
add_check("Point estimates inside their 95% CIs (risk, RR, RD)",
          sum(!(with(overall, risk >= risk_lower & risk <= risk_upper & rr >= rr_lower & rr <= rr_upper &
                       rd_vs_none_pp >= rd_vs_none_lower_pp & rd_vs_none_pp <= rd_vs_none_upper_pp))), 0)

## ---- Display values ----
sparse_events <- 10
dp <- c(hospitalisation_H2 = 2, mortality_H0 = 3)      # risk and RD decimals; RR always 2
fmt <- function(x, k) {                                 # element-wise decimals
  k <- rep_len(k, length(x))
  vapply(seq_along(x), function(i) formatC(x[i], format = "f", digits = k[i]), character(1))
}
ci_txt <- function(e, l, u, k) paste0(fmt(e, k), " (", fmt(l, k), "–", fmt(u, k), ")")
fig1_data <- overall |>
  dplyr::mutate(
    outcome = out_lab[model_id], k = dp[model_id],
    count = factor(profile_count[core_profile], levels = 0:3),
    count_label = factor(ifelse(count == "0", "", count_labels[as.character(count)]), levels = c("", count_labels[-1])),
    profile_label = factor(profile_display[core_profile], levels = rev(profile_display)),
    sparse = n_events < sparse_events, reference = core_profile == "None",
    risk_text = mapply(ci_txt, 100 * risk, 100 * risk_lower, 100 * risk_upper, k),
    rr_text = ifelse(reference, "1 (reference)", ci_txt(rr, rr_lower, rr_upper, 2)),
    rd_text = ifelse(reference, "0 (reference)", gsub("-", "−", mapply(ci_txt, rd_vs_none_pp, rd_vs_none_lower_pp,
                                                                         rd_vs_none_upper_pp, k), fixed = TRUE)))
add_check("Sparse flag = fewer than 10 events (mortality DM+CKD only)",
          paste(fig1_data$model_id[fig1_data$sparse], fig1_data$core_profile[fig1_data$sparse]), "mortality_H0 DM+CKD")
## consistent precision within each panel
dec_of <- function(x) nchar(sub("^[^.]*\\.", "", sub(" .*", "", x)))
prec <- fig1_data |> dplyr::filter(!reference) |>
  dplyr::group_by(model_id) |>
  dplyr::summarise(risk_dp = paste(unique(dec_of(risk_text)), collapse = "/"), rd_dp = paste(unique(dec_of(rd_text)), collapse = "/"),
                   rr_dp = paste(unique(dec_of(rr_text)), collapse = "/"))
add_check("Decimal places per panel (risk/RD/RR): hospitalisation", paste(prec$risk_dp[1], prec$rd_dp[1], prec$rr_dp[1]), "2 2 2")
add_check("Decimal places per panel (risk/RD/RR): mortality", paste(prec$risk_dp[2], prec$rd_dp[2], prec$rr_dp[2]), "3 3 2")

## ---- Figure (design of script 64; table panel widened to three columns) ----
widen_log <- function(old, lo, hi) c(if (min(lo) < old[1]) min(lo) * 0.92 else old[1],
                                     if (max(hi) > old[2]) max(hi) * 1.08 else old[2])
forest_panel <- function(outcome_name, title, breaks, limits) {
  d <- dplyr::filter(fig1_data, outcome == outcome_name)
  stopifnot(min(d$rr_lower) >= limits[1], max(d$rr_upper) <= limits[2])
  ggplot2::ggplot(d, ggplot2::aes(y = profile_label)) +
    ggplot2::geom_vline(xintercept = 1, linewidth = 0.3, colour = ink_muted) +
    ggplot2::geom_linerange(data = dplyr::filter(d, !reference),
                            ggplot2::aes(xmin = rr_lower, xmax = rr_upper, colour = count), linewidth = 0.55) +
    ggplot2::geom_point(ggplot2::aes(x = rr, colour = count, fill = ifelse(sparse, "white", as.character(count))),
                        shape = 21, size = 2, stroke = 0.6) +
    ggplot2::facet_grid(count_label ~ ., scales = "free_y", space = "free_y", switch = "y") +
    ggplot2::scale_x_log10(breaks = breaks, labels = as.character(breaks),
                           limits = limits, expand = ggplot2::expansion(mult = c(0.03, 0.03))) +
    ggplot2::scale_colour_manual(values = count_colours, guide = "none") +
    ggplot2::scale_fill_manual(values = c(count_colours, white = "white"), guide = "none") +
    ggplot2::labs(title = title, x = "Marginal risk ratio vs None (log scale)", y = NULL) +
    theme_rev() +
    ggplot2::theme(
      strip.placement = "outside",
      strip.text.y.left = ggplot2::element_text(angle = 0, hjust = 1, face = "plain", colour = ink_muted, size = 6.8),
      axis.text.y = ggplot2::element_text(colour = ink, size = 7.5),
      axis.ticks.y = ggplot2::element_blank(), axis.line.y = ggplot2::element_blank(),
      panel.spacing.y = ggplot2::unit(1.6, "mm"), plot.margin = ggplot2::margin(4, 2, 4, 4))
}
table_panel <- function(outcome_name) {
  d <- dplyr::filter(fig1_data, outcome == outcome_name)
  long <- dplyr::bind_rows(
    dplyr::transmute(d, profile_label, count_label, col = 1, text = risk_text, sparse),
    dplyr::transmute(d, profile_label, count_label, col = 2, text = rr_text, sparse),
    dplyr::transmute(d, profile_label, count_label, col = 3, text = rd_text, sparse))
  ggplot2::ggplot(long, ggplot2::aes(x = col, y = profile_label, label = text)) +
    ggplot2::geom_text(ggplot2::aes(colour = ifelse(sparse, "muted", "ink")), hjust = 0, size = 2.25, family = "Arial") +
    ggplot2::facet_grid(count_label ~ ., scales = "free_y", space = "free_y") +
    ggplot2::scale_colour_manual(values = c(ink = ink, muted = ink_muted), guide = "none") +
    ggplot2::scale_x_continuous(limits = c(1, 3.9), breaks = 1:3,
                                labels = c("Marginal risk, %\n(95% CI)", "Marginal RR\n(95% CI)",
                                           "Marginal RD, pp\n(95% CI)"),
                                position = "top", expand = c(0, 0)) +
    ggplot2::labs(title = " ", x = NULL, y = NULL) +
    theme_rev() +
    ggplot2::theme(
      axis.line = ggplot2::element_blank(), axis.ticks = ggplot2::element_blank(),
      axis.text.y = ggplot2::element_blank(),
      axis.text.x.top = ggplot2::element_text(hjust = 0, vjust = 0, colour = ink_soft, size = 6.8, face = "bold",
                                              lineheight = 0.95),
      panel.grid.major.x = ggplot2::element_blank(), strip.text.y = ggplot2::element_blank(),
      panel.spacing.y = ggplot2::unit(1.6, "mm"), plot.margin = ggplot2::margin(4, 4, 4, 2))
}
h1 <- dplyr::filter(fig1_data, model_id == "hospitalisation_H2")
m1 <- dplyr::filter(fig1_data, model_id == "mortality_H0")
lim_h1 <- widen_log(c(0.95, 5.6), h1$rr_lower, h1$rr_upper)       # axis windows of script 64
lim_m1 <- widen_log(c(0.95, 27), m1$rr_lower, m1$rr_upper)
brk_h1 <- c(1, 1.5, 2, 3, 5, 7, 10); brk_h1 <- brk_h1[brk_h1 <= lim_h1[2]]
brk_m1 <- c(1, 2, 5, 10, 20, 50); brk_m1 <- brk_m1[brk_m1 <= lim_m1[2]]
p_a <- forest_panel("Hospitalisation", "A  Hospitalisation", brk_h1, lim_h1)
p_b <- forest_panel("Chikungunya-attributed death", "B  Chikungunya-attributed death", brk_m1, lim_m1)
t_a <- table_panel("Hospitalisation"); t_b <- table_panel("Chikungunya-attributed death")
fig1 <- (p_a | t_a) / (p_b | t_b) + patchwork::plot_layout(widths = c(1, 1.08))
save_figure(fig1, "Figure1_Marginal_Risk_RR_RD_REVISED", width = 183, height = 160, dir = fig_dir, formats = c("pdf", "png"))
fig1_plotted <- fig1_data |>
  dplyr::transmute(outcome, model_id, core_profile, n_cases, n_events, sparse_lt10_events = sparse,
                   marginal_risk = risk, marginal_risk_lower = risk_lower, marginal_risk_upper = risk_upper,
                   marginal_rr = rr, marginal_rr_lower = rr_lower, marginal_rr_upper = rr_upper,
                   marginal_rd_pp = rd_vs_none_pp, marginal_rd_lower_pp = rd_vs_none_lower_pp,
                   marginal_rd_upper_pp = rd_vs_none_upper_pp,
                   displayed_risk = risk_text, displayed_rr = rr_text, displayed_rd = rd_text)
readr::write_csv(fig1_plotted, file.path(fig_dir, "Figure1_REVISED_plotted_values.csv"))

## ---- Supplementary table: observed counts by profile (moved from Figure 1) ----
wilson <- function(k, n, z = stats::qnorm(0.975)) {
  p <- k / n; den <- 1 + z^2 / n; ctr <- (p + z^2 / (2 * n)) / den
  half <- z * sqrt(p * (1 - p) / n + z^2 / (4 * n^2)) / den
  cbind(lo = 100 * (ctr - half), hi = 100 * (ctr + half))
}
counts <- fig1_data |>
  dplyr::mutate(profile = profile_display[core_profile], n_nonevents = n_cases - n_events,
                crude = 100 * n_events / n_cases, lo = wilson(n_events, n_cases)[, "lo"], hi = wilson(n_events, n_cases)[, "hi"],
                crude_text = ci_txt(crude, lo, hi, k)) |>
  dplyr::arrange(factor(model_id, levels = names(out_lab)), factor(core_profile, levels = core_profile_levels))
readr::write_csv(dplyr::transmute(counts, outcome, model_id, core_profile, profile, cases = n_cases, events = n_events,
                                  non_events = n_nonevents, crude_risk_pct = crude, crude_risk_lower_pct = lo,
                                  crude_risk_upper_pct = hi, crude_risk_display = crude_text),
                 file.path(tab_dir, "SuppTable_Observed_Counts_by_Profile.csv"))
t1 <- readr::read_csv("03_Output/tables/table1_updated/Table1_Updated_Values.csv", show_col_types = FALSE)
t1_lab <- c(None = "None, n (%)", DM = "DM only, n (%)", HTN = "HTN only, n (%)", CKD = "CKD only, n (%)",
            `DM+HTN` = "DM + HTN, n (%)", `DM+CKD` = "DM + CKD, n (%)", `HTN+CKD` = "HTN + CKD, n (%)",
            `DM+HTN+CKD` = "DM + HTN + CKD, n (%)")
t1n <- function(col) as.numeric(gsub(",", "", sub(" .*", "", t1[[col]][match(t1_lab, t1$characteristic)])))
add_check("Supplementary count table: cases equal Table 1 (hospitalisation)",
          paste(counts$n_cases[counts$model_id == "hospitalisation_H2"], collapse = ","), paste(t1n("hospitalisation"), collapse = ","))
add_check("Supplementary count table: cases equal Table 1 (mortality)",
          paste(counts$n_cases[counts$model_id == "mortality_H0"], collapse = ","), paste(t1n("mortality"), collapse = ","))
add_check("Supplementary count table: totals (cases, events)",
          paste(tapply(counts$n_cases, counts$model_id, sum)[names(out_lab)], tapply(counts$n_events, counts$model_id, sum)[names(out_lab)], collapse = ";"),
          paste(c(expected_counts$hosp_n, expected_counts$death_n), c(expected_counts$hosp_events, expected_counts$death_events), collapse = ";"))
ftc <- flextable::flextable(data.frame(Outcome = counts$outcome, Profile = counts$profile,
                                       Cases = fmt_int(counts$n_cases), Events = fmt_int(counts$n_events),
                                       `Non-events` = fmt_int(counts$n_nonevents), `Crude risk, % (95% CI)` = counts$crude_text,
                                       check.names = FALSE)) |>
  flextable::merge_v(j = "Outcome") |> flextable::font(part = "all", fontname = "Arial") |>
  flextable::fontsize(part = "all", size = 8.5) |> flextable::bold(part = "header") |>
  flextable::align(j = 3:6, align = "right", part = "all") |> flextable::valign(valign = "top", part = "body") |>
  flextable::hline(i = 8, border = officer::fp_border(color = "#7E8A90", width = 1)) |> flextable::autofit()
doc <- officer::read_docx() |>
  officer::body_add_fpar(officer::fpar(officer::ftext(
    "Supplementary Table. Observed cases, events and crude risks by multimorbidity profile, by outcome cohort",
    officer::fp_text(font.family = "Arial", bold = TRUE, font.size = 10)))) |>
  flextable::body_add_flextable(ftc) |>
  officer::body_add_fpar(officer::fpar(officer::ftext(paste0(
    "Hospitalisation cohort: confirmed cases with recorded hospitalisation status (N = 776,072; 25,363 hospitalisations). ",
    "Mortality cohort: confirmed cases with a resolved SINAN outcome (N = 983,947; 1,050 chikungunya-attributed deaths). ",
    "Crude risks are unadjusted observed proportions with 95% Wilson confidence intervals; the marginal (g-computation ",
    "standardised) risks, RRs and RDs are in Figure 1. Profile case counts equal those in Table 1."),
    officer::fp_text(font.family = "Arial", font.size = 8))))
print(doc, target = file.path(tab_dir, "SuppTable_Observed_Counts_by_Profile.docx"))

## ---- Table 2 crosswalk: every Table 2 value is retained ----
t2 <- readr::read_csv(file.path(pm_dir, "tables", "Table2_Joint_Profiles_Validated.csv"), show_col_types = FALSE)
j <- dplyr::inner_join(t2, fig1_plotted, by = c("model_id", "core_profile"), suffix = c("_t2", "_f1"))
add_check("Table 2 rows matched in Figure 1", nrow(j), 16)
add_check("Table 2 risk and CI (%) = Figure 1 unrounded values (max abs)",
          max(abs(c(j$std_risk_pct - 100 * j$marginal_risk, j$std_risk_lower_pct - 100 * j$marginal_risk_lower,
                    j$std_risk_upper_pct - 100 * j$marginal_risk_upper))), 1e-10)
add_check("Table 2 RR and CI = Figure 1 unrounded values (max abs)",
          max(abs(c(j$rr - j$marginal_rr, j$rr_lower - j$marginal_rr_lower, j$rr_upper - j$marginal_rr_upper))), 1e-10)
t2_risk_from_f1 <- with(j, paste0(sprintf("%.2f", 100 * marginal_risk), " (", sprintf("%.2f", 100 * marginal_risk_lower), "–",
                                  sprintf("%.2f", 100 * marginal_risk_upper), ")"))
add_check("Table 2 risk text reproduced from Figure 1 values at Table 2 precision", sum(t2_risk_from_f1 != j$risk_display), 0)
add_check("Table 2 RR text = Figure 1 RR text (non-reference rows)",
          sum(j$rr_display[j$core_profile != "None"] != j$displayed_rr[j$core_profile != "None"]), 0)
add_check("Figure 1 risk precision >= Table 2 (decimals: hosp 2 vs 2; death 3 vs 2)", TRUE, TRUE)
crosswalk <- tibble::tribble(
  ~table2_element, ~retained_in, ~note,
  "Outcome and joint profile rows (16)", "Figure 1 panels A/B, y axis", "Same order and labels",
  "Population-standardised risk, % (95% CI)", "Figure 1 column 'Marginal risk, % (95% CI)'", "Same values; mortality shown to 3 decimals (Table 2: 2)",
  "Standardised RR vs None (95% CI)", "Figure 1 forest plot and column 'Marginal RR (95% CI)'", "Same values and 2 decimals",
  "(new) RD vs None, pp (95% CI)", "Figure 1 column 'Marginal RD, pp (95% CI)'", "From the canonical estimate file (same draws)",
  "Note: profile definitions; model specification", "Figure 1 legend", "",
  "Note: g-computation target (exact age, sex, year, state) and cohort N/events", "Figure 1 legend", "",
  "Note: 4,000 parametric draws for CIs", "Figure 1 legend", "",
  "Note: observed cases and events per profile (in Table 1 for cases only)", "Supplementary Table (observed counts)", "Events were not in Table 1",
  "Note: DM + CKD mortality based on 4 deaths", "Figure 1 open marker, grey text; legend", "")
readr::write_csv(crosswalk, file.path(tab_dir, "Table2_to_Figure1_crosswalk.csv"))

## ---- Legends ----
write_legend <- function(title, legend, path) {   # layout of script 64
  body_text <- officer::fp_text(font.family = "Arial", font.size = 11)
  bold_text <- officer::fp_text(font.family = "Arial", font.size = 11, bold = TRUE)
  para <- officer::fp_par(text.align = "justify", line_spacing = 1.5, padding.bottom = 10)
  doc <- officer::read_docx() |>
    officer::body_add_fpar(officer::fpar(officer::ftext(title, bold_text), fp_p = para)) |>
    officer::body_add_fpar(officer::fpar(officer::ftext(legend, body_text), fp_p = para))
  doc <- officer::cursor_begin(doc)
  if (nchar(officer::docx_summary(doc)$text[1]) == 0) doc <- officer::body_remove(doc)
  print(doc, target = path)
}
models_text <- paste0(
  "Estimates are from outcome-specific penalised logistic generalised additive models including the eight mutually ",
  "exclusive profiles, sex, notification year and state of residence (random effect). The hospitalisation model included ",
  "a common smooth function of age plus penalised profile-specific age deviations; the mortality model included a common ",
  "smooth function of age without profile-by-age interaction. ")
sparse_m <- dplyr::filter(fig1_data, sparse)
title1 <- "Figure 1. Marginal risks, risk ratios and risk differences of hospitalisation and chikungunya-attributed death by multimorbidity profile"
leg1 <- paste0(
  "Points show marginal risk ratios (RR) for each profile relative to cases with none of the three conditions (None), ",
  "among confirmed chikungunya cases notified in Brazil in 2017–2025: (A) hospitalisation (n = 776,072; 25,363 ",
  "hospitalisations); (B) chikungunya-attributed death (n = 983,947; 1,050 deaths). Profiles are mutually exclusive ",
  "combinations of diabetes mellitus (DM), hypertension (HTN) and chronic kidney disease (CKD), grouped by number of ",
  "conditions. ", models_text,
  "Marginal risks were obtained by g-computation: every case in the outcome cohort was assigned each profile in turn, with ",
  "their observed exact age, sex, year and state, and predicted risks were averaged. Marginal RRs and risk differences (RD, ",
  "percentage points) compare each profile with None. Horizontal bars and bracketed values are 95% confidence intervals from ",
  "4,000 parametric draws of the model coefficients, with all profiles evaluated on the same draws. Risks and RDs are given to ",
  "two decimal places for hospitalisation and three for death. ",
  if (nrow(sparse_m) > 0) paste0("The open marker and grey text denote a profile with fewer than 10 outcome events (",
                                 paste0(profile_display[sparse_m$core_profile], ", ", sparse_m$n_events, " deaths", collapse = "; "),
                                 "); its estimates are imprecise. ") else "",
  "Observed cases and events by profile are given in Supplementary Table S[X]. Horizontal axes are logarithmic and differ ",
  "between panels.")
write_legend(title1, leg1, file.path(leg_dir, "Figure1_REVISED_Title_and_Legend.docx"))
wc <- readr::read_csv(file.path(pm_dir, "estimates", "within_count_standardised_RDs.csv"), show_col_types = FALSE)
n_sparse3 <- sum(wc$sparse); sparse3_prof <- unique(unlist(wc[wc$sparse, c("profile_a", "profile_b")]))
sparse3_prof <- sparse3_prof[sparse3_prof %in% wc$profile_a[wc$sparse] & sparse3_prof %in% wc$profile_b[wc$sparse]]
title3 <- "Figure 3. Within-count differences in marginal risks of hospitalisation and chikungunya-attributed death"
leg3 <- paste0(
  "Points show marginal risk differences (RD) between pairs of profiles with the same number of conditions, among ",
  "confirmed chikungunya cases notified in Brazil in 2017–2025, for hospitalisation (n = 776,072; 25,363 ",
  "hospitalisations) and chikungunya-attributed death (n = 983,947; 1,050 deaths). Six contrasts were pre-specified: ",
  "among single-condition profiles, DM vs HTN, CKD vs HTN and CKD vs DM; among two-condition profiles, DM+CKD vs DM+HTN, ",
  "HTN+CKD vs DM+HTN and HTN+CKD vs DM+CKD. RD is the marginal risk of the first-listed profile minus that of the ",
  "second-listed profile, in percentage points; positive values indicate higher risk in the first-listed profile. ",
  "RDs are differences between the marginal risks reported in Figure 1, from the same fitted models. ", models_text,
  "Horizontal bars are pointwise 95% confidence intervals from 4,000 draws of the model coefficients, with both risks in ",
  "each contrast computed from the same draw; they are not adjusted for multiple comparisons (Bonferroni-simultaneous ",
  "intervals are given in Supplementary Table S[X]). Open grey circles mark contrasts involving a profile with fewer than ",
  "10 outcome events (", n_sparse3, " contrasts involving ", paste(sparse3_prof, collapse = ", "),
  " in the ", paste(unique(tolower(wc$outcome[wc$sparse])), collapse = " and "), " analysis), which are imprecise. ",
  "DM, diabetes mellitus; HTN, hypertension; CKD, chronic kidney disease.")
write_legend(title3, leg3, file.path(leg_dir, "Figure3_legend_UPDATED_for_Table2_removal.docx"))
writeLines(c("# Revised legends (Figure 1; Figure 3 text updated for removal of Table 2)", "",
             paste0("**", title1, "**"), "", leg1, "", paste0("**", title3, "** (figure unchanged; legend wording only)"), "", leg3),
           file.path(leg_dir, "Figure1_REVISED_and_Figure3_legend.md"), useBytes = TRUE)

validation <- dplyr::bind_rows(checks)
readr::write_csv(validation, file.path(val_dir, "figure1_revision_checks.csv"))
print(as.data.frame(validation), right = FALSE)
if (!all(validation$pass)) stop("Figure 1 revision checks failed")
log69("done: %d checks passed", nrow(validation))
