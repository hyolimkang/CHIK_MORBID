# ---------------------------------------------------------------------------
# 77_v2_figures_tables.R
#
# Revised primary analysis (v2) - Phase 5: final manuscript figures and the
# supplementary set, drawn ONLY from the v2 estimate files (no model is used).
#   Figure 1  two-panel marginal RR forest + three aligned columns (marginal
#             absolute risk, % (95% CI); marginal RR (95% CI); marginal RD,
#             pp (95% CI)); design of scripts 64/69
#   Figure 2  three panels (A hosp None + single; B hosp None + multimorbidity;
#             C death within 84 days, all profiles); seven age groups; None
#             only at < 1 year; design of script 71
#   Figure 3  within-count marginal RDs; design of script 64
#   Supplementary tables ST1-ST7 (csv + docx), supplementary figures, standalone
#   legends (docx + md), Table 2 crosswalk, inventory, cross-output checks.
# Writes: 03_Output/primary_analysis_v2_84d/{figures,supplementary,legends,validation}/
# ---------------------------------------------------------------------------

suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(readr); library(ggplot2); library(patchwork); library(officer); library(flextable)
})
options(warn = 1, dplyr.summarise.inform = FALSE)
source("02_Script/figure_revision_theme.R")
source("02_Script/primary_models_functions.R")

fig_dir <- file.path(pm2_dir, "figures"); sup_dir <- file.path(pm2_dir, "supplementary")
sfig_dir <- file.path(sup_dir, "figures"); stab_dir <- file.path(sup_dir, "tables")
leg_dir <- file.path(pm2_dir, "legends"); val_dir <- file.path(pm2_dir, "validation")
for (d in c(fig_dir, sfig_dir, stab_dir, leg_dir, val_dir)) dir.create(d, recursive = TRUE, showWarnings = FALSE)
log77 <- function(...) pm_log("77", ...)
## Main figures are placed on landscape pages (A4 landscape, ~247 x 160 mm usable):
## common width 240 mm; heights chosen per figure.
main_w <- 240; fig1_h <- 160; fig2_h <- 160; fig3_h <- 110
rd <- function(...) readr::read_csv(file.path(pm2_dir, ...), show_col_types = FALSE)
checks <- list()
add_check <- function(section, check, expected, observed) {
  e <- paste(as.character(expected), collapse = ","); o <- paste(as.character(observed), collapse = ",")
  checks[[length(checks) + 1]] <<- tibble::tibble(script = "77", section = section, check = check,
                                                   expected = e, observed = o, pass = identical(e, o))
}
lt <- function(x, tol) isTRUE(x < tol)
ids <- c(hospitalisation_H2 = "Hospitalisation", mortality_H0_84d = "Chikungunya-attributed death within 84 days")
lv <- age_schemes$B$levels
age_display <- c("<1" = "<1", "1-4" = "1–4", "5-14" = "5–14", "15-39" = "15–39", "40-59" = "40–59", "60-74" = "60–74", "75+" = "≥75")
min_events <- 10
fmt <- function(x, k) { k <- rep_len(k, length(x)); vapply(seq_along(x), function(i) formatC(x[i], format = "f", digits = k[i]), character(1)) }
ci_txt <- function(e, l, u, k, sep = "–") paste0(fmt(e, k), " (", fmt(l, k), sep, fmt(u, k), ")")
minus <- function(x) gsub("-", "−", x, fixed = TRUE)
write_legend <- function(title, legend, stem) {
  body_text <- officer::fp_text(font.family = "Arial", font.size = 11)
  bold_text <- officer::fp_text(font.family = "Arial", font.size = 11, bold = TRUE)
  para <- officer::fp_par(text.align = "justify", line_spacing = 1.5, padding.bottom = 10)
  doc <- officer::read_docx() |>
    officer::body_add_fpar(officer::fpar(officer::ftext(title, bold_text), fp_p = para)) |>
    officer::body_add_fpar(officer::fpar(officer::ftext(legend, body_text), fp_p = para))
  doc <- officer::cursor_begin(doc)
  if (nchar(officer::docx_summary(doc)$text[1]) == 0) doc <- officer::body_remove(doc)
  print(doc, target = file.path(leg_dir, paste0(stem, "_Title_and_Legend.docx")))
  writeLines(c(paste0("**", title, "**"), "", legend), file.path(leg_dir, paste0(stem, "_Title_and_Legend.md")), useBytes = TRUE)
}
write_table_docx <- function(df, title, note, stem, landscape = TRUE, size = 7) {
  ft <- flextable::flextable(as.data.frame(df)) |> flextable::font(part = "all", fontname = "Arial") |>
    flextable::fontsize(part = "all", size = size) |> flextable::bold(part = "header") |>
    flextable::valign(valign = "top", part = "body") |> flextable::padding(part = "all", padding = 1.5) |> flextable::autofit()
  doc <- officer::read_docx()
  if (landscape) doc <- officer::body_set_default_section(doc, officer::prop_section(
    page_size = officer::page_size(orient = "landscape"), page_margins = officer::page_mar(top = 0.5, bottom = 0.5, left = 0.5, right = 0.5)))
  doc <- doc |>
    officer::body_add_fpar(officer::fpar(officer::ftext(title, officer::fp_text(font.family = "Arial", bold = TRUE, font.size = 10)))) |>
    flextable::body_add_flextable(ft) |>
    officer::body_add_fpar(officer::fpar(officer::ftext(note, officer::fp_text(font.family = "Arial", font.size = 8))))
  print(doc, target = file.path(stab_dir, paste0(stem, ".docx")))
}
models_text <- paste0(
  "Marginal absolute risks were estimated by g-computation (marginal standardisation) from outcome-specific penalised ",
  "logistic generalised additive models including the eight mutually exclusive profiles, sex, notification year and state of ",
  "residence (random effect). The hospitalisation model included a common smooth function of age (years) plus penalised ",
  "profile-specific age deviations; the mortality model included a common smooth function of log(1 + age) without ",
  "profile-by-age interaction. Every case in the outcome cohort was assigned each profile with their observed exact age, sex, ",
  "notification year and state, and predicted risks were averaged. ")
cohort_text <- paste0(
  "Hospitalisation: 776,072 confirmed cases with recorded hospitalisation status (25,363 SINAN-recorded hospitalisations, no ",
  "time restriction). Death: 983,946 confirmed cases with a resolved SINAN outcome (1,033 SINAN-recorded chikungunya-attributed ",
  "deaths within 84 days of symptom onset; 16 chikungunya-attributed deaths more than 84 days after onset are non-events). ",
  "Recorded deaths reflect surveillance ascertainment, not mortality established through complete active follow-up. ")

## ---- Inputs ----
risks <- rd("estimates", "overall_marginal_risks.csv"); rrs <- rd("estimates", "overall_marginal_RR_RD.csv")
overall <- dplyr::inner_join(risks, dplyr::select(rrs, model_id, core_profile, rr, rr_lower, rr_upper, rd_vs_none_pp,
                                                  rd_vs_none_lower_pp, rd_vs_none_upper_pp), by = c("model_id", "core_profile"))
age_est <- rd("estimates", "age_specific_marginal_estimates.csv")
con <- rd("estimates", "within_count_marginal_RDs.csv")
sens <- rd("sensitivity", "sensitivity_overall_estimates.csv"); sreg <- rd("sensitivity", "sensitivity_model_registry.csv")
add_check("0 inputs", "Overall rows (2 models x 8 profiles)", 16, nrow(overall))
add_check("0 inputs", "Age-specific rows (2 models x 7 groups x 8 profiles)", 112, nrow(age_est))
add_check("0 inputs", "Within-count RR CIs are non-degenerate (corrected file)", 12, sum(con$rr_upper > con$rr_lower))

## ============================================================
## Figure 1
## ============================================================
log77("Figure 1")
dp <- c(hospitalisation_H2 = 2, mortality_H0_84d = 3)            # full precision (ST1)
f1_scale <- c(hospitalisation_H2 = 100, mortality_H0_84d = 10000)  # Figure 1: % / per 10,000
fig1_data <- overall |>
  dplyr::mutate(outcome = ids[model_id], k = dp[model_id],
                count = factor(profile_count[core_profile], levels = 0:3),
                count_label = factor(ifelse(count == "0", "", count_labels[as.character(count)]), levels = c("", count_labels[-1])),
                profile_label = factor(profile_display[core_profile], levels = rev(profile_display)),
                sparse = n_events < min_events, reference = core_profile == "None",
                ## Figure 1 shows one decimal place. Death risks and RDs are expressed per
                ## 10,000 cases (one decimal of a percentage would collapse them to 0.1);
                ## hospitalisation in % and percentage points. ST1 keeps full precision (*_full).
                sc = f1_scale[model_id],
                risk_text = ci_txt(sc * risk, sc * risk_lower, sc * risk_upper, 1),
                rr_text = ifelse(reference, "1 (reference)", ci_txt(rr, rr_lower, rr_upper, 1)),
                rd_text = ifelse(reference, "0 (reference)", minus(ci_txt(rd_vs_none_pp * sc / 100, rd_vs_none_lower_pp * sc / 100,
                                                                          rd_vs_none_upper_pp * sc / 100, 1))),
                risk_text_full = ci_txt(100 * risk, 100 * risk_lower, 100 * risk_upper, k),
                rr_text_full = ifelse(reference, "1 (reference)", ci_txt(rr, rr_lower, rr_upper, 2)),
                rd_text_full = ifelse(reference, "0 (reference)", minus(ci_txt(rd_vs_none_pp, rd_vs_none_lower_pp, rd_vs_none_upper_pp, k))))
add_check("Figure 1", "Sparse (< 10 events) profiles", "mortality_H0_84d DM+CKD",
          paste(fig1_data$model_id[fig1_data$sparse], fig1_data$core_profile[fig1_data$sparse]))
widen_log <- function(old, lo, hi) c(if (min(lo) < old[1]) min(lo) * 0.92 else old[1], if (max(hi) > old[2]) max(hi) * 1.08 else old[2])
forest_panel <- function(o, title, breaks, limits) {
  d <- dplyr::filter(fig1_data, model_id == o)
  stopifnot(min(d$rr_lower) >= limits[1], max(d$rr_upper) <= limits[2])
  ggplot(d, aes(y = profile_label)) +
    geom_vline(xintercept = 1, linewidth = 0.3, colour = ink_muted) +
    geom_linerange(data = dplyr::filter(d, !reference), aes(xmin = rr_lower, xmax = rr_upper, colour = count), linewidth = 0.75) +
    geom_point(aes(x = rr, colour = count, fill = ifelse(sparse, "white", as.character(count))), shape = 21, size = 2.8, stroke = 0.75) +
    facet_grid(count_label ~ ., scales = "free_y", space = "free_y", switch = "y") +
    scale_x_log10(breaks = breaks, labels = as.character(breaks), limits = limits, expand = expansion(mult = c(0.03, 0.03))) +
    scale_colour_manual(values = count_colours, guide = "none") +
    scale_fill_manual(values = c(count_colours, white = "white"), guide = "none") +
    labs(title = title, x = "Marginal risk ratio vs None (log scale)", y = NULL) +
    theme_rev(10.5) +
    theme(strip.placement = "outside",
          strip.text.y.left = element_text(angle = 0, hjust = 1, face = "plain", colour = ink_muted, size = 9.2),
          axis.text.y = element_text(colour = ink, size = 10.2), axis.ticks.y = element_blank(), axis.line.y = element_blank(),
          panel.spacing.y = unit(1.6, "mm"), plot.margin = margin(4, 2, 4, 4))
}
table_panel <- function(o) {
  d <- dplyr::filter(fig1_data, model_id == o)
  hdr <- if (o == "hospitalisation_H2") c("Marginal absolute\nrisk, % (95% CI)", "Marginal RR\n(95% CI)", "Marginal RD, pp\n(95% CI)") else
    c("Marginal absolute\nrisk per 10,000\n(95% CI)", "Marginal RR\n(95% CI)", "Marginal RD\nper 10,000\n(95% CI)")
  long <- dplyr::bind_rows(dplyr::transmute(d, profile_label, count_label, col = 1, text = risk_text, sparse),
                           dplyr::transmute(d, profile_label, count_label, col = 2, text = rr_text, sparse),
                           dplyr::transmute(d, profile_label, count_label, col = 3, text = rd_text, sparse))
  ggplot(long, aes(x = col, y = profile_label, label = text)) +
    geom_text(aes(colour = ifelse(sparse, "muted", "ink")), hjust = 0, size = 3.25, family = "Arial") +
    facet_grid(count_label ~ ., scales = "free_y", space = "free_y") +
    scale_colour_manual(values = c(ink = ink, muted = ink_muted), guide = "none") +
    scale_x_continuous(limits = c(1, 4), breaks = 1:3, position = "top", expand = c(0, 0),
                       labels = hdr) +
    labs(title = " ", x = NULL, y = NULL) + theme_rev(10.5) +
    theme(axis.line = element_blank(), axis.ticks = element_blank(), axis.text.y = element_blank(),
          axis.text.x.top = element_text(hjust = 0, vjust = 0, colour = ink_soft, size = 9.2, face = "bold", lineheight = 0.95),
          panel.grid.major.x = element_blank(), strip.text.y = element_blank(), panel.spacing.y = unit(1.6, "mm"),
          plot.margin = margin(4, 4, 4, 2))
}
h1 <- dplyr::filter(fig1_data, model_id == "hospitalisation_H2"); m1 <- dplyr::filter(fig1_data, model_id == "mortality_H0_84d")
lim_h1 <- widen_log(c(0.95, 5.6), h1$rr_lower, h1$rr_upper); lim_m1 <- widen_log(c(0.95, 27), m1$rr_lower, m1$rr_upper)
brk_h1 <- c(1, 1.5, 2, 3, 5, 7, 10); brk_h1 <- brk_h1[brk_h1 <= lim_h1[2]]
brk_m1 <- c(1, 2, 5, 10, 20, 50); brk_m1 <- brk_m1[brk_m1 <= lim_m1[2]]
## Column widths are set on each row (a layout on the outer stack does not reach the nested rows).
fig1 <- ((forest_panel("hospitalisation_H2", "A  Hospitalisation", brk_h1, lim_h1) | table_panel("hospitalisation_H2")) +
           patchwork::plot_layout(widths = c(1, 1.35))) /
  ((forest_panel("mortality_H0_84d", "B  Chikungunya-attributed death within 84 days", brk_m1, lim_m1) | table_panel("mortality_H0_84d")) +
     patchwork::plot_layout(widths = c(1, 1.35)))
save_figure(fig1, "Figure1_Marginal_Risk_RR_RD_FINAL", width = main_w, height = fig1_h, dir = fig_dir, formats = c("pdf", "png"))
f1_plot <- fig1_data |> dplyr::transmute(outcome, model_id, core_profile, n_cases, n_events, sparse_lt10_events = sparse,
  marginal_risk = risk, marginal_risk_lower = risk_lower, marginal_risk_upper = risk_upper, marginal_rr = rr, marginal_rr_lower = rr_lower,
  marginal_rr_upper = rr_upper, marginal_rd_pp = rd_vs_none_pp, marginal_rd_lower_pp = rd_vs_none_lower_pp,
  marginal_rd_upper_pp = rd_vs_none_upper_pp, display_unit_risk_rd = ifelse(model_id == "hospitalisation_H2", "% and percentage points", "per 10,000 cases"),
  displayed_risk = risk_text, displayed_rr = rr_text, displayed_rd = rd_text)
readr::write_csv(f1_plot, file.path(fig_dir, "Figure1_FINAL_plotted_values.csv"))
sp1 <- dplyr::filter(fig1_data, sparse)
write_legend("Figure 1. Marginal absolute risks, marginal risk ratios and marginal risk differences of hospitalisation and chikungunya-attributed death within 84 days by multimorbidity profile",
  paste0("Points show marginal risk ratios (RR) for each profile relative to cases with none of the three conditions (None), among confirmed ",
         "chikungunya cases in Brazil, 2017–2025: (A) hospitalisation; (B) SINAN-recorded chikungunya-attributed death within 84 days of ",
         "symptom onset. ", cohort_text, "Profiles are mutually exclusive combinations of diabetes mellitus (DM), hypertension (HTN) and ",
         "chronic kidney disease (CKD), grouped by number of conditions. ", models_text,
         "The columns give the marginal absolute risk, the marginal RR and the marginal risk difference (RD) versus None, each with its 95% ",
         "confidence interval (CI), rounded to one decimal place; for hospitalisation, risks are percentages and RDs percentage points, and ",
         "for death both are expressed per 10,000 cases. Horizontal bars are the RR 95% CIs. Unrounded values are in Supplementary Table ST1. ",
         "CIs are 2.5th and 97.5th percentiles over ",
         "4,000 parametric draws of the model coefficients, with all profiles evaluated on the same draws. ",
         if (nrow(sp1)) paste0("Open markers and grey text denote profiles with fewer than 10 outcome events (",
                               paste0(profile_display[sp1$core_profile], ", ", sp1$n_events, " deaths", collapse = "; "),
                               "); these estimates rest heavily on the model structure. ") else "",
         "Observed cases and events by profile are given in Supplementary Table ST1. Horizontal axes are logarithmic and differ between panels."),
  "Figure1_FINAL")

## ============================================================
## Figure 2
## ============================================================
log77("Figure 2")
fig2_in <- age_est |>
  dplyr::rename(marginal_risk_pct = std_risk_pct, marginal_risk_lower_pct = std_risk_lower_pct, marginal_risk_upper_pct = std_risk_upper_pct)
add_check("Figure 2", "Display flag = (None or >= 10 events and >= 10 non-events) and not an infant comorbidity profile", TRUE,
          identical(fig2_in$displayed_in_figure2,
                    (fig2_in$core_profile == "None" | (fig2_in$n_events >= min_events & fig2_in$n_nonevents >= min_events)) &
                      !(fig2_in$age_group == "<1" & fig2_in$core_profile != "None")))
pal <- profile_colours
shp <- c("None" = 21, "DM" = 24, "HTN" = 22, "CKD" = 23, "DM+HTN" = 25, "DM+CKD" = 4, "HTN+CKD" = 23, "DM+HTN+CKD" = 22)
solid <- c("None" = TRUE, "DM" = FALSE, "HTN" = FALSE, "CKD" = FALSE, "DM+HTN" = FALSE, "DM+CKD" = FALSE, "HTN+CKD" = TRUE, "DM+HTN+CKD" = TRUE)
fills <- ifelse(solid, pal, "white")
st <- list(line_w = 0.55, line_alpha = 0.45, ci_w = 0.6, ci_alpha = 0.8, pt = 2.5, stroke = 0.75)
single <- c("None", "DM", "HTN", "CKD"); multi <- c("None", "DM+HTN", "DM+CKD", "HTN+CKD", "DM+HTN+CKD")
prep <- function(d, profs, panel, step) {
  off <- setNames((seq_along(profs) - (length(profs) + 1) / 2) * step, profs)
  d |> dplyr::filter(core_profile %in% profs, displayed_in_figure2) |>
    dplyr::mutate(panel = panel, age_idx = match(age_group, lv), core_profile = factor(core_profile, levels = core_profile_levels)) |>
    dplyr::arrange(core_profile, age_idx) |> dplyr::group_by(core_profile) |>
    dplyr::mutate(run = cumsum(c(1, diff(age_idx) != 1))) |> dplyr::ungroup() |>
    dplyr::mutate(x = age_idx + off[as.character(core_profile)])
}
hh <- dplyr::filter(fig2_in, model_id == "hospitalisation_H2"); mm <- dplyr::filter(fig2_in, model_id == "mortality_H0_84d")
pA <- prep(hh, single, "A", 0.15); pB <- prep(hh, multi, "B", 0.13); pC <- prep(mm, core_profile_levels, "C", 0.075)
nice <- c(0.01, 0.02, 0.05, 0.1, 0.2, 0.5, 1, 2, 5, 10, 20, 50, 100)
log_lim <- function(lo, hi) { l <- min(lo) / 1.08; snap <- max(nice[nice <= l]); c(if (l / snap <= 1.35) snap else min(lo) / 1.12, max(hi) * 1.12) }
hAB <- dplyr::bind_rows(pA, pB)
lim_h <- log_lim(hAB$marginal_risk_lower_pct, hAB$marginal_risk_upper_pct); lim_m <- log_lim(pC$marginal_risk_lower_pct, pC$marginal_risk_upper_pct)
brk_h <- nice[nice >= lim_h[1] & nice <= lim_h[2]]; brk_m <- nice[nice >= lim_m[1] & nice <= lim_m[2]]
lab_pct <- function(x) paste0(format(x, drop0trailing = TRUE, scientific = FALSE, trim = TRUE), "%")
risk_panel <- function(pd, limits, breaks, tag, title) {
  stopifnot(min(pd$marginal_risk_lower_pct) >= limits[1], max(pd$marginal_risk_upper_pct) <= limits[2])
  ggplot(pd, aes(x = x, y = marginal_risk_pct, colour = core_profile, shape = core_profile, fill = core_profile)) +
    geom_line(aes(group = interaction(core_profile, run)), linewidth = st$line_w, alpha = st$line_alpha, show.legend = TRUE) +
    geom_linerange(aes(ymin = marginal_risk_lower_pct, ymax = marginal_risk_upper_pct), linewidth = st$ci_w, alpha = st$ci_alpha,
                   show.legend = TRUE) +
    geom_point(size = st$pt, stroke = st$stroke, show.legend = TRUE) +
    scale_x_continuous(breaks = seq_along(lv), labels = unname(age_display[lv]), limits = c(0.5, length(lv) + 0.5), expand = c(0, 0)) +
    scale_y_log10(breaks = breaks, limits = limits, labels = lab_pct) +
    scale_colour_manual(values = pal, labels = profile_display, limits = core_profile_levels, drop = FALSE, name = "Multimorbidity profile") +
    scale_shape_manual(values = shp, labels = profile_display, limits = core_profile_levels, drop = FALSE, name = "Multimorbidity profile") +
    scale_fill_manual(values = fills, labels = profile_display, limits = core_profile_levels, drop = FALSE, name = "Multimorbidity profile") +
    labs(tag = tag, title = title, x = "Age group (years)", y = "Marginal absolute risk\n(%, log scale)") +
    theme_rev(base_size = 10.5) +
    theme(axis.text.x = element_text(size = 10, colour = ink, margin = margin(t = 2)), panel.grid.major.x = element_blank(),
          panel.grid.major.y = element_line(linewidth = 0.25, colour = "#E6E6E6"))
}
gA <- risk_panel(pA, lim_h, brk_h, "A", "Hospitalisation: None and single conditions")
gB <- risk_panel(pB, lim_h, brk_h, "B", "Hospitalisation: None and multimorbidity")
gC <- risk_panel(pC, lim_m, brk_m, "C", "Chikungunya-attributed death within 84 days: all profiles")
fig2 <- ((gA | gB) / gC) + plot_layout(heights = c(1, 1.05), guides = "collect") &
  theme(plot.title = element_text(face = "bold", size = 11, colour = ink, margin = margin(b = 4)), plot.title.position = "plot",
        plot.tag.position = "topleft", plot.tag = element_text(face = "bold", size = 14, colour = ink, margin = margin(r = 2)),
        legend.position = "bottom", legend.justification = "center",
        legend.title = element_text(size = 10, face = "bold", colour = ink, margin = margin(r = 8)),
        legend.text = element_text(size = 9.8, margin = margin(r = 8)), legend.key.size = unit(5, "mm"), plot.margin = margin(5, 7, 3, 5)) &
  guides(colour = guide_legend(nrow = 2, byrow = TRUE, override.aes = list(linewidth = 0.45)),
         shape = guide_legend(nrow = 2, byrow = TRUE), fill = guide_legend(nrow = 2, byrow = TRUE))
save_figure(fig2, "Figure2_Age_Specific_Marginal_Absolute_Risk_FINAL", width = main_w, height = fig2_h, dir = fig_dir, formats = c("pdf", "png"))
bA <- ggplot_build(gA); bB <- ggplot_build(gB); bC <- ggplot_build(gC)
add_check("Figure 2", "Points drawn = displayed cells (A, B, C)", paste(nrow(pA), nrow(pB), nrow(pC), sep = ","),
          paste(nrow(bA$data[[3]]), nrow(bB$data[[3]]), nrow(bC$data[[3]]), sep = ","))
add_check("Figure 2", "Panels A and B: identical y range, y breaks and x range", TRUE,
          identical(bA$layout$panel_params[[1]]$y.range, bB$layout$panel_params[[1]]$y.range) &&
            identical(bA$layout$panel_params[[1]]$y$breaks, bB$layout$panel_params[[1]]$y$breaks) &&
            identical(bA$layout$panel_params[[1]]$x.range, bB$layout$panel_params[[1]]$x.range))
nA <- dplyr::filter(pA, core_profile == "None"); nB <- dplyr::filter(pB, core_profile == "None")
add_check("Figure 2", "None estimates identical in A and B; None shown in all 7 age groups of A, B and C", TRUE,
          identical(nA[, c("age_group", "marginal_risk_pct", "marginal_risk_lower_pct", "marginal_risk_upper_pct")],
                    nB[, c("age_group", "marginal_risk_pct", "marginal_risk_lower_pct", "marginal_risk_upper_pct")]) &&
            nrow(nA) == 7 && sum(pC$core_profile == "None") == 7)
add_check("Figure 2", "Only None displayed at < 1 year (A, B, C)", TRUE,
          all(dplyr::bind_rows(pA, pB, pC)$core_profile[dplyr::bind_rows(pA, pB, pC)$age_group == "<1"] == "None"))
add_check("Figure 2", "Lines join adjacent displayed age groups only", TRUE,
          all(vapply(list(bA, bB, bC), function(b) { l <- b$data[[1]]; all(tapply(round(l$x), l$group, function(z) all(diff(sort(z)) == 1))) }, logical(1))))
f2_plot <- dplyr::bind_rows(pA, pB, pC) |>
  dplyr::transmute(panel, model_id, age_group, core_profile = as.character(core_profile), n_cases, n_events, n_nonevents,
                   marginal_risk_pct, marginal_risk_lower_pct, marginal_risk_upper_pct, line_segment = run)
readr::write_csv(f2_plot, file.path(fig_dir, "Figure2_FINAL_plotted_values.csv"))
readr::write_csv(fig2_in |> dplyr::filter(!displayed_in_figure2) |>
                   dplyr::select(model_id, age_group, core_profile, n_cases, n_events, n_nonevents, support_category, display_note),
                 file.path(fig_dir, "Figure2_FINAL_cells_not_displayed.csv"))
never <- setdiff(core_profile_levels, unique(as.character(f2_plot$core_profile)))
write_legend("Figure 2. Age-specific marginal absolute risks of hospitalisation and chikungunya-attributed death within 84 days by multimorbidity profile",
  paste0("Marginal absolute risk (%) by age group of (A) hospitalisation for None and single-condition profiles (DM, HTN, CKD); (B) hospitalisation ",
         "for None and the four multimorbidity profiles; (C) SINAN-recorded chikungunya-attributed death within 84 days of symptom onset, all ",
         "profiles. ", cohort_text, "Age groups are <1, 1–4, 5–14, 15–39, 40–59, 60–74 and ≥75 years. ", models_text,
         "Age-specific estimates were obtained by g-computation within each age group, standardised to the observed joint distribution ",
         "of exact age, sex, notification year and state of residence of the cases in that group. Error bars are 95% confidence intervals ",
         "from 4,000 parametric draws of the model coefficients (the draws used for Figure 1). Panels A and B share the same logarithmic ",
         "vertical axis and show the same None estimates; Panel C has its own logarithmic axis. None is shown in every age group; other ",
         "age × profile cells are shown only with at least 10 events and at least 10 non-events",
         if (length(never)) paste0(" (", paste(profile_display[never], collapse = ", "), " did not meet this criterion in any age group for either outcome)") else "",
         ". At <1 year only None is shown, for both outcomes and irrespective of event counts: recorded diabetes, hypertension and ",
         "chronic kidney disease in infants are implausibly frequent in the first months of life and may reflect recording of maternal ",
         "conditions or anomalies in age coding (possible explanations that cannot be verified in SINAN), so infant profile contrasts have ",
         "limited interpretability. Infants are included in model fitting and in all overall estimates. Lines connect estimates in adjacent ",
         "displayed age groups only. Estimates, observed cases and events for all age × profile cells, including those not displayed, are ",
         "in Supplementary Table ST2."), "Figure2_FINAL")

## ============================================================
## Figure 3
## ============================================================
log77("Figure 3")
rows <- tibble::tribble(~profile_a, ~profile_b, ~group, ~y,
  NA, NA, "One condition", 8, "DM", "HTN", "One condition", 7, "CKD", "HTN", "One condition", 6, "CKD", "DM", "One condition", 5,
  NA, NA, "Two conditions", 3.4, "DM+CKD", "DM+HTN", "Two conditions", 2.4, "HTN+CKD", "DM+HTN", "Two conditions", 1.4,
  "HTN+CKD", "DM+CKD", "Two conditions", 0.4)
contrast_rows <- dplyr::filter(rows, !is.na(profile_a))
d3 <- con |> dplyr::mutate(outcome = ifelse(model_id == "hospitalisation_H2", "hosp", "death")) |>
  dplyr::inner_join(contrast_rows, by = c("profile_a", "profile_b", "group"))
rk <- dplyr::transmute(overall, model_id, core_profile, risk_pct = 100 * risk)
chk3 <- d3 |> dplyr::left_join(dplyr::rename(rk, profile_a = core_profile, ra = risk_pct), by = c("model_id", "profile_a")) |>
  dplyr::left_join(dplyr::rename(rk, profile_b = core_profile, rb = risk_pct), by = c("model_id", "profile_b"))
add_check("Figure 3", "RD = difference of Figure 1 marginal absolute risks (pp, < 1e-10)", TRUE, lt(max(abs(chk3$rd_pp - (chk3$ra - chk3$rb))), 1e-10))
## Displayed to one decimal place: hospitalisation RDs in percentage points, death RDs
## per 10,000 cases (pp x 100), matching Figure 1. ST3 keeps unrounded pp values.
f3_scale <- c(hosp = 1, death = 100)
d3 <- d3 |> dplyr::mutate(sc = f3_scale[outcome], k = 1,
                          rd_plot = rd_pp * sc, lo_plot = rd_lower_pp * sc, hi_plot = rd_upper_pp * sc,
                          rd_text_ascii = paste0(fmt(rd_plot, k), " (", fmt(lo_plot, k), " to ", fmt(hi_plot, k), ")"),
                          rd_text = minus(rd_text_ascii))
y_lim <- c(-0.25, 8.6); blue <- "#1F4E89"; grey_sparse <- "#9A9A9A"
labc <- function(a, b) paste0(gsub("+", " + ", a, fixed = TRUE), " vs ", gsub("+", " + ", b, fixed = TRUE))
heading_rows <- dplyr::filter(rows, is.na(profile_a)); label_rows <- contrast_rows |> dplyr::mutate(label = labc(profile_a, profile_b))
base_theme <- function() theme_void(base_family = "Arial") +
  theme(plot.title = element_text(face = "bold", size = 11, colour = ink, hjust = 0, margin = margin(b = 4)), plot.title.position = "plot",
        plot.background = element_rect(fill = "white", colour = NA))
p_labels <- ggplot() +
  geom_text(data = heading_rows, aes(x = 0, y = y, label = group), hjust = 0, size = 3.7, fontface = "bold", colour = ink_soft, family = "Arial") +
  geom_text(data = label_rows, aes(x = 0.06, y = y, label = label), hjust = 0, size = 3.7, colour = ink, family = "Arial") +
  scale_x_continuous(limits = c(0, 1), expand = c(0, 0)) + scale_y_continuous(limits = y_lim, expand = c(0, 0)) +
  labs(title = "Profile comparison") + base_theme() + theme(plot.margin = margin(6, 0, 6, 6))
nice_limits <- function(lo, hi, step, old) c(min(old[1], floor(lo / step) * step), max(old[2], ceiling(hi / step) * step))
outcome_panel <- function(o, title, limits, breaks, header, xlab) {
  text_x <- limits[2] + 0.057 * diff(limits)
  pd <- dplyr::filter(d3, outcome == o) |> dplyr::mutate(col = ifelse(sparse, grey_sparse, blue), fill = ifelse(sparse, "white", blue))
  stopifnot(min(pd$lo_plot) >= limits[1], max(pd$hi_plot) <= limits[2])
  ggplot(pd, aes(y = y)) +
    geom_vline(xintercept = breaks, linewidth = 0.2, colour = "#EBEBEB") + geom_vline(xintercept = 0, linewidth = 0.4, colour = "#7A7A7A") +
    geom_segment(aes(x = lo_plot, xend = hi_plot, yend = y, colour = col), linewidth = 0.7) +
    geom_point(aes(x = rd_plot, colour = col, fill = fill), shape = 21, size = 2.6, stroke = 0.75) +
    geom_text(aes(x = text_x, label = rd_text, colour = col), hjust = 0, size = 3.5, family = "Arial") +
    annotate("text", x = text_x, y = heading_rows$y[1], label = header, hjust = 0, size = 3.5, fontface = "bold",
             colour = ink_soft, family = "Arial") +
    scale_colour_identity() + scale_fill_identity() +
    scale_x_continuous(breaks = breaks, labels = function(x) minus(format(x, trim = TRUE, drop0trailing = TRUE))) +
    scale_y_continuous(expand = c(0, 0)) + coord_cartesian(xlim = limits, ylim = y_lim, expand = FALSE, clip = "off") +
    labs(title = title, x = xlab, y = NULL) + base_theme() +
    theme(axis.line.x = element_line(linewidth = 0.3, colour = "#333333"), axis.ticks.x = element_line(linewidth = 0.3, colour = "#333333"),
          axis.ticks.length.x = unit(1.2, "mm"), axis.text.x = element_text(size = 9.5, colour = "#333333", margin = margin(t = 2)),
          axis.title.x = element_text(size = 10, colour = ink, margin = margin(t = 4), lineheight = 1.05), plot.margin = margin(6, 132, 6, 4))
}
dh <- dplyr::filter(d3, outcome == "hosp"); dm <- dplyr::filter(d3, outcome == "death")
lim_h3 <- nice_limits(min(dh$lo_plot), max(dh$hi_plot), 2, c(-4, 10)); lim_m3 <- nice_limits(min(dm$lo_plot), max(dm$hi_plot), 50, c(-100, 150))
fig3 <- (p_labels | outcome_panel("hosp", "Hospitalisation", lim_h3, seq(lim_h3[1], lim_h3[2], 2), "RD, pp (95% CI)",
                                  "Marginal risk difference\n(percentage points)") |
           outcome_panel("death", "Chikungunya-attributed death within 84 days", lim_m3, seq(lim_m3[1], lim_m3[2], 50),
                         "RD per 10,000 (95% CI)", "Marginal risk difference\n(per 10,000 cases)")) +
  patchwork::plot_layout(widths = c(1, 1, 1))
save_figure(fig3, "Figure3_Within_Count_Marginal_RD_FINAL", width = main_w, height = fig3_h, dir = fig_dir, formats = c("pdf", "png"))
readr::write_csv(d3 |> dplyr::transmute(outcome = ids[model_id], model_id, group, comparison = labc(profile_a, profile_b), profile_a, profile_b,
                                        risk_a_pct, risk_b_pct, rd_pp, rd_lower_pp, rd_upper_pp, rd_lower_simult_pp, rd_upper_simult_pp,
                                        rr, rr_lower, rr_upper, n_events_a, n_events_b, sparse,
                                        display_unit = ifelse(outcome == "death", "per 10,000 cases", "percentage points"),
                                        displayed_text = rd_text_ascii),
                 file.path(fig_dir, "Figure3_FINAL_plotted_values.csv"))
dmh <- dplyr::filter(d3, outcome == "death", profile_a == "DM", profile_b == "HTN")
sp3 <- dplyr::filter(d3, sparse)
write_legend("Figure 3. Within-count marginal risk differences in hospitalisation and chikungunya-attributed death within 84 days",
  paste0("Points show marginal risk differences (RD) between pairs of profiles with the same number of conditions: among ",
         "single-condition profiles, DM vs HTN, CKD vs HTN and CKD vs DM; among two-condition profiles, DM + CKD vs DM + HTN, HTN + CKD vs DM + HTN ",
         "and HTN + CKD vs DM + CKD. RD is the marginal absolute risk of the first-listed profile minus that of the second, so positive values ",
         "indicate higher risk in the first-listed profile; every RD equals the difference between the corresponding marginal absolute risks in ",
         "Figure 1. ", cohort_text, models_text,
         "RDs are in percentage points for hospitalisation and per 10,000 cases for death, rounded to one decimal place (unrounded values in ",
         "Supplementary Table ST3). Horizontal bars are pointwise 95% confidence intervals from 4,000 draws of the model coefficients, with both risks of a contrast ",
         "computed from the same draw; they are not adjusted for multiple comparisons. Bonferroni-simultaneous intervals (six contrasts per ",
         "outcome) and marginal risk ratios with 95% CIs are given in Supplementary Table ST3. For death, the DM vs HTN pointwise interval ",
         sprintf("(%s to %s per 10,000) excludes 0 but the simultaneous interval (%s to %s per 10,000) includes 0, so no multiplicity-adjusted difference is claimed. ",
                 fmt(100 * dmh$rd_lower_pp, 1), fmt(100 * dmh$rd_upper_pp, 1), minus(fmt(100 * dmh$rd_lower_simult_pp, 1)), fmt(100 * dmh$rd_upper_simult_pp, 1)),
         if (nrow(sp3)) paste0("Open grey markers indicate contrasts involving a profile with fewer than 10 outcome events (",
                               paste(unique(paste0(ids[sp3$model_id], ": ", labc(sp3$profile_a, sp3$profile_b))), collapse = "; "), "). ") else "",
         "DM, diabetes mellitus; HTN, hypertension; CKD, chronic kidney disease."), "Figure3_FINAL")

## ============================================================
## Supplementary tables
## ============================================================
log77("supplementary tables")
wilson <- function(k, n, z = stats::qnorm(0.975)) { p <- k / n; den <- 1 + z^2 / n; ctr <- (p + z^2 / (2 * n)) / den
  half <- z * sqrt(p * (1 - p) / n + z^2 / (4 * n^2)) / den; cbind(lo = 100 * pmax(0, ctr - half), hi = 100 * pmin(1, ctr + half)) }
## ST1 overall marginal estimates with observed counts (replaces Table 2).
st1 <- fig1_data |> dplyr::mutate(crude = 100 * n_events / n_cases, clo = wilson(n_events, n_cases)[, "lo"], chi = wilson(n_events, n_cases)[, "hi"]) |>
  dplyr::arrange(factor(model_id, levels = names(ids)), factor(core_profile, levels = core_profile_levels)) |>
  dplyr::transmute(outcome, core_profile, profile = profile_display[core_profile], cases = n_cases, events = n_events,
                   non_events = n_cases - n_events, sparse_lt10_events = sparse, crude_risk_pct = crude, crude_risk_lower_pct = clo,
                   crude_risk_upper_pct = chi, marginal_absolute_risk_pct = 100 * risk, marginal_absolute_risk_lower_pct = 100 * risk_lower,
                   marginal_absolute_risk_upper_pct = 100 * risk_upper, marginal_rr = rr, marginal_rr_lower = rr_lower, marginal_rr_upper = rr_upper,
                   marginal_rd_pp = rd_vs_none_pp, marginal_rd_lower_pp = rd_vs_none_lower_pp, marginal_rd_upper_pp = rd_vs_none_upper_pp,
                   crude_text = ci_txt(crude, clo, chi, dp[model_id]), risk_text = risk_text_full, rr_text = rr_text_full,
                   rd_text = rd_text_full)
readr::write_csv(st1, file.path(stab_dir, "ST1_Overall_Marginal_Estimates_and_Observed_Counts.csv"))
write_table_docx(dplyr::transmute(st1, Outcome = outcome, Profile = profile, Cases = fmt_int(cases), Events = fmt_int(events),
                                  `Non-events` = fmt_int(non_events), `Crude risk, % (95% CI)` = crude_text,
                                  `Marginal absolute risk, % (95% CI)` = risk_text, `Marginal RR (95% CI)` = rr_text,
                                  `Marginal RD, pp (95% CI)` = rd_text),
  "Supplementary Table ST1. Observed counts, crude risks and marginal absolute risks, risk ratios and risk differences by multimorbidity profile",
  paste0(cohort_text, models_text, "Crude risks are observed proportions with Wilson 95% CIs; marginal estimates have 95% CIs from 4,000 ",
         "coefficient draws. RR and RD compare each profile with None. Profiles with fewer than 10 events: ",
         paste(paste(st1$outcome[st1$sparse_lt10_events], st1$profile[st1$sparse_lt10_events]), collapse = "; "), "."),
  "ST1_Overall_Marginal_Estimates_and_Observed_Counts")
## ST2 complete age-specific estimates.
st2 <- age_est |> dplyr::mutate(outcome = ids[model_id], crude_risk_pct = 100 * n_events / n_cases,
                                crude_lo = wilson(n_events, n_cases)[, "lo"], crude_hi = wilson(n_events, n_cases)[, "hi"],
                                age_group = factor(age_group, levels = lv), core_profile = factor(core_profile, levels = core_profile_levels)) |>
  dplyr::arrange(factor(model_id, levels = names(ids)), age_group, core_profile) |>
  dplyr::mutate(age_group = as.character(age_group), core_profile = as.character(core_profile)) |>
  dplyr::select(outcome, model_id, age_group, core_profile, n_cases, n_events, n_nonevents, support_category, crude_risk_pct, crude_lo, crude_hi,
                marginal_absolute_risk_pct = std_risk_pct, marginal_absolute_risk_lower_pct = std_risk_lower_pct,
                marginal_absolute_risk_upper_pct = std_risk_upper_pct, marginal_rr = rr, marginal_rr_lower = rr_lower, marginal_rr_upper = rr_upper,
                marginal_rd_pp = rd_pp, marginal_rd_lower_pp = rd_lower_pp, marginal_rd_upper_pp = rd_upper_pp,
                meets_event_support, infant_comorbidity_profile, displayed_in_figure2, display_note)
readr::write_csv(st2, file.path(stab_dir, "ST2_Age_Specific_Marginal_Estimates_and_Support.csv"))
k2 <- ifelse(st2$model_id == "hospitalisation_H2", 2, 3)
write_table_docx(dplyr::transmute(st2, Outcome = ifelse(model_id == "hospitalisation_H2", "Hospitalisation", "Death ≤84 d"),
                                  Age = age_display[age_group], Profile = profile_display[core_profile], Cases = fmt_int(n_cases),
                                  Events = fmt_int(n_events), Support = sub(" \\(.*", "", support_category),
                                  `Marginal absolute risk, % (95% CI)` = ci_txt(marginal_absolute_risk_pct, marginal_absolute_risk_lower_pct, marginal_absolute_risk_upper_pct, k2),
                                  `Marginal RR (95% CI)` = ifelse(core_profile == "None", "1 (reference)", ci_txt(marginal_rr, marginal_rr_lower, marginal_rr_upper, 2)),
                                  `Marginal RD, pp (95% CI)` = ifelse(core_profile == "None", "0 (reference)", minus(ci_txt(marginal_rd_pp, marginal_rd_lower_pp, marginal_rd_upper_pp, k2))),
                                  `Shown in Figure 2` = ifelse(displayed_in_figure2, "Yes", ifelse(infant_comorbidity_profile, "No (infant flag)", "No (sparse)"))),
  "Supplementary Table ST2. Age-specific marginal absolute risks, risk ratios and risk differences by multimorbidity profile, with empirical support",
  paste0(cohort_text, models_text, "Age-specific estimates are g-computed within each age group. Support: Adequate = at least 10 events and 10 ",
         "non-events; Sparse = 1–9 events; No observed events. Cells that are sparse or have no events are model-based predictions with limited ",
         "empirical support and are not shown in Figure 2. Infant flag: comorbidity-profile estimates at <1 year are retained here but not shown ",
         "in Figure 2, because recorded comorbidity in infants may be inaccurate (possible maternal-condition recording or age-coding anomalies, ",
         "not confirmed); they have limited interpretability."), "ST2_Age_Specific_Marginal_Estimates_and_Support", size = 6)
## ST3 within-count contrasts (corrected RR CIs).
st3 <- con |> dplyr::mutate(outcome = ids[model_id], comparison = labc(profile_a, profile_b)) |>
  dplyr::select(outcome, group, comparison, risk_a_pct, risk_b_pct, rd_pp, rd_lower_pp, rd_upper_pp, rd_lower_simult_pp, rd_upper_simult_pp,
                rr, rr_lower, rr_upper, rr_lower_simult, rr_upper_simult, prop_draws_rd_gt0, n_events_a, n_events_b, sparse)
readr::write_csv(st3, file.path(stab_dir, "ST3_Within_Count_Marginal_Contrasts.csv"))
k3 <- ifelse(grepl("^Hosp", st3$outcome), 2, 3)
write_table_docx(dplyr::transmute(st3, Outcome = ifelse(grepl("^Hosp", outcome), "Hospitalisation", "Death ≤84 d"), Group = group, Comparison = comparison,
                                  `RD, pp (95% CI)` = minus(ci_txt(rd_pp, rd_lower_pp, rd_upper_pp, k3, " to ")),
                                  `RD simultaneous 95% CI` = minus(paste0(fmt(rd_lower_simult_pp, k3), " to ", fmt(rd_upper_simult_pp, k3))),
                                  `RR (95% CI)` = ci_txt(rr, rr_lower, rr_upper, 2), `RR simultaneous 95% CI` = paste0(fmt(rr_lower_simult, 2), "–", fmt(rr_upper_simult, 2)),
                                  `Events (a / b)` = paste(n_events_a, "/", n_events_b)),
  "Supplementary Table ST3. Within-count marginal risk differences and risk ratios",
  paste0("Contrasts between profiles with the same number of conditions (first-listed minus or divided by second-listed). Pointwise 95% ",
         "CIs and Bonferroni-simultaneous 95% CIs (six contrasts per outcome) from 4,000 shared coefficient draws. RR CIs corrected in 2026-12 ",
         "(an implementation error had set them equal to the point estimate; RDs were unaffected). ", models_text),
  "ST3_Within_Count_Marginal_Contrasts")
## ST4 sensitivity analyses (overall RR by model).
model_lab <- c(
  PRIMARY_hospitalisation_H2 = "H2, age (years) - PRIMARY", H_H2_log = "H2, log(1 + age)", H_H2_excl1day = "H2 refit excluding ages coded exactly 1 day",
  PRIMARY_on_hosp_excl1day = "H2 primary, same target (excl. 1-day codes)", H_H2_age1plus = "H2 refit excluding infants (< 1 year)",
  PRIMARY_on_hosp_age1plus = "H2 primary, same target (>= 1 year)",
  PRIMARY_mortality_H0_84d = "84-day, H0 log(1 + age), k = 10 - PRIMARY", M_84d_lin = "84-day, H0 age (years), k = 10",
  M_unr_log = "Unrestricted, H0 log(1 + age), k = 10", M_unr_lin = "Unrestricted, H0 age (years), k = 10 - ORIGINAL ANALYSIS",
  M_unr_log_identical = "Unrestricted endpoint, identical cohort (983,946), log(1 + age)", M_84d_log_k20 = "84-day, log(1 + age), k = 20",
  M_84d_log_fs_global = "84-day, log(1 + age) + profile-specific age deviations (interaction)",
  M_84d_log_fs_original = "84-day, profile-specific log(1 + age) smooths (interaction)",
  M_84d_log_excl1day = "84-day refit excluding ages coded exactly 1 day", PRIMARY_on_d84_excl1day = "84-day primary, same target (excl. 1-day codes)",
  M_84d_log_age1plus = "84-day refit excluding infants (< 1 year)", PRIMARY_on_d84_age1plus = "84-day primary, same target (>= 1 year)")
st4 <- sens |> dplyr::left_join(dplyr::select(sreg, model_id, fit_n, fit_events, target_n, target_events, aic), by = "model_id") |>
  dplyr::mutate(model = model_lab[model_id], outcome_group = ifelse(outcome == "hosp", "Hospitalisation", "Death"),
                rr_text = ifelse(core_profile == "None", "1", ci_txt(rr, rr_lower, rr_upper, 2))) |>
  dplyr::filter(!is.na(model))
add_check("ST4", "Every sensitivity model has a label", 0, sum(is.na(model_lab[unique(sens$model_id)])))
st4_long <- st4 |> dplyr::select(outcome_group, model_id, model, age_scale, target, fit_n, fit_events, target_n, target_events, aic, core_profile,
                                 marginal_risk = risk, rr, rr_lower, rr_upper, rd_vs_none_pp, rr_ratio_vs_comparator, comparator)
readr::write_csv(st4_long, file.path(stab_dir, "ST4_Sensitivity_Analyses_Overall.csv"))
st4_w <- st4 |> dplyr::filter(core_profile != "None") |>
  dplyr::select(outcome_group, model_id, model, fit_n, target_n, aic, core_profile, rr_text) |>
  tidyr::pivot_wider(names_from = core_profile, values_from = rr_text) |>
  dplyr::mutate(ord = match(model_id, names(model_lab))) |> dplyr::arrange(outcome_group, ord) |> dplyr::select(-ord, -model_id)
write_table_docx(dplyr::transmute(st4_w, Outcome = outcome_group, Model = model, `Fitting n` = fmt_int(fit_n), `Target n` = fmt_int(target_n),
                                  AIC = ifelse(grepl("same target", Model), "", formatC(aic, format = "f", digits = 1)),
                                  DM, HTN, CKD, `DM+HTN`, `DM+CKD`, `HTN+CKD`, `DM+HTN+CKD`),
  "Supplementary Table ST4. Sensitivity analyses: overall marginal risk ratios vs None (95% CI)",
  paste0("Each model is standardised to its own target population (Target n). Refits on restricted cohorts are compared with the primary ",
         "model standardised to the same restricted target ('primary, same target'), so that differences reflect the model fit, not the ",
         "population. Primary and the 2 x 2 endpoint x age-scale models, the identical-cohort model and H2 log(1 + age) use 4,000 draws; other ",
         "sensitivity models 1,000. Age-by-profile interaction models improve AIC (by 19–24) but move several profile-specific mortality RRs ",
         "substantially (up to 42%), with very wide intervals for sparse profiles; the primary mortality model has no interaction. The original ",
         "analysis is 'Unrestricted, H0 age (years) - ORIGINAL ANALYSIS'."),
  "ST4_Sensitivity_Analyses_Overall", size = 6)
## ST5 mortality 2 x 2 decomposition.
st5 <- rd("sensitivity", "mortality_2x2_RR_decomposition.csv")
readr::write_csv(st5, file.path(stab_dir, "ST5_Mortality_Endpoint_by_Age_Scale_2x2.csv"))
write_table_docx(st5 |> dplyr::filter(core_profile != "None") |> dplyr::mutate(dplyr::across(where(is.numeric), ~ formatC(.x, format = "f", digits = 2))),
  "Supplementary Table ST5. Mortality: endpoint (84-day vs unrestricted) x age scale (age vs log(1 + age)) - marginal RRs and decomposition (%)",
  "Marginal RRs vs None from four models with 4,000 draws each; effects are percentage changes in RR. The unrestricted x age model is the original analysis.",
  "ST5_Mortality_Endpoint_by_Age_Scale_2x2", size = 6.5)
## ST6 model specifications, diagnostics and calibration.
diag_f <- rd("diagnostics", "2_3b_final_model_diagnostics.csv"); cal_f <- rd("diagnostics", "2_3c_final_model_calibration.csv")
st6 <- diag_f |> dplyr::select(model_id, outcome, formula, age_scale, n, events, converged, aic, total_edf, deviance_explained_pct,
                               smooth_terms, smooth_edf, k_index, k_check_p, reused_or_fitted)
readr::write_csv(st6, file.path(stab_dir, "ST6a_Primary_Model_Specifications_and_Diagnostics.csv"))
readr::write_csv(cal_f, file.path(stab_dir, "ST6b_Primary_Model_Calibration_by_Age_Group_and_Profile.csv"))
write_table_docx(dplyr::transmute(cal_f |> dplyr::filter(by == "Age group"), Model = ids[model_id], `Age group` = age_display[age_group],
                                  Cases = fmt_int(n), Observed = fmt_int(observed), Expected = formatC(expected, format = "f", digits = 1),
                                  `O/E (95% CI)` = ci_txt(o_e_ratio, o_e_lo95, o_e_hi95, 2)),
  "Supplementary Table ST6. Calibration of the primary models by age group",
  paste0("Observed events vs the sum of each case's fitted risk from its own profile and covariates. Hospitalisation: H2 (age in years, validated ",
         "model). Death within 84 days: H0 with s(log(1 + age), k = 10). Full specifications, effective degrees of freedom and k-checks in ",
         "ST6a_Primary_Model_Specifications_and_Diagnostics.csv; calibration by profile in ST6b."), "ST6_Primary_Model_Calibration", landscape = FALSE)
## ST7 infant data quality.
iq <- function(f) readr::read_csv(file.path(pm2_dir, "diagnostics", "infant_data_quality", f), show_col_types = FALSE)
st7 <- iq("C1_core_condition_recording_by_age_band_and_age_code.csv")
readr::write_csv(st7, file.path(stab_dir, "ST7_Infant_Comorbidity_Recording_Quality.csv"))
write_table_docx(st7 |> dplyr::filter(code_class == "All codes" | grepl("days|months", age_band)) |>
                   dplyr::transmute(`Age band` = age_band, `Age code` = code_class, Eligible = fmt_int(n),
                                    `DM n (%)` = paste0(n_dm, " (", formatC(pct_dm, format = "f", digits = 2), ")"),
                                    `HTN n (%)` = paste0(n_htn, " (", formatC(pct_htn, format = "f", digits = 2), ")"),
                                    `CKD n (%)` = paste0(n_ckd, " (", formatC(pct_ckd, format = "f", digits = 2), ")")),
  "Supplementary Table ST7. Recorded diabetes, hypertension and chronic kidney disease by detailed age band and raw age code",
  paste0("Eligible cases (core-3 complete). Counts are records; percentages are prevalence among eligible cases in the band. The raw age code ",
         "'exactly 1 day' (NU_IDADE_N = 2001) is heavily over-represented. Further infant data-quality tables (state, municipality, year, ",
         "confirmation criterion, seven-condition co-recording, missingness, birth-year consistency) are in diagnostics/infant_data_quality/. ",
         "Possible maternal-condition recording or age-coding anomalies are hypotheses, not confirmed errors."),
  "ST7_Infant_Comorbidity_Recording_Quality", landscape = FALSE)

## ============================================================
## Supplementary figures
## ============================================================
log77("supplementary figures")
## SF: age-specific marginal RRs (design of script 64).
rr_forest_fig <- function(d, x_lim, breaks, event_word) {
  sa <- d |> dplyr::filter(core_profile != "None") |>
    dplyr::mutate(age_group = factor(age_group, levels = lv), core_profile = factor(core_profile, levels = core_profile_levels),
                  profile_label = factor(profile_display[as.character(core_profile)], levels = rev(profile_display[-1])),
                  status = dplyr::case_when(age_group == "<1" & n_events >= 1 ~ "infant", meets_event_support ~ "adequate",
                                            n_events >= 1 ~ "sparse", TRUE ~ "none"),
                  lo = pmax(rr_lower, x_lim[1]), hi = pmin(rr_upper, x_lim[2]),
                  col = ifelse(status == "adequate", as.character(core_profile), "muted"))
  ggplot(dplyr::filter(sa, status != "none"), aes(y = profile_label)) +
    geom_vline(xintercept = 1, linewidth = 0.3, colour = ink_muted) +
    geom_segment(aes(x = lo, xend = hi, yend = profile_label, colour = col), linewidth = 0.5) +
    geom_point(aes(x = rr, colour = col, shape = core_profile, fill = ifelse(status == "adequate", as.character(core_profile), "open")),
               size = 1.6, stroke = 0.55) +
    geom_text(data = dplyr::filter(sa, status == "none"), aes(x = 1.08, label = "0 events"), hjust = 0,
              size = 1.8, colour = ink_muted, fontface = "italic", family = "Arial") +
    facet_grid(. ~ age_group, labeller = as_labeller(age_display)) +
    scale_x_log10(limits = x_lim, breaks = breaks, labels = as.character(breaks)) +
    scale_colour_manual(values = c(profile_colours, muted = "#A6A6A6"), guide = "none") +
    scale_fill_manual(values = c(scales::alpha(profile_colours, 0.25), open = "white"), guide = "none") +
    scale_shape_manual(values = shp, guide = "none") + scale_y_discrete(drop = FALSE) +
    labs(x = "Marginal risk ratio vs None (log scale)", y = NULL,
         subtitle = paste0("Age group (years). Coloured: >= 10 ", tolower(event_word), " and >= 10 non-events. Open grey: sparse cells, or infant\n",
                           "comorbidity profiles (recording of uncertain validity). Intervals clipped at the axis limits.")) +
    theme_rev() + theme(panel.spacing.x = unit(2.2, "mm"), panel.grid.major.y = element_line(linewidth = 0.2, colour = grid_col),
                        plot.subtitle = element_text(size = 6.6), axis.text.x = element_text(size = 6))
}
save_figure(rr_forest_fig(dplyr::filter(age_est, model_id == "hospitalisation_H2"), c(0.2, 20), c(0.5, 1, 2, 5, 10), "Hospitalisations"),
            "SF_Age_Specific_Marginal_RR_Hospitalisation", 183, 85, dir = sfig_dir, formats = c("pdf", "png"))
save_figure(rr_forest_fig(dplyr::filter(age_est, model_id == "mortality_H0_84d"), c(0.5, 100), c(1, 3, 10, 30, 100), "Deaths"),
            "SF_Age_Specific_Marginal_RR_Death84d", 183, 85, dir = sfig_dir, formats = c("pdf", "png"))
## SF: calibration (observed vs mean fitted risk, paediatric fine bands and seven groups).
cal_pre <- rd("diagnostics", "2_2b_calibration_observed_vs_predicted.csv"); cal_k <- rd("diagnostics", "2_4a_logage_k10_vs_k20_calibration.csv")
fine_lab <- c("0–2 mo", "3–5 mo", "6–11 mo", "1 y", "2 y", "3 y", "4 y", "5–9 y", "10–14 y", "15–19 y", "20–39 y", "40–59 y", "60–74 y", "≥75 y")
cal_h <- cal_pre |> dplyr::filter(binning == "Fine age bands", records == "All", model %in% c("hospitalisation_H2", "H2_logage")) |>
  dplyr::transmute(model = c(hospitalisation_H2 = "H2, age (primary)", H2_logage = "H2, log(1 + age)")[model], bin, n, observed, expected,
                   obs = observed_risk_pct, lo = observed_lo95, hi = observed_hi95, pred = predicted_risk_pct)
cal_m <- dplyr::bind_rows(
  cal_k |> dplyr::filter(binning == "Fine age bands") |> dplyr::transmute(model = c(`log-age k = 10 (primary)` = "H0, log(1 + age), k = 10 (primary)",
                                                                                     `log-age k = 20` = "H0, log(1 + age), k = 20")[model], bin, n, observed, expected),
  cal_pre |> dplyr::filter(binning == "Fine age bands", records == "All", model == "H0_84d") |>
    dplyr::transmute(model = "H0, age (years), k = 10", bin, n, observed, expected)) |>
  dplyr::mutate(obs = 100 * observed / n, lo = wilson(observed, n)[, "lo"], hi = wilson(observed, n)[, "hi"], pred = 100 * expected / n)
cal_plot <- function(d, title, tag, cols) {
  d <- d |> dplyr::mutate(bin = factor(bin, levels = fine_lab), model = factor(model, levels = names(cols)))
  ob <- dplyr::distinct(d, bin, obs, lo, hi, observed)
  ggplot(d, aes(bin)) +
    geom_linerange(data = ob, aes(ymin = pmax(lo, 1e-3), ymax = hi), colour = ink, linewidth = 0.4) +
    geom_point(data = ob, aes(y = pmax(obs, 1e-3)), colour = ink, size = 1.5) +
    geom_point(aes(y = pred, colour = model, shape = model), size = 1.6, stroke = 0.6, position = position_dodge(width = 0.55)) +
    scale_y_log10(labels = lab_pct) + scale_colour_manual(values = cols, name = NULL) +
    scale_shape_manual(values = c(23, 24, 25)[seq_along(cols)], name = NULL) +
    labs(tag = tag, title = title, subtitle = "Black: observed (95% CI); symbols: mean fitted risk",
         x = "Age band", y = "Risk (%, log scale)") +
    theme_rev(7.5) + tag_theme + theme(axis.text.x = element_text(angle = 40, hjust = 1), legend.position = "bottom",
                                       panel.grid.major.y = element_line(linewidth = 0.2, colour = grid_col)) +
    guides(colour = guide_legend(nrow = 2))
}
sf_cal <- patchwork::wrap_plots(list(
  cal_plot(cal_h, "Hospitalisation", "A", c(`H2, age (primary)` = "#1F5FA8", `H2, log(1 + age)` = "#E69F00")),
  cal_plot(cal_m, "Death within 84 days", "B", c(`H0, log(1 + age), k = 10 (primary)` = "#1F5FA8", `H0, log(1 + age), k = 20` = "#009E73",
                                                 `H0, age (years), k = 10` = "#D55E00"))), nrow = 1)
save_figure(sf_cal, "SF_Model_Calibration_Observed_vs_Fitted", 183, 105, dir = sfig_dir, formats = c("pdf", "png"))
readr::write_csv(dplyr::bind_rows(dplyr::mutate(cal_h, outcome = "Hospitalisation"), dplyr::mutate(cal_m, outcome = "Death within 84 days")),
                 file.path(sfig_dir, "SF_Model_Calibration_plotted_values.csv"))
## SF: sensitivity forest (overall RR by model).
sens_plot <- function(o, models, title, xl, br) {
  d <- st4 |> dplyr::filter(outcome_group == o, model_id %in% models, core_profile != "None") |>
    dplyr::mutate(model = factor(model, levels = rev(model_lab[models])), core_profile = factor(profile_display[core_profile], levels = profile_display[-1]),
                  primary = grepl("^PRIMARY_(mortality|hospitalisation)", model_id), lo = pmax(rr_lower, xl[1]), hi = pmin(rr_upper, xl[2]))
  ggplot(d, aes(y = model)) + geom_vline(xintercept = 1, linewidth = 0.3, colour = ink_muted) +
    geom_segment(aes(x = lo, xend = hi, yend = model, colour = primary), linewidth = 0.45) +
    geom_point(aes(x = rr, colour = primary), size = 1.3) +
    facet_grid(. ~ core_profile, labeller = label_wrap_gen(width = 9)) + scale_x_log10(limits = xl, breaks = br, labels = as.character(br)) +
    scale_colour_manual(values = c(`TRUE` = "#1F5FA8", `FALSE` = "#555555"), guide = "none") +
    labs(title = title, x = "Marginal RR vs None (log scale)", y = NULL) +
    theme_rev(7) + theme(panel.spacing.x = unit(1.6, "mm"), axis.text.x = element_text(size = 5.6), axis.text.y = element_text(size = 6.2),
                         strip.text = element_text(size = 6.4, lineheight = 0.9),
                         panel.grid.major.y = element_line(linewidth = 0.2, colour = grid_col))
}
m_models <- c("PRIMARY_mortality_H0_84d", "M_84d_lin", "M_unr_log", "M_unr_lin", "M_unr_log_identical", "M_84d_log_k20",
              "M_84d_log_fs_global", "M_84d_log_fs_original", "M_84d_log_excl1day", "PRIMARY_on_d84_excl1day", "M_84d_log_age1plus",
              "PRIMARY_on_d84_age1plus")
h_models <- c("PRIMARY_hospitalisation_H2", "H_H2_log", "H_H2_excl1day", "PRIMARY_on_hosp_excl1day", "H_H2_age1plus", "PRIMARY_on_hosp_age1plus")
save_figure(sens_plot("Death", m_models, "Death within 84 days: sensitivity analyses", c(1, 130), c(1, 10, 100)),
            "SF_Sensitivity_Overall_RR_Death84d", 183, 95, dir = sfig_dir, formats = c("pdf", "png"))
save_figure(sens_plot("Hospitalisation", h_models, "Hospitalisation: sensitivity analyses", c(1, 7), c(1, 2, 4)),
            "SF_Sensitivity_Overall_RR_Hospitalisation", 183, 60, dir = sfig_dir, formats = c("pdf", "png"))
## Copies of the flowchart and the two timing-audit figures (regenerated by scripts 72, 66 and 70).
copies <- c(SF_Cohort_Flowchart_84d = file.path(fig_dir, "SuppFigure_Cohort_Flowchart_84d"),
            SF_Mortality_Timing_Audit = "03_Output/mortality_timing_audit/figures/Figure_mortality_timing_audit",
            SF_Mortality_Timing_by_Year = "03_Output/mortality_timing_audit/figures/FigureS_mortality_timing_by_year",
            SF_Hospitalisation_Timing_Audit = "03_Output/hospitalisation_timing_audit/figures/Figure_hospitalisation_timing_audit")
for (nm in names(copies)) for (ext in c("pdf", "png")) file.copy(paste0(copies[[nm]], ".", ext), file.path(sfig_dir, paste0(nm, ".", ext)), overwrite = TRUE)
add_check("Supplementary", "Copied flowchart and audit figures (pdf + png)", 8,
          sum(file.exists(file.path(sfig_dir, paste0(rep(names(copies), each = 2), c(".pdf", ".png"))))))

## ============================================================
## Table 2 crosswalk, inventory, cross-output checks
## ============================================================
t2 <- readr::read_csv(file.path(pm_dir, "tables", "Table2_Joint_Profiles_Validated.csv"), show_col_types = FALSE)
cw <- tibble::tibble(table2_column = names(t2)) |>
  dplyr::mutate(new_location = dplyr::case_when(
    table2_column %in% c("model_id", "outcome") ~ "Figure 1 panel; ST1 outcome",
    grepl("profile", table2_column) ~ "Figure 1 rows (profile labels); ST1 profile",
    grepl("^n_cases|cases", table2_column) ~ "ST1 cases",
    grepl("event", table2_column) ~ "ST1 events / non-events",
    grepl("std_risk|risk", table2_column) ~ "Figure 1 column 1 (marginal absolute risk, % (95% CI)); ST1 marginal_absolute_risk_*",
    grepl("^rr", table2_column) ~ "Figure 1 forest and column 2 (marginal RR (95% CI)); ST1 marginal_rr_*",
    grepl("rd", table2_column) ~ "Figure 1 column 3; ST1 marginal_rd_*",
    TRUE ~ "ST1 (see notes)"))
readr::write_csv(cw, file.path(sup_dir, "Table2_to_Figure1_ST1_crosswalk.csv"))
add_check("Table 2", "Every Table 2 column mapped to Figure 1 or ST1", 0, sum(cw$new_location == "ST1 (see notes)"))
add_check("Cross-output", "Figure 1 plotted values = estimate files (risk, RR, RD and CIs; < 1e-12)", TRUE,
          lt(max(abs(c(f1_plot$marginal_risk - overall$risk, f1_plot$marginal_rr_upper - overall$rr_upper,
                       f1_plot$marginal_rd_lower_pp - overall$rd_vs_none_lower_pp))), 1e-12))
f2j <- f2_plot |> dplyr::inner_join(dplyr::select(age_est, model_id, age_group, core_profile, e = std_risk_pct, l = std_risk_lower_pct, u = std_risk_upper_pct),
                                    by = c("model_id", "age_group", "core_profile"))
add_check("Cross-output", "Figure 2 plotted values = age-specific estimate file (< 1e-12)", TRUE,
          nrow(f2j) == nrow(f2_plot) && lt(max(abs(c(f2j$marginal_risk_pct - f2j$e, f2j$marginal_risk_lower_pct - f2j$l, f2j$marginal_risk_upper_pct - f2j$u))), 1e-12))
add_check("Cross-output", "ST1 and ST2 reproduce the estimate files (< 1e-12)", TRUE,
          lt(max(abs(c(st1$marginal_absolute_risk_pct / 100 - overall$risk[match(paste(names(ids)[match(st1$outcome, ids)], st1$core_profile), paste(overall$model_id, overall$core_profile))],
                       st2$marginal_absolute_risk_pct - age_est$std_risk_pct[match(paste(st2$model_id, st2$age_group, st2$core_profile), paste(age_est$model_id, age_est$age_group, age_est$core_profile))]))), 1e-12))
add_check("Cross-output", "ST1 counts sum to cohort N and events", "776072,25363,983946,1033",
          paste(sum(st1$cases[grepl("^Hosp", st1$outcome)]), sum(st1$events[grepl("^Hosp", st1$outcome)]),
                sum(st1$cases[!grepl("^Hosp", st1$outcome)]), sum(st1$events[!grepl("^Hosp", st1$outcome)]), sep = ","))
pngs <- list.files(c(fig_dir, sfig_dir), pattern = "\\.png$", full.names = TRUE)
dpi_ok <- vapply(pngs, function(p) { d <- dim(png::readPNG(p, native = TRUE)); d[2] >= 3000 }, logical(1))
add_check("Cross-output", "All main and supplementary PNGs are high resolution (>= 3,000 px wide)", TRUE, all(dpi_ok))
inv <- tibble::tibble(file = list.files(c(fig_dir, sfig_dir, stab_dir, leg_dir), full.names = TRUE)) |>
  dplyr::mutate(file = sub(paste0("^", pm2_dir, "/"), "", file), type = tools::file_ext(file),
                item = sub("\\.(pdf|png|csv|docx|md)$", "", basename(file)))
readr::write_csv(inv, file.path(sup_dir, "SUPPLEMENTARY_INVENTORY_files.csv"))
## Legends for supplementary figures.
write_legend("Supplementary Figure. Age-specific marginal risk ratios of hospitalisation by multimorbidity profile",
  paste0("Marginal RR vs None within each age group from the primary hospitalisation model (H2). Coloured markers: cells with at least 10 events and ",
         "10 non-events. Open grey markers: sparse cells or infant comorbidity profiles (recording of uncertain validity). ", models_text,
         "95% CIs from 4,000 draws; intervals clipped at the axis limits."), "SF_Age_Specific_Marginal_RR_Hospitalisation")
write_legend("Supplementary Figure. Age-specific marginal risk ratios of chikungunya-attributed death within 84 days by multimorbidity profile",
  paste0("As for hospitalisation, from the primary mortality model (H0, s(log(1 + age), k = 10)). Because the mortality model has no ",
         "profile-by-age interaction, age-specific RRs vary only through the standardisation population and the logistic scale. ", models_text),
  "SF_Age_Specific_Marginal_RR_Death84d")
write_legend("Supplementary Figure. Calibration of the primary and alternative models: observed versus fitted risk by age",
  paste0("Observed risks (black, 95% Wilson CIs) and mean fitted risks from each case's own profile and covariates. (A) Hospitalisation: primary ",
         "H2 (age in years) and H2 on log(1 + age). (B) Death within 84 days: primary H0 with s(log(1 + age), k = 10), the same with k = 20, ",
         "and H0 with an age (years) smooth (the age scale of the original analysis). The log(1 + age) scale reproduces the steep fall in ",
         "mortality from infancy to school age; at reporting-group level both hospitalisation models are well calibrated."),
  "SF_Model_Calibration_Observed_vs_Fitted")
write_legend("Supplementary Figure. Sensitivity analyses: overall marginal risk ratios of chikungunya-attributed death",
  paste0("Marginal RR (95% CI) vs None by profile across the primary model (blue) and sensitivity models (grey): endpoint x age-scale 2 x 2 ",
         "(the unrestricted x age model is the original analysis), identical cohort, a richer age smooth (k = 20), age-by-profile interaction ",
         "models, and refits excluding ages coded as exactly 1 day or infants, each beside the primary model standardised to the same ",
         "restricted target. The qualitative ordering is stable; the magnitude of some profile-specific RRs depends on whether age-by-profile ",
         "interaction is allowed. Axis truncated at 130."), "SF_Sensitivity_Overall_RR_Death84d")
write_legend("Supplementary Figure. Sensitivity analyses: overall marginal risk ratios of hospitalisation",
  paste0("Marginal RR (95% CI) vs None by profile: primary H2 (blue), H2 on log(1 + age), and refits excluding ages coded as exactly 1 day ",
         "or infants beside the primary model standardised to the same restricted target."), "SF_Sensitivity_Overall_RR_Hospitalisation")

write_legend("Supplementary Figure. Selection of the hospitalisation and mortality cohorts",
  paste0("Cohort selection from SINAN chikungunya notifications, 2015–2025. Hospitalisation and mortality cohorts were derived ",
         "independently from the same population with confirmed chikungunya, notification or onset in 2017 or later, valid age and sex, ",
         "and recorded status for diabetes, hypertension and chronic kidney disease. The hospitalisation cohort includes every case with ",
         "recorded hospitalisation status; all SINAN-recorded hospitalisations are events, without a time restriction. The mortality cohort ",
         "includes cases with a resolved outcome (EVOLUCAO 1, 2 or 3); one chikungunya-attributed death recorded before symptom onset was ",
         "excluded, and 16 chikungunya-attributed deaths more than 84 days after onset were retained as non-events (reclassified, not ",
         "excluded). Cured cases and deaths from other causes are non-events irrespective of case-closure date. Every record had at least ",
         "157 days between onset and the snapshot date of its annual file, so the 84-day window was observable for all."),
  "SF_Cohort_Flowchart_84d")
for (f in c("03_Output/mortality_timing_audit/legends/Figure_mortality_timing_audit_title_legend",
            "03_Output/mortality_timing_audit/legends/FigureS_mortality_timing_by_year_title_legend",
            "03_Output/hospitalisation_timing_audit/legends/Figure_hospitalisation_timing_audit_title_legend"))
  for (ext in c(".docx", ".md")) if (file.exists(paste0(f, ext))) file.copy(paste0(f, ext), file.path(leg_dir, paste0("SF_", basename(f), ext)), overwrite = TRUE)

val <- dplyr::bind_rows(checks)
readr::write_csv(val, file.path(val_dir, "77_figures_tables_validation.csv"))
print(as.data.frame(val[, c("section", "check", "observed", "pass")]), right = FALSE)
if (!all(val$pass)) stop("Script 77 checks failed - see 77_figures_tables_validation.csv")
log77("done: %d checks passed", nrow(val))
