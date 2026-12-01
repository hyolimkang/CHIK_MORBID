# ---------------------------------------------------------------------------
# 98_v3_figures_tables.R
#
# v3 Phase 5 (after Checkpoint 2 approval): final manuscript figures and the
# supplementary set, drawn ONLY from the saved v3 estimate, sensitivity,
# diagnostic and data-quality files (no model is fitted or used; Table 1 is
# not regenerated).
#   Figure 1  two-panel marginal RR forest + aligned columns: marginal
#             absolute risk, RR, RD (95% CI), one decimal place; hospitalisation
#             in % / pp, death per 10,000 cases (approved v2 design)
#   Figure 2  three panels (A hosp None + single; B hosp None + multimorbidity;
#             C death within 84 days, all profiles); six age groups; display
#             rule: None always, other cells >= 10 events and >= 10 non-events
#   Figure 3  within-count marginal RDs (approved v2 design)
#   Final flowchart: late deaths moved from a box to the footnote
#   Supplementary tables ST1-ST11, supplementary figures, standalone legends
#   (docx + md), inventory, cross-output checks.
# Writes: figures/, supplementary/{tables,figures}/, legends/, validation/.
# ---------------------------------------------------------------------------

suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(readr); library(ggplot2); library(patchwork); library(officer); library(flextable)
})
options(warn = 1, dplyr.summarise.inform = FALSE)
source("02_Script/figure_revision_theme.R")
source("02_Script/v3_functions.R")
source("02_Script/v3_flowchart.R")

fig_dir <- file.path(pm3_dir, "figures"); sup_dir <- file.path(pm3_dir, "supplementary")
sfig_dir <- file.path(sup_dir, "figures"); stab_dir <- file.path(sup_dir, "tables"); leg_dir <- file.path(pm3_dir, "legends")
for (d in c(fig_dir, sfig_dir, stab_dir, leg_dir)) dir.create(d, recursive = TRUE, showWarnings = FALSE)
log98 <- function(...) v3_log("98", ...)
ck <- v3_checker("98")
main_w <- 240; fig1_h <- 160; fig2_h <- 160; fig3_h <- 110          # approved landscape sizes (mm)
rd <- function(...) readr::read_csv(file.path(pm3_dir, ...), show_col_types = FALSE)
lt <- function(x, tol) isTRUE(x < tol)
ids <- c(hospitalisation_H2_v3 = "Hospitalisation", mortality_H0_84d_v3 = "Chikungunya-attributed death within 84 days")
lv <- v3_age_levels; age_display <- v3_age_labels
min_events <- 10
fmt <- function(x, k) { k <- rep_len(k, length(x)); vapply(seq_along(x), function(i) formatC(x[i], format = "f", digits = k[i]), character(1)) }
ci_txt <- function(e, l, u, k, sep = "–") paste0(fmt(e, k), " (", fmt(l, k), sep, fmt(u, k), ")")
minus <- function(x) gsub("-", "−", x, fixed = TRUE)
t1_md5_before <- unname(tools::md5sum(list.files(file.path(pm3_dir, "tables"), full.names = TRUE)))
write_legend <- function(title, legend, stem) {
  body_text <- officer::fp_text(font.family = "Arial", font.size = 11); bold_text <- officer::fp_text(font.family = "Arial", font.size = 11, bold = TRUE)
  para <- officer::fp_par(text.align = "justify", line_spacing = 1.5, padding.bottom = 10)
  doc <- officer::read_docx() |> officer::body_add_fpar(officer::fpar(officer::ftext(title, bold_text), fp_p = para)) |>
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

## ---- Inputs and text blocks ----------------------------------------------------------
key <- rd("cohorts", "1_0_key_counts.csv"); kv <- function(q) key$value[key$quantity == q]
N_h <- kv("Hospitalisation v3 N"); E_h <- kv("Hospitalisation v3 events"); N_d <- kv("Mortality 84-day v3 N"); E_d <- kv("Mortality 84-day v3 events")
n_late <- kv("v3 late deaths reclassified")
cohort_text <- paste0(
  "Population: confirmed chikungunya cases aged ≥1 year with recorded diabetes, hypertension and chronic kidney disease status, excluding ",
  "records with all seven SINAN underlying-condition fields recorded as yes (both restrictions introduced after post hoc data-quality ",
  "assessment). Hospitalisation: ", v3_n(N_h), " cases with recorded hospitalisation status (", v3_n(E_h), " SINAN-recorded ",
  "hospitalisations, no time restriction). Death: ", v3_n(N_d), " cases with a resolved SINAN outcome (", v3_n(E_d), " SINAN-recorded ",
  "chikungunya-attributed deaths within 84 days of symptom onset; ", n_late, " chikungunya-attributed deaths more than 84 days after onset ",
  "are non-events). Recorded deaths reflect surveillance ascertainment, not mortality established through complete active follow-up. ")
models_text <- paste0(
  "Marginal absolute risks were estimated by g-computation (marginal standardisation) from outcome-specific penalised logistic generalised ",
  "additive models including the eight mutually exclusive profiles, sex, calendar year of symptom onset (notification year when onset was ",
  "missing) and state of residence (random effect). The hospitalisation model included a common smooth function of age (years) plus penalised ",
  "profile-specific age deviations; the mortality model included a common smooth function of log(1 + age) without profile-by-age interaction. ",
  "Every case in the outcome cohort was assigned each profile with their observed exact age, sex, calendar year and state, and predicted risks ",
  "were averaged. ")
none_text <- "None denotes that none of the three core conditions (DM, HTN, CKD) was recorded; it does not denote the absence of all underlying conditions. "
risks <- rd("estimates", "overall_marginal_risks.csv"); rrs <- rd("estimates", "overall_marginal_RR_RD.csv")
overall <- dplyr::inner_join(risks, dplyr::select(rrs, model_id, core_profile, rr, rr_lower, rr_upper, rd_vs_none_pp, rd_vs_none_lower_pp,
                                                  rd_vs_none_upper_pp), by = c("model_id", "core_profile"))
age_est <- rd("estimates", "age_specific_marginal_estimates.csv")
con <- rd("estimates", "within_count_marginal_RDs.csv")
ck$add("0 inputs", "Overall rows (2 models x 8 profiles); age-specific rows (2 x 6 x 8); within-count rows (2 x 6)", "16,96,12",
       paste(nrow(overall), nrow(age_est), nrow(con), sep = ","))
ck$add("0 inputs", "Inputs are the v3 primary models", TRUE, setequal(unique(overall$model_id), names(ids)) && setequal(unique(age_est$model_id), names(ids)))
ck$add("0 inputs", "Within-count RR CIs non-degenerate", 12, sum(con$rr_upper > con$rr_lower))

## ============================================================
## Figure 1
## ============================================================
log98("Figure 1")
dp <- c(hospitalisation_H2_v3 = 2, mortality_H0_84d_v3 = 3)
f1_scale <- c(hospitalisation_H2_v3 = 100, mortality_H0_84d_v3 = 10000)
fig1_data <- overall |>
  dplyr::mutate(outcome = ids[model_id], k = dp[model_id], count = factor(profile_count[core_profile], levels = 0:3),
                count_label = factor(ifelse(count == "0", "", count_labels[as.character(count)]), levels = c("", count_labels[-1])),
                profile_label = factor(profile_display[core_profile], levels = rev(profile_display)),
                sparse = n_events < min_events, reference = core_profile == "None", sc = f1_scale[model_id],
                risk_text = ci_txt(sc * risk, sc * risk_lower, sc * risk_upper, 1),
                rr_text = ifelse(reference, "1 (reference)", ci_txt(rr, rr_lower, rr_upper, 1)),
                rd_text = ifelse(reference, "0 (reference)", minus(ci_txt(rd_vs_none_pp * sc / 100, rd_vs_none_lower_pp * sc / 100,
                                                                          rd_vs_none_upper_pp * sc / 100, 1))),
                risk_text_full = ci_txt(100 * risk, 100 * risk_lower, 100 * risk_upper, k),
                rr_text_full = ifelse(reference, "1 (reference)", ci_txt(rr, rr_lower, rr_upper, 2)),
                rd_text_full = ifelse(reference, "0 (reference)", minus(ci_txt(rd_vs_none_pp, rd_vs_none_lower_pp, rd_vs_none_upper_pp, k))))
ck$add("Figure 1", "Sparse (< 10 events) profiles", "mortality_H0_84d_v3 DM+CKD",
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
    scale_colour_manual(values = count_colours, guide = "none") + scale_fill_manual(values = c(count_colours, white = "white"), guide = "none") +
    labs(title = title, x = "Marginal risk ratio vs None (log scale)", y = NULL) + theme_rev(10.5) +
    theme(strip.placement = "outside", strip.text.y.left = element_text(angle = 0, hjust = 1, face = "plain", colour = ink_muted, size = 9.2),
          axis.text.y = element_text(colour = ink, size = 10.2), axis.ticks.y = element_blank(), axis.line.y = element_blank(),
          panel.spacing.y = unit(1.6, "mm"), plot.margin = margin(4, 2, 4, 4))
}
table_panel <- function(o) {
  d <- dplyr::filter(fig1_data, model_id == o)
  hdr <- if (o == "hospitalisation_H2_v3") c("Marginal absolute\nrisk, % (95% CI)", "Marginal RR\n(95% CI)", "Marginal RD, pp\n(95% CI)") else
    c("Marginal absolute\nrisk per 10,000\n(95% CI)", "Marginal RR\n(95% CI)", "Marginal RD\nper 10,000\n(95% CI)")
  long <- dplyr::bind_rows(dplyr::transmute(d, profile_label, count_label, col = 1, text = risk_text, sparse),
                           dplyr::transmute(d, profile_label, count_label, col = 2, text = rr_text, sparse),
                           dplyr::transmute(d, profile_label, count_label, col = 3, text = rd_text, sparse))
  ggplot(long, aes(x = col, y = profile_label, label = text)) +
    geom_text(aes(colour = ifelse(sparse, "muted", "ink")), hjust = 0, size = 3.25, family = "Arial") +
    facet_grid(count_label ~ ., scales = "free_y", space = "free_y") +
    scale_colour_manual(values = c(ink = ink, muted = ink_muted), guide = "none") +
    scale_x_continuous(limits = c(1, 4), breaks = 1:3, position = "top", expand = c(0, 0), labels = hdr) +
    labs(title = " ", x = NULL, y = NULL) + theme_rev(10.5) +
    theme(axis.line = element_blank(), axis.ticks = element_blank(), axis.text.y = element_blank(),
          axis.text.x.top = element_text(hjust = 0, vjust = 0, colour = ink_soft, size = 9.2, face = "bold", lineheight = 0.95),
          panel.grid.major.x = element_blank(), strip.text.y = element_blank(), panel.spacing.y = unit(1.6, "mm"), plot.margin = margin(4, 4, 4, 2))
}
h1 <- dplyr::filter(fig1_data, model_id == "hospitalisation_H2_v3"); m1 <- dplyr::filter(fig1_data, model_id == "mortality_H0_84d_v3")
lim_h1 <- widen_log(c(0.95, 5.6), h1$rr_lower, h1$rr_upper); lim_m1 <- widen_log(c(0.95, 27), m1$rr_lower, m1$rr_upper)
brk_h1 <- c(1, 1.5, 2, 3, 5, 7, 10); brk_h1 <- brk_h1[brk_h1 <= lim_h1[2]]
brk_m1 <- c(1, 2, 5, 10, 20, 50); brk_m1 <- brk_m1[brk_m1 <= lim_m1[2]]
fig1 <- ((forest_panel("hospitalisation_H2_v3", "A  Hospitalisation", brk_h1, lim_h1) | table_panel("hospitalisation_H2_v3")) +
           patchwork::plot_layout(widths = c(1, 1.35))) /
  ((forest_panel("mortality_H0_84d_v3", "B  Chikungunya-attributed death within 84 days", brk_m1, lim_m1) | table_panel("mortality_H0_84d_v3")) +
     patchwork::plot_layout(widths = c(1, 1.35)))
save_figure(fig1, "Figure1_Marginal_Risk_RR_RD_v3", width = main_w, height = fig1_h, dir = fig_dir, formats = c("pdf", "png"))
f1_plot <- fig1_data |> dplyr::transmute(outcome, model_id, core_profile, n_cases, n_events, sparse_lt10_events = sparse,
  marginal_risk = risk, marginal_risk_lower = risk_lower, marginal_risk_upper = risk_upper, marginal_rr = rr, marginal_rr_lower = rr_lower,
  marginal_rr_upper = rr_upper, marginal_rd_pp = rd_vs_none_pp, marginal_rd_lower_pp = rd_vs_none_lower_pp, marginal_rd_upper_pp = rd_vs_none_upper_pp,
  display_unit_risk_rd = ifelse(model_id == "hospitalisation_H2_v3", "% and percentage points", "per 10,000 cases"),
  displayed_risk = risk_text, displayed_rr = rr_text, displayed_rd = rd_text)
readr::write_csv(f1_plot, file.path(fig_dir, "Figure1_v3_plotted_values.csv"))
sp1 <- dplyr::filter(fig1_data, sparse)
write_legend("Figure 1. Marginal absolute risks, marginal risk ratios and marginal risk differences of hospitalisation and chikungunya-attributed death within 84 days by multimorbidity profile",
  paste0("Points show marginal risk ratios (RR) for each profile relative to cases with none of the three core conditions recorded (None), among ",
         "confirmed chikungunya cases in Brazil, 2017–2025: (A) hospitalisation; (B) SINAN-recorded chikungunya-attributed death within 84 days ",
         "of symptom onset. ", cohort_text, "Profiles are mutually exclusive combinations of diabetes mellitus (DM), hypertension (HTN) and ",
         "chronic kidney disease (CKD), grouped by number of conditions. ", none_text, models_text,
         "The columns give the marginal absolute risk, the marginal RR and the marginal risk difference (RD) versus None, each with its 95% ",
         "confidence interval (CI), rounded to one decimal place; for hospitalisation, risks are percentages and RDs percentage points, and ",
         "for death both are expressed per 10,000 cases. Horizontal bars are the RR 95% CIs. CIs are 2.5th and 97.5th percentiles over 4,000 ",
         "parametric draws of the model coefficients, with all profiles evaluated on the same draws. ",
         if (nrow(sp1)) paste0("Open markers and grey text denote profiles with fewer than 10 outcome events (",
                               paste0(profile_display[sp1$core_profile], ", ", sp1$n_events, " deaths", collapse = "; "),
                               "); these estimates rest heavily on the model structure. ") else "",
         "Estimates for rare profiles, particularly those containing CKD, depend partly on model-based extrapolation to age groups with few ",
         "observed cases (Supplementary Table ST8), and profile rankings are not firmly established. Observed cases, events and unrounded ",
         "values are in Supplementary Table ST1. Horizontal axes are logarithmic and differ between panels."), "Figure1_v3")

## ============================================================
## Figure 2
## ============================================================
log98("Figure 2")
fig2_in <- age_est |> dplyr::rename(marginal_risk_pct = std_risk_pct, marginal_risk_lower_pct = std_risk_lower_pct, marginal_risk_upper_pct = std_risk_upper_pct)
ck$add("Figure 2", "Display flag = None or (>= 10 events and >= 10 non-events)", TRUE,
       identical(fig2_in$displayed_in_figure2, fig2_in$core_profile == "None" | (fig2_in$n_events >= min_events & fig2_in$n_nonevents >= min_events)))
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
hh <- dplyr::filter(fig2_in, model_id == "hospitalisation_H2_v3"); mm <- dplyr::filter(fig2_in, model_id == "mortality_H0_84d_v3")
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
    geom_linerange(aes(ymin = marginal_risk_lower_pct, ymax = marginal_risk_upper_pct), linewidth = st$ci_w, alpha = st$ci_alpha, show.legend = TRUE) +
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
save_figure(fig2, "Figure2_Age_Specific_Marginal_Absolute_Risk_v3", width = main_w, height = fig2_h, dir = fig_dir, formats = c("pdf", "png"))
bA <- ggplot_build(gA); bB <- ggplot_build(gB); bC <- ggplot_build(gC)
ck$add("Figure 2", "Points drawn = displayed cells (A, B, C)", paste(nrow(pA), nrow(pB), nrow(pC), sep = ","),
       paste(nrow(bA$data[[3]]), nrow(bB$data[[3]]), nrow(bC$data[[3]]), sep = ","))
ck$add("Figure 2", "Panels A and B: identical y range, y breaks and x range", TRUE,
       identical(bA$layout$panel_params[[1]]$y.range, bB$layout$panel_params[[1]]$y.range) &&
         identical(bA$layout$panel_params[[1]]$y$breaks, bB$layout$panel_params[[1]]$y$breaks) &&
         identical(bA$layout$panel_params[[1]]$x.range, bB$layout$panel_params[[1]]$x.range))
nA <- dplyr::filter(pA, core_profile == "None"); nB <- dplyr::filter(pB, core_profile == "None")
ck$add("Figure 2", "None estimates identical in A and B; None shown in all six age groups of A, B and C", TRUE,
       identical(nA[, c("age_group", "marginal_risk_pct", "marginal_risk_lower_pct", "marginal_risk_upper_pct")],
                 nB[, c("age_group", "marginal_risk_pct", "marginal_risk_lower_pct", "marginal_risk_upper_pct")]) &&
         nrow(nA) == 6 && sum(pC$core_profile == "None") == 6)
ck$add("Figure 2", "Six age groups, no infant group", TRUE, setequal(unique(fig2_in$age_group), v3_age_levels))
ck$add("Figure 2", "Lines join adjacent displayed age groups only", TRUE,
       all(vapply(list(bA, bB, bC), function(b) { l <- b$data[[1]]; all(tapply(round(l$x), l$group, function(z) all(diff(sort(z)) == 1))) }, logical(1))))
f2_plot <- dplyr::bind_rows(pA, pB, pC) |>
  dplyr::transmute(panel, model_id, age_group, core_profile = as.character(core_profile), n_cases, n_events, n_nonevents,
                   marginal_risk_pct, marginal_risk_lower_pct, marginal_risk_upper_pct, line_segment = run)
readr::write_csv(f2_plot, file.path(fig_dir, "Figure2_v3_plotted_values.csv"))
readr::write_csv(fig2_in |> dplyr::filter(!displayed_in_figure2) |>
                   dplyr::select(model_id, age_group, core_profile, n_cases, n_events, n_nonevents, support_class, display_note),
                 file.path(fig_dir, "Figure2_v3_cells_not_displayed.csv"))
never <- setdiff(core_profile_levels, unique(as.character(f2_plot$core_profile)))
write_legend("Figure 2. Age-specific marginal absolute risks of hospitalisation and chikungunya-attributed death within 84 days by multimorbidity profile",
  paste0("Marginal absolute risk (%) by age group of (A) hospitalisation for None and single-condition profiles (DM, HTN, CKD); (B) hospitalisation ",
         "for None and the four multimorbidity profiles; (C) SINAN-recorded chikungunya-attributed death within 84 days of symptom onset, all ",
         "profiles. ", cohort_text, "Age groups are 1–4, 5–14, 15–39, 40–59, 60–74 and ≥75 years; age was modelled continuously and the groups are ",
         "reporting strata. ", none_text, models_text,
         "Age-specific estimates were obtained by g-computation within each age group, standardised to the observed joint distribution ",
         "of exact age, sex, calendar year and state of residence of the cases in that group. Error bars are 95% confidence intervals ",
         "from 4,000 parametric draws of the model coefficients (the draws used for Figure 1). Panels A and B share the same logarithmic ",
         "vertical axis and show the same None estimates; Panel C has its own logarithmic axis. None is shown in every age group; other ",
         "age × profile cells are shown only with at least 10 events and at least 10 non-events",
         if (length(never)) paste0(" (", paste(profile_display[never], collapse = ", "), " did not meet this criterion in any age group)") else "",
         ". Because the mortality model has no profile-by-age interaction, its age-specific curves differ between profiles by a constant ",
         "factor on the odds scale. Lines connect estimates in adjacent displayed age groups only. Estimates, observed cases and events for all ",
         "age × profile cells, including those not displayed, are in Supplementary Table ST2; all-age descriptive results including infants are ",
         "in Supplementary Table ST10."), "Figure2_v3")

## ============================================================
## Figure 3
## ============================================================
log98("Figure 3")
rows <- tibble::tribble(~profile_a, ~profile_b, ~group, ~y,
  NA, NA, "One condition", 8, "DM", "HTN", "One condition", 7, "CKD", "HTN", "One condition", 6, "CKD", "DM", "One condition", 5,
  NA, NA, "Two conditions", 3.4, "DM+CKD", "DM+HTN", "Two conditions", 2.4, "HTN+CKD", "DM+HTN", "Two conditions", 1.4,
  "HTN+CKD", "DM+CKD", "Two conditions", 0.4)
contrast_rows <- dplyr::filter(rows, !is.na(profile_a))
d3 <- con |> dplyr::mutate(outcome = ifelse(model_id == "hospitalisation_H2_v3", "hosp", "death")) |>
  dplyr::inner_join(contrast_rows, by = c("profile_a", "profile_b", "group"))
rk <- dplyr::transmute(overall, model_id, core_profile, risk_pct = 100 * risk)
chk3 <- d3 |> dplyr::left_join(dplyr::rename(rk, profile_a = core_profile, ra = risk_pct), by = c("model_id", "profile_a")) |>
  dplyr::left_join(dplyr::rename(rk, profile_b = core_profile, rb = risk_pct), by = c("model_id", "profile_b"))
ck$add("Figure 3", "RD = difference of Figure 1 marginal absolute risks (pp, < 1e-10)", TRUE, lt(max(abs(chk3$rd_pp - (chk3$ra - chk3$rb))), 1e-10))
f3_scale <- c(hosp = 1, death = 100)
d3 <- d3 |> dplyr::mutate(sc = f3_scale[outcome], k = 1, rd_plot = rd_pp * sc, lo_plot = rd_lower_pp * sc, hi_plot = rd_upper_pp * sc,
                          rd_text_ascii = paste0(fmt(rd_plot, k), " (", fmt(lo_plot, k), " to ", fmt(hi_plot, k), ")"), rd_text = minus(rd_text_ascii))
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
    annotate("text", x = text_x, y = heading_rows$y[1], label = header, hjust = 0, size = 3.5, fontface = "bold", colour = ink_soft, family = "Arial") +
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
                         "RD per 10,000 (95% CI)", "Marginal risk difference\n(per 10,000 cases)")) + patchwork::plot_layout(widths = c(1, 1, 1))
save_figure(fig3, "Figure3_Within_Count_Marginal_RD_v3", width = main_w, height = fig3_h, dir = fig_dir, formats = c("pdf", "png"))
readr::write_csv(d3 |> dplyr::transmute(outcome = ids[model_id], model_id, group, comparison = labc(profile_a, profile_b), profile_a, profile_b,
                                        risk_a_pct, risk_b_pct, rd_pp, rd_lower_pp, rd_upper_pp, rd_lower_simult_pp, rd_upper_simult_pp,
                                        rr, rr_lower, rr_upper, n_events_a, n_events_b, sparse,
                                        display_unit = ifelse(outcome == "death", "per 10,000 cases", "percentage points"), displayed_text = rd_text_ascii),
                 file.path(fig_dir, "Figure3_v3_plotted_values.csv"))
dmh <- dplyr::filter(d3, outcome == "death", profile_a == "DM", profile_b == "HTN")
hdc <- dplyr::filter(d3, outcome == "hosp", profile_a == "DM+CKD", profile_b == "DM+HTN")
sp3 <- dplyr::filter(d3, sparse)
write_legend("Figure 3. Within-count marginal risk differences in hospitalisation and chikungunya-attributed death within 84 days",
  paste0("Points show marginal risk differences (RD) between pairs of profiles with the same number of conditions: among ",
         "single-condition profiles, DM vs HTN, CKD vs HTN and CKD vs DM; among two-condition profiles, DM + CKD vs DM + HTN, HTN + CKD vs DM + HTN ",
         "and HTN + CKD vs DM + CKD. RD is the marginal absolute risk of the first-listed profile minus that of the second, so positive values ",
         "indicate higher risk in the first-listed profile; every RD equals the difference between the corresponding marginal absolute risks in ",
         "Figure 1. ", cohort_text, models_text,
         "RDs are in percentage points for hospitalisation and per 10,000 cases for death, rounded to one decimal place (unrounded values in ",
         "Supplementary Table ST3). Horizontal bars are pointwise 95% confidence intervals from 4,000 draws of the model coefficients, with both ",
         "risks of a contrast computed from the same draw; they are not adjusted for multiple comparisons. Bonferroni-simultaneous intervals (six ",
         "contrasts per outcome) and marginal risk ratios with 95% CIs are given in Supplementary Table ST3. For death, the DM vs HTN pointwise ",
         sprintf("interval (%s to %s per 10,000) excludes 0; the lower simultaneous limit (%s per 10,000) lies within Monte Carlo error of 0, so no ",
                 fmt(100 * dmh$rd_lower_pp, 1), fmt(100 * dmh$rd_upper_pp, 1), fmt(100 * dmh$rd_lower_simult_pp, 2)),
         "multiplicity-adjusted difference is claimed. For hospitalisation, the DM + CKD vs DM + HTN pointwise interval excludes 0 but the ",
         sprintf("simultaneous interval (%s to %s pp) does not, and DM + CKD comprises only %s hospitalisations. ",
                 minus(fmt(hdc$rd_lower_simult_pp, 1)), fmt(hdc$rd_upper_simult_pp, 1), hdc$n_events_a),
         if (nrow(sp3)) paste0("Open grey markers indicate contrasts involving a profile with fewer than 10 outcome events (",
                               paste(unique(paste0(ids[sp3$model_id], ": ", labc(sp3$profile_a, sp3$profile_b))), collapse = "; "), "). ") else "",
         "DM, diabetes mellitus; HTN, hypertension; CKD, chronic kidney disease."), "Figure3_v3")

## ============================================================
## Final flowchart (late deaths in the footnote)
## ============================================================
log98("flowchart")
att <- rd("cohorts", "1_3c_attrition_v3.csv"); n <- att$n; e <- att$events
fc <- list(n_raw = n[1], n_conf = n[2], n_2017 = n[3], n_valid = n[4], n_core3 = n[5], n_infant_only = n[6], n_all7_only = n[7], n_both = n[8],
           n_primary = n[9], n_hosp_unknown = n[10], n_hosp = n[11], e_hosp = e[11], n_mort_unknown = n[12], n_mort_known = n[13],
           e_mort_known = e[13], n_invalid = n[14], n_d84 = n[15], e_d84 = e[15], n_late = n[16])
fc$n_dq_total <- fc$n_infant_only + fc$n_all7_only + fc$n_both
ck$add("Flowchart", "Final flowchart counts = cohorts/1_3c_attrition_v3.csv and key counts", paste(N_h, E_h, N_d, E_d, n_late),
       paste(fc$n_hosp, fc$e_hosp, fc$n_d84, fc$e_d84, fc$n_late))
v3_save_flowchart(fc, fig_dir, "SuppFigure_Cohort_Flowchart_v3_FINAL", late_box = FALSE)
v3_save_flowchart(fc, sfig_dir, "SF_Cohort_Flowchart_v3", late_box = FALSE)

## ============================================================
## Supplementary tables
## ============================================================
log98("supplementary tables")
wil <- function(k, n) { w <- v3_wilson(k, n); cbind(lo = w$lo, hi = w$hi) }
## ST1 overall marginal estimates with observed counts.
st1 <- fig1_data |> dplyr::mutate(crude = 100 * n_events / n_cases, clo = wil(n_events, n_cases)[, "lo"], chi = wil(n_events, n_cases)[, "hi"]) |>
  dplyr::arrange(factor(model_id, levels = names(ids)), factor(core_profile, levels = core_profile_levels)) |>
  dplyr::transmute(outcome, core_profile, profile = profile_display[core_profile], cases = n_cases, events = n_events, non_events = n_cases - n_events,
                   sparse_lt10_events = sparse, crude_risk_pct = crude, crude_risk_lower_pct = clo, crude_risk_upper_pct = chi,
                   marginal_absolute_risk_pct = 100 * risk, marginal_absolute_risk_lower_pct = 100 * risk_lower, marginal_absolute_risk_upper_pct = 100 * risk_upper,
                   marginal_rr = rr, marginal_rr_lower = rr_lower, marginal_rr_upper = rr_upper, marginal_rd_pp = rd_vs_none_pp,
                   marginal_rd_lower_pp = rd_vs_none_lower_pp, marginal_rd_upper_pp = rd_vs_none_upper_pp,
                   crude_text = ci_txt(crude, clo, chi, dp[model_id]), risk_text = risk_text_full, rr_text = rr_text_full, rd_text = rd_text_full, model_id)
readr::write_csv(dplyr::select(st1, -model_id), file.path(stab_dir, "ST1_Overall_Marginal_Estimates_and_Observed_Counts.csv"))
write_table_docx(dplyr::transmute(st1, Outcome = outcome, Profile = profile, Cases = fmt_int(cases), Events = fmt_int(events), `Non-events` = fmt_int(non_events),
                                  `Crude risk, % (95% CI)` = crude_text, `Marginal absolute risk, % (95% CI)` = risk_text, `Marginal RR (95% CI)` = rr_text,
                                  `Marginal RD, pp (95% CI)` = rd_text),
  "Supplementary Table ST1. Observed counts, crude risks and marginal absolute risks, risk ratios and risk differences by multimorbidity profile",
  paste0(cohort_text, models_text, none_text, "Crude risks are observed proportions with Wilson 95% CIs; marginal estimates have 95% CIs from 4,000 ",
         "coefficient draws. RR and RD compare each profile with None. Profiles with fewer than 10 events: ",
         paste(paste(st1$outcome[st1$sparse_lt10_events], st1$profile[st1$sparse_lt10_events]), collapse = "; "), "."),
  "ST1_Overall_Marginal_Estimates_and_Observed_Counts")
## ST2 complete age-specific estimates.
st2 <- age_est |> dplyr::mutate(outcome = ids[model_id], crude_risk_pct = 100 * n_events / n_cases, crude_lo = wil(n_events, n_cases)[, "lo"],
                                crude_hi = wil(n_events, n_cases)[, "hi"], age_group = factor(age_group, levels = lv),
                                core_profile = factor(core_profile, levels = core_profile_levels)) |>
  dplyr::arrange(factor(model_id, levels = names(ids)), age_group, core_profile) |>
  dplyr::mutate(age_group = as.character(age_group), core_profile = as.character(core_profile)) |>
  dplyr::select(outcome, model_id, age_group, core_profile, n_cases, n_events, n_nonevents, support_class, crude_risk_pct, crude_lo, crude_hi,
                marginal_absolute_risk_pct = std_risk_pct, marginal_absolute_risk_lower_pct = std_risk_lower_pct,
                marginal_absolute_risk_upper_pct = std_risk_upper_pct, marginal_rr = rr, marginal_rr_lower = rr_lower, marginal_rr_upper = rr_upper,
                marginal_rd_pp = rd_pp, marginal_rd_lower_pp = rd_lower_pp, marginal_rd_upper_pp = rd_upper_pp, displayed_in_figure2, display_note)
readr::write_csv(st2, file.path(stab_dir, "ST2_Age_Specific_Marginal_Estimates_and_Support.csv"))
k2 <- ifelse(st2$model_id == "hospitalisation_H2_v3", 2, 3)
write_table_docx(dplyr::transmute(st2, Outcome = ifelse(model_id == "hospitalisation_H2_v3", "Hospitalisation", "Death ≤84 d"),
                                  Age = age_display[age_group], Profile = profile_display[core_profile], Cases = fmt_int(n_cases), Events = fmt_int(n_events),
                                  Support = support_class,
                                  `Marginal absolute risk, % (95% CI)` = ci_txt(marginal_absolute_risk_pct, marginal_absolute_risk_lower_pct, marginal_absolute_risk_upper_pct, k2),
                                  `Marginal RR (95% CI)` = ifelse(core_profile == "None", "1 (reference)", ci_txt(marginal_rr, marginal_rr_lower, marginal_rr_upper, 2)),
                                  `Marginal RD, pp (95% CI)` = ifelse(core_profile == "None", "0 (reference)", minus(ci_txt(marginal_rd_pp, marginal_rd_lower_pp, marginal_rd_upper_pp, k2))),
                                  `Shown in Figure 2` = ifelse(displayed_in_figure2, "Yes", "No (sparse)")),
  "Supplementary Table ST2. Age-specific marginal absolute risks, risk ratios and risk differences by multimorbidity profile, with empirical support",
  paste0(cohort_text, models_text, none_text, "Age-specific estimates are g-computed within each age group. Support: adequate = at least 10 events ",
         "and 10 non-events; sparse = 1–9 events or fewer than 10 non-events; no events. Sparse cells and cells without events are model-based ",
         "predictions with limited empirical support and are not shown in Figure 2."), "ST2_Age_Specific_Marginal_Estimates_and_Support", size = 6)
## ST3 within-count contrasts.
st3 <- con |> dplyr::mutate(outcome = ids[model_id], comparison = labc(profile_a, profile_b)) |>
  dplyr::select(outcome, group, comparison, risk_a_pct, risk_b_pct, rd_pp, rd_lower_pp, rd_upper_pp, rd_lower_simult_pp, rd_upper_simult_pp,
                rr, rr_lower, rr_upper, rr_lower_simult, rr_upper_simult, prop_draws_rd_gt0, n_events_a, n_events_b, sparse)
readr::write_csv(st3, file.path(stab_dir, "ST3_Within_Count_Marginal_Contrasts.csv"))
k3 <- ifelse(grepl("^Hosp", st3$outcome), 2, 3)
write_table_docx(dplyr::transmute(st3, Outcome = ifelse(grepl("^Hosp", outcome), "Hospitalisation", "Death ≤84 d"), Group = group, Comparison = comparison,
                                  `RD, pp (95% CI)` = minus(ci_txt(rd_pp, rd_lower_pp, rd_upper_pp, k3, " to ")),
                                  `RD simultaneous 95% CI` = minus(paste0(fmt(rd_lower_simult_pp, ifelse(k3 == 2, 2, 4)), " to ", fmt(rd_upper_simult_pp, ifelse(k3 == 2, 2, 4)))),
                                  `RR (95% CI)` = ci_txt(rr, rr_lower, rr_upper, 2), `RR simultaneous 95% CI` = paste0(fmt(rr_lower_simult, 3), "–", fmt(rr_upper_simult, 2)),
                                  `Events (a / b)` = paste(n_events_a, "/", n_events_b)),
  "Supplementary Table ST3. Within-count marginal risk differences and risk ratios",
  paste0("Contrasts between profiles with the same number of conditions (first-listed minus or divided by second-listed). Pointwise 95% CIs and ",
         "Bonferroni-simultaneous 95% CIs (six contrasts per outcome) from 4,000 shared coefficient draws. Simultaneous lower limits close to 0 ",
         "(death DM vs HTN) or 1 are within Monte Carlo error (Supplementary Table ST11); no multiplicity-adjusted difference is claimed for them. ",
         models_text), "ST3_Within_Count_Marginal_Contrasts")
## ST4 sensitivity analyses (overall RRs).
s44 <- rd("sensitivity", "sensitivity_overall_estimates.csv") |> dplyr::mutate(outcome_id = ifelse(grepl("^Hosp", outcome), "hosp", "death84"))
s22 <- rd("sensitivity", "scenario_2x2_overall.csv"); s14 <- rd("sensitivity", "all14_overall_estimates.csv"); snc <- rd("sensitivity", "noncore_overall_estimates.csv")
scen_lab <- c(A = "A: all ages, all-seven retained (v2 population)", B = "B: all ages, all-seven excluded", C = "C: ≥1 year, all-seven retained",
              D = "D: ≥1 year, all-seven excluded (v3 primary)")
st4 <- dplyr::bind_rows(
  s44 |> dplyr::transmute(analysis = "Endpoint and model specification (v3 population)", set_id = model_id,
                          label = dplyr::case_when(model_id == "PRIMARY_hosp" ~ "PRIMARY: H2, age (years)", model_id == "PRIMARY_death84" ~ "PRIMARY: H0, log(1 + age), 84-day",
                                                   grepl("^PRIMARY_on_", model_id) ~ paste("Primary model on the same restricted target:", sub("PRIMARY_on_", "", model_id)),
                                                   TRUE ~ label),
                          outcome_id, target, core_profile, n_cases, n_events, risk, rr, rr_lower, rr_upper, rd_vs_none_pp, comparator, rr_ratio_vs_comparator),
  s22 |> dplyr::transmute(analysis = "2 x 2 population / all-seven exclusion", set_id = model_id,
                          label = paste0(scen_lab[model], if_else(target == model, " - own population", " - standardised to the v3 population")),
                          outcome_id, target = paste0("Scenario ", target), core_profile, n_cases, n_events, risk, rr, rr_lower, rr_upper, rd_vs_none_pp,
                          comparator = paste0(outcome_id, "_D_TD"), rr_ratio_vs_comparator = NA_real_),
  s14 |> dplyr::transmute(analysis = "All-fourteen-positive exclusion (within v3)", set_id = model_id,
                          label = c(E_TE = "Refit excluding all-fourteen-positive records", P_TE = "Primary model on the all-fourteen-excluded target",
                                    E_TD = "Refit excluding all-fourteen-positive, on the v3 target")[set],
                          outcome_id, target = ifelse(grepl("TE$", set), "v3 minus all-fourteen", "v3"), core_profile, n_cases, n_events, risk, rr, rr_lower,
                          rr_upper, rd_vs_none_pp, comparator = ifelse(set == "E_TE", paste0(outcome_id, "_P_TE"), NA), rr_ratio_vs_comparator = NA_real_),
  snc |> dplyr::transmute(analysis = "Non-core adjustment (within v3)", set_id = model_id,
                          label = c(P_TD = "Primary model, full v3 target", P_TCC = "Primary model, complete-case target",
                                    A_TCC = "Model A: primary specification refitted on complete cases",
                                    B_TCC = "Model B: + hepatopathy, haematological, peptic ulcer, autoimmune disease")[set],
                          outcome_id, target = ifelse(grepl("TCC$", set), "complete cases (non-core recorded)", "v3"), core_profile, n_cases, n_events, risk, rr,
                          rr_lower, rr_upper, rd_vs_none_pp, comparator = ifelse(set == "B_TCC", paste0(outcome_id, "_A_TCC"), NA), rr_ratio_vs_comparator = NA_real_))
refr <- dplyr::select(st4, comparator = set_id, core_profile, ref_rr = rr) |> dplyr::distinct()
st4 <- st4 |> dplyr::left_join(refr, by = c("comparator", "core_profile")) |>
  dplyr::mutate(rr_ratio_vs_comparator = dplyr::coalesce(rr_ratio_vs_comparator, rr / ref_rr), outcome = ifelse(outcome_id == "hosp", "Hospitalisation", "Death ≤84 d")) |>
  dplyr::select(-ref_rr)
ck$add("ST4", "Every sensitivity set labelled", 0, sum(is.na(st4$label)))
readr::write_csv(st4, file.path(stab_dir, "ST4_Sensitivity_Analyses_Overall_RR.csv"))
st4_w <- st4 |> dplyr::filter(core_profile != "None") |>
  dplyr::mutate(rr_text = ci_txt(rr, rr_lower, rr_upper, 2)) |>
  dplyr::select(analysis, outcome, label, core_profile, rr_text) |> tidyr::pivot_wider(names_from = core_profile, values_from = rr_text)
write_table_docx(dplyr::rename(st4_w, Analysis = analysis, Outcome = outcome, Model = label),
  "Supplementary Table ST4. Sensitivity analyses: overall marginal risk ratios vs None (95% CI)",
  paste0("Each set is a model standardised to the stated target. Refits on restricted cohorts are compared with the primary model standardised to ",
         "the same target. 2 x 2: Scenario A reuses the v2 models and draws; C reuses the v2 infant-exclusion models; B is refitted; D is the v3 ",
         "primary. Mortality age-by-profile interaction models move some multimorbidity RRs substantially (up to 49%); their AIC is mixed. ",
         "Non-core adjustment is not interpreted as definitive evidence of confounding. 4,000 draws for primary, 2 x 2, endpoint, age-scale, ",
         "H2 log(1 + age), all-fourteen and non-core models; 1,000 for the other specification models."),
  "ST4_Sensitivity_Analyses_Overall_RR", size = 5.5)
## ST5 2 x 2 decomposition and the age strata behind the DM+HTN+CKD change.
st5a <- rd("sensitivity", "scenario_2x2_RR_decomposition.csv"); st5b <- rd("sensitivity", "triple_profile_change_by_age_C_vs_D.csv")
readr::write_csv(st5a, file.path(stab_dir, "ST5a_2x2_RR_Decomposition.csv")); readr::write_csv(st5b, file.path(stab_dir, "ST5b_Triple_Profile_Change_by_Age.csv"))
write_table_docx(st5a |> dplyr::transmute(Outcome = ifelse(outcome_id == "hosp", "Hospitalisation", "Death ≤84 d"), Profile = profile_display[core_profile],
                                          `A (v2)` = fmt(A_TA, 2), `B own` = fmt(B_TB, 2), `C own` = fmt(C_TC, 2), `D (v3)` = fmt(D_TD, 2),
                                          `Target change %` = fmt(target_change_pct, 1), `Refit without infants %` = fmt(refit_without_infants_pct, 1),
                                          `Refit without all-seven %` = fmt(refit_without_all7_given_age1_pct, 1), `Total %` = fmt(total_change_pct, 1)),
  "Supplementary Table ST5. Population and all-seven exclusion (2 x 2): marginal RRs vs None and decomposition of the change from v2 to v3",
  paste0("A_TA -> A_TD isolates the change of standardisation target; A_TD -> C_TD the refit without infants; C_TD -> D_TD the refit without ",
         "all-seven-positive records (all on the v3 target). Percentages are relative changes in RR. Age strata behind the DM+HTN+CKD change ",
         "(risk in C and D, support and share of the change) are in ST5b (csv)."), "ST5_2x2_Decomposition", size = 6.5)
## ST6 model specifications, diagnostics and calibration.
d23 <- rd("diagnostics", "2_3a_model_diagnostics.csv"); cal <- rd("diagnostics", "2_3d_calibration_observed_vs_expected.csv")
readr::write_csv(d23, file.path(stab_dir, "ST6a_Model_Specifications_and_Diagnostics.csv"))
readr::write_csv(cal, file.path(stab_dir, "ST6b_Model_Calibration.csv"))
write_table_docx(cal |> dplyr::filter(binning %in% c("Six age groups", "Profile"), model_id %in% names(ids)) |>
                   dplyr::transmute(Model = ids[model_id], Stratum = ifelse(binning == "Profile", profile_display[bin], age_display[bin]),
                                    Cases = fmt_int(n), Observed = fmt_int(observed), Expected = fmt(expected, 1), `O/E (95% CI)` = ci_txt(o_e_ratio, o_e_lo95, o_e_hi95, 2)),
  "Supplementary Table ST6. Calibration of the primary models by age group and profile",
  paste0("Observed events vs the sum of each case's fitted risk. Hospitalisation: H2 (age in years); calibrated within 1% in every reporting group, ",
         "with misfit across single years within 1–4 (age 1 O/E 1.22; H2 on log(1 + age) in ST4). Death within 84 days: H0 with s(log(1 + age), k = 10). ",
         "Profile calibration holds by construction (profile main effects). Specifications, EDF, k-checks, AIC and comparators in ST6a; fine age ",
         "bands, profile x age, sex and year in ST6b (csv)."), "ST6_Model_Calibration", landscape = FALSE)
## ST7 data quality (infant recording; all-seven pattern).
dq <- function(f) readr::read_csv(file.path(pm3_dir, "data_quality", f), show_col_types = FALSE)
dq1 <- dq("DQ1_condition_prevalence_by_detailed_age_band.csv")
st7a <- dq1 |> dplyr::transmute(band, condition = v3_comorb_labels[condition], n_band, n_recorded, n_yes, pct_yes_of_recorded, lo95, hi95)
readr::write_csv(st7a, file.path(stab_dir, "ST7a_Condition_Recording_by_Detailed_Age.csv"))
st7b <- dplyr::bind_rows(dq("DQ2b_spike_at_seven.csv") |> dplyr::mutate(table = "Number of the seven conditions recorded yes (5, 6, 7) by age"),
                         dq("DQ5_triple_profile_share_with_all7_pattern.csv") |> dplyr::mutate(table = "DM+HTN+CKD records with the all-seven pattern"),
                         dq("DQ7a_outcome_missingness_events_by_restriction.csv") |> dplyr::mutate(table = "Outcome missingness and events by restriction category"),
                         dq("DQ6b_one_day_code_frequency.csv") |> dplyr::mutate(table = "Exact one-day age code (NU_IDADE_N = 2001)"),
                         dq("DQ3b_all7_concentration_by_notifying_municipality.csv") |> dplyr::mutate(table = "All-seven concentration by notifying municipality"))
readr::write_csv(st7b, file.path(stab_dir, "ST7b_All_Seven_and_Infant_Data_Quality.csv"))
write_table_docx(st7a |> dplyr::select(band, condition, pct_yes_of_recorded) |> dplyr::mutate(pct_yes_of_recorded = fmt(pct_yes_of_recorded, 2)) |>
                   tidyr::pivot_wider(names_from = condition, values_from = pct_yes_of_recorded) |> dplyr::rename(`Age band` = band),
  "Supplementary Table ST7. Recorded underlying conditions (% of records with the field recorded yes or no) by detailed age band",
  paste0("Core-3 eligible cohort before the post hoc restrictions (1,074,796). Recorded diabetes and hypertension are implausibly frequent in the ",
         "first months of life and fall within the first year; the patterns suggest inaccurate infant comorbidity recording (possibly including ",
         "maternal-condition recording and age-coding anomalies) but do not establish that each record is erroneous. All-seven pattern, one-day ",
         "age code, outcome missingness and concentration tables in ST7b (csv); further tables in data_quality/."),
  "ST7_Data_Quality_Condition_Recording_by_Age", size = 6.5)
## ST8 support of the g-computation target: contribution to the overall risk vs contribution to the change after all-seven exclusion.
ds <- rd("estimates", "support_decomposition_summary.csv"); da <- rd("estimates", "support_decomposition_by_age_group.csv")
a40 <- rd("estimates", "supplementary_age40plus_vs_full_target.csv")
a2 <- rd("sensitivity", "scenario_2x2_age_specific_common_target.csv")
chg <- a2 |> dplyr::filter(model %in% c("C", "D")) |>
  dplyr::select(outcome_id, model, age_group, core_profile, n_target_age, std_risk_pct, n_cases_D, n_events_D, n_nonevents_D) |>
  tidyr::pivot_wider(names_from = model, values_from = std_risk_pct, names_prefix = "risk_pct_") |>
  dplyr::group_by(outcome_id, core_profile) |>
  dplyr::mutate(target_weight = n_target_age / sum(n_target_age), contribution_pp = target_weight * (risk_pct_D - risk_pct_C),
                share_of_change = contribution_pp / sum(contribution_pp)) |> dplyr::ungroup() |>
  dplyr::mutate(support_D = dplyr::case_when(n_cases_D == 0 ~ "no cases", TRUE ~ v3_support_class(n_events_D, n_nonevents_D)))
chg_sum <- chg |> dplyr::group_by(outcome_id, core_profile) |>
  dplyr::summarise(overall_change_pp = sum(contribution_pp), share_of_change_from_adequate = sum(share_of_change[support_D == "adequate"]),
                   share_of_change_from_non_adequate = sum(share_of_change[support_D != "adequate"])) |> dplyr::ungroup()
st8 <- ds |> dplyr::mutate(outcome_id = ifelse(grepl("^hosp", model_id), "hosp", "death84")) |>
  dplyr::left_join(chg_sum, by = c("outcome_id", "core_profile")) |>
  dplyr::left_join(dplyr::select(a40, model_id, core_profile, rr_full, rr_40, rr_lower_40, rr_upper_40, rr_ratio_40_vs_full), by = c("model_id", "core_profile"))
readr::write_csv(st8, file.path(stab_dir, "ST8a_Support_Contribution_Overall_and_Change.csv"))
readr::write_csv(da, file.path(stab_dir, "ST8b_Support_Contribution_by_Age_Group.csv"))
readr::write_csv(chg, file.path(stab_dir, "ST8c_Contribution_to_Change_after_All_Seven_Exclusion_by_Age.csv"))
ck$add("ST8", "Age contributions to the change sum to the change in overall risk C_TD -> D_TD (all profiles, < 1e-9)", TRUE, {
  o22 <- s22 |> dplyr::filter(target == "D", model %in% c("C", "D")) |> dplyr::select(outcome_id, model, core_profile, risk) |>
    tidyr::pivot_wider(names_from = model, values_from = risk)
  j <- dplyr::inner_join(chg_sum, o22, by = c("outcome_id", "core_profile"))
  max(abs(j$overall_change_pp - 100 * (j$D - j$C))) < 1e-9
})
write_table_docx(st8 |> dplyr::filter(core_profile != "None") |>
                   dplyr::transmute(Outcome = ifelse(outcome_id == "hosp", "Hospitalisation", "Death ≤84 d"), Profile = profile_display[core_profile],
                                    `Overall risk from adequately supported cells, %` = fmt(100 * share_from_adequate_cells, 0),
                                    `from sparse cells, %` = fmt(100 * share_from_sparse_cells, 0),
                                    `from cells without events or cases, %` = fmt(100 * (share_from_cells_no_events + share_from_cells_no_cases), 0),
                                    `Change after all-seven exclusion, pp` = minus(fmt(overall_change_pp, 3)),
                                    `Change from non-adequate cells, %` = ifelse(abs(overall_change_pp) < 0.01, "—", fmt(100 * share_of_change_from_non_adequate, 0)),
                                    `RR, full target` = fmt(rr_full, 2), `RR, ≥40-year target (95% CI)` = ci_txt(rr_40, rr_lower_40, rr_upper_40, 2)),
  "Supplementary Table ST8. Empirical support behind the overall marginal risks: contribution of age x profile cells to the overall risk and to its change after all-seven exclusion",
  paste0("Left: share of each overall marginal risk contributed by age-group cells with adequate support (>= 10 events and >= 10 non-events in the ",
         "v3 cohort), sparse support, or no observed events or cases; the remainder of the risk in those cells is model-based (extrapolation from ",
         "other ages). Middle: change in the overall marginal risk between the model fitted with all-seven-positive records retained (Scenario C) ",
         "and the v3 primary model (Scenario D), both standardised to the v3 population, and the share of that change arising in non-adequately ",
         "supported age groups (shown only where the change is >= 0.01 pp). The two quantities differ: a cell can contribute little to the overall ",
         "risk but much to its change. Right: RR standardised to ages >= 40 years with the same models and draws. By age group in ST8b and ST8c (csv)."),
  "ST8_Support_Contribution", size = 6)
## ST9 non-core recording and adjustment; all-fourteen reconciliation.
st9 <- dplyr::bind_rows(rd("sensitivity", "noncore_recording_completeness.csv") |> dplyr::mutate(table = "Non-core recording completeness (v3 cohorts)"),
                        rd("sensitivity", "noncore_modelB_conditional_or.csv") |> dplyr::mutate(table = "Model B conditional odds ratios"),
                        rd("sensitivity", "noncore_RR_decomposition.csv") |> dplyr::mutate(table = "Non-core: RR decomposition (target, complete case, adjustment)"),
                        rd("sensitivity", "all14_reconciliation_by_restriction.csv") |> dplyr::mutate(table = "All-fourteen records by restriction category"))
readr::write_csv(st9, file.path(stab_dir, "ST9_NonCore_and_All14_Details.csv"))
## ST10 all-age descriptive severity including infants (historical v2 all-age analysis).
s15 <- rd("cohorts", "1_5a_age_profile_support_D_C_A.csv") |> dplyr::filter(scenario == "A")
v2age <- readr::read_csv(file.path(pm2_dir, "estimates", "age_specific_marginal_estimates.csv"), show_col_types = FALSE) |>
  dplyr::filter(core_profile == "None") |> dplyr::mutate(outcome = ifelse(grepl("^Hosp", outcome), "Hospitalisation", "Mortality, 84-day"))
st10 <- s15 |> dplyr::group_by(outcome, age_group) |>
  dplyr::summarise(cases_all_profiles = sum(n_cases), events_all_profiles = sum(n_events),
                   cases_none = n_cases[core_profile == "None"], events_none = n_events[core_profile == "None"]) |> dplyr::ungroup() |>
  dplyr::mutate(crude_risk_all_pct = v3_pct(events_all_profiles, cases_all_profiles), crude_risk_none_pct = v3_pct(events_none, cases_none)) |>
  dplyr::left_join(dplyr::select(v2age, outcome, age_group, v2_marginal_risk_none_pct = std_risk_pct, v2_lower = std_risk_lower_pct,
                                 v2_upper = std_risk_upper_pct), by = c("outcome", "age_group")) |>
  dplyr::mutate(age_group = factor(age_group, levels = v2_age_levels)) |> dplyr::arrange(outcome, age_group) |>
  dplyr::mutate(age_group = as.character(age_group))
readr::write_csv(st10, file.path(stab_dir, "ST10_All_Age_Descriptive_Severity_Including_Infants.csv"))
ck$add("ST10", "All-age descriptive table covers v2 cohorts (N)", paste(v3_expected$hosp_n, v3_expected$death84_n),
       paste(sum(st10$cases_all_profiles[st10$outcome == "Hospitalisation"]), sum(st10$cases_all_profiles[st10$outcome != "Hospitalisation"])))
write_table_docx(st10 |> dplyr::transmute(Outcome = outcome, `Age group` = c(`<1` = "<1", v3_age_labels)[age_group], Cases = fmt_int(cases_all_profiles),
                                          Events = fmt_int(events_all_profiles), `Crude risk, all profiles, %` = fmt(crude_risk_all_pct, 3),
                                          `None: cases / events` = paste(fmt_int(cases_none), "/", fmt_int(events_none)),
                                          `None: marginal risk, % (95% CI), v2 model` = ci_txt(v2_marginal_risk_none_pct, v2_lower, v2_upper, 3)),
  "Supplementary Table ST10. All-age descriptive severity, including infants (historical v2 all-age analysis; not the primary analysis)",
  paste0("Confirmed core-3 eligible cases of all ages with the all-seven pattern retained (v2 cohorts: hospitalisation 776,072; 84-day mortality ",
         "983,946). Crude risks by age group, and the None-profile marginal risk from the v2 models (H2 age; H0 log(1 + age)). Infants have high ",
         "recorded hospitalisation risk; infant profile contrasts are not reported because recorded infant comorbidity is of uncertain validity. ",
         "These results are descriptive and are distinct from the restricted primary (v3) analysis."),
  "ST10_All_Age_Descriptive_Severity", size = 6.5)
## ST11 Monte Carlo assessment.
e2 <- rd("sensitivity/monte_carlo", "E2_limits_4000_vs_20000_draws.csv"); e3 <- rd("sensitivity/monte_carlo", "E3_material_monte_carlo_uncertainty.csv")
readr::write_csv(e2, file.path(stab_dir, "ST11a_Monte_Carlo_4000_vs_20000_Draws.csv")); readr::write_csv(e3, file.path(stab_dir, "ST11b_Material_Monte_Carlo_Uncertainty.csv"))
write_table_docx(e2 |> dplyr::group_by(Outcome = ifelse(outcome_id == "hosp", "Hospitalisation", "Death ≤84 d"), Measure = measure) |>
                   dplyr::summarise(`Max pointwise limit change, % of CI width` = fmt(max(max_limit_change_pct_of_ci_width), 1),
                                    `Max simultaneous limit change, % of width` = ifelse(all(is.na(max_simult_limit_change_pct_of_width)), "—",
                                                                                          fmt(max(max_simult_limit_change_pct_of_width, na.rm = TRUE), 1)),
                                    `Inference changes` = sum(pointwise_inference_changes) + sum(simult_inference_changes, na.rm = TRUE)) |> dplyr::ungroup(),
  "Supplementary Table ST11. Monte Carlo assessment: 4,000 vs 20,000 coefficient draws",
  paste0("16,000 additional draws from the fitted primary models (no refit). Order-statistic Monte Carlo ranges spanning the null value for ",
         "simultaneous limits: ", paste(unique(paste(ifelse(e3$outcome_id[e3$mc_range_spans_null] == "hosp", "hospitalisation", "death"),
                                                     e3$quantity[e3$mc_range_spans_null], e3$measure[e3$mc_range_spans_null])), collapse = "; "),
         ". 4,000 draws were retained."), "ST11_Monte_Carlo", landscape = FALSE)

## ============================================================
## Supplementary figures
## ============================================================
log98("supplementary figures")
## Age-specific marginal RRs (six groups).
rr_forest_fig <- function(d, x_lim, breaks, event_word) {
  sa <- d |> dplyr::filter(core_profile != "None") |>
    dplyr::mutate(age_group = factor(age_group, levels = lv), core_profile = factor(core_profile, levels = core_profile_levels),
                  profile_label = factor(profile_display[as.character(core_profile)], levels = rev(profile_display[-1])),
                  status = dplyr::case_when(support_class == "adequate" ~ "adequate", n_events >= 1 ~ "sparse", TRUE ~ "none"),
                  lo = pmax(rr_lower, x_lim[1]), hi = pmin(rr_upper, x_lim[2]), col = ifelse(status == "adequate", as.character(core_profile), "muted"))
  ggplot(dplyr::filter(sa, status != "none"), aes(y = profile_label)) +
    geom_vline(xintercept = 1, linewidth = 0.3, colour = ink_muted) +
    geom_segment(aes(x = lo, xend = hi, yend = profile_label, colour = col), linewidth = 0.5) +
    geom_point(aes(x = rr, colour = col, shape = core_profile, fill = ifelse(status == "adequate", as.character(core_profile), "open")), size = 1.8, stroke = 0.55) +
    geom_text(data = dplyr::filter(sa, status == "none"), aes(x = x_lim[1] * 1.15, label = "0 events"), hjust = 0, size = 2.1, colour = ink_muted,
              fontface = "italic", family = "Arial") +
    facet_grid(. ~ age_group, labeller = as_labeller(age_display)) +
    scale_x_log10(limits = x_lim, breaks = breaks, labels = as.character(breaks)) +
    scale_colour_manual(values = c(profile_colours, muted = "#A6A6A6"), guide = "none") +
    scale_fill_manual(values = c(scales::alpha(profile_colours, 0.25), open = "white"), guide = "none") +
    scale_shape_manual(values = shp, guide = "none") + scale_y_discrete(drop = FALSE) +
    labs(x = "Marginal risk ratio vs None (log scale)", y = NULL,
         subtitle = paste0("Age group (years). Coloured: >= 10 ", tolower(event_word), " and >= 10 non-events. Open grey: sparse cells (model-based). ",
                           "Intervals clipped at the axis limits.")) +
    theme_rev(8.5) + theme(panel.spacing.x = unit(2.2, "mm"), panel.grid.major.y = element_line(linewidth = 0.2, colour = grid_col),
                           plot.subtitle = element_text(size = 7.5), axis.text.x = element_text(size = 7))
}
save_figure(rr_forest_fig(dplyr::filter(age_est, model_id == "hospitalisation_H2_v3"), c(0.3, 30), c(0.5, 1, 2, 5, 10, 20), "Hospitalisations"),
            "SF_Age_Specific_Marginal_RR_Hospitalisation_v3", 240, 95, dir = sfig_dir, formats = c("pdf", "png"))
save_figure(rr_forest_fig(dplyr::filter(age_est, model_id == "mortality_H0_84d_v3"), c(0.5, 150), c(1, 3, 10, 30, 100), "Deaths"),
            "SF_Age_Specific_Marginal_RR_Death84d_v3", 240, 95, dir = sfig_dir, formats = c("pdf", "png"))
## Support contributions: (A) share of each overall risk by age group and support; (B) DM+HTN+CKD change after all-seven exclusion.
sup_cols <- c(adequate = "#1F5FA8", sparse = "#9DC3E6", `no events` = "#E3E3E3", `no cases` = "#FFFFFF")
pa <- da |> dplyr::filter(core_profile != "None") |>
  dplyr::mutate(outcome = ifelse(grepl("^hosp", model_id), "Hospitalisation", "Death within 84 days"),
                outcome = factor(outcome, levels = c("Hospitalisation", "Death within 84 days")),
                profile = factor(profile_display[core_profile], levels = rev(profile_display[-1])),
                age_group = factor(age_group, levels = lv), support_class = factor(support_class, levels = names(sup_cols)))
gS1 <- ggplot(pa, aes(x = 100 * share_of_overall_risk, y = profile, fill = support_class, group = age_group)) +
  geom_col(colour = "#4D4D4D", linewidth = 0.2, width = 0.75, position = position_stack(reverse = TRUE)) +
  geom_text(aes(label = ifelse(share_of_overall_risk >= 0.08, age_display[as.character(age_group)], "")), position = position_stack(vjust = 0.5, reverse = TRUE),
            size = 2.5, family = "Arial", colour = ifelse(pa$support_class == "adequate", "white", ink)) +
  facet_wrap(~outcome) + scale_fill_manual(values = sup_cols, drop = FALSE, name = "Support of the age × profile cell") +
  scale_x_continuous(expand = c(0, 0), limits = c(0, 100.5)) +
  labs(tag = "A", title = "Contribution of age groups to each overall marginal risk",
       x = "Share of the overall marginal risk (%), age groups from youngest (left) to oldest", y = NULL) + theme_rev(9) +
  theme(legend.position = "bottom", legend.title = element_text(size = 8.5), panel.spacing.x = unit(8, "mm"),
        plot.tag = element_text(face = "bold", size = 13))
pb <- st5b |> dplyr::mutate(outcome = factor(ifelse(outcome_id == "hosp", "Hospitalisation", "Death within 84 days"),
                                             levels = c("Hospitalisation", "Death within 84 days")),
                            age_group = factor(age_group, levels = lv), support_D = factor(support_D, levels = names(sup_cols)),
                            lab = paste0(fmt(std_risk_pct_C, ifelse(outcome_id == "hosp", 1, 2)), "→", fmt(std_risk_pct_D, ifelse(outcome_id == "hosp", 1, 2)), "%\n",
                                         n_events_D, "/", n_cases_D))
gS2 <- ggplot(pb, aes(x = age_group, y = 100 * share_of_overall_change, fill = support_D)) +
  geom_col(colour = "#4D4D4D", linewidth = 0.2, width = 0.7) +
  geom_text(aes(label = lab, y = 100 * share_of_overall_change + 2), vjust = 0, size = 2.4, family = "Arial", lineheight = 0.9) +
  facet_wrap(~outcome) + scale_fill_manual(values = sup_cols, drop = FALSE, guide = "none") +
  scale_x_discrete(labels = age_display) + scale_y_continuous(limits = c(0, 62), expand = c(0, 0)) +
  labs(tag = "B", title = "DM + HTN + CKD: contribution of age groups to the change after all-seven exclusion",
       subtitle = "Labels: risk with all-seven records retained → excluded (same v3 target); events/cases in the v3 cohort",
       x = "Age group (years)", y = "Share of the change in\noverall marginal risk (%)") + theme_rev(9) +
  theme(panel.spacing.x = unit(8, "mm"), plot.tag = element_text(face = "bold", size = 13))
v3_save_figure(gS1 / gS2 + plot_layout(heights = c(1.15, 1)), sfig_dir, "SF_Support_Contribution_Overall_and_Change", 240, 200)
readr::write_csv(dplyr::bind_rows(dplyr::mutate(pa, panel = "A") |> dplyr::mutate(dplyr::across(where(is.factor), as.character)),
                                  dplyr::mutate(pb, panel = "B") |> dplyr::mutate(dplyr::across(where(is.factor), as.character))),
                 file.path(sfig_dir, "SF_Support_Contribution_plotted_values.csv"))
## Sensitivity forest (overall RR by set).
sens_sets <- list(
  hosp = c("PRIMARY_hosp", "hosp_A_TA", "hosp_B_TB", "hosp_C_TC", "H_H2_log", "H_H0", "H_H2_k15", "H_H2_sp_x0.25", "H_H2_sp_x4", "H_H2_age15plus",
           "PRIMARY_on_hosp_15", "H_H2_C1", "PRIMARY_on_hosp_c1", "hosp_E_TE", "hosp_B_TCC"),
  death84 = c("PRIMARY_death84", "death84_A_TA", "death84_B_TB", "death84_C_TC", "M_unr_log", "M_unr_log_identical", "M_84d_age", "M_84d_log_k20",
              "M_84d_log_fs_global", "M_84d_log_fs_original", "death84_E_TE", "death84_B_TCC"))
sens_plot <- function(o, title, xl, br) {
  d <- st4 |> dplyr::filter(outcome_id == o, set_id %in% sens_sets[[o]], core_profile != "None") |>
    dplyr::mutate(model = factor(label, levels = rev(unique(label[match(sens_sets[[o]], set_id)]))),
                  core_profile = factor(profile_display[core_profile], levels = profile_display[-1]), primary = grepl("^PRIMARY_(hosp|death84)$", set_id),
                  lo = pmax(rr_lower, xl[1]), hi = pmin(rr_upper, xl[2]))
  ggplot(d, aes(y = model)) + geom_vline(xintercept = 1, linewidth = 0.3, colour = ink_muted) +
    geom_segment(aes(x = lo, xend = hi, yend = model, colour = primary), linewidth = 0.45) + geom_point(aes(x = rr, colour = primary), size = 1.4) +
    facet_grid(. ~ core_profile, labeller = label_wrap_gen(width = 9)) + scale_x_log10(limits = xl, breaks = br, labels = as.character(br)) +
    scale_colour_manual(values = c(`TRUE` = "#1F5FA8", `FALSE` = "#555555"), guide = "none") +
    labs(title = title, x = "Marginal RR vs None (log scale)", y = NULL) + theme_rev(8) +
    theme(panel.spacing.x = unit(1.6, "mm"), axis.text.x = element_text(size = 6.5), axis.text.y = element_text(size = 7),
          strip.text = element_text(size = 7.5, lineheight = 0.9), panel.grid.major.y = element_line(linewidth = 0.2, colour = grid_col))
}
save_figure(sens_plot("death84", "Death within 84 days: sensitivity analyses", c(1, 150), c(1, 10, 100)),
            "SF_Sensitivity_Overall_RR_Death84d_v3", 260, 120, dir = sfig_dir, formats = c("pdf", "png"))
save_figure(sens_plot("hosp", "Hospitalisation: sensitivity analyses", c(1, 10), c(1, 2, 4, 8)),
            "SF_Sensitivity_Overall_RR_Hospitalisation_v3", 260, 130, dir = sfig_dir, formats = c("pdf", "png"))
## Copies: data-quality figures, diagnostics, timing audits (unchanged population/estimand notes in legends).
copies <- c(SF_DQ1_Infant_Comorbidity_Recording = file.path(pm3_dir, "data_quality/figures/SF_DQ1_Infant_Comorbidity_Recording"),
            SF_DQ2_All_Seven_Positive_Pattern = file.path(pm3_dir, "data_quality/figures/SF_DQ2_All_Seven_Positive_Pattern"),
            SF_Model_Calibration_v3 = file.path(pm3_dir, "diagnostics/figures/SF_v3_Model_Calibration"),
            SF_Model_Smooths_v3 = file.path(pm3_dir, "diagnostics/figures/SF_v3_Model_Smooths"),
            SF_Age_Curves_Extrapolation_v3 = file.path(pm3_dir, "diagnostics/figures/SF_v3_Age_Curves_Extrapolation"),
            SF_Mortality_Timing_Audit = "03_Output/mortality_timing_audit/figures/Figure_mortality_timing_audit",
            SF_Mortality_Timing_by_Year = "03_Output/mortality_timing_audit/figures/FigureS_mortality_timing_by_year",
            SF_Hospitalisation_Timing_Audit = "03_Output/hospitalisation_timing_audit/figures/Figure_hospitalisation_timing_audit")
for (nm in names(copies)) for (ext in c("pdf", "png")) file.copy(paste0(copies[[nm]], ".", ext), file.path(sfig_dir, paste0(nm, ".", ext)), overwrite = TRUE)
ck$add("Supplementary", "Copied figures present (pdf + png)", 2 * length(copies),
       sum(file.exists(file.path(sfig_dir, paste0(rep(names(copies), each = 2), c(".pdf", ".png"))))))

## ============================================================
## Supplementary legends
## ============================================================
sl <- function(stem, title, text) write_legend(paste0("Supplementary Figure. ", title), text, stem)
sl("SF_Cohort_Flowchart_v3", "Selection of the primary analytical population and the outcome-specific cohorts",
   paste0("Cohort selection from SINAN chikungunya notifications, 2015–2025. Confirmed cases with onset (or notification) in 2017 or later, valid ",
          "age and sex, and recorded DM, HTN and CKD status formed the core-3 eligible population. Two post hoc data-quality restrictions were then ",
          "applied: exclusion of infants aged <1 year and of records with all seven SINAN underlying-condition fields recorded as yes; the box ",
          "gives mutually exclusive counts, with records meeting both criteria counted once. Hospitalisation and mortality cohorts were derived ",
          "independently from the primary analytical population. The mortality cohort includes cases with a resolved outcome (EVOLUCAO 1, 2 or 3); ",
          "one chikungunya-attributed death recorded before symptom onset was excluded, and ", n_late, " chikungunya-attributed deaths more than ",
          "84 days after onset were retained as non-events (stated in the figure footnote). Cured cases and deaths from other causes are non-events ",
          "irrespective of case-closure date."))
sl("SF_DQ1_Infant_Comorbidity_Recording", "Recording of underlying conditions in infants",
   paste0("(A) Recorded prevalence (% of records with the field recorded yes or no) of the seven SINAN underlying conditions by detailed age band ",
          "in the core-3 eligible cohort before the post hoc restrictions. (B) Distribution of the number of the seven conditions recorded as yes ",
          "among records with all seven recorded, by age group; open markers denote no records. (C) Infant records by age band, with records ",
          "whose raw age code is exactly one day (NU_IDADE_N = 2001). The patterns suggest inaccurate infant comorbidity recording, possibly ",
          "including maternal-condition recording and age-coding anomalies; they do not establish that individual records are erroneous."))
sl("SF_DQ2_All_Seven_Positive_Pattern", "Records with all seven underlying-condition fields recorded as yes",
   paste0("Core-3 eligible cohort. (A) All-seven-positive records (% of eligible, Wilson 95% CI) by calendar year. (B) By state of residence ",
          "(states with >= 1,000 eligible cases). (C) Share of DM + HTN + CKD records with the all-seven pattern by age group. (D) Cumulative share ",
          "of all-seven records in the top-ranked notifying municipalities, compared with the share expected if these records were distributed in ",
          "proportion to eligible cases (median and 95% range of 1,000 multinomial simulations). The rise at seven conditions, the young age ",
          "profile, low event rates and wide geographic spread suggest block-wise completion of the underlying-condition section; some flagged ",
          "patients may genuinely have all seven conditions."))
sl("SF_Model_Calibration_v3", "Calibration of the primary and comparator models",
   paste0("Observed / expected events (95% CI) by fine age band (A) and profile (B) for the primary models (hospitalisation H2 on age; death ",
          "within 84 days H0 on log(1 + age)) and their identical-cohort comparators (H2 on log(1 + age); H0 on age). Profile calibration holds by ",
          "construction. H2 is calibrated within 1% in every reporting age group but misfits single years within 1–4 years."))
sl("SF_Model_Smooths_v3", "Fitted age smooths and profile-specific deviations",
   "Partial effects (log-odds, 95% CI) of the common age smooths of the mortality models (age and log(1 + age)) and of H2, and the H2 profile-specific age deviations.")
sl("SF_Age_Curves_Extrapolation_v3", "Model-based risk by single year of age and the ages with observed data",
   paste0("Standardised risk by single year of age for each profile from the primary models (95% interval from 1,000 draws), with a rug marking ",
          "ages at which at least one case of that profile was observed. Where a rare profile has no data (mostly below 5–15 years), the curve ",
          "is a model extrapolation."))
sl("SF_Age_Specific_Marginal_RR_Hospitalisation_v3", "Age-specific marginal risk ratios of hospitalisation by multimorbidity profile",
   paste0("Marginal RR vs None within each age group from the primary hospitalisation model (H2). Coloured markers: cells with at least 10 events and ",
          "10 non-events. Open grey markers: sparse cells (model-based). ", models_text, "95% CIs from 4,000 draws; intervals clipped at the axis limits."))
sl("SF_Age_Specific_Marginal_RR_Death84d_v3", "Age-specific marginal risk ratios of chikungunya-attributed death within 84 days by multimorbidity profile",
   paste0("As for hospitalisation, from the primary mortality model (H0, s(log(1 + age), k = 10)). Because the mortality model has no profile-by-age ",
          "interaction, age-specific RRs vary only through the standardisation population and the logistic scale. Many cells have no observed deaths."))
sl("SF_Support_Contribution_Overall_and_Change", "Empirical support behind the overall marginal risks and behind their change after all-seven exclusion",
   paste0("(A) Share of each profile's overall marginal risk contributed by each age group, shaded by the empirical support of that age × profile ",
          "cell in the v3 cohort (adequate: >= 10 events and >= 10 non-events). (B) For DM + HTN + CKD, the share of the change in the overall ",
          "marginal risk between the model fitted with all-seven-positive records retained and the v3 primary model (both standardised to the v3 ",
          "population) contributed by each age group. The two panels answer different questions: (A) where the overall risk comes from; (B) where ",
          "the increase after all-seven exclusion arises. For hospitalisation, most of the increase arises in young, sparsely supported age groups. ",
          "Values in ST8."))
sl("SF_Sensitivity_Overall_RR_Death84d_v3", "Sensitivity analyses: overall marginal risk ratios of chikungunya-attributed death within 84 days",
   paste0("Marginal RR (95% CI) vs None by profile across the primary model (blue) and sensitivity sets (grey): the 2 × 2 population / all-seven ",
          "exclusion scenarios (own populations), unrestricted endpoint, identical cohort, age (years) smooth, k = 20, two age-by-profile interaction ",
          "models, all-fourteen-positive exclusion and non-core adjustment (Model B). Ordering is stable; magnitudes of multimorbidity RRs depend on ",
          "the population restrictions and on whether age-by-profile interaction is allowed. Axis truncated at 150."))
sl("SF_Sensitivity_Overall_RR_Hospitalisation_v3", "Sensitivity analyses: overall marginal risk ratios of hospitalisation",
   paste0("Marginal RR (95% CI) vs None by profile: primary H2 (blue); 2 × 2 scenarios; H2 on log(1 + age); H0; k = 15; profile-deviation smoothing ",
          "× 1/4 and × 4; refits on ages >= 15 and on state-years with >= 70% hospitalisation recording, each beside the primary model on the same ",
          "target; all-fourteen exclusion; non-core adjustment (Model B)."))
for (f in c("03_Output/mortality_timing_audit/legends/Figure_mortality_timing_audit_title_legend",
            "03_Output/mortality_timing_audit/legends/FigureS_mortality_timing_by_year_title_legend",
            "03_Output/hospitalisation_timing_audit/legends/Figure_hospitalisation_timing_audit_title_legend"))
  for (ext in c(".docx", ".md")) if (file.exists(paste0(f, ext))) file.copy(paste0(f, ext), file.path(leg_dir, paste0("SF_", basename(f), ext)), overwrite = TRUE)
writeLines(c("# Note on the timing-audit supplementary figures (v3)", "",
             paste("The mortality and hospitalisation timing audits (SF_Mortality_Timing_Audit, SF_Mortality_Timing_by_Year,",
                   "SF_Hospitalisation_Timing_Audit) were produced on the v2 eligible population (all ages, all-seven records retained).",
                   "They document the endpoint definitions and are reused unchanged; the v3 restrictions remove 41 deaths within 84 days",
                   "(all infants) and no late or invalid-timing deaths (cohorts/1_3b).")),
           file.path(leg_dir, "SF_Timing_Audits_v3_population_note.md"))

## ============================================================
## Cross-output checks and inventory
## ============================================================
ck$add("Cross-output", "Figure 1 plotted values = estimate files (risk, RR, RD and CIs; < 1e-12)", TRUE,
       lt(max(abs(c(f1_plot$marginal_risk - overall$risk, f1_plot$marginal_rr_upper - overall$rr_upper, f1_plot$marginal_rd_lower_pp - overall$rd_vs_none_lower_pp))), 1e-12))
ck$add("Cross-output", "Figure 1 displayed text = rounded estimates (one decimal; death per 10,000)", TRUE,
       all(f1_plot$displayed_rr[f1_plot$core_profile != "None"] == ci_txt(f1_plot$marginal_rr, f1_plot$marginal_rr_lower, f1_plot$marginal_rr_upper, 1)[f1_plot$core_profile != "None"]))
f2j <- f2_plot |> dplyr::inner_join(dplyr::select(age_est, model_id, age_group, core_profile, e = std_risk_pct, l = std_risk_lower_pct, u = std_risk_upper_pct),
                                    by = c("model_id", "age_group", "core_profile"))
ck$add("Cross-output", "Figure 2 plotted values = age-specific estimate file (< 1e-12)", TRUE,
       nrow(f2j) == nrow(f2_plot) && lt(max(abs(c(f2j$marginal_risk_pct - f2j$e, f2j$marginal_risk_lower_pct - f2j$l, f2j$marginal_risk_upper_pct - f2j$u))), 1e-12))
ck$add("Cross-output", "ST1 counts sum to v3 cohort N and events", paste(N_h, E_h, N_d, E_d, sep = ","),
       paste(sum(st1$cases[grepl("^Hosp", st1$outcome)]), sum(st1$events[grepl("^Hosp", st1$outcome)]),
             sum(st1$cases[!grepl("^Hosp", st1$outcome)]), sum(st1$events[!grepl("^Hosp", st1$outcome)]), sep = ","))
ck$add("Cross-output", "ST1/ST2/ST3 reproduce the estimate files (< 1e-12)", TRUE,
       lt(max(abs(c(st1$marginal_absolute_risk_pct / 100 - overall$risk[match(paste(st1$model_id, st1$core_profile), paste(overall$model_id, overall$core_profile))],
                    st2$marginal_absolute_risk_pct - age_est$std_risk_pct[match(paste(st2$model_id, st2$age_group, st2$core_profile),
                                                                               paste(age_est$model_id, age_est$age_group, age_est$core_profile))],
                    st3$rd_pp - con$rd_pp))), 1e-12))
pngs <- list.files(c(fig_dir, sfig_dir), pattern = "\\.png$", full.names = TRUE)
dpi_ok <- vapply(pngs, function(p) { d <- dim(png::readPNG(p, native = TRUE)); d[2] >= 3000 }, logical(1))
ck$add("Cross-output", "All main and supplementary PNGs are high resolution (>= 3,000 px wide)", TRUE, all(dpi_ok))
ck$add("Cross-output", "Table 1 (tables/) not modified by this script", TRUE,
       identical(t1_md5_before, unname(tools::md5sum(list.files(file.path(pm3_dir, "tables"), full.names = TRUE)))))
inv <- tibble::tibble(file = list.files(c(fig_dir, sfig_dir, stab_dir, leg_dir, file.path(pm3_dir, "tables")), full.names = TRUE)) |>
  dplyr::mutate(file = sub(paste0("^", pm3_dir, "/"), "", file), type = tools::file_ext(file), item = sub("\\.(pdf|png|csv|docx|md)$", "", basename(file)))
readr::write_csv(inv, file.path(sup_dir, "SUPPLEMENTARY_INVENTORY_files.csv"))
writeLines(utils::capture.output(utils::sessionInfo()), file.path(pm3_dir, "validation", "sessionInfo_98.txt"))
ck$write()
log98("done")
