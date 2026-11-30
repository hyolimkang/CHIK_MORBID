# ---------------------------------------------------------------------------
# 71_figure2_three_panel.R
#
# Figure 2 redesigned as three panels (co-author revision, round 1):
#   A  hospitalisation - None and single-condition profiles (DM, HTN, CKD)
#   B  hospitalisation - None and the four multimorbidity profiles
#   C  chikungunya-attributed death - all eight profiles
# A and B side by side (identical log10 y-axis limits and breaks; the same None
# estimates repeated in both), C full width below. Revised paediatric age
# groups (scheme A: <1, 1-14, 15-39, 40-59, 60-74, 75+; script 68).
#
# No estimation here: values are read from the validated script-68 output
# (g-computation within age groups with the original 4,000 coefficient draws)
# and plotted unchanged. Display rule unchanged: None always shown; any other
# age x profile cell needs >= 10 events and >= 10 non-events. Lines join only
# estimates in adjacent displayed age groups.
#
# PANEL C IS PROVISIONAL. It shows the current mortality endpoint (all
# SINAN-recorded chikungunya-attributed deaths, model H0). Once the mortality
# endpoint is agreed (unrestricted vs 84-day; script 66) and H0 refitted if
# necessary, point MORTALITY_ESTIMATES at the new age-specific estimates (same
# columns as 4a_age_specific_marginal_estimates_A_and_B.csv), set
# PANEL_C_FINAL <- TRUE and rerun; the file stem and panel note update.
#
# Reads : 03_Output/primary_models_H2_H0_revision1/age_groups/4a_age_specific_marginal_estimates_A_and_B.csv
#         03_Output/primary_models_H2_H0_final/estimates/overall_standardised_risks.csv (identity check)
# Writes: 03_Output/primary_models_H2_H0_revision1/{figures,legends,validation}/ (new files only)
# ---------------------------------------------------------------------------

suppressPackageStartupMessages({
  library(dplyr); library(readr); library(ggplot2); library(patchwork)
})
options(warn = 1)
source("02_Script/primary_models_functions.R")
source("02_Script/figure_revision_theme.R")

rev_dir <- "03_Output/primary_models_H2_H0_revision1"
fig_dir <- file.path(rev_dir, "figures"); leg_dir <- file.path(rev_dir, "legends"); val_dir <- file.path(rev_dir, "validation")
HOSP_ESTIMATES <- file.path(rev_dir, "age_groups", "4a_age_specific_marginal_estimates_A_and_B.csv")
MORTALITY_ESTIMATES <- HOSP_ESTIMATES          # replace after the mortality endpoint decision
PANEL_C_FINAL <- FALSE
SCHEME <- "A"
min_events <- 10
stem <- if (PANEL_C_FINAL) "Figure2_ThreePanel_Marginal_Absolute_Risk_REVISED" else
  "Figure2_ThreePanel_Marginal_Absolute_Risk_REVISED_PanelC_PROVISIONAL"
fig_w <- 183; fig_h <- 190                     # double-column width (mm)

checks <- list()
add_check <- function(check, expected, observed) {
  e <- paste(as.character(expected), collapse = ","); o <- paste(as.character(observed), collapse = ",")
  checks[[length(checks) + 1]] <<- tibble::tibble(check = check, expected = e, observed = o, pass = identical(e, o))
}

## ---- Inputs ----
lv <- age_schemes[[SCHEME]]$levels
age_display <- c("<1" = "<1", "1-14" = "1–14", "15-39" = "15–39", "40-59" = "40–59", "60-74" = "60–74", "75+" = "≥75")
rd <- function(path, model) readr::read_csv(path, show_col_types = FALSE) |>
  dplyr::filter(scheme == SCHEME, model_id == model)
h <- rd(HOSP_ESTIMATES, "hospitalisation_H2")
m <- rd(MORTALITY_ESTIMATES, "mortality_H0")
add_check("Hospitalisation cells read (6 age groups x 8 profiles)", 48, nrow(h))
add_check("Death cells read (6 age groups x 8 profiles)", 48, nrow(m))
add_check("Age groups are the revised scheme", paste(lv, collapse = "|"),
          paste(unique(c(h$age_group, m$age_group))[order(match(unique(c(h$age_group, m$age_group)), lv))], collapse = "|"))
rule <- function(d) d$core_profile == "None" | (d$n_events >= min_events & d$n_nonevents >= min_events)
add_check("Display flag reproduces the retained rule (None always; >=10 events and >=10 non-events)", "TRUE,TRUE",
          c(identical(rule(h), h$displayed_in_figure2), identical(rule(m), m$displayed_in_figure2)))

## Overall = population-weighted age-specific (point estimates) - confirms the
## input is the validated script-68 output. Tolerance 1e-6 = the point-estimate
## tolerance accepted for the reconstructed models (script 67): reconstructed H0
## point estimates differ from canonical by <= 3.5e-8 (H2 by ~1e-12); CIs match to 1e-12.
canon <- readr::read_csv(file.path(pm_dir, "estimates", "overall_standardised_risks.csv"), show_col_types = FALSE)
ident <- function(d, model) {
  w <- d |> dplyr::distinct(age_group, n_target_age) |> dplyr::mutate(w = n_target_age / sum(n_target_age))
  o <- d |> dplyr::left_join(w, by = c("age_group", "n_target_age")) |> dplyr::group_by(core_profile) |>
    dplyr::summarise(risk = sum(w * marginal_risk_pct) / 100)   # canonical file stores proportions
  cr <- dplyr::filter(canon, model_id == model)
  max(abs(o$risk[match(cr$core_profile, o$core_profile)] / cr$risk - 1))
}
add_check("Weighted age-specific risks reproduce canonical overall risks (H2, rel. diff < 1e-6)", TRUE,
          ident(h, "hospitalisation_H2") < 1e-6)
if (!PANEL_C_FINAL) add_check("Weighted age-specific risks reproduce canonical overall risks (H0, rel. diff < 1e-6)", TRUE,
                              ident(m, "mortality_H0") < 1e-6)

## ---- Visual encoding (fixed per profile across all panels) ----
## Colours: Okabe-Ito profile palette used in every manuscript figure.
## Shapes: script-64 scheme, except DM+HTN+CKD (solid circle -> solid square),
## which otherwise duplicated None's solid circle in Panels B and C.
pal <- profile_colours
shp <- c("None" = 21, "DM" = 24, "HTN" = 22, "CKD" = 23, "DM+HTN" = 25, "DM+CKD" = 4, "HTN+CKD" = 23, "DM+HTN+CKD" = 22)
solid <- c("None" = TRUE, "DM" = FALSE, "HTN" = FALSE, "CKD" = FALSE, "DM+HTN" = FALSE, "DM+CKD" = FALSE,
           "HTN+CKD" = TRUE, "DM+HTN+CKD" = TRUE)
fills <- ifelse(solid, pal, "white")
add_check("Shape x fill combination unique for every profile", 8,
          nrow(dplyr::distinct(tibble::tibble(s = shp, f = solid & shp != 4))))
st <- list(line_w = 0.4, line_alpha = 0.45, ci_w = 0.42, ci_alpha = 0.8, pt = 1.7, stroke = 0.55)
single <- c("None", "DM", "HTN", "CKD")
multi <- c("None", "DM+HTN", "DM+CKD", "HTN+CKD", "DM+HTN+CKD")

## Plot data: displayed cells only; 'run' increments when an age group is
## skipped, so lines never bridge an unsupported (or absent) age group.
prep <- function(d, profs, panel, step) {
  off <- setNames((seq_along(profs) - (length(profs) + 1) / 2) * step, profs)
  d |>
    dplyr::filter(core_profile %in% profs, displayed_in_figure2) |>
    dplyr::mutate(panel = panel, age_idx = match(age_group, lv),
                  core_profile = factor(core_profile, levels = core_profile_levels)) |>
    dplyr::arrange(core_profile, age_idx) |>
    dplyr::group_by(core_profile) |>
    dplyr::mutate(run = cumsum(c(1, diff(age_idx) != 1))) |>
    dplyr::ungroup() |>
    dplyr::mutate(x = age_idx + off[as.character(core_profile)])
}
pA <- prep(h, single, "A", 0.15)
pB <- prep(h, multi, "B", 0.13)
pC <- prep(m, core_profile_levels, "C", 0.075)

## Common hospitalisation axis for A and B (from all displayed hospitalisation cells).
nice <- c(0.01, 0.02, 0.05, 0.1, 0.2, 0.5, 1, 2, 5, 10, 20, 50, 100)
log_lim <- function(lo, hi) {   # lower limit snaps to a labelled break when one is close below
  l <- min(lo) / 1.08; snap <- max(nice[nice <= l])
  c(if (l / snap <= 1.35) snap else min(lo) / 1.12, max(hi) * 1.12)
}
hAB <- dplyr::bind_rows(pA, pB)
lim_h <- log_lim(hAB$marginal_risk_lower_pct, hAB$marginal_risk_upper_pct)
lim_m <- log_lim(pC$marginal_risk_lower_pct, pC$marginal_risk_upper_pct)
brk_h <- nice[nice >= lim_h[1] & nice <= lim_h[2]]
brk_m <- nice[nice >= lim_m[1] & nice <= lim_m[2]]
lab_pct <- function(x) paste0(format(x, drop0trailing = TRUE, scientific = FALSE, trim = TRUE), "%")

risk_panel <- function(pd, limits, breaks, tag, title, subtitle = NULL) {
  stopifnot(min(pd$marginal_risk_lower_pct) >= limits[1], max(pd$marginal_risk_upper_pct) <= limits[2])
  ggplot(pd, aes(x = x, y = marginal_risk_pct, colour = core_profile, shape = core_profile, fill = core_profile)) +
    ## show.legend = TRUE draws keys for profiles absent from a panel, so the
    ## three panel legends are identical and collect into one.
    geom_line(aes(group = interaction(core_profile, run)), linewidth = st$line_w, alpha = st$line_alpha,
              show.legend = TRUE) +
    geom_linerange(aes(ymin = marginal_risk_lower_pct, ymax = marginal_risk_upper_pct),
                   linewidth = st$ci_w, alpha = st$ci_alpha, show.legend = TRUE) +
    geom_point(size = st$pt, stroke = st$stroke, show.legend = TRUE) +
    scale_x_continuous(breaks = seq_along(lv), labels = unname(age_display[lv]),
                       limits = c(0.5, length(lv) + 0.5), expand = c(0, 0)) +
    scale_y_log10(breaks = breaks, limits = limits, labels = lab_pct) +
    scale_colour_manual(values = pal, labels = profile_display, limits = core_profile_levels, drop = FALSE,
                        name = "Multimorbidity profile") +
    scale_shape_manual(values = shp, labels = profile_display, limits = core_profile_levels, drop = FALSE,
                       name = "Multimorbidity profile") +
    scale_fill_manual(values = fills, labels = profile_display, limits = core_profile_levels, drop = FALSE,
                      name = "Multimorbidity profile") +
    labs(tag = tag, title = title, subtitle = subtitle, x = "Age group (years)",
         y = "Marginal absolute risk (%, log scale)") +
    theme_rev(base_size = 8) +
    theme(axis.text.x = element_text(size = 7.6, colour = ink, margin = margin(t = 2)),
          panel.grid.major.x = element_blank(),
          panel.grid.major.y = element_line(linewidth = 0.25, colour = "#E6E6E6"),
          plot.subtitle = element_text(size = 7, colour = ink_soft, margin = margin(b = 4)))
}
c_note <- if (PANEL_C_FINAL) NULL else
  "PROVISIONAL: current endpoint (all recorded chikungunya-attributed deaths); to be finalised after the mortality endpoint is agreed"
gA <- risk_panel(pA, lim_h, brk_h, "A", "Hospitalisation: None and single conditions")
gB <- risk_panel(pB, lim_h, brk_h, "B", "Hospitalisation: None and multimorbidity")
gC <- risk_panel(pC, lim_m, brk_m, "C", "Chikungunya-attributed death: all profiles", c_note)
if (!PANEL_C_FINAL) gC <- gC + theme(plot.subtitle = element_text(size = 7, colour = "#B2182B", face = "bold",
                                                                  margin = margin(b = 4)))

fig <- ((gA | gB) / gC) +
  plot_layout(heights = c(1, 1.05), guides = "collect") &
  theme(plot.title = element_text(face = "bold", size = 8.2, colour = ink, margin = margin(b = 4)),
        plot.title.position = "plot", plot.tag.position = "topleft",
        plot.tag = element_text(face = "bold", size = 11, colour = ink, margin = margin(r = 2)),
        legend.position = "bottom", legend.justification = "center", legend.box.margin = margin(t = 0),
        legend.title = element_text(size = 7.6, face = "bold", colour = ink, margin = margin(r = 6)),
        legend.text = element_text(size = 7.4, margin = margin(r = 6)),
        plot.margin = margin(5, 7, 3, 5)) &
  guides(colour = guide_legend(nrow = 2, byrow = TRUE, override.aes = list(linewidth = 0.45)),
         shape = guide_legend(nrow = 2, byrow = TRUE), fill = guide_legend(nrow = 2, byrow = TRUE))
save_figure(fig, stem, width = fig_w, height = fig_h, dir = fig_dir, formats = c("pdf", "png"))

## ---- Checks on what was drawn ----
bA <- ggplot_build(gA); bB <- ggplot_build(gB); bC <- ggplot_build(gC)
pts <- function(b, panel) {   # point layer = 3rd layer
  b$data[[3]] |> dplyr::transmute(panel = panel, x, y = 10^y, colour, shape, fill)
}
drawn <- dplyr::bind_rows(pts(bA, "A"), pts(bB, "B"), pts(bC, "C"))
plotted <- dplyr::bind_rows(pA, pB, pC)
add_check("Points drawn = displayed cells (A, B, C)",
          paste(nrow(pA), nrow(pB), nrow(pC)),
          paste(sum(drawn$panel == "A"), sum(drawn$panel == "B"), sum(drawn$panel == "C")))
add_check("Drawn y values equal input estimates (rel. diff < 1e-12)", TRUE,
          max(abs(sort(drawn$y) / sort(plotted$marginal_risk_pct) - 1)) < 1e-12)
noneA <- dplyr::filter(pA, core_profile == "None"); noneB <- dplyr::filter(pB, core_profile == "None")
add_check("None estimates and CIs identical in Panels A and B", TRUE,
          identical(noneA[, c("age_group", "marginal_risk_pct", "marginal_risk_lower_pct", "marginal_risk_upper_pct")],
                    noneB[, c("age_group", "marginal_risk_pct", "marginal_risk_lower_pct", "marginal_risk_upper_pct")]))
add_check("None shown in every age group in A, B and C", "6,6,6",
          paste(nrow(noneA), nrow(noneB), sum(pC$core_profile == "None"), sep = ","))
yr <- function(b) b$layout$panel_params[[1]]$y.range
add_check("Panels A and B share identical y-axis range and breaks", TRUE,
          identical(yr(bA), yr(bB)) &&
            identical(bA$layout$panel_params[[1]]$y$breaks, bB$layout$panel_params[[1]]$y$breaks))
add_check("Panels A and B share identical x-axis", TRUE,
          identical(bA$layout$panel_params[[1]]$x.range, bB$layout$panel_params[[1]]$x.range))
enc <- drawn |> dplyr::mutate(xk = round(x, 6)) |>
  dplyr::left_join(plotted |> dplyr::transmute(panel, xk = round(x, 6), prof = as.character(core_profile)),
                   by = c("panel", "xk")) |>
  dplyr::distinct(prof, colour, shape, fill)
add_check("Every drawn point matched to one profile", 0, sum(is.na(enc$prof)))
add_check("Each drawn profile has one colour/shape/fill across all panels", dplyr::n_distinct(enc$prof), nrow(enc))
add_check("Drawn encodings equal the fixed profile palette/shapes", TRUE,
          all(enc$colour == pal[enc$prof] & enc$shape == shp[enc$prof] & enc$fill == fills[enc$prof]))
lines_ok <- vapply(list(bA, bB, bC), function(b) {
  l <- b$data[[1]]
  all(tapply(round(l$x), l$group, function(z) all(diff(sort(z)) == 1)))
}, logical(1))
add_check("Lines join adjacent displayed age groups only (A, B, C)", "TRUE,TRUE,TRUE", lines_ok)
add_check("All 95% CIs inside axis limits (no clipping)", TRUE,
          all(hAB$marginal_risk_lower_pct >= lim_h[1], hAB$marginal_risk_upper_pct <= lim_h[2],
              pC$marginal_risk_lower_pct >= lim_m[1], pC$marginal_risk_upper_pct <= lim_m[2]))
png_dim <- dim(png::readPNG(file.path(fig_dir, paste0(stem, ".png")), native = TRUE))
add_check("PNG is 600 dpi at 183 mm (width px within 1 of 183/25.4*600)", TRUE,
          abs(png_dim[2] - fig_w / 25.4 * 600) <= 1)
add_check("PDF written", TRUE, file.exists(file.path(fig_dir, paste0(stem, ".pdf"))))
add_check("Validated Figure 2 (two-panel) left unchanged on disk", TRUE,
          file.exists(file.path(fig_dir, "Figure2_Age_Specific_Marginal_Risks_REVISED.pdf")))

## Plotted values (one row per displayed point; None appears in A and B).
pv <- plotted |>
  dplyr::transmute(panel, outcome, model_id, age_group, core_profile = as.character(core_profile),
                   n_cases, n_events, n_nonevents, marginal_risk_pct, marginal_risk_lower_pct, marginal_risk_upper_pct,
                   marginal_rr, marginal_rr_lower, marginal_rr_upper, marginal_rd_pp, marginal_rd_lower_pp, marginal_rd_upper_pp,
                   line_segment = run,
                   status = ifelse(panel == "C" & !PANEL_C_FINAL, "provisional", "final"))
readr::write_csv(pv, file.path(fig_dir, paste0(stem, "_plotted_values.csv")))
hidden <- dplyr::bind_rows(h, m) |> dplyr::filter(!displayed_in_figure2) |>
  dplyr::transmute(outcome, age_group, core_profile, n_cases, n_events, n_nonevents, support_category)
readr::write_csv(hidden, file.path(fig_dir, paste0(stem, "_cells_not_displayed.csv")))
add_check("Displayed + hidden cells = 96", 96, nrow(dplyr::distinct(pv, outcome, age_group, core_profile)) + nrow(hidden))

## ---- Legend ----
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
hid_txt <- function(d, profs) {
  never <- profs[vapply(profs, function(p) !any(d$displayed_in_figure2[d$core_profile == p]), logical(1))]
  if (length(never)) paste0(" (", paste(profile_display[never], collapse = ", "),
                            " did not meet it in any age group for either outcome and ",
                            ifelse(length(never) > 1, "are", "is"), " not drawn)") else ""
}
title2 <- "Figure 2. Age-specific marginal absolute risks of hospitalisation and chikungunya-attributed death by multimorbidity profile"
leg2 <- paste0(
  "Marginal absolute risk (%) by age group of (A) hospitalisation for cases with none of the three conditions (None) ",
  "and for single-condition profiles (DM, HTN, CKD); (B) hospitalisation for None and the four multimorbidity profiles; ",
  "(C) chikungunya-attributed death for all eight profiles. Hospitalisation: 776,072 cases with recorded hospitalisation ",
  "status (25,363 hospitalisations); death: 983,947 cases with recorded outcome (1,050 deaths). Profiles are the mutually ",
  "exclusive combinations of diabetes (DM), hypertension (HTN) and chronic kidney disease (CKD). Age groups are ",
  paste(age_display[lv], collapse = ", "), " years. Marginal absolute risks were obtained by g-computation within each ",
  "age group from the primary models (hospitalisation: penalised logistic GAM with a common smooth function of age and ",
  "penalised profile-specific age deviations; death: common smooth function of age without profile-by-age interaction; ",
  "both adjusted for sex and notification year with a state random effect): every profile was assigned the observed exact ",
  "age, sex, notification year and state of all cases in the age group, and predicted risks were averaged. Error bars are ",
  "95% confidence intervals from 4,000 parametric draws of the model coefficients, the draws used for Figure 1. Panels A ",
  "and B share the same logarithmic vertical axis and show the same None estimates; Panel C has its own logarithmic axis. ",
  "None is shown in every age group; other age × profile cells are shown only with at least 10 events and at least 10 ",
  "non-events", hid_txt(dplyr::bind_rows(h, m), c("DM", "HTN", "CKD", "DM+HTN", "DM+CKD", "HTN+CKD", "DM+HTN+CKD")),
  ". Lines connect estimates in adjacent displayed age groups only and are not drawn across age groups that are not ",
  "displayed. Estimates for all cells, including those not displayed, are in Supplementary Table S[X].")
write_legend(title2, leg2, file.path(leg_dir, paste0(stem, "_Title_and_Legend.docx")))
writeLines(c(paste0("**", title2, "**"), "", leg2, "",
             if (!PANEL_C_FINAL) c("_Panel C is provisional (current endpoint, all SINAN-recorded chikungunya-attributed deaths; ",
                                   "model H0). Finalise after the mortality endpoint is agreed and H0 refitted if necessary._") else NULL),
           file.path(leg_dir, paste0(stem, "_Title_and_Legend.md")), useBytes = TRUE)

validation <- dplyr::bind_rows(checks)
readr::write_csv(validation, file.path(val_dir, "figure2_three_panel_checks.csv"))
print(as.data.frame(validation), right = FALSE)
cat(sprintf("Hospitalisation axis (A, B): %.3g-%.3g%%, breaks %s\nDeath axis (C): %.3g-%.3g%%, breaks %s\n",
            lim_h[1], lim_h[2], paste(brk_h, collapse = ", "), lim_m[1], lim_m[2], paste(brk_m, collapse = ", ")))
if (!all(validation$pass)) stop("Figure 2 checks failed - see ", file.path(val_dir, "figure2_three_panel_checks.csv"))
