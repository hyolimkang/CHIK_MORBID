# ---------------------------------------------------------------------------
# ref7_9profiles/r9_67_flowchart.R   (adapted from 22_figure_cohort_flow.R)
#
# Cohort-selection flowchart for the nine-profile analysis. Same filters,
# layout and colours as the original flowchart (22_figure_cohort_flow.R, whose
# outputs in 03_Output/figures/ are not modified), with one additional step:
# eligible cases with no DM, HTN or CKD whose additional-condition status is
# unclassifiable (no condition recorded and at least one of the four other
# fields missing / unknown / invalid) are excluded before the outcome cohorts
# are formed. Missing values are never recoded as absent.
#
# All Ns are derived from the individual records; the analysis Ns are taken
# from r9_build_cohorts() (the cohorts the models were fitted on) and checked
# against the stored inclusion table of stage 62.
# Outputs (aggregate only):
#   figures/SuppFigure_Cohort_Flowchart_ref7.{pdf,svg,png}
#   figures/SuppFigure_Cohort_Flowchart_ref7_attrition.csv
#   legends/SF_Cohort_Flowchart_ref7_Title_and_Legend.{docx,md}
# ---------------------------------------------------------------------------

suppressPackageStartupMessages({ library(dplyr); library(lubridate); library(grid) })
source("02_Script/ref7_9profiles/r9_functions.R")

fig_dir <- file.path(r9_dir, "figures"); leg_dir <- file.path(r9_dir, "legends")
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE); dir.create(leg_dir, recursive = TRUE, showWarnings = FALSE)
stem <- file.path(fig_dir, "SuppFigure_Cohort_Flowchart_ref7")
font_family <- "Arial"
figure_width_mm <- 190
figure_height_mm <- 250
cols <- list(
  ink = "#17252F", line = "#6D8796",
  retained_fill = "#DCEBF2", retained_key_fill = "#C9E0EB",
  retained_border = "#5B7B8C",
  excluded_fill = "#F1F3F4", excluded_border = "#9AA5AC",
  excluded_text = "#39444B", note = "#5C6970"
)

# -----------------------------------------------------------------------------
# Counts
# -----------------------------------------------------------------------------
## Upper steps: exact filters of 22_figure_cohort_flow.R
ind <- readRDS(r9_data_path)
n_raw <- nrow(ind)
c_confirmed <- ind |> filter(is_confirmed_chik)
c_2017 <- c_confirmed |> filter(year(event_date) >= 2017)
c_valid <- c_2017 |> filter(!is.na(age_years), age_years >= 0, age_years <= 100, sex %in% c("male", "female"))
c_core3 <- c_valid |> filter(if_all(all_of(core3_fields), ~ .x %in% c("no", "yes")))
n_confirmed <- nrow(c_confirmed); n_2017 <- nrow(c_2017); n_valid <- nrow(c_valid); n_core3 <- nrow(c_core3)
rm(ind, c_confirmed, c_2017, c_valid, c_core3); invisible(gc())

## Lower steps: the cohorts the nine-profile models were fitted on
co <- r9_build_cohorts()
el <- co$eligible
n_unclass <- sum(el$profile9_status == "unclassifiable")
classified <- el |> filter(!is.na(profile9))
n_classified <- nrow(classified)
n_hosp_unknown <- sum(!classified$hospitalised %in% c("no", "yes"))
n_death_unknown <- sum(is.na(classified$died_from_chik))
n_hosp9 <- nrow(co$hosp9); n_death9 <- nrow(co$death9)
ev_hosp9 <- sum(co$hosp9$y); ev_death9 <- sum(co$death9$y)

## Internal consistency and agreement with the stage-62 outputs
inc <- readr::read_csv(file.path(r9_dir, "validation", "cohort_inclusion_original_vs_revised.csv"), show_col_types = FALSE)
inc_n <- function(o, s) inc$n[inc$outcome == o & inc$step == s]
inc_e <- function(o, s) inc$events[inc$outcome == o & inc$step == s]
stopifnot(
  n_core3 == nrow(el),                                        # 22's core-3 population = r9 eligible population
  n_core3 == inc_n("hosp", "Eligible core-3 population (both analyses)"),
  n_classified == n_core3 - n_unclass,
  all(el$profile9_status[is.na(el$profile9)] == "unclassifiable"),
  n_hosp9 == n_classified - n_hosp_unknown, n_death9 == n_classified - n_death_unknown,
  n_hosp9 == inc_n("hosp", "Nine-profile outcome cohort"), n_death9 == inc_n("death", "Nine-profile outcome cohort"),
  ev_hosp9 == inc_e("hosp", "Nine-profile outcome cohort"), ev_death9 == inc_e("death", "Nine-profile outcome cohort"),
  n_unclass == inc_n("hosp", "Excluded from nine-profile fit: old None, additional-condition status unclassifiable"),
  n_unclass == inc_n("death", "Excluded from nine-profile fit: old None, additional-condition status unclassifiable"),
  # outcome-status exclusions are the same as in the original flowchart (unclassifiable cases all have known outcomes)
  n_hosp_unknown == inc_n("hosp", "Outcome status not explicit / unknown (excluded, both analyses)"),
  n_death_unknown == inc_n("death", "Outcome status not explicit / unknown (excluded, both analyses)")
)

attrition <- tibble::tibble(
  step = c("All SINAN chikungunya records, 2015-2025", "Confirmed chikungunya cases", "Notified/onset in 2017 or later",
           "Valid age (0-100 years) and sex", "DM, HTN, and CKD status known (core-3 complete case)",
           "Classified into nine comorbidity profiles",
           "Hospitalisation cohort (nine profiles): status known", "Mortality cohort (nine profiles): chikungunya death status known"),
  parent_n = c(NA, n_raw, n_confirmed, n_2017, n_valid, n_core3, n_classified, n_classified),
  retained_n = c(n_raw, n_confirmed, n_2017, n_valid, n_core3, n_classified, n_hosp9, n_death9),
  exclusion_reason = c(NA, "Not confirmed chikungunya", "Before 2017 or missing event date", "Invalid/missing age or sex",
                       "At least one core-condition field unknown/missing",
                       "Additional-condition status unclassifiable (no DM, HTN or CKD; none of the four other conditions recorded; at least one of the four other fields unknown/missing)",
                       "Hospitalisation status unknown", "Chikungunya death status unknown"),
  events = c(rep(NA, 6), ev_hosp9, ev_death9)
) |>
  mutate(excluded_n = parent_n - retained_n) |>
  select(step, parent_n, retained_n, excluded_n, exclusion_reason, events)
readr::write_csv(attrition, paste0(stem, "_attrition.csv"), na = "")
print(as.data.frame(attrition), right = FALSE)

# -----------------------------------------------------------------------------
# Drawing (helpers as in 22_figure_cohort_flow.R)
# -----------------------------------------------------------------------------
fmt_n <- function(x) paste0("N = ", format(x, big.mark = ",", trim = TRUE))
fmt_excluded <- function(x) paste0("n = ", format(x, big.mark = ",", trim = TRUE))

draw_box <- function(x, y, w, h, label, n_text, fill, border,
                     label_size = 8.2, n_size = 8.4, label_face = "bold",
                     text_col = cols$ink, label_dy = 0.16, n_dy = 0.23) {
  grid.roundrect(x = unit(x, "npc"), y = unit(y, "npc"), width = unit(w, "npc"), height = unit(h, "npc"),
                 r = unit(2.1, "mm"), gp = gpar(fill = fill, col = border, lwd = 0.75))
  grid.text(label, x = unit(x, "npc"), y = unit(y + h * label_dy, "npc"), just = "centre",
            gp = gpar(fontfamily = font_family, fontsize = label_size, fontface = label_face,
                      col = text_col, lineheight = 0.98))
  grid.text(n_text, x = unit(x, "npc"), y = unit(y - h * n_dy, "npc"), just = "centre",
            gp = gpar(fontfamily = font_family, fontsize = n_size, fontface = "bold", col = text_col))
}
draw_exclusion <- function(x, y, w, h, reason, n_excluded) {
  draw_box(x, y, w, h, paste("Excluded", reason, sep = "\n"), fmt_excluded(n_excluded),
           cols$excluded_fill, cols$excluded_border,
           label_size = 6.6, n_size = 7.3, label_face = "plain", text_col = cols$excluded_text)
}
draw_arrow <- function(x0, y0, x1, y1, col = cols$line, lwd = 0.75)
  grid.lines(x = unit(c(x0, x1), "npc"), y = unit(c(y0, y1), "npc"),
             arrow = arrow(type = "closed", length = unit(2.0, "mm")), gp = gpar(col = col, lwd = lwd, lineend = "round"))
draw_line <- function(x0, y0, x1, y1, col = cols$line, lwd = 0.75)
  grid.lines(x = unit(c(x0, x1), "npc"), y = unit(c(y0, y1), "npc"), gp = gpar(col = col, lwd = lwd, lineend = "round"))

footnote <- c(
  "DM = diabetes mellitus; HTN = hypertension; CKD = chronic kidney disease. Other conditions: liver, haematological, acid-peptic and autoimmune disease.",
  "* No DM, HTN or CKD, none of the four other conditions recorded, and at least one of the four other fields unknown or missing (missing values were not",
  "  recoded as absent). Nine profiles: no recorded underlying conditions (all seven fields recorded as absent; reference), other conditions only, and the",
  "  seven combinations of DM, HTN and CKD, which are defined by these three conditions alone (cases in them may also have other conditions recorded)."
)

draw_flowchart <- function() {
  grid.newpage()
  pushViewport(viewport(gp = gpar(fontfamily = font_family)))
  grid.text("Flowchart of cohort selection for the nine-profile analysis (SINAN, Brazil, 2015-2025)",
            x = unit(0.5, "npc"), y = unit(0.972, "npc"),
            gp = gpar(fontfamily = font_family, fontsize = 10.2, fontface = "bold", col = cols$ink))
  grid.lines(x = unit(c(0.055, 0.945), "npc"), y = unit(c(0.950, 0.950), "npc"), gp = gpar(col = "#D5DADD", lwd = 0.55))

  x_main <- 0.345; w_main <- 0.425; h_main <- 0.070
  x_excl <- 0.775; w_excl <- 0.335; h_excl <- 0.058
  y_main <- c(raw = 0.890, confirmed = 0.771, year2017 = 0.652, valid = 0.533, core3 = 0.414, classified = 0.295)
  x_hosp <- 0.180; x_death <- 0.460; w_final <- 0.250; h_final <- 0.090; y_final <- 0.128

  main_box <- function(key, label, n, fill = cols$retained_fill)
    draw_box(x_main, y_main[[key]], w_main, h_main, label, fmt_n(n), fill, cols$retained_border)
  main_box("raw", "All SINAN chikungunya records\n2015-2025", n_raw)
  main_box("confirmed", "Confirmed chikungunya cases", n_confirmed)
  main_box("year2017", "Notified/onset in 2017 or later", n_2017)
  main_box("valid", "Valid age (0-100 years) and sex", n_valid)
  main_box("core3", "DM, HTN, and CKD status known\n(core-3 complete case)", n_core3)
  main_box("classified", "Classified into nine\ncomorbidity profiles", n_classified, fill = cols$retained_key_fill)

  steps <- list(
    list(from = "raw", to = "confirmed", reason = "Not confirmed chikungunya", n = n_raw - n_confirmed),
    list(from = "confirmed", to = "year2017", reason = "Before 2017 or missing\nevent date", n = n_confirmed - n_2017),
    list(from = "year2017", to = "valid", reason = "Invalid/missing age or sex", n = n_2017 - n_valid),
    list(from = "valid", to = "core3", reason = "At least one DM, HTN, or CKD\nfield unknown/missing", n = n_valid - n_core3),
    list(from = "core3", to = "classified", reason = "Additional-condition status\nunclassifiable*", n = n_unclass))
  for (s in steps) {
    y0 <- y_main[[s$from]] - h_main / 2; y1 <- y_main[[s$to]] + h_main / 2; yb <- mean(c(y0, y1))
    draw_arrow(x_main, y0, x_main, y1)
    draw_line(x_main, yb, x_main + w_main / 2 + 0.010, yb)
    draw_arrow(x_main + w_main / 2 + 0.010, yb, x_excl - w_excl / 2, yb)
    draw_exclusion(x_excl, yb, w_excl, h_excl, s$reason, s$n)
  }

  grid.text("Outcome-specific cohorts constructed independently", x = unit(x_main, "npc"), y = unit(0.240, "npc"),
            just = "centre", gp = gpar(fontfamily = font_family, fontsize = 7.1, fontface = "italic", col = cols$note))
  y_branch <- 0.210
  draw_line(x_main, y_main[["classified"]] - h_main / 2, x_main, y_branch)
  draw_line(x_hosp, y_branch, x_death, y_branch)
  draw_arrow(x_hosp, y_branch, x_hosp, y_final + h_final / 2)
  draw_arrow(x_death, y_branch, x_death, y_final + h_final / 2)
  draw_box(x_hosp, y_final, w_final, h_final, "Hospitalisation cohort\nHospitalisation status known",
           paste0(fmt_n(n_hosp9), "\n", format(ev_hosp9, big.mark = ","), " hospitalisations"),
           cols$retained_key_fill, cols$retained_border, label_size = 7.3, n_size = 7.6, label_dy = 0.22, n_dy = 0.20)
  draw_box(x_death, y_final, w_final, h_final, "Mortality cohort\nChikungunya death status known",
           paste0(fmt_n(n_death9), "\n", format(ev_death9, big.mark = ","), " deaths"),
           cols$retained_key_fill, cols$retained_border, label_size = 7.3, n_size = 7.6, label_dy = 0.22, n_dy = 0.20)

  draw_arrow(x_main + w_main / 2, y_branch, x_excl - w_excl / 2, y_branch)
  draw_exclusion(x_excl, y_branch, w_excl, h_excl, "Hospitalisation status unknown", n_hosp_unknown)
  draw_arrow(x_death + w_final / 2, y_final, x_excl - w_excl / 2, y_final)
  draw_exclusion(x_excl, y_final, w_excl, h_excl, "Chikungunya death status unknown", n_death_unknown)

  for (i in seq_along(footnote))
    grid.text(footnote[i], x = unit(0.055, "npc"), y = unit(0.058 - (i - 1) * 0.0135, "npc"), just = c("left", "centre"),
              gp = gpar(fontfamily = font_family, fontsize = 6.2, col = cols$note))
  popViewport()
}

grDevices::cairo_pdf(paste0(stem, ".pdf"), width = figure_width_mm / 25.4, height = figure_height_mm / 25.4,
                     family = font_family)
draw_flowchart(); invisible(grDevices::dev.off())
svglite::svglite(paste0(stem, ".svg"), width = figure_width_mm / 25.4, height = figure_height_mm / 25.4,
                 system_fonts = list(sans = font_family))
draw_flowchart(); invisible(grDevices::dev.off())
ragg::agg_png(paste0(stem, ".png"), width = figure_width_mm, height = figure_height_mm, units = "mm", res = 600,
              background = "white")
draw_flowchart(); invisible(grDevices::dev.off())

# -----------------------------------------------------------------------------
# Title and legend (draft for author review)
# -----------------------------------------------------------------------------
fmt <- function(x) format(x, big.mark = ",", trim = TRUE)
title <- "Supplementary Figure. Selection of the hospitalisation and mortality cohorts for the nine-profile analysis."
legend <- paste0(
  "Cohort selection from Brazilian SINAN chikungunya surveillance records, 2015-2025. Of ", fmt(n_core3),
  " confirmed cases notified from 2017 with valid age and sex and known diabetes mellitus (DM), hypertension (HTN) and ",
  "chronic kidney disease (CKD) status, ", fmt(n_unclass), " cases with none of these three conditions could not be ",
  "assigned to a profile because none of the four other recorded conditions (liver, haematological, acid-peptic or ",
  "autoimmune disease) was marked present and at least one of these four fields was unknown or missing; missing values ",
  "were not recoded as absent. The remaining ", fmt(n_classified), " cases were classified into nine mutually exclusive ",
  "profiles: no recorded underlying conditions (all seven fields recorded as absent; reference), other conditions only ",
  "(no DM, HTN or CKD and at least one of the four other conditions), and the seven combinations of DM, HTN and CKD, ",
  "which are defined by these three conditions alone (cases in them may also have any of the four other conditions ",
  "recorded). The hospitalisation (N = ", fmt(n_hosp9), "; ", fmt(ev_hosp9), " hospitalisations) and mortality (N = ",
  fmt(n_death9), "; ", fmt(ev_death9), " chikungunya-attributed deaths) cohorts were constructed independently from the ",
  "classified population, each requiring known status for its own outcome.")
body_text <- officer::fp_text(font.family = "Arial", font.size = 11)
bold_text <- officer::fp_text(font.family = "Arial", font.size = 11, bold = TRUE)
para <- officer::fp_par(text.align = "justify", line_spacing = 1.5, padding.bottom = 10)
doc <- officer::read_docx() |>
  officer::body_add_fpar(officer::fpar(officer::ftext(title, bold_text), fp_p = para)) |>
  officer::body_add_fpar(officer::fpar(officer::ftext(legend, body_text), fp_p = para))
doc <- officer::cursor_begin(doc)
if (nchar(officer::docx_summary(doc)$text[1]) == 0) doc <- officer::body_remove(doc)
print(doc, target = file.path(leg_dir, "SF_Cohort_Flowchart_ref7_Title_and_Legend.docx"))
writeLines(c(paste0("**", title, "**"), "", legend, ""), file.path(leg_dir, "SF_Cohort_Flowchart_ref7_Title_and_Legend.md"))

r9_log("r9-67", sprintf("flowchart written: core-3 %s -> classified %s (unclassifiable %s); hosp %s (%s events); death %s (%s events)",
                        fmt(n_core3), fmt(n_classified), fmt(n_unclass), fmt(n_hosp9), fmt(ev_hosp9), fmt(n_death9), fmt(ev_death9)))
