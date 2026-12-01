# ---------------------------------------------------------------------------
# v3_flowchart.R
#
# Cohort-selection flowchart for the v3 primary analysis (design of v2
# script 72). Distinguishes: existing eligibility criteria; the two post hoc
# data-quality restrictions with their overlap counted once; outcome-specific
# missingness; invalid mortality timing (excluded); late deaths reclassified
# as non-events (not excluded). Sourced by scripts 91 (preliminary) and 97.
# `fc` is a named list of counts (see script 91).
# ---------------------------------------------------------------------------

v3_draw_flowchart <- function(fc, title = paste("Flowchart of cohort selection from Brazilian SINAN chikungunya",
                                                "surveillance data, 2015-2025"), late_box = TRUE) {
  cols <- list(ink = "#17252F", line = "#6D8796", retained_fill = "#DCEBF2", retained_key_fill = "#C9E0EB",
               retained_border = "#5B7B8C", excluded_fill = "#F1F3F4", excluded_border = "#9AA5AC",
               excluded_text = "#39444B", note = "#5C6970", recl_fill = "#FFF4E0", recl_border = "#C99A3D",
               dq_fill = "#F6EEF6", dq_border = "#9C7A9C")
  ff <- "Arial"
  nf <- function(x) format(x, big.mark = ",", trim = TRUE, scientific = FALSE)
  box <- function(x, y, w, h, label, n_text, fill, border, label_size = 8.2, n_size = 8.4, label_face = "bold",
                  text_col = cols$ink, sub = NULL, sub_size = 6.6, off = NULL) {
    grid::grid.roundrect(x = grid::unit(x, "npc"), y = grid::unit(y, "npc"), width = grid::unit(w, "npc"),
                         height = grid::unit(h, "npc"), r = grid::unit(2.1, "mm"),
                         gp = grid::gpar(fill = fill, col = border, lwd = 0.75))
    if (is.null(off)) off <- if (is.null(sub)) c(0.16, -0.23) else c(0.24, -0.06)
    grid::grid.text(label, x = grid::unit(x, "npc"), y = grid::unit(y + h * off[1], "npc"),
                    gp = grid::gpar(fontfamily = ff, fontsize = label_size, fontface = label_face, col = text_col,
                                    lineheight = 0.98))
    grid::grid.text(n_text, x = grid::unit(x, "npc"), y = grid::unit(y + h * off[2], "npc"),
                    gp = grid::gpar(fontfamily = ff, fontsize = n_size, fontface = "bold", col = text_col))
    if (!is.null(sub)) grid::grid.text(sub, x = grid::unit(x, "npc"), y = grid::unit(y - h * 0.31, "npc"),
                                       gp = grid::gpar(fontfamily = ff, fontsize = sub_size, col = text_col,
                                                       lineheight = 0.98))
  }
  excl <- function(x, y, w, h, reason, n) box(x, y, w, h, paste("Excluded", reason, sep = "\n"), paste0("n = ", nf(n)),
                                              cols$excluded_fill, cols$excluded_border, label_size = 6.6, n_size = 7.3,
                                              label_face = "plain", text_col = cols$excluded_text, off = c(0.17, -0.31))
  arrow_ <- function(x0, y0, x1, y1) grid::grid.lines(x = grid::unit(c(x0, x1), "npc"), y = grid::unit(c(y0, y1), "npc"),
                                                      arrow = grid::arrow(type = "closed", length = grid::unit(2.0, "mm")),
                                                      gp = grid::gpar(col = cols$line, fill = cols$line, lwd = 0.75))
  line_ <- function(x0, y0, x1, y1) grid::grid.lines(x = grid::unit(c(x0, x1), "npc"), y = grid::unit(c(y0, y1), "npc"),
                                                     gp = grid::gpar(col = cols$line, lwd = 0.75))
  grid::grid.newpage(); grid::pushViewport(grid::viewport(gp = grid::gpar(fontfamily = ff)))
  grid::grid.text(title, x = grid::unit(0.5, "npc"), y = grid::unit(0.978, "npc"),
                  gp = grid::gpar(fontfamily = ff, fontsize = 10.2, fontface = "bold", col = cols$ink))
  grid::grid.lines(x = grid::unit(c(0.055, 0.945), "npc"), y = grid::unit(c(0.958, 0.958), "npc"),
                   gp = grid::gpar(col = "#D5DADD", lwd = 0.55))
  x_main <- 0.345; w_main <- 0.425; h_main <- 0.058
  x_excl <- 0.79; w_excl <- 0.34; h_excl <- 0.060
  y_main <- c(raw = 0.913, confirmed = 0.825, year2017 = 0.737, valid = 0.649, core3 = 0.561, primary = 0.405)
  box(x_main, y_main[["raw"]], w_main, h_main, "All SINAN chikungunya records\n2015-2025", paste0("N = ", nf(fc$n_raw)),
      cols$retained_fill, cols$retained_border)
  box(x_main, y_main[["confirmed"]], w_main, h_main, "Confirmed chikungunya cases", paste0("N = ", nf(fc$n_conf)),
      cols$retained_fill, cols$retained_border)
  box(x_main, y_main[["year2017"]], w_main, h_main, "Notified/onset in 2017 or later", paste0("N = ", nf(fc$n_2017)),
      cols$retained_fill, cols$retained_border)
  box(x_main, y_main[["valid"]], w_main, h_main, "Valid age (0-100 years) and sex", paste0("N = ", nf(fc$n_valid)),
      cols$retained_fill, cols$retained_border)
  box(x_main, y_main[["core3"]], w_main, h_main, "DM, HTN and CKD status known\n(core-3 complete case)",
      paste0("N = ", nf(fc$n_core3)), cols$retained_fill, cols$retained_border)
  steps <- list(list("raw", "confirmed", "Not confirmed chikungunya", fc$n_raw - fc$n_conf),
                list("confirmed", "year2017", "Before 2017 or missing\nevent date", fc$n_conf - fc$n_2017),
                list("year2017", "valid", "Invalid/missing age or sex", fc$n_2017 - fc$n_valid),
                list("valid", "core3", "At least one DM, HTN or CKD\nfield unknown/missing", fc$n_valid - fc$n_core3))
  for (st in steps) {
    y0 <- y_main[[st[[1]]]] - h_main / 2; y1 <- y_main[[st[[2]]]] + h_main / 2; yb <- mean(c(y0, y1))
    arrow_(x_main, y0, x_main, y1); line_(x_main, yb, x_main + w_main / 2 + 0.010, yb)
    arrow_(x_main + w_main / 2 + 0.010, yb, x_excl - w_excl / 2, yb)
    excl(x_excl, yb, w_excl, h_excl, st[[3]], st[[4]])
  }
  ## Post hoc data-quality restrictions (mutually exclusive categories; overlap counted once).
  y0 <- y_main[["core3"]] - h_main / 2; y1 <- y_main[["primary"]] + h_main / 2; yb <- mean(c(y0, y1)); h_dq <- 0.096
  arrow_(x_main, y0, x_main, y1); line_(x_main, yb, x_main + w_main / 2 + 0.010, yb)
  arrow_(x_main + w_main / 2 + 0.010, yb, x_excl - w_excl / 2, yb)
  grid::grid.roundrect(x = grid::unit(x_excl, "npc"), y = grid::unit(yb, "npc"), width = grid::unit(w_excl, "npc"),
                       height = grid::unit(h_dq, "npc"), r = grid::unit(2.1, "mm"),
                       gp = grid::gpar(fill = cols$dq_fill, col = cols$dq_border, lwd = 0.75))
  grid::grid.text(paste0("Excluded: post hoc data-quality restrictions\nn = ", nf(fc$n_dq_total)),
                  x = grid::unit(x_excl, "npc"), y = grid::unit(yb + h_dq * 0.29, "npc"),
                  gp = grid::gpar(fontfamily = ff, fontsize = 6.8, fontface = "bold", col = cols$excluded_text,
                                  lineheight = 1.0))
  grid::grid.text(paste0("Aged <1 year only: ", nf(fc$n_infant_only), "\n",
                         "All seven underlying-condition fields\nrecorded yes, only: ", nf(fc$n_all7_only), "\n",
                         "Both (counted once): ", nf(fc$n_both)),
                  x = grid::unit(x_excl, "npc"), y = grid::unit(yb - h_dq * 0.20, "npc"),
                  gp = grid::gpar(fontfamily = ff, fontsize = 6.4, col = cols$excluded_text, lineheight = 1.02))
  box(x_main, y_main[["primary"]], w_main, h_main + 0.008, "Primary analytical population\naged >=1 year, without the all-seven pattern",
      paste0("N = ", nf(fc$n_primary)), cols$retained_key_fill, cols$retained_border, label_size = 7.8)
  ## Outcome-specific cohorts.
  x_hosp <- 0.165; x_death <- 0.465; w_fin <- 0.262; h_fin <- 0.082
  y_branch <- 0.330; y_known <- 0.258; y_invalid <- 0.173; y_final <- 0.092
  grid::grid.text("Outcome-specific cohorts\nconstructed independently", x = grid::unit(x_main - 0.012, "npc"),
                  y = grid::unit(0.352, "npc"), just = c("right", "centre"),
                  gp = grid::gpar(fontfamily = ff, fontsize = 7.0, fontface = "italic", col = cols$note, lineheight = 1))
  line_(x_main, y_main[["primary"]] - (h_main + 0.008) / 2, x_main, y_branch)
  line_(x_hosp, y_branch, x_death, y_branch)
  arrow_(x_hosp, y_branch, x_hosp, y_final + h_fin / 2)
  arrow_(x_death, y_branch, x_death, y_known + h_fin / 2)
  box(x_hosp, y_final, w_fin, h_fin, "Primary hospitalisation cohort\nHospitalisation status known",
      paste0("N = ", nf(fc$n_hosp)), cols$retained_key_fill, cols$retained_border, label_size = 7.3, n_size = 8.1,
      sub = paste0(nf(fc$e_hosp), " SINAN-recorded hospitalisations\n(no time restriction)"))
  box(x_death, y_known, w_fin, h_fin, "Mortality outcome known\n(EVOLUCAO 1, 2 or 3)", paste0("N = ", nf(fc$n_mort_known)),
      cols$retained_fill, cols$retained_border, label_size = 7.3, n_size = 8.1,
      sub = paste0(nf(fc$e_mort_known), " recorded chikungunya-attributed deaths"))
  arrow_(x_death, y_known - h_fin / 2, x_death, y_final + h_fin / 2)
  box(x_death, y_final, w_fin, h_fin, "Primary mortality cohort\n84-day endpoint", paste0("N = ", nf(fc$n_d84)),
      cols$retained_key_fill, cols$retained_border, label_size = 7.3, n_size = 8.1,
      sub = paste0(nf(fc$e_d84), " chikungunya-attributed deaths\nwithin 84 days of symptom onset"))
  line_(x_death, y_branch, x_main + w_main / 2, y_branch)
  arrow_(x_main + w_main / 2, y_branch, x_excl - w_excl / 2, y_branch)
  excl(x_excl, y_branch, w_excl, h_excl, "Hospitalisation status unknown", fc$n_hosp_unknown)
  arrow_(x_death + w_fin / 2, y_known, x_excl - w_excl / 2, y_known)
  excl(x_excl, y_known, w_excl, h_excl, "Mortality outcome unknown\n(EVOLUCAO 4, 9, blank or unmapped)", fc$n_mort_unknown)
  line_(x_death, y_invalid, x_excl - w_excl / 2 - 0.002, y_invalid)
  arrow_(x_excl - w_excl / 2 - 0.002, y_invalid, x_excl - w_excl / 2, y_invalid)
  excl(x_excl, y_invalid, w_excl, h_excl, "Chikungunya-attributed death with\ninvalid timing (death before onset)", fc$n_invalid)
  if (late_box) {
    box(x_excl, y_final, w_excl, h_excl,
        "Reclassified as non-events (not excluded)\nChikungunya-attributed deaths > 84 days\nafter symptom onset",
        paste0("n = ", nf(fc$n_late)), cols$recl_fill, cols$recl_border, label_size = 6.4, n_size = 7.3,
        label_face = "plain", text_col = cols$excluded_text, off = c(0.15, -0.33))
    grid::grid.lines(x = grid::unit(c(x_death + w_fin / 2, x_excl - w_excl / 2), "npc"), y = grid::unit(c(y_final, y_final), "npc"),
                     gp = grid::gpar(col = cols$recl_border, lwd = 0.75, lty = "22"))
  }
  late_note <- if (late_box) "" else paste0("\n", fc$n_late, " chikungunya-attributed deaths more than 84 days after symptom onset were retained in the ",
                                            "mortality cohort as non-events (reclassified, not excluded).")
  grid::grid.text(paste0(paste("DM = diabetes mellitus; HTN = hypertension; CKD = chronic kidney disease. The two data-quality restrictions",
                               "were introduced after post hoc data-quality\nassessment; each excluded record is counted once. All-seven",
                               "pattern = all seven SINAN underlying-condition fields recorded yes. Onset-to-death intervals use the\nrecorded",
                               "dates of symptom onset and death; cured cases and deaths from other causes are non-events irrespective",
                               "of case-closure date."), late_note),
                  x = grid::unit(0.055, "npc"), y = grid::unit(0.021, "npc"), just = c("left", "centre"),
                  gp = grid::gpar(fontfamily = ff, fontsize = 6.0, col = cols$note, lineheight = 1.05))
  grid::popViewport()
}

v3_save_flowchart <- function(fc, dir, stem, width = 190, height = 262, late_box = TRUE) {
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  grDevices::cairo_pdf(file.path(dir, paste0(stem, ".pdf")), width = width / 25.4, height = height / 25.4, family = "Arial")
  v3_draw_flowchart(fc, late_box = late_box); invisible(grDevices::dev.off())
  ragg::agg_png(file.path(dir, paste0(stem, ".png")), width = width, height = height, units = "mm", res = 600, background = "white")
  v3_draw_flowchart(fc, late_box = late_box); invisible(grDevices::dev.off())
}
