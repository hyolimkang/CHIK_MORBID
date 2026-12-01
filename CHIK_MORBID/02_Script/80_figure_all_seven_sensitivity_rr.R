# ---------------------------------------------------------------------------
# 80_figure_all_seven_sensitivity_rr.R
#
# Supplementary figure: risk ratios vs None from the primary models and from
# the same models refitted after excluding the all-seven-"yes" records.
# Simplified, larger-type version of DQ Figure 2 (script 73): two estimates
# per profile (primary vs restricted) instead of three (the standardisation-
# target check B is reported in the Table S5 footnote), and one text row per
# profile. Same source as Table S5 (script 78); nothing is refitted.
#
# Output: 03_Output/all_seven_yes_restricted_sensitivity/figures/
#   Figure_All_Seven_Sensitivity_RR.{pdf,png,svg}, Figure_All_Seven_Sensitivity_RR_data.csv
# ---------------------------------------------------------------------------

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(patchwork)
})
source("02_Script/figure_revision_theme.R")

src <- "03_Output/all_seven_yes_restricted_sensitivity/tables/DQ_Table2_overall_risks_RRs.csv"
fig_dir <- "03_Output/all_seven_yes_restricted_sensitivity/figures"
d <- readr::read_csv(src, show_col_types = FALSE)

## ---- Checks (same as script 78) ----------------------------------------------
stopifnot(nrow(d) == 16, setequal(d$core_profile, core_profile_levels))
stopifnot(all(d$n_cases_A[d$core_profile != "DM+HTN+CKD"] == d$n_cases_C[d$core_profile != "DM+HTN+CKD"]))
chg_chk <- 100 * (d$rr_C / d$rr_A - 1)
stopifnot(max(abs(chg_chk - d$rr_pct_change_C_vs_A_overall), na.rm = TRUE) < 1e-8)

## ---- Layout: one block per profile, small gaps between condition counts ------
ypos <- c(None = 0, DM = 1.5, HTN = 2.5, CKD = 3.5, `DM+HTN` = 5, `DM+CKD` = 6, `HTN+CKD` = 7, `DM+HTN+CKD` = 8.5)
off <- 0.2
cols <- c(A = "#4D4D4D", C = "#D55E00"); shp <- c(A = 21, C = 23)
labs_m <- c(A = "Primary: all records", C = "Restricted: all-seven-“yes” records excluded")
ylim <- c(-max(ypos) - 0.6, 1.25)
fs <- 3.0          # geom_text size (mm) ~ 8.5 pt
base <- 9.5        # theme base size (pt)

f_ci <- function(x, lo, hi) sprintf("%.2f (%.2f–%.2f)", x, lo, hi)
long <- d |>
  select(outcome_code, core_profile, n_events_C, starts_with("rr_"), -starts_with("rr_pct")) |>
  pivot_longer(c(rr_A, rr_C, rr_lower_A, rr_lower_C, rr_upper_A, rr_upper_C),
               names_to = c(".value", "model"), names_pattern = "^(rr|rr_lower|rr_upper)_([AC])$") |>
  mutate(y = -ypos[core_profile] + ifelse(model == "A", off, -off))
txt <- d |>
  transmute(outcome_code, core_profile, y = -ypos[core_profile],
            a = ifelse(core_profile == "None", "1 (reference)", f_ci(rr_A, rr_lower_A, rr_upper_A)),
            c = ifelse(core_profile == "None", "1 (reference)", f_ci(rr_C, rr_lower_C, rr_upper_C)),
            chg = rr_pct_change_C_vs_A_overall,
            h = ifelse(core_profile == "None", "—",
                       sub("^-", "−", ifelse(chg >= 0, sprintf("+%.1f", chg), sprintf("%.1f", chg)))),
            big = core_profile != "None" & abs(chg) >= 10,
            sparse = n_events_C < 10)

forest <- function(o, title, brk) {
  x <- filter(long, outcome_code == o, core_profile != "None")
  tt <- filter(txt, outcome_code == o)
  ylab <- setNames(paste0(profile_display[tt$core_profile], ifelse(tt$sparse, "†", "")), tt$y)
  lim <- c(min(0.9, min(x$rr_lower) * 0.92), max(x$rr_upper) * 1.08)
  stopifnot(all(brk >= lim[1] & brk <= lim[2]))
  ggplot(x, aes(y = y)) +
    geom_vline(xintercept = 1, linewidth = 0.35, colour = ink_muted) +
    geom_segment(aes(x = rr_lower, xend = rr_upper, yend = y, colour = model), linewidth = 0.6) +
    geom_point(aes(x = rr, colour = model, fill = model, shape = model), size = 2.3, stroke = 0.5) +
    annotate("point", x = 1, y = 0, shape = 21, size = 2.3, colour = ink_soft, fill = ink_soft) +
    scale_colour_manual(values = cols, labels = labs_m) + scale_fill_manual(values = cols, labels = labs_m) +
    scale_shape_manual(values = shp, labels = labs_m) +
    scale_x_log10(breaks = brk, labels = function(v) format(v, drop0trailing = TRUE, trim = TRUE)) +
    scale_y_continuous(breaks = as.numeric(names(ylab)), labels = unname(ylab), expand = c(0, 0)) +
    coord_cartesian(xlim = lim, ylim = ylim, clip = "off") +
    labs(title = title, x = "Risk ratio vs None (log scale)", y = NULL) +
    theme_rev(base) +
    theme(axis.text.y = element_text(size = base, colour = ink), axis.text.x = element_text(size = base - 0.5),
          axis.ticks.y = element_blank(), axis.line.y = element_blank(),
          panel.grid.major.x = element_line(linewidth = 0.25, colour = grid_col),
          plot.margin = margin(4, 4, 4, 4))
}

table_panel <- function(o) {
  tt <- filter(txt, outcome_code == o)
  hx <- c(0, 1.32, 2.64)
  ggplot(tt, aes(y = y)) +
    annotate("text", x = hx, y = 0.95, label = c("Primary", "Restricted", "Change, %"), hjust = 0,
             size = fs, fontface = "bold", colour = c(cols[["A"]], cols[["C"]], ink_soft), family = "Arial") +
    geom_text(aes(x = hx[1], label = a), hjust = 0, size = fs, colour = cols[["A"]], family = "Arial") +
    geom_text(aes(x = hx[2], label = c), hjust = 0, size = fs, colour = cols[["C"]], family = "Arial") +
    geom_text(aes(x = hx[3], label = h, fontface = ifelse(big, "bold", "plain"), colour = ifelse(big, "flag", "muted")),
              hjust = 0, size = fs, family = "Arial") +
    scale_colour_manual(values = c(flag = "#A63D00", muted = ink_soft), guide = "none") +
    scale_x_continuous(limits = c(0, 3.25), expand = c(0, 0)) +
    scale_y_continuous(expand = c(0, 0)) +
    coord_cartesian(ylim = ylim, clip = "off") +
    labs(title = " ", x = " ", y = NULL) + theme_void(base_size = base, base_family = "Arial") +
    theme(plot.title = element_text(size = base + 1.5), axis.title.x = element_text(size = base, colour = "white"),
          plot.margin = margin(4, 4, 4, 6))
}

ph <- forest("hosp", "A  Hospitalisation", c(1, 1.5, 2, 3, 5, 7)) | table_panel("hosp")
pd <- forest("death", "B  Chikungunya-attributed death", c(1, 2, 5, 10, 20, 30)) | table_panel("death")
fig <- (ph / pd) + plot_layout(widths = c(1.05, 1), guides = "collect") &
  theme(legend.position = "bottom", legend.text = element_text(size = base, family = "Arial"),
        legend.key.width = unit(6, "mm"))
dir.create(fig_dir, showWarnings = FALSE, recursive = TRUE)
save_figure(fig, "Figure_All_Seven_Sensitivity_RR", width = 183, height = 200, dir = fig_dir)
readr::write_csv(left_join(long |> select(outcome_code, core_profile, model, rr, rr_lower, rr_upper),
                           txt |> select(outcome_code, core_profile, rr_pct_change = chg, sparse_restricted = sparse),
                           by = c("outcome_code", "core_profile")),
                 file.path(fig_dir, "Figure_All_Seven_Sensitivity_RR_data.csv"))
message("[80] done: DM+HTN+CKD RR change hosp ", round(txt$chg[txt$outcome_code == "hosp" & txt$core_profile == "DM+HTN+CKD"], 1),
        "%, death ", round(txt$chg[txt$outcome_code == "death" & txt$core_profile == "DM+HTN+CKD"], 1), "%")
