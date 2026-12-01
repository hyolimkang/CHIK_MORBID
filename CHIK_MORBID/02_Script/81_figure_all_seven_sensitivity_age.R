# ---------------------------------------------------------------------------
# 81_figure_all_seven_sensitivity_age.R
#
# Supplementary figure: age-specific standardised risks by profile from the
# primary models and from the same models refitted after excluding the
# all-seven-"yes" records. Larger-type version of DQ Figure 5 (script 73):
# same values (A = primary, C = restricted refit); data support is shown by
# symbol (filled / open / cross) with its own legend instead of a caption.
# Nothing is refitted.
#
# Output: 03_Output/all_seven_yes_restricted_sensitivity/figures/
#   Figure_All_Seven_Sensitivity_Age.{pdf,png,svg}, Figure_All_Seven_Sensitivity_Age_data.csv
# ---------------------------------------------------------------------------

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(patchwork)
})
source("02_Script/figure_revision_theme.R")

src <- "03_Output/all_seven_yes_restricted_sensitivity/estimates/comparison_age_specific_ABC.csv"
fig_dir <- "03_Output/all_seven_yes_restricted_sensitivity/figures"
d <- readr::read_csv(src, show_col_types = FALSE)

## ---- Checks ------------------------------------------------------------------
stopifnot(nrow(d) == 80, setequal(d$core_profile, core_profile_levels), setequal(d$age_group, age_levels))
stopifnot(all(d$n_cases_A[d$core_profile != "DM+HTN+CKD"] == d$n_cases_C[d$core_profile != "DM+HTN+CKD"]))

sup_lab <- c(adequate = "≥10 events", sparse = "1–9 events", none = "No events (model extrapolation)")
f <- d |>
  select(outcome_code, age_group, core_profile, n_cases_A, n_cases_C, n_events_A, n_events_C,
         support_category_A, support_category_C, std_risk_pct_A, std_risk_pct_C,
         std_risk_lower_pct_A, std_risk_lower_pct_C, std_risk_upper_pct_A, std_risk_upper_pct_C) |>
  pivot_longer(-c(outcome_code, age_group, core_profile), names_to = c(".value", "model"),
               names_pattern = "^(.*)_([AC])$") |>
  mutate(support = case_when(grepl("^Adequate", support_category) ~ "adequate",
                             grepl("^Sparse", support_category) ~ "sparse", TRUE ~ "none"),
         support = factor(support, levels = names(sup_lab)),
         x = match(age_group, age_levels) + ifelse(model == "A", -0.17, 0.17),
         profile_label = factor(profile_display[core_profile], levels = profile_display))
stopifnot(!anyNA(f$x), all(f$support[f$n_events == 0] == "none"))

cols <- c(A = "#4D4D4D", C = "#D55E00")
labs_m <- c(A = "Primary: all records", C = "Restricted: all-seven-“yes” records excluded")
base <- 9.5

panel <- function(o, title, cand) {
  x <- filter(f, outcome_code == o)
  ad <- filter(x, support == "adequate")
  lim <- c(min(c(ad$std_risk_lower_pct, x$std_risk_pct)) / 1.3, max(c(ad$std_risk_upper_pct, x$std_risk_pct)) * 1.3)
  x <- x |> mutate(lo = pmax(std_risk_lower_pct, lim[1]), hi = pmin(std_risk_upper_pct, lim[2]),
                   clipped = std_risk_lower_pct < lim[1] | std_risk_upper_pct > lim[2])
  br <- cand[cand >= lim[1] & cand <= lim[2]]
  p <- ggplot(x, aes(x = x, colour = model)) +
    geom_segment(aes(xend = x, y = lo, yend = hi, linetype = clipped), linewidth = 0.55) +
    geom_point(aes(y = std_risk_pct, shape = support), size = 2.2, stroke = 0.8, fill = "white") +
    facet_wrap(~ profile_label, nrow = 2) +
    scale_x_continuous(breaks = seq_along(age_levels), labels = unname(age_labels[age_levels]), limits = c(0.5, 5.5)) +
    scale_y_log10(limits = lim, breaks = br,
                  labels = function(v) paste0(format(v, drop0trailing = TRUE, scientific = FALSE, trim = TRUE), "%")) +
    scale_colour_manual(values = cols, labels = labs_m, name = NULL) +
    scale_shape_manual(values = c(adequate = 16, sparse = 21, none = 4), labels = sup_lab, name = NULL, limits = names(sup_lab), drop = FALSE) +
    scale_linetype_manual(values = c(`FALSE` = "solid", `TRUE` = "22"), guide = "none") +
    guides(colour = guide_legend(order = 1, override.aes = list(shape = 16, linetype = "solid")),
           shape = guide_legend(order = 2, override.aes = list(shape = c(16, 21, 4), colour = ink_soft, linetype = "blank"))) +
    labs(title = title, x = "Age group (years)", y = "Standardised risk (log scale)") +
    theme_rev(base) +
    theme(panel.grid.major.y = element_line(linewidth = 0.25, colour = grid_col), panel.grid.major.x = element_blank(),
          axis.text.x = element_text(size = base - 1.5, angle = 45, hjust = 1, vjust = 1),axis.text.y = element_text(size = base - 1),
          strip.text = element_text(size = base, face = "bold"), panel.spacing.x = unit(3, "mm"),
          panel.spacing.y = unit(3, "mm"))
  ## The hospitalisation panel has no zero-event cells, so its shape key would differ and be drawn twice;
  ## the support key is taken from the death panel only.
  if (o == "hosp") p <- p + guides(shape = "none")
  list(plot = p, data = x)
}
cand <- c(0.01, 0.03, 0.1, 0.3, 1, 3, 10, 30, 100)
ph <- panel("hosp", "A  Hospitalisation", cand)
pd <- panel("death", "B  Chikungunya-attributed death", cand)
fig <- (ph$plot / pd$plot) + plot_layout(guides = "collect") &
  theme(legend.position = "bottom", legend.box = "vertical", legend.box.just = "left",
        legend.spacing.y = unit(0.5, "mm"), legend.text = element_text(size = base, family = "Arial"))
dir.create(fig_dir, showWarnings = FALSE, recursive = TRUE)
save_figure(fig, "Figure_All_Seven_Sensitivity_Age", width = 183, height = 240, dir = fig_dir)
readr::write_csv(bind_rows(ph$data, pd$data) |>
                   select(outcome_code, core_profile, age_group, model, n_cases, n_events, support,
                          std_risk_pct, std_risk_lower_pct, std_risk_upper_pct, clipped),
                 file.path(fig_dir, "Figure_All_Seven_Sensitivity_Age_data.csv"))
message("[81] done: ", sum(bind_rows(ph$data, pd$data)$clipped), " intervals truncated at panel limits")
