# ---------------------------------------------------------------------------
# 79_figure_all_seven_yes_pattern.R
#
# Supplementary figure: why records with all seven underlying-condition
# fields recorded "yes" look like a recording error.
#   A  Number of the seven fields recorded "yes" per record: counts fall
#      steadily from 0 to 6 and then jump at exactly 7.
#   B  Age distribution of all-seven-"yes" records compared with the other
#      DM + HTN + CKD records and with all other eligible records.
#   C  DM + HTN + CKD records by age band, split into all-seven-"yes"
#      (excluded in the sensitivity analysis) and other records.
# Uses no outcome information. Core-3 eligible cohort (N = 1,074,796), with
# the same eligibility and flag definitions as scripts 62 and 71.
#
# Output: 03_Output/all_seven_yes_restricted_sensitivity/figures/
#   Figure_All_Seven_Yes_Pattern.{pdf,png,svg}, Figure_All_Seven_Yes_Pattern_data.csv
# ---------------------------------------------------------------------------

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(patchwork)
})
source("02_Script/figure_revision_theme.R")

data_path <- "01_Data/chik_sinan_individual_2015_2025.rds"
fig_dir <- "03_Output/all_seven_yes_restricted_sensitivity/figures"
audit_n_yes <- "03_Output/all_seven_yes_restricted_sensitivity/audit/number_of_yes_fields_eligible_cohort.csv"
seven_vars <- c("diabetes", "hypertension", "renal_disease", "hepatopathy", "hematologic", "peptic_ulcer", "autoimmune")

## ---- Cohort (same rules as dq_eligible_mask() in all_seven_yes_functions.R) ---
ind <- readRDS(data_path)
yr <- lubridate::year(ind$event_date)
elig <- (ind$is_confirmed_chik %in% TRUE) & !is.na(yr) & yr >= 2017 &
  !is.na(ind$age_years) & ind$age_years >= 0 & ind$age_years <= 100 & ind$sex %in% c("male", "female") &
  ind$diabetes %in% c("no", "yes") & ind$hypertension %in% c("no", "yes") & ind$renal_disease %in% c("no", "yes")
d <- ind[elig, c("age_years", seven_vars)]
rm(ind); invisible(gc())
d$n_yes <- rowSums(sapply(seven_vars, function(v) d[[v]] %in% "yes"))
d$all7 <- d$n_yes == 7
d$dhc <- d$diabetes %in% "yes" & d$hypertension %in% "yes" & d$renal_disease %in% "yes"
d$group <- factor(ifelse(d$all7, "all7", ifelse(d$dhc, "dhc_other", "rest")), levels = c("all7", "dhc_other", "rest"))
band_breaks <- c(0, 10, 20, 30, 40, 50, 60, 70, 80, 101)
band_labels <- c("0–9", "10–19", "20–29", "30–39", "40–49", "50–59", "60–69", "70–79", "≥80")
d$band <- cut(d$age_years, band_breaks, labels = band_labels, right = FALSE, include.lowest = TRUE)

## ---- Checks against the audited counts --------------------------------------
stopifnot(nrow(d) == 1074796, sum(d$all7) == 875, all(d$dhc[d$all7]), !anyNA(d$band))
aud <- readr::read_csv(audit_n_yes, show_col_types = FALSE)
cnt <- as.data.frame(table(n_yes = d$n_yes), stringsAsFactors = FALSE)
stopifnot(all(as.integer(cnt$Freq) == aud$n[match(as.integer(cnt$n_yes), aud$n_yes)]))

## ---- Aggregates -------------------------------------------------------------
a_dat <- cnt |> mutate(n_yes = as.integer(n_yes), n = as.integer(Freq), is7 = n_yes == 7)
## B: records per 10,000 eligible records in each age band, for DM + HTN + CKD records with and without
## the all-seven-"yes" pattern. Genuine multimorbidity should become more common with age.
band_n <- d |> count(band, name = "band_total")
b_dat <- d |> filter(dhc) |> count(group, band, .drop = FALSE) |> filter(group != "rest") |>
  left_join(band_n, by = "band") |> mutate(per10k = 1e4 * n / band_total, group = droplevels(group))
exp_indep <- nrow(d) * prod(sapply(seven_vars, function(v) mean(d[[v]] %in% "yes")))
c_dat <- d |> filter(dhc) |> count(band, all7, .drop = FALSE) |> group_by(band) |>
  mutate(total = sum(n), pct_all7 = 100 * n[all7][1] / total[1]) |> ungroup()
grp_n <- table(d$group)
med <- tapply(d$age_years, d$group, median)
readr::write_csv(bind_rows(
  a_dat |> transmute(panel = "A", item = paste0(n_yes, " fields 'yes'"), n, pct = NA_real_),
  b_dat |> transmute(panel = "B", item = paste(group, band), n, pct = per10k),
  c_dat |> transmute(panel = "C", item = paste(band, ifelse(all7, "all seven yes", "other DM+HTN+CKD")), n, pct = pct_all7)),
  file.path(fig_dir, "Figure_All_Seven_Yes_Pattern_data.csv"))

## ---- Plot -------------------------------------------------------------------
col7 <- "#C0392B"; col_dhc <- "#0B2E59"; col_rest <- "#9A9A9A"
fi <- function(x) format(x, big.mark = ",", trim = TRUE)

pA <- ggplot(a_dat, aes(factor(n_yes), n, fill = is7)) +
  geom_col(width = 0.72) +
  geom_text(aes(label = fi(n)), vjust = -0.4, size = 2.3, family = "Arial", colour = ink) +
  scale_fill_manual(values = c(`FALSE` = "#B9C3CA", `TRUE` = col7), guide = "none") +
  scale_y_log10(breaks = c(100, 1e3, 1e4, 1e5, 1e6), labels = c("100", "1,000", "10,000", "100,000", "1,000,000"),
                expand = expansion(mult = c(0, 0.12))) +
  labs(title = "Number of the seven fields recorded “yes”",
       x = "Fields recorded “yes” (of 7)", y = "Records (log scale)") +
  theme_rev() + theme(panel.grid.major.y = element_line(linewidth = 0.2, colour = grid_col),
                      panel.grid.major.x = element_blank())

lab_b <- c(dhc_other = sprintf("DM + HTN + CKD, other records (n = %s; median age %d)", fi(grp_n[["dhc_other"]]),
                                round(med[["dhc_other"]])),
           all7 = sprintf("DM + HTN + CKD, all seven “yes” (n = %s; median age %d)", fi(grp_n[["all7"]]),
                          round(med[["all7"]])))
pB <- ggplot(b_dat, aes(band, per10k, colour = group, group = group)) +
  geom_line(linewidth = 0.6) + geom_point(size = 1.4) +
  scale_colour_manual(values = c(all7 = col7, dhc_other = col_dhc), labels = lab_b, breaks = c("dhc_other", "all7")) +
  scale_y_log10(breaks = c(1, 2, 5, 10, 20, 50, 100), labels = c("1", "2", "5", "10", "20", "50", "100")) +
  labs(title = "How common, by age",
       x = "Age group (years)", y = "Per 10,000 records (log scale)") +
  guides(colour = guide_legend(ncol = 1)) +
  theme_rev() + theme(legend.position = "bottom", legend.justification = "left",
                      legend.margin = margin(0, 0, 0, 0), legend.box.spacing = unit(1, "mm"),
                      legend.text = element_text(size = 6.3), legend.key.height = unit(3, "mm"),
                      axis.text.x = element_text(angle = 0),
                      panel.grid.major.y = element_line(linewidth = 0.2, colour = grid_col))

c_lab <- c_dat |> filter(all7) |> transmute(band, total, lab = ifelse(total > 0, sprintf("%.0f%%", pct_all7), ""))
pC <- ggplot(c_dat, aes(band, n, fill = factor(all7, levels = c(TRUE, FALSE)))) +
  geom_col(width = 0.75) +
  geom_text(data = c_lab, aes(band, total, label = lab), inherit.aes = FALSE, vjust = -0.5, size = 2.4,
            family = "Arial", colour = col7, fontface = "bold") +
  scale_fill_manual(values = c(`TRUE` = col7, `FALSE` = col_dhc),
                    labels = c(`TRUE` = "All seven fields “yes” (excluded in the sensitivity analysis)",
                               `FALSE` = "Other DM + HTN + CKD records")) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.12)), labels = function(x) fi(x)) +
  labs(title = "DM + HTN + CKD records by age",
       x = "Age group (years)", y = "Records") +
  theme_rev() + theme(legend.position = "top", legend.justification = "left",
                      panel.grid.major.y = element_line(linewidth = 0.2, colour = grid_col),
                      panel.grid.major.x = element_blank())

p <- (pA | pB) / pC + plot_layout(heights = c(1, 1)) + plot_annotation(tag_levels = "A") & tag_theme
dir.create(fig_dir, showWarnings = FALSE, recursive = TRUE)
save_figure(p, "Figure_All_Seven_Yes_Pattern", width = 183, height = 165, dir = fig_dir)
message("[79] done: all-seven-yes ", sum(d$all7), " of ", nrow(d), " eligible records; median age ",
        round(med[["all7"]]), " vs ", round(med[["dhc_other"]]), " (other DM+HTN+CKD)")
