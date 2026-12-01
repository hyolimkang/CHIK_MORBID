# ---------------------------------------------------------------------------
# 78_table_s5_all_seven_sensitivity.R
#
# Supplementary Table S5: simplified presentation of the all-seven-"yes"
# data-quality sensitivity analysis. Two columns per quantity only:
# primary model fit vs restricted (refitted) model fit. The standardisation-
# target check (primary model applied to the restricted cohort) is reported
# in a footnote, not as columns.
#
# No model is refitted. Values are read from DQ_Table2_overall_risks_RRs.csv
# written by 73_all_seven_yes_figures_tables.R (A = primary, C = restricted
# refit, B = primary model on the restricted target). DQ Table 2 is unchanged.
#
# Output: 03_Output/all_seven_yes_restricted_sensitivity/tables/
#   Table_S5_all_seven_sensitivity_FINAL.docx / .png, Table_S5_all_seven_sensitivity.csv
# ---------------------------------------------------------------------------

suppressPackageStartupMessages({
  library(dplyr)
  library(flextable)
  library(officer)
})

tab_dir <- "03_Output/all_seven_yes_restricted_sensitivity/tables"
src <- file.path(tab_dir, "DQ_Table2_overall_risks_RRs.csv")
stopifnot(file.exists(src))
d <- readr::read_csv(src, show_col_types = FALSE)

profiles <- c("None", "DM", "HTN", "CKD", "DM+HTN", "DM+CKD", "HTN+CKD", "DM+HTN+CKD")
plab <- c(None = "None", DM = "DM only", HTN = "HTN only", CKD = "CKD only", `DM+HTN` = "DM + HTN",
          `DM+CKD` = "DM + CKD", `HTN+CKD` = "HTN + CKD", `DM+HTN+CKD` = "DM + HTN + CKD")
dp <- c(hosp = 2, death = 3)

## ---- Checks ------------------------------------------------------------------
stopifnot(nrow(d) == 16, setequal(d$core_profile, profiles), setequal(d$outcome_code, c("hosp", "death")))
tot <- d |> group_by(outcome_code) |> summarise(nA = sum(n_cases_A), eA = sum(n_events_A), nC = sum(n_cases_C),
                                                eC = sum(n_events_C), .groups = "drop")
stopifnot(tot$nA[tot$outcome_code == "hosp"] == 776072, tot$eA[tot$outcome_code == "hosp"] == 25363,
          tot$nC[tot$outcome_code == "hosp"] == 775451, tot$eC[tot$outcome_code == "hosp"] == 25342,
          tot$nA[tot$outcome_code == "death"] == 983947, tot$eA[tot$outcome_code == "death"] == 1050,
          tot$nC[tot$outcome_code == "death"] == 983151, tot$eC[tot$outcome_code == "death"] == 1050)
## Only DM+HTN+CKD loses records.
stopifnot(all(d$n_cases_A[d$core_profile != "DM+HTN+CKD"] == d$n_cases_C[d$core_profile != "DM+HTN+CKD"]))
max_target <- max(abs(d$rr_pct_change_B_vs_A_target), na.rm = TRUE)
stopifnot(max_target < 0.01)
chg <- 100 * (d$rr_C / d$rr_A - 1)
stopifnot(max(abs(chg - d$rr_pct_change_C_vs_A_overall), na.rm = TRUE) < 1e-8)

## ---- Display strings ---------------------------------------------------------
f_ci <- function(x, lo, hi, k) sprintf(paste0("%.", k, "f (%.", k, "f–%.", k, "f)"), x, lo, hi)
f_ne <- function(n, e, sparse) paste0(format(n, big.mark = ",", trim = TRUE), " / ", format(e, big.mark = ",", trim = TRUE),
                                      ifelse(sparse, "†", ""))
disp <- d |>
  mutate(core_profile = factor(core_profile, levels = profiles),
         outcome_code = factor(outcome_code, levels = c("hosp", "death"))) |>
  arrange(outcome_code, core_profile) |>
  mutate(k = dp[as.character(outcome_code)],
         ne_A = f_ne(n_cases_A, n_events_A, n_events_A < 10),
         ne_C = f_ne(n_cases_C, n_events_C, n_events_C < 10),
         risk_A_txt = f_ci(100 * risk_A, 100 * risk_lower_A, 100 * risk_upper_A, k),
         risk_C_txt = f_ci(100 * risk_C, 100 * risk_lower_C, 100 * risk_upper_C, k),
         rr_A_txt = ifelse(core_profile == "None", "1 (reference)", f_ci(rr_A, rr_lower_A, rr_upper_A, 2)),
         rr_C_txt = ifelse(core_profile == "None", "1 (reference)", f_ci(rr_C, rr_lower_C, rr_upper_C, 2)),
         chg = 100 * (rr_C / rr_A - 1),
         chg_txt = ifelse(core_profile == "None", "—",
                          sub("^-", "−", ifelse(chg >= 0, sprintf("+%.1f", chg), sprintf("%.1f", chg)))),
         big = core_profile != "None" & abs(chg) >= 10)
readr::write_csv(disp |> transmute(outcome = as.character(outcome), core_profile = as.character(core_profile),
                                   cases_events_primary = ne_A, cases_events_restricted = ne_C,
                                   rr_primary = rr_A_txt, rr_restricted = rr_C_txt, rr_change_pct = chg_txt),
                 file.path(tab_dir, "Table_S5_all_seven_sensitivity.csv"))

## Panel heading rows + profile rows. Absolute (cohort-standardised) risks are not shown: they are
## averaged over the whole cohort's young age structure and are easily misread as profile risks.
panel <- function(oc, heading) {
  x <- disp[disp$outcome_code == oc, ]
  rbind(data.frame(p = heading, a = "", b = "", f = "", g = "", h = "", head = TRUE, big = FALSE),
        data.frame(p = plab[as.character(x$core_profile)], a = x$ne_A, b = x$ne_C,
                   f = x$rr_A_txt, g = x$rr_C_txt, h = x$chg_txt, head = FALSE, big = x$big))
}
t5 <- rbind(panel("hosp", "A. Hospitalisation"), panel("death", "B. Chikungunya-attributed death"))
heads <- which(t5$head); bigs <- which(t5$big)

## ---- Word table (house style of scripts 61 / 64 / 75) -------------------------
font_family <- "Arial"
thin_rule <- fp_border(color = "#C9D1D5", width = 0.65)
header_rule <- fp_border(color = "#7E8A90", width = 1.0)
ft <- flextable(t5[, c("p", "a", "b", "f", "g", "h")]) |>
  set_header_labels(p = "Profile", a = "Primary", b = "Restricted",
                    f = "Primary", g = "Restricted", h = "Change in RR, %") |>
  add_header_row(values = c("Profile", "Cases / events", "Risk ratio vs None (95% CI)", "Change in RR, %"),
                 colwidths = c(1, 2, 2, 1)) |>
  merge_at(i = 1:2, j = 6, part = "header") |> merge_at(i = 1:2, j = 1, part = "header") |>
  bg(part = "header", bg = "#EEF1F3") |> bg(part = "body", bg = "#FFFFFF") |>
  color(part = "all", color = "#263238") |> font(part = "all", fontname = font_family) |>
  fontsize(part = "header", size = 8.5) |> fontsize(part = "body", size = 8.5) |>
  bold(part = "header", bold = TRUE) |> valign(part = "all", valign = "center") |>
  padding(part = "all", padding.top = 2.5, padding.bottom = 2.5, padding.left = 4, padding.right = 4) |>
  border_remove() |>
  hline_top(part = "header", border = header_rule) |> hline_bottom(part = "header", border = header_rule) |>
  hline(i = 1, j = 2:5, part = "header", border = thin_rule) |>
  hline(i = setdiff(seq_len(nrow(t5)), c(heads, heads[2] - 1)), part = "body", border = thin_rule) |>
  hline(i = heads[2] - 1, part = "body", border = header_rule) |> hline_bottom(part = "body", border = header_rule)
for (i in heads) ft <- merge_at(ft, i = i, j = 1:6, part = "body")
ft <- ft |> bold(i = heads, part = "body") |> bg(i = heads, part = "body", bg = "#F6F7F8") |>
  bold(i = bigs, part = "body") |> italic(i = heads + 1, j = 1, part = "body") |>
  align(j = 1, align = "left", part = "all") |> align(j = 2:6, align = "center", part = "all") |>
  align(i = heads, align = "left", part = "body")
widths <- c(1.35, 1.15, 1.15, 1.35, 1.35, 0.85)
for (j in seq_along(widths)) ft <- width(ft, j = j, width = widths[j])
ft <- set_table_properties(ft, layout = "fixed", opts_word = list(split = FALSE, keep_with_next = TRUE))

note <- paste0(
  "Primary: primary models fitted to all records. Restricted: the same models refitted after excluding records with all ",
  "seven underlying-condition fields recorded as \"yes\" (875 core-3 eligible records), all of which fell in the ",
  "DM + HTN + CKD profile; the other seven profiles are unchanged. Risk ratios compare each profile with None after ",
  "standardisation by g-computation to the outcome cohort; 95% CIs from 4,000 parametric coefficient draws. ",
  "Change in RR = 100 × (RR restricted / RR primary − 1), ",
  "a descriptive comparison without an interval; changes of 10% or more are in bold. Applying the primary models to the ",
  "restricted cohort changed no risk ratio by more than 0.01%, so the changes reflect the refit. † Fewer than 10 events. ",
  "CKD, chronic kidney disease; DM, diabetes mellitus; HTN, hypertension.")

doc <- read_docx()
doc <- body_set_default_section(doc, prop_section(
  page_size = page_size(orient = "portrait", width = 8.27, height = 11.69),
  page_margins = page_mar(top = 0.6, bottom = 0.6, left = 0.55, right = 0.55)))
doc <- body_add_fpar(doc, fpar(
  ftext("Supplementary Table S5. ", prop = fp_text(font.family = font_family, bold = TRUE, font.size = 10)),
  ftext("Sensitivity of severity estimates to exclusion of records with all seven underlying conditions recorded as \"yes\"",
        prop = fp_text(font.family = font_family, font.size = 10))))
doc <- body_add_par(doc, "", style = "Normal")
doc <- body_add_flextable(doc, ft, align = "center")
doc <- body_add_par(doc, "", style = "Normal")
doc <- body_add_fpar(doc, fpar(ftext(note, prop = fp_text(font.family = font_family, font.size = 7.5))))
docx_path <- file.path(tab_dir, "Table_S5_all_seven_sensitivity_FINAL.docx")
print(doc, target = docx_path)
flextable::save_as_image(ft, path = file.path(tab_dir, "Table_S5_all_seven_sensitivity_FINAL.png"), res = 220)

## Word strings must equal the CSV strings.
x <- docx_summary(read_docx(docx_path)); cells <- gsub("\n", "", x$text[x$content_type == "table cell"])
ok <- all(c(disp$rr_A_txt, disp$rr_C_txt, disp$ne_A, disp$ne_C, disp$chg_txt) %in% cells)
stopifnot(ok)
message("[78] done: Table S5 written; max |target-only RR change| = ", signif(max_target, 2), "%")
