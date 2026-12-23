# ---------------------------------------------------------------------------
# ref7_9profiles/r9_59_table1.R   (adapted from script 59)
#
# Table 1 for the nine-profile analysis: revised cohort and profile counts,
# recomputed from the cleaned SINAN records for the two outcome cohorts of the
# nine-profile fit. Layout and formatting are those of script 59; what changes:
#   - one extra cohort-selection row (records excluded because the
#     additional-condition status of an old-None case is unclassifiable);
#   - a row for cases with at least one of the four other conditions;
#   - nine joint profiles instead of eight (None split into
#     "No recorded underlying conditions" and "Other conditions only").
# The original Table 1 (03_Output/tables/table1_updated/) is not touched.
# Output: 03_Output/primary_models_H2_H0_ref7_9profiles/tables/
#   Table1_Study_Population_ref7.docx/.png, Table1_ref7_Values.csv,
#   Table1_ref7_checks.csv   (aggregate counts only)
# ---------------------------------------------------------------------------

suppressPackageStartupMessages({ library(dplyr); library(officer); library(flextable) })
source("02_Script/ref7_9profiles/r9_functions.R")
out_dir <- file.path(r9_dir, "tables")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
font_family <- "Arial"

co <- r9_build_cohorts()
N_elig <- nrow(co$eligible)
prep <- function(d) dplyr::mutate(d, dm = grepl("DM", core_profile, fixed = TRUE), htn = grepl("HTN", core_profile, fixed = TRUE),
                                  ckd = grepl("CKD", core_profile, fixed = TRUE))
## n_other_yes is needed for the "any other condition" row: recompute by row position from eligible.
elig <- co$eligible |> dplyr::mutate(hosp_known = hospitalised %in% c("no", "yes"), death_known = !is.na(died_from_chik),
                                     any_other = n_other_yes > 0, classified = !is.na(profile9))
cohort <- list(
  hosp = elig |> dplyr::filter(hosp_known, classified) |> dplyr::mutate(event = hospitalised == "yes") |> prep(),
  death = elig |> dplyr::filter(death_known, classified) |> dplyr::mutate(event = died_from_chik) |> prep())
orig_n <- c(hosp = sum(elig$hosp_known), death = sum(elig$death_known))
unclass_n <- c(hosp = sum(elig$hosp_known & !elig$classified), death = sum(elig$death_known & !elig$classified))
stopifnot(nrow(cohort$hosp) == nrow(co$hosp9), nrow(cohort$death) == nrow(co$death9),
          sum(cohort$hosp$event) == sum(co$hosp9$y), sum(cohort$death$event) == sum(co$death9$y))

n_fmt <- function(x) format(x, big.mark = ",", trim = TRUE, scientific = FALSE)
pct_fmt <- function(p, two) formatC(p, format = "f", digits = ifelse(two, 2, 1))
med_iqr <- function(x) {
  q <- stats::quantile(x, c(0.5, 0.25, 0.75), names = FALSE)
  paste0(format(q[1], trim = TRUE), " (", format(q[2], trim = TRUE), "–", format(q[3], trim = TRUE), ")")
}
not_applicable <- "—"
## n (%) with the same number of decimals in both columns of a row: two if
## either percentage is below 0.1% (script 59 rule).
np_pair <- function(nh, dh, nd, dd) {
  ph <- 100 * nh / dh; pd <- 100 * nd / dd; two <- min(ph, pd) < 0.1
  c(paste0(n_fmt(nh), " (", pct_fmt(ph, two), "%)"), paste0(n_fmt(nd), " (", pct_fmt(pd, two), "%)"))
}
H <- cohort$hosp; D <- cohort$death; Nh <- nrow(H); Nd <- nrow(D)
cnt <- function(f) c(f(H), f(D))
pair <- function(f, dh = Nh, dd = Nd) { v <- cnt(f); np_pair(v[1], dh, v[2], dd) }

sections <- c("Cohort selection and outcome completeness", "Demographic characteristics", "Clinical outcomes",
              "Core conditions", "Other recorded conditions", "Joint comorbidity profiles")
rows <- list(
  list(sections[1], c("", "")),
  list("Eligible core-3 population, N", rep(n_fmt(N_elig), 2)),
  list("Outcome status unknown, n (%)", np_pair(N_elig - orig_n[["hosp"]], N_elig, N_elig - orig_n[["death"]], N_elig)),
  list("Other-condition status unclassifiable, nᵃ", n_fmt(unname(unclass_n))),
  list("Final analysis cohort, N", n_fmt(c(Nh, Nd))),
  list(sections[2], c("", "")),
  list("Age, median (IQR), years", c(med_iqr(H$age_years), med_iqr(D$age_years))),
  list("Female, n (%)", pair(function(d) sum(d$sex == "female"))),
  list("Male, n (%)", pair(function(d) sum(d$sex == "male"))),
  list(sections[3], c("", "")),
  list("Hospitalised, n (%)", c(np_pair(sum(H$event), Nh, sum(H$event), Nh)[1], not_applicable)),
  list("Died from chikungunya, n (%)", c(not_applicable, np_pair(sum(D$event), Nd, sum(D$event), Nd)[2])),
  list(sections[4], c("", "")),
  list("Diabetes mellitus (DM), n (%)", pair(function(d) sum(d$dm))),
  list("Hypertension (HTN), n (%)", pair(function(d) sum(d$htn))),
  list("Chronic kidney disease (CKD), n (%)", pair(function(d) sum(d$ckd))),
  list(sections[5], c("", "")),
  list("Any of the four other conditions, n (%)ᵇ", pair(function(d) sum(d$any_other))),
  list(sections[6], c("", "")))
profile_rows <- lapply(profile9_levels, function(p) {
  lab <- unname(profile9_display[p])
  if (p == "none7") lab <- paste0(lab, "ᶜ")
  if (p == "other_only") lab <- paste0(lab, "ᵈ")
  list(paste0(lab, ", n (%)"), pair(function(d) sum(d$profile9 == p)))
})
rows <- c(rows, profile_rows)
main_table <- data.frame(
  characteristic = vapply(rows, `[[`, character(1), 1),
  hospitalisation = vapply(rows, function(r) r[[2]][1], character(1)),
  mortality = vapply(rows, function(r) r[[2]][2], character(1)), stringsAsFactors = FALSE)
section_rows <- which(main_table$characteristic %in% sections)
final_row <- which(main_table$characteristic == "Final analysis cohort, N")
utils::write.csv(data.frame(row = seq_len(nrow(main_table)), main_table,
                            is_section_heading = seq_len(nrow(main_table)) %in% section_rows),
                 file.path(out_dir, "Table1_ref7_Values.csv"), row.names = FALSE, fileEncoding = "UTF-8")

## ---- Checks (against the estimates written by r9_62 and the original Table 1) ----
sup <- readr::read_csv(file.path(r9_dir, "estimates", "profile_event_support.csv"), show_col_types = FALSE)
orig_t1 <- utils::read.csv("03_Output/tables/table1_updated/Table1_Updated_Values.csv", check.names = FALSE)
orig_num <- function(lab, col) as.numeric(gsub(",", "", sub(" .*", "", orig_t1[[col]][orig_t1$characteristic == lab])))
prof_n <- function(d) vapply(profile9_levels, function(p) sum(d$profile9 == p), numeric(1))
sup_n <- function(o) sup$n_cases[sup$outcome == o][match(profile9_levels, sup$profile9[sup$outcome == o])]
core_lab <- c(DM = "DM only, n (%)", HTN = "HTN only, n (%)", CKD = "CKD only, n (%)", `DM+HTN` = "DM + HTN, n (%)",
              `DM+CKD` = "DM + CKD, n (%)", `HTN+CKD` = "HTN + CKD, n (%)", `DM+HTN+CKD` = "DM + HTN + CKD, n (%)")
checks <- tibble::tribble(
  ~check, ~expected, ~observed,
  "Eligible core-3 population (original benchmark)", expected_counts$eligible, N_elig,
  "Hosp: original cohort - unclassifiable = final cohort", orig_n[["hosp"]] - unclass_n[["hosp"]], Nh,
  "Death: original cohort - unclassifiable = final cohort", orig_n[["death"]] - unclass_n[["death"]], Nd,
  "Hosp: original cohort N (benchmark)", expected_counts$hosp_n, orig_n[["hosp"]],
  "Death: original cohort N (benchmark)", expected_counts$death_n, orig_n[["death"]],
  "Hospitalisations (benchmark; none lost)", expected_counts$hosp_events, sum(H$event),
  "Chikungunya-attributed deaths (benchmark; none lost)", expected_counts$death_events, sum(D$event),
  "Hosp: female + male = N", Nh, sum(H$sex == "female") + sum(H$sex == "male"),
  "Death: female + male = N", Nd, sum(D$sex == "female") + sum(D$sex == "male"),
  "Hosp: sum of 9 profiles = N", Nh, sum(prof_n(H)),
  "Death: sum of 9 profiles = N", Nd, sum(prof_n(D)),
  "Hosp: profile counts = model support file (all 9)", 9, sum(prof_n(H) == sup_n("hosp")),
  "Death: profile counts = model support file (all 9)", 9, sum(prof_n(D) == sup_n("death")),
  "Hosp: seven core-positive counts = original Table 1 (all 7)", 7,
    sum(prof_n(H)[names(core_lab)] == vapply(core_lab, orig_num, numeric(1), col = "hospitalisation")),
  "Death: seven core-positive counts = original Table 1 (all 7)", 7,
    sum(prof_n(D)[names(core_lab)] == vapply(core_lab, orig_num, numeric(1), col = "mortality")),
  "Hosp: none7 + other_only + unclassifiable = original None", orig_num("None, n (%)", "hospitalisation"),
    sum(prof_n(H)[c("none7", "other_only")]) + unclass_n[["hosp"]],
  "Death: none7 + other_only + unclassifiable = original None", orig_num("None, n (%)", "mortality"),
    sum(prof_n(D)[c("none7", "other_only")]) + unclass_n[["death"]],
  "Hosp: DM = sum of DM-containing profiles", sum(H$dm), sum(prof_n(H)[grepl("DM", profile9_levels)]),
  "Death: CKD = sum of CKD-containing profiles", sum(D$ckd), sum(prof_n(D)[grepl("CKD", profile9_levels)]),
  "Hosp: any other condition >= other_only (others sit inside core-positive profiles)", 1,
    as.numeric(sum(H$any_other) >= prof_n(H)[["other_only"]])
) |> dplyr::mutate(pass = expected == observed)
utils::write.csv(checks, file.path(out_dir, "Table1_ref7_checks.csv"), row.names = FALSE)
print(as.data.frame(checks), right = FALSE)
stopifnot(all(checks$pass))

## ---- Formatting: copied from script 59 ----
ft <- flextable(main_table)
ft <- set_header_labels(ft, characteristic = "Characteristic",
                        hospitalisation = "Hospitalisation\ncohort", mortality = "Mortality\ncohort")
for (section_row in section_rows) ft <- merge_at(ft, i = section_row, j = 1:3, part = "body")
ft <- border_remove(ft)
thin_rule <- fp_border(color = "#D0D7DB", width = 0.6)
header_rule <- fp_border(color = "#7E8A90", width = 1.0)
section_rule <- fp_border(color = "#AEB9BE", width = 0.75)
ft <- hline_top(ft, part = "header", border = header_rule)
ft <- hline_bottom(ft, part = "header", border = header_rule)
ft <- hline(ft, i = seq_len(nrow(main_table)), part = "body", border = thin_rule)
ft <- hline(ft, i = setdiff(section_rows - 1L, 0L), part = "body", border = section_rule)
ft <- bg(ft, part = "header", bg = "#EEF1F3")
ft <- bg(ft, i = section_rows, part = "body", bg = "#F5F7F8")
ft <- color(ft, part = "all", color = "#263238")
ft <- font(ft, part = "all", fontname = font_family)
ft <- fontsize(ft, part = "header", size = 9)
ft <- fontsize(ft, part = "body", size = 8.5)
ft <- bold(ft, part = "header", bold = TRUE)
ft <- bold(ft, i = section_rows, part = "body", bold = TRUE)
ft <- bold(ft, i = final_row, part = "body", bold = TRUE)
ft <- align(ft, j = "characteristic", align = "left", part = "all")
ft <- align(ft, j = c("hospitalisation", "mortality"), align = "center", part = "all")
ft <- valign(ft, part = "all", valign = "center")
ft <- padding(ft, part = "all", padding.top = 3.5, padding.bottom = 3.5, padding.left = 5, padding.right = 5)
ft <- height(ft, part = "header", height = 0.44)
ft <- height(ft, part = "body", height = 0.30)
ft <- height(ft, i = section_rows, part = "body", height = 0.27)
ft <- width(ft, j = "characteristic", width = 3.05)
ft <- width(ft, j = "hospitalisation", width = 1.65)
ft <- width(ft, j = "mortality", width = 1.65)
ft <- set_table_properties(ft, layout = "fixed", opts_word = list(split = FALSE, keep_with_next = TRUE))

table_note <- paste0(
  "Hospitalisation and mortality cohorts were defined independently from the same eligible core-3 population (confirmed ",
  "chikungunya cases, 2017–2025, with diabetes, hypertension and chronic kidney disease each explicitly recorded as present ",
  "or absent), each comprising cases with known status for that outcome; unknown outcome status was not treated as absence ",
  "of the outcome. Percentages in the cohort-selection section use the eligible population as denominator; all other ",
  "percentages use the final analysis cohort. ᵃ Cases with none of DM, HTN or CKD, no other condition recorded and at least ",
  "one of the four other-condition fields missing or unknown; excluded because they could be assigned to neither ",
  "zero-core-condition profile (missing values were not treated as absence). ᵇ Liver disease, haematological disease, ",
  "acid-peptic disease or autoimmune disease recorded, in any profile. ᶜ ", r9_footnote_ref, " ᵈ ", r9_footnote_other,
  " Profiles are mutually exclusive.")
doc <- read_docx()
doc <- body_set_default_section(doc, prop_section(page_margins = page_mar(top = 0.65, bottom = 0.65, left = 0.75, right = 0.75)))
doc <- body_add_fpar(doc, fpar(ftext("Table 1. ", prop = fp_text(font.family = font_family, bold = TRUE, font.size = 10)),
                               ftext("Study population characteristics and outcome completeness",
                                     prop = fp_text(font.family = font_family, font.size = 10))))
doc <- body_add_par(doc, "", style = "Normal")
doc <- body_add_flextable(doc, ft, align = "center")
doc <- body_add_par(doc, "", style = "Normal")
doc <- body_add_fpar(doc, fpar(ftext("Note. ", prop = fp_text(font.family = font_family, italic = TRUE, font.size = 8)),
                               ftext(table_note, prop = fp_text(font.family = font_family, font.size = 8))))
print(doc, target = file.path(out_dir, "Table1_Study_Population_ref7.docx"))
flextable::save_as_image(ft, path = file.path(out_dir, "Table1_Study_Population_ref7.png"), res = 200)
writeLines(c("**Table 1 note**", "", table_note), file.path(out_dir, "Table1_ref7_note.md"))
r9_log("r9-59", "done")
