# ---------------------------------------------------------------------------
# 97_v3_table1.R
#
# v3 Table 1 (descriptive; no model is fitted or used), regenerated from the
# validated v3 analytical cohorts of Checkpoint 1, in the layout of the v2
# Table 1 (script 72):
#   Cohort selection and outcome completeness | Demographic characteristics
#   (median age, six age groups, sex) | Clinical outcomes | Core conditions |
#   Joint comorbidity profiles.
# Denominators: the primary eligible population (1,065,236) for outcome
# missingness; the outcome-specific cohort for every other row.
# Percentages: one decimal place; two below 1%; three below 0.1%; the same
# number of decimals within a row.
# "None" = none of the three core conditions (DM, HTN, CKD) recorded; it does
# not mean the absence of all underlying conditions.
# Also writes a manuscript-ready Study population paragraph built from the
# same computed values.
# Validation: counts and percentages against the v3 cohorts, the v3 profile-
# support table (estimates/profile_event_support.csv) and the v3 age x profile
# support table (cohorts/1_5a).
# Writes: tables/Table1_v3.{docx,png,csv}, tables/Table1_v3_Values.csv,
#         tables/Study_population_paragraph_v3.md, validation/.
# The v2 Table 1 (primary_analysis_v2_84d/tables/) is not touched.
# ---------------------------------------------------------------------------

suppressPackageStartupMessages({ library(dplyr); library(officer); library(flextable) })
options(warn = 1, dplyr.summarise.inform = FALSE)
source("02_Script/v3_functions.R")
tab_dir <- file.path(pm3_dir, "tables"); dir.create(tab_dir, recursive = TRUE, showWarnings = FALSE)
log97 <- function(...) v3_log("97_table1", ...)
ck <- v3_checker("97_table1")

co <- v3_cohorts()
el <- co$eligible[v3_keep(co$eligible, "D"), ]
hosp_t <- el |> dplyr::filter(hospitalised %in% c("no", "yes")) |> dplyr::mutate(event = hospitalised == "yes")
death_t <- el |> dplyr::filter(!is.na(died_from_chik_84d)) |> dplyr::mutate(event = died_from_chik_84d)
n_elig <- nrow(el)
n_hosp_unknown <- n_elig - nrow(hosp_t)
n_mort_unknown <- sum(is.na(el$died_from_chik))
n_invalid <- sum(el$evolution %in% "death_chik" & el$death_timing %in% c("invalid (death before onset)", "missing interval"))
n_late <- sum(el$evolution %in% "death_chik" & el$death_timing %in% "after horizon")
excl <- co$eligible |> dplyr::count(restriction)
rm(co); invisible(gc())

## ---- Inputs agree with the Checkpoint 1 cohorts -------------------------------------
ck$add("0 cohorts", "Primary eligible population", 1065236L, n_elig)
ck$add("0 cohorts", "Hospitalisation cohort N / events", "769108 24134", paste(nrow(hosp_t), sum(hosp_t$event)))
ck$add("0 cohorts", "Mortality cohort N / deaths within 84 days", "975439 992", paste(nrow(death_t), sum(death_t$event)))
ck$add("0 cohorts", "Unknown + invalid + final = eligible (mortality); unknown + final = eligible (hospitalisation)",
       paste(n_elig, n_elig), paste(n_mort_unknown + n_invalid + nrow(death_t), n_hosp_unknown + nrow(hosp_t)))
ck$add("0 cohorts", "Late deaths reclassified / invalid timing excluded", "16 1", paste(n_late, n_invalid))
key <- readr::read_csv(file.path(pm3_dir, "cohorts", "1_0_key_counts.csv"), show_col_types = FALSE)
kv <- function(q) key$value[key$quantity == q]
ck$add("0 cohorts", "Agrees with cohorts/1_0_key_counts.csv", paste(kv("v3 primary population"), kv("Hospitalisation v3 N"),
                                                                   kv("Hospitalisation v3 events"), kv("Mortality 84-day v3 N"),
                                                                   kv("Mortality 84-day v3 events")),
       paste(n_elig, nrow(hosp_t), sum(hosp_t$event), nrow(death_t), sum(death_t$event)))

## ---- Values ---------------------------------------------------------------------------
dec_for <- function(p) { p <- p[!is.na(p)]; if (!length(p)) return(1); m <- min(p); if (m < 0.1) 3 else if (m < 1) 2 else 1 }
fmt_p <- function(p, d) { d <- rep_len(d, length(p)); vapply(seq_along(p), function(i) if (is.na(p[i])) NA_character_ else formatC(p[i], format = "f", digits = d[i]), character(1)) }
counts <- function(d) {
  N <- nrow(d)
  ag <- table(factor(as.character(d$age_group_v3), levels = v3_age_levels))
  pr <- table(factor(as.character(d$core_profile), levels = core_profile_levels))
  c(final = N, female = sum(d$sex == "female"), male = sum(d$sex == "male"),
    setNames(as.numeric(ag), paste0("a_", v3_age_levels)),
    dm = sum(d$dm), htn = sum(d$htn), ckd = sum(d$ckd),
    setNames(as.numeric(pr), paste0("p_", core_profile_levels)))
}
ch <- counts(hosp_t); cd <- counts(death_t)
med_iqr <- function(x) { q <- stats::quantile(x, c(0.5, 0.25, 0.75), names = FALSE)
  paste0(format(q[1], trim = TRUE), " (", format(q[2], trim = TRUE), "–", format(q[3], trim = TRUE), ")") }
## Row definitions: key, label, hospitalisation n, mortality n, denominators (NA = no %).
pct_keys <- c("female", "male", paste0("a_", v3_age_levels), "dm", "htn", "ckd", paste0("p_", core_profile_levels))
rows_num <- dplyr::bind_rows(
  tibble::tibble(key = "unknown", n_h = n_hosp_unknown, n_d = n_mort_unknown, den_h = n_elig, den_d = n_elig),
  tibble::tibble(key = "hosp", n_h = sum(hosp_t$event), n_d = NA, den_h = nrow(hosp_t), den_d = NA),
  tibble::tibble(key = "died", n_h = NA, n_d = sum(death_t$event), den_h = NA, den_d = nrow(death_t)),
  tibble::tibble(key = pct_keys, n_h = unname(ch[pct_keys]), n_d = unname(cd[pct_keys]), den_h = nrow(hosp_t), den_d = nrow(death_t))) |>
  dplyr::mutate(pct_h = v3_pct(n_h, den_h), pct_d = v3_pct(n_d, den_d))
rows_num$decimals <- vapply(seq_len(nrow(rows_num)), function(i) dec_for(c(rows_num$pct_h[i], rows_num$pct_d[i])), numeric(1))
cell <- function(n, p, d) ifelse(is.na(n), "—", paste0(v3_n(n), " (", fmt_p(p, d), "%)"))
rows_num <- rows_num |> dplyr::mutate(txt_h = cell(n_h, pct_h, decimals), txt_d = cell(n_d, pct_d, decimals))
tx <- function(k, col) rows_num[[col]][rows_num$key == k]

na_txt <- "—"
profile_labels <- c(None = "None (no DM, HTN or CKD recorded)", DM = "DM only", HTN = "HTN only", CKD = "CKD only",
                    `DM+HTN` = "DM + HTN", `DM+CKD` = "DM + CKD", `HTN+CKD` = "HTN + CKD", `DM+HTN+CKD` = "DM + HTN + CKD")
sections <- c("Cohort selection and outcome completeness", "Demographic characteristics", "Clinical outcomes",
              "Core conditions", "Joint comorbidity profiles")
R <- list(
  list(sections[1], NULL, NULL),
  list("Primary eligible population, N", v3_n(n_elig), v3_n(n_elig)),
  list("Outcome status unknown, n (% of eligible)", tx("unknown", "txt_h"), tx("unknown", "txt_d")),
  list("Excluded: chikungunya-attributed death before onset, n", na_txt, v3_n(n_invalid)),
  list("Final analysis cohort, N", v3_n(nrow(hosp_t)), v3_n(nrow(death_t))),
  list(sections[2], NULL, NULL),
  list("Age, median (IQR), years", med_iqr(hosp_t$age_years), med_iqr(death_t$age_years)))
R <- c(R, lapply(v3_age_levels, function(g) list(paste0("Age ", v3_age_labels[[g]], " years, n (%)"),
                                                tx(paste0("a_", g), "txt_h"), tx(paste0("a_", g), "txt_d"))))
R <- c(R, list(
  list("Female, n (%)", tx("female", "txt_h"), tx("female", "txt_d")),
  list("Male, n (%)", tx("male", "txt_h"), tx("male", "txt_d")),
  list(sections[3], NULL, NULL),
  list("Hospitalised (SINAN-recorded), n (%)", tx("hosp", "txt_h"), na_txt),
  list("Chikungunya-attributed death within 84 days, n (%)", na_txt, tx("died", "txt_d")),
  list("Chikungunya-attributed death after day 84 (non-event), n", na_txt, v3_n(n_late)),
  list(sections[4], NULL, NULL),
  list("Diabetes mellitus (DM), n (%)", tx("dm", "txt_h"), tx("dm", "txt_d")),
  list("Hypertension (HTN), n (%)", tx("htn", "txt_h"), tx("htn", "txt_d")),
  list("Chronic kidney disease (CKD), n (%)", tx("ckd", "txt_h"), tx("ckd", "txt_d")),
  list(sections[5], NULL, NULL)))
R <- c(R, lapply(core_profile_levels, function(p) list(paste0(profile_labels[[p]], ", n (%)"),
                                                      tx(paste0("p_", p), "txt_h"), tx(paste0("p_", p), "txt_d"))))
main_table <- data.frame(characteristic = vapply(R, `[[`, character(1), 1),
                         hospitalisation = vapply(R, function(r) if (is.null(r[[2]])) "" else r[[2]], character(1)),
                         mortality = vapply(R, function(r) if (is.null(r[[3]])) "" else r[[3]], character(1)), stringsAsFactors = FALSE)
section_rows <- which(main_table$characteristic %in% sections)
final_row <- which(main_table$characteristic == "Final analysis cohort, N")

## ---- Validation against the support tables -----------------------------------------------
sup <- readr::read_csv(file.path(pm3_dir, "estimates", "profile_event_support.csv"), show_col_types = FALSE)
for (o in c("hosp", "death84")) {
  cc <- if (o == "hosp") ch else cd; s <- sup[sup$outcome == o, ]; s <- s[match(core_profile_levels, s$core_profile), ]
  ck$add("1 profiles", paste(o, ": profile counts = estimates/profile_event_support.csv"), paste(s$n_cases, collapse = ","),
         paste(cc[paste0("p_", core_profile_levels)], collapse = ","))
  ck$add("1 profiles", paste(o, ": profiles partition the cohort"), cc[["final"]], sum(cc[paste0("p_", core_profile_levels)]))
  ck$add("1 conditions", paste(o, ": DM / HTN / CKD = sums of the profiles containing them"),
         paste(sum(s$n_cases[grepl("DM", s$core_profile)]), sum(s$n_cases[grepl("HTN", s$core_profile)]), sum(s$n_cases[grepl("CKD", s$core_profile)])),
         paste(cc[["dm"]], cc[["htn"]], cc[["ckd"]]))
  ck$add("1 demographics", paste(o, ": age groups and sex partition the cohort"), paste(cc[["final"]], cc[["final"]]),
         paste(sum(cc[paste0("a_", v3_age_levels)]), cc[["female"]] + cc[["male"]]))
}
s15 <- readr::read_csv(file.path(pm3_dir, "cohorts", "1_5a_age_profile_support_D_C_A.csv"), show_col_types = FALSE) |>
  dplyr::filter(scenario == "D")
for (o in c("Hospitalisation", "Mortality, 84-day")) {
  cc <- if (o == "Hospitalisation") ch else cd
  ag <- s15 |> dplyr::filter(outcome == o) |> dplyr::group_by(age_group) |> dplyr::summarise(n = sum(n_cases))
  ck$add("1 demographics", paste(o, ": age-group counts = cohorts/1_5a (Scenario D)"),
         paste(ag$n[match(v3_age_levels, ag$age_group)], collapse = ","), paste(cc[paste0("a_", v3_age_levels)], collapse = ","))
}
## Every displayed percentage = recomputed count / denominator at the displayed precision.
rec <- rows_num |> dplyr::filter(!is.na(n_h) | !is.na(n_d))
ok_txt <- all(vapply(seq_len(nrow(rec)), function(i) {
  a <- is.na(rec$n_h[i]) || rec$txt_h[i] == paste0(v3_n(rec$n_h[i]), " (", fmt_p(100 * rec$n_h[i] / rec$den_h[i], rec$decimals[i]), "%)")
  b <- is.na(rec$n_d[i]) || rec$txt_d[i] == paste0(v3_n(rec$n_d[i]), " (", fmt_p(100 * rec$n_d[i] / rec$den_d[i], rec$decimals[i]), "%)")
  a && b }, logical(1)))
ck$add("2 percentages", "Every displayed percentage = count / stated denominator at the displayed precision", TRUE, ok_txt)
ck$add("2 percentages", "Rare profiles shown with at least two significant digits (DM+CKD, HTN+CKD, DM+HTN+CKD)", TRUE,
       all(rows_num$decimals[rows_num$key %in% c("p_DM+CKD", "p_HTN+CKD", "p_DM+HTN+CKD")] >= 2))
ck$add("2 percentages", "Outcome missingness uses the eligible population as denominator", "1065236,1065236",
       paste(rows_num$den_h[rows_num$key == "unknown"], rows_num$den_d[rows_num$key == "unknown"], sep = ","))
ck$add("2 percentages", "Profile percentages sum to 100 (each cohort)", TRUE,
       abs(sum(rows_num$pct_h[grepl("^p_", rows_num$key)]) - 100) < 1e-9 && abs(sum(rows_num$pct_d[grepl("^p_", rows_num$key)]) - 100) < 1e-9)
ck$add("2 percentages", "Age-group percentages sum to 100 (each cohort)", TRUE,
       abs(sum(rows_num$pct_h[grepl("^a_", rows_num$key)]) - 100) < 1e-9 && abs(sum(rows_num$pct_d[grepl("^a_", rows_num$key)]) - 100) < 1e-9)

## ---- Export -----------------------------------------------------------------------------
utils::write.csv(data.frame(row = seq_len(nrow(main_table)), main_table, is_section_heading = seq_len(nrow(main_table)) %in% section_rows),
                 file.path(tab_dir, "Table1_v3.csv"), row.names = FALSE, fileEncoding = "UTF-8")
readr::write_csv(rows_num |> dplyr::select(key, n_h, den_h, pct_h, n_d, den_d, pct_d, decimals), file.path(tab_dir, "Table1_v3_Values.csv"))
ff <- "Arial"
ft <- flextable(main_table) |>
  set_header_labels(characteristic = "Characteristic", hospitalisation = "Hospitalisation\ncohort", mortality = "Mortality cohort\n(84-day endpoint)")
for (sr in section_rows) ft <- merge_at(ft, i = sr, j = 1:3, part = "body")
thin_rule <- fp_border(color = "#D0D7DB", width = 0.6); header_rule <- fp_border(color = "#7E8A90", width = 1.0)
section_rule <- fp_border(color = "#AEB9BE", width = 0.75)
ft <- ft |> border_remove() |> hline_top(part = "header", border = header_rule) |> hline_bottom(part = "header", border = header_rule) |>
  hline(i = seq_len(nrow(main_table)), part = "body", border = thin_rule) |>
  hline(i = setdiff(section_rows - 1L, 0L), part = "body", border = section_rule) |>
  bg(part = "header", bg = "#EEF1F3") |> bg(i = section_rows, part = "body", bg = "#F5F7F8") |>
  color(part = "all", color = "#263238") |> font(part = "all", fontname = ff) |>
  fontsize(part = "header", size = 9) |> fontsize(part = "body", size = 8.5) |> bold(part = "header", bold = TRUE) |>
  bold(i = section_rows, part = "body", bold = TRUE) |> bold(i = final_row, part = "body", bold = TRUE) |>
  align(j = "characteristic", align = "left", part = "all") |>
  align(j = c("hospitalisation", "mortality"), align = "center", part = "all") |> valign(part = "all", valign = "center") |>
  padding(part = "all", padding.top = 3, padding.bottom = 3, padding.left = 5, padding.right = 5) |>
  height(part = "header", height = 0.44) |> height(part = "body", height = 0.28) |> height(i = section_rows, part = "body", height = 0.26) |>
  width(j = "characteristic", width = 3.4) |> width(j = "hospitalisation", width = 1.5) |> width(j = "mortality", width = 1.5) |>
  set_table_properties(layout = "fixed", opts_word = list(split = FALSE, keep_with_next = TRUE))
ex <- function(lbl) excl$n[as.character(excl$restriction) == lbl]
table_note <- paste0(
  "The primary eligible population comprises confirmed chikungunya cases with symptom onset (or notification) in 2017 or later, ",
  "valid age and sex, and recorded DM, HTN and CKD status, restricted to individuals aged ≥1 year without the all-seven ",
  "recording pattern (all seven SINAN underlying-condition fields recorded as yes). Both restrictions were introduced after ",
  "post hoc data-quality assessment; they excluded ", v3_n(sum(excl$n) - n_elig), " records (", v3_n(ex(v3_restriction_levels[2])),
  " aged <1 year, ", v3_n(ex(v3_restriction_levels[3])), " with the all-seven pattern and ", v3_n(ex(v3_restriction_levels[4])),
  " with both). Hospitalisation and mortality cohorts were defined independently from the primary eligible population. The ",
  "hospitalisation outcome is any SINAN-recorded hospitalisation, without a time restriction. The mortality outcome is ",
  "SINAN-recorded chikungunya-attributed death (EVOLUCAO 2) within 84 days of symptom onset; it reflects deaths recorded by ",
  "surveillance, not mortality established through complete active follow-up. Cured cases and deaths from other causes are ",
  "non-events irrespective of case-closure date; ", n_late, " chikungunya-attributed deaths more than 84 days after onset are ",
  "non-events, and ", n_invalid, " record with death recorded before symptom onset was excluded. Outcome status unknown ",
  "comprises EVOLUCAO 4 (death under investigation), 9 (unknown) and blank or unmapped values. Outcome missingness uses the ",
  "primary eligible population as denominator; all other percentages use the outcome-specific analysis cohort. Core-condition ",
  "prevalences are marginal, whereas joint profiles are mutually exclusive. None denotes that none of the three core conditions ",
  "was recorded; it does not denote the absence of all underlying conditions. Percentages are shown to one decimal place, two ",
  "below 1% and three below 0.1%, with the same precision within a row. CKD, chronic kidney disease; DM, diabetes mellitus; ",
  "HTN, hypertension; IQR, interquartile range.")
doc <- read_docx() |>
  body_add_fpar(fpar(ftext("Table 1. ", prop = fp_text(font.family = ff, bold = TRUE, font.size = 10)),
                     ftext("Characteristics of the primary analytical population and outcome completeness",
                           prop = fp_text(font.family = ff, font.size = 10)))) |>
  body_add_par(value = "", style = "Normal") |> body_add_flextable(value = ft, align = "center") |>
  body_add_par(value = "", style = "Normal") |>
  body_add_fpar(fpar(ftext("Note. ", prop = fp_text(font.family = ff, italic = TRUE, font.size = 8)),
                     ftext(table_note, prop = fp_text(font.family = ff, font.size = 8))))
print(doc, target = file.path(tab_dir, "Table1_v3.docx"))
flextable::save_as_image(ft, path = file.path(tab_dir, "Table1_v3.png"), res = 200)

## ---- Study population paragraph -------------------------------------------------------------
pc <- function(k, col) { d <- rows_num$decimals[rows_num$key == k]; fmt_p(rows_num[[col]][rows_num$key == k], d) }
q <- function(x) stats::quantile(x, c(0.5, 0.25, 0.75), names = FALSE)
qh <- q(hosp_t$age_years); qd <- q(death_t$age_years)
para <- paste0(
  "The primary analytical population comprised ", v3_n(n_elig), " confirmed chikungunya cases aged ≥1 year with recorded ",
  "diabetes (DM), hypertension (HTN) and chronic kidney disease (CKD) status, after the exclusion of ", v3_n(sum(excl$n) - n_elig),
  " records identified in post hoc data-quality assessments (", v3_n(ex(v3_restriction_levels[2])), " infants aged <1 year, ",
  v3_n(ex(v3_restriction_levels[3])), " records with all seven underlying-condition fields recorded as yes, and ",
  v3_n(ex(v3_restriction_levels[4])), " meeting both criteria; Supplementary Figure [flowchart]). Hospitalisation status was recorded for ",
  v3_n(nrow(hosp_t)), " cases (", fmt_p(v3_pct(nrow(hosp_t), n_elig), 1), "% of the primary population), of whom ",
  v3_n(sum(hosp_t$event)), " (", pc("hosp", "pct_h"), "%) were hospitalised. The mortality cohort comprised ", v3_n(nrow(death_t)),
  " cases with a recorded final outcome, among whom ", v3_n(sum(death_t$event)), " (", pc("died", "pct_d"), "%) chikungunya-attributed ",
  "deaths were recorded within 84 days of symptom onset; ", n_late, " later deaths were classified as non-events and ", n_invalid,
  " record with death recorded before symptom onset was excluded. The median age was ", format(qh[1]), " years (IQR ", format(qh[2]), "–", format(qh[3]),
  ") in the hospitalisation cohort and ", format(qd[1]), " years (IQR ", format(qd[2]), "–", format(qd[3]), ") in the mortality cohort, and ",
  pc("female", "pct_h"), "% and ", pc("female", "pct_d"), "% of cases, respectively, were female. Children aged 1–14 years accounted for ",
  fmt_p(sum(rows_num$pct_h[rows_num$key %in% c("a_1-4", "a_5-14")]), 1), "% of the hospitalisation cohort and adults aged ≥60 years for ",
  fmt_p(sum(rows_num$pct_h[rows_num$key %in% c("a_60-74", "a_75+")]), 1), "%. In the hospitalisation cohort, HTN was recorded in ",
  pc("htn", "pct_h"), "% of cases, DM in ", pc("dm", "pct_h"), "% and CKD in ", pc("ckd", "pct_h"), "%; ", pc("p_None", "pct_h"),
  "% had none of the three core conditions recorded (corresponding figures in the mortality cohort: ", pc("htn", "pct_d"), "%, ",
  pc("dm", "pct_d"), "%, ", pc("ckd", "pct_d"), "% and ", pc("p_None", "pct_d"), "%). Multimorbidity profiles involving CKD were rare: ",
  "DM + CKD, HTN + CKD and DM + HTN + CKD comprised ", v3_n(ch[["p_DM+CKD"]]), " (", pc("p_DM+CKD", "pct_h"), "%), ", v3_n(ch[["p_HTN+CKD"]]),
  " (", pc("p_HTN+CKD", "pct_h"), "%) and ", v3_n(ch[["p_DM+HTN+CKD"]]), " (", pc("p_DM+HTN+CKD", "pct_h"), "%) cases in the ",
  "hospitalisation cohort and ", v3_n(cd[["p_DM+CKD"]]), ", ", v3_n(cd[["p_HTN+CKD"]]), " and ", v3_n(cd[["p_DM+HTN+CKD"]]),
  " cases in the mortality cohort (Table 1). The None profile denotes the absence of the three recorded core conditions, ",
  "not the absence of all underlying conditions.")
writeLines(c("# Study population (v3; manuscript-ready draft)", "",
             "Generated by `02_Script/97_v3_table1.R` from the same values as Table 1 (`tables/Table1_v3`).", "", para),
           file.path(tab_dir, "Study_population_paragraph_v3.md"))
ck$add("3 paragraph", "Paragraph built from the validated Table 1 values (no hard-coded numbers)", TRUE, grepl(v3_n(n_elig), para, fixed = TRUE))

print(main_table, right = FALSE)
cat("\n", para, "\n")
writeLines(utils::capture.output(utils::sessionInfo()), file.path(pm3_dir, "validation", "sessionInfo_97_table1.txt"))
ck$write()
log97("done")
