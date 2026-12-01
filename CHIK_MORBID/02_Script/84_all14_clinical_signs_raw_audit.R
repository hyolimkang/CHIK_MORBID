# ---------------------------------------------------------------------------
# 84_all14_clinical_signs_raw_audit.R
#
# Audit of records with all 14 SINAN clinical-sign fields recorded "yes"
# (raw code 1), step 1: raw-data reconstruction and descriptive audit.
#
#   1. Verifies the 14 fields (items 24-37, "Sinais clinicos") and their coding
#      against the SINAN data dictionary (01_Data/sinan_chik_docs/).
#   2. Parses every annual raw CSV (readr, all fields as character), records
#      field availability and the raw codes of each field in each file.
#   3. Reproduces the cleaning filter and aligns the raw rows with the
#      2,362,820 cleaned records by source file and row order (procedure of
#      script 70), verified row by row on source year, dates, decoded age, sex,
#      state, municipality and every field the cleaned file keeps from the same
#      form (5 sign fields, 7 comorbidities, hospitalisation, classification,
#      criterion, evolution). Stops on any mismatch.
#   4. Flags (raw codes): all14_yes, all14_recorded, n_signs_yes,
#      n_signs_recorded, all7_yes; 9, blank and structurally absent fields are
#      unknown/missing, never "yes".
#   5. Descriptive audit: prevalence by universe; distribution of the number
#      of positive signs; spike at 14 by year, state, unit; characteristics of
#      all-14-positive vs other records; plausibility markers; overlap with
#      all-seven-positive comorbidity records (four groups) and reconciliation
#      of the 11.9% vs 0.06% figure of script 70; selection diagnostics
#      (events removed, standardised outcome ratios, cells made sparse).
#
# Read-only for every existing file. Writes aggregates to
# 03_Output/all14_clinical_signs_sensitivity/{audit,validation}/ and the
# record-level flags to .../record_level/ (git-ignored). Runtime ~5-8 min.
# ---------------------------------------------------------------------------

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(readr)
  library(data.table)
})
options(warn = 1)
source("02_Script/all14_clinical_signs_functions.R")
for (d in c("audit", "validation", "record_level", "models")) dir.create(file.path(a14_dir, d), recursive = TRUE, showWarnings = FALSE)
writeLines(c("# Record-level flags derived from SINAN records: never commit.", "*", "!.gitignore"),
           file.path(a14_dir, "record_level", ".gitignore"))
writeLines(c("# Patient-level model objects and draws: never commit.", "*.rds"), file.path(a14_dir, "models", ".gitignore"))
log84 <- function(...) nc_log("84", ...)
aud <- function(...) file.path(a14_dir, "audit", ...)
val <- function(...) file.path(a14_dir, "validation", ...)
pct <- a14_pct
t0 <- Sys.time()

## 0. Checksums of everything this analysis must not change (re-checked by script 87).
readr::write_csv(dq_md5(a14_protected_files()), val("protected_files_md5_before.csv"))

## ============================================================
## 1. Data dictionary
## ============================================================
dict_lines <- gsub("\\s+", " ", unlist(strsplit(pdftools::pdf_text(a14_dict_path), "\n")))
dict_entry <- function(v) {
  pat <- paste0("^ ?([0-9]+) ", tolower(v), " char\\(([0-9]+)\\) ?(.*)$")
  i <- grep(pat, dict_lines)
  if (length(i) != 1) return(tibble::tibble(raw_field = v, found_in_dictionary = FALSE))
  m <- regmatches(dict_lines[i], regexec(pat, dict_lines[i]))[[1]]
  after <- paste(dict_lines[(i + 1):min(length(dict_lines), i + 3)], collapse = " ")
  before <- dict_lines[max(1, i - 1)]
  lab <- regmatches(after, regexpr("\\(([^)]*)\\)", after))
  tibble::tibble(raw_field = v, found_in_dictionary = TRUE, dictionary_item = as.integer(m[2]), dictionary_type = paste0("char(", m[3], ")"),
                 dictionary_categories = trimws(m[4]), dictionary_label_pt = if (length(lab)) gsub("[()]", "", lab) else NA_character_,
                 dictionary_section = trimws(sub("Sinal cl.*$", "", before)),
                 documented_1_sim = grepl("1 \\S+ Sim", m[4]), documented_2_nao = grepl("2 \\S+ N", m[4]),
                 documented_9_ignorado = grepl("9 \\S+ Ign", m[4]), mandatory_field = grepl("obrigat", before, ignore.case = TRUE))
}
dict <- purrr::map_dfr(c(names(a14_signs), names(a14_comorb)), dict_entry) |>
  dplyr::mutate(block = ifelse(raw_field %in% names(a14_signs), "Clinical sign (14)", "Underlying condition (7)"),
                english_label = c(a14_signs, c(DIABETES = "Diabetes", HIPERTENSA = "Hypertension", RENAL = "Chronic kidney disease",
                                               HEPATOPAT = "Hepatopathy", HEMATOLOG = "Haematological disease",
                                               ACIDO_PEPT = "Peptic ulcer disease", AUTO_IMUNE = "Autoimmune disease"))[raw_field],
                nature_of_finding = ifelse(raw_field %in% names(a14_signs), a14_sign_type[raw_field], "Pre-existing condition"),
                expected_item = c(a14_dict_item, setNames(38:44, c("DIABETES", "HEMATOLOG", "HEPATOPAT", "RENAL", "HIPERTENSA",
                                                                    "ACIDO_PEPT", "AUTO_IMUNE")))[raw_field])
## The separate dictionary field laco_n (item 110, "Prova do laco positiva", hemorrhagic manifestations) is NOT one of the 14.
laco_n <- grep("^ ?[0-9]+ laco_n char", dict_lines, value = TRUE)
readr::write_csv(dict, aud("dictionary_verification.csv"))
print(as.data.frame(dict[, c("raw_field", "dictionary_item", "dictionary_label_pt", "dictionary_section", "documented_1_sim",
                             "documented_2_nao", "documented_9_ignorado", "mandatory_field")]))
sg <- dict[dict$block == "Clinical sign (14)", ]
dict_ok <- nrow(sg) == 14 && all(sg$found_in_dictionary) && identical(sg$dictionary_item, unname(a14_dict_item)) &&
  all(sg$documented_1_sim & sg$documented_2_nao) && all(grepl("^Sinais", sg$dictionary_section))
if (!dict_ok) stop("The 14 clinical-sign fields could not be verified against the data dictionary")
log84("dictionary: 14 sign fields verified (items 24-37, 'Sinais clinicos', 1 = Sim, 2 = Nao); laco_n listed separately: %s",
      length(laco_n) == 1)

## ============================================================
## 2. Raw files (readr; all fields character, blanks kept as "")
## ============================================================
id_cols <- c("DT_NOTIFIC", "DT_SIN_PRI", "NU_IDADE_N", "CS_SEXO", "SG_UF", "SG_UF_NOT", "ID_MN_RESI", "ID_MUNICIP",
             "ID_UNIDADE", "CLASSI_FIN", "CRITERIO", "CLINC_CHIK", "TP_SISTEMA", "HOSPITALIZ", "EVOLUCAO")
code_cols <- c(names(a14_comorb), names(a14_signs), a14_alarm)
want <- c(id_cols, code_cols)
files <- sort(list.files(a14_raw_dir, pattern = "^CHIKBR[0-9]{2}[.]csv[.]zip$", full.names = TRUE))
raw_md5 <- tibble::tibble(file = basename(files), md5 = unname(tools::md5sum(files)), bytes = file.size(files))
avail <- list(); parse_chk <- list(); raw_list <- list(); site_cols <- list()
for (f in files) {
  year <- 2000L + as.integer(sub("^CHIKBR([0-9]{2}).*", "\\1", basename(f)))
  inside <- sub("[.]zip$", "", basename(f))
  header <- names(data.table::fread(cmd = sprintf("unzip -p %s %s", shQuote(f), shQuote(inside)), nrows = 0, sep = ","))
  present <- intersect(want, header)
  r <- readr::read_csv(f, col_types = readr::cols(.default = readr::col_character()), col_select = dplyr::all_of(present),
                       na = character(), locale = readr::locale(encoding = "latin1"), progress = FALSE, lazy = FALSE)
  rp <- readr::problems(r)
  r <- as.data.frame(r)
  ## Code distribution of every sign / comorbidity / alarm field in this file.
  avail[[f]] <- purrr::map_dfr(code_cols, function(v) {
    if (!v %in% header) return(tibble::tibble(file = basename(f), source_year = year, raw_field = v, field_present = FALSE, n_rows = nrow(r)))
    x <- r[[v]]
    oth <- x[!(x %in% c("1", "2", "9", "")) | is.na(x)]
    tibble::tibble(file = basename(f), source_year = year, raw_field = v, field_present = TRUE, n_rows = nrow(r),
                   n_code_1 = sum(x %in% "1"), n_code_2 = sum(x %in% "2"), n_code_9 = sum(x %in% "9"), n_blank = sum(x %in% ""),
                   n_row_level_missing = sum(is.na(x)), n_other_code = length(oth) - sum(is.na(x)),
                   other_codes = paste(utils::head(names(sort(table(oth[!is.na(oth)]), decreasing = TRUE)), 5), collapse = ";"))
  })
  ## Completeness of the reporting-site fields (a field present in the header can still be blank in every row).
  site_cols[[f]] <- purrr::map_dfr(c("ID_UNIDADE", "ID_MUNICIP", "SG_UF_NOT"), function(v) {
    x <- if (v %in% header) r[[v]] else rep(NA_character_, nrow(r))
    nb <- sum(is.na(x) | x == "")
    tibble::tibble(file = basename(f), source_year = year, raw_field = v, field_in_header = v %in% header, n_rows = nrow(r),
                   n_blank = nb, pct_blank = 100 * nb / nrow(r),
                   status = ifelse(!(v %in% header), "absent from file", ifelse(nb == nrow(r), "blank in every row (structurally unavailable)",
                                                                                 "available")))
  })
  ## Row-level NA in a present field (truncated/malformed raw row) is kept distinct from a structurally absent field.
  for (v in intersect(code_cols, present)) r[[v]][is.na(r[[v]])] <- "<row-NA>"
  for (v in setdiff(want, names(r))) r[[v]] <- NA_character_
  r$source_file <- basename(f); r$source_year <- year; r$raw_line <- seq_len(nrow(r)) + 1L
  raw_list[[f]] <- r[, c("source_file", "source_year", "raw_line", want)]
  parse_chk[[f]] <- tibble::tibble(file = basename(f), source_year = year, n_columns_in_file = length(header), rows_readr = nrow(r),
                                   readr_parsing_problems = nrow(rp), sign_fields_present = sum(names(a14_signs) %in% header),
                                   comorbidity_fields_present = sum(names(a14_comorb) %in% header),
                                   alarm_fields_present = sum(a14_alarm %in% header))
  log84("%s: %d rows; %d of 14 sign fields; %d comorbidity fields; readr problems %d", basename(f), nrow(r),
        sum(names(a14_signs) %in% header), sum(names(a14_comorb) %in% header), nrow(rp))
}
avail <- dplyr::bind_rows(avail); parse_chk <- dplyr::bind_rows(parse_chk); site_cols <- dplyr::bind_rows(site_cols)
readr::write_csv(avail, aud("raw_field_availability_and_codes_by_file.csv"))
readr::write_csv(site_cols, aud("raw_reporting_site_fields_by_file.csv")); print(as.data.frame(site_cols[site_cols$raw_field == "ID_UNIDADE", ]))
unit_files_unavailable <- site_cols$file[site_cols$raw_field == "ID_UNIDADE" & site_cols$status != "available"]
readr::write_csv(parse_chk, val("raw_parse_summary.csv")); readr::write_csv(raw_md5, val("raw_file_checksums.csv"))
raw <- data.table::rbindlist(raw_list, use.names = TRUE); rm(raw_list); invisible(gc())

## ============================================================
## 3. Cleaning filter and record alignment (procedure of script 70)
## ============================================================
pdate <- function(x) as.Date(ifelse(is.na(x) | x == "", NA_character_, x), format = "%Y-%m-%d")
raw[, date_onset := pdate(DT_SIN_PRI)]; raw[, date_notification := pdate(DT_NOTIFIC)]
raw[, event_date := data.table::fifelse(is.na(date_onset), date_notification, date_onset)]
raw[, keep := !is.na(event_date) & as.integer(format(event_date, "%Y")) >= 2015 & as.integer(format(event_date, "%Y")) <= 2025]
raw_sign_flags_all <- a14_sign_flags(as.matrix(raw[, names(a14_signs), with = FALSE]))
raw_comorb_flags_all <- a14_comorb_flags(as.matrix(raw[, names(a14_comorb), with = FALSE]))
raw_all_n <- nrow(raw); raw_all_unavail <- sum(raw_sign_flags_all$signs_structurally_unavailable)
kept <- raw[keep == TRUE]; rm(raw); invisible(gc())
cl <- readRDS(nc_data_path)
decode_age <- function(x) {   # same rule as 02_clean decode_age_years()
  v <- suppressWarnings(as.integer(x)); u <- v %/% 1000; val <- v %% 1000
  dplyr::case_when(u == 1L ~ val / (24 * 365.25), u == 2L ~ val / 365.25, u == 3L ~ val / 12, u == 4L ~ as.numeric(val), TRUE ~ NA_real_)
}
map_sim_nao <- c(`1` = "yes", `2` = "no", `9` = "unknown")
rec_sn <- function(x) unname(map_sim_nao[as.character(x)])
blank_na <- function(x) { x <- as.character(x); x[!is.na(x) & x == ""] <- NA_character_; x }
same <- function(a, b) { a <- blank_na(a); b <- blank_na(b); (is.na(a) & is.na(b)) | (!is.na(a) & !is.na(b) & a == b) }
nmis <- function(a, b) sum(!same(a, b))
age_raw <- decode_age(kept$NU_IDADE_N)
map_sex <- c(M = "male", F = "female", I = "unknown")
map_criterio <- c(`1` = "laboratory", `2` = "clinical_epi", `3` = "clinical", `9` = "unknown")
map_evolucao <- c(`1` = "cured", `2` = "death_chik", `3` = "death_other", `4` = "death_under_investigation", `9` = "unknown")
n_ok <- nrow(kept) == nrow(cl)
if (!n_ok) stop(sprintf("Reproduced filter gives %d rows; cleaned file has %d", nrow(kept), nrow(cl)))
align <- tibble::tibble(
  check = c("Rows after reproduced cleaning filter = rows in cleaned file",
            "Source year", "Notification date", "Onset date", "Decoded age (exact)", "Sex (CS_SEXO M/F/I)",
            "Residence state code", "Residence municipality (6-digit codes)",
            paste0("Sign field ", names(a14_cleaned_signs), " -> cleaned ", a14_cleaned_signs, " (documented recode)"),
            paste0("Comorbidity field ", names(a14_comorb), " -> cleaned ", a14_comorb, " (documented recode)"),
            "HOSPITALIZ -> hospitalised", "CLASSI_FIN = 13 <-> is_confirmed_chik", "CRITERIO -> criterion", "EVOLUCAO -> evolution"),
  n_compared = nrow(cl),
  n_mismatch = c(
    0L, sum(kept$source_year != cl$source_year), nmis(kept$date_notification, cl$date_notification),
    nmis(kept$date_onset, cl$date_onset),
    sum(!((is.na(age_raw) & is.na(cl$age_years)) | (!is.na(age_raw) & !is.na(cl$age_years) & abs(age_raw - cl$age_years) < 1e-9))),
    nmis(unname(map_sex[kept$CS_SEXO]), cl$sex), nmis(kept$SG_UF, cl$uf_residence),
    nmis(ifelse(nchar(kept$ID_MN_RESI) == 6, kept$ID_MN_RESI, NA_character_), cl$muni_residence6),
    sapply(names(a14_cleaned_signs), function(v) nmis(rec_sn(kept[[v]]), cl[[a14_cleaned_signs[[v]]]])),
    sapply(names(a14_comorb), function(v) nmis(rec_sn(kept[[v]]), cl[[a14_comorb[[v]]]])),
    nmis(rec_sn(kept$HOSPITALIZ), cl$hospitalised), sum((kept$CLASSI_FIN %in% "13") != (cl$is_confirmed_chik %in% TRUE)),
    nmis(unname(map_criterio[kept$CRITERIO]), cl$criterion), nmis(unname(map_evolucao[kept$EVOLUCAO]), cl$evolution))) |>
  dplyr::mutate(pass = n_mismatch == 0)
readr::write_csv(align, val("alignment_raw_vs_cleaned.csv"))
print(as.data.frame(align), right = FALSE)
if (!all(align$pass)) stop("Raw-to-cleaned record alignment failed - flags cannot be attached")
log84("alignment: %d / %d row-by-row checks passed on %d records", sum(align$pass), nrow(align), nrow(cl))

## ============================================================
## 4. Flags (raw codes), aligned to cleaned rows
## ============================================================
fs <- a14_sign_flags(as.matrix(kept[, names(a14_signs), with = FALSE]))
fc <- a14_comorb_flags(as.matrix(kept[, names(a14_comorb), with = FALSE]))
yes_mat <- as.matrix(kept[, names(a14_signs), with = FALSE]) == "1"; yes_mat[is.na(yes_mat)] <- FALSE
stopifnot(identical(fc$all7_yes, dq_flag_seven(cl)))
alarm_m <- as.matrix(kept[, a14_alarm, with = FALSE])
prof_lookup <- c(`000` = "None", `100` = "DM", `010` = "HTN", `001` = "CKD", `110` = "DM+HTN", `101` = "DM+CKD",
                 `011` = "HTN+CKD", `111` = "DM+HTN+CKD")
el <- dq_eligible_mask(cl)
d <- data.table::data.table(
  source_file = kept$source_file, event_year = as.integer(format(cl$event_date, "%Y")),
  notification_year = as.integer(format(cl$date_notification, "%Y")),
  state = data.table::fifelse(as.character(cl$uf_residence) %in% names(a14_state_lookup),
                              unname(a14_state_lookup[as.character(cl$uf_residence)]), "Unknown/invalid"),
  age = cl$age_years, sex = data.table::fifelse(is.na(cl$sex), "missing", as.character(cl$sex)),
  confirmed = cl$is_confirmed_chik %in% TRUE, eligible = el,
  criterion = data.table::fifelse(is.na(cl$criterion), "missing", cl$criterion),
  clinical_form = data.table::fifelse(is.na(cl$clinical_form), "missing", cl$clinical_form),
  hospitalised = data.table::fifelse(is.na(cl$hospitalised), "missing", cl$hospitalised),
  evolution = data.table::fifelse(is.na(cl$evolution), "missing", cl$evolution),
  unit = data.table::fifelse(is.na(kept$ID_UNIDADE) | kept$ID_UNIDADE == "", NA_character_, kept$ID_UNIDADE),
  notif_muni = data.table::fifelse(is.na(kept$ID_MUNICIP) | kept$ID_MUNICIP == "", NA_character_, kept$ID_MUNICIP),
  notif_state = unname(a14_state_lookup[substr(kept$ID_MUNICIP, 1, 2)]),   # state of the notifying municipality (IBGE code prefix)
  tp_sistema = data.table::fifelse(kept$TP_SISTEMA %in% c("1", "2"), kept$TP_SISTEMA, "other/missing"),
  alarm_any_yes = rowSums(alarm_m == "1", na.rm = TRUE) > 0,
  alarm_any_recorded = rowSums(alarm_m == "1" | alarm_m == "2", na.rm = TRUE) > 0,
  core_profile = ifelse(el, unname(prof_lookup[paste0(as.integer(cl$diabetes %in% "yes"), as.integer(cl$hypertension %in% "yes"),
                                                      as.integer(cl$renal_disease %in% "yes"))]), NA_character_))
d <- cbind(d, fs, fc)
d[, `:=`(hosp = eligible & hospitalised %in% c("no", "yes"), death = eligible & !is.na(cl$died_from_chik),
         y_hosp = hospitalised %in% "yes", y_death = cl$died_from_chik %in% TRUE,
         age_group = as.character(cut_age(age)),
         age_fine = as.character(cut(age, c(0, 1, 5, 15, 40, 60, 75, 101), right = FALSE,
                                     labels = c("<1", "1-4", "5-14", "15-39", "40-59", "60-74", "75+"))),
         group = a14_overlap_group(all7_yes, all14_yes), unit_recorded = !is.na(unit),
         unit_code_status = data.table::fifelse(source_file %in% unit_files_unavailable, "Not published in source file (CHIKBR19)",
                                                data.table::fifelse(is.na(unit), "Published file, blank", "Recorded")))]
rm(alarm_m); invisible(gc())
cnt_ok <- c(eligible = sum(d$eligible) == expected_counts$eligible, hosp_n = sum(d$hosp) == expected_counts$hosp_n,
            hosp_events = sum(d$y_hosp[d$hosp]) == expected_counts$hosp_events, death_n = sum(d$death) == expected_counts$death_n,
            death_events = sum(d$y_death[d$death]) == expected_counts$death_events)
print(cnt_ok); if (!all(cnt_ok)) stop("Primary cohort counts not reproduced from the cleaned file")

flag_chk <- tibble::tibble(
  check = c("Cleaned records with flags", "all14_yes implies all14_recorded", "all14_recorded implies all 14 fields available",
            "n_signs_recorded = n_signs_yes + n_signs_no", "n_signs_yes + no + 9 + blank + other + unavailable = 14",
            "Sign fields structurally unavailable only in files without the fields (CHIKBR15-16)",
            "Raw all-seven (codes = 1) = cleaned all-seven ('yes'), every record",
            "Records with a code outside {1, 2, 9, blank} in any sign field",
            "Exactly 14 sign fields used", "Field names = data-dictionary items 24-37"),
  value = c(nrow(d), all(d$all14_recorded[d$all14_yes]), all(d$n_signs_available[d$all14_recorded] == 14),
            all(d$n_signs_recorded == d$n_signs_yes + d$n_signs_no),
            all(d$n_signs_yes + d$n_signs_no + d$n_signs_unknown9 + d$n_signs_blank + d$n_signs_other_code + (14 - d$n_signs_available) == 14),
            all(d$source_file[d$signs_structurally_unavailable] %in% c("CHIKBR15.csv.zip", "CHIKBR16.csv.zip")),
            identical(fc$all7_yes, dq_flag_seven(cl)), sum(d$n_signs_other_code > 0),
            length(a14_signs) == 14 && !anyDuplicated(names(a14_signs)), identical(sg$raw_field, names(a14_signs))))
readr::write_csv(flag_chk |> dplyr::mutate(value = as.character(value)), val("flag_definition_checks.csv"))
print(as.data.frame(flag_chk))

## Record-level flags (git-ignored): consumed by scripts 85 and 87.
flags <- data.table::data.table(cleaned_row = seq_len(nrow(cl)), source_file = kept$source_file, source_year = kept$source_year,
                                raw_line = kept$raw_line, age_decoded = age_raw)
flags <- cbind(flags, fs, fc)
data.table::setattr(flags, "cleaned_md5", unname(tools::md5sum(nc_data_path)))
data.table::setattr(flags, "created_by", "02_Script/84_all14_clinical_signs_raw_audit.R")
saveRDS(flags, a14_flags_path); rm(flags); invisible(gc())
log84("record-level flags saved (git-ignored)")

## ============================================================
## 5. Prevalence by universe (section 3A)
## ============================================================
univ <- list(`Cleaned file (event date 2015-2025)` = rep(TRUE, nrow(d)),
             `Cleaned file, files with sign fields (CHIKBR17-25)` = !d$signs_structurally_unavailable,
             `Confirmed chikungunya` = d$confirmed, `Core-3 eligible cohort` = d$eligible,
             `Hospitalisation cohort` = d$hosp, `Mortality cohort` = d$death)
ev_of <- function(nm) if (nm == "Hospitalisation cohort") d$y_hosp else if (nm == "Mortality cohort") d$y_death else NULL
prev <- dplyr::bind_rows(
  tibble::tibble(universe = "All raw records (11 annual files, before date filter)", n_total = raw_all_n,
                 n_signs_structurally_unavailable = raw_all_unavail,
                 n_all14_recorded = sum(raw_sign_flags_all$all14_recorded), n_any_sign_unknown_or_missing = sum(!raw_sign_flags_all$all14_recorded),
                 n_any_sign_coded_9 = sum(raw_sign_flags_all$n_signs_unknown9 > 0), n_any_sign_blank = sum(raw_sign_flags_all$n_signs_blank > 0),
                 n_all14_yes = sum(raw_sign_flags_all$all14_yes), n_all14_no = sum(raw_sign_flags_all$all14_no),
                 n_all7_yes = sum(raw_comorb_flags_all$all7_yes), n_both_all7_all14 = sum(raw_comorb_flags_all$all7_yes & raw_sign_flags_all$all14_yes),
                 n_excluded_C = sum(raw_sign_flags_all$all14_yes), n_retained_C = sum(!raw_sign_flags_all$all14_yes),
                 n_excluded_D = sum(raw_comorb_flags_all$all7_yes | raw_sign_flags_all$all14_yes),
                 n_retained_D = sum(!(raw_comorb_flags_all$all7_yes | raw_sign_flags_all$all14_yes))),
  purrr::imap_dfr(univ, function(m, nm) {
    x <- d[m]; ev <- ev_of(nm); e <- if (is.null(ev)) NULL else ev[m]
    tibble::tibble(universe = nm, n_total = nrow(x), n_signs_structurally_unavailable = sum(x$signs_structurally_unavailable),
                   n_all14_recorded = sum(x$all14_recorded), n_any_sign_unknown_or_missing = sum(!x$all14_recorded),
                   n_any_sign_coded_9 = sum(x$n_signs_unknown9 > 0), n_any_sign_blank = sum(x$n_signs_blank > 0),
                   n_all14_yes = sum(x$all14_yes), n_all14_no = sum(x$all14_no), n_all7_yes = sum(x$all7_yes),
                   n_both_all7_all14 = sum(x$all7_yes & x$all14_yes),
                   n_excluded_C = sum(x$all14_yes), n_retained_C = sum(!x$all14_yes),
                   n_excluded_D = sum(x$all7_yes | x$all14_yes), n_retained_D = sum(!(x$all7_yes | x$all14_yes)),
                   events_total = if (is.null(e)) NA_integer_ else sum(e),
                   events_excluded_C = if (is.null(e)) NA_integer_ else sum(e[x$all14_yes]),
                   events_excluded_D = if (is.null(e)) NA_integer_ else sum(e[x$all7_yes | x$all14_yes]))
  })) |>
  dplyr::mutate(pct_all14_recorded = pct(n_all14_recorded, n_total), pct_any_sign_unknown_or_missing = pct(n_any_sign_unknown_or_missing, n_total),
                pct_all14_yes_of_total = pct(n_all14_yes, n_total), pct_all14_yes_of_all14_recorded = pct(n_all14_yes, n_all14_recorded),
                pct_all14_no_of_all14_recorded = pct(n_all14_no, n_all14_recorded), pct_excluded_C = pct(n_excluded_C, n_total),
                pct_excluded_D = pct(n_excluded_D, n_total))
readr::write_csv(prev, aud("prevalence_by_universe.csv"))
print(as.data.frame(prev[, c("universe", "n_total", "n_all14_recorded", "n_all14_yes", "pct_all14_yes_of_total",
                             "pct_all14_yes_of_all14_recorded", "n_both_all7_all14", "events_excluded_C")]), digits = 4)

## Per-field prevalence (records with all 14 recorded; excluding all-14-positive records).
sign_prev <- purrr::map_dfr(c("Cleaned file (event date 2015-2025)", "Core-3 eligible cohort"), function(nm) {
  m <- univ[[nm]] & d$all14_recorded
  purrr::map_dfr(names(a14_signs), function(v) {
    k <- match(v, names(a14_signs))
    tibble::tibble(universe = nm, raw_field = v, label = a14_signs[[v]], nature = a14_sign_type[[v]],
                   pct_yes_all_recorded = 100 * mean(yes_mat[m, k]), pct_yes_excluding_all14 = 100 * mean(yes_mat[m & !d$all14_yes, k]),
                   pct_yes_infants_lt1_excluding_all14 = 100 * mean(yes_mat[m & !d$all14_yes & d$age_fine %in% "<1", k]),
                   n_infants_lt1_recorded_excluding_all14 = sum(m & !d$all14_yes & d$age_fine %in% "<1"))
  })
})
readr::write_csv(sign_prev, aud("sign_prevalence_by_field.csv"))

## ============================================================
## 6. Number of positive signs (section 3B)
## ============================================================
dist <- purrr::imap_dfr(univ[-2], function(m, nm) {
  x <- d[m & d$all14_recorded, .N, by = n_signs_yes]
  tibble::tibble(universe = nm, n_signs_yes = 0:14) |> dplyr::left_join(tibble::as_tibble(x), by = "n_signs_yes") |>
    dplyr::mutate(n = dplyr::coalesce(N, 0L), denominator_all14_recorded = sum(m & d$all14_recorded),
                  pct_of_all14_recorded = pct(n, denominator_all14_recorded)) |> dplyr::select(-N)
})
readr::write_csv(dist, aud("positive_sign_count_distribution.csv"))
spike <- dist |> dplyr::group_by(universe) |>
  dplyr::summarise(denominator_all14_recorded = dplyr::first(denominator_all14_recorded),
                   n_0 = n[n_signs_yes == 0], n_10 = n[n_signs_yes == 10], n_11 = n[n_signs_yes == 11], n_12 = n[n_signs_yes == 12],
                   n_13 = n[n_signs_yes == 13], n_14 = n[n_signs_yes == 14], .groups = "drop") |>
  dplyr::mutate(ratio_11_to_10 = n_11 / n_10, ratio_12_to_11 = n_12 / n_11, ratio_13_to_12 = n_13 / n_12, ratio_14_to_13 = n_14 / n_13,
                excess_factor_14 = ratio_14_to_13 / ratio_13_to_12)
readr::write_csv(spike, aud("spike_metrics_by_universe.csv")); print(as.data.frame(spike), digits = 4)

spike_tab <- function(x, byv, nm, label) x[all14_recorded == TRUE, .(n_recorded = .N, n_0 = sum(n_signs_yes == 0L), n_12 = sum(n_signs_yes == 12L),
                                                                    n_13 = sum(n_signs_yes == 13L), n_14 = sum(n_signs_yes == 14L)), by = byv][
  , `:=`(pct_14_of_recorded = pct(n_14, n_recorded), ratio_14_to_13 = data.table::fifelse(n_13 > 0, n_14 / n_13, NA_real_),
         spike_14_gt_13 = n_14 > n_13, stratifier = label, universe = nm)][]
strata <- data.table::rbindlist(lapply(c("Cleaned file (event date 2015-2025)", "Core-3 eligible cohort"), function(nm) {
  x <- d[univ[[nm]]]
  data.table::rbindlist(list(
    spike_tab(x, "event_year", nm, "Event year")[, stratum := as.character(event_year)][, event_year := NULL],
    spike_tab(x, "notification_year", nm, "Notification year")[, stratum := as.character(notification_year)][, notification_year := NULL],
    spike_tab(x, "state", nm, "State of residence")[, stratum := state][, state := NULL],
    spike_tab(x, "source_file", nm, "Source file")[, stratum := source_file][, source_file := NULL]), use.names = TRUE)
}), use.names = TRUE)
data.table::setcolorder(strata, c("universe", "stratifier", "stratum"))
readr::write_csv(strata[order(universe, stratifier, stratum)], aud("spike_by_year_state_file.csv"))
spike_strata_summary <- strata[n_recorded >= 1000, .(n_strata_ge1000_recorded = .N, n_with_14_gt_13 = sum(spike_14_gt_13),
                                                     n_with_any_14 = sum(n_14 > 0), min_pct14 = min(pct_14_of_recorded),
                                                     max_pct14 = max(pct_14_of_recorded)), by = .(universe, stratifier)]
readr::write_csv(spike_strata_summary, aud("spike_by_stratum_summary.csv")); print(spike_strata_summary)

## Notifying health units (codes masked; aggregate only). ID_UNIDADE is blank in every row of the
## files listed in unit_files_unavailable (CHIKBR19), so unit statistics cover the other files only;
## the notifying municipality (ID_MUNICIP, complete in every file) is analysed as well.
modal_chr <- function(x) { t <- table(x); if (length(t)) names(t)[which.max(t)] else NA_character_ }
unit_summ <- function(nm, key = "unit") {
  x <- d[univ[[nm]] & d$all14_recorded & !is.na(d[[key]]), .(n_recorded = .N, n_13 = sum(n_signs_yes == 13L), n_14 = sum(all14_yes),
                                                              n_all7 = sum(all7_yes), notifying_state = modal_chr(notif_state)),
         by = c(key)][order(-n_14, -n_recorded)]
  data.table::setnames(x, key, "unit")
  big <- x[n_recorded >= 500]
  list(summary = tibble::tibble(
    universe = nm, level = ifelse(key == "unit", "Notifying health unit (ID_UNIDADE; files other than CHIKBR19)", "Notifying municipality (ID_MUNICIP; all files)"),
    n_records_covered = sum(x$n_recorded), n_all14_covered = sum(x$n_14),
    n_units = nrow(x), n_units_with_all14 = sum(x$n_14 > 0), n_all14_records = sum(x$n_14),
    pct_all14_from_top1_unit = pct(sum(utils::head(x$n_14, 1)), sum(x$n_14)), pct_all14_from_top10_units = pct(sum(utils::head(x$n_14, 10)), sum(x$n_14)),
    pct_all14_from_top50_units = pct(sum(utils::head(x$n_14, 50)), sum(x$n_14)),
    pct_recorded_records_in_top10_all14_units = pct(sum(utils::head(x$n_recorded, 10)), sum(x$n_recorded)),
    n_units_with_ge10_all14 = sum(x$n_14 >= 10), median_within_unit_pct_all14_units_ge10 = stats::median(pct(x$n_14, x$n_recorded)[x$n_14 >= 10]),
    n_units_ge20_recorded_with_within_pct_ge10 = sum(x$n_recorded >= 20 & pct(x$n_14, x$n_recorded) >= 10),
    n_all14_in_units_ge20_recorded_with_within_pct_ge10 = sum(x$n_14[x$n_recorded >= 20 & pct(x$n_14, x$n_recorded) >= 10]),
    n_units_ge500_recorded = nrow(big), n_units_ge500_with_14_gt_13 = sum(big$n_14 > big$n_13),
    n_units_ge500_with_any_14 = sum(big$n_14 > 0), n_units_ge500_with_zero_14 = sum(big$n_14 == 0)),
    top = x[seq_len(min(30, nrow(x))), .(universe = nm, level = ifelse(key == "unit", "unit", "municipality"), rank = seq_len(.N),
                                         notifying_state, n_recorded, n_13, n_14, pct_14 = pct(n_14, n_recorded), n_all7)],
    units = x)
}
us <- lapply(c("Cleaned file (event date 2015-2025)", "Core-3 eligible cohort"), unit_summ)
ms <- lapply(c("Cleaned file (event date 2015-2025)", "Core-3 eligible cohort"), unit_summ, key = "notif_muni")
readr::write_csv(dplyr::bind_rows(lapply(c(us, ms), `[[`, "summary")), aud("notifying_unit_concentration.csv"))
readr::write_csv(data.table::rbindlist(lapply(c(us, ms), `[[`, "top")), aud("top_notifying_units_and_municipalities_masked.csv"))
print(as.data.frame(dplyr::bind_rows(lapply(c(us, ms), `[[`, "summary"))), digits = 3)
high_units <- us[[1]]$units[n_recorded >= 20 & pct(n_14, n_recorded) >= 10, unit]
top_muni <- ms[[2]]$units$unit[1]                         # notifying municipality with most all-14-positive eligible records
top10_muni <- utils::head(ms[[2]]$units$unit, 10)
d[, top_muni_flag := notif_muni %in% top_muni]
## Profile of the largest cluster (top notifying municipality) vs other all-14-positive records (core-3 eligible).
clu <- d[eligible == TRUE][, cl_grp := data.table::fifelse(!all14_yes, "Other records (not all-14-positive)",
                                                           data.table::fifelse(notif_muni %in% top_muni, "All-14-positive, top notifying municipality",
                                                                               "All-14-positive, other municipalities"))]
cluster_prof <- clu[, .(n = .N, n_event_year_2019 = sum(event_year == 2019L),
                        notifying_state = if (data.table::uniqueN(notif_state) == 1) notif_state[1] else NA_character_,
                        pct_hosp_field_missing_or_unknown = pct(sum(hospitalised %in% c("missing", "unknown")), .N),
                        n_in_hosp_cohort = sum(hosp), n_hospitalised = sum(y_hosp & hosp), n_in_mortality_cohort = sum(death),
                        pct_lab_confirmed = pct(sum(criterion == "laboratory"), .N), median_age = stats::median(age),
                        n_all7 = sum(all7_yes), pct_unit_code_not_published = pct(sum(unit_code_status == "Not published in source file (CHIKBR19)"), .N)),
                     by = cl_grp]
## the same municipality's records that are NOT all-14-positive, for comparison of field completion
muni_other <- clu[notif_muni %in% top_muni & !all14_yes, .(cl_grp = "Other records, top notifying municipality", n = .N,
                                                          n_event_year_2019 = sum(event_year == 2019L),
                                                          notifying_state = if (data.table::uniqueN(notif_state) == 1) notif_state[1] else NA_character_,
                                                          pct_hosp_field_missing_or_unknown = pct(sum(hospitalised %in% c("missing", "unknown")), .N),
                                                          n_in_hosp_cohort = sum(hosp), n_hospitalised = sum(y_hosp & hosp), n_in_mortality_cohort = sum(death),
                                                          pct_lab_confirmed = pct(sum(criterion == "laboratory"), .N), median_age = stats::median(age),
                                                          n_all7 = sum(all7_yes), pct_unit_code_not_published = pct(sum(unit_code_status == "Not published in source file (CHIKBR19)"), .N))]
cluster_prof <- data.table::rbindlist(list(cluster_prof, muni_other), use.names = TRUE)
readr::write_csv(cluster_prof, aud("cluster_profile_top_notifying_municipality.csv")); print(as.data.frame(cluster_prof), digits = 3)
rm(clu); invisible(gc())

## Does the excess at 14 persist outside the largest clusters? (core-3 eligible cohort)
spike_one <- function(m, label) {
  x <- d[m & d$all14_recorded]; k <- tabulate(x$n_signs_yes + 1L, 15)
  tibble::tibble(subset = label, n_recorded = nrow(x), n_11 = k[12], n_12 = k[13], n_13 = k[14], n_14 = k[15], pct_14 = pct(k[15], nrow(x)),
                 ratio_13_to_12 = k[14] / k[13], ratio_14_to_13 = k[15] / k[14], excess_factor_14 = (k[15] / k[14]) / (k[14] / k[13]))
}
top10_units <- utils::head(us[[2]]$units$unit, 10)
elg <- d$eligible
spike_sens <- dplyr::bind_rows(
  spike_one(elg, "Core-3 eligible cohort, all records"),
  spike_one(elg & d$state != "RJ", "Excluding state of residence Rio de Janeiro (RJ)"),
  spike_one(elg & d$event_year != 2019, "Excluding event year 2019"),
  spike_one(elg & d$state != "RJ" & d$event_year != 2019, "Excluding RJ and event year 2019"),
  spike_one(elg & !(d$notif_muni %in% top_muni), "Excluding the notifying municipality with most all-14-positive records"),
  spike_one(elg & !(d$notif_muni %in% top10_muni), "Excluding the 10 notifying municipalities with most all-14-positive records"),
  spike_one(elg & !(d$source_file %in% unit_files_unavailable) & !(d$unit %in% top10_units),
            "Files with unit codes (not CHIKBR19), excluding the 10 units with most all-14-positive records"),
  spike_one(elg & !(d$source_file %in% unit_files_unavailable) & !(d$unit %in% high_units),
            "Files with unit codes (not CHIKBR19), excluding units with >= 10% all-14-positive records"),
  spike_one(elg & !d$all7_yes, "Excluding all-seven-positive records"))
readr::write_csv(spike_sens, aud("spike_metrics_excluding_clusters.csv")); print(as.data.frame(spike_sens), digits = 3)
sy <- d[eligible == TRUE & all14_recorded == TRUE, .(n_recorded = .N, n_13 = sum(n_signs_yes == 13L), n_14 = sum(all14_yes)), by = .(state, event_year)][n_14 > 0][
  order(-n_14)][, `:=`(pct_of_all14 = pct(n_14, sum(n_14)), pct_within_cell = pct(n_14, n_recorded))][]
readr::write_csv(sy, aud("all14_by_state_and_year_eligible.csv")); print(utils::head(sy, 10))

## ============================================================
## 7. Characteristics (section 3C)
## ============================================================
cmp_groups <- function(x) list(`All-fourteen-positive` = x$all14_yes, `Other, all 14 recorded` = !x$all14_yes & x$all14_recorded,
                               `Other, any recording` = !x$all14_yes)
char_vars <- list(age_group = "Age group (manuscript)", age_fine = "Age group (fine)", sex = "Sex", event_year = "Event year",
                  notification_year = "Notification year", state = "State of residence", criterion = "Confirmation criterion",
                  clinical_form = "Clinical form", n_cond_yes = "Number of underlying-condition fields 'yes' (0-7)",
                  all7_yes = "All seven underlying conditions 'yes'", core_profile = "Core profile",
                  hospitalised = "Hospitalisation field", evolution = "Evolution field", alarm_any_yes = "Any alarm sign recorded 'yes'",
                  alarm_any_recorded = "Any alarm-sign field recorded (1 or 2)", tp_sistema = "Data-entry system (TP_SISTEMA)",
                  unit_code_status = "Notifying-unit code (ID_UNIDADE; not published in CHIKBR19)",
                  top_muni_flag = "Notified by the municipality with most all-14-positive records")
chars <- purrr::map_dfr(c("Confirmed chikungunya", "Core-3 eligible cohort"), function(nm) {
  x <- d[univ[[nm]]]; g <- cmp_groups(x)
  purrr::imap_dfr(char_vars, function(lab, v) {
    vals <- as.character(x[[v]]); vals[is.na(vals)] <- if (v == "core_profile") "Not in core-3 eligible cohort" else "Unknown/missing"
    lv <- sort(unique(vals))
    if (v == "core_profile") lv <- intersect(c(core_profile_levels, "Not in core-3 eligible cohort"), lv)
    if (v %in% c("age_group")) lv <- intersect(c(age_levels, "Unknown/missing"), lv)
    if (v %in% c("age_fine")) lv <- intersect(c("<1", "1-4", "5-14", "15-39", "40-59", "60-74", "75+", "Unknown/missing"), lv)
    purrr::map_dfr(lv, function(l) {
      out <- tibble::tibble(universe = nm, variable = lab, level = l)
      for (gn in names(g)) { n_g <- sum(g[[gn]]); k <- sum(vals[g[[gn]]] == l)
        out[[paste0("n_", gn)]] <- k; out[[paste0("pct_", gn)]] <- pct(k, n_g) }
      out
    })
  })
})
names(chars) <- gsub("[ ,'-]+", "_", names(chars))
readr::write_csv(chars, aud("characteristics_all14_vs_other.csv"))
age_summ <- purrr::map_dfr(c("Confirmed chikungunya", "Core-3 eligible cohort"), function(nm) {
  x <- d[univ[[nm]]]; g <- cmp_groups(x)
  purrr::imap_dfr(g, function(m, gn) tibble::tibble(universe = nm, group = gn, n = sum(m), mean_age = mean(x$age[m], na.rm = TRUE),
    median_age = stats::median(x$age[m], na.rm = TRUE), q1_age = stats::quantile(x$age[m], 0.25, na.rm = TRUE, names = FALSE),
    q3_age = stats::quantile(x$age[m], 0.75, na.rm = TRUE, names = FALSE), pct_female = pct(sum(x$sex[m] == "female"), sum(m)),
    n_units = data.table::uniqueN(x$unit[m & !is.na(x$unit)])))
})
readr::write_csv(age_summ, aud("characteristics_age_summary.csv")); print(as.data.frame(age_summ), digits = 3)

## Crude outcomes: all-14-positive vs other, and by number of positive signs.
wil <- function(e, n) { w <- nc_wilson(e, n); list(lo = ifelse(e == 0, 0, w$lower), hi = w$upper) }   # exact 0 lower limit for 0 events
crude_out <- purrr::map_dfr(c(hosp = "Hospitalisation cohort", death = "Mortality cohort"), function(nm) {
  x <- d[univ[[nm]]]; y <- if (nm == "Hospitalisation cohort") x$y_hosp else x$y_death
  purrr::imap_dfr(c(cmp_groups(x), list(`All records` = rep(TRUE, nrow(x)))), function(m, gn) {
    w <- wil(sum(y[m]), sum(m))
    tibble::tibble(cohort = nm, group = gn, n = sum(m), events = sum(y[m]), crude_risk_pct = pct(sum(y[m]), sum(m)),
                   lower_pct = w$lo, upper_pct = w$hi)
  })
})
readr::write_csv(crude_out, aud("crude_outcomes_all14_vs_other.csv")); print(as.data.frame(crude_out), digits = 3)
by_count <- purrr::map_dfr(c("Hospitalisation cohort", "Mortality cohort"), function(nm) {
  x <- d[univ[[nm]]]; x[, y := if (nm == "Hospitalisation cohort") y_hosp else y_death]
  x[, k := data.table::fifelse(all14_recorded, as.character(n_signs_yes), "Not all 14 recorded")]
  r <- x[, .(n = .N, events = sum(y)), by = k]
  w <- wil(r$events, r$n)
  tibble::tibble(cohort = nm, n_signs_yes = r$k, n = r$n, events = r$events, crude_risk_pct = pct(r$events, r$n), lower_pct = w$lo, upper_pct = w$hi)
}) |> dplyr::mutate(order = suppressWarnings(as.integer(n_signs_yes))) |> dplyr::arrange(cohort, is.na(order), order) |> dplyr::select(-order)
readr::write_csv(by_count, aud("crude_outcome_by_positive_sign_count.csv"))

## Plausibility markers.
plaus <- purrr::map_dfr(c("Confirmed chikungunya", "Core-3 eligible cohort"), function(nm) {
  x <- d[univ[[nm]]]; a <- x$all14_yes; o <- !x$all14_yes & x$all14_recorded
  mk <- function(marker, cond, note = "") tibble::tibble(universe = nm, marker = marker, n_all14 = sum(cond & a), denom_all14 = sum(a),
    pct_all14 = pct(sum(cond & a), sum(a)), n_other_all14_recorded = sum(cond & o), denom_other = sum(o),
    pct_other = pct(sum(cond & o), sum(o)), note = note)
  sr <- match(a14_self_report, names(a14_signs))
  six_yes <- rowSums(yes_mat[univ[[nm]], sr, drop = FALSE]) == length(sr)
  dplyr::bind_rows(
    mk("Aged < 1 year", x$age_fine %in% "<1", "Six patient-reported symptoms cannot be self-reported by infants"),
    mk("Aged 1-4 years", x$age_fine %in% "1-4", "Most patient-reported symptoms cannot be reliably self-reported"),
    mk("Aged < 1 year with all six patient-reported symptoms 'yes'", x$age_fine %in% "<1" & six_yes,
       "Myalgia, headache, nausea, back pain, severe arthralgia and retro-orbital pain all recorded 'yes'"),
    mk("Laboratory confirmation (CRITERIO = 1)", x$criterion %in% "laboratory"),
    mk("Hospitalisation field 'yes'", x$hospitalised %in% "yes"),
    mk("All seven underlying conditions 'yes'", x$all7_yes),
    mk("Any alarm sign recorded 'yes'", x$alarm_any_yes),
    mk("From a unit with >= 10% all-14-positive records (units with >= 20 records with all 14 recorded, cleaned file; CHIKBR19 has no unit codes)",
       x$unit %in% high_units),
    mk("Notified by the municipality with most all-14-positive records", x$notif_muni %in% top_muni))
})
readr::write_csv(plaus, aud("plausibility_markers.csv")); print(as.data.frame(plaus[, 1:8]), digits = 3)

## ============================================================
## 8. Overlap with all-seven-positive comorbidity records (section 3D)
## ============================================================
cohorts <- univ[c("Cleaned file (event date 2015-2025)", "Confirmed chikungunya", "Core-3 eligible cohort", "Hospitalisation cohort", "Mortality cohort")]
ycol <- function(nm) if (nm == "Hospitalisation cohort") "y_hosp" else if (nm == "Mortality cohort") "y_death" else NA_character_
ov_grp <- purrr::imap_dfr(cohorts, function(m, nm) {
  x <- d[m]; yc <- ycol(nm)
  r <- x[, .(n = .N, events = if (is.na(yc)) NA_integer_ else sum(get(yc))), by = group][, group := as.character(group)]
  r <- merge(data.table::data.table(group = levels(d$group)), r, by = "group", all.x = TRUE)[match(levels(d$group), group)]
  r[is.na(n), n := 0L]; if (!is.na(yc)) r[is.na(events), events := 0L]
  w <- if (is.na(yc)) list(lo = NA_real_, hi = NA_real_) else wil(r$events, r$n)
  tibble::tibble(cohort = nm, group = r$group, n = r$n, pct_of_cohort = pct(r$n, sum(r$n)), events = r$events,
                 crude_risk_pct = pct(r$events, r$n), lower_pct = w$lo, upper_pct = w$hi)
})
readr::write_csv(ov_grp, aud("overlap_groups_by_cohort.csv")); print(as.data.frame(ov_grp), digits = 3)
ov_by <- function(v, lv = NULL) purrr::imap_dfr(cohorts[3:5], function(m, nm) {
  x <- d[m]; yc <- ycol(nm); x[, key := as.character(get(v))]
  r <- x[, .(n = .N, events = if (is.na(yc)) NA_integer_ else sum(get(yc))), by = .(group, key)][, group := as.character(group)]
  full <- data.table::CJ(group = levels(d$group), key = if (is.null(lv)) sort(unique(x$key)) else lv)
  r <- merge(full, r, by = c("group", "key"), all.x = TRUE); r[is.na(n), n := 0L]
  if (!is.na(yc)) r[is.na(events), events := 0L]
  r[, `:=`(pct_of_group = pct(n, sum(n)), crude_risk_pct = pct(events, n)), by = group]
  r[, pct_of_key_in_cohort := pct(n, sum(n)), by = key]
  tibble::as_tibble(r) |> dplyr::mutate(cohort = nm, variable = v, .before = 1) |>
    dplyr::mutate(group = factor(group, levels = levels(d$group))) |> dplyr::arrange(group) |> dplyr::mutate(group = as.character(group))
})
readr::write_csv(ov_by("core_profile", core_profile_levels) |> dplyr::rename(core_profile = key), aud("overlap_groups_by_profile.csv"))
readr::write_csv(ov_by("age_group", age_levels) |> dplyr::rename(age_group = key), aud("overlap_groups_by_age_group.csv"))
readr::write_csv(ov_by("event_year") |> dplyr::rename(event_year = key), aud("overlap_groups_by_year.csv"))
readr::write_csv(ov_by("state") |> dplyr::rename(state = key), aud("overlap_groups_by_state.csv"))

addl <- purrr::imap_dfr(cohorts, function(m, nm) {
  x <- d[m]; yc <- ycol(nm); e <- if (is.na(yc)) rep(NA_integer_, nrow(x)) else as.integer(x[[yc]])
  tibble::tibble(cohort = nm, n_total = nrow(x), n_all7 = sum(x$all7_yes), n_all14 = sum(x$all14_yes),
                 n_both = sum(x$all7_yes & x$all14_yes), n_all14_only_additional_after_all7 = sum(x$all14_yes & !x$all7_yes),
                 n_union_D = sum(x$all7_yes | x$all14_yes),
                 pct_all14_already_removed_by_all7 = pct(sum(x$all7_yes & x$all14_yes), sum(x$all14_yes)),
                 events_total = sum(e), events_all7 = sum(e[x$all7_yes]), events_all14 = sum(e[x$all14_yes]),
                 events_all14_only_additional_after_all7 = sum(e[x$all14_yes & !x$all7_yes]), events_union_D = sum(e[x$all7_yes | x$all14_yes]))
})
stopifnot(all(addl$n_union_D == addl$n_all7 + addl$n_all14 - addl$n_both))
readr::write_csv(addl, aud("additional_exclusion_after_all7.csv")); print(as.data.frame(addl))

## Reconciliation of script 70's "11.9% vs 0.06%": denominator = cleaned records with all seven
## comorbidity fields recorded (cleaned 'yes'/'no'), regardless of sign recording.
rec7_cl <- Reduce(`&`, lapply(a14_comorb, function(v) cl[[v]] %in% c("yes", "no")))
orig <- readr::read_csv(file.path(nc_dir, "raw_trace", "other_yes_no_blocks_in_pattern_records.csv"), show_col_types = FALSE)
rc_rows <- function(label, m_den, by7 = TRUE) {
  a <- m_den & d$all7_yes; b <- m_den & !d$all7_yes
  tibble::tibble(definition = label,
                 group = c("All seven comorbidities 'yes'", "Other records"), denominator = c(sum(a), sum(b)),
                 n_all14_yes = c(sum(a & d$all14_yes), sum(b & d$all14_yes))) |>
    dplyr::mutate(pct_all14_yes = pct(n_all14_yes, denominator))
}
recon_tab <- dplyr::bind_rows(
  rc_rows("Script 70 definition: cleaned file, all seven comorbidity fields recorded (any sign recording)", rec7_cl),
  rc_rows("Cleaned file, all seven comorbidity AND all 14 sign fields recorded", rec7_cl & d$all14_recorded),
  rc_rows("Core-3 eligible cohort (any recording)", d$eligible),
  rc_rows("Core-3 eligible cohort, all seven comorbidity AND all 14 sign fields recorded", d$eligible & d$all7_recorded & d$all14_recorded))
o70 <- orig |> dplyr::mutate(group = ifelse(grepl("^All seven", group), "All seven comorbidities 'yes'", "Other records"))
r70 <- recon_tab[seq_len(2), ] |> dplyr::left_join(o70 |> dplyr::select(group, n_70 = n, pct_70 = pct_all_14_clinical_signs_1), by = "group")
recon_ok <- all(r70$denominator == r70$n_70) && max(abs(r70$pct_all14_yes - r70$pct_70)) < 1e-9
recon_tab$reproduces_script70 <- c(rep(recon_ok, 2), rep(NA, nrow(recon_tab) - 2))
readr::write_csv(recon_tab, aud("reconciliation_11_9_percent.csv")); print(as.data.frame(recon_tab), digits = 4)
if (!recon_ok) stop("Script 70's 11.9% / 0.06% figures not reproduced")

## Association between the two patterns (both blocks fully recorded).
assoc <- purrr::map_dfr(list(`Cleaned file, both blocks fully recorded` = d$all7_recorded & d$all14_recorded,
                             `Core-3 eligible cohort, both blocks fully recorded` = d$eligible & d$all7_recorded & d$all14_recorded), function(m) {
  a <- sum(m & d$all7_yes & d$all14_yes); b <- sum(m & d$all7_yes & !d$all14_yes); cc <- sum(m & !d$all7_yes & d$all14_yes); dd <- sum(m & !d$all7_yes & !d$all14_yes)
  o <- a14_or(a, b, cc, dd); n <- a + b + cc + dd
  tibble::tibble(n = n, n_both = a, n_all7_only = b, n_all14_only = cc, n_neither = dd,
                 p_all14_given_all7_pct = pct(a, a + b), p_all14_given_not_all7_pct = pct(cc, cc + dd),
                 rr_all14_given_all7 = (a / (a + b)) / (cc / (cc + dd)), p_all7_given_all14_pct = pct(a, a + cc),
                 p_all7_given_not_all14_pct = pct(b, b + dd), odds_ratio = o$or, or_lower = o$lower, or_upper = o$upper,
                 expected_both_under_independence = (a + b) * (a + cc) / n, observed_to_expected_both = a / ((a + b) * (a + cc) / n))
}, .id = "universe")
readr::write_csv(assoc, aud("overlap_association.csv")); print(as.data.frame(assoc), digits = 4)
## Co-location of the two patterns by reporting site. Records with BOTH patterns are counted on both
## sides of the naive statistics, so the 'only' versions (all-7-only vs all-14-only) are the relevant ones.
site_ov <- function(key, label) {
  u2 <- d[all7_recorded & all14_recorded & !is.na(get(key)), .(n = .N, n7 = sum(all7_yes), n14 = sum(all14_yes),
                                                              n7o = sum(all7_yes & !all14_yes), n14o = sum(all14_yes & !all7_yes)), by = c(key)]
  u_big <- u2[n >= 200]
  tibble::tibble(
    site_level = label, n_sites = nrow(u2), n_sites_ge200_both_recorded = nrow(u_big),
    spearman_site_rate_all7_vs_all14_naive = suppressWarnings(stats::cor(u_big$n7 / u_big$n, u_big$n14 / u_big$n, method = "spearman")),
    spearman_site_rate_all7only_vs_all14only = suppressWarnings(stats::cor(u_big$n7o / u_big$n, u_big$n14o / u_big$n, method = "spearman")),
    n_sites_with_all14 = sum(u2$n14 > 0), n_sites_with_all7 = sum(u2$n7 > 0), n_sites_with_both_patterns = sum(u2$n7 > 0 & u2$n14 > 0),
    pct_all14_records_in_sites_reporting_any_all7_naive = pct(sum(u2$n14[u2$n7 > 0]), sum(u2$n14)),
    pct_all14only_records_in_sites_reporting_any_all7only = pct(sum(u2$n14o[u2$n7o > 0]), sum(u2$n14o)),
    pct_all_records_in_sites_reporting_any_all7only = pct(sum(u2$n[u2$n7o > 0]), sum(u2$n)))
}
unit_ov <- dplyr::bind_rows(site_ov("unit", "Notifying health unit (files other than CHIKBR19)"),
                            site_ov("notif_muni", "Notifying municipality (all files)"))
readr::write_csv(unit_ov, aud("overlap_unit_level.csv")); print(as.data.frame(unit_ov), digits = 3)

## ============================================================
## 9. Selection diagnostics (section 7)
## ============================================================
oc_c <- c(hosp = "Hospitalisation cohort", death = "Mortality cohort")
scen_mask <- function(x, s) switch(s, B = x$all7_yes, C = x$all14_yes, D = x$all7_yes | x$all14_yes)
sel_rm <- purrr::map_dfr(names(oc_c), function(o) {
  x <- d[univ[[oc_c[[o]]]]]; y <- if (o == "hosp") x$y_hosp else x$y_death
  purrr::map_dfr(c("B", "C", "D"), function(s) { m <- scen_mask(x, s)
    tibble::tibble(outcome = o, scenario = s, scenario_label = a14_scen[[s]], n_total = nrow(x), events_total = sum(y),
                   n_removed = sum(m), pct_removed = pct(sum(m), nrow(x)), events_removed = sum(y[m]), pct_events_removed = pct(sum(y[m]), sum(y)),
                   n_retained = sum(!m), events_retained = sum(y[!m]), crude_risk_removed_pct = pct(sum(y[m]), sum(m)),
                   crude_risk_retained_pct = pct(sum(y[!m]), sum(!m)), crude_risk_total_pct = pct(sum(y), nrow(x))) })
}) |> dplyr::mutate(crude_risk_ratio_removed_vs_retained = crude_risk_removed_pct / crude_risk_retained_pct)
readr::write_csv(sel_rm, aud("selection_events_removed_by_scenario.csv")); print(as.data.frame(sel_rm), digits = 3)

## Indirectly standardised outcome ratios (observed / expected), reference = records with neither
## pattern, strata = manuscript age group x sex x core profile x event year.
strata_v <- c("age_group", "sex", "core_profile", "event_year")
oe_tab <- purrr::map_dfr(names(oc_c), function(o) {
  x <- d[univ[[oc_c[[o]]]]]; x[, y := if (o == "hosp") y_hosp else y_death]
  ref <- x[group == "Neither pattern", .(n_ref = .N, e_ref = sum(y)), by = strata_v][, rate := e_ref / n_ref]
  grp <- list(`All-fourteen-positive (any)` = x$all14_yes, `All-fourteen-positive only` = x$all14_yes & !x$all7_yes,
              `All-seven-positive only` = x$all7_yes & !x$all14_yes, `Both patterns` = x$all7_yes & x$all14_yes,
              `Removed under C` = x$all14_yes, `Removed under D` = x$all7_yes | x$all14_yes)
  purrr::imap_dfr(grp, function(m, gn) {
    g <- x[m, .(n = .N, o = sum(y)), by = strata_v]
    mm <- merge(g, ref, by = strata_v, all.x = TRUE)
    ok <- !is.na(mm$rate); E <- sum(mm$n[ok] * mm$rate[ok]); O <- sum(mm$o[ok]); ci <- a14_oe_ci(O, E)
    tibble::tibble(outcome = o, group = gn, n = sum(m), observed_events = sum(mm$o), n_in_strata_without_reference = sum(mm$n[!ok]),
                   observed_in_matched_strata = O, expected_in_matched_strata = E, standardised_ratio = O / E,
                   lower = ci$lower, upper = ci$upper, crude_risk_pct = pct(sum(mm$o), sum(m)),
                   crude_risk_reference_pct = pct(sum(ref$e_ref), sum(ref$n_ref)))
  })
})
readr::write_csv(oe_tab, aud("selection_standardised_outcome_ratios.csv")); print(as.data.frame(oe_tab), digits = 3)

## Removal and outcome support by age group x profile (and margins).
sel_cells <- purrr::map_dfr(names(oc_c), function(o) {
  x <- d[univ[[oc_c[[o]]]]]; x[, y := if (o == "hosp") y_hosp else y_death]
  purrr::map_dfr(c("B", "C", "D"), function(s) {
    x[, rmv := scen_mask(x, s)]
    r <- x[, .(n_original = .N, events_original = sum(y), n_removed = sum(rmv), events_removed = sum(y[rmv])), by = .(age_group, core_profile)]
    r <- merge(data.table::CJ(age_group = age_levels, core_profile = core_profile_levels), r, by = c("age_group", "core_profile"), all.x = TRUE)
    for (v in c("n_original", "events_original", "n_removed", "events_removed")) r[is.na(get(v)), (v) := 0L]
    overall_pct <- pct(sum(x$rmv), nrow(x))
    tibble::as_tibble(r) |> dplyr::mutate(
      outcome = o, scenario = s, n_retained = n_original - n_removed, events_retained = events_original - events_removed,
      pct_removed = pct(n_removed, n_original), removal_ratio_vs_cohort = pct_removed / overall_pct,
      support_original = a14_sup_cat(events_original, n_original - events_original),
      support_retained = a14_sup_cat(events_retained, n_retained - events_retained),
      support_changed = support_original != support_retained, .before = 1)
  })
}) |> dplyr::mutate(age_group = factor(age_group, levels = age_levels), core_profile = factor(core_profile, levels = core_profile_levels)) |>
  dplyr::arrange(outcome, scenario, age_group, core_profile) |> dplyr::mutate(dplyr::across(c(age_group, core_profile), as.character))
readr::write_csv(sel_cells, aud("selection_removal_by_age_and_profile.csv"))
marg <- function(v) purrr::map_dfr(names(oc_c), function(o) {
  x <- d[univ[[oc_c[[o]]]]]; x[, y := if (o == "hosp") y_hosp else y_death]
  purrr::map_dfr(c("B", "C", "D"), function(s) {
    x[, rmv := scen_mask(x, s)]
    r <- x[, .(n_original = .N, n_removed = sum(rmv), events_removed = sum(y[rmv])), by = c(v)]
    tibble::as_tibble(r) |> dplyr::rename(level = 1) |>
      dplyr::mutate(outcome = o, scenario = s, variable = v, share_of_removed_pct = pct(n_removed, sum(n_removed)),
                    share_of_cohort_pct = pct(n_original, sum(n_original)), disproportionality_ratio = share_of_removed_pct / share_of_cohort_pct,
                    pct_removed_within_level = pct(n_removed, n_original), .before = 1)
  })
})
sel_marg <- dplyr::bind_rows(marg("core_profile"), marg("age_group"))
readr::write_csv(sel_marg, aud("selection_removal_by_profile_and_age_margins.csv"))
print(as.data.frame(sel_cells |> dplyr::filter(support_changed) |> dplyr::select(outcome, scenario, age_group, core_profile, n_original,
                                                                                 n_removed, events_removed, support_original, support_retained)))

## Data-derived summary.
f <- function(x) format(x, big.mark = ",", trim = TRUE)
pv <- function(u, col) prev[[col]][prev$universe == u]
summ <- c("# All-fourteen-positive clinical-sign records: audit summary (script 84)", "",
  sprintf("- Cleaned file: %s records; %s with all 14 sign fields recorded (1/2); %s all-14-positive (%.3f%% of recorded).",
          f(pv("Cleaned file (event date 2015-2025)", "n_total")), f(pv("Cleaned file (event date 2015-2025)", "n_all14_recorded")),
          f(pv("Cleaned file (event date 2015-2025)", "n_all14_yes")), pv("Cleaned file (event date 2015-2025)", "pct_all14_yes_of_all14_recorded")),
  sprintf("- Core-3 eligible cohort: %s all-14-positive of %s (%.3f%%); hospitalisation cohort %s (%s events); mortality cohort %s (%s deaths).",
          f(pv("Core-3 eligible cohort", "n_all14_yes")), f(pv("Core-3 eligible cohort", "n_total")), pv("Core-3 eligible cohort", "pct_all14_yes_of_total"),
          f(pv("Hospitalisation cohort", "n_all14_yes")), f(pv("Hospitalisation cohort", "events_excluded_C")),
          f(pv("Mortality cohort", "n_all14_yes")), f(pv("Mortality cohort", "events_excluded_C"))),
  sprintf("- Script 70 reconciliation: %d/%d = %.3f%% of all-seven-positive vs %d/%d = %.4f%% of other records (all seven comorbidity fields recorded).",
          recon_tab$n_all14_yes[1], recon_tab$denominator[1], recon_tab$pct_all14_yes[1], recon_tab$n_all14_yes[2], recon_tab$denominator[2],
          recon_tab$pct_all14_yes[2]),
  sprintf("- Runtime %.1f min.", as.numeric(difftime(Sys.time(), t0, units = "mins"))))
writeLines(summ, aud("AUDIT_SUMMARY.md")); cat(summ, sep = "\n")
sink(val("sessionInfo_84.txt")); print(utils::sessionInfo()); sink()
log84("done")
