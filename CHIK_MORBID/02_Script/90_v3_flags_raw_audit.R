# ---------------------------------------------------------------------------
# 90_v3_flags_raw_audit.R
#
# v3 Phase 1.2: recover and validate the all-seven and all-fourteen flags
# from the original SINAN files.
#   1. Raw-file checksums, compared with those recorded by the historical
#      audits (noncore branch scripts 70/84) and by the v2 mortality timing
#      audit (script 66); md5 of the decompressed CSV content.
#   2. The 14 clinical-sign and 7 underlying-condition fields and their codes
#      verified against the SINAN data dictionary.
#   3. Field availability and code distribution by file, compared field by
#      field with the historical readr-based audit (script 84).
#   4. Cleaning filter reproduced and raw rows aligned with the 2,362,820
#      cleaned records, verified row by row (dates incl. death date, decoded
#      age, sex, state, municipalities, 5 sign fields, 7 conditions,
#      hospitalisation, classification, criterion, evolution). Stops on any
#      mismatch.
#   5. Flags from raw codes (only "1" = yes; 9, blank, row-level missing and
#      structurally absent fields are never yes): all7_yes (all seven
#      condition fields = 1), all14_yes (all fourteen sign fields = 1),
#      exact one-day age code (NU_IDADE_N = 2001). Reconciled with the
#      cleaned-value rule and with the historical counts.
#
# Logic adapted from branch noncore-adjustment-sensitivity (scripts 70, 84);
# parser: the exact fread call of 02_clean (independent readr parse of the
# historical audit used for comparison).
# Writes: flags/ (aggregates), record_level/ (git-ignored), validation/.
# ---------------------------------------------------------------------------

suppressPackageStartupMessages({ library(dplyr); library(data.table) })
options(warn = 1)
source("02_Script/v3_functions.R")
fl_dir <- file.path(pm3_dir, "flags")
for (d in c(fl_dir, v3_rec_dir)) dir.create(d, recursive = TRUE, showWarnings = FALSE)
writeLines(c("# Record-level flags derived from SINAN records: never commit.", "*", "!.gitignore"),
           file.path(v3_rec_dir, ".gitignore"))
log90 <- function(...) v3_log("90", ...)
ck <- v3_checker("90")
o <- function(...) file.path(fl_dir, ...)
t0 <- Sys.time()

## ============================================================
## 1. Checksums
## ============================================================
files <- sort(list.files(v3_raw_dir, pattern = "^CHIKBR[0-9]{2}[.]csv[.]zip$", full.names = TRUE))
ck$add("1 checksums", "Eleven annual raw files CHIKBR15-25", paste0("CHIKBR", 15:25, ".csv.zip"), basename(files))
md5_now <- v3_md5(files) |> dplyr::mutate(file = basename(file))
md5_now$inner_csv_md5 <- vapply(files, v3_inner_md5, character(1))
h70 <- readr::read_csv(file.path(hist_dirs[["noncore"]], "raw_trace", "raw_file_checksums.csv"), show_col_types = FALSE)
h84 <- readr::read_csv(file.path(hist_dirs[["all14"]], "validation", "raw_file_checksums.csv"), show_col_types = FALSE)
h66 <- readr::read_csv("03_Output/mortality_timing_audit/tables/06a_data_extraction_snapshot_by_file.csv", show_col_types = FALSE)
cmp_md5 <- md5_now |>
  dplyr::left_join(dplyr::select(h70, file, md5_hist70 = md5, bytes_hist70 = bytes), by = "file") |>
  dplyr::left_join(dplyr::select(h84, file, md5_hist84 = md5), by = "file") |>
  dplyr::left_join(dplyr::select(h66, file = raw_file, md5_v2_audit66 = md5, rows_v2_audit66 = n_raw_rows), by = "file") |>
  dplyr::mutate(same_as_hist70 = md5 == md5_hist70, same_as_hist84 = md5 == md5_hist84, same_as_v2_audit66 = md5 == md5_v2_audit66)
ck$add("1 checksums", "Historical audits 70 and 84 used identical raw files", TRUE, identical(h70$md5, h84$md5))
ck$add("1 checksums", "Raw zips identical to the v2 timing audit (script 66), all 11", 11, sum(cmp_md5$same_as_v2_audit66))
ck$add("1 checksums", "Raw zips identical to the historical noncore-branch audits", 10, sum(cmp_md5$same_as_hist70))
ck$add("1 checksums", "Only zip differing from the historical audits", "CHIKBR25.csv.zip",
       cmp_md5$file[!cmp_md5$same_as_hist70])
log90("checksums: %d / 11 zips identical to the historical audits; differing: %s", sum(cmp_md5$same_as_hist70),
      paste(cmp_md5$file[!cmp_md5$same_as_hist70], collapse = ", "))

## ============================================================
## 2. Data dictionary (procedure of historical script 84)
## ============================================================
dict_lines <- gsub("\\s+", " ", unlist(strsplit(pdftools::pdf_text(v3_dict_path), "\n")))
dict_entry <- function(v) {
  pat <- paste0("^ ?([0-9]+) ", tolower(v), " char\\(([0-9]+)\\) ?(.*)$")
  i <- grep(pat, dict_lines)
  if (length(i) != 1) return(tibble::tibble(raw_field = v, found_in_dictionary = FALSE))
  m <- regmatches(dict_lines[i], regexec(pat, dict_lines[i]))[[1]]
  before <- dict_lines[max(1, i - 1)]
  tibble::tibble(raw_field = v, found_in_dictionary = TRUE, dictionary_item = as.integer(m[2]),
                 dictionary_type = paste0("char(", m[3], ")"), dictionary_categories = trimws(m[4]),
                 dictionary_section = trimws(sub("Sinal cl.*$", "", before)),
                 documented_1_sim = grepl("1 \\S+ Sim", m[4]), documented_2_nao = grepl("2 \\S+ N", m[4]))
}
dict <- purrr::map_dfr(c(names(v3_signs), names(v3_comorb)), dict_entry) |>
  dplyr::mutate(block = ifelse(raw_field %in% names(v3_signs), "Clinical sign (14)", "Underlying condition (7)"))
readr::write_csv(dict, o("90_dictionary_verification.csv"))
sg <- dict[dict$block == "Clinical sign (14)", ]; cm <- dict[dict$block != "Clinical sign (14)", ]
ck$add("2 dictionary", "14 sign fields found, items 24-37, section 'Sinais clinicos', coded 1 = Sim / 2 = Nao", TRUE,
       nrow(sg) == 14 && all(sg$found_in_dictionary) && identical(sg$dictionary_item, unname(v3_sign_dict_item)) &&
         all(sg$documented_1_sim & sg$documented_2_nao) && all(grepl("^Sinais", sg$dictionary_section)))
ck$add("2 dictionary", "7 underlying-condition fields found, items 38-44, coded 1 = Sim / 2 = Nao", TRUE,
       nrow(cm) == 7 && all(cm$found_in_dictionary) && setequal(cm$dictionary_item, 38:44) &&
         all(cm$documented_1_sim & cm$documented_2_nao))
hdict <- readr::read_csv(file.path(hist_dirs[["all14"]], "audit", "dictionary_verification.csv"), show_col_types = FALSE)
ck$add("2 dictionary", "Dictionary items identical to the historical audit (21 fields)",
       paste(hdict$dictionary_item[match(dict$raw_field, hdict$raw_field)], collapse = ";"),
       paste(dict$dictionary_item, collapse = ";"))

## ============================================================
## 3. Raw files: field availability and codes (02_clean fread call)
## ============================================================
id_cols <- c("DT_NOTIFIC", "DT_SIN_PRI", "DT_OBITO", "NU_IDADE_N", "CS_SEXO", "SG_UF", "ID_MN_RESI", "ID_MUNICIP",
             "CLASSI_FIN", "CRITERIO", "HOSPITALIZ", "EVOLUCAO")
code_cols <- c(names(v3_comorb), names(v3_signs))
want <- c(id_cols, code_cols)
avail <- list(); raw_list <- list()
for (f in files) {
  year <- 2000L + as.integer(sub("^CHIKBR([0-9]{2}).*", "\\1", basename(f)))
  inside <- sub("[.]zip$", "", basename(f))
  cmd <- sprintf("unzip -p %s %s", shQuote(f), shQuote(inside))
  header <- names(data.table::fread(cmd = cmd, nrows = 0, sep = ","))
  present <- intersect(want, header)
  r <- suppressWarnings(data.table::fread(cmd = cmd, sep = ",", encoding = "Latin-1", select = present,
                                          colClasses = "character", showProgress = FALSE, fill = TRUE))
  avail[[f]] <- purrr::map_dfr(code_cols, function(v) {
    if (!v %in% header) return(tibble::tibble(file = basename(f), source_year = year, raw_field = v, field_present = FALSE,
                                              n_rows = nrow(r)))
    x <- r[[v]]
    tibble::tibble(file = basename(f), source_year = year, raw_field = v, field_present = TRUE, n_rows = nrow(r),
                   n_code_1 = sum(x %in% "1"), n_code_2 = sum(x %in% "2"), n_code_9 = sum(x %in% "9"),
                   n_blank_or_missing = sum(is.na(x) | x == ""), n_other_code = sum(!(x %in% c("1", "2", "9", "")) & !is.na(x)))
  })
  for (v in setdiff(want, names(r))) r[[v]] <- NA_character_      # structurally absent field -> NA
  r[, source_year := year]
  raw_list[[f]] <- r[, c("source_year", want), with = FALSE]
  log90("%s: %d rows; %d of 14 sign and %d of 7 condition fields", basename(f), nrow(r),
        sum(names(v3_signs) %in% header), sum(names(v3_comorb) %in% header))
}
avail <- dplyr::bind_rows(avail)
havail <- readr::read_csv(file.path(hist_dirs[["all14"]], "audit", "raw_field_availability_and_codes_by_file.csv"),
                          show_col_types = FALSE) |> dplyr::filter(raw_field %in% code_cols)
cav <- avail |>
  dplyr::left_join(dplyr::transmute(havail, file, raw_field, h_present = field_present, h_rows = n_rows, h1 = n_code_1,
                                    h2 = n_code_2, h9 = n_code_9,
                                    h_other = n_blank + n_row_level_missing + n_other_code), by = c("file", "raw_field")) |>
  dplyr::mutate(identical_to_historical = field_present == h_present & n_rows == h_rows &
                  (!field_present | (n_code_1 == h1 & n_code_2 == h2 & n_code_9 == h9 &
                                       n_blank_or_missing + n_other_code == h_other)))
readr::write_csv(cav, o("90_raw_field_availability_and_codes_by_file.csv"))
ck$add("3 raw fields", "Rows per file identical to the historical audit (11 files)", TRUE,
       all(dplyr::distinct(cav, file, n_rows, h_rows) |> with(n_rows == h_rows)))
ck$add("3 raw fields", "Field availability and code counts identical to the historical readr audit (231 file x field cells)",
       nrow(cav), sum(cav$identical_to_historical, na.rm = TRUE))
ck$add("3 raw fields", "Sign and condition fields absent only in CHIKBR15-16", "CHIKBR15.csv.zip;CHIKBR16.csv.zip",
       paste(sort(unique(cav$file[!cav$field_present])), collapse = ";"))
## Out-of-range codes exist only in the few corrupted CHIKBR21 rows already
## documented by the historical raw trace (garbled bytes; never "1").
ck$add("3 raw fields", "Codes outside {1, 2, 9, blank} (21 fields): count identical to historical audit, CHIKBR21 only",
       "82;CHIKBR21.csv.zip", paste0(sum(cav$n_other_code, na.rm = TRUE), ";",
                                     paste(unique(cav$file[cav$n_other_code %in% 1:1e6]), collapse = ";")))
raw <- data.table::rbindlist(raw_list, use.names = TRUE); rm(raw_list); invisible(gc())
ck$add("3 raw fields", "Total raw rows (historical audit: 2,366,688)", 2366688L, nrow(raw))

## ============================================================
## 4. Cleaning filter and record alignment
## ============================================================
pdate <- function(x) as.Date(ifelse(is.na(x) | x == "", NA_character_, x), format = "%Y-%m-%d")
raw[, date_onset := pdate(DT_SIN_PRI)]; raw[, date_notification := pdate(DT_NOTIFIC)]
raw[, event_date := data.table::fifelse(is.na(date_onset), date_notification, date_onset)]
raw[, keep := !is.na(event_date) & as.integer(format(event_date, "%Y")) >= 2015L & as.integer(format(event_date, "%Y")) <= 2025L]
kept <- raw[keep == TRUE]; rm(raw); invisible(gc())
cl <- readRDS(v3_data_path)
if (nrow(kept) != nrow(cl)) stop(sprintf("Reproduced filter gives %d rows; cleaned file has %d", nrow(kept), nrow(cl)))
decode_age <- function(x) {   # 02_clean decode_age_years()
  v <- suppressWarnings(as.integer(x)); u <- v %/% 1000; val <- v %% 1000
  dplyr::case_when(u == 1L ~ val / (24 * 365.25), u == 2L ~ val / 365.25, u == 3L ~ val / 12, u == 4L ~ as.numeric(val), TRUE ~ NA_real_)
}
map_sn <- c(`1` = "yes", `2` = "no", `9` = "unknown")
rec_sn <- function(x) unname(map_sn[as.character(x)])
map_sex <- c(M = "male", F = "female", I = "unknown")
map_criterio <- c(`1` = "laboratory", `2` = "clinical_epi", `3` = "clinical", `9` = "unknown")
map_evolucao <- c(`1` = "cured", `2` = "death_chik", `3` = "death_other", `4` = "death_under_investigation", `9` = "unknown")
blank_na <- function(x) { x <- as.character(x); x[!is.na(x) & x == ""] <- NA_character_; x }
same <- function(a, b) { a <- blank_na(a); b <- blank_na(b); (is.na(a) & is.na(b)) | (!is.na(a) & !is.na(b) & a == b) }
nmis <- function(a, b) sum(!same(a, b))
age_raw <- decode_age(kept$NU_IDADE_N)
muni6 <- function(x) ifelse(nchar(x) == 6, x, NA_character_)
align <- tibble::tibble(
  check = c("Source year", "Notification date", "Onset date", "Death date (DT_OBITO)", "Decoded age (exact)", "Sex",
            "Residence state", "Residence municipality (6-digit)", "Notifying municipality (6-digit)",
            paste0("Sign ", names(v3_cleaned_signs), " -> ", v3_cleaned_signs),
            paste0("Condition ", names(v3_comorb), " -> ", v3_comorb),
            "HOSPITALIZ -> hospitalised", "CLASSI_FIN = 13 <-> is_confirmed_chik", "CRITERIO -> criterion", "EVOLUCAO -> evolution"),
  n_compared = nrow(cl),
  n_mismatch = c(
    sum(kept$source_year != cl$source_year), nmis(kept$date_notification, cl$date_notification),
    nmis(kept$date_onset, cl$date_onset), nmis(pdate(kept$DT_OBITO), cl$date_death),
    sum(!((is.na(age_raw) & is.na(cl$age_years)) | (!is.na(age_raw) & !is.na(cl$age_years) & abs(age_raw - cl$age_years) < 1e-9))),
    nmis(unname(map_sex[kept$CS_SEXO]), cl$sex), nmis(kept$SG_UF, cl$uf_residence),
    nmis(muni6(kept$ID_MN_RESI), cl$muni_residence6), nmis(muni6(kept$ID_MUNICIP), cl$muni_notif6),
    vapply(names(v3_cleaned_signs), function(v) nmis(rec_sn(kept[[v]]), cl[[v3_cleaned_signs[[v]]]]), numeric(1)),
    vapply(names(v3_comorb), function(v) nmis(rec_sn(kept[[v]]), cl[[v3_comorb[[v]]]]), numeric(1)),
    nmis(rec_sn(kept$HOSPITALIZ), cl$hospitalised), sum((kept$CLASSI_FIN %in% "13") != (cl$is_confirmed_chik %in% TRUE)),
    nmis(unname(map_criterio[kept$CRITERIO]), cl$criterion), nmis(unname(map_evolucao[kept$EVOLUCAO]), cl$evolution))) |>
  dplyr::mutate(pass = n_mismatch == 0)
readr::write_csv(align, o("90_alignment_raw_vs_cleaned.csv"))
ck$add("4 alignment", "Rows after reproduced cleaning filter = cleaned rows", v3_expected$cleaned_rows, nrow(kept))
ck$add("4 alignment", "Row-by-row alignment checks passed (of 28)", nrow(align), sum(align$pass))
if (!all(align$pass)) { print(as.data.frame(align)); stop("Raw-to-cleaned alignment failed - flags cannot be attached") }
log90("alignment: %d / %d row-by-row checks passed on %d records", sum(align$pass), nrow(align), nrow(cl))

## ============================================================
## 5. Flags
## ============================================================
cf <- v3_code_flags(as.matrix(kept[, names(v3_comorb), with = FALSE]), "cond")
sf <- v3_code_flags(as.matrix(kept[, names(v3_signs), with = FALSE]), "sign")
code <- suppressWarnings(as.integer(kept$NU_IDADE_N))
unit_lab <- c(`1` = "Hours", `2` = "Days", `3` = "Months", `4` = "Years")
flags <- data.table::data.table(
  cleaned_row = seq_len(nrow(cl)), source_year = cl$source_year, age_decoded = cl$age_years,
  age_code_unit = unname(unit_lab[as.character(code %/% 1000)]), one_day_code = code %in% 2001L,
  cf, sf, all7_yes_cleaned = v3_flag_all7_cleaned(cl))
data.table::setnames(flags, c("cond_all_yes", "sign_all_yes"), c("all7_yes", "all14_yes"))
ck$add("5 flags", "all7_yes from raw codes = cleaned-value rule (all seven exactly 'yes'), every record", TRUE,
       identical(flags$all7_yes, flags$all7_yes_cleaned))
ck$add("5 flags", "all14_yes requires all fourteen fields available and recorded", TRUE,
       all(flags$sign_n_available[flags$all14_yes] == 14L) && all(flags$sign_all_recorded[flags$all14_yes]))
ck$add("5 flags", "No flag in files without the fields (CHIKBR15-16)", 0,
       sum((flags$all7_yes | flags$all14_yes) & flags$source_year < 2017))
emask <- v3_eligible_mask(cl); conf <- cl$is_confirmed_chik %in% TRUE
ck$add("5 flags", "Core-3 eligible records (v2)", v3_expected$eligible, sum(emask))
cm_codes <- as.matrix(kept[, code_cols, with = FALSE])
odd_row <- rowSums(!(cm_codes %in% c("1", "2", "9", "")) & !is.na(cm_codes)) > 0; rm(cm_codes)
ck$add("5 flags", "Records with an out-of-range code: none confirmed, none core-3 eligible, none flagged", "0;0;0",
       paste(sum(odd_row & conf), sum(odd_row & emask), sum(odd_row & (flags$all7_yes | flags$all14_yes)), sep = ";"))
## Historical reconciliation (unrestricted universes; noncore-branch scripts 70, 71, 84).
other7 <- flags$cond_all_recorded & !flags$all7_yes
hist <- tibble::tribble(
  ~quantity, ~historical, ~v3,
  "All-seven-positive, cleaned file", v3_expected$hist_all7_cleaned, sum(flags$all7_yes),
  "All-seven-positive, confirmed cases", v3_expected$hist_all7_confirmed, sum(flags$all7_yes & conf),
  "All-seven-positive, core-3 eligible", v3_expected$hist_all7_eligible, sum(flags$all7_yes & emask),
  "All-fourteen-positive, cleaned file", v3_expected$hist_all14_cleaned, sum(flags$all14_yes),
  "All fourteen sign fields recorded, cleaned file", v3_expected$hist_all14_recorded, sum(flags$sign_all_recorded),
  "All-fourteen-positive, core-3 eligible", v3_expected$hist_all14_eligible, sum(flags$all14_yes & emask),
  "All-fourteen-positive among all-seven-positive, cleaned file", v3_expected$hist_all14_among_all7, sum(flags$all14_yes & flags$all7_yes),
  "Other records with all seven conditions recorded, cleaned file", v3_expected$hist_all7_recorded_other, sum(other7),
  "All-fourteen-positive among those other records", v3_expected$hist_all14_among_other, sum(flags$all14_yes & other7)) |>
  dplyr::mutate(identical = historical == v3)
readr::write_csv(hist, o("90_historical_flag_reconciliation.csv"))
for (i in seq_len(nrow(hist))) ck$add("5 historical", hist$quantity[i], hist$historical[i], hist$v3[i])
## The five symptom variables kept in the cleaned file are not a substitute for the fourteen-field definition.
five_yes <- Reduce(`&`, lapply(unname(v3_cleaned_signs), function(v) cl[[v]] %in% "yes"))
subst <- tibble::tibble(definition = c("All fourteen raw sign fields = 1 (definition used)",
                                       "All five cleaned symptom variables = 'yes' (NOT used)"),
                        n_cleaned_file = c(sum(flags$all14_yes), sum(five_yes)),
                        n_core3_eligible = c(sum(flags$all14_yes & emask), sum(five_yes & emask)),
                        n_agree_with_all14 = c(sum(flags$all14_yes), sum(five_yes & flags$all14_yes)))
readr::write_csv(subst, o("90_all14_vs_five_cleaned_symptoms.csv"))
ck$add("5 flags", "Five-symptom rule differs from the fourteen-field rule (not substituted)", TRUE, sum(five_yes) != sum(flags$all14_yes))
## Flag counts by universe.
uni <- list(`Cleaned file` = rep(TRUE, nrow(cl)), `Confirmed chikungunya` = conf, `Core-3 eligible` = emask,
            `Core-3 eligible, <1 year` = emask & cl$age_years < 1, `Core-3 eligible, >=1 year` = emask & cl$age_years >= 1)
counts <- purrr::imap_dfr(uni, function(m, u) tibble::tibble(
  universe = u, n = sum(m), n_all7_recorded = sum(m & flags$cond_all_recorded), n_all7_yes = sum(m & flags$all7_yes),
  n_all14_recorded = sum(m & flags$sign_all_recorded), n_all14_yes = sum(m & flags$all14_yes),
  n_both = sum(m & flags$all7_yes & flags$all14_yes), n_one_day_code = sum(m & flags$one_day_code))) |>
  dplyr::mutate(pct_all7_of_n = v3_pct(n_all7_yes, n), pct_all7_of_recorded = v3_pct(n_all7_yes, n_all7_recorded),
                pct_all14_of_n = v3_pct(n_all14_yes, n), pct_all14_of_recorded = v3_pct(n_all14_yes, n_all14_recorded))
readr::write_csv(counts, o("90_flag_counts_by_universe.csv"))
ck$add("5 flags", "All-seven-positive eligible: <1 year + >=1 year = total", counts$n_all7_yes[3], sum(counts$n_all7_yes[4:5]))
el_prof <- with(cl[emask, ], diabetes == "yes" & hypertension == "yes" & renal_disease == "yes")
ck$add("5 flags", "Every all-seven-positive eligible record is DM+HTN+CKD", TRUE, all(el_prof[flags$all7_yes[emask]]))

## Record-level flags (git-ignored).
attr(flags, "cleaned_md5") <- unname(tools::md5sum(v3_data_path))
attr(flags, "raw_md5") <- setNames(md5_now$md5, md5_now$file)
attr(flags, "built") <- format(Sys.time(), "%Y-%m-%d %H:%M:%S")
saveRDS(flags, v3_flags_path)
readr::write_csv(cmp_md5, o("90_raw_file_checksums.csv"))
readr::write_csv(tibble::tibble(file = v3_flags_path, md5 = unname(tools::md5sum(v3_flags_path)), rows = nrow(flags),
                                cleaned_md5 = attr(flags, "cleaned_md5")), o("90_record_level_flag_file_md5.csv"))
print(as.data.frame(counts)); print(as.data.frame(hist))
writeLines(utils::capture.output(utils::sessionInfo()), file.path(pm3_dir, "validation", "sessionInfo_90.txt"))
ck$write()
log90("done in %.1f min", as.numeric(difftime(Sys.time(), t0, units = "mins")))
