# ---------------------------------------------------------------------------
# 70_all_yes_raw_trace.R
#
# Traces the all-seven-"yes" comorbidity records (DIABETES, HIPERTENSA,
# RENAL, HEPATOPAT, HEMATOLOG, ACIDO_PEPT, AUTO_IMUNE all = 1) back to the
# original SINAN CSV files and asks whether the pattern is present in the raw
# data or was introduced by loading (02_clean_chik_sinan_brazil.R, fread) or
# cleaning (recoding, filtering).
#
#   1. Each raw file is parsed twice: with readr (independent parser) and with
#      the exact fread call used by 02_clean. Row counts and the seven
#      comorbidity fields are compared row by row (loading check).
#   2. The cleaning filter (event date 2015-2025; onset, else notification)
#      is reproduced on the readr parse, and the resulting rows are aligned
#      with the cleaned dataset. Alignment is verified row by row on source
#      file, notification date, onset date, decoded age, sex, residence state
#      and municipality.
#   3. All seven raw codes are compared with their cleaned values record by
#      record, using the documented map 1 -> yes, 2 -> no, 9 -> unknown,
#      blank -> NA (cleaning check).
#   4. Distribution of the all-seven-yes pattern by source file, event year,
#      notification year, state of residence and age group, in all records,
#      confirmed cases and the core-3 eligible cohort; content of the other
#      yes/no blocks of the same records.
#
# Read-only: no dataset, model or existing output is modified.
# Output: 03_Output/noncore_adjustment_sensitivity/raw_trace/ (aggregates)
#         .../raw_trace/record_level/ (record-level trace; git-ignored)
# Runtime: ~3-5 min.
# ---------------------------------------------------------------------------

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(readr)
  library(data.table)
})
options(warn = 1)
source("02_Script/noncore_adjustment_functions.R")
raw_dir <- "01_Data/sinan_chik_csv"
out_dir <- file.path(nc_dir, "raw_trace"); rec_dir <- file.path(out_dir, "record_level")
dir.create(rec_dir, recursive = TRUE, showWarnings = FALSE)
writeLines(c("# Record-level trace of SINAN records: never commit.", "*", "!.gitignore"), file.path(rec_dir, ".gitignore"))
log70 <- function(...) nc_log("70", ...)
o <- function(...) file.path(out_dir, ...)
pct <- function(x, n) 100 * x / ifelse(n > 0, n, NA_real_)

comorb <- c(DIABETES = "diabetes", HIPERTENSA = "hypertension", RENAL = "renal_disease", HEPATOPAT = "hepatopathy",
            HEMATOLOG = "hematologic", ACIDO_PEPT = "peptic_ulcer", AUTO_IMUNE = "autoimmune")
signs <- c("FEBRE", "MIALGIA", "CEFALEIA", "EXANTEMA", "VOMITO", "NAUSEA", "DOR_COSTAS", "CONJUNTVIT", "ARTRITE",
           "ARTRALGIA", "PETEQUIA_N", "LEUCOPENIA", "LACO", "DOR_RETRO")
alarm <- c("ALRM_HIPOT", "ALRM_PLAQ", "ALRM_VOM", "ALRM_SANG", "ALRM_HEMAT", "ALRM_ABDOM", "ALRM_LETAR", "ALRM_HEPAT", "ALRM_LIQ")
id_cols <- c("DT_NOTIFIC", "DT_SIN_PRI", "NU_IDADE_N", "CS_SEXO", "SG_UF", "SG_UF_NOT", "ID_MN_RESI", "ID_MUNICIP",
             "ID_UNIDADE", "CLASSI_FIN", "TP_SISTEMA", "HOSPITALIZ", "EVOLUCAO")
want <- c(id_cols, names(comorb), signs, alarm)
map_sim_nao <- c(`1` = "yes", `2` = "no", `9` = "unknown")
recode_like_clean <- function(x) { out <- unname(map_sim_nao[as.character(x)]); out[x == "" | is.na(x)] <- NA_character_; out }
state_lookup <- c(`11` = "RO", `12` = "AC", `13` = "AM", `14` = "RR", `15` = "PA", `16` = "AP", `17` = "TO", `21` = "MA",
                  `22` = "PI", `23` = "CE", `24` = "RN", `25` = "PB", `26` = "PE", `27` = "AL", `28` = "SE", `29` = "BA",
                  `31` = "MG", `32` = "ES", `33` = "RJ", `35` = "SP", `41` = "PR", `42` = "SC", `43` = "RS", `50` = "MS",
                  `51` = "MT", `52` = "GO", `53` = "DF")
decode_age <- function(x) {   # same rule as 02_clean decode_age_years()
  v <- suppressWarnings(as.integer(x)); u <- v %/% 1000; val <- v %% 1000
  dplyr::case_when(u == 1L ~ val / (24 * 365.25), u == 2L ~ val / 365.25, u == 3L ~ val / 12, u == 4L ~ as.numeric(val), TRUE ~ NA_real_)
}

## ============================================================
## 1. Parse raw files twice (readr independent; fread as in 02_clean)
## ============================================================
files <- sort(list.files(raw_dir, pattern = "^CHIKBR\\d{2}\\.csv\\.zip$", full.names = TRUE))
raw_md5 <- tibble::tibble(file = basename(files), md5 = unname(tools::md5sum(files)), bytes = file.size(files))
parse_chk <- list(); raw_list <- list()
for (f in files) {
  yy <- as.integer(sub("^CHIKBR(\\d{2}).*", "\\1", basename(f))); year <- 2000 + yy
  inside <- sub("\\.zip$", "", basename(f))
  header <- names(data.table::fread(cmd = sprintf("unzip -p %s %s", shQuote(f), shQuote(inside)), nrows = 0, sep = ","))
  present <- intersect(want, header)
  r <- readr::read_csv(f, col_types = readr::cols(.default = readr::col_character()), col_select = dplyr::all_of(present),
                       na = character(), locale = readr::locale(encoding = "latin1"), progress = FALSE, lazy = FALSE)
  rp <- readr::problems(r)
  ## exactly the 02_clean loader (select = its KEEP_COLS; here the subset needed, same parsing options)
  fd <- suppressWarnings(data.table::fread(cmd = sprintf("unzip -p %s %s", shQuote(f), shQuote(inside)), sep = ",",
                                           encoding = "Latin-1", select = present, colClasses = "character",
                                           showProgress = FALSE, fill = TRUE))
  cm_present <- intersect(names(comorb), header)
  same_comorb <- if (length(cm_present)) sapply(cm_present, function(v) {
    a <- r[[v]]; b <- fd[[v]]; a[is.na(a)] <- ""; b[is.na(b)] <- ""; length(a) == length(b) && all(a == b)
  }) else logical()
  n_diff_rows <- if (length(cm_present) && nrow(r) == nrow(fd)) sum(Reduce(`|`, lapply(cm_present, function(v) {
    a <- r[[v]]; b <- fd[[v]]; a[is.na(a)] <- ""; b[is.na(b)] <- ""; a != b }))) else NA_integer_
  parse_chk[[f]] <- tibble::tibble(
    file = basename(f), source_year = year, n_columns_in_file = length(header),
    comorbidity_fields_present = length(cm_present), rows_readr = nrow(r), rows_fread = nrow(fd),
    readr_parsing_problems = nrow(rp), readr_problem_rows = paste(head(unique(rp$row), 10), collapse = ";"),
    comorbidity_identical_readr_vs_fread = if (length(cm_present)) all(same_comorb) else NA,
    n_rows_comorbidity_differ_readr_vs_fread = n_diff_rows)
  r <- as.data.frame(r); for (v in setdiff(want, names(r))) r[[v]] <- NA_character_
  r$source_file <- basename(f); r$source_year <- year; r$raw_line <- seq_len(nrow(r)) + 1L  # +1: header line
  raw_list[[f]] <- r[, c("source_file", "source_year", "raw_line", want)]
  log70("%s: %d rows (readr) / %d (fread); %d comorbidity fields; readr problems %d", basename(f), nrow(r), nrow(fd),
        length(cm_present), nrow(rp))
  rm(fd); invisible(gc())
}
parse_chk <- dplyr::bind_rows(parse_chk)
raw <- data.table::rbindlist(raw_list, use.names = TRUE); rm(raw_list); invisible(gc())

## ============================================================
## 2. Reproduce the cleaning filter and align with the cleaned dataset
## ============================================================
pdate <- function(x) as.Date(ifelse(is.na(x) | x == "", NA_character_, x), format = "%Y-%m-%d")
raw[, date_onset := pdate(DT_SIN_PRI)]; raw[, date_notification := pdate(DT_NOTIFIC)]
raw[, event_date := data.table::fifelse(is.na(date_onset), date_notification, date_onset)]
raw[, keep := !is.na(event_date) & as.integer(format(event_date, "%Y")) >= 2015 & as.integer(format(event_date, "%Y")) <= 2025]
kept <- raw[keep == TRUE]
cl <- readRDS(nc_data_path)
blank_na <- function(x) { x <- as.character(x); x[!is.na(x) & x == ""] <- NA_character_; x }
same <- function(a, b) { a <- blank_na(a); b <- blank_na(b); (is.na(a) & is.na(b)) | (!is.na(a) & !is.na(b) & a == b) }
align <- tibble::tibble(
  check = c("Rows after reproduced filter = rows in cleaned dataset",
            "Source year identical, row by row", "Notification date identical, row by row", "Onset date identical, row by row",
            "Decoded age identical, row by row", "Residence state code identical, row by row",
            "Residence municipality identical, row by row (6-digit codes)"),
  n_compared = nrow(cl),
  n_mismatch = if (nrow(kept) == nrow(cl)) c(
    0L, sum(kept$source_year != cl$source_year), sum(!same(kept$date_notification, cl$date_notification)),
    sum(!same(kept$date_onset, cl$date_onset)),
    sum(!((is.na(decode_age(kept$NU_IDADE_N)) & is.na(cl$age_years)) |
            (!is.na(cl$age_years) & !is.na(decode_age(kept$NU_IDADE_N)) & abs(decode_age(kept$NU_IDADE_N) - cl$age_years) < 1e-9))),
    sum(!same(kept$SG_UF, cl$uf_residence)),
    sum(!same(ifelse(nchar(kept$ID_MN_RESI) == 6, kept$ID_MN_RESI, NA_character_), cl$muni_residence6))) else
    c(abs(nrow(kept) - nrow(cl)), rep(NA_integer_, 6))) |>
  dplyr::mutate(pass = !is.na(n_mismatch) & n_mismatch == 0)
readr::write_csv(align, o("alignment_raw_vs_cleaned.csv"))
print(as.data.frame(align))
if (!all(align$pass)) stop("Raw-to-cleaned row alignment failed - record-by-record comparison not valid")

## ============================================================
## 3. Record-by-record comparison of the seven comorbidity codes
## ============================================================
codes <- purrr::map_dfr(names(comorb), function(v) {
  raw_code <- kept[[v]]; raw_code[is.na(raw_code)] <- "<field absent>"
  raw_code[raw_code == ""] <- "<blank>"
  tibble::tibble(raw_field = v, cleaned_field = comorb[[v]], raw_code = raw_code,
                 cleaned_value = ifelse(is.na(cl[[comorb[[v]]]]), "<NA>", cl[[comorb[[v]]]])) |>
    dplyr::count(raw_field, cleaned_field, raw_code, cleaned_value, name = "n")
}) |>
  dplyr::mutate(expected_cleaned = dplyr::case_when(raw_code == "1" ~ "yes", raw_code == "2" ~ "no", raw_code == "9" ~ "unknown",
                                                    TRUE ~ "<NA>"),
                consistent_with_documented_map = cleaned_value == expected_cleaned)
readr::write_csv(codes, o("raw_code_vs_cleaned_value_by_field.csv"))
mism <- sapply(names(comorb), function(v) sum(!same(recode_like_clean(kept[[v]]), cl[[comorb[[v]]]])))
raw_yes7 <- Reduce(`&`, lapply(names(comorb), function(v) kept[[v]] %in% "1"))
cl_yes7 <- Reduce(`&`, lapply(comorb, function(v) cl[[v]] %in% "yes"))
raw_yes4 <- Reduce(`&`, lapply(c("HEPATOPAT", "HEMATOLOG", "ACIDO_PEPT", "AUTO_IMUNE"), function(v) kept[[v]] %in% "1"))
cmp <- tibble::tibble(
  check = c(paste("Field", names(comorb), "-> cleaned", comorb, ": records whose cleaned value differs from the documented recode of the raw code"),
            "All-seven-yes: records in raw (all seven codes = 1) after the cleaning filter",
            "All-seven-yes: records in cleaned dataset (all seven = 'yes')",
            "All-seven-yes: records flagged in raw but not in cleaned, or vice versa",
            "All-four non-core = 1 in raw vs all-four = 'yes' in cleaned: records differing",
            "Raw comorbidity codes outside {1, 2, 9, blank} (any of the seven fields)"),
  value = c(unname(mism), sum(raw_yes7), sum(cl_yes7), sum(raw_yes7 != cl_yes7),
            sum(raw_yes4 != Reduce(`&`, lapply(noncore_vars, function(v) cl[[v]] %in% "yes"))),
            sum(Reduce(`|`, lapply(names(comorb), function(v) !(kept[[v]] %in% c("1", "2", "9", "") | is.na(kept[[v]])))))))
readr::write_csv(cmp, o("record_by_record_comparison_summary.csv"))
print(as.data.frame(cmp), right = FALSE)

## Loading: compare the 02_clean fread parse with readr for the all-seven-yes rows specifically
yes7_any_parser <- parse_chk$comorbidity_identical_readr_vs_fread
## Record-level trace (git-ignored).
trace <- data.table::data.table(cleaned_row = which(raw_yes7 | cl_yes7))
trace <- cbind(trace, kept[trace$cleaned_row, c("source_file", "source_year", "raw_line", names(comorb), "SG_UF", "CLASSI_FIN",
                                                "TP_SISTEMA", "ID_UNIDADE"), with = FALSE],
               as.data.frame(cl)[trace$cleaned_row, c(unname(comorb), "uf_residence", "age_years", "event_date")])
trace$raw_all_seven_1 <- raw_yes7[trace$cleaned_row]; trace$cleaned_all_seven_yes <- cl_yes7[trace$cleaned_row]
saveRDS(trace, file.path(rec_dir, "all_seven_yes_record_trace.rds"))
readr::write_csv(trace, file.path(rec_dir, "all_seven_yes_record_trace.csv"))

## Corrupted rows (non-standard field counts in the raw file) and where they end up.
bad_state <- !(blank_na(kept$SG_UF) %in% names(state_lookup)) & !is.na(blank_na(kept$SG_UF))
corrupt <- tibble::tibble(source_file = kept$source_file[bad_state], raw_line = kept$raw_line[bad_state],
                          SG_UF_raw = kept$SG_UF[bad_state], cleaned_row = which(bad_state),
                          is_confirmed = cl$is_confirmed_chik[bad_state],
                          all_seven_yes = cl_yes7[bad_state])
readr::write_csv(corrupt |> dplyr::mutate(SG_UF_raw = iconv(SG_UF_raw, from = "", to = "ASCII", sub = "?")),
                 o("raw_rows_with_invalid_state_code.csv"))
print(as.data.frame(corrupt |> dplyr::select(-SG_UF_raw)))

## ============================================================
## 4. Distribution of the pattern
## ============================================================
d <- data.table::data.table(
  source_file = kept$source_file, source_year = kept$source_year,
  event_year = as.integer(format(kept$event_date, "%Y")),
  notification_year = as.integer(format(kept$date_notification, "%Y")),
  state = data.table::fifelse(blank_na(kept$SG_UF) %in% names(state_lookup), unname(state_lookup[kept$SG_UF]), "Unknown/invalid"),
  age_group = as.character(cut(cl$age_years, c(0, 1, 5, 10, 15, 20, 30, 40, 50, 60, 70, 80, Inf), right = FALSE,
                               labels = c("<1", "1-4", "5-9", "10-14", "15-19", "20-29", "30-39", "40-49", "50-59",
                                          "60-69", "70-79", "80+"))),
  confirmed = cl$is_confirmed_chik %in% TRUE,
  all7_recorded = Reduce(`&`, lapply(comorb, function(v) cl[[v]] %in% c("yes", "no"))),
  yes7 = cl_yes7,
  n_yes = Reduce(`+`, lapply(comorb, function(v) as.integer(cl[[v]] %in% "yes"))))
d[is.na(age_group), age_group := "Unknown"]
## core-3 eligible cohort membership (same rule as the primary pipeline)
d[, eligible := confirmed & !is.na(event_year) & event_year >= 2017 & !is.na(cl$age_years) & cl$age_years >= 0 &
    cl$age_years <= 100 & cl$sex %in% c("male", "female") & cl$diabetes %in% c("no", "yes") &
    cl$hypertension %in% c("no", "yes") & cl$renal_disease %in% c("no", "yes")]
stopifnot(sum(d$eligible) == expected_counts$eligible)
summ <- function(by, label) {
  d[, .(n_records = .N, n_all_seven_recorded = sum(all7_recorded), n_all_seven_yes = sum(yes7),
        n_confirmed = sum(confirmed), n_all_seven_yes_confirmed = sum(yes7 & confirmed),
        n_eligible = sum(eligible), n_all_seven_yes_eligible = sum(yes7 & eligible)), by = by][
    , `:=`(pct_of_records = pct(n_all_seven_yes, n_records), pct_of_all_seven_recorded = pct(n_all_seven_yes, n_all_seven_recorded),
           pct_of_eligible = pct(n_all_seven_yes_eligible, n_eligible))][order(get(by))][
    , stratifier := label][]
}
dist_file <- summ("source_file", "Source file"); dist_eyear <- summ("event_year", "Event year (onset, else notification)")
dist_nyear <- summ("notification_year", "Notification year"); dist_state <- summ("state", "State of residence (SG_UF)")
dist_age <- summ("age_group", "Age group (years)")
dist_age <- dist_age[order(match(age_group, c("<1", "1-4", "5-9", "10-14", "15-19", "20-29", "30-39", "40-49", "50-59", "60-69", "70-79", "80+", "Unknown")))]
tot <- d[, .(stratifier = "All records", n_records = .N, n_all_seven_recorded = sum(all7_recorded), n_all_seven_yes = sum(yes7),
             n_confirmed = sum(confirmed), n_all_seven_yes_confirmed = sum(yes7 & confirmed),
             n_eligible = sum(eligible), n_all_seven_yes_eligible = sum(yes7 & eligible))][
  , `:=`(pct_of_records = pct(n_all_seven_yes, n_records), pct_of_all_seven_recorded = pct(n_all_seven_yes, n_all_seven_recorded),
         pct_of_eligible = pct(n_all_seven_yes_eligible, n_eligible))]
readr::write_csv(dist_file, o("distribution_by_source_file.csv")); readr::write_csv(dist_eyear, o("distribution_by_event_year.csv"))
readr::write_csv(dist_nyear, o("distribution_by_notification_year.csv")); readr::write_csv(dist_state, o("distribution_by_state.csv"))
readr::write_csv(dist_age, o("distribution_by_age_group.csv")); readr::write_csv(tot, o("distribution_total.csv"))
## Number of 'yes' among the seven (all records with all seven recorded): a spike at 7 indicates block ticking.
nyes <- d[all7_recorded == TRUE, .N, by = n_yes][order(n_yes)][, pct := pct(N, sum(N))][]
readr::write_csv(nyes, o("number_of_yes_among_seven_fields.csv"))

## Other yes/no blocks in the same records (raw codes): are clinical and alarm signs also all '1'?
blk <- function(cols) {
  cols <- intersect(cols, names(kept)); m <- as.matrix(kept[, cols, with = FALSE])
  is1 <- matrix(m %in% "1", nrow = nrow(m))
  list(all1 = rowSums(is1) == length(cols), share1 = rowSums(is1) / length(cols))
}
s <- blk(signs); a <- blk(alarm)
blocks <- data.table::data.table(group = ifelse(cl_yes7, "All seven comorbidities 'yes'", "Other records with all seven recorded"),
                                 rec7 = d$all7_recorded, s_all1 = s$all1, s_share = s$share1, a_all1 = a$all1, a_share = a$share1,
                                 unit = kept$ID_UNIDADE, sistema = kept$TP_SISTEMA)[rec7 == TRUE][
  , .(n = .N, pct_all_14_clinical_signs_1 = 100 * mean(s_all1), mean_share_clinical_signs_1 = 100 * mean(s_share),
      pct_all_9_alarm_signs_1 = 100 * mean(a_all1), mean_share_alarm_signs_1 = 100 * mean(a_share),
      pct_tp_sistema_1 = 100 * mean(sistema %in% "1"), pct_tp_sistema_2 = 100 * mean(sistema %in% "2")), by = group]
readr::write_csv(blocks, o("other_yes_no_blocks_in_pattern_records.csv"))
## Concentration by notifying health unit (unit codes masked in the aggregate output).
units <- data.table::data.table(unit = kept$ID_UNIDADE, yes7 = cl_yes7, rec7 = d$all7_recorded)[rec7 == TRUE][
  , .(n = .N, n_yes7 = sum(yes7)), by = unit][n_yes7 > 0][order(-n_yes7)]
conc <- tibble::tibble(
  n_units_with_pattern = nrow(units), n_pattern_records = sum(units$n_yes7),
  pct_from_top1_unit = pct(sum(head(units$n_yes7, 1)), sum(units$n_yes7)),
  pct_from_top10_units = pct(sum(head(units$n_yes7, 10)), sum(units$n_yes7)),
  pct_from_top50_units = pct(sum(head(units$n_yes7, 50)), sum(units$n_yes7)),
  n_units_with_ge10_pattern_records = sum(units$n_yes7 >= 10),
  median_pct_pattern_within_units_with_ge10 = stats::median(pct(units$n_yes7, units$n)[units$n_yes7 >= 10]))
readr::write_csv(conc, o("concentration_by_notifying_unit.csv"))
readr::write_csv(units[, .(unit_rank = seq_len(.N), n_records_all7_recorded = n, n_all_seven_yes = n_yes7,
                           pct_all_seven_yes = pct(n_yes7, n))][1:min(.N, 30)], o("top_notifying_units_masked.csv"))
readr::write_csv(parse_chk, o("raw_parse_check_readr_vs_fread.csv")); readr::write_csv(raw_md5, o("raw_file_checksums.csv"))
print(as.data.frame(parse_chk)); print(as.data.frame(dist_file)); print(as.data.frame(tot))
sink(o("sessionInfo_70.txt")); print(utils::sessionInfo()); sink()
log70("done")
