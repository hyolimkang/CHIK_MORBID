# ---------------------------------------------------------------------------
# all14_clinical_signs_functions.R
#
# Helpers for the all-fourteen-positive clinical-sign audit and data-quality
# sensitivity analysis (scripts 84-87). Sourced, not run on its own.
#
# Re-uses, read-only:
#   all_seven_yes_functions.R       dq_build() (primary cohorts + all-seven flag
#                                   + reconciliation), dq_eligible_mask(),
#                                   dq_fit_diag(), dq_find_metrics(), dq_md5(),
#                                   dq_protected_files(), table formatting and
#                                   dq_write_tables()
#   noncore_adjustment_functions.R  nc_contrasts(), nc_wilson(), nc_chk()
#   primary_models_functions.R      primary_models (H2/H0 formulas), pm_fit(),
#                                   pm_draw_coefs(), pm_standardise(),
#                                   pm_overall_table(), pm_age_table(),
#                                   pm_support(), pm_age_support(), cut_age()
# Nothing in those files is modified.
# ---------------------------------------------------------------------------

source("02_Script/all_seven_yes_functions.R")

## A14_OUT_DIR redirects outputs (used only for smoke tests outside the repository);
## the record-level flags are always read from the canonical location.
a14_dir <- Sys.getenv("A14_OUT_DIR", "03_Output/all14_clinical_signs_sensitivity")
a14_raw_dir <- "01_Data/sinan_chik_csv"
a14_dict_path <- "01_Data/sinan_chik_docs/dic_dados_chikungunya.pdf"
a14_flags_path <- file.path("03_Output/all14_clinical_signs_sensitivity", "record_level", "all14_flags_by_cleaned_row.rds")

## The 14 SINAN clinical-sign fields (data dictionary items 24-37, section
## "Sinais clinicos"; char(1), 1 = Sim, 2 = Nao). English label and nature of
## the finding: these are not all subjective symptoms.
a14_signs <- c(FEBRE = "Fever", MIALGIA = "Myalgia", CEFALEIA = "Headache", EXANTEMA = "Rash (exanthema)",
               VOMITO = "Vomiting", NAUSEA = "Nausea", DOR_COSTAS = "Back pain", CONJUNTVIT = "Conjunctivitis",
               ARTRITE = "Arthritis", ARTRALGIA = "Severe arthralgia", PETEQUIA_N = "Petechiae",
               LEUCOPENIA = "Leukopenia", LACO = "Positive tourniquet test", DOR_RETRO = "Retro-orbital pain")
a14_sign_type <- c(FEBRE = "Symptom or sign (reported or measured)", MIALGIA = "Symptom (patient-reported)",
                   CEFALEIA = "Symptom (patient-reported)", EXANTEMA = "Sign (observed on examination)",
                   VOMITO = "Symptom or sign (reported or observed)", NAUSEA = "Symptom (patient-reported)",
                   DOR_COSTAS = "Symptom (patient-reported)", CONJUNTVIT = "Sign (observed on examination)",
                   ARTRITE = "Sign (observed on examination)", ARTRALGIA = "Symptom (patient-reported)",
                   PETEQUIA_N = "Sign (observed on examination)", LEUCOPENIA = "Laboratory finding (blood count)",
                   LACO = "Bedside test (tourniquet test)", DOR_RETRO = "Symptom (patient-reported)")
## Patient-reported symptoms that a pre-verbal child cannot report.
a14_self_report <- c("MIALGIA", "CEFALEIA", "NAUSEA", "DOR_COSTAS", "ARTRALGIA", "DOR_RETRO")
a14_dict_item <- setNames(24:37, names(a14_signs))

a14_comorb <- c(DIABETES = "diabetes", HIPERTENSA = "hypertension", RENAL = "renal_disease", HEPATOPAT = "hepatopathy",
                HEMATOLOG = "hematologic", ACIDO_PEPT = "peptic_ulcer", AUTO_IMUNE = "autoimmune")
a14_alarm <- c("ALRM_HIPOT", "ALRM_PLAQ", "ALRM_VOM", "ALRM_SANG", "ALRM_HEMAT", "ALRM_ABDOM", "ALRM_LETAR",
               "ALRM_HEPAT", "ALRM_LIQ")
## Cleaned-file columns that keep 5 of the 14 sign fields (02_clean).
a14_cleaned_signs <- c(FEBRE = "fever", ARTRALGIA = "arthralgia", EXANTEMA = "rash", MIALGIA = "myalgia", CEFALEIA = "headache")

a14_state_lookup <- c(`11` = "RO", `12` = "AC", `13` = "AM", `14` = "RR", `15` = "PA", `16` = "AP", `17` = "TO",
                      `21` = "MA", `22` = "PI", `23` = "CE", `24` = "RN", `25` = "PB", `26` = "PE", `27` = "AL",
                      `28` = "SE", `29` = "BA", `31` = "MG", `32` = "ES", `33` = "RJ", `35` = "SP", `41` = "PR",
                      `42` = "SC", `43` = "RS", `50` = "MS", `51` = "MT", `52` = "GO", `53` = "DF")

## ---- Scenarios -------------------------------------------------------------------------
a14_scen <- c(A = "A: primary analysis (no additional exclusion)",
              B = "B: all-seven-positive comorbidity records excluded",
              C = "C: all-fourteen-positive clinical-sign records excluded",
              D = "D: all-seven-positive OR all-fourteen-positive records excluded")
a14_scen_short <- c(A = "A Primary", B = "B All-7 excluded", C = "C All-14 excluded", D = "D Combined (7 or 14)")
a14_target_label <- c(TA = "Primary outcome cohort (A)", TB = "All-seven-excluded cohort (B)",
                      TC = "All-fourteen-excluded cohort (C)", TD = "Combined-exclusion cohort (D)")
## Estimate sets: model fitted under scenario M, standardised over the cohort of
## scenario T. Own-target sets (A_TA, B_TB, C_TC, D_TD) are the scenario
## estimates; A_TB/A_TC/A_TD isolate the change of target; B_TA/C_TA/D_TA put
## every model on the common primary target.
a14_sets <- tibble::tribble(
  ~set_id, ~model, ~target, ~role,
  "A_TA", "A", "TA", "Scenario estimate (own target); canonical primary",
  "B_TB", "B", "TB", "Scenario estimate (own target)",
  "C_TC", "C", "TC", "Scenario estimate (own target)",
  "D_TD", "D", "TD", "Scenario estimate (own target)",
  "A_TB", "A", "TB", "Target change only (primary model)",
  "A_TC", "A", "TC", "Target change only (primary model)",
  "A_TD", "A", "TD", "Target change only (primary model)",
  "B_TA", "B", "TA", "Common primary target",
  "C_TA", "C", "TA", "Common primary target",
  "D_TA", "D", "TA", "Common primary target")

## Exclusion indicator for a cohort carrying all7_yes and all14_yes. Each
## scenario is built directly from the original cohort (never from another
## scenario); an overlapping record is a single row and is removed once.
a14_excl <- function(d, s) switch(s, A = rep(FALSE, nrow(d)), B = d$all7_yes, C = d$all14_yes,
                                  D = d$all7_yes | d$all14_yes, stop("unknown scenario ", s))

a14_overlap_group <- function(all7, all14)
  factor(dplyr::case_when(all7 & all14 ~ "Both patterns", all7 ~ "All-seven-positive only",
                          all14 ~ "All-fourteen-positive only", TRUE ~ "Neither pattern"),
         levels = c("Neither pattern", "All-seven-positive only", "All-fourteen-positive only", "Both patterns"))

a14_sup_cat <- function(e, ne) dplyr::case_when(e >= 10 & ne >= 10 ~ "Adequate (>=10 events and >=10 non-events)",
                                                e >= 1 ~ "Sparse (1-9 events)", TRUE ~ "No observed events")

## ---- Flags from raw codes ----------------------------------------------------------------
## `codes`: character matrix (records x 14 sign fields, in a14_signs order);
## NA = field structurally absent from the source file, "" = blank.
## Only raw code "1" counts as yes and only "1"/"2" as recorded; 9, blank and
## absent fields are unknown/missing and never yes.
a14_sign_flags <- function(codes) {
  stopifnot(ncol(codes) == 14, identical(colnames(codes), names(a14_signs)))
  yes <- codes == "1"; yes[is.na(yes)] <- FALSE
  no <- codes == "2"; no[is.na(no)] <- FALSE
  unk <- codes == "9"; unk[is.na(unk)] <- FALSE
  blank <- codes == ""; blank[is.na(blank)] <- FALSE
  absent <- is.na(codes)
  data.table::data.table(
    n_signs_available = 14L - as.integer(rowSums(absent)),
    n_signs_yes = as.integer(rowSums(yes)), n_signs_no = as.integer(rowSums(no)),
    n_signs_unknown9 = as.integer(rowSums(unk)), n_signs_blank = as.integer(rowSums(blank)),
    n_signs_other_code = as.integer(rowSums(!absent & !yes & !no & !unk & !blank)),
    n_signs_recorded = as.integer(rowSums(yes | no)))[
    , `:=`(all14_recorded = n_signs_recorded == 14L, all14_yes = n_signs_yes == 14L, all14_no = n_signs_no == 14L,
           signs_structurally_unavailable = n_signs_available < 14L)][]
}
a14_comorb_flags <- function(codes) {
  stopifnot(ncol(codes) == 7, identical(colnames(codes), names(a14_comorb)))
  yes <- codes == "1"; yes[is.na(yes)] <- FALSE
  rec <- codes %in% c("1", "2"); dim(rec) <- dim(codes)
  data.table::data.table(n_cond_yes = as.integer(rowSums(yes)), all7_recorded = rowSums(rec) == 7L,
                         all7_yes = rowSums(yes) == 7L)
}

## ---- Cohorts with both flags -------------------------------------------------------------
## dq_build() reconstructs the primary cohorts, checks row-by-row identity with
## the primary model frames and attaches all_seven_yes. The record-level flags of
## script 84 (one row per cleaned record, in cleaned-file order) are attached by
## the same eligible-row mask, after checking that the flag file belongs to this
## cleaned file and is aligned on exact age, sex and source year.
a14_build <- function(primary_fits, flags_path = a14_flags_path) {
  co <- dq_build(primary_fits)
  ind <- readRDS(nc_data_path)
  fl <- readRDS(flags_path)
  emask <- dq_eligible_mask(ind)
  fl_ok <- nrow(fl) == nrow(ind) && identical(fl$cleaned_row, seq_len(nrow(ind))) &&
    identical(attr(fl, "cleaned_md5"), unname(tools::md5sum(nc_data_path)))
  age_ok <- identical(is.na(fl$age_decoded), is.na(ind$age_years)) &&
    isTRUE(all(abs(fl$age_decoded - ind$age_years) < 1e-9, na.rm = TRUE))
  yr_ok <- identical(as.integer(fl$source_year), as.integer(ind$source_year))
  el <- as.data.frame(fl)[emask, , drop = FALSE]   # explicit row subset (works whether or not data.table is attached)
  el_ok <- nrow(el) == nrow(co$eligible) && identical(ind$age_years[emask], co$eligible$age_years) &&
    identical(as.character(ind$sex[emask]), as.character(co$eligible$sex))
  rm(ind); invisible(gc())
  if (!(fl_ok && age_ok && yr_ok && el_ok)) stop("Record-level flags do not align with the cleaned file / eligible cohort")
  keep_cols <- c("all14_yes", "all14_recorded", "all14_no", "n_signs_yes", "n_signs_recorded", "n_signs_available",
                 "all7_yes", "n_cond_yes", "all7_recorded")
  for (v in keep_cols) co$eligible[[v]] <- el[[v]]
  hmask <- co$eligible$hospitalised %in% c("no", "yes"); dmask <- !is.na(co$eligible$died_from_chik)
  for (v in keep_cols) { co$hosp[[v]] <- el[[v]][hmask]; co$death[[v]] <- el[[v]][dmask] }
  ck <- function(check, outcome, expected, observed) nc_chk(check, outcome, expected, observed)
  co$recon <- dplyr::bind_rows(
    co$recon,
    ck("All-14 flags: one row per cleaned record, built from this cleaned file (md5)", "all", TRUE, fl_ok),
    ck("All-14 flags: decoded raw age identical to cleaned age_years, every record", "all", TRUE, age_ok),
    ck("All-14 flags: source year identical to cleaned source_year, every record", "all", TRUE, yr_ok),
    ck("All-14 flags attached by eligible-row mask; eligible rows aligned on exact age and sex", "both", TRUE, el_ok),
    ck("Raw all-seven (all seven codes = 1) = cleaned all-seven flag, eligible cohort, row by row", "both", TRUE,
       identical(co$eligible$all7_yes, co$eligible$all_seven_yes)),
    ck("Raw all-seven = cleaned all-seven flag, hospitalisation cohort, row by row", "hosp", TRUE,
       identical(co$hosp$all7_yes, co$hosp$all_seven_yes)),
    ck("Raw all-seven = cleaned all-seven flag, mortality cohort, row by row", "death", TRUE,
       identical(co$death$all7_yes, co$death$all_seven_yes)),
    ck("No missing flag values in the eligible cohort", "both", TRUE,
       !anyNA(co$eligible$all14_yes) && !anyNA(co$eligible$all7_yes)),
    ck("all14_yes implies all14_recorded (eligible)", "both", TRUE,
       all(co$eligible$all14_recorded[co$eligible$all14_yes])))
  co
}

## ---- Small helpers -----------------------------------------------------------------------
a14_pct <- function(x, n) 100 * x / ifelse(n > 0, n, NA_real_)
## Exact Poisson interval for an observed/expected ratio (O fixed, E treated as known).
a14_oe_ci <- function(o, e) list(lower = ifelse(o > 0, stats::qchisq(0.025, 2 * o) / 2, 0) / e,
                                 upper = stats::qchisq(0.975, 2 * (o + 1)) / 2 / e)
## Woolf interval for an odds ratio from a 2 x 2 table (a = exposed cases ...).
a14_or <- function(a, b, c, d) {
  or <- (a * d) / (b * c); se <- sqrt(1 / a + 1 / b + 1 / c + 1 / d)
  list(or = or, lower = exp(log(or) - 1.959964 * se), upper = exp(log(or) + 1.959964 * se))
}

## ---- Protected files -----------------------------------------------------------------------
## Everything this analysis must not modify: primary outputs/scripts, cleaned data,
## raw SINAN files and dictionary, the non-core and all-seven analyses (code and
## outputs) and the shared function files.
a14_protected_files <- function() {
  f <- c(dq_protected_files(), list.files(dq_dir, recursive = TRUE, full.names = TRUE, all.files = TRUE),
         list.files("02_Script", pattern = "^(0[12]|7[0-9]|8[0-3])_.*\\.R$", full.names = TRUE),
         "02_Script/all_seven_yes_functions.R", "02_Script/primary_models_functions.R",
         "02_Script/noncore_adjustment_functions.R", "02_Script/figure_revision_theme.R", a14_dict_path)
  sort(unique(f[file.exists(f)]))
}
