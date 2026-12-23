# ---------------------------------------------------------------------------
# run_ref7_9profiles.R
#
# Single reproducible entry point for the nine-profile ("ref7") refit of the
# harmonised primary models (hospitalisation H2, chikungunya-attributed death
# H0). Run from the R project directory (the folder containing 01_Data/,
# 02_Script/ and 03_Output/):
#
#     Rscript 02_Script/run_ref7_9profiles.R
#
# Each stage runs in its own fresh R process (so the verification stage cannot
# see objects of the stages it checks); stdout/stderr go to
# 03_Output/primary_models_H2_H0_ref7_9profiles/logs/run_<stage>.log.
# The run stops at the first failing stage. Optional: `--from=<stage>` restarts
# at a stage (tests, 62, 62b, 63, 59, 64, flow, 65, report); a restarted run
# writes its environment to logs/run_environment_from_<stage>.txt so that
# logs/run_environment.txt keeps describing the full run that fitted the models.
# Nothing outside 03_Output/primary_models_H2_H0_ref7_9profiles/ is written.
# Runtime: about 10-15 minutes (single-threaded mgcv on macOS; 8 GB RAM is enough).
# ---------------------------------------------------------------------------

stopifnot(dir.exists("01_Data"), dir.exists("02_Script"), dir.exists("03_Output"))
out_dir <- "03_Output/primary_models_H2_H0_ref7_9profiles"
log_dir <- file.path(out_dir, "logs")
dir.create(log_dir, recursive = TRUE, showWarnings = FALSE)
data_path <- "01_Data/chik_sinan_individual_2015_2025.rds"
if (!file.exists(data_path)) stop(
  "Line list not found: ", data_path, ". Only the synthetic tests can run: ",
  "Rscript 02_Script/ref7_9profiles/tests/test_r9_functions.R")

sdir <- "02_Script/ref7_9profiles"
stages <- list(
  tests = file.path(sdir, "tests", "test_r9_functions.R"),   # synthetic classification / table tests
  `62` = file.path(sdir, "r9_62_fit_standardise.R"),         # cohorts, audit, fits A/B/C, draws, estimates
  `62b` = file.path(sdir, "r9_62b_comparison.R"),            # A vs B (cohort) and B vs C (reference split)
  `63` = file.path(sdir, "r9_63_sensitivity.R"),             # ten sensitivity refits, 1,000 draws
  `59` = file.path(sdir, "r9_59_table1.R"),                  # Table 1 (nine profiles)
  `64` = file.path(sdir, "r9_64_figures_tables.R"),          # Figures 1-3, Table 2, legends, supplementary figures
  flow = file.path(sdir, "r9_67_flowchart.R"),               # cohort-selection flowchart (nine profiles)
  `65` = file.path(sdir, "r9_65_verification.R"),            # independent verification from stored outputs
  report = file.path(sdir, "r9_66_report.R"))                # Markdown report from stored outputs
args <- commandArgs(trailingOnly = TRUE)
from <- sub("^--from=", "", args[grepl("^--from=", args)])
all_stages <- names(stages)
if (length(from)) { stopifnot(from %in% names(stages)); stages <- stages[match(from, names(stages)):length(stages)] }

## ---- Run environment (written before anything is fitted) ----
git <- function(a) tryCatch(system2("git", a, stdout = TRUE, stderr = FALSE), error = function(e) "git unavailable")
pk <- c("mgcv", "MASS", "dplyr", "tidyr", "tibble", "purrr", "readr", "lubridate", "ggplot2", "patchwork",
        "officer", "flextable", "ragg", "svglite")
env <- c(
  paste("Run started:", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")),
  paste("Command: Rscript 02_Script/run_ref7_9profiles.R", paste(args, collapse = " ")),
  paste("Working directory:", basename(getwd())),
  paste("Input:", data_path),
  paste("Input md5:", unname(tools::md5sum(data_path))),
  paste("Input sha256:", tryCatch(sub(" .*", "", system2("shasum", c("-a", "256", shQuote(data_path)), stdout = TRUE)),
                                  error = function(e) NA)),
  paste("Input size (bytes):", file.size(data_path), "| modified:", format(file.mtime(data_path), "%Y-%m-%d %H:%M")),
  paste("Repository revision:", paste(git(c("rev-parse", "HEAD")), collapse = "")),
  paste("Branch:", paste(git(c("rev-parse", "--abbrev-ref", "HEAD")), collapse = "")),
  paste("Harmonised-pipeline revision referenced by the benchmarks: 39046a6 (ancestor of HEAD:",
        identical(system2("git", c("merge-base", "--is-ancestor", "39046a6", "HEAD"), stdout = FALSE, stderr = FALSE), 0L), ")"),
  "Local changes (git status --porcelain; 02_Script, 01_Data and .gitignore; output folders summarised):",
  paste0("  ", git(c("status", "--porcelain", "--", "02_Script", "01_Data", "../.gitignore"))),
  paste0("  untracked/modified entries under 03_Output: ", length(git(c("status", "--porcelain", "--", "03_Output")))),
  paste("R:", R.version.string, "|", R.version$platform),
  paste("Packages:", paste(sprintf("%s %s", pk, vapply(pk, function(p) as.character(utils::packageVersion(p)), "")), collapse = "; ")),
  "Seeds: coefficient draws 6201 (hospitalisation H2) and 6202 (mortality H0), 4,000 draws; sensitivity 6300 + i and 6350 + i, 1,000 draws; k.check 62",
  paste("Logical cores:", parallel::detectCores(), "| mgcv threads requested:", max(1, min(8, parallel::detectCores() - 2)),
        "(mgcv reports whether OpenMP is available)"))
writeLines(env, file.path(log_dir, if (length(from)) paste0("run_environment_from_", from, ".txt") else "run_environment.txt"))

## ---- Stages ----
summary_file <- file.path(log_dir, "run_summary.csv")
prev <- if (length(from) && file.exists(summary_file)) utils::read.csv(summary_file, stringsAsFactors = FALSE) else NULL
rows <- list()
for (s in names(stages)) {
  lf <- file.path(log_dir, paste0("run_", s, ".log"))
  message(sprintf("[run %s] stage %s -> %s", format(Sys.time(), "%H:%M:%S"), s, lf))
  t0 <- Sys.time()
  status <- system2(file.path(R.home("bin"), "Rscript"), shQuote(stages[[s]]), stdout = lf, stderr = lf)
  secs <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  lg <- readLines(lf, warn = FALSE)
  rows[[s]] <- data.frame(stage = s, script = stages[[s]], exit_status = status, seconds = round(secs, 1),
                          warning_lines = sum(grepl("^Warning|^In addition: Warning", lg)),
                          error_lines = sum(grepl("^Error", lg)), finished = format(Sys.time(), "%Y-%m-%d %H:%M:%S"),
                          stringsAsFactors = FALSE)
  done <- do.call(rbind, rows)
  if (!is.null(prev)) done <- rbind(prev[!prev$stage %in% done$stage, ], done)
  done <- done[order(match(done$stage, all_stages)), ]
  utils::write.csv(done, summary_file, row.names = FALSE)
  if (status != 0) stop(sprintf("Stage %s failed (exit status %s) - see %s", s, status, lf))
}
message(sprintf("[run %s] all stages completed; total %.1f min. Report: %s", format(Sys.time(), "%H:%M:%S"),
                sum(do.call(rbind, rows)$seconds) / 60, file.path(out_dir, "REF7_NINE_PROFILE_REPORT.md")))
