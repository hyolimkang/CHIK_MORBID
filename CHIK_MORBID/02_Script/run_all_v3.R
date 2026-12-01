# ---------------------------------------------------------------------------
# run_all_v3.R
#
# Reproducible entry point for the integrated v3 primary analysis
# (03_Output/primary_analysis_v3_84d_age1plus_noall7/). Run from the
# CHIK_MORBID/ project directory:
#     Rscript 02_Script/run_all_v3.R            # every phase that is approved
#     Rscript 02_Script/run_all_v3.R phase1     # one block only
#
# Mandatory checkpoints are enforced: a block runs only when the checkpoint
# that precedes it is recorded as approved in CHECKPOINT_APPROVALS.csv
# (columns: checkpoint, approved, date, note). Approvals are entered by the
# analyst after the investigator's explicit approval; this script never sets
# them. Checkpoint 3 (before commit/push) is not automated: committing and
# pushing are never done by this script.
#
# Each script runs in a fresh R process; its console output goes to
# logs/<script>.log. The run stops at the first non-zero exit (every script
# stops on a failed validation check). A run summary (script md5, exit code,
# runtime) and session information are written to logs/.
# ---------------------------------------------------------------------------

out_dir <- "03_Output/primary_analysis_v3_84d_age1plus_noall7"
log_dir <- file.path(out_dir, "logs")
dir.create(log_dir, recursive = TRUE, showWarnings = FALSE)
appr_file <- file.path(out_dir, "CHECKPOINT_APPROVALS.csv")
if (!file.exists(appr_file))
  utils::write.csv(data.frame(checkpoint = 1:3, approved = FALSE, date = NA_character_,
                              note = c("Cohorts, data quality, empirical support", "Models, g-computation, sensitivity",
                                       "Final figures/tables/validation; before commit and push")),
                   appr_file, row.names = FALSE, na = "")
appr <- utils::read.csv(appr_file, stringsAsFactors = FALSE)
approved <- function(k) isTRUE(as.logical(appr$approved[appr$checkpoint == k]))

blocks <- list(
  phase1 = list(requires = NULL, label = "Phase 1: flags, cohorts, data quality, empirical support (stops at Checkpoint 1)",
                scripts = c("tests/test_v3_functions.R", "90_v3_flags_raw_audit.R", "91_v3_cohorts_support.R",
                            "92_v3_data_quality.R")),
  phase2_4 = list(requires = 1, label = "Phases 2-4: models, g-computation, sensitivity (stops at Checkpoint 2)",
                  scripts = c("93_v3_fit_diagnostics.R", "94_v3_gcomputation.R", "95_v3_sensitivity_population_models.R",
                              "96_v3_sensitivity_all14_noncore_mc.R")),
  table1 = list(requires = 1, label = "Table 1 and Study population paragraph (descriptive; Checkpoint 1 cohorts; no models)",
                scripts = c("97_v3_table1.R")),
  phase5_7 = list(requires = 2, label = "Phases 5-7: figures, tables, independent verification (stops at Checkpoint 3)",
                  scripts = c("98_v3_figures_tables.R", "99_v3_final_verification.R")))

args <- commandArgs(trailingOnly = TRUE)
run_blocks <- if (length(args)) args else names(blocks)
stopifnot(all(run_blocks %in% names(blocks)))

stamp <- format(Sys.time(), "%Y%m%d_%H%M%S")
summary_rows <- list()
for (b in run_blocks) {
  blk <- blocks[[b]]
  if (!is.null(blk$requires) && !approved(blk$requires)) {
    message(sprintf("[run_all_v3] %s: NOT RUN - Checkpoint %d has not been approved (%s).", b, blk$requires, appr_file))
    summary_rows[[length(summary_rows) + 1]] <- data.frame(block = b, script = NA, md5 = NA, exit = NA, minutes = NA,
                                                           status = sprintf("skipped: checkpoint %d not approved", blk$requires))
    next
  }
  message(sprintf("[run_all_v3] %s", blk$label))
  for (s in blk$scripts) {
    path <- file.path("02_Script", s)
    if (!file.exists(path)) stop(sprintf("%s is approved but %s does not exist yet", b, path))
    log_file <- file.path(log_dir, paste0(sub("\\.R$", "", basename(s)), ".log"))
    t0 <- Sys.time()
    status <- system2("Rscript", path, stdout = log_file, stderr = log_file)
    mins <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
    summary_rows[[length(summary_rows) + 1]] <- data.frame(block = b, script = s, md5 = unname(tools::md5sum(path)),
                                                           exit = status, minutes = round(mins, 2),
                                                           status = if (status == 0) "ok" else "FAILED")
    message(sprintf("[run_all_v3]   %-45s exit %d  %.1f min", s, status, mins))
    if (status != 0) {
      utils::write.csv(do.call(rbind, summary_rows), file.path(log_dir, paste0("run_all_v3_", stamp, ".csv")), row.names = FALSE)
      stop(sprintf("%s failed (exit %d); see %s", s, status, log_file))
    }
  }
}
utils::write.csv(do.call(rbind, summary_rows), file.path(log_dir, paste0("run_all_v3_", stamp, ".csv")), row.names = FALSE)
writeLines(utils::capture.output(utils::sessionInfo()), file.path(log_dir, "sessionInfo_run_all_v3.txt"))
message("[run_all_v3] done")
