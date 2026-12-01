# ---------------------------------------------------------------------------
# run_policy_extension_v3.R
#
# Entry point for the policy-translation extension of the v3 primary analysis.
# Runs scripts 100-103 in order, each in a fresh R process, with one log per
# script in policy_translation_extension/logs/. Stops at the first failure
# (every script stops on a failed validation check). Requires the v3 primary
# analysis (Checkpoints 1-3) and its local, git-ignored standardised draws.
# Run from the CHIK_MORBID project folder:  Rscript 02_Script/run_policy_extension_v3.R
# ---------------------------------------------------------------------------

log_dir <- "03_Output/primary_analysis_v3_84d_age1plus_noall7/policy_translation_extension/logs"
dir.create(log_dir, recursive = TRUE, showWarnings = FALSE)
scripts <- c("100_v3_policy_risk_burden.R", "101_v3_policy_casemix_scenarios.R",
             "102_v3_policy_casemix_figures.R", "103_v3_policy_validation.R")
summary <- data.frame(script = scripts, exit_status = NA_integer_, minutes = NA_real_)
for (i in seq_along(scripts)) {
  t0 <- Sys.time()
  st <- system2(file.path(R.home("bin"), "Rscript"), file.path("02_Script", scripts[i]),
                stdout = file.path(log_dir, sub("\\.R$", ".log", scripts[i])), stderr = file.path(log_dir, sub("\\.R$", ".log", scripts[i])))
  summary$exit_status[i] <- st; summary$minutes[i] <- round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 2)
  message(sprintf("%s: exit %d (%.2f min)", scripts[i], st, summary$minutes[i]))
  if (st != 0) break
}
write.csv(summary, file.path(log_dir, "run_summary.csv"), row.names = FALSE)
if (any(summary$exit_status != 0, na.rm = TRUE)) stop("Policy extension stopped: see logs in ", log_dir)
