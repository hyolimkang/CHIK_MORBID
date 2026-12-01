# ---------------------------------------------------------------------------
# 103_v3_policy_validation.R
#
# Independent numerical validation of the policy-translation extension
# (scripts 100-102), using code paths separate from the analysis scripts:
# base-R tabulation of the cohorts, explicit loops over age groups and profiles
# on the 3-d draw array (not the flattened matrices of script 101), and
# re-reading every output CSV. Writes POLICY_TRANSLATION_VALIDATION.csv, which
# collects the checks of scripts 100-103.
# ---------------------------------------------------------------------------

source("02_Script/v3_policy_functions.R")
ck <- pol_checker("103")
rd <- function(...) readr::read_csv(file.path(pol_dir, ...), show_col_types = FALSE)
tol <- 1e-8

strata <- rd("data", "A1_strata_risk_burden.csv")
scen <- rd("data", "A2_state_year_scenarios.csv")
joint <- rd("data", "A2_state_year_joint_distributions_long.csv")
f4a <- rd("figures", "Figure4_CandidateA_plotted_values.csv")
f4b <- rd("figures", "Figure4_CandidateB_plotted_values.csv")
age_est <- readr::read_csv(pol_in$age_est, show_col_types = FALSE)
std <- readRDS(pol_in$std_draws)

## ---- 1. Stratum counts against the v3 cohorts (base R) -------------------------------------------
co <- v3_cohorts()
cohorts <- list(hosp = co$hosp[v3_keep(co$hosp, "D"), ], death = co$death84[v3_keep(co$death84, "D"), ])
el <- co$eligible[v3_keep(co$eligible, "D"), ]
rm(co); invisible(gc())
for (o in names(cohorts)) {
  d <- cohorts[[o]]
  n_tab <- table(d$age_group_v3, d$core_profile); e_tab <- tapply(d$y, list(d$age_group_v3, d$core_profile), sum); e_tab[is.na(e_tab)] <- 0
  s <- strata[strata$outcome_code == o, ]
  n_ref <- n_tab[cbind(match(s$age_group, rownames(n_tab)), match(s$core_profile, colnames(n_tab)))]
  e_ref <- e_tab[cbind(match(s$age_group, rownames(e_tab)), match(s$core_profile, colnames(e_tab)))]
  ck$add("1 strata", paste(o, ": stratum cases and events equal a base-R tabulation of the v3 cohort"), TRUE,
         nrow(s) == 48 && all(s$n_cases == n_ref) && all(s$n_events == e_ref) && all(s$n_nonevents == n_ref - e_ref))
  ck$add("1 strata", paste(o, ": burden share = events / all cohort events x 100, summing to 100"), TRUE,
         max(abs(s$burden_share_pct - 100 * s$n_events / sum(d$y))) < tol && abs(sum(s$burden_share_pct) - 100) < tol)
  ck$add("1 strata", paste(o, ": cohort share = cases / cohort N x 100"), 0, max(abs(s$pct_of_cohort - 100 * s$n_cases / nrow(d))), tol = tol)
  a <- age_est[age_est$model_id == pol_models[[o]], ]
  a <- a[match(paste(s$age_group, s$core_profile), paste(a$age_group, a$core_profile)), ]
  ck$add("1 strata", paste(o, ": marginal risk and CI equal the canonical v3 age-specific estimates"), 0,
         max(abs(s$marginal_risk - a$std_risk_pct / 100 * pol_risk_mult[[o]]), abs(s$marginal_risk_lower - a$std_risk_lower_pct / 100 * pol_risk_mult[[o]]),
             abs(s$marginal_risk_upper - a$std_risk_upper_pct / 100 * pol_risk_mult[[o]])), tol = 1e-9)
  ck$add("1 strata", paste(o, ": support class equals the canonical classification"), TRUE, identical(s$support_class, a$support_class))
}
ck$add("1 strata", "Figure 4A plotted values = adequately supported strata of the stratum dataset", TRUE, {
  m <- strata[strata$adequate_support, ]
  k <- match(paste(f4a$outcome, f4a$age_group, f4a$core_profile), paste(m$outcome, m$age_group, m$core_profile))
  nrow(f4a) == nrow(m) && !anyNA(k) && max(abs(f4a$x_marginal_risk - m$marginal_risk[k])) < tol &&
    max(abs(f4a$y_burden_share_pct - m$burden_share_pct[k])) < tol && all(f4a$bubble_n_cases == m$n_cases[k])
})

## ---- 2. Case-mix distributions --------------------------------------------------------------------
el$sy <- paste(state_lookup[as.character(el$uf_residence)], el$year)
xt <- as.data.frame(xtabs(~ sy + age_group_v3 + core_profile, data = el), stringsAsFactors = FALSE)
xt$cell <- paste(xt$age_group_v3, xt$core_profile, sep = "|")
jj <- merge(joint, xt[, c("sy", "cell", "Freq")], by = c("sy", "cell"), all = TRUE)
ck$add("2 case mix", "State-year x cell counts equal an independent xtabs of the eligible population (all state-years)", TRUE,
       nrow(jj) == nrow(joint) && !anyNA(jj$Freq) && all(jj$n_cases == jj$Freq) && sum(jj$n_cases) == nrow(el))
sums <- tapply(joint$w_joint, joint$sy, sum)
ck$add("2 case mix", "Each state-year joint case-mix distribution sums to 1", 0, max(abs(sums - 1)), tol = 1e-12)
cs <- with(joint[!is.na(joint$w_profile_given_age), ], tapply(w_profile_given_age, paste(sy, age_group), sum))
ck$add("2 case mix", "Each state-year profile distribution sums to 1 within every populated age group", 0, max(abs(cs - 1)), tol = 1e-12)
nat <- table(el$age_group_v3, el$core_profile); natp <- sweep(nat, 1, rowSums(nat), "/")
ck$add("2 case mix", "National conditional profile distributions sum to 1 within each age group", rep(1, 6), as.numeric(rowSums(natp)), tol = 1e-12)
ck$add("2 case mix", "Retained state-years: >= 1,000 eligible cases (96)", 96L, length(unique(scen$sy)))

## ---- 3. Scenarios recomputed with explicit loops over the 3-d draw array -----------------------------
wN <- as.numeric(nat) / sum(nat); names(wN) <- paste(rep(rownames(nat), ncol(nat)), rep(colnames(nat), each = nrow(nat)), sep = "|")
sy_ret <- unique(scen$sy)
for (o in c("hosp", "death")) {
  sd <- std[[pol_models[[o]]]]; P <- sd$point_age; D <- sd$draws_age
  ## national reference
  b0_pt <- 0; b0_dr <- numeric(dim(D)[1])
  for (a in v3_age_levels) for (p in core_profile_levels) {
    w <- wN[paste(a, p, sep = "|")]; b0_pt <- b0_pt + w * P[a, p]; b0_dr <- b0_dr + w * D[, a, p]
  }
  b0_pt <- pol_per * b0_pt; b0_dr <- pol_per * b0_dr
  s_o <- scen[scen$outcome_code == o, ]
  ck$add("3 scenarios", paste(o, ": B0 point and 95% interval recomputed by loop"), 0,
         max(abs(s_o$B0_est - b0_pt), abs(s_o$B0_lower - qq(b0_dr, 0.025)), abs(s_o$B0_upper - qq(b0_dr, 0.975))), tol = tol)
  err_pt <- 0; err_ci <- 0; valid <- TRUE; ident <- 0
  for (s in sy_ret) {
    js <- joint[joint$sy == s, ]
    b1_pt <- 0; b2_pt <- 0; b1_dr <- numeric(dim(D)[1]); b2_dr <- b1_dr
    for (a in v3_age_levels) {
      wa <- sum(js$w_joint[js$age_group == a])
      for (p in core_profile_levels) {
        w2 <- js$w_joint[js$age_group == a & js$core_profile == p]
        w1 <- wa * natp[a, p]
        b1_pt <- b1_pt + w1 * P[a, p]; b2_pt <- b2_pt + w2 * P[a, p]
        b1_dr <- b1_dr + w1 * D[, a, p]; b2_dr <- b2_dr + w2 * D[, a, p]
      }
    }
    b1_pt <- pol_per * b1_pt; b2_pt <- pol_per * b2_pt; b1_dr <- pol_per * b1_dr; b2_dr <- pol_per * b2_dr
    r <- s_o[s_o$sy == s, ]
    err_pt <- max(err_pt, abs(r$B1_est - b1_pt), abs(r$B2_est - b2_pt), abs(r$age_contrib_est - (b1_pt - b0_pt)),
                  abs(r$comp_contrib_est - (b2_pt - b1_pt)), abs(r$total_diff_est - (b2_pt - b0_pt)),
                  abs(r$rel_B2_vs_B1_pct_est - 100 * (b2_pt / b1_pt - 1)))
    q <- function(x) c(qq(x, 0.025), qq(x, 0.975))
    err_ci <- max(err_ci, abs(c(r$B1_lower, r$B1_upper) - q(b1_dr)), abs(c(r$B2_lower, r$B2_upper) - q(b2_dr)),
                  abs(c(r$age_contrib_lower, r$age_contrib_upper) - q(b1_dr - b0_dr)),
                  abs(c(r$comp_contrib_lower, r$comp_contrib_upper) - q(b2_dr - b1_dr)),
                  abs(c(r$total_diff_lower, r$total_diff_upper) - q(b2_dr - b0_dr)),
                  abs(c(r$rel_B2_vs_B1_pct_lower, r$rel_B2_vs_B1_pct_upper) - q(100 * (b2_dr / b1_dr - 1))))
    valid <- valid && all(b1_dr > 0 & b1_dr < pol_per & b2_dr > 0 & b2_dr < pol_per)
    ident <- max(ident, abs((b2_dr - b0_dr) - ((b1_dr - b0_dr) + (b2_dr - b1_dr))))
  }
  ck$add("3 scenarios", paste(o, ": B1, B2 and all contrasts (point) recomputed by loop for all 96 state-years"), 0, err_pt, tol = tol)
  ck$add("3 scenarios", paste(o, ": paired-draw 95% intervals of B1, B2, B1 - B0, B2 - B1, B2 - B0 and B2/B1 recomputed"), 0, err_ci, tol = tol)
  ck$add("3 scenarios", paste(o, ": expected outcomes per 10,000 valid for every draw and state-year"), TRUE, valid)
  ck$add("3 scenarios", paste(o, ": B2 - B0 = (B1 - B0) + (B2 - B1) at draw level"), 0, ident, tol = 1e-9)
  ck$add("3 scenarios", paste(o, ": B2 - B0 = (B1 - B0) + (B2 - B1) in the output table"), 0,
         max(abs(s_o$total_diff_est - (s_o$age_contrib_est + s_o$comp_contrib_est))), tol = 1e-9)
  ck$add("3 scenarios", paste(o, ": composition = CKD terms + non-CKD terms; ages 1-39 + ages >= 40"), 0,
         max(abs(s_o$comp_contrib_est - (s_o$comp_from_ckd_profiles + s_o$comp_without_ckd_terms)),
             abs(s_o$comp_contrib_est - (s_o$comp_from_ages_1_39 + s_o$comp_from_ages_40plus)),
             abs(s_o$age_contrib_est - (s_o$age_contrib_from_ages_1_39 + s_o$age_contrib_from_ages_40plus))), tol = 1e-9)
  ck$add("3 scenarios", paste(o, ": every interval contains its point estimate"), TRUE,
         all(s_o$B1_lower <= s_o$B1_est & s_o$B1_est <= s_o$B1_upper & s_o$B2_lower <= s_o$B2_est & s_o$B2_est <= s_o$B2_upper &
               s_o$comp_contrib_lower <= s_o$comp_contrib_est & s_o$comp_contrib_est <= s_o$comp_contrib_upper))
}

## ---- 4. Figure 4B values against the scenario table ------------------------------------------------
ab <- f4b[f4b$panel %in% c("A", "B"), ]; cd <- f4b[f4b$panel %in% c("C", "D"), ]
k <- match(paste(ab$outcome, ab$sy), paste(scen$outcome, scen$sy))
ck$add("4 figures", "Figure 4B panels A-B: x = B1, y = B2, B0 and fill values equal the scenario table (192 points)", TRUE,
       nrow(ab) == 192 && !anyNA(k) && max(abs(ab$x - scen$B1_est[k])) < tol && max(abs(ab$y - scen$B2_est[k])) < tol &&
         max(abs(ab$B0 - scen$B0_est[k])) < tol && max(abs(ab$fill_rel_pct - scen$rel_B2_vs_B1_pct_est[k])) < tol)
k <- match(paste(cd$outcome, cd$sy), paste(scen$outcome, scen$sy))
ck$add("4 figures", "Figure 4B panels C-D: age, composition and total contributions with intervals equal the scenario table", TRUE,
       !anyNA(k) && max(abs(cd$age_contrib - scen$age_contrib_est[k])) < tol && max(abs(cd$comp_contrib - scen$comp_contrib_est[k])) < tol &&
         max(abs(cd$total_diff - scen$total_diff_est[k])) < tol && max(abs(cd$total_lower - scen$total_diff_lower[k])) < tol &&
         max(abs(cd$total_upper - scen$total_diff_upper[k])) < tol)
need <- c(file.path(pol_path$fig, paste0(c("Figure4_CandidateA_Risk_Burden_Landscape", "Figure4_CandidateB_Outbreak_Case_Mix_Severity"), rep(c(".pdf", ".png"), each = 2))),
          file.path(pol_path$sfig, paste0(c("SF_P1_Risk_Burden_Landscape_All_Strata", "SF_P2_Age_vs_Composition_Contributions_All_State_Years"), rep(c(".pdf", ".png"), each = 2))),
          file.path(pol_path$leg, paste0(c("Figure4_CandidateA", "Figure4_CandidateB", "SF_P1_Risk_Burden_All_Strata", "SF_P2_Age_vs_Composition"),
                                         "_Title_and_Legend.docx")))
ck$add("4 figures", "All figure files (PDF, PNG) and legends (docx) exist", TRUE, all(file.exists(need)))
font_ok <- function(f) {
  x <- readBin(f, "raw", file.info(f)$size)
  bf <- unique(vapply(grepRaw("/BaseFont */[A-Za-z0-9+_-]+", x, all = TRUE, value = TRUE), rawToChar, character(1)))
  length(bf) > 0 && all(grepl("/[A-Z]{6}\\+", bf)) && length(grepRaw("/FontFile", x, all = TRUE)) >= length(bf)
}
ck$add("4 figures", "Both main PDFs embed their fonts (every BaseFont is a subset with a FontFile stream)", TRUE,
       font_ok(file.path(pol_path$fig, "Figure4_CandidateA_Risk_Burden_Landscape.pdf")) &&
         font_ok(file.path(pol_path$fig, "Figure4_CandidateB_Outbreak_Case_Mix_Severity.pdf")))

## ---- 5. Preservation of the validated v3 outputs and models -----------------------------------------
before <- readr::read_csv(file.path(pol_path$val, "v3_outputs_md5_before_extension.csv"), show_col_types = FALSE)
now <- pol_v3_md5()
m <- merge(before, now, by = "file", all = TRUE, suffixes = c("_before", "_now"))
ck$add("5 preservation", "Every v3 output, model object and draw file outside the extension is unchanged (md5 before = after)", TRUE,
       nrow(m) == nrow(before) && !anyNA(m$md5_before) && !anyNA(m$md5_now) && all(m$md5_before == m$md5_now))
gs <- system2("git", c("status", "--porcelain", "--", pm3_dir, "02_Script/94_v3_gcomputation.R", "02_Script/v3_functions.R",
                       "02_Script/primary_models_functions.R", "03_Output/figures", "03_Output/tables"), stdout = TRUE)
gs <- gs[!grepl("policy_translation_extension", gs) & !grepl("~\\$", gs)]
ck$add("5 preservation", "git: no tracked v3, primary-model or manuscript-output file modified (outside the extension)", "", paste(gs, collapse = " | "))

## ---- 6. Collate ---------------------------------------------------------------------------------------
val103 <- ck$write()
all_val <- dplyr::bind_rows(lapply(c("100", "101", "102"), function(s) readr::read_csv(file.path(pol_path$val, paste0(s, "_validation.csv")),
                                                                                      show_col_types = FALSE, col_types = readr::cols(.default = "c"))),
                            dplyr::mutate(val103, dplyr::across(dplyr::everything(), as.character)))
readr::write_csv(all_val, file.path(pol_dir, "POLICY_TRANSLATION_VALIDATION.csv"))
pol_log("103", "POLICY_TRANSLATION_VALIDATION.csv: %d / %d checks pass", sum(all_val$pass == "TRUE"), nrow(all_val))
writeLines(capture.output(sessionInfo()), file.path(pol_path$logs, "sessionInfo_policy_extension.txt"))
