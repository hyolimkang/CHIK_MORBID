# Checkpoint 2: final models, g-computation, sensitivity analyses and numerical validation

> Location note: these reports were written in `03_Output/primary_analysis_v2_84d/`. Relative output paths (e.g. `cohorts/`, `estimates/`, `sensitivity/`) refer to that folder.

Revised primary analysis (v2).
- **Hospitalisation:** all SINAN-recorded hospitalisations.
- **Mortality:** SINAN-recorded chikungunya-attributed death within 84 days of symptom onset.
- **Age groups:** seven groups (<1, 1–4, 5–14, 15–39, 40–59, 60–74, ≥75).

| Script | Content | Checks |
|---|---|---|
| `74_v2_fit_standardise.R` | Final fit, draws, g-computation, identities | 24/24 |
| `75_v2_sensitivity.R` | Sensitivity analyses | 10/10 (rerun after fixing a formatting error in two check labels; estimates byte-identical to the first run) |

Status: **paused for review.** No final manuscript figure has been generated and nothing has been committed. The validated outputs in `primary_models_H2_H0_final/`, `primary_models_H2_H0_revision1/` and the timing audits are unchanged.

## 1. Final model specifications and diagnostics

| | Hospitalisation (H2) | Mortality within 84 days (H0, log-age) |
|---|---|---|
| Formula | `y ~ core_profile + sex + year + s(uf_residence, re) + s(age, k = 10, ts) + s(age, core_profile, fs, k = 10, m = 1)` | `y ~ core_profile + sex + year + s(uf_residence, re) + s(log_age, k = 10, ts)`, with `log_age = log1p(age_years)` |
| Age scale | years | log(1 + age) |
| Fitting | bam, binomial logit, fREML, discrete | same |
| Status | **Reused.** Validated script-62 model, reconstructed by script 67. The original 4,000 draws (seed 6201) are used after basis-sign alignment. | **Fitted** (script 74). 4,000 new draws (seed 7202). |
| n / events | 776,072 / 25,363 | 983,946 / 1,033 |
| Converged / vcov positive definite | yes / yes | yes / yes |
| AIC; total EDF | 204,302.1; 81.9 | 13,544.4; 43.3 |
| Deviance explained | 8.6% | 17.1% |
| Smooth EDF (state RE; age; profile deviations) | 25.7; 6.8; 32.3 | 18.3; 7.95 (k' = 9) |
| k-check, k-index (p) | 0.889 (0.05) on both age smooths | 0.903 (0.010) on log-age |
| Warnings | openMP unavailable; "repeated 1-d smooths of same variable" (by design) | openMP unavailable |

**k-check flag (mortality).** The k-index of 0.90 (p = 0.01) for the log-age smooth uses only 7.95 of 9 available EDF. For binary outcomes this residual-ordering test is a crude guide. The k = 20 log-age sensitivity model (Section 5) tests whether more flexibility matters.

**Checkpoint-1 comparisons were valid** (`diagnostics/2_3a_aic_comparability_checks.csv`):
- Every compared fit uses the same full cohort with the identical outcome vector.
- All use the same family, link and method, unit prior weights and no offset.
- mgcv's log-likelihood equals the Bernoulli log-likelihood recomputed from fitted values, and AIC = −2 logLik + 2 EDF for every fit.
- AIC differences are therefore comparable:
  - mortality: log-age −14.8 and k = 20 −2.9, both vs linear age;
  - hospitalisation: log-age −59.4 vs H2.

The final mortality fit reproduces the checkpoint-1 diagnostic fit exactly (coefficient differences < 1e-8).

**Calibration of the final mortality model** (`diagnostics/2_3c`; paediatric details in `2_2b`):

| Age group | Observed/expected (95% CI) |
|---|---|
| <1 | 0.99 (0.71–1.34) |
| 1–4 | 1.06 (0.60–1.72) |
| 5–14 | 0.92 (0.61–1.34) |
| Adult groups | 0.96–1.02 |

The fine-band paediatric χ² is 4.0 on 9 df (p = 0.91).

## 2. Numerical validation (script 74, 24/24)

- **Overall = weighted age-specific:** the population-weighted average of the seven age-specific marginal risks equals the overall marginal risk for the point estimates and for every one of the 4,000 draws (max |difference| < 1e-12; `validation/74_draw_level_identity_checks.csv`).
- **RRs, RDs and contrasts:** overall and age-specific RRs are the ratios of the marginal risks, and RDs their differences. Within-count RDs are differences of the overall marginal risks (< 1e-10).
- **Validity:** all probabilities lie in (0, 1), with no non-finite draws. Every overall point estimate lies inside its CI.
- **Implementation:** frequency-weighted standardisation equals individual-level averaging (relative difference < 1e-8).
- **Bonferroni intervals:** they contain the pointwise intervals.
- **Hospitalisation reproduces the canonical results:**
  - overall risk and RR CIs to < 1e-9 (relative);
  - points to < 1e-6;
  - RR change < 1e-6 %.
- **Monte Carlo:** the 4,000 vs 1,000 draw comparison is in `validation/74_monte_carlo_4000_vs_1000_draws.csv`.

## 3. Primary marginal estimates (overall)

Values are marginal absolute risk, % (95% CI); marginal RR vs None (95% CI); and marginal RD vs None, percentage points (pp).

| Profile | Hospitalisation risk | RR | RD pp | Death ≤84 d risk | RR | RD pp |
|---|---|---|---|---|---|---|
| None | 2.96 (2.93–3.01) | 1 | 0 | 0.067 (0.062–0.074) | 1 | 0 |
| DM | 5.27 (4.75–5.89) | 1.78 (1.60–1.99) | 2.31 | 0.253 (0.196–0.339) | 3.81 (2.85–5.11) | 0.187 |
| HTN | 4.40 (4.06–4.83) | 1.49 (1.37–1.63) | 1.44 | 0.170 (0.150–0.198) | 2.55 (2.15–3.03) | 0.103 |
| CKD | 8.49 (7.27–10.09) | 2.86 (2.45–3.40) | 5.52 | 0.546 (0.320–0.955) | 8.20 (4.66–14.21) | 0.479 |
| DM+HTN | 6.07 (5.24–7.24) | 2.05 (1.77–2.44) | 3.11 | 0.335 (0.293–0.401) | 5.03 (4.19–6.06) | 0.268 |
| DM+CKD | 9.53 (6.21–15.24) | 3.22 (2.10–5.13) | 6.57 | 0.659 (0.255–1.721) | 9.90 (3.77–25.63) | 0.593 |
| HTN+CKD | 10.85 (8.37–14.38) | 3.66 (2.82–4.86) | 7.89 | 0.867 (0.575–1.328) | 13.03 (8.44–19.91) | 0.801 |
| DM+HTN+CKD | 8.47 (7.22–10.23) | 2.86 (2.43–3.44) | 5.51 | 1.047 (0.727–1.543) | 15.74 (10.69–23.05) | 0.981 |

Hospitalisation values are identical to the validated analysis. RD CIs are in `estimates/overall_marginal_RR_RD.csv`.

## 4. Age-specific marginal estimates (seven groups)

Full table: `estimates/age_specific_marginal_estimates.csv`. Every cell is included, with its counts, support category, Figure 2 display flag and the infant flag.

**Display rule.** A cell is displayed if None, or if it has ≥ 10 events and ≥ 10 non-events. At <1 year only None is displayed (D4), for both outcomes. This gives 34 displayed hospitalisation cells and 18 mortality cells.

**Paediatric None, marginal absolute risk (95% CI):**

| Age group | Hospitalisation | Death ≤84 d |
|---|---|---|
| <1 | 19.20% (18.35–20.04) | 0.460% (0.351–0.632) |
| 1–4 | 12.83% (12.43–13.22) | 0.089% (0.060–0.143) |
| 5–14 | 5.47% (5.33–5.64) | 0.033% (0.024–0.047) |

**Adult mortality.** The displayed profiles keep the same ordering in every adult group. At ≥75 years: None 0.52%, HTN 1.31%, DM 1.94%, DM+HTN 2.54%, CKD 4.05%, HTN+CKD 6.26%, DM+HTN+CKD 7.45%.

**Infant comorbidity-profile cells.** They are retained in the supplementary table, with their estimates, CIs, cases and events. Each is flagged: "comorbidity recording at <1 year may be inaccurate (possible maternal-condition recording or age-coding anomalies); limited interpretability". Infants are retained in model fitting and in the overall estimates.

## 5. Original versus revised primary analysis

The original analysis is the validated H0 on the unrestricted endpoint with linear age. The revised one is H0 on the 84-day endpoint with log-age. Source: `estimates/original_vs_revised_overall.csv`, `original_vs_revised_within_count.csv`.

| Mortality | Original: events; RR (95% CI) | Revised: events; RR (95% CI) | RR change |
|---|---|---|---|
| None | 522; 1 | 511; 1 | — |
| DM | 53; 3.84 (2.92–5.08) | 52; 3.81 (2.85–5.11) | −0.9% |
| HTN | 228; 2.52 (2.13–2.97) | 227; 2.55 (2.15–3.03) | +1.4% |
| CKD | 12; 7.99 (4.56–14.02) | 12; 8.20 (4.66–14.21) | +2.6% |
| DM+HTN | 181; 5.04 (4.20–6.11) | 178; 5.03 (4.19–6.06) | −0.1% |
| DM+CKD | 4; 9.89 (3.64–24.87) | 4; 9.90 (3.77–25.63) | +0.2% |
| HTN+CKD | 22; 12.58 (8.24–19.49) | 22; 13.03 (8.44–19.91) | +3.6% |
| DM+HTN+CKD | 28; 16.00 (10.80–23.20) | 27; 15.74 (10.69–23.05) | −1.6% |

- **Overall estimates.** The marginal risk for None falls from 0.068% to 0.067%. The profile ranking by RR is identical, and every RR still excludes 1.
- **Hospitalisation.** Its estimates are unchanged.
- **Within-count contrasts.** All 12 RDs keep their sign, and every pointwise CI keeps its relation to 0. One simultaneous (Bonferroni) interval changes: for mortality DM vs HTN, the RD is 0.083 pp, with a pointwise 95% CI of 0.020 to 0.168. Its simultaneous interval moves from 0.004 to 0.211 (original) to −0.001 to 0.208 (revised), so it now just includes 0.

## 6. Mortality: endpoint × age scale (2 × 2) and identical-cohort comparison

All four cells use 4,000 draws and the seven age groups (`sensitivity/mortality_2x2_*.csv`). The "Unrestricted × age" cell is the original validated H0 with its original draws; it reproduces the canonical CIs to < 1e-9.

**Overall marginal RR vs None:**

| Profile | 84-d × log-age (PRIMARY) | 84-d × age | Unrestricted × log-age | Unrestricted × age (ORIGINAL) | Endpoint effect (log-age) | Age-scale effect (84-d) |
|---|---|---|---|---|---|---|
| DM | 3.81 | 3.88 | 3.77 | 3.84 | +0.9% | −1.8% |
| HTN | 2.55 | 2.58 | 2.49 | 2.52 | +2.5% | −1.1% |
| CKD | 8.20 | 8.21 | 7.98 | 7.99 | +2.8% | −0.1% |
| DM+HTN | 5.03 | 5.11 | 4.97 | 5.04 | +1.4% | −1.4% |
| DM+CKD | 9.90 | 10.16 | 9.64 | 9.89 | +2.8% | −2.6% |
| HTN+CKD | 13.03 | 12.94 | 12.65 | 12.58 | +3.0% | +0.7% |
| DM+HTN+CKD | 15.74 | 15.81 | 15.91 | 16.00 | −1.0% | −0.5% |

- **Overall RRs:** the endpoint effect (≤ 3.0%) and the age-scale effect (≤ 2.6%) are both small. Each is almost identical whichever level of the other factor it is measured at, so the two effects are additive, and together they explain the ≤ 3.6% total change from the original analysis.
- **Paediatric estimates:** the age scale, not the endpoint, drives the changes. For None, marginal absolute risk (%) is:

  | Age group | Age scale | Log-age scale |
  |---|---|---|
  | <1 | 0.342 | 0.460 |
  | 1–4 | 0.149 | 0.089 |
  | 5–14 | 0.036 | 0.033 |

  These are identical under either endpoint, because no paediatric death was reclassified. Adult None estimates differ by ≤ 8% across the four cells (largest at 60–74 years: 0.091–0.098%).
- **Identical cohort** (`M_unr_log_identical`): this is the unrestricted endpoint on the same 983,946 records, with 1,049 deaths, so only the 16 late deaths differ. Its RRs are within −2.9% to +1.1% of the primary RRs. The endpoint effect is therefore not an artefact of the one excluded record.

## 7. Other mortality sensitivity analyses (84-day endpoint; age scale stated)

`sensitivity/sensitivity_overall_estimates.csv`, `sensitivity_summary.csv`. All models use 1,000 draws.

| Model | Age scale | AIC (Δ vs primary) | Max \|RR change\| vs primary |
|---|---|---|---|
| s(log_age, k = 20) | log(1 + age) | 13,545.2 (+0.9) | 0.6% |
| fs_global: s(log_age) + profile deviations (m = 1) | log(1 + age) | 13,520.9 (−23.5) | 17% (DM+HTN +17%; HTN+CKD +15%; DM+HTN+CKD −16%; DM+CKD −13%) |
| fs_original: profile factor smooths | log(1 + age) | 13,525.5 (−18.8) | 42% (DM+CKD −42%, upper CI 76; DM+HTN +36%; DM+HTN+CKD −23%; HTN+CKD +21%, upper CI 116) |
| Refit excluding ages coded exactly 1 day (vs primary on the same target) | log(1 + age) | — | 2.0% |
| Refit excluding infants (< 1 year; vs primary on the ≥ 1-year target) | log(1 + age) | — | 6.9% (all RRs 3.8–6.9% higher) |

- **The k-check flag is not consequential:** a richer log-age smooth (k = 20) leaves every RR within 0.6%.
- **Age × profile interaction (information; not adopted under D2).**
  - The interaction models fit better by AIC (−19 to −24).
  - They move several RRs by 13–42%, and the moves are in both directions.
  - Their sparse-profile CIs become very wide.
  - The same pattern was documented for the original analysis: ΔAIC −15 and −33, DM+HTN +28% to +42%. H0 was chosen then for parsimony and stability, given 4 DM+CKD deaths and unstable profile-specific age shapes.
  - On the log-age scale the AIC advantage of fs_global is smaller (−23.5 vs −32.7). All RRs still exclude 1, and the ordering of the single-condition profiles and of DM+HTN is unchanged.
- **Infant exclusion.**
  - Removing infants raises every mortality RR by 4–7% relative to the primary model standardised to the same ≥ 1-year population.
  - Standardising the primary model to ages ≥ 1 by itself changes the RRs by ≤ 0.2%.
  - The infant records therefore pull the common profile effects slightly towards 1, which fits with comorbidity recorded at < 1 year being uninformative.
  - The profile ordering is unchanged.

## 8. Hospitalisation: H2 vs H2 on log(1 + age), and exclusions

| Comparison | Result |
|---|---|
| **H2 log-age vs H2** (4,000 draws each) | AIC −59.4. Overall RRs change by +0.4% to +3.5% (largest DM+HTN, 2.05 → 2.12); the ordering is unchanged. |
| Paediatric None, H2 log-age vs H2 | <1: 19.34% vs 19.20% (+0.8%); 1–4: 12.42% vs 12.83% (−3.2%); 5–14: 5.58% vs 5.47% (+1.9%). |
| All 34 displayed age-specific cells | Max change: 9.1% in risk and 8.2% in RR (≥75 CKD 20.4% vs 22.5%; 60–74 DM +7.6%). |
| Sparse, undisplayed paediatric profile cells | Change more (e.g. 1–4 HTN +37%). This is expected where estimates rest on the model structure. |
| Calibration | Fine paediatric bands improve (χ² 37.4 → 6.6). Reporting-group O/E is already 0.97–1.03 under H2. |
| Refit excluding 1-day codes (vs H2 on the same target) | Max RR change 2.7%. |
| **Refit excluding infants** (vs H2 on the ≥ 1-year target) | RRs 0.4–10.6% higher (DM+CKD +10.6%, HTN+CKD +6.8%, DM+HTN +5.7%, HTN +5.5%). The ordering is unchanged. |

**Assessment against D3:**
- **No material improvement at the reporting level.** H2 log-age improves fine-band paediatric calibration, but not the calibration of the seven reporting groups, which H2 already fits well.
- **No change to substantive conclusions.** Overall RRs change by ≤ 3.5% with an identical ordering, and displayed cells by ≤ 9%.
- **Recommendation:** keep the validated H2 as primary and report H2 log-age as a sensitivity analysis.

## 9. Have the main substantive conclusions changed?

**No.**

- **Hospitalisation:** the estimates are identical to the validated analysis.
- **Overall mortality:**
  - Every RR changes by ≤ 3.6%. The ranking is unchanged: DM+HTN+CKD > HTN+CKD > DM+CKD > CKD > DM+HTN > DM > HTN > None.
  - Every RR still excludes 1. Profile marginal absolute risks change by −3.6% to +1.5%.
  - Within-count RDs keep their sign and their pointwise inference. The only change is that the DM vs HTN mortality simultaneous interval now just includes 0 (lower limit −0.001 pp).
- **Age-specific mortality:**
  - The adult pattern is unchanged.
  - Paediatric estimates are better calibrated under log-age. The marginal risk at <1 year rises from 0.34% to 0.46%, and at 1–4 years falls from 0.15% to 0.09%, giving a monotone decline from infancy that matches the observed gradient.
- **Robustness:** the conclusions hold under the endpoint, age-scale, identical-cohort, 1-day-code and infant-exclusion sensitivity analyses. Sensitivity to an age × profile interaction in mortality pre-dates this revision and is unchanged in character.

## 10. Issues for your attention

1. **Mortality interaction models.** Their AIC advantage (fs_global −23.5) and the size of the RR changes they produce should be acknowledged in the supplement, as before. Under D2 no change is proposed. Please confirm.
2. **DM vs HTN mortality contrast.** The pointwise 95% CI excludes 0, but the Bonferroni-simultaneous interval now just includes it. The manuscript text should not claim a multiplicity-adjusted difference.
3. **k-check for the log-age smooth.** k-index 0.90, p = 0.01. Addressed by the k = 20 sensitivity (≤ 0.6%); no action proposed.
4. **Hospitalisation age scale.** Primary H2 (linear age) and primary mortality (log-age) use different age scales. Each choice is diagnostic-driven, and both are reported with their alternative. Please confirm this asymmetry is acceptable for the manuscript.
5. **Next steps after approval.**
   - Phase 5: Figures 1–3 and supplementary materials.
   - Phase 6: terminology and the manuscript update summary.
   - Phase 7: independent verification, `VALIDATION_RESULTS.csv`, `MODEL_PROVENANCE.csv`, the final report.
   - Then Checkpoint 3 before any commit.
