# Final analysis report: revised primary analysis (84-day mortality endpoint)

| | |
|---|---|
| Scripts | `02_Script/72`–`78`, with the timing audits `66` and `70` and the shared `primary_models_functions.R` |
| Output | `03_Output/primary_analysis_v2_84d/` |
| Validation | 286/286 checks pass (`VALIDATION_RESULTS.csv`) |
| Models and provenance | `MODEL_PROVENANCE.csv` |
| Preserved | The previously validated primary analysis (`03_Output/primary_models_H2_H0_final/`) and the earlier revision outputs are preserved unchanged |

## 1. Outcomes and cohorts

| | Hospitalisation | Mortality |
|---|---|---|
| Outcome | Any SINAN-recorded hospitalisation (no time restriction) | SINAN-recorded chikungunya-attributed death **within 84 days** of symptom onset |
| Cohort | 776,072 cases (unchanged) | **983,946** cases (original: 983,947) |
| Events | 25,363 | **1,033** (original: 1,050) |

**Mortality definition:**
- **Events:** EVOLUCAO 2 with an onset-to-death interval of 0–84 days.
- **Non-events:** EVOLUCAO 2 beyond 84 days (16 deaths, reclassified as non-events, not excluded), EVOLUCAO 1 and EVOLUCAO 3.
- **Excluded:** invalid timing (1 death recorded before onset) and EVOLUCAO 4/9/blank (90,849 records).

**How the endpoint was applied:**
- Intervals use the recorded dates of onset and death; `event_date` is not used.
- Cured cases count as non-events irrespective of case-closure date.
- Every record had at least 157 days between onset and its file's snapshot date, so the 84-day window was observable for all.

**What it measures.** The endpoint counts deaths recorded by surveillance, not mortality established through complete active follow-up.

**Reconciliation with the timing audit.** The audit's descriptive 84-day definition analysed 3 more records: deaths under investigation (EVOLUCAO 4) dated more than 84 days after onset, which it counted as non-events. The agreed definition excludes all EVOLUCAO 4 records.

## 2. Age groups: seven groups

The final groups are <1, 1–4, 5–14, 15–39, 40–59, 60–74 and ≥75 years. They are used in every analysis, figure and supplementary table, including the hospitalisation timing audit, which was updated.

**Why seven groups:**
- **Clinical relevance:** there is a steep paediatric gradient in both outcomes.

  | Outcome | <1 | 1–4 | 5–14 |
  |---|---|---|---|
  | Hospitalisation (crude) | 19.0% | 12.4% | 5.7% |
  | Death within 84 days (crude) | 0.53% | 0.097% | 0.032% |

- **Event support:** None meets the event-support criterion in every group for both outcomes (16 deaths at 1–4 years).
- **Calibration:** observed/expected is 0.97–1.03 for hospitalisation and 0.92–1.06 for death under the final mortality model.
- **Not used:** statistical significance played no role.
- **Change from revision 1:** revision 1 pooled 1–14 because only None was supported at 1–4 and because the original mortality smooth misfitted at 1–4 years. Sparse profiles are no longer a reason to merge, and the misfit disappears on the log(1 + age) scale.

## 3. Final primary models

| | Hospitalisation (H2) | Death within 84 days (H0) |
|---|---|---|
| Formula | `y ~ profile + sex + year + s(state, re) + s(age, k = 10, ts) + s(age, profile, fs, k = 10, m = 1)` | `y ~ profile + sex + year + s(state, re) + s(log1p(age), k = 10, ts)` |
| Age scale | age in years | log(1 + age) |
| Status | **Not refitted.** The validated model is reused with its original 4,000 draws (basis-sign aligned; reproduces the canonical CIs to < 1e-9). | Fitted on the 84-day cohort, with 4,000 new draws (seed 7202) |
| Fit | AIC 204,302; EDF 81.9 | AIC 13,544; EDF 43.3 |

**Why hospitalisation was not refitted.** Its calibration at the reporting-group level was adequate (O/E 0.97–1.03 in every group). H2 on log(1 + age) fits better (ΔAIC −59) and corrects a within-infancy fine-band misfit. However, it changes overall RRs by ≤ 3.5% and displayed age-specific risks by ≤ 9%, so it is reported as a sensitivity analysis.

**Why the mortality age scale differs.**
- On the age scale, the common age smooth under-predicted infant deaths (O/E 1.33) and over-predicted deaths at 1–9 years (O/E 0.56–0.64); paediatric χ² was 18.2 (p = 0.03).
- The same smooth on log(1 + age), with the same k, improves AIC by 14.8 with fewer EDF and fits the paediatric gradient (χ² 4.0, p = 0.91). The profile ORs change by ≤ 2.5%.
- A richer log-age smooth (k = 20) gives identical calibration and moves overall RRs by ≤ 0.6% and displayed age-specific risks by ≤ 1.5%.
- The primary mortality model has no infant-specific term and no age × profile interaction.

## 4. Marginal estimates (g-computation)

Marginal absolute risks are standardised to each outcome cohort's observed joint distribution of exact age, sex, year and state, and within each age group for the age-specific estimates. Overall risks equal the weighted average of the age-specific risks for the point estimate and for every draw (< 1e-12).

| Profile | Hospitalisation risk % | RR (95% CI) | Death ≤ 84 d risk % | RR (95% CI) |
|---|---|---|---|---|
| None | 2.96 | 1 | 0.067 | 1 |
| DM | 5.27 | 1.78 (1.60–1.99) | 0.253 | 3.81 (2.85–5.11) |
| HTN | 4.40 | 1.49 (1.37–1.63) | 0.170 | 2.55 (2.15–3.03) |
| CKD | 8.48 | 2.86 (2.45–3.40) | 0.546 | 8.20 (4.66–14.21) |
| DM + HTN | 6.07 | 2.05 (1.77–2.44) | 0.335 | 5.03 (4.19–6.06) |
| DM + CKD | 9.53 | 3.22 (2.10–5.13) | 0.659 | 9.90 (3.77–25.63), 4 deaths |
| HTN + CKD | 10.85 | 3.66 (2.82–4.86) | 0.867 | 13.03 (8.44–19.91) |
| DM + HTN + CKD | 8.47 | 2.86 (2.43–3.44) | 1.047 | 15.74 (10.69–23.05) |

**Age-specific estimates** (Figure 2; ST2):
- **None, hospitalisation:** 19.2% (<1), 12.8% (1–4), 5.5% (5–14).
- **None, death:** 0.46%, 0.089%, 0.033%.
- **Adults:** profile gradients are steepest at ≥ 75 years.

**Within-count contrasts** (Figure 3; ST3):
- Hospitalisation and mortality RDs keep their signs.
- For **mortality DM vs HTN** (0.083 pp, pointwise 95% CI 0.020–0.168), the Bonferroni-simultaneous lower limit is about 0. It is −0.001 pp with 4,000 draws and +0.0002 pp with 20,000 draws, which lies within Monte Carlo error. No multiplicity-adjusted difference is claimed.

## 5. 84-day vs unrestricted mortality

Source: ST5 and the 2 × 2 table.

| Model | Endpoint | Age scale | Note |
|---|---|---|---|
| Original analysis | Unrestricted, 1,050 deaths | age | |
| Primary | 84-day, 1,033 deaths | log(1 + age) | |
| Identical-cohort comparison | Both, on the same 983,946 records | log(1 + age) | Differs by ≤ 2.9% |

- **Effects of each change:** endpoint effects on RR are ≤ 3.0%, and age-scale effects ≤ 2.6% and additive. The total change from the original analysis is ≤ 3.6% (largest HTN + CKD, 12.58 → 13.03).
- **Overall estimates:** the profile ranking is unchanged and every RR still excludes 1. None's risk changes from 0.068% to 0.067%.
- **Paediatric estimates:** these change only through the age scale, since no paediatric death was reclassified. None at < 1 year moves from 0.34% to 0.46%, and at 1–4 years from 0.15% to 0.09%.

## 6. Other sensitivity analyses

All are in ST4 and the sensitivity figures.

- **Age × profile interaction (mortality, log-age scale).**
  - AIC is lower by 19–24.
  - Some profile RRs move by 13–42% in both directions (DM + HTN +17% to +36%; DM + CKD −13% to −42%; DM + HTN + CKD −16% to −23%), with very wide CIs for sparse profiles.
  - The same pattern existed in the original analysis (ΔAIC −15 and −33). The qualitative ordering is stable, but the magnitudes of the multimorbidity mortality RRs are model-dependent.
- **Records coded exactly 1 day excluded** (2,645 records; anomalous, not necessarily erroneous): RRs change by ≤ 2.0% (death) and ≤ 2.7% (hospitalisation), compared with the primary model standardised to the same population.
- **Infants excluded,** compared on the same ≥ 1-year target: RRs are 3.8–6.9% higher for death and 0.4–10.6% higher for hospitalisation, with the ordering unchanged.
- **Draws.** Extending to 20,000 draws, without refitting, moves CI limits by ≤ 3.1% (pointwise) and ≤ 5.2% (simultaneous) of their width. The 4,000-draw primary estimates are retained.

## 7. Infant data quality

Infants (< 1 year) are retained in model fitting and in all overall estimates. In Figure 2 only None is displayed at < 1 year, for both outcomes; all infant profile estimates are in ST2, flagged.

**What the data show** (`diagnostics/infant_data_quality/`; ST7):
- **Counts.** 421 infant HTN records, a prevalence of 4.84% among 8,696 eligible infants. This compares with 0.42% at 1–4 years.
- **By age.** Recorded HTN falls from 7.8% (0–6 days) to 6.1% (7–27 days), 5.3% (28–89 days), 2.9% (3–5 months) and 0.76% (6–11 months).
- **By age code.** Prevalence is 8.1% among records coded exactly 1 day and 3.4% among other infant codes.
- **Geography, time and confirmation.** The pattern is widespread:
  - 22 states, with prevalence 2.1–7.0% in states with ≥ 100 infants;
  - 230 municipalities, where the top 10 hold 29.7% of infant HTN records and 22.4% of infants;
  - every year (3.3–6.7%);
  - laboratory-confirmed and clinical-epidemiological cases alike (5.2% vs 4.8%).
- **Co-recording.** Infants recorded with HTN have other conditions recorded at rates at or above those of adults with HTN. For example, 2.6% have all seven conditions recorded, against 0.65% of adults with HTN.
- **Missingness.** Missing hospitalisation status is similar in infants (23–31%) and adults (28%). Missing mortality outcome is slightly higher in infants (10–13% vs 8–9%). Neither differs by HTN status.
- **Birth year.** Where recorded, birth year is fully consistent with age.

**Interpretation.** Recording of maternal conditions and age-coding anomalies are possible explanations, not confirmed errors. These data give no independent evidence for redefining the population.

## 8. Corrections made in this revision

| # | Correction | Detail |
|---|---|---|
| 1 | Within-count RR CIs | `pm_contrasts()` contained a name-shadowing error, so the RR CI equalled the point estimate. RDs and all other estimates were unaffected. Fixed, regenerated from the saved draws and documented in `corrections/`. A static regression test now checks for this. The original validated file had the same error; corrected values for it are in `corrections/original_analysis_within_count_RR_CI_corrected.csv`, and the file itself is not modified. |
| 2 | Infant HTN concentration percentages | Calculated with a non-vectorised `pct()`. Fixed; the counts were correct. |
| 3 | Timing-audit figures | Terminology ("multimorbidity profile") and legend/annotation overlaps fixed. The hospitalisation audit moved to the seven age groups; its conclusions are unchanged. |
| 4 | Missing model object | The infant-exclusion hospitalisation sensitivity model object was recovered by a deterministic refit, which reproduces the saved estimates. |

## 9. Have the substantive conclusions changed?

**No.**
- Hospitalisation results are identical to the validated analysis.
- All mortality RRs change by ≤ 3.6%, keep their ranking and still exclude 1.
- Within-count RDs keep their direction and pointwise inference.
- The paediatric mortality gradient is now better described, with the infant risk higher and the 1–4-year risk lower.
- The conclusions hold under the endpoint, age-scale, identical-cohort, 1-day-code and infant-exclusion sensitivity analyses.
- The magnitude of some multimorbidity mortality RRs depends on whether an age × profile interaction is allowed. This is unchanged from the original analysis.

## 10. Remaining methodological limitations

1. **SINAN-recorded outcomes.**
   - Mortality relies on surveillance ascertainment and case closure, not active follow-up. An 84-day window cannot establish survival to day 84 for cases closed earlier.
   - Hospitalisation status is unknown for 27.8% of eligible cases, and mortality outcome for 8.5%.
2. **Comorbidity recording.**
   - Conditions are recorded on the notification form.
   - Infant comorbidity recording is implausibly frequent, and 2,645 records have an anomalous age code.
   - Profile estimates at < 1 year are not interpreted.
3. **Model dependence.**
   - The mortality model has no age × profile interaction, although interaction models fit better and move some RRs substantially.
   - Sparse profiles (DM + CKD: 4 deaths, 27 hospitalisations) are imprecise.
4. **Different age scales.** Hospitalisation uses age in years and mortality uses log(1 + age). Each choice is diagnostic-driven, and both alternatives are reported.
5. **Reconstructed hospitalisation model.** H2 was reconstructed on a different platform, and the original draws were reused after basis-sign alignment (validated to < 1e-9).
6. **Monte Carlo error.** Bonferroni-simultaneous limits near zero (mortality DM vs HTN) are within Monte Carlo error.
7. **Estimand scope.** The marginal estimands are standardised to the notified-case cohorts, not to the general population.
