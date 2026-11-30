# Manuscript update summary: revised primary analysis (84-day mortality endpoint)

This is a checklist of manuscript text, numbers, figure references and methods descriptions to update.
- **Sources.** Every value below comes from the v2 estimate files: `estimates/`, `supplementary/tables/ST1`–`ST7`, `sensitivity/`.
- **Manuscript text.** The manuscript itself is not in the repository, so locations are given by section.
- **Old values.** "Old" refers to the previously validated analysis: H0 on age in years, unrestricted mortality, five age groups.

## A. Terminology (use throughout)

**Use:**
- marginal absolute risk;
- marginal risk ratio (RR);
- marginal risk difference (RD, in **percentage points**, pp);
- g-computation (marginal standardisation);
- "SINAN-recorded chikungunya-attributed death within 84 days of symptom onset".

**Avoid:**
- "population-standardised" or "standardised risk" as the main label;
- "linear age model" for the original specification. Write "a smooth function of age (years)". The revised mortality model uses "a smooth function of log(1 + age)".

**Distinguish:**
- **Recorded vs followed-up mortality:** recorded (surveillance-ascertained) mortality, not mortality established through complete active follow-up.
- **Absolute vs relative change:** percentage-point differences (RD) vs relative percentage changes.
- **Conditional vs marginal measures:** conditional model coefficients (odds ratios) vs the marginal measures reported.
- **Supported vs model-based estimates:** model predictions without adequate empirical support (sparse cells, not displayed) vs supported estimates.

## B. Methods

| Section | Update |
|---|---|
| **Outcomes** | Hospitalisation: any SINAN-recorded hospitalisation, without a time restriction, based on the hospitalisation timing audit (median onset-to-admission 3 days, IQR 1–7; 96.4% within 28 days; 95.6% admitted on or before notification). Mortality: SINAN-recorded chikungunya-attributed death (EVOLUCAO 2) within 84 days of symptom onset, computed from the recorded dates of onset and death. Deaths after day 84 are non-events (n = 16). A death recorded before onset is excluded (n = 1). EVOLUCAO 1 and 3 are non-events regardless of case-closure date. EVOLUCAO 4, 9 and blank are excluded. |
| **Cohorts** | Hospitalisation 776,072 (25,363 events), unchanged. Mortality **983,946 (1,033 events)**; old 983,947 (1,050). Add the administrative-window statement: ≥ 157 days of potential observation for every record. |
| **Age groups** | Seven groups: **<1, 1–4, 5–14**, 15–39, 40–59, 60–74, ≥75 years. Old: 0–14 pooled. State that groups were chosen on clinical relevance, event support and calibration, not significance. |
| **Models** | Hospitalisation (unchanged): penalised logistic GAM with profile, sex, year (factor), state random effect, common smooth of age (k = 10) and penalised profile-specific age deviations (factor-smooth, m = 1). Mortality (revised): same covariates with a common smooth of **log(1 + age)** (k = 10), no profile-by-age interaction. Fitting: `bam`, fREML. |
| **Why the age scales differ** | On the age scale, the mortality smooth under-predicted infant deaths and over-predicted deaths at 1–9 years. log(1 + age) fitted the paediatric gradient (AIC −14.8, fewer EDF) without changing profile associations (≤ 2.5%). The hospitalisation model was adequately calibrated by reporting group and was retained. Its log-age version is a sensitivity analysis. |
| **G-computation** | Predictions for every profile over each cohort's observed joint distribution of exact age, sex, notification year and state, averaged overall and within age groups. 95% CIs from 4,000 parametric coefficient draws shared across profiles. Within-count contrasts have pointwise and Bonferroni-simultaneous (6 per outcome) intervals. |
| **Display rules** | Age × profile cells are shown if ≥ 10 events and ≥ 10 non-events, with None always shown. **At < 1 year only None is shown**, because recorded infant comorbidity may be inaccurate. Possible maternal-condition recording or age-coding anomalies are hypotheses, not confirmed. Infants remain in fitting and overall estimates. |
| **Sensitivity analyses** | 2 × 2 endpoint (84-day/unrestricted) × age scale; identical cohort; mortality k = 20 and two age × profile interaction models; hospitalisation H2 on log(1 + age); exclusion of ages coded exactly 1 day; exclusion of infants (each compared with the primary model standardised to the same population); 20,000-draw Monte Carlo check. 168-day not performed. |

## C. Results: numbers to update

**Cohort paragraph and Table 1.** Use `tables/Table1_REVISED_84d`. The mortality column is now 983,946 cases and 1,033 deaths (0.1%), with 16 deaths after day 84 counted as non-events and 1 excluded. HTN-only count in the mortality cohort: 79,511 (old 79,512).

**Overall marginal estimates** (Figure 1, ST1). Hospitalisation values are unchanged. Mortality:

| Profile | Marginal absolute risk %, new (old) | Marginal RR, new (old) | RD pp, new |
|---|---|---|---|
| None | 0.067 (0.068) | 1 | 0 |
| DM | 0.253 (0.261) | 3.81 (2.85–5.11) [old 3.84] | 0.187 |
| HTN | 0.170 (0.171) | 2.55 (2.15–3.03) [2.52] | 0.103 |
| CKD | 0.546 (0.543) | 8.20 (4.66–14.21) [7.99] | 0.479 |
| DM + HTN | 0.335 (0.342) | 5.03 (4.19–6.06) [5.04] | 0.268 |
| DM + CKD | 0.659 (0.672) | 9.90 (3.77–25.63) [9.89] | 0.593 |
| HTN + CKD | 0.867 (0.855) | 13.03 (8.44–19.91) [12.58] | 0.801 |
| DM + HTN + CKD | 1.047 (1.087) | 15.74 (10.69–23.05) [16.00] | 0.981 |

**Age-specific results** (Figure 2, ST2):

| Outcome | <1 | 1–4 | 5–14 |
|---|---|---|---|
| Hospitalisation, None | 19.2% (18.3–20.0) | 12.8% (12.4–13.2) | 5.5% (5.3–5.6) |
| Death, None | 0.46% (0.35–0.63) | 0.089% (0.060–0.143) | 0.033% (0.024–0.047) |

- **Old text to replace:** the 0–14 value and any statement about infant mortality risk. Old infant None mortality was 0.34%.
- **Adults, death ≥ 75 years:** None 0.52%, HTN 1.31%, DM 1.94%, DM + HTN 2.54%, CKD 4.05%, HTN + CKD 6.26%, DM + HTN + CKD 7.45%.
- **Infant profile contrasts:** do not report or interpret them in the main text.

**Within-count contrasts** (Figure 3, ST3):
- **RDs:** mortality RDs (pp) are DM vs HTN 0.083, CKD vs HTN 0.376, CKD vs DM 0.292, DM + CKD vs DM + HTN 0.324, HTN + CKD vs DM + HTN 0.532, HTN + CKD vs DM + CKD 0.208. Figure 3 shows them per 10,000 cases: 8.3, 37.6, 29.2, 32.4, 53.2 and 20.8. Hospitalisation is unchanged.
- **DM vs HTN wording:** for mortality the pointwise CI excludes 0, but the simultaneous interval does not. Remove any statement of a multiplicity-adjusted difference.
- **Contrast RRs (now with valid CIs):** e.g. mortality DM vs HTN 1.49 (1.11–2.00); hospitalisation CKD vs HTN 1.93 (1.61–2.35). Any previously quoted within-count RR CI was erroneous (equal to the point estimate) and must be replaced from ST3.

**Abstract.** Update:
- the mortality definition ("within 84 days of symptom onset");
- the mortality cohort and death counts;
- the mortality RRs above;
- any infant/0–14 statement.

Hospitalisation numbers are unchanged.

## D. Sensitivity analyses (Results / Supplement)

| Finding | Text |
|---|---|
| Endpoint vs age scale | Each changed mortality RRs by ≤ 3.0% and ≤ 2.6%; total change vs the old analysis ≤ 3.6%; ranking unchanged. |
| Identical cohort | Unrestricted vs 84-day on the same 983,946 records: ≤ 2.9%. |
| Age × profile interaction | Better AIC (−19 to −24), but several multimorbidity mortality RRs move by 13–42% in both directions. The qualitative ordering is stable; magnitudes are model-dependent. |
| H2 on log(1 + age) | Overall RR ≤ 3.5%; displayed age-specific risks ≤ 9%. |
| Ages coded exactly 1 day excluded | ≤ 2.0% (death), ≤ 2.7% (hospitalisation). |
| Infants excluded (same ≥ 1-year target) | RRs +3.8 to +6.9% (death), +0.4 to +10.6% (hospitalisation). |
| Monte Carlo | 20,000 vs 4,000 draws: limits change ≤ 3.1% (pointwise), ≤ 5.2% (simultaneous) of CI width. |

## E. Discussion and limitations

Add or revise:
1. **Recorded mortality.** It is not complete follow-up; the 84-day endpoint does not establish survival to day 84 for cases closed earlier.
2. **Infant comorbidity recording.** Recorded diabetes, hypertension and chronic kidney disease in infants are implausibly frequent (e.g. 4.8% HTN in infants vs 0.4% at 1–4 years), widespread and highest in the first week of life. Possible explanations are maternal-condition recording and age-coding anomalies; these are hypotheses. Infant profile contrasts are therefore not interpreted.
3. **Model dependence** of multimorbidity mortality RRs with respect to age × profile interaction.
4. **Different age scales** in the two outcome models, with reasons.
5. **Sparse profiles** (DM + CKD) are imprecise.

## F. Figures, tables and supplement

| Old | New | Change |
|---|---|---|
| Figure 1 (RR forest + events/cases) | `figures/Figure1_Marginal_Risk_RR_RD_FINAL` | Three columns: marginal absolute risk, RR, RD, all to one decimal place. Hospitalisation is in % and pp; death risk and RD are per 10,000 cases (e.g. None 6.7 per 10,000; DM RD 18.7 per 10,000). Panel B is death within 84 days. Counts and unrounded values are in ST1. |
| Figure 2 (two panels, five age groups) | `figures/Figure2_Age_Specific_Marginal_Absolute_Risk_FINAL` | Three panels (A hospitalisation single, B hospitalisation multimorbidity, C death within 84 days); seven age groups; None only at < 1 year. |
| Figure 3 | `figures/Figure3_Within_Count_Marginal_RD_FINAL` | 84-day mortality; one decimal place; death RDs per 10,000 cases (e.g. DM vs HTN 8.3 (2.0 to 16.8)), hospitalisation in pp; legend notes the DM vs HTN multiplicity issue. |
| Table 1 | `tables/Table1_REVISED_84d` | Mortality column and notes updated. |
| Table 2 | **Removed.** All content is in Figure 1 and ST1 (`supplementary/Table2_to_Figure1_ST1_crosswalk.csv`). | Renumber citations of Table 2, including in the Figure 3 legend. |

**Supplementary items** (`supplementary/`; inventory in `SUPPLEMENTARY_INVENTORY_files.csv`):

| Item | Content |
|---|---|
| Flowchart | `SF_Cohort_Flowchart_84d` |
| Timing audits | `SF_Mortality_Timing_Audit`, `SF_Mortality_Timing_by_Year`, `SF_Hospitalisation_Timing_Audit` |
| Calibration | `SF_Model_Calibration_Observed_vs_Fitted`; ST6 / ST6a / ST6b |
| Age-specific RRs | `SF_Age_Specific_Marginal_RR_Hospitalisation`, `SF_Age_Specific_Marginal_RR_Death84d` |
| Sensitivity | `SF_Sensitivity_Overall_RR_Death84d`, `SF_Sensitivity_Overall_RR_Hospitalisation`; ST4, ST5 |
| ST1 | Overall marginal estimates with observed counts and crude risks |
| ST2 | Complete age-specific estimates with support and flags |
| ST3 | Within-count contrasts, corrected RR CIs |
| ST7 | Infant comorbidity recording quality (with `diagnostics/infant_data_quality/`) |

Legends for every figure are in `legends/` (docx + md).
