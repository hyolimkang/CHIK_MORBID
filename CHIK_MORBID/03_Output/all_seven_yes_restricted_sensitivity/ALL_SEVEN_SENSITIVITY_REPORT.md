# Data-quality sensitivity analysis: excluding records with all seven underlying-condition fields recorded "yes"

**Scope:** post hoc sensitivity analysis of the primary models (hospitalisation H2, mortality H0). The primary analysis, its outputs and the earlier non-core analysis are unchanged.

**Scripts:** `02_Script/71`–`74`, run on 2026-11-11 with R 4.3.3 and mgcv 1.9.1.

**Verification:** 76 / 76 required checks passed (`validation/verification_checks.csv`).

Every number below is read from the output files named alongside it.

---

## Summary

- **What was excluded.** Excluding the 875 core-3 eligible records with all seven underlying-condition fields = "yes" removes:
  - 621 patients and 21 hospitalisations from the hospitalisation cohort;
  - 796 patients and no deaths from the mortality cohort.
  - All excluded records are in the DM+HTN+CKD profile, about half of it (48.9% and 51.9%).
- **Estimates for the other seven profiles** are essentially unchanged:
  - RRs change by 0.1–2.0% for hospitalisation and 0.6–1.3% for mortality;
  - absolute risks change by ≤ 0.19 pp;
  - all six within-count contrasts change by ≤ 0.17 pp.
- **DM+HTN+CKD estimates increase substantially:**

  | | Primary (A) | Restricted (C) | Change |
  |---|---|---|---|
  | Hospitalisation RR | 2.86 (2.43–3.44) | 5.22 (4.07–6.89) | +82.6% |
  | Hospitalisation risk | 8.47% | 15.47% | +7.0 pp |
  | Mortality RR | 16.00 (10.80–23.20) | 21.73 (14.48–31.90) | +35.8% |
  | Mortality risk | 1.09% | 1.47% | +0.39 pp |

  Changing the standardisation target alone moves every RR by < 0.01%. The changes therefore come from refitting without these records, not from a change in the population over which risks are averaged.
- **Much of the hospitalisation increase sits in young age groups with very little support.** In the restricted cohort, DM+HTN+CKD aged 0–14 has 3 hospitalisations among 10 patients, and aged 15–39 has 8 among 61. The standardisation target puts about half its weight on ages < 40. In the well-supported older groups the increase is moderate: 60–74, 13.8% → 17.1%; ≥ 75, 26.6% → 28.0%.
- **Robust findings:**
  - profile risks differ;
  - CKD-containing profiles have higher risks than non-CKD profiles with the same number of conditions;
  - all within-count contrasts keep their direction and size;
  - DM+HTN+CKD has the highest mortality RR (strengthened).
- **Sensitive finding:** which profile has the highest hospitalisation RR.
  - Primary: HTN+CKD, highest in 64% of draws.
  - Restricted: DM+HTN+CKD, highest in 92% of draws.
- **Recommendation:** retain the H2/H0 specifications unchanged. Report this analysis as a data-quality sensitivity analysis, and present DM+HTN+CKD estimates as sensitive to recording quality and probably conservative in the primary analysis. Do not make claims about which profile ranks highest for hospitalisation. Whether to adopt the exclusion as a pre-specified cleaning rule in a revised primary analysis is a decision for the authors (Section 12).

---

## 1. Rationale and post hoc status

The non-core adjustment audit found that about half of DM+HTN+CKD records have all seven SINAN underlying-condition fields recorded as "yes". The raw-data trace (`../noncore_adjustment_sensitivity/raw_trace/`) then established three things:
- the pattern is present in the raw SINAN files and was not introduced by loading or cleaning;
- it is spread across years, states and 965 notifying units;
- its age distribution is roughly flat, including infants, and the number of "yes" answers spikes at exactly seven.

These features suggest that many such records do not describe genuine seven-fold multimorbidity. This analysis asks how much the primary profile estimates depend on these records.

**Status.** The analysis is post hoc: it was defined after the pattern was observed. It is a data-quality sensitivity analysis, not a replacement analysis. The exclusion rule uses no outcome information. Some excluded patients may genuinely have all seven conditions.

## 2. Exclusion rule

Records were excluded only if all seven of `diabetes`, `hypertension`, `renal_disease`, `hepatopathy`, `hematologic`, `peptic_ulcer` and `autoimmune` equal exactly "yes":

```r
rowSums(sapply(seven_vars, function(v) ind[[v]] %in% "yes")) == 7
```

"No", "unknown" and missing values never count as "yes". The same rule was applied to both outcome cohorts. The following were retained:
- records with five or six "yes" fields: 188 (hospitalisation) and 225 (mortality);
- records with all four non-core conditions "yes" but not all seven: 73 and 97.

No comorbidity value was changed. No other criterion was used: not age, severity, outcome or anything else.

The rule was implemented literally on the full cleaned file. It was cross-checked row by row against an equivalent derivation within the cohorts (DM+HTN+CKD with all four non-core conditions "yes") and re-derived independently in script 74.

## 3. Cohort and event retention

Sources: `audit/retention_*.csv`, DQ Table 1, DQ Figure 1. All mandatory targets were reproduced exactly; the 58 reconciliation checks include row-by-row identity of the original cohorts with the primary model frames.

| | Original | Excluded | Restricted |
|---|---|---|---|
| All-seven-yes, cleaned file / confirmed / core-3 eligible | — | 1,540 / 877 / 875 | — |
| Core-3 eligible cohort | 1,074,796 | 875 | 1,073,921 |
| Hospitalisation: patients / events | 776,072 / 25,363 | 621 / 21 | 775,451 / 25,342 |
| Mortality: patients / deaths | 983,947 / 1,050 | 796 / 0 | 983,151 / 1,050 |

All excluded records are DM+HTN+CKD:

| | Hospitalisation | Mortality |
|---|---|---|
| DM+HTN+CKD patients: original → restricted | 1,270 → 649 | 1,535 → 739 |
| Events: original → restricted | 146 → 125 | 28 → 28 |

The other seven profiles are unchanged.

Excluded patients compared with retained DM+HTN+CKD patients (hospitalisation cohort; `audit/excluded_vs_retained_characteristics.csv`):

| | Excluded | Retained DM+HTN+CKD |
|---|---|---|
| Median age (IQR) | 36 (23–49) | 65 (55–74) |
| Aged < 15 | 12.1% | 1.5% |
| Crude hospitalisation risk | 3.4% | 19.3% |

The excluded group's age distribution resembles that of patients in the other seven profiles (median 39), not that of DM+HTN+CKD. The mortality cohort is the same: median 37 vs 65, 0 deaths vs 3.8%.

## 4. Primary vs restricted models

| | Hospitalisation | Mortality |
|---|---|---|
| Formula, covariates, factor levels, coefficient structure, smooth classes and basis dimensions | identical to primary H2 (`parameterisation_checks.csv`) | identical to primary H0 |
| Convergence; covariance | converged; positive definite (condition no. 7.4 × 10⁵) | converged; positive definite (1.3 × 10⁵) |
| Warnings | "repeated 1-d smooths" only, as in primary H2 | none |
| Smooth EDF, primary → restricted | state 25.72 → 25.72; age 6.84 → 6.65; profile × age 32.33 → 31.44 | state 18.27 → 18.25; age 8.36 → 8.36 |
| k-index (p) | 0.892 (0.275 / 0.245) | 0.943 (0.495) |
| DM+HTN+CKD parametric coefficient | 0.646 → 1.389 (3.75 primary SEs) | 2.836 → 3.162 (1.59 SEs) |

Other profile coefficients move by ≤ 0.13 SEs. AIC and deviance explained are not comparable across the two samples.

**Monte Carlo error.** The error of the final 4,000-draw C intervals is ≤ 2.9% of interval width (batch means; `validation/monte_carlo_error_C_batch_means.csv`).

## 5. Changes in overall RRs

Sources: DQ Table 2, DQ Figure 2, `estimates/comparison_overall_ABC.csv`. The percentage changes are descriptive, with no interval:
- **target** = B vs A (change of standardisation target only);
- **refit** = C vs B (change of fitted model only);
- **overall** = C vs A.

| Profile | Hosp RR: A | Hosp RR: C | Target | Refit | Death RR: A | Death RR: C | Target | Refit |
|---|---|---|---|---|---|---|---|---|
| DM | 1.78 (1.60–1.99) | 1.78 (1.61–2.01) | +0.002% | +0.1% | 3.84 (2.92–5.08) | 3.87 (2.91–5.14) | 0.000% | +0.8% |
| HTN | 1.49 (1.37–1.63) | 1.49 (1.37–1.63) | +0.002% | +0.1% | 2.52 (2.13–2.97) | 2.55 (2.16–3.00) | 0.000% | +1.1% |
| CKD | 2.86 (2.45–3.40) | 2.87 (2.44–3.42) | +0.004% | +0.2% | 7.99 (4.56–14.02) | 8.04 (4.53–13.87) | −0.001% | +0.6% |
| DM+HTN | 2.05 (1.77–2.44) | 2.06 (1.75–2.47) | +0.002% | +0.4% | 5.04 (4.20–6.11) | 5.10 (4.21–6.15) | 0.000% | +1.2% |
| DM+CKD | 3.22 (2.10–5.13) | 3.28 (2.13–5.30) | +0.004% | +2.0% | 9.89 (3.64–24.87)† | 10.01 (3.87–25.70)† | −0.001% | +1.2% |
| HTN+CKD | 3.66 (2.82–4.86) | 3.70 (2.89–4.92) | +0.006% | +1.1% | 12.58 (8.24–19.49) | 12.75 (8.22–19.61) | −0.001% | +1.3% |
| **DM+HTN+CKD** | 2.86 (2.43–3.44) | **5.22 (4.07–6.89)** | +0.009% | **+82.6%** | 16.00 (10.80–23.20) | **21.73 (14.48–31.90)** | −0.001% | **+35.8%** |

† 4 deaths.

Relative to the B draw SD of log RR, the DM+HTN+CKD shift is 6.7 SD (hospitalisation) and 1.6 SD (mortality). Every other profile shifts by ≤ 0.13 SD.

## 6. Changes in absolute risks

Source: DQ Table 2, DQ Figure 3.

- **None:** unchanged; hospitalisation 2.96%, death 0.068%.
- **Other non-DM+HTN+CKD profiles:** change by ≤ 0.19 pp (hospitalisation) and ≤ 0.009 pp (death).
- **DM+HTN+CKD hospitalisation:** 8.47% (7.22–10.23) → **15.47% (12.06–20.40)**, +7.00 pp.
- **DM+HTN+CKD death:** 1.087% (0.756–1.583) → **1.473% (1.015–2.155)**, +0.386 pp.

## 7. Changes in within-count contrasts

Source: DQ Table 3, DQ Figure 4. None of the six pre-specified contrasts involves DM+HTN+CKD.

- **Hospitalisation:** all changes ≤ 0.17 pp. The largest is DM+CKD vs DM+HTN: 3.46 (−0.06 to 9.17) → 3.62 (−0.02 to 9.64).
- **Mortality:** all changes ≤ 0.006 pp.
- All signs are unchanged. Four of six 95% CIs exclude 0 in both A and C, for each outcome.

Contrast-RR intervals were computed from draw-level ratios. This corrects the collapsed intervals that `pm_contrasts()` produces in the primary pipeline; that issue is reported separately and was not modified.

## 8. Age-specific risks and support

Sources: DQ Table 4, DQ Figures 5 and 6, `audit/retention_by_age_group_and_profile.csv`. For profiles other than DM+HTN+CKD, age-specific risks change by ≤ 4.2% (relative). For DM+HTN+CKD:

| Outcome | Age | Events / N: A | Events / N: C | Risk, %: A | Risk, %: C | Support: A → C |
|---|---|---|---|---|---|---|
| Hosp. | 0–14 | 10 / 85 | 3 / 10 | 9.67 (6.09–15.33) | 22.16 (11.67–37.97) | adequate → **sparse** |
| Hosp. | 15–39 | 15 / 331 | 8 / 61 | 5.72 (4.07–8.11) | 14.26 (9.31–21.64) | adequate → **sparse** |
| Hosp. | 40–59 | 25 / 363 | 21 / 159 | 6.73 (5.10–8.94) | 12.24 (9.03–16.62) | adequate |
| Hosp. | 60–74 | 52 / 325 | 50 / 262 | 13.78 (11.15–17.15) | 17.10 (13.88–21.00) | adequate |
| Hosp. | ≥ 75 | 44 / 166 | 43 / 157 | 26.62 (21.51–32.36) | 28.02 (22.87–34.01) | adequate |
| Death | 0–59 | 3 / 963 | 3 / 260 | 0.52–1.22 | 0.72–1.69 | no events or sparse |
| Death | 60–74 | 8 / 383 | 8 / 305 | 1.57 (1.06–2.34) | 2.13 (1.43–3.16) | sparse |
| Death | ≥ 75 | 17 / 189 | 17 / 174 | 7.80 (5.53–10.85) | 10.13 (7.15–13.89) | adequate |

**Interpretation:**

- **Composition vs fitted risk.** The exclusion removes mostly young DM+HTN+CKD records, so the profile's observed age composition shifts strongly older. Standardised risks, however, are averaged over the whole cohort's age distribution, and that distribution is essentially unchanged (B ≈ A, |B − A| ≤ 0.001 pp in every age group). Age-specific A vs C differences therefore reflect the fitted model, not the standardisation population.
- **Hospitalisation (H2).** H2 lets each profile have its own age curve. Without the young all-"yes" records, the DM+HTN+CKD curve rises steeply below age 50 (DQ Figure 6), but the restricted cohort has only 11 hospitalisations among 71 patients under 40. The target places about half its weight on ages < 40, so much of the +7.0 pp overall change comes from age ranges with little outcome support. In the well-supported groups the changes are moderate: +3.3 pp at 60–74 and +1.4 pp at ≥ 75. Neither fit is directly observed at young ages. The primary young-age estimate is largely informed by the all-"yes" records; the restricted one rests on very few events and on smoothing.
- **Mortality (H0).** H0 has no profile-specific age curve, so the exclusion acts through a single profile effect. The 796 excluded records, with no deaths, pulled that effect down, and its increase applies proportionally at all ages. Deaths at ages < 60 are 3 in both cohorts, so mortality RRs at young ages are model-based extrapolations, not observed risks.
- **Unsupported cells** (no events, or < 10 events or non-events) are shown as open or "×" markers in DQ Figure 5 and flagged in DQ Table 4. They should not be read as observed risks.

## 9. Robust conclusions

Source: `estimates/robustness_metrics_ABC.csv`. Robustness was judged on direction, ordering and size relative to precision, not on CI overlap.

| Conclusion | Evidence |
|---|---|
| Severity risks differ between profiles | All 7 non-reference RRs have CIs above 1 in A, B and C. The same 4 of 6 within-count contrasts have CIs excluding 0 |
| CKD-containing profiles have higher risks than same-count non-CKD profiles | Holds for all 4 pairs in every model. The CKD-containing profile is higher in ≥ 97% of draws (hospitalisation) and ≥ 90% (mortality) |
| Within-count contrasts (relevance and direction) | Unchanged (≤ 0.17 pp) |
| DM+HTN+CKD has the highest mortality RR | Holds in all models; draw probability 0.66 (A) → 0.91 (C) |
| Estimates for the seven profiles other than DM+HTN+CKD | Unchanged for practical purposes, both relative and absolute |

## 10. Conclusions sensitive to the exclusion

- **Which profile has the highest hospitalisation RR.** HTN+CKD in A (draw probability 0.64); DM+HTN+CKD in C (0.92; HTN+CKD 0.03).
- **Size of the DM+HTN+CKD estimates.** Hospitalisation RR +83% and absolute risk +7.0 pp; mortality RR +36% and absolute risk +0.39 pp.
- **Shape of the DM+HTN+CKD hospitalisation age curve below age 50.** This is where support is weakest.

## 11. Measurement-error and selection limitations

- **Exclusion is not correction.** The rule removes the most extreme pattern only. Partial patterns remain (188 / 225 records with 5–6 "yes" fields), and misclassification in other directions cannot be assessed:
  - true DM+HTN+CKD patients recorded otherwise;
  - recorded conditions that are false but not part of the pattern.
- **Some excluded records may be genuine.** The analysis does not establish that every excluded record is wrong. It shows that, as a group, these records behave unlike older patients with DM+HTN+CKD.
- **Uncertain true profile.** If the excluded patients are misclassified, their true profile is unknown (probably mostly None). Excluding them treats their comorbidity data as missing, which would be ignorable only if exclusion is unrelated to outcome given the covariates. The rule does not use outcomes, but the excluded group has lower-than-expected outcome risk, so the restricted DM+HTN+CKD estimate is not guaranteed to be unbiased either.
- **Post hoc definition.** The rule was defined after inspecting the data. Its robustness to alternative definitions (for example ≥ 6 "yes" fields) was not examined.
- **Uncertainty not captured.** Between-model changes carry no joint uncertainty, and intervals reflect parametric model uncertainty only, not misclassification.
- **Sparse young-age data.** Young-age DM+HTN+CKD estimates in C rest on very few events (Section 8).

## 12. Implications for vaccine impact and benefit–risk modelling

- **Profiles other than DM+HTN+CKD.** Absolute risks and RRs are robust to this data-quality issue and can be used as estimated.
- **DM+HTN+CKD.** Treat the risk as uncertain, with at least the A–C range (hospitalisation 8.5–15.5%; death 1.09–1.47% overall). Prefer age-specific risks in well-supported age groups (≥ 60) to the cohort-standardised overall risk, which depends on extrapolation to young ages where the profile is rare.
- **Older target groups.** For programmes aimed at older adults, the relevant DM+HTN+CKD risks are hospitalisation 13.8–17.1% (60–74) and 26.6–28.0% (≥ 75), and death 7.8–10.1% (≥ 75). Both ranges come from adequately supported cells.
- **Direction of bias.** Primary DM+HTN+CKD estimates are probably conservative, so benefit–risk calculations that use them would tend to under-state benefit in this group.
- **Should the exclusion become a cleaning rule?** It is defined without outcomes and is supported by strong external evidence of a recording artefact (raw-data trace). Adopting it as a pre-specified cleaning rule in a revised primary analysis is therefore defensible. That choice should be made on data-quality grounds and documented as a protocol change, not because the restricted estimates look more plausible.

## 13. Manuscript-ready supplementary Methods

We performed a post hoc data-quality sensitivity analysis after identifying records in which all seven SINAN underlying-condition fields (diabetes, hypertension, chronic kidney disease, hepatopathy, haematological disease, peptic ulcer disease and autoimmune disease) were recorded as "yes". The pattern was present in the original surveillance files and concentrated in the DM + HTN + CKD profile. We excluded only these records; missing or unknown values were never treated as "yes", and no other criterion was applied.

We refitted the primary hospitalisation and mortality models without changing their formulas or covariates. We compared:

- the primary estimates;
- the primary models standardised to the restricted cohort, to isolate the change in standardisation target;
- the refitted models standardised to the same restricted cohort, to isolate the change in the fitted model.

Standardised risks, risk ratios, within-count risk differences and age-specific estimates were obtained by g-computation, with 95% CIs from 4,000 parametric coefficient draws. Differences between models are reported descriptively.

## 14. Manuscript-ready Results

Excluding 875 records with all seven underlying-condition fields recorded as "yes" removed 621 patients (21 hospitalisations) from the hospitalisation cohort and 796 patients (no deaths) from the mortality cohort. All excluded records belonged to the DM + HTN + CKD profile, about half of it. Excluded patients were much younger than the remaining DM + HTN + CKD patients (median age 36 vs 65 years).

- **Other seven profiles:** standardised RRs changed by at most 2%, absolute risks by at most 0.19 percentage points, and within-count risk differences by at most 0.17 percentage points.
- **DM + HTN + CKD hospitalisation:** RR rose from 2.86 (95% CI 2.43–3.44) to 5.22 (4.07–6.89), and standardised risk from 8.5% to 15.5%. The increase was concentrated at ages under 50, where outcome data were sparse; risks at ages 60–74 and ≥ 75 changed from 13.8% to 17.1% and from 26.6% to 28.0%.
- **DM + HTN + CKD mortality:** RR rose from 16.0 (10.8–23.2) to 21.7 (14.5–31.9).
- **Standardisation target:** changing the target alone altered no RR by more than 0.01%.

CKD-containing profiles retained higher risks than non-CKD profiles with the same number of conditions, and DM + HTN + CKD retained the highest mortality RR. The profile with the highest hospitalisation RR changed from HTN + CKD to DM + HTN + CKD.

## 15. Suggested Discussion limitations

About half of the records in the DM + HTN + CKD profile had every underlying-condition field recorded as "yes". These records were present in the source surveillance data. The patients were predominantly young and had few severe outcomes, which suggests form-completion errors rather than genuine multimorbidity. Excluding these records left the estimates for all other profiles unchanged but increased the estimated risks for DM + HTN + CKD. Our primary estimates for this profile are therefore likely to be conservative. Comparisons of which multimorbidity profile carries the highest hospitalisation risk should be interpreted with caution. Misclassification of comorbidity status in SINAN is not limited to this pattern, and cannot be fully addressed with the available data.

---

### Related issue (not changed here)

`pm_contrasts()` in `02_Script/primary_models_functions.R` reports within-count contrast-RR intervals equal to the point estimate, because `rr` is redefined inside `tibble()` before its quantiles are taken. RD intervals, which Figure 3 uses, are unaffected. This analysis uses `nc_contrasts()`, which computes the intervals from draw-level ratios. The primary function should be corrected separately.

### Files

See `README.md`. Main deliverables:

- **Figures:** `figures/DQ_Figure1`–`6` (PDF, SVG, PNG).
- **Tables:** `tables/DQ_Table1`–`5` (CSV, XLSX, DOCX).
- **Verification:** `validation/verification_checks.csv`.
