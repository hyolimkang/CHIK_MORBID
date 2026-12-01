# Checkpoint 2: v3 models, g-computation and sensitivity analyses

**Status: approved 2026-12-01.** Decisions:
- the v3 primary models are retained: H2 on the age scale; H0 on log(1 + age), 84-day endpoint;
- log-age H2 and the ≥ 40-year results are kept as supplementary;
- ≥ 60-year standardisation is deferred.

The report below is as presented for approval. Phases 5–7 have since been completed; see `CHECKPOINT_3_REPORT.md`.

**Validation**

| Script | Checks passed |
|---|---|
| 90 | 32 |
| 91 | 46 |
| 92 | 19 |
| 93 | 27 |
| 94 | 28 |
| 95 | 23 |
| 96 | 17 |
| **Total** | **192 / 192** |
| Regression tests | 15 / 15 |

Logs are in `logs/`. All paths below are relative to `03_Output/primary_analysis_v3_84d_age1plus_noall7/`.

**Population:** the v3 primary population, aged ≥ 1 year and without the all-seven pattern (Scenario D).

| Outcome | Cases | Events |
|---|---|---|
| Hospitalisation | 769,108 | 24,134 |
| Death within 84 days | 975,439 | 992 |

---

## 1. Model specifications and diagnostics (Phase 2; script 93)

| | Hospitalisation (primary) | Mortality (primary) |
|---|---|---|
| Model | H2: profile + sex + year + s(state, re) + s(age, k = 10) + s(age, profile, fs, k = 10, m = 1) | H0: profile + sex + year + s(state, re) + s(log(1 + age), k = 10); no age × profile term |
| Converged; unexpected warnings | yes; 0 | yes; 0 |
| Benign warnings | no OpenMP in this R build; repeated 1-d smooths (by design) | no OpenMP |
| Covariance | positive definite (condition 2.9 × 10⁵) | positive definite (7.1 × 10⁴) |
| EDF: common age smooth / profile deviations | 7.9 / 19.3 | 7.6 |
| k-check (age) | k-index 0.90, p = 0.43 / 0.53 | k-index 0.93, **p = 0.005** (k = 20 checked in §8) |
| Calibration, six age groups (O/E) | 0.99–1.01 (χ² p = 0.96) | 0.92–1.02 (p = 0.99) |
| Calibration, profile × age cells | p = 0.998 | p = 0.56 |
| Calibration, fine age bands | **χ² 36.6 / 11 df, p = 0.0001**: age 1 O/E 1.22; ages 3–4 0.89–0.92 | p ≈ 1 |
| 4,000 coefficient draws | seed 9301 | seed 9302 |

**Identical-cohort comparators**

| Comparator | ΔAIC vs primary | Fine-band calibration |
|---|---|---|
| Mortality on age (years) | +7.8 | age 1 O/E 3.2 |
| H2 on log(1 + age) | **−44.9** | p ≈ 1 |

**Smooths and extrapolation** (`diagnostics/figures/SF_v3_Age_Curves_Extrapolation`, `SF_v3_Model_Smooths`)
- The H2 profile deviations are small: within about ±0.2 log-odds.
- Where a rare profile has no data, mostly below 5–15 years, its curve follows the steep common childhood smooth plus a constant offset. For example, predicted hospitalisation for DM+HTN+CKD is 45% at 1–4 years and 26% at 5–14 years.
- Among non-reference profiles, **the youngest recorded 84-day deaths** are at 50 years for DM+HTN+CKD and 78 for DM+CKD.

**Decision on H2.** The hospitalisation H2 specification was retained. The misfit is confined to single years within 1–4. It cancels within the reported 1–4 group, and every reporting group is calibrated within 1%. H2 on log(1 + age) changes the overall RRs by ≤ 3.4% (§8).

**Decision requested:** keep H2 on age (years), or switch hospitalisation to log(1 + age)? The switch would align the age scale of the two outcomes and has better AIC and fine-band calibration. **My recommendation is to keep H2** as instructed and report log-age H2 as a sensitivity analysis. A switch is a substantive change and needs your approval.

## 2. Overall marginal estimates (Phase 3; script 94)

95% CIs from 4,000 shared draws. `estimates/overall_marginal_*`.

| Profile | Hosp risk % | Hosp RR | Hosp RD pp | Death risk % | Death RR | Death RD pp |
|---|---|---|---|---|---|---|
| None | 2.82 (2.79–2.87) | 1 | 0 | 0.062 (0.058–0.070) | 1 | 0 |
| DM | 5.33 (4.80–5.97) | 1.89 (1.70–2.11) | 2.51 | 0.251 (0.195–0.337) | 4.05 (3.03–5.39) | 0.189 |
| HTN | 4.63 (4.25–5.09) | 1.64 (1.50–1.80) | 1.80 | 0.167 (0.147–0.196) | 2.69 (2.24–3.18) | 0.105 |
| CKD | 8.43 (7.09–9.99) | 2.98 (2.50–3.54) | 5.60 | 0.548 (0.316–0.968) | 8.82 (4.88–15.33) | 0.486 |
| DM + HTN | 6.37 (5.45–7.56) | 2.25 (1.92–2.67) | 3.54 | 0.329 (0.285–0.394) | 5.29 (4.38–6.38) | 0.267 |
| DM + CKD | 10.85 (7.31–15.98) | 3.84 (2.58–5.68) | 8.02 | 0.656 (0.243–1.705) | 10.55 (3.78–26.79) | 0.594 |
| HTN + CKD | 11.98 (9.57–15.27) | 4.24 (3.39–5.40) | 9.16 | 0.852 (0.565–1.333) | 13.72 (8.76–21.25) | 0.790 |
| **DM + HTN + CKD** | **16.17 (12.79–20.27)** | **5.72 (4.53–7.20)** | **13.35** | **1.374 (0.954–2.033)** | **22.12 (14.86–32.38)** | **1.312** |

**DM+HTN+CKD ranking:** it has the highest point RR for both outcomes. In the draws it ranks highest with probability 0.93 for hospitalisation and 0.87 for death.

**Validation:**
- overall = weighted age-specific, at the point estimate and every draw (< 1e-12);
- RR = ratio and RD = difference, exactly;
- every CI equals the paired-draw quantiles (recomputed independently);
- individual-level standardisation is identical;
- draw 1 uses the same coefficient vector for every profile;
- all probabilities are valid.

## 3. Age-specific estimates (six groups)

`estimates/age_specific_marginal_estimates.csv`

Under the established display rule, 32 hospitalisation cells and 17 mortality cells are displayed. Selected values (* = not displayed under the rule; retained in the supplement):

| | 1–4 | 5–14 | 15–39 | 40–59 | 60–74 | ≥ 75 |
|---|---|---|---|---|---|---|
| Hospitalisation, None | 12.3% | 5.5% | 2.4% | 2.0% | 2.5% | 4.9% |
| Hospitalisation, DM+HTN+CKD (v2 → v3) | 12.9 → 45.4%* | 8.6 → 25.6%* | 5.7 → 14.8%* | 6.7 → 12.0% | 13.8 → 16.3% | 26.6 → 29.0% |
| Death, None | 0.09% | 0.03% | 0.03% | 0.04% | 0.09% | 0.50% |
| Death, DM+HTN+CKD (v2 → v3) | 1.45 → 2.12%* | 0.55 → 0.79%* | 0.52 → 0.74%* | 0.61 → 0.86%* | 1.55 → 2.11%* | 7.45 → 9.72% |

**Mortality:** the H0 model has no profile × age interaction. Every mortality age group therefore moves by the same factor, about 1.35.

## 4. Within-count contrasts

`estimates/within_count_marginal_RDs.csv`; `comparison_v2_v3_within_count.csv`

| Contrast | Hosp RD pp (95% CI) | Simultaneous | Death RD pp (95% CI) | Simultaneous |
|---|---|---|---|---|
| DM vs HTN | 0.70 (0.05 to 1.44) | −0.16 to 1.68 | 0.085 (0.019 to 0.165) | **0.0002** to 0.198 |
| CKD vs HTN | 3.80 (2.39 to 5.36) | 1.99 to 5.98 | 0.381 (0.141 to 0.797) | 0.090 to 1.041 |
| CKD vs DM | 3.10 (1.64 to 4.75) | 1.21 to 5.42 | 0.297 (0.039 to 0.710) | −0.024 to 0.969 |
| DM+CKD vs DM+HTN | 4.48 (**0.77** to 9.76) | −0.27 to 11.73 | 0.327 (−0.095 to 1.361) | −0.175 to 2.008 |
| HTN+CKD vs DM+HTN | 5.62 (2.97 to 9.07) | 2.18 to 10.51 | 0.524 (0.225 to 0.998) | 0.154 to 1.194 |
| HTN+CKD vs DM+CKD | 1.14 (−4.29 to 5.80) | −6.41 to 7.41 | 0.197 (−0.876 to 0.830) | −1.518 to 1.076 |

**Contrast RRs** have valid, non-degenerate intervals. For example, mortality DM vs HTN is 1.51 (1.11–2.01).

**Changes in inference from v2. Do not carry v2 statements forward.**
1. **Hospitalisation DM+CKD vs DM+HTN** is now pointwise-positive (v2: −0.06 to 9.17). This rests on DM+CKD, with 27 events.
2. **Mortality DM vs HTN:** the simultaneous lower limit is now +0.0002 pp (v2: −0.0010). This is within Monte Carlo error (§10), so **no multiplicity-adjusted difference should be claimed**.

## 5. Support of the g-computation target

`estimates/support_decomposition_*`, `supplementary_age40plus_*`

The full v3 population remains the primary target; no age group is omitted.

**Share of each overall marginal risk from age × profile cells without adequate support** (adequate = ≥ 10 events and ≥ 10 non-events):

| Profile | Hospitalisation | Death |
|---|---|---|
| DM, HTN, CKD | 6–7% | 7% (HTN) to 67% (CKD; 42% from cells with no deaths) |
| DM+HTN | 23% | 28% |
| DM+CKD | **100%** | **100%** (65% from cells with no deaths) |
| HTN+CKD | 19% | 68% |
| **DM+HTN+CKD** | **55%** | **70%** (29% from cells with no deaths) |

**Supplementary target, ages ≥ 40** (same models and draws):
- hospitalisation RRs change by −7% to +10% (DM+HTN+CKD 5.72 → 6.09);
- mortality RRs change by ≤ 2.5% (DM+HTN+CKD 22.1 → 21.6).

Because the models smooth across age, the overall estimates are not driven by the sparse young cells alone. The rare-profile age-specific estimates at young ages are, however, model extrapolations.

## 6. The 2 × 2 population / exclusion comparison (script 95)

**Models used in each scenario**
- **A:** the v2 models and draws, verified row by row against the A cohorts. A_TA reproduces the v2 published estimates exactly.
- **C:** the v2 infant-exclusion models, verified the same way. The first 1,000 draws reproduce v2 exactly; 3,000 new draws were added.
- **B:** refitted.
- **D:** the v3 primary.

**DM+HTN+CKD overall RR (95% CI)**

| Scenario | Own cohort | Common v3 target (D) | P(highest RR) |
|---|---|---|---|
| A: all ages, all-seven retained (v2) | 2.86 (2.43–3.44) / 15.74 (10.69–23.05) | 2.98 / 15.77 | 0.03 / 0.62 |
| B: all ages, all-seven excluded | 5.22 (4.04–6.90) / 21.42 (14.40–31.27) | 5.43 / 21.49 | 0.92 / 0.89 |
| C: ≥ 1 year, all-seven retained | 3.07 (2.58–3.73) / 16.64 (11.37–24.37) | 3.07 / 16.64 | 0.00 / 0.63 |
| **D: ≥ 1 year, all-seven excluded (v3)** | **5.72 (4.53–7.20) / 22.12 (14.86–32.38)** | same | **0.93 / 0.87** |

In each cell: hospitalisation / death. Under A and C, the top-ranked hospitalisation profile is HTN+CKD (P = 0.64).

**Decomposition of the RR change from A (own target) to D**

`sensitivity/scenario_2x2_RR_decomposition.csv`

| | Target change (A_TA → A_TD) | Refit without infants (→ C_TD) | Refit without all-seven (→ D_TD) | Total |
|---|---|---|---|---|
| Hospitalisation, DM+HTN+CKD | +4.2% | +3.0% | **+86.5%** | +100% |
| Hospitalisation, other profiles | +3.2 to +4.2% | +0.4 to +10.6% | +0.2 to +4.2% | +4 to +19% |
| Death, DM+HTN+CKD | +0.2% | +5.5% | **+32.9%** | +40.5% |
| Death, other profiles | ≤ 0.2% | +3.8 to +6.9% | +0.6 to +1.2% | +5 to +8% |

**Which age strata drive the DM+HTN+CKD increase (C_TD → D_TD)**

`sensitivity/triple_profile_change_by_age_*`

**Hospitalisation:** 70% of the 7.5-percentage-point rise in the overall risk comes from strata without adequate support:

| Age | Risk, C → D | Events / cases in D | Share of the rise |
|---|---|---|---|
| 15–39 | 6.0 → 14.8% | 8 / 61 | 47% |
| 5–14 | 9.7 → 25.6% | 3 / 7 | 18% |
| 1–4 | 21.7 → 45.4% | 0 / 2 | 5% |

In the adequately supported strata the rise is moderate:

| Age | Risk, C → D |
|---|---|
| 40–59 | 6.7 → 12.0% |
| 60–74 | 12.9 → 16.3% |
| ≥ 75 | 26.3 → 29.0% |

**Mortality:** the increase is proportional across ages, because the profile effect is common to all ages. It is estimated from deaths at ≥ 50 years. All 786 removed records had no deaths, and they were mainly young.

**Interpretation**
- **Mortality:** the increase in DM+HTN+CKD reflects removing records whose recorded triple profile did not carry the profile's mortality.
- **Hospitalisation:** the increase in the overall RR depends substantially on extrapolation into young, poorly supported strata. In well-supported older strata the estimates rise by 10–80%, not by 100%.

## 7. All-fourteen-positive exclusion within D (script 96)

**Records removed**
- **Additionally removed:** 247 hospitalisation records (8 events) and 719 mortality records (0 deaths).
- **Already excluded by the primary restrictions:** 86 eligible records (82 all-seven-positive and 4 infants).

**Effect, compared with the primary model on the same target:**
- RRs change by ≤ 0.42% (largest: hospitalisation DM+HTN+CKD 5.72 → 5.75);
- rankings and contrasts are unchanged.

**Retained as a sensitivity analysis.**

## 8. Endpoint and specification sensitivities (v3 population; script 95)

`sensitivity/sensitivity_summary.csv`

| Model | Max \|ΔRR\| (profile) | DM+HTN+CKD RR | P(top) | ΔAIC |
|---|---|---|---|---|
| Mortality: unrestricted endpoint (975,440 / 1,009) | 3.1% (HTN+CKD) | 22.28 | 0.89 | — |
| Mortality: identical cohort, unrestricted endpoint (1,008 deaths) | 3.1% | 22.30 | 0.91 | — |
| Mortality: age (years) | 0.7% | 22.09 | 0.88 | +7.8 |
| Mortality: log-age k = 20 | 0.5% | 22.03 | 0.87 | +0.7 |
| Mortality: common smooth + profile deviations | **21.8% (DM+HTN)** | 22.92 | 0.76 | −3.3 |
| Mortality: profile-specific smooths | **49.4% (DM+HTN)** | 22.70 | 0.50 | +3.0 |
| Hospitalisation: H2 on log(1 + age) | 3.4% | 5.58 | 0.91 | **−44.9** |
| Hospitalisation: H0 (no profile deviations) | 11.7% (HTN+CKD) | 5.92 | 0.97 | +80.6 |
| Hospitalisation: H2, k = 5 / k = 15 | ≤ 0.6% | 5.72 / 5.73 | 0.93 / 0.94 | +8.4 / −27.8 |
| Hospitalisation: deviation smoothing × ¼ / × 4 | 4.9% / 6.2% | 5.58 / 5.83 | 0.90 / 0.95 | −4.7 / +8.5 |
| Hospitalisation: ≥ 15 years (vs primary on the same target) | 8.2% | 6.24 | 0.91 | — |
| Hospitalisation: state-years with ≥ 70% recording (503,092) | 11.7% (DM+HTN+CKD) | 5.06 | 0.75 | — |

**Not repeated:**
- the one-day-code exclusion (no infants remain); the v2 result is kept as data-quality evidence;
- the 168-day endpoint (not performed).

## 9. Non-core adjustment (script 96)

**Recording.** Recording of the four non-core conditions is essentially complete in the v3 cohorts:
- only 14 hospitalisation records and 13 mortality records are unknown;
- complete-case samples: 769,094 (hospitalisation) and 975,426 (mortality);
- the complete-case selection changes RRs by < 0.01%.

**Effect of adjustment (Model B vs Model A, same complete-case target)**

| Profile | Hospitalisation | Death |
|---|---|---|
| DM / HTN / DM+HTN | −2 to −5% | −2 to −4% |
| CKD | −12% | −15% |
| DM+CKD | −34% | −27% |
| HTN+CKD | −18% | −9% |
| **DM+HTN+CKD** | **−24% (5.72 → 4.35)** | **−15% (22.1 → 18.8)** |

**Model B conditional odds ratios**

| Condition | Hospitalisation | Death |
|---|---|---|
| Hepatopathy | 1.71 | 3.17 |
| Haematological disease | 1.74 | 1.14 |
| Autoimmune disease | 2.30 | 3.04 |
| Peptic ulcer disease | 0.85 | **0.31** (0.13–0.74) |

The non-core fields are co-recorded with CKD profiles. The implausibly protective peptic-ulcer association suggests residual recording artefacts.

**Interpretation:** this is not definitive evidence of confounding. All CKD-containing RRs remain well above the non-CKD profiles. The magnitudes agree with the historical artefact-free exploratory adjustment (−9.8% to −31.5% for hospitalisation; −9.0% to −25.2% for mortality).

## 10. Monte Carlo assessment (script 96)

Compared with the 4,000-draw limits, the 20,000-draw limits move by:
- ≤ 2.4% of CI width for overall RRs and RDs;
- ≤ 5.4% (pointwise) and ≤ 4.3% (simultaneous) for within-count contrasts.

No pointwise or simultaneous inference changes between 4,000 and 20,000 draws.

The order-statistic Monte Carlo ranges **span the null** for two simultaneous limits:
- mortality DM vs HTN (lower: +0.0002 pp with 4,000 draws, +0.0004 pp with 20,000);
- hospitalisation DM+CKD vs DM+HTN (lower: −0.27 pp).

Both are reported without a multiplicity-adjusted claim. Bonferroni tail limits for sparse contrasts have Monte Carlo ranges of 10–29% of the interval width.

4,000 draws are retained (`sensitivity/monte_carlo/`).

## 11. Original vs v2 vs v3 overall RRs

`estimates/comparison_original_v2_v3_*`

| Profile | Hospitalisation: original = v2 → v3 | Death: original → v2 → v3 |
|---|---|---|
| DM | 1.78 → 1.89 (+6%) | 3.84 → 3.81 → 4.05 (+6%) |
| HTN | 1.49 → 1.64 (+10%) | 2.52 → 2.55 → 2.69 (+5%) |
| CKD | 2.86 → 2.98 (+4%) | 7.99 → 8.20 → 8.82 (+8%) |
| DM+HTN | 2.05 → 2.25 (+10%) | 5.04 → 5.03 → 5.29 (+5%) |
| DM+CKD | 3.22 → 3.84 (+19%) | 9.89 → 9.90 → 10.55 (+7%) |
| HTN+CKD | 3.66 → 4.24 (+16%) | 12.58 → 13.03 → 13.72 (+5%) |
| **DM+HTN+CKD** | **2.86 → 5.72 (+100%)** | **16.00 → 15.74 → 22.12 (+41%)** |

The percentage in each cell is the change from v2 to v3.

## 12. Conclusions: robust vs sensitive

**Robust across all 48 estimate sets** (primary, 2 × 2, endpoint and specification, all-fourteen, non-core):
- every non-reference profile has higher marginal risk than None, with all RR CIs excluding 1;
- profiles containing CKD have higher point risks than profiles without CKD with the same number of conditions: CKD > DM and HTN; DM+CKD and HTN+CKD > DM+HTN.

**Robust except under the mortality age × profile interaction models:** CKD vs HTN and HTN+CKD vs DM+HTN are positive for both outcomes under pointwise and simultaneous intervals. In the interaction models they lose simultaneous significance, and HTN+CKD vs DM+HTN is not pointwise-positive with profile-specific smooths.

**Primary analysis:** relative associations are larger for death than for hospitalisation.

**Little change** from the mortality endpoint (84-day vs unrestricted), the mortality age scale and basis dimension, the all-fourteen exclusion and Monte Carlo error.

**Sensitive or model-dependent:**
1. **Magnitude of DM+HTN+CKD.**
   - It is driven by the all-seven exclusion (+86% for hospitalisation, +33% for death).
   - For hospitalisation, 70% of the increase arises in young, poorly supported strata.
   - Non-core adjustment lowers it by 15–24%.
   - Restricting to state-years with good hospitalisation recording lowers it by 12%.
   - **Larger is not necessarily more accurate.** The defensible statements are that DM+HTN+CKD is among the highest-risk profiles, and that its magnitude depends on data-quality handling and modelling.
2. **Ranking of DM+HTN+CKD as the highest-risk profile.**
   - It holds in v3 (P = 0.93 for hospitalisation, 0.87 for death) and in every v3 sensitivity analysis.
   - The probability falls to 0.50 for mortality under profile-specific smooths.
   - For hospitalisation the ranking reverses when all-seven records are retained (A and C: HTN+CKD).
   - Rank-based statements should be avoided or explicitly qualified.
3. **Mortality multimorbidity magnitudes under age × profile interaction.**
   - RRs change by up to 49% (DM+HTN).
   - AIC is mixed (−3.3 and +3.0).
   - As in v2, the ordering is stable but magnitudes are model-dependent.
4. **Sparse profiles** (DM+CKD: 27 hospitalisations, 4 deaths): imprecise and 100% model-supported. The new pointwise-positive DM+CKD vs DM+HTN hospitalisation contrast should not be emphasised.
5. **Mortality DM vs HTN:** the pointwise difference is positive. The simultaneous lower limit is within Monte Carlo error of 0, so no multiplicity-adjusted claim.
6. **Other profiles' RRs increased by 4–19% (hospitalisation) and 5–8% (death),** mainly because removing infants lowers the None-profile risk.

## 13. Decisions requested

1. **Approve Checkpoint 2**, and with it the primary specifications as fitted. Hospitalisation H2 stays on the age scale.
   - **Alternative:** switch the hospitalisation model to log(1 + age). This is a substantive change; overall RRs change by ≤ 3.4% (§1, §8).
2. **Supplement:** include the ≥ 40-year target and the support decomposition (§5), recommended for the DM+HTN+CKD interpretation.
3. **Manuscript framing of DM+HTN+CKD.** Report it as the highest point estimate, with magnitude sensitive to recording quality and extrapolation, and without a firm ranking claim. The Phase 6 summary will use this framing unless you prefer otherwise.

## 14. Files (this checkpoint)

| Path | Content |
|---|---|
| `models/` | Fitted primary and comparator GAMs (git-ignored); `model_provenance_93.csv` |
| `estimates/` | Overall, age-specific and within-count estimates; coefficient draws; support decomposition; ≥ 40 target; rankings; original / v2 / v3 comparisons |
| `diagnostics/` | Diagnostics, calibration, smooths, extrapolation; three diagnostic figures |
| `sensitivity/` | 2 × 2 (overall, decomposition, age-specific, triple-profile drivers, rankings, contrasts, registry); endpoint and specification sensitivities; all-fourteen; non-core; `monte_carlo/` |
| `validation/` | Per-script checks; session information |

**Files never committed:**
- standardised-draw files (`*_draws.rds`);
- model objects;
- record-level flags.

**New code:** `02_Script/93_v3_fit_diagnostics.R`, `94_v3_gcomputation.R`, `95_v3_sensitivity_population_models.R`, `96_v3_sensitivity_all14_noncore_mc.R`; additions to `v3_functions.R`.
