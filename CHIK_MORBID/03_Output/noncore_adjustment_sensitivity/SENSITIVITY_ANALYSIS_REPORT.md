# Sensitivity analysis: adjustment for four additional underlying conditions

**Scope:** supplementary sensitivity analysis of the harmonised primary models (hospitalisation H2, mortality H0). The primary models and their outputs are not modified.

**Scripts:** `02_Script/66`–`69`, run on 2026-11-11 with R 4.3.3 and mgcv 1.9.1.

**Data:** `01_Data/chik_sinan_individual_2015_2025.rds`. The md5 is recorded in `validation/model_provenance_noncore.csv`.

**Verification:** 91 / 91 required checks passed (`validation/verification_checks.csv`).

Every number in this report is taken from the output files named alongside it.

---

## Summary

1. **Recording is essentially complete.** In the core-3 eligible cohort, the four additional conditions are recorded as yes or no for 1,074,782 of 1,074,796 patients (99.9987%). Restricting to complete cases removes:
   - 14 of 776,072 patients and 1 of 25,363 hospitalisations;
   - 13 of 983,947 patients and none of the 1,050 deaths.
2. **The selection effect is negligible.** No profile RR changes by more than 0.014% between the primary model and Model A.
3. **Adjusting for the four conditions (Model B vs Model A)** leaves the mortality results essentially unchanged. For hospitalisation, the CKD-containing profiles fall:

   | Profile | RR, Model A | RR, Model B | Change |
   |---|---|---|---|
   | DM+HTN+CKD | 2.86 | 1.55 | −45.8% |
   | DM+CKD | 3.22 | 2.35 | −26.9% |
   | HTN+CKD | 3.66 | 3.18 | −13.3% |

4. **The adjustment is not a clean confounding adjustment.** The audit found a recording artefact. About half of DM+HTN+CKD patients (48.9% in the hospitalisation cohort, 51.9% in the mortality cohort) have **all seven** SINAN comorbidity fields recorded as "yes":
   - median age 36–37 years, compared with 65 for the rest of the profile;
   - 11–12% aged under 15;
   - none of the 796 such patients in the mortality cohort died.

   This pattern accounts for most of the recorded prevalence of the four conditions in CKD-containing profiles. It also produces implausible covariate estimates, for example peptic ulcer disease OR 0.09 for death. Model B's large hospitalisation shifts are therefore driven mainly by this artefact rather than by genuine comorbidity.
5. **The exploratory refit points the other way.** This was post hoc and excluded the artefact records. Refitting the primary specification gave a *higher* DM+HTN+CKD RR on the same target:
   - hospitalisation 5.23 (4.00–6.90) vs 2.86;
   - death 21.74 (14.91–31.04) vs 16.00.

   The artefact dilutes the primary DM+HTN+CKD estimates. With the artefact removed, adjustment for the four conditions still lowers the CKD-containing RRs moderately (−9.8% to −31.5% for hospitalisation; −9.0% to −25.2% for mortality). All of them stay well above the reference and above the non-CKD profiles.
6. **Findings that hold under every specification:**
   - risks differ between specific profiles;
   - CKD-containing profiles have higher risks than non-CKD profiles with the same number of conditions;
   - all six within-count contrasts keep their direction;
   - DM+HTN+CKD has the highest point-estimated mortality RR.
7. **Finding that does not hold:** "HTN+CKD has the highest hospitalisation RR" holds in the primary model, Model A and Model B. It does not hold once the artefact records are excluded; DM+HTN+CKD is then highest in 86% of draws. This ranking depends on the recording artefact and should not be stated as a finding.

**Recommendation:**
- Keep the primary estimates as the main results; additional adjustment does not overturn any qualitative finding.
- Revise the wording on profile rankings.
- Report the all-"yes" recording pattern as a data-quality limitation that probably biases the DM+HTN+CKD estimates downwards.
- Consider a pre-specified data-quality sensitivity analysis for that pattern (Section 10).

---

## 1. Scientific question and rationale

The primary analysis estimates covariate-standardised risks of hospitalisation and chikungunya-attributed death for eight mutually exclusive profiles of diabetes (DM), hypertension (HTN) and chronic kidney disease (CKD). Four further conditions are recorded on the same SINAN form:

- hepatopathy;
- haematological disease;
- peptic ulcer disease;
- autoimmune disease.

They may be more common in some core profiles and may independently raise severity risk. If so, part of the profile associations could reflect these conditions. This analysis asks three questions:

- (i) How often are these conditions recorded, and how complete is the recording, by profile?
- (ii) Do the standardised risks, RRs and within-count risk differences change when they are adjusted for?
- (iii) Are the main findings sensitive to this adjustment, to complete-case selection, or to sparse events?

The results describe covariate-standardised associations. They are not interpreted as effects of intervening on profile membership, and adjustment for recorded conditions is not assumed to remove all confounding.

## 2. Prevalence and recording completeness of the four conditions

Sources: `audit/A_*`, `audit/B_*`, Table S1, Figure S1.

**Recording.** "Recorded" means "yes" or "no". Unknown (SINAN code 9) and blank are counted separately and never treated as absence. In the core-3 eligible cohort (N = 1,074,796):

| Condition | Unknown, n | Blank, n | Prevalence among recorded |
|---|---|---|---|
| Hepatopathy | 1 | 0 | 0.49% |
| Haematological disease | 1 | 0 | 0.46% |
| Peptic ulcer disease | 2 | 0 | 0.54% |
| Autoimmune disease | 11 | 0 | 0.61% |

- 14 patients (0.0013%) have at least one condition unrecorded.
- Completeness of all four fields is at least 99.94% in every age group, calendar year, state, and hospitalisation or mortality stratum of the analytic cohorts (lowest: one state in the hospitalisation cohort, 99.949%).

**Recording comes as a block.** Among confirmed 2017+ cases with valid age and sex:

- **99.999%** of those with DM, HTN and CKD all recorded also have all four additional fields recorded;
- only **4.5%** of the 198 cases missing a core field do.

Recording is therefore a property of the whole comorbidity block. The primary eligibility rule (DM, HTN and CKD recorded) already selects cases whose block was completed.

**Distribution across profiles.** In the hospitalisation cohort, the recorded prevalence of each condition is:

| Group | Prevalence per condition | Any of the four |
|---|---|---|
| None | 0.26–0.44% | 1.2% |
| DM/HTN profiles without CKD | 0.96–1.11% | 3.8% |
| CKD-containing profiles | 22.8–25.2% | 33.9% |

The mortality cohort is almost identical. The near-equal ~25% prevalence of four unrelated conditions in CKD-containing profiles prompted audit section D.

**All-"yes" recording pattern** (`audit/D_*`, Table S5). Records with all four additional conditions = "yes" number 694 in the hospitalisation cohort and 893 in the mortality cohort. Under independence of the four fields, fewer than one would be expected. They are concentrated in DM+HTN+CKD, where they mean all seven comorbidity fields are "yes":

| | Hospitalisation | Mortality |
|---|---|---|
| DM+HTN+CKD patients with pattern | 621 / 1,270 (48.9%) | 796 / 1,535 (51.9%) |
| Median age: pattern vs rest | 36 vs 65 | 37 vs 65 |
| Aged < 15: pattern vs rest | 12.1% vs 1.5% | 10.9% vs 1.4% |
| Crude risk: pattern vs rest | 3.38% (21 events) vs 19.26% | 0.00% (0 deaths) vs 3.79% |

Smaller numbers occur in other CKD-containing profiles. In the mortality cohort: CKD 36 patients, DM+CKD 25, HTN+CKD 25, none of whom died. The pattern appears in every calendar year and in many states (`audit/D_all_seven_yes_DM_HTN_CKD_by_year_and_state.csv`). Young age, infant cases and absent deaths make genuine seven-fold multimorbidity implausible. This is most consistent with a form-completion artefact: all comorbidity boxes marked "yes".

**Origin: present in the raw SINAN files** (script 70; `raw_trace/ALL_YES_RAW_TRACE_REPORT.md`).
- All 2,362,820 cleaned records were matched to their raw source lines. The seven comorbidity codes agree with the documented recode in every record.
- The 1,540 all-seven-"yes" records in the cleaned data (875 of them in the core-3 eligible cohort) are exactly the records coded `1` in all seven raw fields. Loading and cleaning introduced none of them.
- Across all records the pattern:
  - occurs in every source file with comorbidity fields (2017–2025: 0.06–0.12% of recorded records);
  - occurs in all 27 states;
  - is roughly flat by age, including 21 infants;
  - is reported by 965 notifying units.

**Association with outcomes** (complete cases, crude; `audit/C_crude_outcome_risk_by_noncore_status.csv`):

| Condition | Crude RR, hospitalisation (yes vs no) | Crude RR, death (yes vs no) |
|---|---|---|
| Hepatopathy | 2.43 | 6.57 |
| Haematological disease | 2.33 | 3.00 |
| Peptic ulcer disease | 1.43 | 1.09 |
| Autoimmune disease | 2.28 | 4.30 |

The four conditions are therefore associated with both profile and outcome, which is the precondition for confounding. Their profile association, however, is dominated by the artefact.

## 3. Complete-case retention and potential selection effects

Sources: `audit/C_*`, Table S4.

| | Hospitalisation | Mortality |
|---|---|---|
| Original cohort | 776,072 / 25,363 events | 983,947 / 1,050 deaths |
| Complete cases | 776,058 / 25,362 | 983,934 / 1,050 |
| Retained | 99.9982% of patients; 99.996% of events | 99.9987% of patients; 100% of events |
| Lowest profile retention | 99.984% (DM+HTN) | 99.987% (DM) |

- Every CKD-containing profile retained 100% of patients and events.
- Retained and excluded patients are compared descriptively in `audit/C_retained_vs_excluded_composition.csv`. With 13–14 excluded patients these differences are not interpretable.
- DM+CKD in the mortality analysis has 4 deaths. This is flagged as sparse (fewer than 10 events), not as a formal validity threshold.

Complete-case restriction cannot materially select the population, so the complete-case comparison is informative.

**Missing data.**
- **No multiple imputation.** Only 14 / 13 patients have an unrecorded value, so imputation would change at most 14 covariate values, and `mice` is not installed.
- **Unknown not treated as "no".** Unrecorded values were never recoded as absence.
- **Bounding analysis instead.** Model B was refitted on the full cohort with the unrecorded values set to "no", "yes", or outcome-dependent extremes. No RR changed by more than 0.49% (`estimates/bounding_unrecorded_noncore_values.csv`).
- **No unknown-category model.** With 11–14 "unknown" values and at most one event among them, such a model would be degenerate.

## 4. Model specifications

| | Model A | Model B |
|---|---|---|
| Sample | Complete cases (all four conditions recorded) | Identical patients (verified row by row) |
| Hospitalisation | `y ~ core_profile + sex + year + s(uf_residence, bs='re') + s(age_years, k=10, bs='ts') + s(age_years, core_profile, bs='fs', k=10, m=1)` | Model A `+ hepatopathy + hematologic + peptic_ulcer + autoimmune` |
| Mortality | `y ~ core_profile + sex + year + s(uf_residence, bs='re') + s(age_years, k=10, bs='ts')` | Model A `+ hepatopathy + hematologic + peptic_ulcer + autoimmune` |
| Fitting | `mgcv::bam`, binomial–logit, fREML, `discrete = TRUE` | Same |
| Standardisation target | Complete cases: exact age × sex × year × state × four conditions (frequency-weighted g-computation) | **Same target** (identical md5 digest) |
| Uncertainty | 4,000 draws from `vcov(unconditional = TRUE)`; seeds 6711 (hosp) and 6721 (death) | 4,000 draws; seeds 6712 and 6722 |

**Coding.** Each additional condition is a factor with levels `no` (reference) and `yes`, entered as a main effect only. DM, HTN and CKD are not re-entered because `core_profile` encodes them. Mortality has no age-by-profile term.

**Standardisation.** The extended function (`nc_standardise()`) reproduces the existing `pm_standardise()` for Model A to < 2e-15. It also matches patient-level averaging to < 4e-16 (`validation/standardisation_checks.csv`).

Within-count contrasts use the same draw for both profiles. No interval is computed for a change between two separately fitted models.

**Diagnostics** (`validation/model_diagnostics.csv`, Table S4):
- All models converged, with positive-definite covariance.
- The only warning is H2's "repeated 1-d smooths of same variable". It is produced by the common age smooth plus profile deviations and also appears in the primary H2 fit.
- Adding the four covariates lowered AIC by 211.5 (hospitalisation) and 41.7 (mortality).
- For mortality, the age-smooth k-check gave k-index 0.89 (p = 0.005) in both A and B, the same specification as the primary H0. The primary pipeline's H0 with k = 20 (script 63) addresses this; it is not specific to this analysis.

**Model B covariate estimates** (adjusted ORs; `estimates/noncore_covariate_coefficients_model_B.csv`):

| Condition | Hospitalisation OR (95% CI) | Death OR (95% CI) |
|---|---|---|
| Hepatopathy | 1.53 (1.33–1.77) | 2.92 (1.93–4.41) |
| Haematological disease | 1.55 (1.33–1.80) | 0.91 (0.47–1.78) |
| Peptic ulcer disease | **0.70 (0.59–0.84)** | **0.09 (0.03–0.25)**, 6 deaths |
| Autoimmune disease | 2.03 (1.80–2.29) | 2.65 (1.72–4.09) |

The "protective" peptic-ulcer estimates are implausible. After excluding the all-"yes" records they become OR 0.99 (0.84–1.16) and 0.43 (0.19–1.00), which shows the artefact is absorbed by these coefficients.

## 5. Primary, complete-case baseline and additionally adjusted estimates

Sources: Table S2, Figure S2, `estimates/selection_effect_primary_vs_model_A.csv`, `estimates/adjustment_effect_model_A_vs_B.csv`.

Standardised RR vs None (95% CI). "Change" = 100 × (RR_B / RR_A − 1), a descriptive point-estimate comparison.

| Profile | Hosp: primary | Hosp: Model A | Hosp: Model B | Change | Death: primary | Death: Model A | Death: Model B | Change |
|---|---|---|---|---|---|---|---|---|
| DM | 1.78 (1.60–1.99) | 1.78 (1.61–1.98) | 1.72 (1.55–1.93) | −3.6% | 3.84 (2.92–5.08) | 3.84 (2.89–5.07) | 3.76 (2.84–5.02) | −2.2% |
| HTN | 1.49 (1.37–1.63) | 1.49 (1.36–1.63) | 1.47 (1.35–1.62) | −1.1% | 2.52 (2.13–2.97) | 2.52 (2.12–2.98) | 2.50 (2.11–2.98) | −0.7% |
| CKD | 2.86 (2.45–3.40) | 2.86 (2.44–3.42) | 2.64 (2.23–3.19) | −7.8% | 7.99 (4.56–14.02) | 7.99 (4.53–14.25) | 7.38 (4.03–12.96) | −7.6% |
| DM+HTN | 2.05 (1.77–2.44) | 2.05 (1.75–2.46) | 2.01 (1.72–2.41) | −1.9% | 5.04 (4.20–6.11) | 5.04 (4.19–6.06) | 4.92 (4.05–5.90) | −2.4% |
| DM+CKD | 3.22 (2.10–5.13) | 3.22 (2.08–5.21) | 2.35 (1.51–3.95) | −26.9% | 9.89 (3.64–24.87)† | 9.89 (3.77–25.74)† | 8.42 (3.17–22.03)† | −14.8% |
| HTN+CKD | 3.66 (2.82–4.86) | 3.66 (2.82–4.88) | 3.18 (2.48–4.29) | −13.3% | 12.58 (8.24–19.49) | 12.58 (8.04–19.48) | 12.35 (8.00–19.15) | −1.8% |
| DM+HTN+CKD | 2.86 (2.43–3.44) | 2.86 (2.43–3.46) | **1.55 (1.29–1.93)** | **−45.8%** | 16.00 (10.80–23.20) | 16.00 (10.73–23.11) | 16.25 (10.62–24.35) | +1.6% |

† 4 deaths.

**Selection effect (primary → Model A):**
- largest RR change 0.014%;
- changing the target alone, 0.0006%;
- refitting alone, 0.014%.

**Adjustment effect (Model A → Model B).** Expressed in units of the Model A draw SD of log RR, the shift is 6.6 SD for DM+HTN+CKD hospitalisation and ≤ 1.3 SD for every other profile and outcome. For mortality it is ≤ 0.33 SD.

**Within-count risk differences** (pp; Table S3, Figure S4):
- **All six contrasts keep their sign in both outcomes.**
- Mortality RDs change by at most 0.09 pp.
- Hospitalisation two-condition contrasts shrink:

  | Contrast | Model A | Model B |
  |---|---|---|
  | DM+CKD vs DM+HTN | 3.45 (−0.07 to 9.55) | 1.01 (−1.80 to 5.69) |
  | HTN+CKD vs DM+HTN | 4.78 (2.04 to 8.39) | 3.47 (1.08 to 6.88) |

- One-condition contrasts change by ≤ 0.6 pp; for example, CKD vs HTN goes from 4.08 (2.74 to 5.76) to 3.48 (2.22 to 5.13).

**Stability:**
- **Leave-one-covariate-out** (`estimates/loco_model_B_stability.csv`): the Model B DM+HTN+CKD RR ranges 1.38–1.93 for hospitalisation and 13.17–17.89 for death, depending on which covariate is dropped. Dropping peptic ulcer moves the mortality estimate most (−18.9%). This matches the artefact absorption described above.
- **Monte Carlo error:** the error of the final 4,000-draw interval limits is at most 3.3% of interval width for profiles with ≥ 10 events, and 4.2% for the sparse DM+CKD mortality profile (`validation/monte_carlo_error_4000_draws_batch_means.csv`).

## 6. Interpreting the effect of additional adjustment

1. **Mortality.** Adjustment changes the RRs by −7.6% to +1.6%, except DM+CKD (−14.8%, 4 deaths, interval 3.17–22.03). All shifts are small relative to precision (≤ 0.33 SD of log RR). The mortality associations are not sensitive to adjustment for the recorded conditions.
2. **Hospitalisation.** The non-CKD profiles barely move (−1.1% to −3.6%). The CKD-containing profiles fall, and DM+HTN+CKD falls the most. Two pieces of evidence show this is mostly not confounding by genuine comorbidity:
   - In Model B the all-"yes" records are "explained" by four positive covariate effects plus the profile effect. Their low observed risk forces the DM+HTN+CKD coefficient down, so the profile is penalised for the artefact.
   - Excluding the pattern removes most of the difference. For the restricted sample, against Model A on the same target (2.86):
     - DM+HTN+CKD after adjustment is 3.58 (2.80–4.77), not 1.55;
     - DM+HTN+CKD without adjustment is 5.23 (4.00–6.90);
     - the restricted-sample adjustment effect is −31.5%.
3. **Residual adjustment effect.** In the artefact-free sample, adjustment still lowers CKD-containing RRs moderately (hospitalisation −9.8% to −31.5%; mortality −9.0% to −25.2%) and non-CKD RRs slightly (−2.1% to −5.8%). This is compatible with some confounding by the additional conditions. It may also reflect residual partial artefacts (3-of-4 "yes" patterns) or over-adjustment if the conditions partly lie on a pathway linked to CKD. The data cannot distinguish these.
4. **Primary DM+HTN+CKD estimates are probably underestimates.** About half of that profile is likely misclassified (artefact records with near-zero events). The primary DM+HTN+CKD estimates for both outcomes are probably biased towards the null. This is a data-quality issue with the core exposure, not with the additional covariates. It is the most consequential result of this sensitivity analysis.

These are associations conditional on recorded covariates. The analysis does not show that confounding has been removed, and comorbidity recording is likely incomplete ("no" may include unrecognised conditions).

## 7. Are the original core findings supported?

Source: `estimates/findings_robustness_metrics.csv`, `estimates/rr_ranking_probabilities.csv`. Columns: primary / A / B / A without pattern / B without pattern.

| Finding | Evidence across specifications | Assessment |
|---|---|---|
| 1. Severity risks differ between specific profiles | All 7 non-reference RRs have CIs above 1 in every model. Within-count RD CIs excluding 0: hospitalisation 4 / 4 / 4 / 5 / 4 of 6; mortality 4 / 4 / 4 / 4 / 4 of 6. Highest-to-lowest RR ratio: hospitalisation 2.5 / 2.5 / 2.2 / 3.5 / 2.5; mortality 6.4 / 6.4 / 6.5 / 8.5 / 7.3 | **Supported** |
| 2. CKD-containing profiles generally show higher risks | CKD-containing profile above its same-count non-CKD comparator in 4 / 4 pairs in every model and outcome (lowest proportion of draws: 0.75, Model B hospitalisation DM+CKD vs DM+HTN). Exception: in Model B hospitalisation, DM+HTN+CKD (1.55) falls below DM+HTN (2.01) and DM (1.72). This disappears without the pattern (2.56 vs ≤ 1.98) | **Supported**; the Model B exception is attributable to the recording artefact |
| 3. HTN+CKD has the highest hospitalisation RR | Rank 1 in primary / A / B (P[highest] = 0.64 / 0.64 / 0.77). Without the pattern, rank 2 (P = 0.06 / 0.27); DM+HTN+CKD is highest (P = 0.86 / 0.64) | **Not robust**: the ranking depends on records with an implausible all-"yes" pattern. Avoid ranking claims |
| 4. DM+HTN+CKD has the highest mortality RR | Rank 1 in every specification (P = 0.66 / 0.66 / 0.74 / 0.88 / 0.89) | **Supported** (strengthened without the pattern), with wide intervals (28 deaths) |
| 5. Within-count contrasts remain clinically relevant | All six keep their sign in every specification. Mortality RDs essentially unchanged (largest 0.51 → 0.51 pp). Largest hospitalisation RD 4.78 → 3.48 pp (Model B), 3.77 pp without the pattern | **Supported qualitatively**; hospitalisation two-condition magnitudes are uncertain. DM+CKD vs DM+HTN was imprecise in Model A already (CI includes 0) |

Robustness was not judged by whether confidence intervals overlap. It was judged by direction, ordering within condition count, draw-based rank probabilities, and shift size relative to precision.

## 8. Remaining statistical limitations

- **Recording accuracy.** Completeness is near-total, but accuracy is not. The all-"yes" artefact shows systematic misrecording, and partial versions (3-of-4 "yes") probably exist. Under-recording ("no" for undiagnosed conditions) cannot be assessed.
- **The exploratory exclusion is post hoc.** The excluded records are defined by the same fields used as covariates. It changes the analytic population and is reported separately, standardised to its own target. It is a diagnostic, not a replacement estimate.
- **Main effects only.** The four conditions enter additively on the logit scale. Interactions with profile were not fitted because events are sparse in CKD-containing cells (`audit/C_events_by_profile_among_patients_with_condition.csv`).
- **Sparse events:**
  - DM+CKD mortality has 4 deaths, CI ratio about 7;
  - peptic ulcer has 6 deaths among patients with the condition.
- **Model-based uncertainty only.** Intervals reflect parametric coefficient uncertainty, not misclassification or model-selection uncertainty.
- **Monte Carlo error at 1,000 draws.** Some hospitalisation RD interval widths differed by up to 7.9% between 1,000 and 4,000 draws. The final estimates use 4,000 draws (error ≤ 3.3% of width). The 1,000/2,000-draw bounding and exploratory intervals carry somewhat more Monte Carlo error.
- **Between-model comparisons are descriptive.** No valid joint procedure was implemented for the A-vs-B change, so none is reported with an interval.

## 9. Manuscript-ready text

**Methods (supplementary).** We assessed whether adjustment for four further recorded underlying conditions changed the profile-specific associations. The conditions were hepatopathy, haematological disease, peptic ulcer disease and autoimmune disease. Unknown and blank entries were treated as unrecorded, never as absence. In each outcome cohort, we restricted to patients with all four conditions recorded and fitted two models to the same patients:

- the primary specification (Model A);
- the primary specification plus the four conditions as binary main effects (Model B).

Both models were standardised by g-computation to the same target: the observed joint distribution of exact age, sex, year, state and the four conditions. We report standardised risks, RRs and within-count risk differences, with 95% CIs from 4,000 parametric coefficient draws. We compared the primary estimates with Model A (selection effect) and Model A with Model B (adjustment effect). Percentage changes between models are descriptive.

Recording audits identified records with all comorbidity fields marked "yes". We therefore repeated both models after excluding records with all four additional conditions recorded as "yes", as a post hoc exploratory analysis.

**Results (supplementary).** Recording of the four conditions was essentially complete: 99.998% of the hospitalisation cohort and 99.999% of the mortality cohort, with no deaths excluded. Complete-case restriction therefore did not change any primary RR by more than 0.01%.

Recorded prevalence of each condition was 0.3–0.4% in patients without DM, HTN or CKD, and 23–25% in CKD-containing profiles. This largely reflected an implausible pattern in which all seven comorbidity fields were recorded as "yes". It affected 49–52% of DM+HTN+CKD records, whose median age was 36–37 years and in whom no deaths occurred.

Adjustment changed mortality RRs by −7.6% to +1.6%, except DM+CKD (−14.8%; 4 deaths). It reduced hospitalisation RRs for CKD-containing profiles; the largest reduction was DM+HTN+CKD, from 2.86 (95% CI 2.43–3.46) to 1.55 (1.29–1.93). After the all-"yes" records were excluded:

- the unadjusted DM+HTN+CKD RRs increased: hospitalisation 5.23 (4.00–6.90), death 21.74 (14.91–31.04);
- adjustment reduced CKD-containing RRs by 9–32% while leaving them above those of non-CKD profiles.

In every specification, CKD-containing profiles had higher risks than non-CKD profiles with the same number of conditions, and all within-count contrasts kept their direction. The hospitalisation ranking of HTN+CKD above DM+HTN+CKD was not robust to exclusion of the all-"yes" records.

## 10. Suggested changes to Discussion and Limitations

1. **Soften ranking statements.** Replace "HTN+CKD had the highest hospitalisation risk" with a statement that CKD-containing profiles had the highest risks. Note that the ordering among them was uncertain and sensitive to recording quality. The mortality statement for DM+HTN+CKD can remain, with its wide interval.
2. **Add a data-quality limitation.** About half of DM+HTN+CKD records have every comorbidity field recorded as "yes", with an age and outcome profile inconsistent with genuine multimorbidity. This probably biases the DM+HTN+CKD estimates towards the null, so the reported estimates for that profile are likely conservative.
3. **Add a confounding limitation.** Adjustment for four further recorded conditions did not change the qualitative findings. Residual confounding by unrecorded or misrecorded comorbidity, frailty and care-seeking remains possible.
4. **Optional, outside this analysis's scope.** Consider a pre-specified data-quality sensitivity analysis of the primary models: exclude records with all seven fields "yes", or treat their comorbidity data as unrecorded. Evaluate it against the primary target before deciding whether any main-text estimate should change. The exploratory refit here (Table S5, Figure S5) indicates the likely direction and size.
5. **Not needed.** Do not add the four conditions to the primary models: their recorded values are contaminated by the artefact. The pre-specified primary specification remains appropriate.

### Notes on the primary pipeline (found during review; nothing was modified)

- **Contrast-RR CI bug.** `pm_contrasts()` in `02_Script/primary_models_functions.R` evaluates `qq(rr, ...)` after the scalar column `rr` is created inside `tibble()`. As a result, the contrast-RR intervals in `primary_models_H2_H0_final/estimates/within_count_standardised_RDs.csv` (and `Figure3_plotted_values.csv`) equal the point estimate. RD intervals, which Figure 3 shows, are correct. The fix would be to rename the draw vector (as done in `nc_contrasts()`) and re-run script 62/64.
- **Working-copy change to Table 2 CSV.** `primary_models_H2_H0_final/tables/Table2_Joint_Profiles_Validated.csv` differed from git HEAD before this analysis started: truncated precision, garbled en-dashes and blank rows, consistent with re-saving in Excel. This analysis reads the primary estimates from `estimates/*.csv` instead.

## Files

See `README.md` for the complete inventory and reproduction commands. Key deliverables:

- **Figures:** `figures/FigureS1`–`S5` (PDF, SVG, PNG at 600 dpi) with `_plotted_values.csv`.
- **Tables:** `tables/TableS1`–`S5` (CSV, XLSX, DOCX).
- **Verification:** `validation/verification_checks.csv`.
