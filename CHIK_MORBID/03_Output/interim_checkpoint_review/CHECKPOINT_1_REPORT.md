# Checkpoint 1: cohorts, paediatric age groups and preliminary calibration

> Location note: these reports were written in `03_Output/primary_analysis_v2_84d/`. Relative output paths (e.g. `cohorts/`, `estimates/`, `sensitivity/`) refer to that folder.

Revised primary analysis (v2): hospitalisation unrestricted; mortality = SINAN-recorded chikungunya-attributed death within 84 days of symptom onset.
Scripts: `02_Script/72_v2_cohorts_tables.R` (33/33 checks), `02_Script/73_v2_age_groups_calibration.R` (19/19 checks).
Status: **paused for review.** No final model has been fitted, no coefficient draws generated, no g-computation run. All mortality fits so far are diagnostic only. They are cached in `03_Output/cache/v2_diagnostic_fits/`, which is git-ignored.

## Decisions requested

| # | Decision | Recommendation |
|---|---|---|
| D1 | Age categorisation | **Seven groups (scheme B):** <1, 1–4, 5–14, 15–39, 40–59, 60–74, ≥75 years. This is conditional on D2. |
| D2 | Mortality model specification | Refit the H0 structure on the 84-day endpoint, with **one change**: the common age smooth is on log(1 + age) instead of age (same `ts` basis, k = 10). No infant term, no interaction, no other change. |
| D3 | Hospitalisation model | **No refit.** Reuse the validated H2 and its original 4,000 draws, because reporting-group calibration is adequate. |
| D4 | Infant comorbidity-profile cells | Do not display profile estimates at <1 year in Figure 2. Report them in the supplement, flagged as implausibly recorded. The alternative is to keep the existing display rule and add a footnote. |
| D5 | Phase 4 sensitivity set | As listed in Section 5. |

## 1. Cohorts (Phase 1)

| Quantity | Value |
|---|---|
| Eligible core-3 population | 1,074,796 |
| Hospitalisation cohort (unchanged) | 776,072 cases; 25,363 hospitalisations |
| Original mortality cohort / deaths | 983,947 / 1,050 |
| Deaths within 0–84 days (events) | 1,033 |
| Deaths > 84 days (**reclassified as non-events**, not excluded) | 16 (None 11, DM+HTN 3, DM 1, DM+HTN+CKD 1) |
| Death before onset (**excluded**) | 1 (HTN profile) |
| **Revised mortality cohort** | **983,946 cases; 1,033 events** |

**Reconciliation with the timing audit** (`cohorts/1_1b`):
- All counts match.
- One discrepancy was found and resolved. The audit's descriptive 84-day definition (D2) analysed 983,949 records, because it kept 3 EVOLUCAO 4 records (death under investigation, death date more than 84 days after onset) as non-events. The agreed definition excludes every EVOLUCAO 4 record, which gives the expected 983,946.

**Administrative observation windows** (`cohorts/1_1c`): every record has at least 157 days between onset and its file's snapshot date (minimum in the 2023 file). No record has less than 84 days, so the 84-day endpoint has no administrative truncation.

**Other checks:**
- All 22 day-0 deaths are events.
- All cured cases are non-events, whatever their closure date.
- Intervals use `date_onset`/`date_death` only.
- The original `died_from_chik` is preserved, and the unrestricted cohort remains available.

**Outputs:**
- Flowchart (`figures/SuppFigure_Cohort_Flowchart_84d`): the 16 reclassified deaths are in a separate "reclassified, not excluded" box, distinct from the 1 exclusion.
- Table 1 (`tables/Table1_REVISED_84d`).
- Profile counts (`cohorts/1_3a`).
- Age descriptives (`cohorts/1_3b`).

**The endpoint change affects only adults.** All 17 timing-affected deaths are aged ≥15, so paediatric event counts are identical under both endpoints.

## 2. Paediatric age groups (Phase 2.1)

### Validity of decoded ages (`age_groups/2_1a`)

- `NU_IDADE_N` decodes exactly to `age_years` for every record, with no unparseable codes.
- For ages ≥1 year, age agrees with birth year in 100% of records where birth year is available.
- The exception is code 2001 ("exactly 1 day"). It occurs 2,645 times, against 87 per day for days 2–7, which is about 30 times more often.
  - These records look unlike neonates: 9.9% have DM, HTN or CKD; hospitalisation risk is 8.9% (vs 22% at other neonatal codes); death risk is 0.30% (vs 0.85%).
  - The most likely cause is a default birth date. Because birth year would also be defaulted, the records cannot be corrected.

### Event support (`age_groups/2_1b`, `2_1c`; scheme B paediatric groups)

| Outcome | Age | Cases | Events | Crude risk | Profiles with ≥10 events and ≥10 non-events |
|---|---|---|---|---|---|
| Hospitalisation | <1 | 6,352 | 1,210 | 19.0% | None, HTN |
| | 1–4 | 13,174 | 1,635 | 12.4% | None |
| | 5–14 | 66,314 | 3,750 | 5.7% | None, DM, HTN, CKD |
| Death ≤84 d | <1 | 7,721 | 41 | 0.53% | None |
| | 1–4 | 16,501 | 16 | 0.097% | None |
| | 5–14 | 84,901 | 27 | 0.032% | None |

In every scheme-B group, None meets the display criterion for both outcomes. Unsupported profile cells (for example all comorbidity profiles at 1–4) would simply not be displayed. Scheme B collapses exactly to scheme A.

### Why revision 1 chose 1–14 rather than 1–4 and 5–14 (script 68)

There were three reasons:
- (i) At 1–4 years only None met the display criterion, for either outcome.
- (ii) The 1–4 death estimate rests on 16 deaths.
- (iii) The mortality model's misfit was largest at 1–4 years (O/E 0.63), so a separate 1–4 group would mostly have displayed a smoothing artefact.

What has changed:
- Reason (i) no longer counts. Your instruction is not to merge groups because profiles are sparse.
- Reason (ii) still meets the ≥10-event rule.
- Reason (iii) is a property of the linear-age smooth, and Section 3 shows it disappears on the log(1 + age) scale.

### Recommendation (D1): seven groups

- **Clinical relevance.** The childhood gradient is real and large in both outcomes:
  - hospitalisation 19.0% (<1), 12.4% (1–4), 5.7% (5–14);
  - death 0.53%, 0.097%, 0.032%.

  Pooling 1–14 averages a twofold (hospitalisation) to threefold (death) difference.
- **Event support.** None is adequately supported in every group.
- **Calibration.** Observed/expected is 0.97–1.03 for hospitalisation, and 0.92–1.06 for death with the age-scale change.

Statistical significance played no role. If D2 is declined and the linear-age H0 is kept, the model over-predicts mortality at 1–4 and 5–9 years: observed deaths are 36% and 44% below expected (O/E 0.64 and 0.56). Scheme B would then still be supportable, but the paediatric mortality estimates would need a caveat. In that case scheme A would be the more defensible choice.

## 3. Calibration (Phase 2.2)

These are observed events against the sum of each case's own fitted risk, using its actual profile and covariates (`diagnostics/2_2b`, `2_2c`; figure `diagnostics/Preliminary_Paediatric_Calibration_and_Infant_HTN`). No marginal risk is compared with a crude risk.

| Model | AIC (Δ) | EDF | Paediatric χ² (9 fine bands) | O/E <1 | O/E 1–4 | O/E 5–14 | Adult O/E |
|---|---|---|---|---|---|---|---|
| **Death ≤84 d: H0, s(age, k = 10)** (current structure) | 13,559.2 | 43.7 | 18.2 (p = 0.03) | 1.33 (0.96–1.81) | 0.64 (0.36–1.03) | 0.85 (0.56–1.24) | 0.99–1.05 |
| Death: H0, s(age, k = 20) | −2.9 | 47.6 | 15.0 (p = 0.09) | 1.28 | 0.67 | 0.86 | 0.99–1.03 |
| **Death: H0, s(log(1 + age), k = 10)** | **−14.8** | **43.3** | **4.0 (p = 0.91)** | **0.99 (0.71–1.34)** | **1.06 (0.60–1.72)** | **0.92 (0.61–1.34)** | 0.96–1.02 |
| **Hospitalisation: H2 (validated)** | 204,302.1 | 81.9 | 37.4 (p < 0.001) | 1.02 (0.96–1.08) | 0.97 (0.92–1.02) | 1.03 (0.99–1.06) | 0.99–1.01 |
| Hospitalisation: H2 on log(1 + age) (information only) | −59.4 | 76.3 | 6.6 (p = 0.68) | 1.02 | 1.00 | 1.01 | 0.99–1.01 |

**D2, mortality.**
- **The current structure misfits at paediatric ages.** The linear-age H0 cannot follow the steep fall in risk over the first years of life: it under-predicts infant deaths and over-predicts deaths at 1–9 years. More basis functions (k = 20) do not fix this.
- **The log(1 + age) smooth fixes it without adding complexity.** It improves AIC by 14.8 with fewer effective degrees of freedom, and its paediatric O/E ratios are all close to 1. It is not an infant-specific term and adds no interaction.
- **The profile associations hardly move.** The conditional profile ORs change by ≤2.5% (`diagnostics/2_2i`), and adult calibration is unchanged.

**D3, hospitalisation.**
- **Where H2 misfits.** Within infancy, H2 over-predicts at 0–2 months (O/E 0.92) and under-predicts at 3–11 months (1.15–1.20). It also over-predicts at 2–4 years (0.91).
- **Why that does not matter for reporting.** These errors cancel within every reporting group of both schemes (O/E 0.97–1.03). The age-specific estimates are g-computed within those groups, so this misfit is not a substantive inadequacy for them.
- **Recommendation: no refit, as instructed.** H2 on log(1 + age) fits the fine bands better (ΔAIC −59). If you want the same age scale in both outcome models, H2 could be refitted, but that would replace the validated hospitalisation estimates and draws.

**Implementation note (if D2 is approved):**
- `pm_standardise()` will add `log_age = log1p(age_years)` to its prediction grid. This changes nothing for models that do not use it.
- The g-computation target stays exact age × sex × year × state.

## 4. Infant HTN hospitalisation (Phase 2.2; `diagnostics/2_2d`–`2_2h`)

| Infant (<1) profile | Cases | Hospitalisations | Crude risk | Coded exactly 1 day | Crude risk excluding 1-day code | H2 O/E |
|---|---|---|---|---|---|---|
| None | 5,963 | 1,182 | 19.8% | 27% | 23.7% | 1.03 |
| HTN | 216 | 11 | 5.1% | 50% | 7.4% (8/108) | 0.68 |
| DM | 74 | 7 | 9.5% | 47% | 10.3% | 0.89 |
| DM + HTN | 73 | 6 | 8.2% | 51% | 11.1% | 0.77 |

**The low infant HTN risk is in the data; H2 does not create it.**
- The validated H2 reproduces the low risk: the conditional OR of HTN vs None at 6 months is 0.38 (0.25–0.58).
- A diagnostic refit excluding the 1-day codes gives 0.47 (0.29–0.75). Removing those records weakens the association but does not remove it.
- Within infancy the profile-specific deviation is estimated from 216 records and 11 events. Because the deviation is penalised, the fit stays slightly above the crude risk (O/E 0.68). H2's prediction is therefore not driven by sparse-data extrapolation.

**The comorbidity recording itself is implausible:**
- Recorded HTN prevalence is 8.1% among 1-day-coded records, 5.7% at 0–2 months (other codes), 2.9% at 3–5 months and 0.8% at 6–11 months. From age 1 it is 0.3–0.5%.
- Infant HTN records are not concentrated in particular years or states.
- The most likely explanations are maternal or pregnancy conditions entered on neonatal notifications, or default and erroneous entries. Neither can be verified in SINAN.

**Conclusion.** Profile contrasts at <1 year reflect recording, not a protective effect, and should not be interpreted. Because the infant HTN cell (11 events, 205 non-events) meets the empirical support rule, hiding it needs your approval (D4). My recommendation is a pre-specified plausibility rule: None only at <1 year in Figure 2, with full estimates in the supplement, flagged.

## 5. Proposed Phase 4 sensitivity analyses (D5)

1. **Unrestricted mortality endpoint** with the final mortality structure, to isolate the effect of the endpoint. If D2 is approved, also the reconstructed original H0 (linear age, unrestricted), to separate endpoint effects from age-scale effects.
2. **Identical cohort:** unrestricted endpoint on the 983,946 records, excluding the invalid record from both analyses.
3. **Existing mortality sensitivities** (script 63: fs_original, fs_global, k = 20) refitted on the 84-day endpoint. If D2 is approved, the linear-age H0 is added as a sensitivity. The hospitalisation sensitivities are unaffected and preserved.
4. **New:** both outcomes refitted excluding ages coded as exactly 1 day (2,645 records).
5. **168-day endpoint: not performed.** It differs from the unrestricted endpoint by 3 deaths. It would also require excluding 3,095 cured cases from the 2023 file that lack adequate potential follow-up (timing audit).

## 6. Validation so far

| Script | Checks | Output |
|---|---|---|
| 72 (cohorts, Table 1, flowchart) | 33/33 | `validation/72_cohort_validation.csv` |
| 73 (age groups, calibration) | 19/19 | `validation/73_age_calibration_validation.csv` |

The validated outputs in `03_Output/primary_models_H2_H0_final/` were not modified.
