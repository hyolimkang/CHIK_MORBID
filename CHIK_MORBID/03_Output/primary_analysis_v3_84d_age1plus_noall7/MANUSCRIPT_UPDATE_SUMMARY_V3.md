# Manuscript update summary: v3 primary analysis

This summary lists, section by section, the manuscript changes required by the v3 analysis. Every number comes from the validated v3 files (311 / 311 checks, `VALIDATION_RESULTS.csv`):
- `estimates/`;
- `supplementary/tables/ST1`–`ST11`;
- `tables/Table1_v3`.

"v2" means the previous revision (all ages, all-seven records retained, 84-day mortality). The manuscript itself is not in the repository, so changes are given by section.

**Core framing, to be stated explicitly**

1. **Population.** The primary multimorbidity analysis concerns confirmed chikungunya cases **aged ≥ 1 year without the all-seven recording pattern**: all seven SINAN underlying-condition fields recorded as yes.
2. **Post hoc restrictions.** Both restrictions were introduced **after post hoc data-quality assessment**. They are not pre-specified exclusions.
3. **Not confirmed errors.**
   - The flagged records are **not proven erroneous**; the patterns suggest inaccurate recording.
   - The infant exclusion is **not** justified by maternal immunity. It rests on implausible recorded infant comorbidity and age-coding anomalies.
4. **None.** None means that none of the three core conditions (DM, HTN, CKD) was recorded. It does **not** mean the absence of all underlying conditions.
5. **What is robust and what is not.**
   - Qualitative findings are robust.
   - **Effect magnitudes for rare multimorbidity profiles and profile rankings are model- and data-quality-dependent.**
   - Avoid definitive ranking claims, such as "DM + HTN + CKD has the highest risk".

---

## 1. Title and Abstract

- **Population sentence:** "…among 1,065,236 confirmed chikungunya cases aged ≥ 1 year notified in Brazil, 2017–2025, with recorded diabetes, hypertension and chronic kidney disease status…". Mention, briefly, the exclusion of records with implausible comorbidity recording.
- **Outcomes:** SINAN-recorded hospitalisation (769,108 cases; 24,134 events) and chikungunya-attributed death within 84 days of symptom onset (975,439 cases; 992 deaths).
- **Key results** (marginal RR vs None):
  - **Hospitalisation:** DM 1.89, HTN 1.64, CKD 2.98, DM + HTN 2.25, DM + CKD 3.84, HTN + CKD 4.24, DM + HTN + CKD 5.72 (95% CI 4.53–7.20).
  - **Death:** DM 4.05, HTN 2.69, CKD 8.82, DM + HTN 5.29, DM + CKD 10.55, HTN + CKD 13.72, DM + HTN + CKD 22.12 (14.86–32.38).
- **Conclusion wording.**
  - Keep: CKD-containing profiles carried the highest risks, and risks were higher with CKD than without it at the same number of conditions.
  - Replace any claim that one profile is *the* highest-risk profile with "the highest point estimates were observed for DM + HTN + CKD, but their magnitude was sensitive to data-quality restrictions and modelling".
- **Remove** any statement about infant or 0–14-year risk by profile.

## 2. Study design and study population

- **Design:** retrospective analysis of SINAN notifications; confirmed cases; symptom onset (else notification) in 2017–2025.
- **Primary analytical population:** 1,065,236 cases. Earlier eligibility steps are unchanged (flowchart):
  - 2,362,820 records;
  - 1,167,917 confirmed;
  - 1,076,401 from 2017;
  - 1,074,994 with valid age and sex;
  - 1,074,796 with DM, HTN and CKD recorded.
- **New paragraph (post hoc data-quality restrictions):**
  - Data-quality assessments identified two recording patterns: implausibly frequent recorded comorbidity in infants, and records with all seven underlying-condition fields recorded as yes. Restricting the primary analysis to individuals without these patterns excluded **9,560 records**:

    | Category | Records |
    |---|---|
    | Aged < 1 year only | 8,685 |
    | All-seven pattern only | 864 |
    | Both | 11 |

  - Infant hypertension was recorded in 7.8% of cases aged 0–6 days, against 0.42% at 1–4 years. 30.4% of infant records had an age coded as exactly one day.
  - The all-seven pattern makes up most DM + HTN + CKD records at young ages (84–92% below 40 years). Recorded counts rise sharply at seven conditions, compared with six (875 vs 108). The pattern appears in every year and in 26 of 27 states.
  - These patterns suggest inaccurate infant comorbidity recording and block-wise completion of the underlying-condition section of the form. They do not establish that every flagged record is erroneous.
  - The ready-made paragraph is in `tables/Study_population_paragraph_v3.md`. Data-quality evidence: SF_DQ1, SF_DQ2, ST7.
- **Descriptive results from Table 1**

  | | Hospitalisation cohort | Mortality cohort |
  |---|---|---|
  | Median age (IQR) | 40 (25–55) years | 39 (25–54) years |
  | Female | 61.0% | 61.1% |
  | HTN / DM / CKD | 12.0% / 4.9% / 0.40% | 11.2% / 4.6% / 0.37% |
  | None | 86.1% | 87.0% |
  | DM + CKD, HTN + CKD, DM + HTN + CKD | 260, 825, 648 cases | 310, 920, 738 cases |

## 3. Inclusion and exclusion criteria

| Criterion | Text |
|---|---|
| Inclusion (unchanged) | Confirmed chikungunya (CLASSI_FIN 13); event year ≥ 2017; age 0–100 years and sex recorded; DM, HTN and CKD each recorded yes or no |
| Exclusion (new, post hoc) | Decoded age < 1 year; all seven underlying-condition fields recorded yes (DIABETES, HIPERTENSA, RENAL, HEPATOPAT, HEMATOLOG, ACIDO_PEPT, AUTO_IMUNE). Unknown or missing values never count as yes. |
| Not excluded | Records with all fourteen clinical-sign fields recorded yes (sensitivity analysis only) |
| Outcome-specific | Hospitalisation status unknown (296,128); mortality outcome unknown, EVOLUCAO 4, 9 or blank (89,796); death recorded before onset (1) |

## 4. Outcome definitions (unchanged from v2)

- **Hospitalisation:** any SINAN-recorded hospitalisation, without a time restriction.
- **Mortality:** SINAN-recorded chikungunya-attributed death (EVOLUCAO 2) within 84 days of symptom onset, from the recorded onset and death dates.
  - 16 later deaths are non-events.
  - 1 death recorded before onset is excluded.
  - Cured cases and other-cause deaths are non-events regardless of closure date.
  - This is **recorded** mortality, not mortality from complete follow-up.

## 5. Statistical analysis

**Models.** Outcome-specific penalised logistic GAMs (`mgcv::bam`, fREML). Each includes:
- the eight profiles;
- sex;
- **calendar year of symptom onset (notification year when onset was missing)**. Do not describe this as notification year;
- a state random effect.

**Age terms**
- **Hospitalisation (H2):** common smooth of age (years), k = 10, plus penalised profile-specific age deviations (factor smooth, m = 1).
- **Mortality (H0):** common smooth of log(1 + age), k = 10, with no profile × age interaction.
- **Reporting:** age is continuous; **six reporting groups**: 1–4, 5–14, 15–39, 40–59, 60–74, ≥ 75 years.

**Model adequacy (refitted on the v3 cohorts).** Both models converged, with valid covariance.
- **Hospitalisation H2:**
  - calibrated within 1% in every reporting group;
  - misfit across single years within 1–4 years (age 1 O/E 1.22);
  - H2 on log(1 + age) fits better (ΔAIC −45) but changes overall RRs by ≤ 3.4%. It is reported as a sensitivity analysis.
- **Mortality:** calibrated across age; the log-age scale fits better than age in years (ΔAIC 7.8).

**Uncertainty.** 4,000 parametric coefficient draws per model, shared across profiles.

## 6. G-computation

- **Method:** every case in each outcome cohort was assigned each profile with their observed exact age, sex, calendar year and state; predicted risks were averaged.
- **Estimates:**
  - overall and age-specific marginal absolute risks;
  - RRs and RDs vs None;
  - six within-count contrasts with pointwise and Bonferroni-simultaneous (6 per outcome) intervals.
- **Target:** the full v3 cohort for each outcome. No age group is omitted.
- **New text on support:**
  - "Rare profiles had few or no observed cases at young ages, so their overall marginal risks partly reflect model-based extrapolation."
  - Report the support decomposition (ST8):
    - for DM + HTN + CKD, 55% (hospitalisation) and 70% (death) of the overall marginal risk arises in age groups without adequate support;
    - for DM + CKD, 100% for both outcomes;
    - the supplementary standardisation to ages ≥ 40 years changes hospitalisation RRs by −7% to +10% and mortality RRs by ≤ 2.5%.

## 7. Sensitivity analyses (Methods list; results in Section 10)

1. **2 × 2 population / all-seven exclusion:** all ages vs ≥ 1 year × all-seven retained vs excluded. Each model is standardised to its own population and to the v3 population, separating refitting from target change.
2. **All-fourteen-positive clinical-sign exclusion** within the v3 population.
3. **Adjustment for four non-core conditions** (hepatopathy, haematological, peptic ulcer, autoimmune). Complete-case Models A and B on identical samples and the same target.
4. **Mortality:**
   - unrestricted endpoint;
   - identical-cohort endpoint comparison;
   - age (years) vs log(1 + age);
   - k = 20;
   - two age × profile interaction models.
5. **Hospitalisation:**
   - H2 on log(1 + age);
   - H0 (no profile deviations);
   - k = 5 / 15;
   - profile-deviation smoothing × ¼ and × 4;
   - ages ≥ 15;
   - state-years with ≥ 70% hospitalisation recording.
6. **Monte Carlo assessment** with 20,000 draws.

Do not list the exactly-one-day age-code exclusion as a v3 sensitivity analysis: no infants remain. The v2 result is supporting data-quality evidence. The 168-day endpoint was not performed.

## 8. Overall results (Figure 1; ST1)

| Profile | Hosp risk, % (95% CI) | Hosp RR (95% CI) | Hosp RD, pp | Death risk per 10,000 | Death RR (95% CI) | Death RD per 10,000 |
|---|---|---|---|---|---|---|
| None | 2.8 (2.8–2.9) | 1 | 0 | 6.2 (5.8–7.0) | 1 | 0 |
| DM | 5.3 (4.8–6.0) | 1.89 (1.70–2.11) | 2.5 (2.0–3.1) | 25.1 (19.4–33.7) | 4.05 (3.03–5.39) | 18.9 (13.1–27.4) |
| HTN | 4.6 (4.3–5.1) | 1.64 (1.50–1.80) | 1.8 (1.4–2.3) | 16.7 (14.7–19.6) | 2.69 (2.24–3.18) | 10.5 (8.3–13.3) |
| CKD | 8.4 (7.1–10.0) | 2.98 (2.50–3.54) | 5.6 (4.2–7.2) | 54.8 (31.5–96.8) | 8.82 (4.88–15.33) | 48.6 (25.1–90.5) |
| DM + HTN | 6.4 (5.5–7.6) | 2.25 (1.92–2.67) | 3.5 (2.6–4.7) | 32.9 (28.5–39.4) | 5.29 (4.38–6.38) | 26.7 (22.1–33.0) |
| DM + CKD | 10.8 (7.3–16.0) | 3.84 (2.58–5.68) | 8.0 (4.5–13.2) | 65.6 (24.3–170.5) † | 10.55 (3.78–26.79) † | 59.4 (17.9–164.3) † |
| HTN + CKD | 12.0 (9.6–15.3) | 4.24 (3.39–5.40) | 9.2 (6.8–12.4) | 85.2 (56.5–133.3) | 13.72 (8.76–21.25) | 79.0 (50.1–126.9) |
| DM + HTN + CKD | 16.2 (12.8–20.3) | 5.72 (4.53–7.20) | 13.3 (10.0–17.5) | 137.5 (95.4–203.3) | 22.12 (14.86–32.38) | 131.2 (89.0–197.0) |

† 4 deaths.

**Change from v2**
- Hospitalisation RRs rise by 4–19% for the non-triple profiles; DM + HTN + CKD doubles (2.86 → 5.72).
- Mortality RRs rise by 5–8%; DM + HTN + CKD rises by 41% (15.74 → 22.12).
- Replace all v2 numbers.

**Wording**
- Keep: "CKD-containing profiles had the highest risks".
- Do not state a single highest-risk profile as established. DM + HTN + CKD ranks highest in 93% (hospitalisation) and 87% (death) of draws, but the ranking reverses for hospitalisation when all-seven records are retained.

## 9. Age-specific results (Figure 2; ST2)

**None profile, marginal absolute risk**

| Age (years) | Hospitalisation | Death within 84 days |
|---|---|---|
| 1–4 | 12.3% (11.9–12.9) | 0.09% (0.06–0.16) |
| 5–14 | 5.5% | 0.03% |
| 15–39 | 2.4% | 0.03% |
| 40–59 | 2.0% | 0.04% |
| 60–74 | 2.5% | 0.09% |
| ≥ 75 | 4.9% (4.6–5.2) | 0.50% (0.44–0.58) |

**Ages ≥ 75**

| Profile | Hospitalisation | Death within 84 days |
|---|---|---|
| HTN | 9.3% | 1.32% |
| DM | 11.5% | 1.97% |
| DM + HTN | 12.4% | 2.56% |
| CKD | 19.9% | 4.17% |
| HTN + CKD | 25.9% | 6.31% |
| DM + HTN + CKD | 29.0% (24.1–34.2) | 9.72% (6.98–13.52) |

DM + CKD is not displayed in Figure 2 (insufficient support in every age group).

**Display rule:** None always; other cells need ≥ 10 events and ≥ 10 non-events. 32 hospitalisation cells and 17 mortality cells are displayed. Rare-profile estimates at young ages are model extrapolations and are not interpreted.

**Remove** the v2 infant (< 1 year) results from the main text. All-age descriptive results including infants (historical v2 analysis) are in ST10.

## 10. Within-count comparisons (Figure 3; ST3)

| Contrast | Hospitalisation RD, pp | Death RD per 10,000 |
|---|---|---|
| DM vs HTN | 0.7 (0.05 to 1.44) | 8.4 (1.9 to 16.5) |
| CKD vs HTN | 3.8 (2.4 to 5.4) | 38.1 (14.1 to 79.7) |
| CKD vs DM | 3.1 (1.6 to 4.7) | 29.7 (3.9 to 71.0) |
| DM + CKD vs DM + HTN | 4.5 (0.8 to 9.8) | 32.7 (−9.5 to 136.1) |
| HTN + CKD vs DM + HTN | 5.6 (3.0 to 9.1) | 52.4 (22.5 to 99.8) |
| HTN + CKD vs DM + CKD | 1.1 (−4.3 to 5.8) | 19.6 (−87.6 to 83.0) |

**Multiplicity wording**
- **Robust to multiplicity in the primary analysis:** CKD vs HTN and HTN + CKD vs DM + HTN, both outcomes; CKD vs DM, hospitalisation.
- **Death DM vs HTN:** the pointwise interval excludes 0. The simultaneous lower limit (+0.02 per 10,000) is within Monte Carlo error of 0, so **no multiplicity-adjusted claim**.
- **Hospitalisation DM + CKD vs DM + HTN:** newly pointwise-positive compared with v2, but not simultaneously, and it rests on 27 hospitalisations. **Do not emphasise.**
- **Contrast RRs:** use the corrected values in ST3, for example death DM vs HTN 1.51 (1.11–2.01).

## 11. Sensitivity analysis results

**2 × 2 (ST4, ST5)**
- The DM + HTN + CKD increase from v2 is driven by the all-seven exclusion:

  | Outcome | Refit without all-seven | Refit without infants | Target change |
  |---|---|---|---|
  | Hospitalisation | +86% | +3% | +4% |
  | Death | +33% | +5% | +0.2% |

- **Hospitalisation:** about 70% of the rise in the DM + HTN + CKD overall risk arises in age groups below 40 with sparse support (15–39 years: 8 events). In well-supported older groups the increase is +10% to +78%.
- **Death:** the rise is proportional across ages, because there is no interaction term.
- **Infant exclusion** raises other profiles' RRs (hospitalisation +0.4% to +11%; death +4% to +7%).

**Other sensitivity analyses (ST4, ST8, ST9)**
- **All-fourteen exclusion:** ≤ 0.4%.
- **Non-core adjustment (Model B):**
  - CKD-containing RRs: −9% to −34%; DM + HTN + CKD −24% (hospitalisation) and −15% (death);
  - non-CKD profiles: ≤ 5.3%;
  - not interpreted as definitive evidence of confounding (the peptic-ulcer association is implausibly protective).
- **Mortality endpoint (unrestricted, identical cohort):** ≤ 3.1%.
- **Mortality age scale; k = 20:** ≤ 0.7%.
- **Mortality interaction models:** up to 49% (DM + HTN); ordering stable, magnitudes model-dependent.
- **Hospitalisation specifications:** H2 log-age ≤ 3.4%; k ≤ 0.6%; smoothing ≤ 6.2%; H0 11.7%; ≥ 15 years 8.2%; good-recording state-years 11.7% (DM + HTN + CKD 5.06).
- **Monte Carlo:** limits change by ≤ 5.4% of CI width; no inference changes.

## 12. Discussion and limitations (add or revise)

1. **Post hoc data-quality restrictions.**
   - Their rationale is independent of the estimates: recording patterns, not outcomes.
   - Flagged records are not proven erroneous; some flagged patients may truly have the conditions.
   - The infant exclusion reflects recording validity, not maternal immunity.
   - Results apply to individuals aged ≥ 1 year.
2. **Magnitude of DM + HTN + CKD.**
   - It is sensitive to data-quality handling, extrapolation into sparsely observed ages, non-core adjustment and recording completeness.
   - A larger estimate is not necessarily more accurate.
3. **Profile rankings are not firmly established.**
4. **Model dependence:**
   - of mortality multimorbidity magnitudes (age × profile interaction);
   - of rare-profile estimates (DM + CKD: 27 hospitalisations, 4 deaths).
5. **Recorded mortality**, not complete follow-up; outcome missingness (hospitalisation 27.8%, mortality 8.4% of the eligible population).
6. **Different age scales** in the two outcome models (diagnostic-driven), and the H2 fine-age misfit at 1–4 years.
7. **Recording of underlying conditions in SINAN** remains imperfect beyond the two flagged patterns. The non-core co-recording with CKD profiles suggests residual artefacts.

## 13. Figure and table citations

| Old (v2) | New (v3) | Change |
|---|---|---|
| Figure 1 `Figure1_Marginal_Risk_RR_RD_FINAL` | `figures/Figure1_Marginal_Risk_RR_RD_v3` | v3 population; same design, one decimal place, death per 10,000 |
| Figure 2 (seven age groups, None only at < 1) | `figures/Figure2_Age_Specific_Marginal_Absolute_Risk_v3` | Six age groups, no infant group |
| Figure 3 | `figures/Figure3_Within_Count_Marginal_RD_v3` | v3 values; legend notes the multiplicity caveats for death DM vs HTN and hospitalisation DM + CKD vs DM + HTN |
| Table 1 `Table1_REVISED_84d` | `tables/Table1_v3` | v3 cohorts; six age groups; None definition; precision for rare profiles |
| Flowchart | `figures/SuppFigure_Cohort_Flowchart_v3_FINAL` (= `supplementary/figures/SF_Cohort_Flowchart_v3`) | Data-quality exclusion box with overlap; 16 late deaths noted in the footnote |

**Supplementary tables (`supplementary/tables/`)**

| Table | Content |
|---|---|
| ST1 | Overall estimates and observed counts |
| ST2 | Age-specific estimates and support |
| ST3 | Within-count contrasts |
| ST4 | All sensitivity analyses (overall RRs) |
| ST5 | 2 × 2 decomposition (+ ST5b age drivers) |
| ST6 | Model diagnostics and calibration |
| ST7 | Data quality (condition recording by age; all-seven and infant tables) |
| ST8 | Support contributions: to the overall risk, to the change after all-seven exclusion, and the ≥ 40-year target |
| ST9 | Non-core and all-fourteen details |
| ST10 | All-age descriptive severity including infants (historical v2) |
| ST11 | Monte Carlo |

**Supplementary figures (`supplementary/figures/`)**
- **Cohort and data quality:** flowchart; SF_DQ1 (infant recording); SF_DQ2 (all-seven pattern).
- **Endpoint audits:** mortality and hospitalisation timing audits (v2 population; see `legends/SF_Timing_Audits_v3_population_note.md`).
- **Model fit:** calibration; smooths; age curves and extrapolation.
- **Results:** age-specific RRs (both outcomes); support contributions (overall vs change); sensitivity forests (both outcomes).

**Legends:** every figure has a legend in `legends/` (docx + md).
