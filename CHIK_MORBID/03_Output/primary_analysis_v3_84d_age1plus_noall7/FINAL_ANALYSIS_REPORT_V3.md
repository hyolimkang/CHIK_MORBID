# Final analysis report: integrated v3 primary analysis

## Scope and status

**Status:** all phases are complete, and Checkpoint 3 was approved on 2026-12-01. The work was committed and pushed to `revision-v3-age1plus-noall7`; it has not been merged into `main`.

| | |
|---|---|
| Branch | `revision-v3-age1plus-noall7`, created from the validated v2 commit a82394b |
| Output directory | `03_Output/primary_analysis_v3_84d_age1plus_noall7/` |
| Code | `02_Script/90`–`99`, `v3_functions.R`, `v3_flowchart.R`, `run_all_v3.R`, `tests/test_v3_functions.R` |
| Validation | **311 / 311 checks pass** (`VALIDATION_RESULTS.csv`) |

| Validation component | Checks passed |
|---|---|
| Scripts 90, 91, 92, 93 | 32, 46, 19, 27 |
| Scripts 94, 95, 96 | 28, 23, 17 |
| Table 1 script (97) | 22 |
| Figures and tables (98) | 23 |
| Independent verification (99) | 57 |
| Aggregate | 2 |
| Regression tests | 15 |

**Checkpoints**

| Checkpoint | Status |
|---|---|
| 1 | Approved 2026-12-01 |
| 2 | Approved 2026-12-01: current models retained; ≥ 60-year standardisation deferred |
| 3 | Approved 2026-12-01: committed and pushed (this report and `CHECKPOINT_3_REPORT.md`) |

Detail for each phase is in `CHECKPOINT_1_REPORT.md` (cohorts, data quality) and `CHECKPOINT_2_REPORT.md` (models, sensitivity analyses).

## 1. Question and design

The question is how risk of hospitalisation and of chikungunya-attributed death varies across mutually exclusive profiles of diabetes (DM), hypertension (HTN) and chronic kidney disease (CKD) among confirmed chikungunya cases in Brazil (SINAN), 2017–2025.

**Estimands:** marginal (g-computed) absolute risks, risk ratios (RR) and risk differences (RD) versus None.
- **None** means none of the three core conditions was recorded. It does not mean the absence of all underlying conditions.

**Population:** core-3 eligible confirmed cases, as in v2, restricted after post hoc data-quality assessment to individuals:
- aged ≥ 1 year;
- without the all-seven pattern (all seven underlying-condition fields recorded yes).

## 2. Cohorts (scripts 90–91)

| | N | Events |
|---|---|---|
| Core-3 eligible (v2) | 1,074,796 | — |
| Excluded: aged < 1 year only / all-seven only / both | 8,685 / 864 / 11 | — |
| **Primary analytical population** | **1,065,236** | — |
| Hospitalisation cohort (status known) | 769,108 | 24,134 hospitalisations |
| Mortality cohort, 84-day | 975,439 | 992 deaths (16 later deaths are non-events; 1 death before onset excluded) |

**Reproducibility of the cohorts**
- The v2 cohorts and all intermediate targets reproduce exactly.
- The flags were rebuilt from the raw SINAN files. They align row by row with the cleaned file and reproduce all historical flag counts.
- **Raw files:** the `CHIKBR25` zip is a re-packaged copy of the historical file, with identical content.

**Table 1:** `tables/Table1_v3` (independently verified by script 99).

## 3. Rationale for the restrictions (script 92)

The rationale rests on recording patterns, not on outcome estimates.

**Infants (aged < 1 year)**
- Recorded hypertension is 7.8% at 0–6 days and diabetes 3.5%. Both fall within the first year, to 0.4% and 0.3% at 1–4 years.
- 30.4% of infant ages are coded as exactly one day.
- The patterns suggest inaccurate infant comorbidity recording, possibly including maternal-condition recording and age-coding anomalies. Maternal immunity is not invoked.

**All-seven pattern**
- **Count distribution:** recorded counts rise sharply at seven conditions after a declining distribution (875 vs 108 with six).
- **Spread:** the pattern appears in every year (0.06–0.10%) and in 26 of 27 states. It is no more concentrated by notifying municipality than cases are (top 10 municipalities: 32.6% vs 31.4% expected).
- **Age and profile:** it makes up 84–92% of DM + HTN + CKD records below 40 years.
- **Outcomes:** the crude hospitalisation risk (3.1%) is similar to the general population's, with no deaths.
- **Interpretation:** this suggests block-wise form completion. It does not establish that individual records are erroneous.

## 4. Models and g-computation (scripts 93–94)

**Hospitalisation (H2)**
- Specification: profile + sex + calendar year of onset (notification year when onset was missing) + state random effect + s(age, k = 10) + penalised profile-specific age deviations.
- Calibration: within 1% in every reporting group, but misfit across single years within 1–4 years. H2 on log(1 + age) fits better (ΔAIC −45) and changes overall RRs by ≤ 3.4%. It is retained as a sensitivity analysis, as approved.

**Mortality (H0)**
- Specification: the same covariates + s(log(1 + age), k = 10), with no profile × age interaction.
- Fit: calibrated; log-age is better than age in years (ΔAIC 7.8).

**Draws:** 4,000 coefficient draws per model, with seeds 9301 and 9302.

**G-computation:** standardised over each outcome cohort's observed joint distribution of exact age, sex, calendar year and state. Every identity holds at point and draw level, and every CI equals the paired-draw quantiles.

## 5. Main results

**Overall marginal estimates** (Figure 1, ST1). Hospitalisation in % / pp; death per 10,000 cases.

| Profile | Hosp risk | Hosp RR | Death risk / 10,000 | Death RR |
|---|---|---|---|---|
| None | 2.8 | 1 | 6.2 | 1 |
| DM | 5.3 | 1.89 (1.70–2.11) | 25.1 | 4.05 (3.03–5.39) |
| HTN | 4.6 | 1.64 (1.50–1.80) | 16.7 | 2.69 (2.24–3.18) |
| CKD | 8.4 | 2.98 (2.50–3.54) | 54.8 | 8.82 (4.88–15.33) |
| DM + HTN | 6.4 | 2.25 (1.92–2.67) | 32.9 | 5.29 (4.38–6.38) |
| DM + CKD | 10.8 | 3.84 (2.58–5.68) | 65.6 | 10.55 (3.78–26.79), 4 deaths |
| HTN + CKD | 12.0 | 4.24 (3.39–5.40) | 85.2 | 13.72 (8.76–21.25) |
| DM + HTN + CKD | 16.2 | 5.72 (4.53–7.20) | 137.5 | 22.12 (14.86–32.38) |

**Age-specific estimates** (Figure 2, ST2)
- **None, hospitalisation:** 12.3% at 1–4 years, falling to 2.0% at 40–59, then 4.9% at ≥ 75.
- **None, death:** 0.03–0.09% below 75; 0.50% at ≥ 75.
- **DM + HTN + CKD at ≥ 75:** hospitalisation 29.0%; death 9.72%.
- **Displayed cells:** 32 for hospitalisation and 17 for mortality, under the ≥ 10 events / ≥ 10 non-events rule.

**Within-count contrasts** (Figure 3, ST3)

| Contrast | Hospitalisation, pp | Death, per 10,000 |
|---|---|---|
| CKD vs HTN | +3.8 | +38.1 |
| HTN + CKD vs DM + HTN | +5.6 | +52.4 |

- These two contrasts are robust to multiplicity in the primary analysis.
- Death DM vs HTN: no multiplicity-adjusted claim (the simultaneous limit is within Monte Carlo error of 0).
- Hospitalisation DM + CKD vs DM + HTN: pointwise only.

## 6. Support and extrapolation (ST8; supplementary figure SF_Support_Contribution)

**Contribution to the overall marginal risk.** The share arising in age × profile cells without adequate empirical support is:

| Profile | Hospitalisation | Death |
|---|---|---|
| DM + HTN + CKD | 55% | 70% |
| DM + CKD | 100% | 100% |
| HTN + CKD | 19% | 68% |
| Single conditions | 6–7% | 7–67% |

**Contribution to the change after all-seven exclusion** (C → D, same v3 target). For DM + HTN + CKD hospitalisation, 70% of the rise arises in age groups below 40 with sparse support:
- 15–39 years alone accounts for 47%;
- the risk there rises from 6.0% to 14.8%, on 8 events.

These two contributions are distinct: a cell can contribute modestly to the overall risk but heavily to its change.

**Standardisation to ages ≥ 40:**
- hospitalisation RRs change by −7% to +10%;
- mortality RRs change by ≤ 2.5%.

## 7. Sensitivity analyses (scripts 95–96; ST4, ST5, ST9, ST11)

**2 × 2 population / all-seven exclusion, change from v2 to v3**

| Outcome | DM + HTN + CKD | Other profiles |
|---|---|---|
| Hospitalisation | +100%, of which +86% from the all-seven refit | +4% to +19% (mostly infant exclusion via the None risk) |
| Death | +41%, of which +33% from the all-seven refit | +5% to +8% |

**Other analyses**
- **All-fourteen exclusion:** ≤ 0.4%.
- **Non-core adjustment:**
  - CKD-containing RRs: −9% to −34%; DM + HTN + CKD −24% (hospitalisation) and −15% (death);
  - non-CKD profiles: ≤ 5.3%;
  - not evidence of confounding per se.
- **Mortality:** endpoint ≤ 3.1%; age scale ≤ 0.7%; k = 20 ≤ 0.5%; interaction models up to 49% (DM + HTN).
- **Hospitalisation:**
  - H2 log-age ≤ 3.4%;
  - k ≤ 0.6%;
  - smoothing ≤ 6.2%;
  - H0 11.7%;
  - ages ≥ 15 8.2%;
  - good-recording state-years 11.7%.
- **Monte Carlo:** 20,000 vs 4,000 draws; limits change by ≤ 5.4% of CI width; no inference changes.

## 8. Conclusions: robust vs sensitive

**Robust (all 48 estimate sets)**
- Every profile has higher risk than None.
- At the same number of conditions, CKD-containing profiles have higher risk than profiles without CKD.

**Robust except under mortality interaction models**
- CKD vs HTN and HTN + CKD vs DM + HTN, including under simultaneous intervals.

**Sensitive**
- The magnitude of DM + HTN + CKD.
- Profile rankings: DM + HTN + CKD ranks first in 93% / 87% of draws, but the hospitalisation ranking reverses when all-seven records are retained.
- Mortality multimorbidity magnitudes under interaction models.
- Sparse profiles (DM + CKD).

**Larger restricted estimates are not assumed to be more accurate.**

## 9. Limitations

1. The restrictions are post hoc. Flagged records are not proven erroneous, and the results apply to ages ≥ 1 year.
2. Rare-profile estimates depend on model extrapolation to sparsely observed ages.
3. Mortality is recorded, not ascertained by follow-up. Outcome missingness is 27.8% for hospitalisation and 8.4% for mortality.
4. The two outcome models use different age scales. H2 misfits single years within 1–4.
5. Residual recording artefacts are possible; the non-core co-recording points to them.
6. Monte Carlo boundary cases exist for two simultaneous limits.
7. The timing audits were run on the v2 population; v3 removes no late or invalid-timing deaths.

## 10. Reproducibility

**Entry point:** `02_Script/run_all_v3.R`. Its blocks are gated by `CHECKPOINT_APPROVALS.csv`:
- `phase1`;
- `table1` (requires Checkpoint 1);
- `phase2_4` (requires Checkpoint 1);
- `phase5_7` (requires Checkpoint 2).

Committing and pushing are never automated.

**Logs:** `logs/` (one log per script, run summaries and session information) and `validation/sessionInfo_*.txt`.

**Environment:** R 4.5.1; mgcv 1.9.3. No OpenMP in this R build, so bam runs single-threaded.

**Provenance:** `MODEL_PROVENANCE.csv` has 32 entries covering 28 distinct model objects; Scenario D and two 4.4 entries reuse the primary and comparator fits. All objects are present locally and git-ignored. It records formulas, fitting n and events, targets, draw counts and seeds, and the dataset and flag md5s.

**Never committed (git-ignored):**
- individual-level data;
- record-level flags (`record_level/`);
- model objects (`models/*.rds`, `sensitivity/models/`);
- standardised-draw files (`*_draws.rds`);
- the cohort cache (`03_Output/cache/`).

**Earlier outputs:** all earlier validated outputs are unchanged (git status clean). The historical noncore-branch outputs restored here are blob-identical to 82bb6db.
