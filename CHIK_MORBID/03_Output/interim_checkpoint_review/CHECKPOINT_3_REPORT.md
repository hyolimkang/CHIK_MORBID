# Checkpoint 3: final figures, tables, cross-output validation

> Location note: relative output paths refer to `03_Output/primary_analysis_v2_84d/`.

**Status: approved 2026-12-01 and committed** on `revision-84d-interim-checkpoints`. It is not merged into `main`.

**Changes made at approval:**
- Figures 1–3 resized for landscape pages, with larger text.
- Figures 1 and 3 now show one decimal place, with death risks and RDs per 10,000 cases.
- The branch `revision-84d-interim-checkpoints` is at 85ff194, the reviewed commit.
- All later work is in the local working tree.

**Read with this report:**
- `FINAL_ANALYSIS_REPORT.md` — full results and limitations;
- `MANUSCRIPT_UPDATE_SUMMARY.md` — text and number changes;
- `FINAL_REVISION_CHECKLIST.md` — status of every item.

## 1. Corrections requested at Checkpoint 2 (done)

| Item | Result |
|---|---|
| Within-count RR CIs (`pm_contrasts()` name shadowing) | Fixed: draw vectors are renamed `rd_draws`/`rr_draws`, and simultaneous RR limits added. Primary (12) and sensitivity (108) tables were regenerated from the saved draws. RR points, all RD columns, and the overall and age-specific estimates are unchanged (< 1e-12). RR limits equal the paired-draw quantiles, and all 120 intervals have non-zero width. The original validated file had the same error: corrected values are in `corrections/original_analysis_within_count_RR_CI_corrected.csv`, and the original file is not modified. Regression tests: static shadowing detector with a positive control, plus functional CI tests (9/9). No other `pm_*` function was affected. |
| Infant HTN concentration (`2_2f`) | Fixed with a vectorised `pct()`. Records: 214 coded exactly 1 day + 207 other = 421. Shares sum to 100% in every dimension. No other script 72–73 output changed. |
| SENS_CHECKS | The committed Checkpoint 2 report already shows 10/10. Scripts 72–75 total 86/86. |
| Model registry | Separates the model-fitting n from the standardisation-target n. For example, the primary model on the ≥ 1-year target has fit n 983,946 and target n 976,225. |
| Missing local object | The infant-exclusion hospitalisation model was recovered by a deterministic refit, which reproduces the saved estimates. All 18 model objects are present locally. |

## 2. Outstanding diagnostics (done)

| Item | Result |
|---|---|
| Infant comorbidity recording | 421 infant HTN records (prevalence 4.84% of 8,696 eligible infants; 1–4 years: 0.42%). Recorded HTN falls with age: 7.8% at 0–6 days, 6.1% at 7–27 days, 5.3% at 28–89 days, 2.9% at 3–5 months, 0.76% at 6–11 months. The pattern is widespread: 22 states (2.1–7.0%), every year (3.3–6.7%), and laboratory and clinical confirmation alike (5.2% vs 4.8%). Co-recording of the other six conditions is elevated (2.6% of infants with HTN have all seven recorded). Missingness is not differential by HTN status. Birth year is consistent wherever recorded. **There is no independent evidence to change the population definition, so infants are retained** (no approval needed). Tables: `diagnostics/infant_data_quality/`, ST7. |
| Mortality log-age k = 10 vs k = 20 | Identical calibration in all seven groups (O/E 0.92–1.06 vs 0.92–1.06). AIC 13,544 vs 13,545. Displayed age-specific risks change by ≤ 1.5% and overall RRs by ≤ 0.6%. **k = 10 is retained.** |
| Draw adequacy | Order-statistic Monte Carlo bounds, plus 16,000 extra draws from the existing fitted models (no refit). Limits change by ≤ 3.1% (pointwise) and ≤ 5.2% (simultaneous) of CI width, and no pointwise inference changes. The only boundary case is the **mortality DM vs HTN simultaneous lower limit** (−0.0010 pp with 4,000 draws, +0.0002 pp with 20,000): it is within Monte Carlo error of 0, so **no multiplicity-adjusted difference is claimed**. 4,000 draws are retained. |

## 3. Final manuscript figures

Sized for **landscape pages** (A4 landscape, about 247 × 160 mm usable). All three are 240 mm wide: Figures 1 and 2 are 240 × 160 mm and Figure 3 is 240 × 95 mm. Each is exported as a vector PDF and a 600-dpi PNG (5,669 px wide), with plotted-value CSVs and standalone legends (docx + md). Text was enlarged for landscape reading (about 30–40%): axis text 9.5–10 pt, titles 11 pt, table and RD values about 9–10 pt. Marker and line weights were scaled to match, and the Figure 1 table columns and the Figure 3 label column were widened to avoid overlap. Each was inspected for clipping, alignment and terminology.

| Figure | File | Key properties verified |
|---|---|---|
| **1** | `figures/Figure1_Marginal_Risk_RR_RD_FINAL` | Two-panel RR forest (A hospitalisation; B death within 84 days), with three aligned columns: marginal absolute risk, marginal RR and marginal RD (95% CI), **all to one decimal place**. Hospitalisation is in % and pp; death risk and RD are **per 10,000 cases**. Unrounded values are in ST1. Profile order, condition-count grouping, reference rows and the sparse marker (DM + CKD death, 4 events) are kept. Counts are moved to ST1. |
| **2** | `figures/Figure2_Age_Specific_Marginal_Absolute_Risk_FINAL` | Three panels in seven age groups. A and B have identical axes and None estimates. Only None is shown at < 1 year. The event-support rule is kept, and lines do not bridge non-displayed groups. No provisional label. 22 / 19 / 18 cells. |
| **3** | `figures/Figure3_Within_Count_Marginal_RD_FINAL` | RDs equal the Figure 1 risk differences exactly. They are shown to one decimal place: hospitalisation in pp, death per 10,000 cases (DM vs HTN 8.3 (2.0 to 16.8); simultaneous −0.1 to 20.8). The legend states the multiplicity caveat. |
| Table 1 | `tables/Table1_REVISED_84d` | Reviewed, not rebuilt. N, events and profiles equal the cohorts. |

## 4. Supplementary inventory (`supplementary/`, `legends/`)

| ID | Content | Files |
|---|---|---|
| SF Flowchart | Cohort selection: 16 reclassified ≠ 1 excluded | `figures/SF_Cohort_Flowchart_84d` |
| SF Timing audits | Mortality (+ by year) and hospitalisation timing. Terminology and overlaps fixed; hospitalisation in seven age groups | `figures/SF_Mortality_Timing_Audit`, `SF_Mortality_Timing_by_Year`, `SF_Hospitalisation_Timing_Audit` |
| SF Calibration | Observed vs fitted by fine age band: H2 and H2 log-age; H0 log-age k = 10 / k = 20 / age | `figures/SF_Model_Calibration_Observed_vs_Fitted` |
| SF Age-specific RRs | Both outcomes, seven groups; sparse and infant cells shown open grey | `figures/SF_Age_Specific_Marginal_RR_*` |
| SF Sensitivity | Overall RRs across all sensitivity models, both outcomes | `figures/SF_Sensitivity_Overall_RR_*` |
| ST1 | Overall marginal estimates + observed cases, events and crude risks (replaces Table 2) | `tables/ST1_*` |
| ST2 | Complete age-specific estimates (112 cells), support class, display and infant flags | `tables/ST2_*` |
| ST3 | Within-count RDs (pointwise + simultaneous) and **corrected** RRs | `tables/ST3_*` |
| ST4 | Sensitivity analyses (fit n, target n, AIC, RRs), including the interaction models | `tables/ST4_*` |
| ST5 | Mortality endpoint × age-scale 2 × 2 and decomposition | `tables/ST5_*` |
| ST6 / ST6a / ST6b | Model specifications, diagnostics and calibration | `tables/ST6*` |
| ST7 | Infant comorbidity recording by age band and age code | `tables/ST7_*` |
| Table 2 crosswalk | Every Table 2 column mapped to Figure 1 / ST1 | `Table2_to_Figure1_ST1_crosswalk.csv` |

**Table 2 can be removed** from the main output set: every column is preserved in Figure 1 or ST1, as checked by scripts 77 and 78.

## 5. Final validation

**286/286 checks pass** (`VALIDATION_RESULTS.csv`):

| Script | Checks |
|---|---|
| 72 cohorts | 33 |
| 73 age / calibration | 21 |
| 74 fit / g-computation | 24 |
| 75 sensitivity | 10 |
| 76 corrections / diagnostics | 17 |
| 77 figures / tables | 19 |
| 78 independent verification | 66 |
| Regression tests | 9 |
| Timing audits | 52 + 35 |

Script 78 re-derives every check from the saved files:
- cohort sizes and outcome classes;
- profile and age reconciliation (including Table 1 and the flowchart);
- identities at point and draw level;
- every CI recomputed from the saved draws (overall, age-specific, contrasts including corrected RRs and simultaneous limits);
- sensitivity registry and target consistency;
- exact agreement of Figures 1–3, ST1–ST3 and the estimate files;
- historical outputs unchanged in git;
- model objects present and reproducing the saved point estimates.

## 6. Unresolved methodological limitations

These are reported in the final report and the manuscript summary, not resolved:
1. **Recorded mortality.** Mortality is surveillance-recorded, so the 84-day endpoint is not complete follow-up.
2. **Missing outcomes.** Hospitalisation status is unknown for 27.8% of eligible cases, and mortality outcome for 8.5%.
3. **Infant comorbidity recording** is of uncertain validity. Infant profile contrasts are not interpreted.
4. **Interaction models.** Mortality age × profile interaction models fit better and move some multimorbidity RRs by up to 42%. The ordering is stable, but magnitudes are model-dependent.
5. **Different age scales** in the two outcome models (diagnostic-driven).
6. **Sparse profiles.** DM + CKD (4 deaths) is imprecise.
7. **Monte Carlo error.** The mortality DM vs HTN simultaneous limit is within Monte Carlo error of 0.
8. **Reconstructed H2.** It was reconstructed on a new platform with aligned original draws (validated to < 1e-9).

## 7. Proposed commit (on approval)

| Will commit | Will NOT commit (git-ignored) |
|---|---|
| Scripts 66, 70 (figure fixes), 72–78 and `tests/` | Individual-level data |
| `primary_models_functions.R` | Model objects (`models/*.rds`, `sensitivity/models/`, `cache/`) |
| Aggregate outputs in `primary_analysis_v2_84d/` (estimates, coefficient draws, figures, tables, legends, diagnostics, validation, docs) | Standardised-risk draw files (`*_draws.rds`) |
| Updated audit figures, tables and reports | The record-level death review list |
| This interim folder | The pre-existing `03_relative_risk.R` modification and `ref/` |
| — | Merging into `main` (only if you ask) |

Commit messages will carry no Claude attribution, as before.
