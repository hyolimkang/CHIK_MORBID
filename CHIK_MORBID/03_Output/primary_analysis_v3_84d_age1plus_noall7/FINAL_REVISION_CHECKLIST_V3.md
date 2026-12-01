# FINAL_REVISION_CHECKLIST_V3: integrated v3 primary analysis

**Primary analytical population (v3):**
- confirmed core-3 eligible chikungunya cases (v2 rules);
- aged ≥ 1 year;
- without the all-seven-positive underlying-condition recording pattern.

**Outcomes:**
- hospitalisation: unrestricted SINAN-recorded hospitalisation;
- mortality: SINAN-recorded chikungunya-attributed death within 84 days of symptom onset.

**Status of the restrictions:** both are post hoc and informed by data-quality assessment. They are not pre-specified exclusions, and the flagged records are not confirmed errors.

| | |
|---|---|
| **Branch** | `revision-v3-age1plus-noall7`, created 2026-12-01 from `revision-84d-interim-checkpoints` at a82394b (validated v2). |
| **Output directory** | `03_Output/primary_analysis_v3_84d_age1plus_noall7/` |
| **Preserved, read-only** | `primary_models_H2_H0_final/`, `primary_models_H2_H0_revision1/`, `primary_analysis_v2_84d/`, `tables/`, `figures/`, and the three historical sensitivity directories restored from `noncore-adjustment-sensitivity` at 82bb6db: `noncore_adjustment_sensitivity/`, `all_seven_yes_restricted_sensitivity/`, `all14_clinical_signs_sensitivity/`. |
| **Script numbers** | 66–81 and 84–87 are used, with different meanings, on the two existing branches. v3 uses **90–99** plus `v3_functions.R` and `run_all_v3.R`. Historical scripts are not copied: their logic is re-implemented and their outputs are kept as references. |

**Last updated:** 2026-12-01 (Checkpoints 1, 2 and 3 approved; committed and pushed to `revision-v3-age1plus-noall7`; not merged into `main`).

Status key: ✅ done and validated · 🔄 in progress · ⏸ awaiting checkpoint approval · ⬜ not started · ➖ not done by design

## 0. Setup

| Task | Status | Script | Output | Validation | Unresolved issues |
|---|---|---|---|---|---|
| Review both branches, existing outputs, reports, functions | ✅ | — | this checklist | — | — |
| Create v3 branch from validated v2 | ✅ | — | `revision-v3-age1plus-noall7` | — | — |
| Restore historical sensitivity outputs (read-only references) | ✅ | — | three historical directories (untracked until approved commit) | — | — |
| Shared v3 functions (reuse corrected `pm_contrasts()`; vectorised `v3_pct()`) | ✅ | `v3_functions.R`, `v3_flowchart.R` | — | 15 / 15 regression tests (`tests/test_v3_functions.R`, incl. the v2 tests) | `v3_pct()` scalar-denominator error found and fixed during Phase 1 (regression test V1) |
| Execution entry point with checkpoint gates, logs, session info | ✅ | `run_all_v3.R` | `logs/`, `CHECKPOINT_APPROVALS.csv` | Phase 1 run end to end; Phases 2–7 blocked | — |

## Phase 1. Cohort reconstruction and data-quality assessment

| Task | Status | Script | Output | Validation | Unresolved issues |
|---|---|---|---|---|---|
| 1.1 Reproduce v2 cohorts (1,074,796; 776,072 / 25,363; 983,946 / 1,033) | ✅ | 91 | `cohorts/` | exact, incl. 16 late / 1 invalid and v2 profile counts | — |
| 1.2 Raw checksums, field availability, coding, record alignment | ✅ | 90 | `flags/` | 10 / 11 zips identical to historical audits, 11 / 11 to v2; 231 file × field code counts identical; 28 / 28 row-by-row alignment checks | CHIKBR25 zip re-packaged (content verified identical) |
| 1.2 `all7_yes` (seven fields explicitly yes) and `all14_yes` (fourteen raw fields = 1) | ✅ | 90 | `record_level/` (git-ignored); `flags/` aggregates | raw = cleaned rule, record by record; 9 / 9 historical totals identical | — |
| 1.2 Every all-seven record is DM+HTN+CKD | ✅ | 90, 91 | — | eligible, hospitalisation, mortality | — |
| 1.3 Restricted cohorts; mutually exclusive attrition (infant only / all-seven only / both / neither) | ✅ | 91 | `cohorts/1_3a`, `1_3c` | partitions; overlap counted once | — |
| 1.3 Reconciliation targets (1,066,100; 1,065,236; 769,720 / 24,153; 976,225 / 992) | ✅ | 91 | `cohorts/1_0_key_counts.csv` | all exact; final hospitalisation 769,108 / 24,134; mortality 975,439 / 992 | — |
| 1.4 Data-quality tables (DQ1–DQ8) | ✅ | 92 | `data_quality/` | partitions; shares sum to 100; stratum-specific denominators | — |
| 1.4 Data-quality supplementary figures | ✅ | 92 | `data_quality/figures/SF_DQ1_*`, `SF_DQ2_*` | visually inspected | — |
| 1.5 Empirical support, six age groups; sparse-cell changes | ✅ | 91 | `cohorts/1_5a`–`1_5e` | groups partition cohorts | Rare profiles almost unobserved below 40 years (g-computation extrapolation; Phase 3) |
| 1.5 Preliminary attrition table and updated flowchart | ✅ | 91 | `cohorts/1_3c_attrition_v3.csv`; `figures/SuppFigure_Cohort_Flowchart_v3_PRELIMINARY` | counts reconcile; visually inspected | Final version in Phase 5 |
| **CHECKPOINT 1** | ✅ | — | `CHECKPOINT_1_REPORT.md` | 97 / 97 script checks; 15 / 15 regression tests | Approved 2026-12-01 |

## Phase 2. Primary model fitting and diagnostics (Checkpoint 1 approved 2026-12-01)

| Task | Status | Script | Output | Validation | Unresolved issues |
|---|---|---|---|---|---|
| 2.1 Hospitalisation H2 refit on the v3 cohort (769,108 / 24,134) | ✅ | 93 | `models/hospitalisation_H2_v3.rds` (git-ignored) | fitted to v3 rows (row by row); formula = validated H2 | — |
| 2.2 Mortality H0, s(log1p(age), k = 10), refit on the v3 cohort (975,439 / 992) | ✅ | 93 | `models/mortality_H0_84d_v3.rds` (git-ignored) | as above | — |
| 2.3 Convergence, warnings, EDF, k-check, covariance, calibration (overall, six groups, fine bands, profile, profile × age, sex, year), smooths, sparse-data behaviour | ✅ | 93 | `diagnostics/2_3a`–`2_3h`; `diagnostics/figures/` | converged; only benign warnings (no OpenMP; repeated 1-d smooths by design); covariance positive definite | H2 (age scale): six-group calibration adequate (O/E 0.99–1.01), but fine-band misfit at 1–4 years (age 1 O/E 1.22; χ² p = 0.0001); mortality log-age k-check p = 0.005 (k = 20 in 4.4) |
| 2.3 Mortality age vs log-age; hospitalisation H2 vs log-age H2 (identical cohorts) | ✅ | 93 | `diagnostics/2_3a`, `2_3c`, `2_3e` | ΔAIC: mortality age +7.8; H2 log-age −44.9 (fine-band p ≈ 1) | Specification retained (no substantial inadequacy for reported estimands); H2 log-age quantified in 4.4 and raised at Checkpoint 2 |
| 2.4 4,000 new coefficient draws per model; seeds 9301 / 9302; provenance | ✅ | 93 | `estimates/coefficient_draws_*_v3.rds`; `models/model_provenance_93.csv` | reproducible from seed; cohort digests recorded | — |

## Phase 3. G-computation

| Task | Status | Script | Output | Validation | Unresolved issues |
|---|---|---|---|---|---|
| Overall risks, RR, RD; six-group age-specific estimates with support and display flags | ✅ | 94 | `estimates/overall_marginal_*`, `age_specific_marginal_estimates.csv` | identities < 1e-12; CIs = paired-draw quantiles; individual-level check | — |
| Within-count contrasts, pointwise and Bonferroni (corrected `pm_contrasts()`) | ✅ | 94 | `estimates/within_count_marginal_RDs.csv` | reconcile with marginal risks; RR intervals non-degenerate | Mortality DM vs HTN simultaneous lower limit +0.0002 pp (Monte Carlo boundary; 4.5) |
| Support of the target; dependence on poorly supported age regions; supplementary ≥ 40-year target | ✅ | 94 | `estimates/support_decomposition_*`, `supplementary_age40plus_*` | contributions sum to overall | Rare-profile risks rely substantially on sparse / no-event cells (see Checkpoint 2) |
| Rankings; original vs v2 vs v3 | ✅ | 94 | `estimates/profile_ranking_metrics.csv`, `comparison_*` | — | — |

## Phase 4. Sensitivity analyses

| Task | Status | Script | Output | Validation | Unresolved issues |
|---|---|---|---|---|---|
| 4.1 2 × 2 (all ages / ≥ 1 year × all-seven retained / excluded), own target and common Scenario D target | ✅ | 95 | `sensitivity/scenario_2x2_*`, `triple_profile_change_by_age_*` | A reuse verified row by row and reproduces v2 exactly; C first 1,000 draws reproduce v2; decomposition multiplies out | DM+HTN+CKD increase driven by the all-seven refit; for hospitalisation 70% from poorly supported young strata |
| 4.2 All-fourteen exclusion within Scenario D | ✅ | 96 | `sensitivity/all14_*` | removed = 247 / 8 (hosp), 719 / 0 (death); 86 already excluded | RRs ≤ 0.42%; kept as sensitivity |
| 4.3 Non-core adjustment, complete-case Models A / B | ✅ | 96 | `sensitivity/noncore_*` | identical complete-case samples; same target | CKD-profile RRs −9% to −34% (DM+HTN+CKD −24% / −15%); peptic-ulcer OR implausible (recording) |
| 4.4 Unrestricted mortality, identical-cohort endpoint, age vs log-age, k = 20, interaction models, H2 log-age, script-63 hospitalisation specifications | ✅ | 95 | `sensitivity/sensitivity_*` | identities; all converged | Mortality interaction models change multimorbidity RRs by up to 49% |
| 4.5 Monte Carlo assessment (20,000 draws) | ✅ | 96 | `sensitivity/monte_carlo/` | no inference changes 4,000 vs 20,000 | Simultaneous limits at the Monte Carlo boundary: mortality DM vs HTN; hospitalisation DM+CKD vs DM+HTN |
| **CHECKPOINT 2** | ✅ | — | `CHECKPOINT_2_REPORT.md` | 192 / 192 checks (scripts 90–96); 15 / 15 regression tests | Approved 2026-12-01: H2 retained on age scale; ≥ 60-year standardisation deferred |

## Phase 5. Final figures and tables (Checkpoint 2 approved 2026-12-01)

| Task | Status | Script | Output | Validation | Unresolved issues |
|---|---|---|---|---|---|
| Figure 1 (overall risk / RR / RD; one decimal; death per 10,000; landscape 240 × 160 mm) | ✅ | 98 | `figures/Figure1_Marginal_Risk_RR_RD_v3.{pdf,png}` + plotted values + legend | = estimates; displayed text = rounded estimates (98, 99); inspected | — |
| Figure 2 (three panels; six age groups; display rule) | ✅ | 98 | `figures/Figure2_Age_Specific_Marginal_Absolute_Risk_v3.*` | A/B identical axes and None; 32 / 17 displayed cells; lines adjacent only; inspected | DM+CKD never displayed |
| Figure 3 (within-count RDs) | ✅ | 98 | `figures/Figure3_Within_Count_Marginal_RD_v3.*` | RD = Figure 1 differences; inspected | Legend caveats: death DM vs HTN (Monte Carlo); hospitalisation DM+CKD vs DM+HTN (pointwise only, sparse) |
| Table 1 (v3 cohorts; descriptive) and Study population paragraph | ✅ (2026-12-01; preserved, not regenerated) | 97 | `tables/Table1_v3.*`, `Study_population_paragraph_v3.md` | 22 / 22; independently re-verified by 99 | — |
| Flowchart (final; late deaths in footnote) | ✅ | 98 (`v3_flowchart.R`) | `figures/SuppFigure_Cohort_Flowchart_v3_FINAL`, `supplementary/figures/SF_Cohort_Flowchart_v3` | counts = `cohorts/1_3c`; inspected | — |
| Supplementary tables ST1–ST11 | ✅ | 98 | `supplementary/tables/` | ST1–ST3 = estimates (98, 99) | — |
| Supplementary figures (data quality, timing audits, calibration, smooths, extrapolation, age-specific RRs, support contributions, sensitivity forests) | ✅ | 92, 93, 98 | `supplementary/figures/` | inspected | Timing audits on the v2 population (note in `legends/`) |
| Legends (docx + md) | ✅ | 98 | `legends/` | present | — |

## Phase 6. Manuscript update summary

| Task | Status | Script | Output | Validation | Unresolved issues |
|---|---|---|---|---|---|
| `MANUSCRIPT_UPDATE_SUMMARY_V3.md` (section-specific changes, v3 numbers) | ✅ | — | root | numbers from validated v3 files | Manuscript text itself not in the repository |

## Phase 7. Independent validation and reproducibility

| Task | Status | Script | Output | Validation | Unresolved issues |
|---|---|---|---|---|---|
| Independent verification (flags, cohorts, Table 1, models, draws, g-computation, CIs, figures / tables, sensitivity, preservation) | ✅ | 99 | `validation/99_validation.csv` | 57 / 57 | — |
| Regression tests (within-count RR CI; percentage vectorisation; flag rules; shadowing detector) | ✅ | `tests/test_v3_functions.R` | `validation/tests_v3_functions.csv` | 15 / 15 | — |
| `VALIDATION_RESULTS.csv`, `MODEL_PROVENANCE.csv` | ✅ | 99 | root | 311 / 311; 32 entries (28 model objects), all present | — |
| `FINAL_ANALYSIS_REPORT_V3.md`, `CHECKPOINT_3_REPORT.md` | ✅ | — | root | — | — |
| Entry point `run_all_v3.R` (checkpoint gates; Phases 5–7 block re-run) | ✅ | — | `logs/` | exit 0 | Phases 2–4 not re-run end to end (no refitting, as instructed); each script was executed with logs |
| **CHECKPOINT 3** (stop before commit / push) | ✅ | — | `CHECKPOINT_3_REPORT.md` | — | Approved 2026-12-01; committed and pushed (no merge into `main`) |
| ≥ 60-year standardisation | ➖ | — | — | — | Deferred (instruction) |
