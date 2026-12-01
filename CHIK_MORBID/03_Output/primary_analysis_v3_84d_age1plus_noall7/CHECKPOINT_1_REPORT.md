# Checkpoint 1: v3 cohort reconstruction, data quality and empirical support

**Status: approved 2026-12-01.** Phase 1 below is as presented for approval; Phases 2–4 have since been run (see `CHECKPOINT_2_REPORT.md`).
- Phases 2–7 are blocked in `run_all_v3.R` until Checkpoint 1 is recorded as approved in `CHECKPOINT_APPROVALS.csv`.
- Nothing has been committed.
- **Branch:** `revision-v3-age1plus-noall7`, created from the validated v2 commit a82394b.

**Validation:** 97 / 97 checks pass, and 15 / 15 regression tests pass.

| Script | Checks |
|---|---|
| 90 | 32 |
| 91 | 46 |
| 92 | 19 |
| `tests/test_v3_functions.R` | 15 regression tests |

Phase 1 was re-run end to end from `run_all_v3.R`. Logs are in `logs/`. All paths below are relative to `03_Output/primary_analysis_v3_84d_age1plus_noall7/`.

**Status of the restrictions:** both restrictions are post hoc and informed by data-quality assessment. The audits below show recording patterns that suggest inaccurate infant comorbidity recording and block-wise completion of the underlying-condition section. They do not establish that any individual flagged record is wrong.

---

## 1. Final cohorts

| | v2 (all ages, all-seven retained) | v3 primary (≥ 1 year, all-seven excluded) | Expected | Agreement |
|---|---|---|---|---|
| Core-3 eligible population | 1,074,796 | **1,065,236** | 1,065,236 | ✅ |
| Hospitalisation: cases / events | 776,072 / 25,363 | **769,108 / 24,134** | from flag overlap | — |
| 84-day mortality: cases / deaths | 983,946 / 1,033 | **975,439 / 992** | 992 deaths | ✅ |
| Unrestricted mortality (sensitivity): cases / deaths | 983,947 / 1,050 | 975,440 / 1,009 | — | — |

**Intermediate targets (after infant exclusion only)** were all reproduced exactly:

| Population | Count |
|---|---|
| Core-3 eligible | 1,066,100 |
| Hospitalisation | 769,720 / 24,153 |
| 84-day mortality | 976,225 / 992 |

**Rules unchanged from v2:**
- confirmed-case definition, calendar period, age decoding, sex eligibility and core-condition recording requirement;
- eight mutually exclusive DM/HTN/CKD profiles;
- calendar year = year of symptom onset, or of notification when onset is missing;
- 84-day interval computed from the recorded onset date. No chikungunya death has a missing onset date.

**Mortality outcome classification:**
- All 16 deaths after day 84 (non-events) and the 1 death recorded before onset (excluded) fall within the retained v3 population.
- The 41 infant deaths within 84 days are removed with the infants.
- No all-seven-positive record had a recorded chikungunya death.

The four v2 cohorts reproduce exactly (`cohorts/`, checks in `validation/91_validation.csv`):
- eligible, hospitalisation, 84-day and unrestricted mortality;
- profile-level cases and events identical to v2 `1_3a`;
- 16 late deaths and 1 invalid-timing death.

## 2. Mutually exclusive exclusions (overlap counted once)

`cohorts/1_3a_restriction_categories_by_cohort.csv`

| Category | Core-3 eligible | Hospitalisation (events) | 84-day mortality (deaths) |
|---|---|---|---|
| Neither (v3, retained) | 1,065,236 | 769,108 (24,134) | 975,439 (992) |
| Infant only (< 1 year) | 8,685 | 6,343 (1,208) | 7,711 (41) |
| All-seven-positive only | 864 | 612 (19) | 786 (0) |
| Both | 11 | 9 (2) | 10 (0) |
| **Total excluded** | **9,560** | **6,964 (1,229)** | **8,507 (41)** |

**Flowchart:** `figures/SuppFigure_Cohort_Flowchart_v3_PRELIMINARY` (PDF + 600-dpi PNG; counts in `cohorts/1_3c_attrition_v3.csv`). It distinguishes:
- the existing eligibility steps;
- one data-quality exclusion box with the three mutually exclusive categories;
- outcome-specific missingness (hospitalisation 296,128; mortality 89,796);
- invalid timing (1, excluded);
- late deaths (16, reclassified, not excluded).

## 3. Flag recovery and validation (script 90)

**Raw files**
- 10 of 11 raw zips are byte-identical to the files used by the historical audits (noncore branch scripts 70 / 84).
- All 11 are identical to the v2 timing audit.
- **Discrepancy: `CHIKBR25.csv.zip` differs at the zip level from the historical audits.** It has been re-packaged: the internal timestamp is 1980-01-01 and it is 6.92 MB vs 6.34 MB. Its content reproduces the historical audit exactly:
  - same row count (253,753);
  - identical code counts for all 21 fields;
  - identical flag totals.
- md5 of the decompressed CSV content is now recorded for every file (`flags/90_raw_file_checksums.csv`).

**Fields and alignment**
- The 14 sign fields (dictionary items 24–37, "Sinais clínicos") and 7 condition fields (items 38–44), all coded 1 = Sim / 2 = Não, were verified against the SINAN dictionary.
- Raw rows align row by row with all 2,362,820 cleaned records on 28 fields, with zero mismatches:
  - dates, including the death date;
  - decoded age, sex, state, residence and notifying municipality;
  - 5 sign fields and 7 conditions;
  - hospitalisation, classification, criterion and evolution.
- 82 out-of-range codes are garbled bytes in a few corrupted CHIKBR21 rows. They match the historical audit, and none falls in a confirmed, eligible or flagged record.

**Flag definitions**
- **`all7_yes`:** all seven raw fields = 1. It is identical, record by record, to the cleaned-value rule (all seven exactly "yes").
- **`all14_yes`:** all fourteen raw sign fields = 1.
- Unknown (9), blank and absent fields never count as yes.
- The five cleaned symptom variables were **not** substituted for the fourteen-field rule (`flags/90_all14_vs_five_cleaned_symptoms.csv`).

**Historical reconciliation:** all 9 flag totals are identical to the historical audits (`flags/90_historical_flag_reconciliation.csv`).

| Flag | Records |
|---|---|
| All-seven: cleaned file / confirmed / eligible | 1,540 / 877 / 875 |
| All-fourteen: cleaned file / eligible | 1,320 / 848 |
| Overlap (all-seven and all-fourteen) | 184 |
| Other records with all seven conditions recorded | 1,926,223 |
| All-fourteen among those other records | 1,136 |

At cohort level, the historical counts also reproduce:
- all-seven: hospitalisation 621 (21 events), unrestricted mortality 796 (0 deaths);
- all-fourteen: hospitalisation 303 (12 events), unrestricted mortality 801 (0 deaths).

Every all-seven-positive record is DM+HTN+CKD.

## 4. Changes by profile

`cohorts/1_3d_profile_changes_A_C_D.csv`

| Profile | Hospitalisation, v2 → v3: N (events) | Crude % | 84-day mortality, v2 → v3: N (deaths) | Crude % |
|---|---|---|---|---|
| None | 668,110 (20,134) → 662,147 (18,952) | 3.01 → 2.86 | 856,342 (511) → 849,089 (470) | 0.060 → 0.055 |
| DM | 12,791 (598) → 12,717 (591) | 4.68 → 4.65 | 15,302 (52) → 15,220 (52) | 0.34 → 0.34 |
| HTN | 67,094 (2,756) → 66,878 (2,745) | 4.11 → 4.10 | 79,511 (227) → 79,248 (227) | 0.29 → 0.29 |
| CKD | 1,379 (124) → 1,368 (122) | 8.99 → 8.92 | 1,640 (12) → 1,628 (12) | 0.73 → 0.74 |
| DM+HTN | 24,338 (1,447) → 24,265 (1,441) | 5.95 → 5.94 | 28,379 (178) → 28,286 (178) | 0.63 → 0.63 |
| DM+CKD | 262 (27) → 260 (27) | 10.3 → 10.4 | 313 (4) → 310 (4) | 1.28 → 1.29 |
| HTN+CKD | 828 (131) → 825 (131) | 15.8 → 15.9 | 924 (22) → 920 (22) | 2.38 → 2.39 |
| **DM+HTN+CKD** | **1,270 (146) → 648 (125)** | **11.5 → 19.3** | **1,535 (27) → 738 (27)** | **1.76 → 3.66** |

**Infant exclusion** removes mainly None-profile cases. It removes 1,182 None hospitalisations and 41 None deaths.

**All-seven exclusion** removes about half of DM+HTN+CKD:
- 49% of the hospitalisation cohort and 52% of the mortality cohort;
- 21 hospitalisations and no deaths.

The removed records are much younger than the retained triple-profile records, with median age 37 vs 65 years. They also have a much lower crude hospitalisation risk: 3.1% (19 / 612) vs 19.3% (125 / 648) (`data_quality/DQ7b`).

Crude DM+HTN+CKD risks therefore roughly double. Much of this is a change in age composition, which the models adjust for. Phase 2 will show how much of it remains after adjustment.

## 5. Data-quality rationale

Figures (vector PDF + 600-dpi PNG, with plotting CSVs, in `data_quality/figures/`):
- `SF_DQ1_Infant_Comorbidity_Recording`;
- `SF_DQ2_All_Seven_Positive_Pattern`.

Population: the v2 core-3 eligible cohort. Denominators are stratum-specific. For the four non-core fields the denominator is "recorded yes or no".

### Infants (DQ1, DQ6, DQ7)

**Implausibly high recorded diabetes and hypertension that fall with age within the first year:**

| Age | Hypertension recorded | Diabetes recorded |
|---|---|---|
| 0–6 days | 7.8% | 3.5% |
| 7–27 days | 6.1% | 3.6% |
| 28–89 days | 5.3% | 3.1% |
| 3–5 months | 2.9% | 1.5% |
| 6–11 months | 0.76% | 0.47% |
| 1–4 years | 0.42% | 0.32% |

**Infant vs 1–4 years:**
- hypertension 4.84% vs 0.42% (11.7×);
- diabetes 2.45% vs 0.32% (7.6×);
- CKD 2.1×;
- the four non-core conditions 1.2–2.2×.

**Exact one-day age code (2001):**
- 2,645 of 8,696 eligible infants (30.4%) are coded exactly one day;
- this is 84.5% of the 0–6-day band.

**These records carry the highest recorded comorbidity:**
- hypertension 8.1%;
- any core condition 9.9%.

**Outcomes:** infants have a high crude hospitalisation risk (19.0%) and 41 deaths within 84 days. These are reported descriptively in the supplement and are not used for profile contrasts.

**Interpretation:** the infant pattern is consistent with inaccurate recording of infant comorbidity, possibly including:
- maternal-condition recording;
- age-coding anomalies, in particular the one-day code.

It is not attributed to maternal immunity.

### All-seven-positive pattern (DQ2–DQ5)

**Number of conditions recorded yes**
- Among records with all seven recorded, the count falls steeply from 0 to 6, then rises at 7.
- 875 records have all seven, against 108 with six and 139 with five (ratio of 7 to 6: 8.1).
- The rise is present in every age group: the ratio is 3.4–13.

**Spread**
- 0.06–0.10% of eligible cases in every year, 2017–2025.
- 26 of 27 states. Among states with ≥ 1,000 cases the range is 0.004% (ES) to 0.14% (GO).
- 309 of 3,776 notifying municipalities.

**Not concentrated in a few reporting sites**
- The top 10 municipalities hold 32.6% of all-seven records.
- If all-seven records were allocated in proportion to eligible cases, the expected share would be 31.4% (95% simulation range 28.6–34.3%).
- The maximum within-municipality rate among municipalities with ≥ 10 such records is 3.4%.

**Age**
- The pattern makes up most of the DM+HTN+CKD profile at young ages: 92% at < 1 year, 90% at 5–14 years, 84% at 15–39 years.
- It is a minority at older ages: 58% at 40–59, 21% at 60–74, 8% at ≥ 75 years.

**Effect on recorded prevalence (before vs after exclusion)**
- Recorded CKD falls by 18–33% below age 60. For example, at 15–39 years it falls from 0.29% to 0.20%.
- The non-core conditions fall by 11–25% below age 60.
- DM and HTN change by < 0.1 percentage point (`DQ4`).

**Outcomes:**
- all-seven-positive records have a crude hospitalisation risk (3.1%) close to that of the retained population (3.1%) and the None profile (2.9%), not that of the retained DM+HTN+CKD records (19.3%);
- they have no deaths (0 / 786).

**Overlap with all-fourteen:**
- 9.5% of all-seven-only records are also all-fourteen-positive (82 / 864);
- of the remaining records, 0.07% are all-fourteen-positive (762 / 1,065,236).

**Interpretation:** together, the rise at seven, the young age profile, the low event rates and the wide geographic spread suggest block-wise completion of the underlying-condition section. Some flagged patients may genuinely have all seven conditions.

## 6. Empirical support in the six reporting groups (v3, Scenario D)

Cells show events / cases. Marks: **s** = sparse (1–9 events or < 10 non-events); **0** = no events.

**Hospitalisation**

| Profile | 1–4 | 5–14 | 15–39 | 40–59 | 60–74 | ≥ 75 |
|---|---|---|---|---|---|---|
| None | 1,621/13,073 | 3,689/65,702 | 6,876/293,837 | 4,106/200,502 | 1,720/69,404 | 940/19,629 |
| DM | 2/29 s | 16/205 | 113/2,206 | 185/5,710 | 154/3,573 | 121/994 |
| HTN | 6/42 s | 15/194 | 281/7,086 | 827/29,481 | 846/21,944 | 770/8,131 |
| CKD | 6/18 s | 16/100 | 33/441 | 24/477 | 15/231 | 28/101 |
| DM+HTN | 0/4 0 | 4/28 s | 57/1,003 | 317/8,557 | 602/10,936 | 461/3,737 |
| DM+CKD | 0/0 0 | 1/6 s | 1/38 s | 8/101 s | 8/70 s | 9/45 s |
| HTN+CKD | 0/0 0 | 1/12 s | 12/87 | 19/283 | 41/238 | 58/205 |
| DM+HTN+CKD | 0/2 0 | 3/7 s | **8/61 s** | 21/159 | 50/262 | 43/157 |

**Chikungunya-attributed death within 84 days**

| Profile | 1–4 | 5–14 | 15–39 | 40–59 | 60–74 | ≥ 75 |
|---|---|---|---|---|---|---|
| None | 16/16,379 | 26/84,132 | 112/374,825 | 97/257,921 | 86/89,825 | 133/26,007 |
| DM | 0/32 0 | 0/259 0 | 5/2,679 s | 7/6,895 s | 9/4,207 s | 31/1,148 |
| HTN | 0/54 0 | 0/240 0 | 10/8,456 | 34/35,152 | 52/25,723 | 131/9,623 |
| CKD | 0/19 0 | 1/136 s | 1/536 s | 0/559 0 | 0/269 0 | 10/109 |
| DM+HTN | 0/8 0 | 0/36 0 | 5/1,163 s | 22/10,113 | 66/12,671 | 85/4,295 |
| DM+CKD | 0/0 0 | 0/7 0 | 0/50 0 | 0/120 0 | 0/77 0 | 4/56 s |
| HTN+CKD | 0/0 0 | 0/14 0 | 1/107 s | 3/332 s | 6/252 s | 12/215 |
| DM+HTN+CKD | 0/2 0 | 0/7 0 | 0/63 0 | 3/187 s | 7/305 s | 17/174 |

**Adequately supported non-reference cells (of 42):**

| Outcome | v3 (D) | ≥ 1 year with all-seven retained (C) |
|---|---|---|
| Hospitalisation | 26 | 27 |
| 84-day mortality | 11 | 11 |

Under the established display rule, 32 hospitalisation cells and 17 mortality cells would be shown.

**The only class change from the all-seven exclusion:** hospitalisation DM+HTN+CKD at 15–39 years moves from adequate (15 / 331) to sparse (8 / 61).

**DM+CKD and DM+HTN+CKD:**
- DM+CKD has no adequately supported cell for either outcome.
- DM+HTN+CKD mortality has one adequately supported cell (≥ 75 years: 17 deaths).
- Neither profile has any case below 5 years except two DM+HTN+CKD cases, and very few below 15 years. Detail: `cohorts/1_5d_support_ckd_profiles.csv`.

## 7. Points for your decision or awareness before Phase 2

1. **Cohorts.** All expected counts were reproduced exactly. There is no discrepancy other than the CHIKBR25 packaging difference in Section 3. **Approval is requested for the cohorts as constructed.**

2. **G-computation support (Phase 3).** The v3 target population (≥ 1 year) puts about half of its weight below age 40 (50.0% for hospitalisation, 50.2% for mortality). Rare profiles have almost no observations there: for example, DM+HTN+CKD has 9 cases below 15 years, and DM+CKD has none below 5 years. Their overall marginal risks will therefore depend on model extrapolation into ages without data. This was already true in v2, and the all-seven exclusion makes it more pronounced for DM+HTN+CKD.
   - **Primary target unchanged:** as instructed, the full v3 population stays the primary target.
   - **Planned addition in Phase 3** (no change to the primary target or estimates):
     - an age-group decomposition of each overall marginal risk: the share of the risk contributed by sparsely supported or empty age × profile cells;
     - a supplementary estimate standardised to the adequately supported age range (≥ 40 years) for comparison.

   Tell me if you prefer a different supplementary target.

3. **Figure 2 (Phase 5).** Under the established rule, hospitalisation DM+HTN+CKD at 15–39 years will no longer be displayed.

## 8. Files

| Path | Content |
|---|---|
| `FINAL_REVISION_CHECKLIST_V3.md` | Status of every task |
| `flags/` | Checksums, dictionary verification, field availability and codes, row-by-row alignment, historical reconciliation, flag counts |
| `cohorts/` | Key counts, restriction categories, timing by category, attrition, profile changes A/C/D, support tables (D, C, A), support changes C vs D, support summary, CKD-profile support |
| `data_quality/` | DQ1–DQ8 tables and the two figures |
| `figures/SuppFigure_Cohort_Flowchart_v3_PRELIMINARY` | Preliminary flowchart |
| `validation/` | Script checks, regression tests, session information |
| `logs/` | Execution logs and run summary |
| `record_level/` | Record-level flags (git-ignored; never committed) |
| `03_Output/cache/v3/` | Individual-level cohort cache (git-ignored) |

**Code**
- `02_Script/v3_functions.R`, `v3_flowchart.R`, `90_v3_flags_raw_audit.R`, `91_v3_cohorts_support.R`, `92_v3_data_quality.R`, `run_all_v3.R`, `tests/test_v3_functions.R`.
- Historical outputs restored read-only from `noncore-adjustment-sensitivity` (82bb6db): `noncore_adjustment_sensitivity/`, `all_seven_yes_restricted_sensitivity/`, `all14_clinical_signs_sensitivity/`.

**Correction made during Phase 1.** The new percentage helper `v3_pct()` returned a single recycled value when given a scalar denominator. This is the same class of error as the v2 `2_2f` issue.
- It was caught by a validation check in script 92.
- It was fixed by recycling both arguments, and the same fix was applied to `v3_wilson()`.
- It is now covered by regression test V1.
- Scripts 91–92 were re-run. The only affected output, `pct_of_cohort` in `1_3a`, was regenerated.
