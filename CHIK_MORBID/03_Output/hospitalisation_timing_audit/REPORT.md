# Timing of hospital admission after symptom onset, and whether the hospitalisation outcome needs a time restriction

Script: `02_Script/70_hospitalisation_timing_audit.R` (descriptive only; no model was refitted and no manuscript output was changed).
Outputs: `03_Output/hospitalisation_timing_audit/` (tables `tables/`, figure `figures/`, plotting data `figure_data/`, legend `legends/`, checks `validation/`).
Run date: 2026-11-30; updated 2026-12 to the final seven age groups (<1, 1–4, 5–14, 15–39, 40–59, 60–74, ≥75; approved at checkpoint 1). The age tables, the age group × sex strata of the Mantel–Haenszel comparisons and figure panel B were regenerated; the conclusions are unchanged. All 35 validation checks pass (`validation/validation_checks.csv`).
Companion to the mortality timing audit (`03_Output/mortality_timing_audit/REPORT.md`).

## Bottom line

- **Admissions happen early.** Of the 19,371 hospitalisations with valid dates, the median time from symptom onset (`DT_SIN_PRI`) to admission (`DT_INTERNA`) is **3 days (IQR 1–7)**. The share admitted within each window is:

  | Within 7 d | 14 d | 28 d | 84 d | 168 d |
  |---|---|---|---|---|
  | 80.6% | 91.5% | 96.4% | 99.4% | 99.8% |

- **Hospitalisation is recorded at notification, not during follow-up.** Of admissions with both dates, 95.6% happened on or before the notification date (median −1 day). Deaths are different: they occur after notification and depend on follow-up until case closure. A window on hospitalisation would not set a follow-up horizon. It would exclude patients who reached hospital late after their recorded onset.
- **The admission date is often missing, and more often in None.** 80.1% of hospitalisations have an admission date (72.8–84.5% by year). Completeness is lower for None (78.9%) than for any comorbidity profile (83.4–89.5%). Excluding undated hospitalisations, which a strict restriction would require, therefore inflates every age–sex-adjusted RR vs None by **10–16%**, with or without a window.
- **A window that keeps undated hospitalisations as events changes almost nothing.** The largest change in any profile's Mantel–Haenszel (age group × sex) RR vs None is:

  | Window | 14 d | 28 d | 84 d |
  |---|---|---|---|
  | Max RR change | 2.7% | 2.8% | 1.2% |

  Only a 7-day window changes RRs materially (9.9%), and it would discard 15% of events.
- **Late admissions are not spread evenly across profiles or ages.** The share admitted after 28 days is 3.4% in None and 2.9–5.9% in the other profiles, with overlapping CIs. The medians are 3–4 days in every age group and profile. Late intervals are enriched for the chronic clinical form (about 21% beyond 84 days vs 2% within 7 days). Signs of date-entry error are rare (0.1% of intervals fall within 3 days of a whole year).
- **Recommendation: no time restriction for the primary hospitalisation outcome.** Do not transfer the 84-day mortality cut-off: it would remove 116 events (0.5%) and has no rationale here. If co-authors want an acute-phase sensitivity analysis, use **admission within 14 days of onset, with undated hospitalisations kept as events**. That would reclassify 1,647 events (6.5%) and requires refitting H2.

## 1. Cohort and data

- **Cohort:** `pm_build_cohorts()$hosp` (the hospitalisation_H2 cohort of script 62).
  - N = 776,072 and 25,363 hospitalisations, both reproduced.
  - All eight profile Ns and event counts match the script-62 reconciliation.
- **Admission date:** `DT_INTERNA` is not carried into the cleaned file. It was read from the raw `CHIKBR*.csv.zip` files using script 02's file order, parser and record filter. It was then row-aligned to the cleaned file and checked on five cleaned date columns, the source year and the `HOSPITALIZ` recode (1 = yes, 2 = no, 9 = unknown); all were identical.
- **Raw-field quality** (`tables/01a`):
  - The 2015 and 2016 files have no `HOSPITALIZ` or `DT_INTERNA` column. This does not affect the cohort, which starts in 2017.
  - In 2017–2025 every non-blank `DT_INTERNA` value is an ISO date and parses.
  - Only 9 non-hospitalised cohort records carry an admission date; they are reported and not used.
- **Interval definition:** `date_admission − date_onset`, where `date_onset` is the cleaned `DT_SIN_PRI`. `event_date` is not used. No hospitalisation with an admission date lacked an onset date, so no imputation question arises.

## 2. Completeness and chronology (hospitalisations, n = 25,363)

| Class | n | % |
|---|---|---|
| Valid interval (admission on or after onset) | 19,371 | 76.4 |
| Admission date missing | 5,036 | 19.9 |
| Onset date missing (admission recorded) | 0 | 0.0 |
| Admission before onset (negative interval) | 956 | 3.8 (4.7% of dated) |

**By year of onset** (`tables/03a`; Figure panel D): admission-date completeness was 82.1% (2017), 72.8% (2018), 82.3% (2019), 82.3% (2020), 78.8% (2021), 77.4% (2022), 77.3% (2023), 79.9% (2024) and 84.5% (2025). There is no trend that would make a restriction behave differently by year. The share beyond 28 days is somewhat higher in 2017–2019 and 2021 (4.0–5.6%) than in 2022–2025 (2.7–3.1%).

**By group:** completeness is lowest at ages 15–59 (73.6–76.1%) and highest in children under 5 and at ≥75 years (88.5–90.8%). By profile it is 78.9% in None and 83.4–89.5% in the comorbidity profiles.

**Chronology flags** (`tables/05b`):

| Flag | n | Denominator |
|---|---|---|
| Admission after case-closure date | 38 | 19,093 |
| Admission after a recorded death date | 14 | 1,150 |
| Admission after the file snapshot | 0 | — |
| Admission before 2015 | 8 | — |
| Interval within ±3 days of a whole number of years | 21 (0.1%) | — |
| Admission in a different calendar year from onset | 187 (0.9%) | — |

**Negative intervals** (956) have a median of −5 days. Their admission precedes notification by a median of 10 days. This fits symptom onset during an ongoing hospital stay as well as date error. They are most common in infants (8.4% of dated) and in CKD, HTN + CKD and DM + HTN + CKD (6.9–9.6%). In neonates this would fit in-hospital onset after perinatal (mother-to-child) infection, but this is an interpretation and was not tested.

## 3. Distribution of time to admission

Overall (`tables/04a`, `04g`):

| Statistic | Value |
|---|---|
| Median (IQR) | 3 days (1–7) |
| P90 / P95 / P99 | 13 / 21 / 61 days |
| Day 0 | 2,871 (14.8%) |
| Maximum | 569 days |

| Window | Within, % | Beyond, n (%) |
|---|---|---|
| 7 days | 80.6 | 3,761 (19.4) |
| 14 days | 91.5 | 1,647 (8.5) |
| 28 days | 96.4 | 698 (3.6) |
| 84 days | 99.4 | 116 (0.6) |
| 168 days | 99.8 | 35 (0.2) |

**By age group** (seven groups; `tables/04b`; panel B). Valid intervals; Wilson 95% CI for the share beyond 28 days.

| Age | Valid n | Median (IQR) | >14 d % | >28 d % (95% CI) | >84 d % |
|---|---|---|---|---|---|
| <1 | 1,006 | 3 (1–5) | 4.9 | 2.1 (1.4–3.2) | 0.4 |
| 1–4 | 1,421 | 4 (2–7) | 6.8 | 2.3 (1.7–3.2) | 0.3 |
| 5–14 | 3,070 | 4 (1–6) | 8.7 | 3.5 (2.9–4.2) | 0.5 |
| 15–39 | 5,376 | 3 (1–6) | 8.3 | 3.6 (3.1–4.1) | 0.7 |
| 40–59 | 3,891 | 3 (1–7) | 10.1 | 4.5 (3.8–5.1) | 0.8 |
| 60–74 | 2,574 | 3 (1–7) | 9.4 | 4.0 (3.3–4.8) | 0.5 |
| ≥75 | 2,033 | 3 (1–6) | 7.8 | 3.4 (2.7–4.3) | 0.5 |

**By profile** (`tables/04c`; panel C):

| Profile | Valid n | Median (IQR) | >14 d % | >28 d % (95% CI) | >84 d % |
|---|---|---|---|---|---|
| None | 15,142 | 3 (1–6) | 8.2 | 3.4 (3.1–3.7) | 0.6 |
| DM | 483 | 3 (1–7) | 9.7 | 4.1 (2.7–6.3) | 1.0 |
| HTN | 2,215 | 4 (1–7) | 9.7 | 4.4 (3.6–5.4) | 0.8 |
| CKD | 102 | 4 (1–7) | 9.8 | 5.9 (2.7–12.2) | 2.0 |
| DM + HTN | 1,181 | 4 (1–7) | 10.3 | 3.9 (2.9–5.2) | 0.6 |
| DM + CKD | 23 | 5 (1–7) | 4.3 | 0.0 (0.0–14.3) | 0.0 |
| HTN + CKD | 104 | 3 (1–7) | 8.7 | 2.9 (1.0–8.1) | 1.0 |
| DM + HTN + CKD | 121 | 4 (1–7) | 8.3 | 5.8 (2.8–11.5) | 0.0 |

**Age × profile** cells are in `tables/04d`. Percentiles are flagged as not interpretable below 10 valid intervals. No cell with at least 10 valid intervals has a median above 6 days.

**By clinical form** (`tables/04e`): chronic-form hospitalisations (n = 636) start later (median 5 days, P95 83 days; 14.4% beyond 28 days) than acute-form ones (median 3 days; 3.3% beyond 28 days).

## 4. What the long intervals are (`tables/05a`)

| Band | n | Admission vs notification, median days | Chronic form % | Year-error signature % |
|---|---|---|---|---|
| 0–7 d | 15,610 | −1 | 1.9 | 0 |
| 8–14 d | 2,114 | −1 | 3.3 | 0 |
| 15–28 d | 949 | −1 | 4.9 | 0 |
| 29–84 d | 582 | −1 | 8.0 | 0 |
| 85–168 d | 81 | −2 | 21.5 | 0 |
| >168 d | 35 | −3 | 20.6 | 5.7 |

In every band the admission falls at about the time of notification. Long intervals therefore mean a long gap between recorded onset and presentation (delayed presentation, a chronic-phase admission, or an onset date set too early). They do not mean admissions occurring long after the case entered surveillance. Fewer than 4% of admissions in any band fall after case closure.

## 5. Would a restriction change the results? (`tables/06a–06c`)

Two ways to handle hospitalisations whose timing cannot be classified (undated or negative, n = 5,992):

- **Kept as events:** the cohort is unchanged and only dated admissions beyond the window become non-events.
- **Excluded:** undated or negative hospitalisations are removed from the cohort.

The RRs below are crude and Mantel–Haenszel (age group × sex) risk ratios vs None, used only to see whether a window reclassifies events unevenly across profiles. They are not substitutes for the model-based estimates.

| Approach | Window | Events | Reclassified | Max change in MH RR vs unrestricted |
|---|---|---|---|---|
| Kept as events | Unrestricted | 25,363 | 0 | — |
| Kept as events | ≤7 d | 21,602 | 3,761 | 9.9% (DM + CKD) |
| Kept as events | ≤14 d | 23,716 | 1,647 | 2.7% (DM + CKD) |
| Kept as events | ≤28 d | 24,665 | 698 | 2.8% (DM + CKD) |
| Kept as events | ≤84 d | 25,247 | 116 | 1.2% (CKD) |
| Kept as events | ≤168 d | 25,328 | 35 | 0.6% (HTN + CKD) |
| Excluded | Unrestricted | 19,371 | 0 | 15.9% (all profiles +10–16%) |
| Excluded | ≤28 d | 18,673 | 698 | 20.3% |

- **Kept as events:** excluding the sparse DM + CKD profile (27 events), the RR changes at 14 and 28 days are at most 2.3%.
- **Excluded:** every RR rises (DM 1.12×, HTN 1.12×, CKD 1.11×, DM + HTN 1.14×, DM + CKD 1.16×, HTN + CKD 1.10×, DM + HTN + CKD 1.14×). This happens because admission dates are missing more often for None hospitalisations than for comorbid ones.
- **By age** (kept as events): the share of hospitalisations reclassified at 14 days ranges from 4.0% (<1) to 7.1% (5–14 and 40–59). At 28 days it ranges from 1.7% to 3.1%.

## 6. Answers to the evaluation questions

1. **Is `DT_INTERNA` available and complete across years?** It is present in every file from 2017 onward and is well formatted. It is recorded for 80.1% of hospitalisations (72.8–84.5% by year), without a trend. Its absence is not random: completeness is lower for None and for ages 15–59.
2. **How long from onset to admission?** Short: median 3 days, 91.5% within 14 days, 96.4% within 28 days. The distribution is very similar across age groups and profiles.
3. **Is a restriction warranted?** No, for the primary analysis. There are four reasons:
   - (a) Admission almost always precedes or coincides with notification, so hospitalisation is ascertained at entry. A window would not fix a follow-up horizon, unlike the 84-day mortality proposal.
   - (b) Any window either leaves a fifth of events unclassified (kept as events), or drops them and biases RRs upward through differential missingness (excluded).
   - (c) With undated events kept, windows of 14 days or longer change adjusted RRs by less than 3%.
   - (d) Admissions after 28 days are a small, plausible group (late presentation, chronic phase) with few signs of date error.
4. **Should the 84-day mortality cut-off be reused?** No. It reclassifies 116 events (0.5%). Its rationale (delayed deaths, a fixed horizon for a follow-up outcome) does not apply to an outcome recorded at notification.
5. **If a sensitivity analysis is wanted:** use ≤14 days (acute phase), with undated hospitalisations kept as events and the number reclassified reported. The Brazilian Ministry of Health's clinical-management guidance describes an acute phase of up to 14 days (reference to be confirmed before citing). A ≤28-day window gives practically the same answer. Either requires refitting H2 with the restricted outcome and rerunning g-computation, which was not done here.

## 7. Limitations

- The RR comparisons in Section 5 are crude or Mantel–Haenszel (age × sex) and do not reproduce the GAM-based marginal estimates. They gauge differential reclassification only.
- `DT_INTERNA` records one admission. Readmissions and length of stay are not available.
- Onset dates are self-reported or clinician-recorded. Part of the long tail and of the negative intervals is onset-date error that cannot be separated from true late presentation.

## Files

| File | Content |
|---|---|
| `tables/00_key_numbers.csv` | Headline numbers |
| `tables/01a_raw_DT_INTERNA_quality_by_file.csv` | Raw `HOSPITALIZ` / `DT_INTERNA` counts and format checks per file |
| `tables/03a`, `03b` | Completeness and timing by onset year and by source file |
| `tables/04a`–`04g` | Overall, age group, profile, age × profile, clinical form, interval bands, cumulative % by day |
| `tables/05a`, `05b` | Anatomy of interval bands; chronology flags |
| `tables/06a`–`06c` | Restriction scenarios by profile, scenario summary, reclassification by age |
| `figures/Figure_hospitalisation_timing_audit.{pdf,png}` | Four-panel supplementary figure (183 mm, vector PDF and 600-dpi PNG) |
| `figure_data/` | Plotting data for every panel |
| `legends/Figure_hospitalisation_timing_audit_title_legend.{docx,md}` | Title and legend |
| `validation/validation_checks.csv`, `sessionInfo_70.txt` | 35 checks; session info |
