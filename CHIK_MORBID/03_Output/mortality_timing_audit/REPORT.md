# Timing of chikungunya-attributed deaths and feasibility of an 84-day mortality endpoint

Script: `02_Script/66_mortality_timing_audit.R` (descriptive only; no model was refitted and no manuscript output was changed).
Outputs: `03_Output/mortality_timing_audit/` (tables `tables/`, figures `figures/`, plotting data `figure_data/`, legends `legends/`, checks `validation/`).
Run date: 2026-11-30. All 52 validation checks pass (`validation/validation_checks.csv`).

## Bottom line

- SINAN-recorded chikungunya-attributed deaths happen early. Among the 1,049 deaths with valid dates, the median interval from symptom onset to death is 12 days (IQR 6–25). 98.5% occurred within 84 days and 99.8% within 168 days.
- An 84-day restriction would remove **17 of 1,050 events (1.6%)**: 16 deaths after day 84 and 1 death recorded before onset. No comorbidity profile loses more than 3 events. The sparse profiles (CKD, DM + CKD, HTN + CKD) lose none.
- Late deaths are **not** concentrated in CKD- or DM-containing profiles. Eleven of the 16 are in the None profile. The counts are too small to support any profile comparison.
- The 84-day endpoint **does not create a true fixed-horizon outcome**. SINAN closes most cases before day 84: the median closure of cured cases is 35 days after onset, and only 14.8% close on or after day 84. Survival to day 84 is therefore undocumented for most non-events. The 84-day and unrestricted endpoints rest on the same closure-based ascertainment.
- **Recommendation:** keep the unrestricted SINAN-recorded endpoint as primary. Add the 84-day endpoint as a pre-specified sensitivity analysis. A 168-day comparator adds nothing (it differs from the unrestricted endpoint by 3 events) and introduces administrative censoring for late-2023 cases.

## 1. Cohort reconstruction

The cleaned 2015–2025 file was not on this computer. It was rebuilt from the raw SINAN zips with the unchanged `02_clean_chik_sinan_brazil.R`, run in a scratch project root so that no tracked file was overwritten. `CHIKBR25.csv.zip` was downloaded from the Ministry of Health open-data mirror on 2026-11-30.

The rebuilt data reproduce the primary analysis exactly:

- eligible population: 1,074,796
- mortality cohort: 983,947
- chikungunya-attributed deaths: 1,050
- all eight profile Ns and profile event counts match
- the EVOLUCAO cross-tabulation matches
- the state × year summary produced by script 02 is byte-identical to the tracked `01_Data/chik_comorb_state_year_2015_2025.csv`

The RDS md5 (`b19d…`) differs from the provenance record (`f243…`). This is expected: serialisation differs across R versions and platforms, and the contents match. No discrepancies remain.

The audit uses `pm_build_cohorts()` and then attaches the original cleaned dates using the same filter. Row identity with the function's output is verified. `DT_DIGITA` (date of first data entry) was read from the raw files and row-aligned by matching five date columns and the source year.

## 2. Date completeness and chronology (chikungunya-attributed deaths, n = 1,050)

| Check | n |
|---|---|
| Missing onset date | 0 |
| Missing death date | 0 |
| Death before onset (invalid) | 1 (death 26 days before onset; excluded from timing, kept as unresolved) |
| Death on day 0 | 22 (2.1%), retained |
| Interval > 168 days / > 365 days | 2 / 0 |
| Death before notification | 292 (27.8%), posthumous notification; not invalid |
| Case closure dated before death | 4 |
| Death after the data snapshot | 0 |

- **Day-0 deaths:** all 22 were notified on or after the death date. Half have onset = notification = death date, which suggests the onset date may have been defaulted at posthumous notification. They were kept, as instructed, and flagged (`tables/02c`).
- **Other death classes:** onset and death dates are also complete for other-cause deaths (359) and deaths under investigation (142).
- **Breakdowns:** completeness by profile, age, year, region and state is in `tables/02b`.

## 3. Distribution of time to death

Valid-timing deaths, n = 1,049:

| Statistic | Value |
|---|---|
| Mean (SD) | 19.3 (21.3) days |
| Median (IQR) | 12 (6–25) days |
| Min–max | 0–223 days |
| P90 / P95 / P99 | 44 / 59 / 102 days |

| Interval (days) | 0 | 1–7 | 8–14 | 15–28 | 29–56 | 57–84 | 85–168 | 169–364 | 365–728 | >728 |
|---|---|---|---|---|---|---|---|---|---|---|
| Deaths | 22 | 302 | 281 | 221 | 165 | 42 | 14 | 2 | 0 | 0 |
| % of valid (n = 1,049) | 2.1 | 28.8 | 26.8 | 21.1 | 15.7 | 4.0 | 1.3 | 0.2 | 0 | 0 |

Cumulative percentages use two denominators: valid timing (1,049), with a 95% Wilson CI, and all recorded deaths (1,050).

| By day | n | % of valid (95% CI) | % of all recorded |
|---|---|---|---|
| 28 | 826 | 78.7 (76.2–81.1) | 78.7 |
| 56 | 991 | 94.5 (92.9–95.7) | 94.4 |
| 84 | 1,033 | 98.5 (97.5–99.1) | 98.4 |
| 90 | 1,035 | 98.7 | 98.6 |
| 168 | 1,047 | 99.8 | 99.7 |
| 365 | 1,049 | 100 | 99.9 |

- **After day 84:** 16 deaths (1.53% of valid; 1.52% of all recorded).
- **After day 168:** 2 deaths (0.19% on either denominator).
- **Bounds:** if the one death with invalid timing could fall either side of day 84, the share of all recorded deaths within 84 days lies between **98.4% and 98.5%**.

## 4. Differences by profile, age and year (unadjusted)

| Profile | Cohort N | Deaths | Valid | Median (IQR) | ≤84 d | 85–168 d | >168 d | % >84 d of valid (95% CI) |
|---|---|---|---|---|---|---|---|---|
| None | 856,342 | 522 | 522 | 10 (5–25) | 511 | 10 | 1 | 2.1 (1.2–3.7) |
| DM | 15,302 | 53 | 53 | 14 (7–27) | 52 | 1 | 0 | 1.9 (0.3–9.9) |
| HTN | 79,512 | 228 | 227 | 13 (8–23) | 227 | 0 | 0 | 0 (0–1.7) |
| CKD | 1,640 | 12 | 12 | 14 (12–25) | 12 | 0 | 0 | 0 (0–24.3) |
| DM + HTN | 28,379 | 181 | 181 | 14 (7–28) | 178 | 2 | 1 | 1.7 (0.6–4.8) |
| DM + CKD † | 313 | 4 | 4 | 19 (15–26) | 4 | 0 | 0 | 0 (0–49.0) |
| HTN + CKD | 924 | 22 | 22 | 17 (7–24) | 22 | 0 | 0 | 0 (0–14.9) |
| DM + HTN + CKD | 1,535 | 28 | 28 | 17 (11–30) | 27 | 1 | 0 | 3.6 (0.6–17.7) |

† Fewer than 10 deaths. All profiles except None have fewer than 5 late deaths, so their proportions are imprecise.

- **CKD-containing profiles:** 1 of 66 deaths after day 84 (1.5%), the same as other profiles (15/983, 1.5%).
- **DM-containing profiles:** 5/266 (1.9%) vs 11/783 (1.4%).
- **HTN-containing profiles:** 4/458 (0.9%) vs 12/591 (2.0%).
- **Unadjusted Fisher tests:** p = 1.00, 0.57 and 0.20 respectively. These are descriptive contrasts with very few events, not adjusted associations.
- **None profile:** holds 69% of late deaths but 50% of all deaths. This may reflect its age and year mix; it was not adjusted for.
- **Age:** late deaths are most frequent at 60–74 years (7/233, 3.0%) and 75+ (6/429, 1.4%).
- **Year:** 9 of the 16 late deaths have onset in 2017 (9/246, 3.7%), against 4/608 (0.7%) in 2022–2025 (`tables/04c`, `04d`).

**The late deaths look partly like artefacts of how they were recorded.** Their median onset-to-notification gap is 77 days, against 8 days for deaths within 84 days. Half were notified more than 84 days after the recorded onset (vs 4.7%). This suggests retrospective notification or imprecise onset dates rather than long acute courses (`tables/02e`, `02d`).

## 5. Chikungunya-attributed vs other-cause deaths

- **Other-cause deaths (n = 359):** occurred somewhat later than chikungunya-attributed deaths. Median 15 days (IQR 7–33); 16 (4.5%) after day 84; 3 (0.8%) after day 168.
- **Deaths under investigation (n = 142):** median 9.5 days; 3 after day 84. They were described only, not reclassified.
- **Share of recorded deaths attributed to chikungunya:** this share falls with interval length:
  - days 0–28: 76.4% (95% CI 73.8–78.9)
  - days 29–84: 70.2% (64.7–75.1)
  - after day 84: 50.0% (33.6–66.4; 16/32)

  This is a descriptive pattern of how certifiers attribute deaths. It is not an attributable fraction (`tables/05a–c`).

## 6. Feasibility of a fixed-horizon endpoint

**Calendar time is sufficient for day 84 and, with one exception, for day 168.**

- **Annual files are frozen snapshots.** Each annual file's latest administrative date (closure, entry, investigation or notification) falls 5–10 months after the year ends. For `CHIKBR25` it is 2026-07-07, so the last 2025 onsets (31 December) had at least 188 days before the snapshot.
- **No death is dated after its file's snapshot.**
- **Deaths in the following calendar year are captured.** Seventeen chikungunya deaths fall in the year after onset, including 2 in 2026 for 2025 onsets.
- **The exception is day 168 for late-2023 onsets.** The 2023 file's snapshot is earlier (2024-06-04), so 3,181 eligible cases with onset in the last days of 2023 have fewer than 168 days of potential follow-up. This includes 3,095 cured cases, which become unresolved under the 168-day definition.
- **The published files are stable.** The open-data files for 2016–2023 re-uploaded on 2026-11-28 have the same md5 as copies downloaded in May 2026, so earlier years are not being revised.

**Actual ascertainment is not sufficient.**

- **Cases close early.** Cured cases close a median of 35 days after onset (IQR 17–62), and 80% close within 60 days of notification.
- **Few cases stay open long enough to document survival.** Only 14.8% of cured cases have a closure date on or after day 84 after onset, and 4.1% on or after day 168. In 2025 the figure for day 84 is 5.6% (`tables/06c`, Supplementary Figure C).
- **SINAN does not follow cases after closure.** Survival to day 84 is therefore not documented for about 85% of non-events.
- **Records can be updated, but how far is unknown.** Records are sometimes updated after first entry: 116 of 614 chikungunya deaths with an entry date occurred after that date. Updates after closure also happen: 4 deaths are dated after their case's closure date. The public file has no last-modified field, and `DT_DIGITA` is not updated when a record is edited, so the extent of updating cannot be measured.

**Candidate endpoints** (all profiles; per-profile detail is in `tables/06h`):

| Definition | Analysed N | Events | Late chik deaths → non-event | Competing other-cause deaths | Unresolved (excluded) |
|---|---|---|---|---|---|
| 1. Unrestricted (primary) | 983,947 | 1,050 | – | 359 | 90,849 |
| 2. Within 84 days | 983,949 | 1,033 (−17) | 16 | 343 ≤84 d (+16 after day 84 as non-events) | 90,847 |
| 3. Within 168 days | 980,851 | 1,047 (−3) | 2 | 356 ≤168 d (+3 after) | 93,945 (incl. 3,095 with insufficient potential follow-up) |
| 2s. 84 days, documented follow-up required | 146,762 | 1,033 | 16 | 343 | 928,034 |
| 3s. 168 days, documented follow-up required | 41,402 | 1,047 | 2 | 356 | 1,033,394 |

How each group is handled in definitions 2 and 3:

- **Documented late deaths** count as non-events by the horizon; they are not excluded.
- **Other-cause deaths** stay in as competing events (non-events for chikungunya death).
- **Investigation-pending deaths after the horizon** (3 at 84 days) count as non-events, because their outcome at the horizon is known whatever the attribution.
- **The invalid-date death** and **investigation-pending deaths within the horizon** stay unresolved.

Events by profile under the 84-day definition:

| Profile | None | DM | HTN | CKD | DM + HTN | DM + CKD | HTN + CKD | DM + HTN + CKD |
|---|---|---|---|---|---|---|---|---|
| Events (84 d) | 511 | 52 | 227 | 12 | 178 | 4 | 22 | 27 |
| Change from unrestricted | −11 | −1 | −1 | 0 | −3 | 0 | 0 | −1 |

**Definitions 2s and 3s are not usable endpoints.** They require documented follow-up, which removes 85–96% of cured cases. Crude risk rises from 10.5 to 70 (2s) and 253 (3s) per 10,000, which shows that fixed-horizon ascertainment cannot be established from SINAN alone.

## 7. Answers to the evaluation questions

1. **Proportion of deaths removed:** negligible. 1.6% of events (17/1,050) at 84 days and 0.3% at 168 days.
2. **Concentration in specific profiles:** no evidence of concentration in CKD- or DM-containing profiles. The few late deaths are mostly in the None profile, and all comparisons are unadjusted and based on 16 deaths.
3. **Event counts in sparse profiles:** unchanged for CKD (12), DM + CKD (4) and HTN + CKD (22). DM + HTN + CKD goes from 28 to 27. The restriction does not make sparse cells sparser in any material way.
4. **Differential selection bias:**
   - **Date missingness** is negligible (1 invalid death), so it cannot drive bias.
   - **Outcome ascertainment** is the larger problem: 8.5% of eligible cases have an unresolved outcome. This ranges from 7.9% to 11.2% across profiles (higher in CKD-containing ones) and from 5.0% (2017) to 20.3% (2019) across years.
   - **Closure timing** varies by year (5.6–24.9% of cured cases closed on or after day 84). Late deaths are therefore more likely to be captured in years with slower closure. This may explain why late deaths cluster in 2017.
   - **These problems affect every endpoint equally.** Restricting to 84 days neither creates nor fixes them.
5. **Support for a fixed 84-day endpoint:** only as a restriction on the timing of recorded events. The data do not support it as an 84-day mortality endpoint with complete follow-up.

**Recommendation.** Keep the unrestricted SINAN-recorded chikungunya-attributed death as the primary endpoint. Report the 84-day endpoint (definition 2) as a pre-specified sensitivity analysis using the same primary model (H0).

- **Little is at stake.** The two differ by 17 events, and both depend on the same closure-based ascertainment. Re-anchoring every manuscript result to the 84-day version gains little.
- **The literature measures something different.** The 84-day window in Cerqueira-Silva et al. (Lancet Infect Dis 2024; 24: 504–13) comes from **all-cause natural mortality ascertained by linkage to national mortality records** (2015–18). There, excess risk persisted at 57–84 days (matched-cohort IRR 2.26, 95% CI 1.50–3.77) and was null at 85–168 days (1.05, 0.82–1.35). That is a different estimand from SINAN cause-attributed death with passive follow-up.
- **The alternative is defensible.** The same group's nationwide SINAN analysis (Cerqueira-Silva et al., Lancet Reg Health Am 2025; 49: 101177) used SINAN outcomes within 84 days of onset with a competing-risk model. If the co-authors put comparability with that paper first, making the 84-day endpoint primary and the unrestricted endpoint the sensitivity analysis is also defensible.
- **Decide before fitting.** Make this choice and record it before any model is fitted. Do not choose on the resulting estimates.
- **Drop the 168-day comparator.** It is uninformative and introduces censoring of late-2023 cases.

If definition 2 is adopted:

- **Label it accurately**, for example: "SINAN-recorded chikungunya-attributed death within 84 days of symptom onset".
- **State in the limitations** that survival to day 84 is not documented for non-events.

## 8. Unresolved methodological issues

1. **True fixed-horizon ascertainment.** This needs record linkage to the mortality information system (SIM), as in the 2024 study. It cannot be obtained from SINAN alone.
2. **Unresolved outcomes are the larger threat.** Their 8.5% share (EVOLUCAO 4/9/blank) varies by year and slightly by profile. This is already handled by the Gate 3.1 exclusion and sensitivity analyses, and it matters more than death timing.
3. **Onset dates for posthumous notifications may be imputed.** This applies to the day-0 deaths with onset = notification = death date, and to late deaths with very long onset-to-notification gaps. Neither group can be verified from the public file.
4. **One death is dated 26 days before onset** (HTN profile, 2024). It is probably a data-entry error. It is an event in the unrestricted endpoint and unresolved in definition 2; the bounds above cover both possibilities.
5. **Treatment of investigation-pending deaths after day 84** (3 records). Treating them as non-events changes the 84-day cohort N by +3 relative to the primary cohort. Excluding them instead would keep the cohorts identical; decide this alongside the endpoint.
6. **A local raw file differs from the current open-data version.** The local `CHIKBR15.csv.zip` differs from the current open-data version. It contributes no eligible records (onset year ≥ 2017).

## Files

| Content | File |
|---|---|
| Key numbers | `tables/00_key_numbers.csv` |
| Date completeness and chronology | `tables/02a` (by outcome class), `02b` (by profile, age, year, region, state), `02c` (day-0 pattern), `02d` (review list, no identifying fields), `02e` (onset–notification gap) |
| Overall timing | `tables/03a–03c` |
| Profile, condition-group, age, year, region | `tables/04a–04e` |
| Chikungunya vs other-cause | `tables/05a–05c` |
| Extraction, follow-up, closure, updates | `tables/06a–06f` |
| Endpoint feasibility | `tables/06g` (long), `06h` (summary by profile) |
| Main figure (A–D) | `figures/Figure_mortality_timing_audit.pdf/.png` |
| Supplementary figure (by year) | `figures/FigureS_mortality_timing_by_year.pdf/.png` |
| Plotting data | `figure_data/*.csv` |
| Titles and legends | `legends/figure_titles_and_legends.md`, `legends/*.docx` |
| Validation | `validation/validation_checks.csv`, `validation/sessionInfo_66.txt` |
