# Records with all 14 clinical sign and symptom fields recorded "yes": audit and data-quality sensitivity analysis

**Scope.** Post hoc audit and sensitivity analysis of the primary models (hospitalisation H2, chikungunya-attributed mortality H0). The primary analysis, its outputs and the earlier non-core and all-seven analyses are unchanged; no scenario is proposed as a new primary analysis.

**Scripts.** `02_Script/84`–`87` and `all14_clinical_signs_functions.R`, run on 2026-11-18 with R 4.3.3 and mgcv 1.9.1 (scripts 75–83 already exist on this branch for other purposes).

**Verification.** All required checks in `validation/verification_checks.csv` passed. They include:
- an independent re-parse of the raw files with a second parser;
- base-R reconstruction of every cohort;
- recomputation of every estimate from the saved draws;
- checks of the text of all three Word tables.

An independent multi-agent review of the code, outputs and this report was also run, and its confirmed findings are incorporated.

Every number below is read from the file named alongside it. "All-14-positive" means all 14 clinical sign and symptom fields coded 1 (yes).

---

## Summary

- **How many.**
  - Cleaned file: 1,320 of 1,928,117 records with all 14 fields recorded (0.068%) are all-14-positive.
  - Core-3 eligible cohort: 848 of 1,074,796 (0.079%).
  - Analytic cohorts: 303 patients in the hospitalisation cohort and 801 in the mortality cohort.
- **A concentrated recording pattern.**
  - Beyond the mode of 4 positive fields, record counts fall steadily to 551 at 13, then rise to 848 at 14.
  - Close to half the all-14-positive records come from **one notifying municipality in Rio de Janeiro, almost all with 2019 onset**: 396 of 848 in the eligible cohort. In the cleaned file, a quarter of that municipality's records are all-14-positive.
  - The 10 municipalities with the most such records account for 79% of them but only 9.8% of records.
  - Outside these 10 municipalities, a small excess at 14 remains.
- **No evidence of greater severity.**
  - All-14-positive records that are not also all-seven-positive had about the expected number of hospitalisations (observed/expected 1.05, 95% CI 0.46–2.08). The interval is wide, so this is absence of evidence of excess severity, not evidence of equal severity. The pooled ratio, 0.76 (0.39–1.33), is lowered by records carrying both patterns.
  - None of the 801 in the mortality cohort died, but crude mortality is generally lower at higher field counts, so this is uninformative.
  - The hospitalisation comparison mostly reflects records outside the main cluster: only 5 of the cluster's 396 records have a usable hospitalisation value.
- **Overlap with the all-seven-positive pattern.**
  - The two patterns co-occur on the same records far more than chance (odds ratio 145). Even so, only 82 of the 848 all-14-positive records (9.7%) are also all-seven-positive.
  - The sites that report them are almost unrelated once shared records are removed.
  - Excluding all-14-positive records after the all-seven exclusion would remove 249 more patients and 8 more hospitalisations (hospitalisation cohort), and 723 more patients but no deaths (mortality cohort).
- **The estimates hardly move.**
  - Excluding all-14-positive records (scenario C) changes every standardised RR by less than 0.4%, except DM+HTN+CKD: −0.9% for hospitalisation and +3.8% for death. Nearly all the DM+HTN+CKD records that C removes are also all-seven-positive.
  - Under C, profile rankings, the CKD comparisons and all six within-count contrasts are unchanged in direction and in which intervals exclude zero.
  - The combined exclusion (D) reproduces the all-seven exclusion (B) within 0.6% for every RR. Its hospitalisation ranking is therefore that of B, with DM+HTN+CKD highest.
- **Recommendation.** The all-14-positive exclusion does not materially improve the credibility of the severity analysis.
  - Keep the primary analysis unchanged.
  - Report this only as a brief exploratory data-quality check (one supplementary paragraph with its tables).
  - The substantive data-quality caveat remains the all-seven-positive pattern in DM+HTN+CKD.

---

## 1. Fields, coding and record alignment

**The 14 fields.** They are data-dictionary items 24–37 (`audit/dictionary_verification.csv`):
- all in the section "Sinais clínicos";
- type char(1), coded 1 = Sim, 2 = Não;
- listed as mandatory, with no code 9 documented.

They are not all subjective symptoms, so the set is called **clinical signs and symptoms**:

| Nature | Fields |
|---|---|
| Patient-reported symptoms | myalgia, headache, nausea, back pain, severe arthralgia ("artralgia intensa"), retro-orbital pain |
| Reported or observed | fever, vomiting |
| Signs on examination | rash (exanthema), conjunctivitis, arthritis, petechiae |
| Bedside test | positive tourniquet test ("prova do laço", item 36; distinct from item 110 `laco_n`) |
| Laboratory finding | leukopenia |

**Availability by file** (`audit/raw_field_availability_and_codes_by_file.csv`):
- **CHIKBR15 and CHIKBR16** (38-column layout) contain none of the 14 fields. Their 368,108 cleaned records are classed as structurally unavailable, never as all-14-positive, and none enters an analytic cohort.
- **CHIKBR17–25** contain all 14 fields.
- **Code 9** occurs in no sign field in any file.
- **Other values** are only blanks (66,591 cleaned records; 8 confirmed cases; none in the analytic cohorts) and non-code bytes in the 4 corrupted CHIKBR21 rows found by script 70 (outside all cohorts).

**Reporting-site fields** (`audit/raw_reporting_site_fields_by_file.csv`):
- The notifying-unit code (`ID_UNIDADE`) is **blank in every row of CHIKBR19** (178,147 rows). It is absent from CHIKBR15–16 and ≤ 0.5% blank in every other file.
- It is therefore structurally unavailable for 2019, and unit-level statistics below cover the other files only.
- The notifying municipality (`ID_MUNICIP`) is complete in every file and is used as the reporting-site measure that includes 2019.

**Alignment.** Raw records were matched to the 2,362,820 cleaned records by source file and row order after reproducing the cleaning filter (the procedure of script 70). No match uses age, sex, date or geography; those fields serve only as row-by-row checks. All 24 checks showed 0 mismatches (`validation/alignment_raw_vs_cleaned.csv`):
- source year, notification and onset dates, exact decoded age, sex, state and municipality of residence;
- the five sign fields the cleaned file keeps, the seven comorbidity fields, hospitalisation, classification, criterion and evolution.

The independent `fread` re-parse in script 87 reproduced every flag in every confirmed record.

**Definitions.**

| Flag | Definition |
|---|---|
| `all14_yes` | All 14 raw codes = 1 |
| `all14_recorded` | All 14 coded 1 or 2 |
| `n_signs_yes`, `n_signs_recorded` | As in the brief |
| `all7_yes` | All seven underlying-condition codes = 1; equals the cleaned all-seven flag in every record |

Every record in the core-3 eligible, hospitalisation and mortality cohorts has all 14 fields recorded, so within the analytic cohorts the denominators are complete.

## 2. Prevalence

Source: `audit/prevalence_by_universe.csv`; Table 1.

| Population | N | All 14 recorded | Any field unknown or missing | All 14 "yes", n (% of recorded) | All 14 "no" |
|---|---|---|---|---|---|
| All raw records (11 files, before date filter) | 2,366,688 | 1,930,084 | 436,604 | 1,320 (0.068%) | 50,588 |
| Cleaned file (event date 2015–2025) | 2,362,820 | 1,928,117 | 434,703 | 1,320 (0.068%) | 50,552 |
| Confirmed chikungunya | 1,167,917 | 1,077,998 | 89,919 | 850 (0.079%) | 30,881 |
| Core-3 eligible cohort | 1,074,796 | 1,074,796 | 0 | 848 (0.079%) | 30,680 |
| Hospitalisation cohort | 776,072 | 776,072 | 0 | 303 (0.039%) | 13,948 |
| Mortality cohort | 983,947 | 983,947 | 0 | 801 (0.081%) | 26,424 |

The excluded and retained N under C and D for each population are in Table 1.

The all-14-positive group is under-represented in the hospitalisation cohort (303 of 848). 64.3% of these records have the hospitalisation field missing or "unknown", against 27.8% of other records; this is concentrated in the main cluster (Section 3).

## 3. Is the pattern systematic?

**Distribution of positive fields** (core-3 eligible cohort; `audit/positive_sign_count_distribution.csv`; Figure 1A).
- The mode is 4 positive fields (20.6%).
- Beyond the mode, the decline steepens, from ×0.79 per additional field (4 → 5) to ×0.31 (11 → 12 and 12 → 13), and then reverses: ×1.54 from 13 to 14 (551 → 848).
- So 14 is about 4.9 times more frequent than the last steps of the decline predict (`audit/spike_metrics_by_universe.csv`). Because the decline is still steepening, this figure is if anything conservative.
- There is a second excess at 0 positive fields: 30,680 records with all 14 "no" against 20,043 with exactly one. An all-"no" form is also compatible with default or block entry.

**Concentration** (`audit/notifying_unit_concentration.csv`, `audit/cluster_profile_top_notifying_municipality.csv`, `audit/spike_metrics_excluding_clusters.csv`, `audit/spike_by_year_state_file.csv`; Figure 1B).
- **One notifying municipality in Rio de Janeiro** contributes 396 of the 848 eligible all-14-positive records (46.7%), 395 with 2019 onset. In the cleaned file it contributes 603 of 1,320 (45.7%), a quarter (24.5%) of that municipality's records with all 14 fields recorded.
- **Ten municipalities** contribute 79.1% of eligible all-14-positive records but hold 9.8% of eligible records. 113 of 3,776 notifying municipalities report any.
- **Years and states.** This cluster is what makes 2019 (50.5% of all-14-positive records vs 9.7% of others) and RJ residence (49.2% vs 11.6%) stand out. Only 2 of 9 event years and 6 of 22 states with ≥ 1,000 records have more 14- than 13-positive records.
- **Does an excess persist outside the clusters?**

  | Records excluded | 14 : 13 ratio | 13 : 12 ratio | Excess factor |
  |---|---|---|---|
  | The top municipality | 0.83 | 0.31 | 2.7 |
  | The top 10 municipalities | 0.41 | 0.27 | 1.5 |

  A small residual excess is spread across many sites.
- **Notifying units** (files other than CHIKBR19, cleaned file, records with all 14 recorded; codes masked):
  - 286 of 36,705 units report at least one all-14-positive record;
  - the 10 largest contributors account for 42.8% of such records but 0.15% of records;
  - 7 units with ≥ 20 records have ≥ 10% all-14-positive;
  - 549 of the 619 units with ≥ 500 records report none.

  These statistics **cannot** see the 2019 cluster, because CHIKBR19 publishes no unit codes. The missing unit code of the cluster's records is a property of that file, not of the records.

**Inside the main cluster** (core-3 eligible; `audit/cluster_profile_top_notifying_municipality.csv`). Its 396 all-14-positive records have:
- the hospitalisation field missing or "unknown" in 98.7% (only 5 are in the hospitalisation cohort);
- laboratory confirmation in 99.2%;
- 5 all-seven-positive records.

The same municipality's other 1,273 records also have poor hospitalisation-field completion (57.3% missing or unknown), so incomplete forms are partly a feature of the site.

**Other characteristics** (core-3 eligible; `audit/characteristics_all14_vs_other.csv`, `tables/Table1_characteristics_numeric.csv`).
- **Laboratory confirmation** was more common: 68.5% vs 41.0%, largely reflecting the cluster.
- **Age and sex** were similar: median age 41 vs 39 years; 61.4% vs 61.0% female.
- **Profiles.** The share with no DM, HTN or CKD is similar (86.9% vs 87.0%). However, the common single- and dual-condition profiles are under-represented:

  | Profile | All-14-positive | Other records |
  |---|---|---|
  | HTN only | 1.9% | 8.1% |
  | DM + HTN | 0.5% | 2.9% |
  | DM only | 0.7% | 1.6% |

- **Underlying-condition counts** are concentrated at 0 or 7:
  - exactly one field "yes": 4.2% vs 10.4%;
  - all seven "yes": 9.7% vs 0.07%.

  This is consistent with whole-form completion across both blocks of the form.
- **Alarm-sign fields** are not used for chikungunya: no record in either group has any alarm sign "yes". They give no information.

**Severity** (`audit/crude_outcome_by_positive_sign_count.csv`, `audit/selection_standardised_outcome_ratios.csv`; Figure 1C).
- **Crude hospitalisation risk is not monotone in the number of positive fields.** It is high at 1 positive field (8.7%), lowest at 4–6 (2.8–2.9%), rises to 7.8% at 13 (95% CI 5.5–11.0), and is 4.0% at 14 (2.3–6.8). The 13 and 14 intervals overlap.
- **Crude mortality** is highest at 1–2 positive fields (0.39% and 0.22%) and generally lower at higher counts (0.04–0.10% at 8–12).
- **Standardised ratios** use indirect standardisation to records with neither pattern, over age group × sex × core profile × event year.
  - **All-14-positive only** (not all-seven-positive): 8 hospitalisations observed vs 7.6 expected, ratio 1.05 (0.46–2.08); 0 deaths vs 0.82 expected (upper limit 4.52).
  - **All-14-positive, including the 54 with both patterns** (hospitalisation cohort): 12 vs 15.8, ratio 0.76 (0.39–1.33). The lower value comes from the both-pattern records. These are standardised to their recorded DM+HTN+CKD profile, which is itself suspect; all-seven-positive-only records have a ratio of 0.18.
  - The exact Poisson intervals treat the expected count as known.
- **Interpretation.** These data give no evidence that all-14-positive records are more severe. They are equally compatible with ordinary severity, and the comparison mostly reflects records outside the main cluster.

**Plausibility.** Four all-14-positive infants (< 1 year) have the six patient-reported symptoms recorded "yes". Recording these symptoms for infants is common, though, and must be by proxy:
- 234 of the 8,692 other infants (2.7%) also have all six "yes";
- 45–58% have myalgia, headache or severe arthralgia recorded "yes" (`audit/sign_prevalence_by_field.csv`).

This is not a marker specific to the all-14 pattern.

**Classification.**

| Category | Records |
|---|---|
| Confirmed data errors | None can be confirmed from these files; there are no source clinical records to check against. The only confirmed raw-file defects remain the 4 corrupted CHIKBR21 rows (script 70), which are outside all cohorts and none of which is all-14-positive. |
| Suspicious recording pattern | The excess at 14, concentrated in one notifying municipality in 2019 and a few other sites; incomplete outcome fields in the same records; underlying-condition counts concentrated at 0 or 7; co-occurrence with the all-seven pattern on the same records. |
| Valid but unusual presentations | Cannot be excluded for individual records. Most are laboratory-confirmed, and the outcome data are compatible with ordinary severity. |

## 4. Overlap with all-seven-positive comorbidity records

Sources: `audit/overlap_groups_by_cohort.csv`, `audit/overlap_association.csv`, `audit/overlap_unit_level.csv`, `audit/additional_exclusion_after_all7.csv`; Figure 2.

| Group | Core-3 eligible | Hospitalisation: n, events (crude %) | Mortality: n, deaths |
|---|---|---|---|
| Neither pattern | 1,073,155 | 775,202; 25,334 (3.27%) | 982,428; 1,050 |
| All-seven-positive only | 793 | 567; 17 (3.00%) | 718; 0 |
| All-fourteen-positive only | 766 | 249; 8 (3.21%) | 723; 0 |
| Both | 82 | 54; 4 (7.41%) | 78; 0 |

**Reconciliation with script 70.** Its figures are reproduced exactly (`audit/reconciliation_11_9_percent.csv`):
- 184 of 1,540 all-seven-positive records (11.9%) are all-14-positive;
- 1,136 of 1,926,223 other records (0.059%) are.

Script 70's denominator was defined by complete recording of the seven comorbidity fields. In these data it is identical to the "both blocks fully recorded" denominator (rows 1–2 equal rows 3–4), so the 11.9% vs 0.059% comparison is already among fully recorded records. In the core-3 eligible cohort the corresponding figures are 82 / 875 (9.4%) and 766 / 1,073,907 (0.071%) among records with both blocks fully recorded.

**Common phenomenon or independent?**
- **On the same record**, the two patterns are strongly associated: in the eligible cohort the odds ratio is 145 (95% CI 114–184).
- **At site level**, they are almost independent once shared records are removed:
  - the Spearman correlation of all-seven-only and all-fourteen-only rates is 0.08 across 1,728 units and 0.18 across 1,070 municipalities with ≥ 200 records;
  - 31.7% of all-fourteen-only records come from units reporting an all-seven-only record, which hold 30.1% of records.
- **Reading.** Some forms are block-completed in both sections, but the two patterns otherwise arise largely independently. 90% of all-14-positive records are not all-seven-positive.

**Additional exclusions beyond the all-seven exclusion:**
- hospitalisation cohort: 249 patients and 8 hospitalisations;
- mortality cohort: 723 patients and no deaths;
- core-3 eligible cohort: 766 patients.

## 5. Records and events excluded; selection

Sources: `audit/selection_events_removed_by_scenario.csv`, `audit/selection_removal_by_profile_and_age_margins.csv`, `audit/selection_removal_by_age_and_profile.csv`.

| Scenario | Hospitalisation: patients (%) / events (% of events) | Mortality: patients (%) / deaths |
|---|---|---|
| B: all-seven excluded | 621 (0.080%) / 21 (0.083%) | 796 (0.081%) / 0 |
| C: all-fourteen excluded | 303 (0.039%) / 12 (0.047%) | 801 (0.081%) / 0 |
| D: either excluded | 870 (0.112%) / 29 (0.114%) | 1,519 (0.154%) / 0 |

**Disproportionality.**
- **By age**, C removes records roughly in proportion: the share-of-removed to share-of-cohort ratio is 0.87–1.16 for hospitalisation and 0.70–1.18 for mortality.
- **By profile**, C removes records in proportion for None. It under-represents HTN and DM+HTN (ratios 0.31 and 0.21, hospitalisation cohort). It over-represents DM+HTN+CKD: 55 of 1,270 (hospitalisation) and 79 of 1,535 (mortality), of which 54 and 78 are also all-seven-positive.

**Support.**
- C changes the support category (≥ 10 events and ≥ 10 non-events / 1–9 events / none) of no age × profile cell.
- D, like B, turns two hospitalisation cells for DM+HTN+CKD from adequate to sparse:
  - 0–14 years: 10 → 3 events;
  - 15–39 years: 15 → 8 events.

## 6. Refitted models

Source: `estimates/comparison_overall.csv`, Table 2, Figure 3.

**Fits.**
- The C and D models use the primary formulas unchanged. All four (2 outcomes × 2 scenarios) converged, with positive-definite covariance matrices.
- The only warning was the documented H2 message on repeated age smooths, which the primary H2 fit also produces.
- Total EDF:
  - hospitalisation: 81.96 (C) and 80.81 (D), against 81.89 in the primary fit (80.81 in B);
  - mortality: 43.64 (C) and 43.61 (D), against 43.63.
- `mgcv::k.check` p-values are low in several C/D fits: hospitalisation C 0.010 / 0.035, hospitalisation D 0.050 / 0.075, mortality C < 0.005 (0 of 200 permutations; k-index 0.76), mortality D 0.005 (`validation/model_diagnostics_all_scenarios.csv`). These come from random 5,000-record subsamples (containing about five deaths for mortality) drawn with different seeds from the primary and B fits. Basis dimensions are fixed by design, smooth-term EDF are within 3% of the primary fits, and smoothing parameters are within 16% (`validation/smooth_comparison_vs_primary.csv`). They are therefore not taken as evidence of inadequate basis dimension.

**Changes in standardised RR vs the primary analysis (A):**

| Outcome | Profiles other than DM+HTN+CKD | DM+HTN+CKD: A → C | DM+HTN+CKD: A → D |
|---|---|---|---|
| Hospitalisation | C: −0.02% to +0.16%; D: +0.12% to +2.03% | 2.86 (2.43–3.44) → 2.83 (2.38–3.44), −0.9% | → 5.25 (4.06–6.95), +83.6% |
| Mortality | C: −0.04% to +0.38%; D: +0.55% to +1.65% | 16.00 (10.80–23.20) → 16.61 (11.26–24.21), +3.8% | → 21.71 (14.88–31.85), +35.7% |

**Absolute risks.**
- C changes absolute risks by at most 0.009 percentage points, apart from DM+HTN+CKD: −0.08 pp for hospitalisation and +0.04 pp for death.
- D reproduces B within 0.6% for every RR (`rr_pct_change_D_vs_B`; B: hospitalisation 5.22, mortality 21.73 for DM+HTN+CKD).

**Target vs fitted sample.**
- Changing only the standardisation target moves every RR by less than 0.01% (primary model over the C or D cohort: `A_TC`, `A_TD`).
- Standardising every model to the common primary target gives % changes within 0.005 percentage points of the own-target estimates (`C_TA`, `D_TA`).
- The changes therefore come entirely from the refit, not from the population averaged over.

**Age-specific estimates** (`estimates/comparison_age_specific.csv`; Table 3; Figure 4).
- In C the largest change in any age-specific risk is 4.2%, in DM+HTN+CKD mortality cells with 0–17 deaths. For every other profile it is at most 0.56%. No cell meets the 10% highlighting threshold in C.
- The large age-specific changes in D (+130% and +151% for DM+HTN+CKD hospitalisation at 0–14 and 15–39 years) are the changes already reported for B, in the two cells that become sparse.

## 7. Are the principal findings robust?

Source: `estimates/robustness_metrics_all_sets.csv`.

| Finding | A | C | D |
|---|---|---|---|
| All seven non-reference RRs exclude 1 (both outcomes) | yes | yes | yes |
| CKD-containing profile above its non-CKD comparator (4 / 4 pairs, both outcomes) | yes | yes | yes |
| Smallest RR of a CKD-containing profile > largest RR of a non-CKD profile (hospitalisation) | 2.86 > 2.05 | 2.83 > 2.05 | 2.87 > 2.06 |
| Highest hospitalisation RR (probability across draws) | HTN+CKD (0.64) | HTN+CKD (0.65) | DM+HTN+CKD (0.93) |
| Highest mortality RR (probability) | DM+HTN+CKD (0.66) | DM+HTN+CKD (0.71) | DM+HTN+CKD (0.90) |
| Rank of every profile by RR | — | identical to A | identical to B |

**Within-count contrasts** (`estimates/comparison_within_count.csv`; Table 3).
- All six keep their direction in every scenario.
- C moves them by at most 0.012 pp (hospitalisation) and 0.004 pp (death); D by at most 0.17 pp.
- The same four of six contrasts per outcome have 95% CIs excluding zero in A, B, C and D:
  - hospitalisation: DM vs HTN, CKD vs HTN, CKD vs DM, HTN+CKD vs DM+HTN;
  - mortality: the same.

**Conclusion.** The findings on multimorbidity composition are robust to the all-14-positive exclusion. The findings that are sensitive to recording quality (the size of the DM+HTN+CKD estimates, and which profile ranks highest for hospitalisation) are sensitive to the all-seven pattern (B, D), not to the all-14 pattern (C).

## 8. Selection bias

- **Sign and symptom counts carry information on outcome, but not simply on severity.** Crude hospitalisation risk is non-monotone in the number of positive fields; it is lowest at 4–6 and rises towards 13. Crude mortality is highest at 1–2 fields and generally lower at higher counts. A broader count-based rule would remove records with above-average crude hospitalisation risk and should not be used: 5.8% for ≥ 12 positive and 6.1% for ≥ 13, against 3.3% overall.
- **No evidence that the all-14 rule selects on severity.**
  - For records that are only all-14-positive, the standardised hospitalisation ratio is 1.05 (0.46–2.08).
  - There were 0 deaths against 0.82 expected.
  - Removed records had a crude hospitalisation risk 1.21 times that of retained records (3.96% vs 3.27%), based on 12 events with a wide interval; standardisation and removal of the both-pattern records bring the ratio to about 1.
  - The intervals are wide, so this is absence of evidence, not evidence of equal or lower severity.
- **The comparison rests on a selected subset.**
  - Only 36% of all-14-positive records have a usable hospitalisation value, and only 5 of the 396 in the main cluster do.
  - The hospitalisation comparison therefore says little about the cluster itself.
  - Poor completion of the outcome fields in these records is itself a sign of form-level recording problems.
- **No claim of less bias.** Excluding these records does not make C or D less biased.
  - If most are whole-form completions, their underlying-condition and outcome fields may also be unreliable. This would be possible exposure or outcome misclassification, as the overlap with the all-seven pattern suggests.
  - If some are genuine presentations, excluding them loses information.
  - Either way, the refits show the estimates are insensitive to their removal.

## 9. Should it be reported?

The audit is worth reporting **briefly**:
- It answers a reviewer's natural question raised by the all-seven finding (script 70 noted that 11.9% of all-seven-positive records also had all 14 fields positive).
- It shows that the composition findings do not depend on these records.

It does not justify a new exclusion rule or a main-text sensitivity analysis. Recommended placement:
- one paragraph in Supplementary Methods and Results;
- Supplementary Tables: Table 1 (Sx: audit and exclusions), Table 2 (Sy: overall model comparisons) and the within-count panel of Table 3 (Sz), as cited in the Supplementary Results below;
- one clause in the Discussion limitation on recording quality.

Figures 1–2 are optional supplementary material if reviewers ask about recording patterns.

---

## 10. Manuscript text

### Supplementary Methods

> **Clinical sign and symptom recording audit (post hoc).** Following the finding that some records had all seven underlying-condition fields recorded as present, we examined the 14 clinical sign and symptom fields of the SINAN notification form (fever, myalgia, headache, rash, vomiting, nausea, back pain, conjunctivitis, arthritis, severe arthralgia, petechiae, leukopenia, positive tourniquet test and retro-orbital pain; dictionary items 24–37, coded yes/no). The fields were reconstructed from the original annual files and linked to the analytic records by source file and row order. Records with all 14 fields coded "yes" were described by year, state, notifying municipality and health unit, confirmation criterion, underlying-condition fields and outcome; their outcomes were compared with those of records showing neither this pattern nor the comorbidity pattern by indirect standardisation (age group, sex, core profile and year). The hospitalisation (H2) and mortality (H0) models were refitted, with unchanged specification, after excluding these records, and after excluding records with either this pattern or all seven underlying-condition fields recorded as present; population-standardised risks, risk ratios and within-count contrasts were re-estimated with 4,000 coefficient draws, and each refitted model was also standardised to the primary cohort.

### Supplementary Results

> All 14 clinical sign and symptom fields were recorded as present in 848 of 1,074,796 records (0.08%) in the core-3 eligible cohort (303 patients in the hospitalisation cohort and 801 in the mortality cohort). Record counts declined with each additional positive field beyond the mode of four, to 551 records with 13, but rose to 848 with 14. Nearly half of these records (396) came from one notifying municipality, almost all with onset in 2019, and 79% from ten municipalities, consistent with site-specific form completion. Among those not also flagged for the comorbidity pattern, the number of hospitalisations was close to that expected (8 observed vs 7.6 expected; standardised ratio 1.05, 95% CI 0.46–2.08), although few records from the largest cluster had a recorded hospitalisation status; none died (0.8 expected). Only 82 also had all seven underlying-condition fields recorded as present (Supplementary Table Sx). Excluding all-14-positive records changed standardised risk ratios by less than 0.4% for every profile except DM + HTN + CKD (hospitalisation −0.9%; mortality +3.8%; nearly all the DM + HTN + CKD records removed also had all seven underlying-condition fields recorded as present), and did not alter the ranking of profiles (Supplementary Table Sy). All six within-count contrasts were unchanged in direction and in whether their 95% CIs excluded zero (Supplementary Table Sz).

### Discussion (limitations)

> A small number of records had all underlying-condition fields, or all 14 clinical sign and symptom fields, recorded as present, a pattern suggestive of whole-form recording. The comorbidity pattern affected about half of DM + HTN + CKD records and made estimates for that profile, and the identity of the highest-risk hospitalisation profile, sensitive to recording quality. The clinical sign and symptom pattern was about as frequent (0.08% of eligible records) and was concentrated in a few notifying municipalities; apart from the records that also carried the comorbidity pattern, it was not concentrated in any comorbidity profile. It showed no evidence of greater severity and did not materially affect any estimate.

---

## 11. Files

| Output | Content |
|---|---|
| `figures/Figure1_positive_sign_count_distribution.*` | 0–14 distribution; 14 vs 13 excess inside and outside clusters; crude outcome by count |
| `figures/Figure2_overlap_all7_all14.*` | Overlap of the two patterns; share flagged by profile and age |
| `figures/Figure3_overall_RR_scenarios_A_to_D.*` | Overall RRs, A–D, both outcomes |
| `figures/Figure4_age_specific_risk_scenarios_A_C_D.*` | Age-specific risks, A, C, D, with support and changed cells |
| `tables/Table1_audit_and_exclusions.docx` | Prevalence (all populations, with missing, excluded and retained N), overlap, profile distribution, removals, characteristics and standardised ratios |
| `tables/Table2_overall_model_comparisons.docx` | RRs, risks, changes, common-target changes, ranks |
| `tables/Table3_within_count_and_age_specific.docx` | Within-count RDs A–D; age-specific risks and RRs (95% CI) for A, C and D, with support |

Every table also exists as `.xlsx` and `.csv`. The suffixes used in the wide CSVs (for example `rr__C_TC`) are decoded in `estimates/estimate_set_key.csv`; estimate sets and folders are described in `README.md`.

Monte Carlo error of the C and D interval limits (order-statistic method, 4,000 draws) is about 1% of the interval width (median 1.1%; range 0.4–2.9% across risks and RRs) (`validation/monte_carlo_error_C_D_order_statistic.csv`).
