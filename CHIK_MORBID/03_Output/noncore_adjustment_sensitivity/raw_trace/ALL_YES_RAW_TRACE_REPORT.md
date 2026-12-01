# Trace of the all-seven-"yes" comorbidity records to the raw SINAN files

- **Script:** `02_Script/70_all_yes_raw_trace.R` (read-only; no dataset or model modified).
- **Raw files:** `01_Data/sinan_chik_csv/CHIKBR15–25.csv.zip`, Ministry of Health open-data CSVs. Checksums are in `raw_file_checksums.csv`.
- **Cleaned file:** `01_Data/chik_sinan_individual_2015_2025.rds`.
- **Pattern:** DIABETES, HIPERTENSA, RENAL, HEPATOPAT, HEMATOLOG, ACIDO_PEPT and AUTO_IMUNE all coded `1` (Sim).

## Conclusion

**The pattern is in the raw SINAN files. It was not introduced by data loading or cleaning.**

- Every one of the 2,362,820 cleaned records was matched to its raw source line. All seven comorbidity codes were compared record by record, and the cleaned value equals the documented recode of the raw code (1 → yes, 2 → no, 9 → unknown, blank → NA) in every record.
- The raw files contain 1,540 records with all seven codes = 1; the cleaned dataset contains the same 1,540 records. No record differs between the two.

Whether the pattern arises at data entry or in the national system cannot be determined from these files. Its features are consistent with form completion rather than genuine multimorbidity:
- it is spread across years, states and notifying units;
- it is roughly flat across age;
- the number of "yes" answers spikes at exactly seven.

## 1. Loading check: two independent parsers

Source: `raw_parse_check_readr_vs_fread.csv`. Each raw file was parsed with `readr` (independent) and with the exact `data.table::fread` call used in `02_clean_chik_sinan_brazil.R`.

| Files | Columns | Comorbidity fields | Rows: readr = fread | Comorbidity values: readr vs fread |
|---|---|---|---|---|
| CHIKBR15, CHIKBR16 | 38 (older layout) | **absent** | yes | not applicable (cleaned values NA) |
| CHIKBR17–20 | 116 | 7 | yes | identical in every row |
| CHIKBR21 | 122 | 7 | yes | identical except **3 corrupted rows** (below) |
| CHIKBR22–25 | 122 | 7 | yes | identical in every row |

**Discrepancy: corrupted rows in the raw 2021 file.** Lines 63,974, 74,803, 97,646 and 102,965 of `CHIKBR21.csv` contain binary garbage after the first ~20 fields. Two of them also contain stray quote characters, so the two parsers split them differently.

- Their comorbidity fields hold non-code bytes, which the cleaning maps to NA.
- Three have invalid state codes in the cleaned data (`~.`, `%g`, a non-ASCII value).
- **None is a confirmed case.** None is all-seven-yes, and none enters any analytic cohort.

This is a defect in the raw file, not in the cleaning. It does not affect any estimate.

## 2. Cleaning check: record by record

Sources: `alignment_raw_vs_cleaned.csv`, `record_by_record_comparison_summary.csv`, `raw_code_vs_cleaned_value_by_field.csv`.

The cleaning filter (event date 2015–2025; onset, else notification) was reproduced on the independent parse. It yields exactly 2,362,820 rows, the same as the cleaned file. Row-by-row alignment shows **0 mismatches** on each of: source file, notification date, onset date, decoded age, residence state, and residence municipality.

| Comparison (2,362,820 records) | Result |
|---|---|
| Cleaned value ≠ documented recode of raw code: each of the seven fields | **0** records in every field |
| All 61 observed (raw code, cleaned value) combinations consistent with the map | yes |
| Raw codes outside {1, 2, 9, blank} | 4 records: the corrupted 2021 rows → NA |
| All seven = 1 in raw (after filter) | 1,540 |
| All seven = "yes" in cleaned | 1,540 |
| Records flagged in one but not the other | **0** |
| All four non-core = 1 (raw) vs all four = "yes" (cleaned): records differing | **0** |

A record-level trace (source file, raw line number, cleaned row, raw codes, cleaned values) is in `record_level/`. It is git-ignored.

## 3. Distribution of the pattern

Denominator: records with all seven comorbidity fields recorded. The eligible cohort is the core-3 eligible cohort of the primary analysis (N = 1,074,796).

**Overall:**
- 1,540 records (0.080% of 1,927,763 with all seven recorded);
- 877 confirmed cases;
- **875 in the core-3 eligible cohort** (0.081%). These are the DM+HTN+CKD all-yes records found by the sensitivity audit.

### By source file
Source: `distribution_by_source_file.csv`.

| File | Records | All seven recorded | All-seven-yes | % | Eligible cohort: n (%) |
|---|---|---|---|---|---|
| CHIKBR15 | 52,618 | 0 | 0 | — | 0 |
| CHIKBR16 | 315,490 | 0 | 0 | — | 0 |
| CHIKBR17 | 246,978 | 237,747 | 237 | 0.100 | 163 (0.099) |
| CHIKBR18 | 118,513 | 109,916 | 98 | 0.089 | 66 (0.089) |
| CHIKBR19 | 178,147 | 167,868 | 136 | 0.081 | 93 (0.090) |
| CHIKBR20 | 102,221 | 94,773 | 112 | 0.118 | 32 (0.073) |
| CHIKBR21 | 128,991 | 124,622 | 103 | 0.083 | 61 (0.088) |
| CHIKBR22 | 274,331 | 266,220 | 256 | 0.096 | 146 (0.098) |
| CHIKBR23 | 266,442 | 259,518 | 187 | 0.072 | 95 (0.073) |
| CHIKBR24 | 426,214 | 417,775 | 257 | 0.062 | 157 (0.068) |
| CHIKBR25 | 252,875 | 249,324 | 154 | 0.062 | 62 (0.056) |

### By year
The pattern is present in every year since comorbidity fields were introduced: 0.06–0.12% per event year in 2017–2025 (`distribution_by_event_year.csv`), and the same by notification year (`distribution_by_notification_year.csv`). It declined slightly from about 0.10% (2017) to 0.06% (2024–2025). The 1 record in 2015 and 4 in 2016 come from the CHIKBR17 file, with onset dates in those years.

### By state of residence
Source: `distribution_by_state.csv`. The pattern is present in **all 27 states**.

| State | All-seven-yes, n | % of recorded |
|---|---|---|
| MG | 304 | 0.074 |
| CE | 279 | 0.106 |
| BA | 182 | 0.111 |
| RJ | 137 | 0.083 |
| PE | 107 | 0.085 |
| MT | 87 | 0.078 |
| SP | 85 | 0.075 |
| PA | 56 | 0.123 |

- The remaining 19 states have 2–48 records each.
- Rates are 0.04–0.12% in all states except ES (3 of 61,411; 0.005%).

### By age
Source: `distribution_by_age_group.csv`. The rate is roughly flat across age: 0.04–0.10%, including **21 infants under one year (0.099%)** and 168 children aged 1–14. By contrast, genuine DM, HTN and CKD prevalence rises steeply with age.

### Other evidence
- **Number of "yes" answers among the seven fields** (`number_of_yes_among_seven_fields.csv`): 0: 86.6%; 1: 10.0%; 2: 3.0%; 3: 0.24%; 4: 0.037%; 5: 0.012%; 6: 0.010%; **7: 0.080%**. The frequency rises again at exactly seven. More records have seven "yes" answers (1,540) than four, five and six combined (1,130).
- **Other yes/no blocks in the same records** (`other_yes_no_blocks_in_pattern_records.csv`):
  - 11.9% of all-seven-yes records also have all 14 clinical-sign fields = 1, against 0.06% of other records.
  - Their mean share of clinical signs = 1 is 54% (vs 33%).
  - The pattern therefore sometimes extends to the whole form, but in most records it is confined to the comorbidity block.
  - Data-entry system (`TP_SISTEMA`) shares are similar for pattern and other records (97% vs 96% code 2).
- **Notifying units** (`concentration_by_notifying_unit.csv`, unit codes masked):
  - 965 different units report at least one such record.
  - The largest contributor accounts for 9.1%, but it is a very large unit with a background rate of 0.08%.
  - The top 10 units account for 17.7%.
  - A few small units have high within-unit rates (6–15%).
  - The pattern is not attributable to a single site or extraction batch.

## Implications

- **No correction to the cleaning code is needed for this pattern.** The cleaned values faithfully reproduce the raw data.
- **The pattern is a feature of the source surveillance data.** It should be described as such in the manuscript's limitations, and any data-quality sensitivity analysis should define it on the raw codes.
- **About 0.08% of all records is small, but it is concentrated in a small profile.** Because it is concentrated in DM+HTN+CKD, it affects about half of that profile in the analytic cohorts (see `../SENSITIVITY_ANALYSIS_REPORT.md`).
- **Separate raw-file defect.** Four corrupted rows in CHIKBR21 are unconfirmed and outside all analytic cohorts. They could be reported to the data provider or excluded explicitly in a future cleaning revision.
