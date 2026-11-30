# Primary-model outputs: co-author revision 1 (paediatric age groups, Figure 1)

Scripts:
- `02_Script/67_primary_models_reconstruct.R`
- `02_Script/68_age_group_revision.R`
- `02_Script/69_figure1_revision.R`
- `02_Script/70_hospitalisation_timing_audit.R` (additional request; outputs in `03_Output/hospitalisation_timing_audit/`)
- `02_Script/71_figure2_three_panel.R` (additional request)

Run date: 2026-11-30. All outputs are in this folder. The validated primary analysis (`03_Output/primary_models_H2_H0_final/`) was not modified.

| Script | Checks passed |
|---|---|
| 67 (reconstruction) | 26/26 |
| 68 (age groups) | 65/65 |
| 69 (Figure 1) | 16/16 |
| 70 (hospitalisation timing audit) | 35/35 |
| 71 (Figure 2, three panels) | 22/22 |

## Summary

1. **No model was refitted in substance.** The validated H2 and H0 GAM objects were not on this computer. They were reconstructed with the identical specification and data. The **original 4,000 coefficient draws** reproduce every canonical overall and age-specific 95% CI to ≤ 3.1 × 10⁻¹² (relative); for H2 this required aligning 16 basis signs. Overall estimates are unchanged.
2. **Recommended age groups: Option A** (<1, 1–14, 15–39, 40–59, 60–74, ≥75 years). Option B is provided as a supplementary alternative.
3. **Figure 1** now carries the marginal risk, marginal RR and marginal RD vs None (each with 95% CI) for every profile. Observed counts moved to a new supplementary table. Every Table 2 value is retained, so Table 2 can be removed.
4. **Three issues need a decision; two would require refitting:**
   - H0 under-predicts infant mortality.
   - Ages coded as exactly 1 day are heavily over-represented and probably misrecorded.
   - Some infant comorbidity cells (e.g. hypertension) are implausible yet meet the display rule.

## 1. Model reconstruction (script 67)

The fitted GAMs embed individual-level data and are git-ignored, so they existed only on the machine used for script 62 (Windows, R 4.3.3, mgcv 1.9-1). They were refitted here (macOS, R 4.5.1, mgcv 1.9.3) with `pm_build_cohorts()`, the same formulas and `bam(fREML, discrete = TRUE)`. Results:

| Check | H2 (hospitalisation) | H0 (mortality) |
|---|---|---|
| AIC, total EDF, smoothing parameters vs script 62 | identical (rel. diff ≤ 1.4e-12) | identical to 7e-9 (AIC), 6e-8 (EDF) |
| Basis columns with flipped sign | 16 (columns 4 and 6 of each profile block of the age × profile factor smooth) | 0 |
| Overall risk point vs canonical (max rel. diff) | 1.2e-12 | 3.5e-8 |
| Overall risk / RR / RD 95% CI vs canonical, original draws | ≤ 6e-14 | ≤ 1.3e-12 |
| Age-specific (5 original groups) risk and RR CI vs canonical | ≤ 6.3e-13 | ≤ 3.1e-12 |

**Why the sign alignment is needed.** Thin-plate bases come from an eigen-decomposition. Eigenvector signs are arbitrary and differed between platforms for 16 columns of the H2 factor smooth. Flipping a basis column leaves every fitted value unchanged and flips its coefficient.

**How it was applied.** The original draws were multiplied by the ±1 alignment vector. Reproducing the canonical CIs to machine precision confirms that the aligned draws give the same linear predictor as the originals for every draw.

**Where the files are.**
- Reconstructed models: `03_Output/cache/primary_models_reconstructed/` (git-ignored; contain individual-level data, do not share).
- Alignment vector: `reconstruction/basis_sign_alignment.csv`.

## 2. Task 1: paediatric age groups (script 68)

### 2.1 Validity of decoded fractional ages

- **The arithmetic is correct.** `NU_IDADE_N` decodes exactly to the cleaned `age_years` for every record. No code is unparseable, and outside infancy, age agrees with the birth year (`ANO_NASC`) in 100% of records where it is available.

- **One code is heavily over-represented.** 2,645 eligible records are coded **exactly 1 day** (code 2001). For comparison, ages of 2–7 days average **87 records per day**, so code 2001 occurs about 30 times more often (`age_groups/1b`).

- **These records do not look like neonates** (`age_groups/1a`):

  | Records | Any of DM/HTN/CKD | Crude hospitalisation risk | Crude death risk |
  |---|---|---|---|
  | Coded exactly 1 day | 9.9% | 8.9% | 0.30% |
  | Other ages of 0–29 days | 7.9% | 22.4% | 0.85% |
  | Ages of 1–11 months | 3.3% | 23.4% | 0.58% |
  | Ages 1–4 years (reference) | 0.75% | – | – |

  - Half of all infants with hypertension (153/300) are coded as 1 day.
  - Birth year cannot settle the question, because a defaulted birth date would also set the birth year.
  - The most likely explanation is a default birth date at entry, so some of these records may not be infants.

- **Minor anomalies:**
  - 34 records coded in months ≥ 12 (decoded ages 1.1–25 years);
  - 24 records coded in hours;
  - 7 records coded as 0 years.

### 2.2 Event support (`age_groups/2a`, `2b`)

| Outcome | Age group | Cases | Events | Crude risk | Profiles with ≥10 events and ≥10 non-events |
|---|---|---|---|---|---|
| Hospitalisation | <1 | 6,352 | 1,210 | 19.0% | None, HTN |
| | 1–14 (A) | 79,488 | 5,385 | 6.8% | None, DM, HTN, CKD |
| | 1–4 (B) | 13,174 | 1,635 | 12.4% | None |
| | 5–14 (B) | 66,314 | 3,750 | 5.7% | None, DM, HTN, CKD |
| Death | <1 | 7,721 | 41 | 0.53% | None (all 41 deaths) |
| | 1–14 (A) | 101,402 | 43 | 0.042% | None (42 deaths) |
| | 1–4 (B) | 16,501 | 16 | 0.097% | None (all 16) |
| | 5–14 (B) | 84,901 | 27 | 0.032% | None (26) |

### 2.3 Do the smooth age functions capture early-life risk? (`age_groups/3a`; Supplementary Figure: paediatric observed vs predicted)

O/E is observed / model-expected events.

- **Hospitalisation (H2): adequate at the reporting-group level.**
  - Option A/B groups: O/E 0.97–1.03 in every paediatric group (<1: 1.02, 95% CI 0.96–1.08).
  - Within infancy the smooth flattens the peak: O/E 1.20 at 3–5 months and 1.15 at 6–11 months.
  - It over-predicts at 2–4 years (O/E about 0.91).
  - These errors largely cancel within the reporting groups.
- **Death (H0): the common smooth cannot follow the steep early-life gradient.**
  - It under-predicts infant deaths and over-predicts deaths at 1–4 years:

    | Age group | O/E (95% CI) |
    |---|---|
    | <1 | 1.34 (0.96–1.81) |
    | 0–2 months, excluding the 1-day code | 2.30 (1.46–3.45) |
    | 1–14 | 0.75 (0.55–1.01) |
    | 1–4 | 0.63 (0.36–1.03) |

  - As a result, the g-computation marginal risk of death for None at <1 year is **0.342% (0.252–0.477)**, while the crude risk is 0.565% (41/7,253).

### 2.4 Recommendation: Option A

- **Clinical relevance.** Infants are the distinct high-risk paediatric group for both outcomes:
  - hospitalisation: 19.2% at <1 vs 6.7% at 1–14 years;
  - death: 0.53% vs 0.04%, crude.

  Separating <1 is therefore warranted. Splitting 1–14 adds a descriptive gradient for None but no profile-level information.
- **Event support.** At 1–4 years only None meets the display criterion for either outcome, and the death estimate rests on 16 deaths. Option A keeps ≥ 41 deaths in each paediatric group.
- **Model adequacy.** H0's misfit is largest at 1–4 years, so Option B would mostly display a smoothing artefact. Option A reduces this, but does not remove it for <1 (§4).

Statistical significance played no role in this choice. Option B estimates, figure and tables are provided (`age_groups/4a`, `figures/SuppFigure_Age_Specific_Marginal_Risks_OptionB`).

### 2.5 Recomputation and checks

- **Code change.** `pm_standardise()` gained a `cut_fun` argument, and `age_schemes` / `cut_age_scheme()` were added to `primary_models_functions.R`. The defaults are unchanged: re-running the original five groups through the new argument reproduces the canonical age-specific estimates (CI ≤ 3.1e-12).
- **Method.** Age-specific marginal risks, RRs and RDs vs None were computed by g-computation **within each new age group** from the per-combination predictions and the original draws. No aggregated estimate was disaggregated.
- **Identity checks, every model × scheme:**
  - **Overall = weighted age-specific:** both for the point estimate and for every one of the 4,000 draws (max abs diff ≤ 2.5e-15).
  - **Overall estimates unchanged:** they equal the canonical values (CI ≤ 1.3e-12; points ≤ 3.6e-8). The overall draws are bit-identical across schemes.
  - **Nesting is exact:** B(1–4, 5–14) collapses to A(1–14), and A(<1, 1–14) to the original 0–14, for points and every draw.

**Outputs:**
- `figures/Figure2_Age_Specific_Marginal_Risks_REVISED`: unchanged design and display rule (None always shown; other cells need ≥ 10 events and ≥ 10 non-events; 51 cells shown).
- `tables/SuppTable_Age_Specific_Marginal_Estimates_REVISED`: all 96 age × profile cells, with counts, risk, RR and RD.
- Supplementary age-specific RR figures for both outcomes.
- Legends in `legends/`.

## 3. Task 2: Figure 1 (script 69)

`figures/Figure1_Marginal_Risk_RR_RD_REVISED` (PDF and 600-dpi PNG, 183 × 160 mm).

**Unchanged from the current Figure 1:**
- the two-panel forest design and profile order;
- grouping by number of conditions;
- colours and the open marker for <10 events (mortality DM + CKD, 4 deaths).

**Changed:**
- **Columns.** The events/cases column is replaced by three aligned columns: marginal risk, % (95% CI); marginal RR (95% CI); marginal RD vs None, pp (95% CI).
- **Precision.** Risks and RDs use 2 decimals for hospitalisation and 3 for death (e.g. None 0.068% (0.063–0.075)); RRs use 2 decimals. Precision is consistent within each panel.
- **Wording.** Axis, legend and titles now use "marginal".

**Data source and checks:**
- Values come only from the canonical files `overall_standardised_risks.csv` and `overall_standardised_RRs.csv`.
- RR = risk / risk(None) and RD = risk − risk(None) hold unrounded (≤ 2e-14).

**Removing Table 2:**
- Its risks and RRs equal the Figure 1 values unrounded (≤ 2e-15). Table 2's risk text is reproduced exactly from them at its own precision.
- Its notes move to the Figure 1 legend.
- Observed events per profile were not in Table 1 (only cases), so they go to the new `tables/SuppTable_Observed_Counts_by_Profile`. That table lists cases, events, non-events and crude risk with Wilson CI; its cases match Table 1.
- See `tables/Table2_to_Figure1_crosswalk.csv`.
- **Knock-on edit:** the current Figure 3 legend cites "Table 2". Updated wording is in `legends/Figure3_legend_UPDATED_for_Table2_removal.docx`; the figure itself is unchanged.

## 4. Issues requiring a decision (no refitting done)

1. **H0 under-predicts infant mortality (refit required to fix).** Figure 2B (Panel C of the three-panel version) shows the model-smoothed infant risk (0.34%), not the observed 0.57%.
   - **If infant mortality is to be reported or interpreted:** refit H0 with more flexibility at young ages and compare as a sensitivity analysis. Options include an infant indicator or a smooth on log(age + c).
   - **Otherwise:** footnote the <1 death estimate as model-smoothed.
   - **Impact:** overall estimates are barely affected, because infants are 0.8% of the cohort.
2. **Ages coded as exactly 1 day (refit required for a sensitivity analysis).** These 2,645 records are probably misrecorded and sit in both model frames.
   - **Effect if excluded:** the observed 0–2-month risk rises from 16.8% to 23.9% (hospitalisation) and from 0.63% to 0.96% (death).
   - **Suggested next step:** a refit excluding them, or treating their age as missing.
3. **Implausible infant comorbidity cells (display decision only).** The <1 hypertension cell for hospitalisation (11 events / 216 cases; marginal RR 0.44) meets the retained display rule and is shown in Figure 2A. Half of these infants are coded as 1 day.
   - **Recommendation:** either suppress comorbidity profiles at <1 year (a pre-specified plausibility rule), or footnote the cell. It was **not** suppressed here because the brief asked to retain the existing criteria.
4. **Running on the original machine.** If the co-authors prefer to use the original model objects, scripts 68–69 run unchanged there. Expected differences are ≤ 1e-7 relative.

## 5. Additional requests: hospitalisation timing and three-panel Figure 2 (scripts 70–71)

### 5.1 Timing of hospitalisation (script 70)

The full report is `03_Output/hospitalisation_timing_audit/REPORT.md`. In summary:

- **Source of the admission date.** `DT_INTERNA` was read from the raw SINAN files and row-aligned to the cleaned file.
- **Completeness.** 80.1% of the 25,363 hospitalisations have an admission date (72.8–84.5% by year). Completeness is lower for None (78.9%) than for the comorbidity profiles (83–90%).
- **Interval.** Measured from `DT_SIN_PRI`, onset to admission has a median of 3 days (IQR 1–7). The share admitted within 7 / 14 / 28 / 84 / 168 days is 80.6 / 91.5 / 96.4 / 99.4 / 99.8%. Negative intervals are 4.7% of dated admissions.
- **Ascertained at notification.** 95.6% of admissions occur on or before the notification date, so hospitalisation is recorded when the case enters surveillance, not during follow-up.
- **Distributions by age and profile.** These are similar (medians 3–4 days), and late admissions are not concentrated in any profile.
- **Recommendation: no time restriction for the primary hospitalisation outcome, and the 84-day mortality cut-off should not be transferred.**
  - Excluding undated hospitalisations would inflate every age–sex-adjusted RR by 10–16%, because admission dates are missing more often in None.
  - Windows of 14 days or longer that keep undated hospitalisations as events change those RRs by less than 3%.
  - If a sensitivity analysis is wanted: admission within 14 days of onset (acute phase), with undated hospitalisations kept as events. This needs an H2 refit, which was not done.

### 5.2 Figure 2 redesigned as three panels (script 71)

**File:** `figures/Figure2_ThreePanel_Marginal_Absolute_Risk_REVISED_PanelC_PROVISIONAL.{pdf,png}`. It is 183 × 190 mm, as a vector PDF and a 600-dpi PNG.

**Layout:**
- **A:** hospitalisation, None + DM, HTN, CKD.
- **B:** hospitalisation, None + the four multimorbidity profiles.
- **C:** chikungunya-attributed death, all profiles.
- A and B sit side by side, with C at full width below. Age groups are the revised Option A groups.

**Values:**
- Values are the validated script-68 estimates (`age_groups/4a`), plotted unchanged. Nothing was re-estimated.
- The retained display rule applies: None always; other cells need ≥ 10 events and ≥ 10 non-events.
- The figure has 22 / 18 / 17 displayed cells in A / B / C. Cells not displayed are listed in `figures/..._cells_not_displayed.csv`.

**Design choices:**
- **Shared axis for A and B.** Both use the same log axis (1.77–36.2%; breaks 2, 5, 10, 20%) and show the identical None estimates and CIs. Panel C has its own log axis (0.02–12.2%).
- **Lines.** Lines join only adjacent displayed age groups.
- **Labels.** Axis titles read "Marginal absolute risk (%, log scale)". The figure title and legend use "marginal absolute risk".
- **Legend.** One legend is shared across panels, laid out in two rows (None + single conditions; multimorbidity). DM + CKD stays in the key but has no displayed cell for either outcome; the legend text says so.
- **Marker change.** Profile colours are unchanged. One marker changed relative to script 64: DM + HTN + CKD is now a solid square instead of a solid circle. The solid circle was identical to None's marker, and the two are now side by side in Panels B and C. Propagate this to other figures if the shared marker scheme is used elsewhere.

**Checks (22/22 pass):**
- Drawn values equal the input.
- None is identical in A and B.
- A and B have identical axes.
- Each profile has one colour, shape and fill.
- No line crosses a non-displayed age group.
- No CI is clipped.
- The overall estimate equals the weighted age-specific estimates for both models.
- The PNG width matches 600 dpi.

**Panel C is provisional.** It is labelled as such in red on the figure, and in the file name and legend. It shows the current endpoint (all SINAN-recorded chikungunya-attributed deaths, H0). After the mortality endpoint is agreed (unrestricted vs 84-day; mortality timing audit) and H0 is refitted if necessary:
1. Point `MORTALITY_ESTIMATES` in script 71 at the new age-specific estimates.
2. Set `PANEL_C_FINAL <- TRUE`.
3. Rerun. The file stem, the label and the overall-identity check update automatically.

Issues 1–2 in Section 4 (H0 infant under-prediction; ages coded as 1 day) also bear on Panel C and should be settled in the same refit. Issue 3 (the infant HTN cell) concerns Panel A.

The earlier two-panel `Figure2_Age_Specific_Marginal_Risks_REVISED` is kept unchanged for comparison.

## Files

| Folder | Content |
|---|---|
| `reconstruction/` | Reconstruction checks, basis-sign alignment, provenance |
| `age_groups/` | `0_key_numbers`, `1a`–`1b` age-code validity, `2a`–`2b` feasibility, `3a` observed vs predicted, `4a` age-specific estimates (A and B) |
| `figures/` | `Figure1_Marginal_Risk_RR_RD_REVISED`, `Figure2_Age_Specific_Marginal_Risks_REVISED` (Option A), Option B alternative, paediatric calibration, age-specific RR figures, plotted values / display status CSVs |
| `tables/` | Supplementary age-specific estimates (docx/csv), observed counts by profile (docx/csv), Table 2 crosswalk |
| `legends/` | Figure 1 and Figure 2 titles/legends (docx), calibration legend, updated Figure 3 legend, Markdown copies |
| `figures/` (script 71) | `Figure2_ThreePanel_Marginal_Absolute_Risk_REVISED_PanelC_PROVISIONAL` (pdf/png), plotted values and non-displayed cells CSVs |
| `legends/` (script 71) | `Figure2_ThreePanel_..._Title_and_Legend.{docx,md}` |
| `validation/` | `age_revision_checks.csv`, `figure1_revision_checks.csv`, `figure2_three_panel_checks.csv`, session info |
| `../hospitalisation_timing_audit/` | Hospitalisation timing audit (script 70): `REPORT.md`, tables, figure, legend, checks |
