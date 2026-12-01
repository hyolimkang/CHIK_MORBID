# Policy-translation extension of the v3 analysis: risk–burden landscape and outbreak case-mix severity

**Status: decision checkpoint.** Both candidate figures are complete and validated. Nothing has been committed or pushed. The v3 primary analysis, Figures 1–3 and every earlier output are unchanged (md5 and git checks, section 5).

| | |
|---|---|
| Output directory | `03_Output/primary_analysis_v3_84d_age1plus_noall7/policy_translation_extension/` |
| Scripts | `02_Script/100`–`103`, `v3_policy_functions.R`, `run_policy_extension_v3.R` (entry point) |
| Validation | **124 / 124 checks pass** (`POLICY_TRANSLATION_VALIDATION.csv`) |
| Inputs reused | v3 cohorts; canonical age-specific marginal estimates; the saved 4,000-draw age × profile standardised risks of script 94 |
| Not done | No model refitted, re-standardised or modified; no new exploratory model |

Population and models are as approved: ages ≥ 1 year, all-seven pattern excluded; hospitalisation H2 (769,108 cases, 24,134 events); 84-day mortality H0 with log(1 + age) (975,439 cases, 992 deaths); six age groups × eight core-condition profiles. **None** means no recorded DM, HTN or CKD.

---

## Candidate A. Individual risk versus population burden (Figure 4A)

**Files:** `figures/Figure4_CandidateA_Risk_Burden_Landscape.{pdf,png}` (180 × 128 mm), plotted values CSV, legend `legends/Figure4_CandidateA_Title_and_Legend.{docx,md}`. Supplementary: `SF_P1` (all strata, open markers for limited support), `STP1` (48 × 2 strata), `STP2`–`STP2c` (group shares, risk-ranked concentration, highest-risk vs largest-burden strata).

**Design.**
- Each point is one age × profile stratum.
- x: model-based marginal absolute risk (log scale), from the canonical v3 age-specific estimates.
- y: observed events in the stratum ÷ all observed events in the outcome cohort × 100. The full denominator includes every stratum; burden is not computed from modelled risks.
- Bubble area: cases in the stratum.
- The main panel shows strata with ≥ 10 events and ≥ 10 non-events: 32 hospitalisation strata and 17 mortality strata. The omitted strata hold 0.06% of cases and 0.24% of hospitalisations, and 1.9% of cases and 5.2% of deaths. Their number and share are printed on the figure.

### 1. Principal findings

| | Hospitalisation | Death within 84 days |
|---|---|---|
| Five highest-risk adequately supported strata: risk; % of cases; % of events | 14.5–29.0%; 0.11%; **0.8%** | 197–972 per 10,000; 0.61%; **15.6%** |
| Five largest-burden strata: risk; % of cases; % of events | 2.0–12.3% (all None); 83.5%; **74.6%** | 3.1–132 per 10,000; 77.7%; **56.4%** |
| None (no recorded core condition): % of cases / events | 86.1% / 78.5% | 87.0% / 47.4% |
| DM, HTN or DM + HTN: % of cases / events | 13.5% / 19.8% | 12.6% / 46.1% |
| CKD-containing profiles: % of cases / events | 0.40% / 1.7% | 0.37% / 6.6% |
| DM + HTN + CKD aged ≥ 75: risk; % of events | 29.0%; 0.18% | 972 per 10,000; 1.7% |
| Aged ≥ 60 with HTN or DM + HTN: % of cases / events | 5.8% / 11.1% | 5.4% / **33.7%** |
| Spearman correlation, risk vs burden share (adequate strata) | −0.56 | −0.23 |

- **Hospitalisation** burden is concentrated in common, lower-risk strata. Cases without a recorded core condition aged 15–39 years make up 28.5% of all hospitalisations at a 2.4% risk. Children aged 1–4 years without a recorded condition have both high risk (12.3%) and a visible burden share (6.7%).
- **Mortality** burden is split differently. About half of deaths occur in people with no recorded core condition, mostly at young-adult and older ages. A third occur in older people with HTN or DM + HTN: moderate-to-high risk in a fairly common group. CKD-containing profiles carry the highest risks but 6.6% of deaths.
- **Risk-ranked concentration (descriptive).** Ranking strata from highest to lowest risk:
  - **Mortality:** the strata holding the top 5.7% of cases account for 51.2% of deaths. Risk stratification concentrates deaths reasonably well, largely through age.
  - **Hospitalisation:** the strata holding the top 12.5% of cases account for 29.6% of hospitalisations. Stratification by age and profile concentrates hospitalisations far less.

### 2. New question beyond Figures 1–3

Figures 1–3 report **risk** (per case). Candidate A adds **where events actually occur**, using observed counts on a separate axis. It shows that the profiles with the largest RRs in Figures 1 and 2 contribute little to the total number of hospitalisations, and a minority of deaths. This is new information, but the x-axis repeats the Figure 2 estimates, so the novelty sits in the burden axis and in the juxtaposition.

### 3. Implications

- **Individual clinical care:** older patients with CKD-containing profiles, especially DM + HTN + CKD, have the highest individual risks. That supports targeted assessment and follow-up of such patients when they present.
- **Population planning:** bed and staffing needs are dominated by large numbers of lower-risk patients, including children and adults without recorded conditions. A strategy aimed only at high-risk comorbidity profiles would address a small fraction of hospitalisations and a minority of deaths.
- **Mortality:** older patients with HTN or DM + HTN are an intermediate group that is both common and at substantial risk. These are descriptive implications; no risk threshold or treatment rule is implied.

### 4. Assumptions and limitations

- **Burden shares are observed distributions,** not attributable fractions, preventable events or treatment effects. They depend on how common each stratum is among notified cases with a recorded outcome.
- **x and y are different quantities.** The marginal risks are standardised to each age group's national covariate distribution, not to the stratum's own; they are model-based. The burden shares are crude observed counts.
- **"None" does not mean healthy.** It includes unrecorded conditions; under-recording of conditions would move events from comorbidity profiles into None.
- **Omitted strata.** The main panel omits limited-support strata (5.2% of deaths). Their risks are largely extrapolated and model-dependent (Checkpoint 2), and they are shown only in SF P1.
- **Mortality** is recorded mortality; hospitalisation status is missing for 27.8% of eligible cases.

### 5. Proposed Methods and Results paragraphs

> **Methods.** To contrast individual risk with population burden, we cross-classified each outcome cohort by the six age groups and eight core-condition profiles (48 strata). For each stratum, we compared the model-based marginal absolute risk, standardised to the national distribution of exact age, sex, calendar year and state within the age group, with the observed burden share: observed events in the stratum divided by all observed events in the outcome cohort. Burden shares were computed from observed counts, not from modelled risks, and every stratum contributed to the denominator. The main display was restricted to strata with at least 10 events and 10 non-events; all strata are shown in Supplementary Figure P1. Burden shares are descriptive and were not interpreted as attributable or preventable fractions.

> **Results.** The strata with the highest individual risks contributed few observed events (Figure 4).
> - **Hospitalisation.** The five highest-risk strata with adequate support (CKD-containing profiles at older ages, and CKD at 5–14 years; marginal risks 14.5–29.0%) comprised 0.1% of cases and 0.8% of hospitalisations. The five strata with the largest burden, all without a recorded core condition, comprised 83.5% of cases and 74.6% of hospitalisations at marginal risks of 2.0–12.3%.
> - **Mortality.** The five highest-risk strata, all aged ≥75 years (197–972 deaths per 10,000 cases), contributed 15.6% of deaths. Cases aged ≥60 years with hypertension, alone or with diabetes, comprised 5.4% of cases and 33.7% of deaths.
> - **Overall.** CKD-containing profiles comprised 0.4% of cases, 1.7% of hospitalisations and 6.6% of deaths. Cases without a recorded core condition accounted for 78.5% of hospitalisations and 47.4% of deaths.

### 6. Recommendation

**Include as the main Figure 4: moderate added value, low analytical risk.**
- **For:** it uses observed counts and the already-validated risks, with no new modelling. The message (high individual risk ≠ high population burden; hospitalisation burden dominated by people without recorded conditions) is robust to every v3 sensitivity analysis, because the burden axis is model-free.
- **Against:** the x-axis repeats Figure 2. If space is limited, the same message can be given in two sentences of Results plus STP2, with the figure in the supplement.

---

## Candidate B. Outbreak case-mix severity scenarios (Figure 4B)

**Files:** `figures/Figure4_CandidateB_Outbreak_Case_Mix_Severity.{pdf,png}` (180 × 200 mm), plotted values CSV, legend. Supplementary:
- `SF_P2`: age vs composition contributions, all state-years.
- `STP3`: case mix and retention, all 242 state-years.
- `STP4`: complete scenario results for 96 state-years with paired-draw intervals.
- `STP5`: robustness summary.
- `STP6`: national case mix, eligible vs outcome cohorts.
- `STP7`: cell-level composition terms.

**Design.**
- **Case-mix units:** state of residence × event year (2017–2025) in the full v3 eligible population (1,065,236). 96 of 242 state-years have ≥ 1,000 cases (96.9% of eligible cases; 21 states); 146 smaller ones are excluded and listed. State-years are surveillance case-mix units, not distinct outbreaks.
- **Common risk surface:** r(a,p), the canonical v3 age × profile marginal risks. The within-age-group covariate distribution (exact age, sex, calendar year, state) is held at the national outcome-cohort distribution in every scenario. Only the six-band age distribution and the profile composition vary.
- **Scenarios:**
  - B0 = national case mix;
  - B1 = state-year age distribution × national profile mix within age;
  - B2 = state-year joint age × profile distribution.

  Each is expressed per 10,000 cases and computed on each of the 4,000 saved paired draws. Interval bounds for differences are paired-draw percentiles.
- **Representative state-years (panels C, D):** a fixed rule per outcome: the three largest positive and three largest negative total differences, the two closest to the median, and the largest positive and negative composition contributions.

### 1. Principal findings

| per 10,000 eligible cases | Hospitalisation | Death within 84 days |
|---|---|---|
| B0, national reference (95% interval) | 311.8 (308.3–316.1) | 10.3 (9.9–11.2) |
| B2 range across 96 state-years (10th–90th percentile) | 283.8–424.4 (295.0–342.0) | 5.4–17.7 (7.2–13.4) |
| B2 / B0 range | 0.91–1.36 | 0.52–1.72 |
| SD across state-years: age (B1 − B0) vs composition (B2 − B1) | **19.1 vs 8.5** | **1.76 vs 1.27** |
| Share of between-state-year variance of B2 − B0: age / composition | 85% / 17% | 51% / 26% |
| Composition, B2 vs B1: range (median) | −4.3% to +11.4% (−0.1%) | **−23.8% to +50.1%** (+0.2%) |
| State-years with \|composition\| > 10% of B1 | 1 | 39 |
| Composition interval excludes 0 | 90 / 96 | 84 / 96 |
| Median \|composition\| vs median half-width of its interval | 5.1 vs 0.64 | 0.73 vs 0.16 |

**Age structure** drives the hospitalisation burden. For example, PB 2024 (11.5% of cases aged 1–4 years, 18.9% aged 5–14 years) has +113 expected hospitalisations per 10,000 from age alone.

**Composition** adds little to hospitalisation burden but materially changes expected mortality in some state-years:
- ES 2020: +5.1 deaths per 10,000 (+50% vs the age-informed scenario); 27.6% of cases had a recorded core condition.
- PR 2025: +3.6 (+29%).
- BA 2018: −2.3 (−24%).

The largest positive totals for mortality combine an older age structure with a more comorbid recorded case mix: SP 2025 has +4.8 from age and +2.6 from composition, with 29% of cases aged ≥ 60 years.

The composition contribution is larger than model uncertainty in most state-years. For hospitalisation, however, it is small in absolute and relative terms.

### 2. Robustness and interpretability (STP5)

- **Rare CKD profiles do not drive the composition contribution.** CKD-containing cells account for 31% (hospitalisation) and 35% (mortality) of the summed absolute cell terms. Removing their terms leaves the contribution almost unchanged (correlation 0.97 and 0.95).
  - Attribution: B2 − B1 = Σ wS(a)[wS(p|a) − wN(p|a)][r(a,p) − r(a,None)], which holds exactly.
- **Limited-support cells were kept, not dropped or renormalised.** They contribute:
  - 0.26% of B0 for hospitalisation and 5.7% for mortality;
  - for mortality, a median 5.6% (maximum 18%) of state-year B2 and 21% of the absolute composition terms; 8% for hospitalisation.
  - Mortality composition estimates therefore carry the rare-profile model dependence described at Checkpoint 2. The mortality model has no age × profile interaction, so profile RRs are constant across ages.
- **Ages ≥ 40 years** account for 78% (hospitalisation) and 94% (mortality) of the absolute composition terms. These ages are well supported, and the existing ≥ 40-year standardisation changed RRs by −7% to +10% (hospitalisation) and ≤ 2.5% (mortality). No new model was fitted.
- **Recording practice.** The composition contribution tracks the proportion of cases with any recorded core condition (r = 0.89 for hospitalisation, 0.84 for mortality). That proportion ranges from 4.6% to 27.6% across retained state-years. Part of the state-year composition signal may reflect differences in recording completeness and practice rather than true comorbidity prevalence.
- **Selection: eligible vs known-outcome case mix.**
  - National total variation distance: 0.9% (hospitalisation), 0.2% (mortality).
  - Per state-year median: 1.8% and 0.7%.
  - Correlation between B2 computed from the two case mixes: 0.92 and 0.99.
  - The largest discrepancy, +63 hospitalisations per 10,000 in RN 2018, occurs where only 39% of cases had a recorded hospitalisation status.
  - Applying complete-case risks to the eligible case mix is therefore reasonable nationally and for mortality, but less certain for state-years with poor hospitalisation recording.

### 3. New question beyond Figures 1–3

For a fixed number of confirmed cases, how much does the severe-outcome burden depend on who is infected, and how much does the comorbidity mix add beyond age? Figures 1–3 cannot answer this, because they standardise case mix away. The answer is outcome-specific:
- **Hospitalisation:** mostly an age question; composition adds −4% to +11%.
- **Mortality:** both; composition shifts expected deaths by up to −24% / +50%, comparable in spread to age.

### 4. Implications

- **Outbreak preparedness:** expected hospital demand per 1,000 notified cases can be anticipated mainly from the age distribution of cases, for example outbreaks with many young children or with older populations.
- **Mortality planning:** expected deaths also depend on the recorded comorbidity profile of the affected population. Settings with older, more comorbid case mixes may expect up to about 1.7 times the national mortality burden per case.
- **Surveillance:** variation in recorded comorbidity prevalence across states (4.6–27.6%) limits how far notified-case composition can be used for planning without better recording.

### 5. Assumptions and limitations

1. **Transportability:** risks come from complete-case outcome cohorts and are assumed to apply to the full eligible case mix.
2. **Fixed national covariate distribution:** within each age band, the covariate distribution is national. State and year differences in baseline severity (including the state random effects) are deliberately excluded, so B is a case-mix contrast, not a prediction for a given state.
3. **Ordered decomposition:** age first, then composition. The split is not unique, and neither part is a causal effect of age or of underlying conditions.
4. **Uncertainty:** intervals reflect model parameter uncertainty conditional on the observed case mix. They exclude case-mix sampling variability and forecast uncertainty.
5. **Not forecasts:** these are not transmission forecasts, infection estimates or predictions of prevented outcomes.
6. **Recording:** recorded comorbidity reflects recording practice (above). Mortality composition estimates inherit rare-profile model dependence.
7. **Size threshold:** the 1,000-case threshold is pragmatic; 146 small state-years (3.1% of cases) are excluded from the comparison but included in the national reference.

### 6. Proposed Methods and Results paragraphs

> **Methods.** To assess how case mix shapes the expected severity burden, we characterised the joint distribution of the six age groups and eight core-condition profiles among all eligible confirmed cases in each state-year (state of residence × calendar year of symptom onset), retaining state-years with at least 1,000 eligible cases as surveillance case-mix units.
>
> We applied a common risk surface, the age group × profile marginal risks from the primary models with the national within-age-group distribution of exact age, sex, calendar year and state held fixed, to three case mixes of 10,000 cases:
> - the national joint distribution (B0);
> - the state-year age distribution combined with the national profile distribution within each age group (B1);
> - the observed state-year joint distribution (B2).
>
> B1 − B0 and B2 − B1 were interpreted as an ordered decomposition into age-distribution and additional composition contributions, not as causal effects. Uncertainty intervals were obtained from 4,000 paired coefficient draws applied identically to all scenarios. They reflect model parameter uncertainty conditional on the observed case mix.

> **Results.** Ninety-six state-years (96.9% of eligible cases) were retained. Under the national case mix, 311.8 (95% interval 308.3–316.1) hospitalisations and 10.3 (9.9–11.2) deaths within 84 days were expected per 10,000 confirmed cases.
> - **Range across state-years:** expected burdens ranged from 0.91 to 1.36 times the national reference for hospitalisation and from 0.52 to 1.72 times for death (Figure 4).
> - **Hospitalisation:** differences in expected hospitalisations arose mainly from age structure (between-state-year SD 19.1 per 10,000 for the age contribution vs 8.5 for composition). Composition changed expected hospitalisations by −4.3% to +11.4% relative to the age-informed scenario.
> - **Death:** composition contributions were comparable to those of age (SD 1.27 vs 1.76 per 10,000) and ranged from −23.8% to +50.1%. They were not explained by rare CKD-containing profiles, and they closely tracked the proportion of cases with any recorded core condition (4.6–27.6% across state-years).

### 7. Recommendation

**Supplementary, or a condensed main-text statement, rather than the main Figure 4.**
- **For:** it answers a genuinely new preparedness question, and the age-vs-composition contrast between outcomes is informative.
- **Against:**
  - The hospitalisation composition effect is small.
  - The mortality composition effect is material but cannot be separated from state-level differences in comorbidity recording (r = 0.84–0.89 with recorded prevalence).
  - It rests on several assumptions: transportability, fixed national covariates, state-years as outbreak proxies.
  - It adds a four-panel figure of analytical complexity to a paper whose core estimand is profile-specific risk.

If the journal or audience is preparedness-oriented, panels B and D (mortality) could be promoted to a two-panel main figure, with the recording caveat in the legend.

---

## Overall recommendation

| | Novelty beyond Figures 1–3 | Robustness | Main-figure recommendation |
|---|---|---|---|
| **A. Risk–burden landscape** | Moderate (new burden axis) | High: model-free y-axis; x from validated estimates | **Yes** (or supplement if space is tight) |
| **B. Case-mix scenarios** | Higher (new question) | Moderate: recording practice, transportability, rare-profile dependence for mortality | **Supplement** (main only in condensed mortality form) |

Neither candidate changes the primary conclusions. Candidate A is the safer addition; candidate B is better treated as a supplementary preparedness analysis.

## Validation (`POLICY_TRANSLATION_VALIDATION.csv`: 124 / 124)

| Script | Checks | Content |
|---|---|---|
| 100 | 40 | Stratum counts vs cohorts, canonical estimates and Checkpoint 1 support table; shares sum to 100%; risks and CIs equal the saved draws; figure layers equal the CSVs; bubble area ∝ cases |
| 101 | 32 | Eligible population and outcome subsets; state-year and national distributions sum to 1; conditional distributions; risk surface equals canonical estimates; B2 − B0 = (B1 − B0) + (B2 − B1) at point and draw level; exact cell and age attributions; valid expected counts; retention rule |
| 102 | 14 | Figure 4B and SF P2 layers equal the scenario table; identical axes and 1:1 aspect in panels A–B; equality line; selection rule |
| 103 (independent) | 38 | Base-R re-tabulation of cohorts and state-year counts; scenarios and every paired-draw interval recomputed by explicit loops over the 3-d draw array; figure CSVs vs tables; fonts embedded; **preservation** (md5 of every v3 output and model before vs after; git clean for tracked v3, primary-model and manuscript outputs) |

## Reproducibility

`Rscript 02_Script/run_policy_extension_v3.R` runs scripts 100–103 (about 30 seconds) and writes logs to `logs/`. It requires the local, git-ignored v3 standardised draws (`estimates/primary_v3_standardised_risk_draws.rds`). Scenario draws are saved as `data/A2_scenario_draws.rds`; this file is git-ignored by the existing `*_draws.rds` rule. All other outputs are aggregate. The cell-level tables contain small counts, as the existing v3 support tables already do. Session information is in `logs/sessionInfo_policy_extension.txt`.
