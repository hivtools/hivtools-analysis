# SHIPP sexual-behaviour small-area model

District estimates of the proportion of people aged 15–49 in each sexual risk group, by sex, five-year age group and year, for the SHIPP tool. Inputs come from hivtools-data (`aaa_data_survey_sexbehav`, `aaa_data_areas`). For which surveys and respondents feed in, see hivtools-data `docs/shipp-survey-selection.md`.

## Where this fits in SHIPP

The SHIPP tool estimates the population in need of HIV prevention by sex, five-year age group, district and sexual behaviour. It runs in the Naomi web app after a Naomi fit and combines:

- Naomi district estimates of population, HIV prevalence, PLHIV and new infections;
- **this model**: the proportion of people aged 15–49 in each sexual behaviour group;
- key population (KP) size estimates (FSW, MSM, PWID) by region, and age at sexual debut;
- national consensus KP sizes and incidence from the UNAIDS estimates process.

This repo makes two of these inputs: the behaviour proportions (`sae_*` tasks) and the HIV prevalence log odds ratios by behaviour group (`sae_prevalence_lor`). The outputs go to naomi.resources `inst/extdata/shipp/`, which is updated each year for new surveys and boundary changes.

The tool then works in four steps:

1. **KP sizes by district and age.** Regional KP proportions are applied to Naomi district populations. Each KP is given an age distribution:
   - FSW: Gamma(29, 9), from Thembisa;
   - MSM: Gamma(25, 7), from Thembisa;
   - PWID: uniform, mean 29.4, SD 7.
   
   The FSW and MSM distributions are adjusted for each country's age at sexual debut. All PWID are treated as male.
2. **Behaviour groups.** People are split into four groups using this model's proportions:

   | Group | Definition |
   |---|---|
   | No sex | not sexually active in the last 12 months |
   | One regular | one cohabiting or marital partner |
   | Non-regular | non-regular partner(s) |
   | KP | FSW (women); MSM and PWID (men) |

   KPs are carved out of the general population: FSW only from women's non-regular group, and MSM and PWID proportionally from all men's groups.
3. **HIV prevalence by behaviour.** The log odds ratios from `sae_prevalence_lor` split Naomi's PLHIV between the behaviour groups. KPs use KP-to-general-population prevalence ratios. This gives the HIV-negative population in each group.
4. **New infections by behaviour.** Naomi incidence for each district, age and sex is held fixed and split across the groups with incidence rate ratios (IRRs). These are relative to one regular partner (= 1):

   | Group | Women | Men |
   |---|---|---|
   | No sex | 0 | 0 |
   | Non-regular | 1.72 (15–24), 2.1 (25–49) | 1.89 (15–24), 2.1 (25–49) |
   | FSW | 3–17, depending on local incidence | – |
   | MSM, PWID | – | 2.5–250 and 2.5–55 |

   KP new infections are then scaled to the national consensus KP incidence.

District-level behaviour estimates are uncertain, so SHIPP outputs are indicative rather than exact. The source for this section is the [SHIPP tool methods note](https://www.prepwatch.org/wp-content/uploads/2024/04/SHIPP-tool.html), and the behaviour model is described in Howes et al., *PLOS Global Public Health* ([10.1371/journal.pgph.0001731](https://doi.org/10.1371/journal.pgph.0001731)).

## Provenance

Ported from [multi-agyw](https://github.com/krisher1/multi-agyw) at `d59da33` (Adam Howes, Katie Risher), the code behind the Nov 2025 SHIPP outputs in naomi.resources `inst/extdata/shipp/`. Helpers come from multi.utils `3e555d7` (Adam Howes, MIT licence), copied into `shared/sae_utils.R`. The LOR step is ported from the Nov 2025 processing script `process_prevalence_lor.R`.

| Task | From multi-agyw | Output |
|---|---|---|
| `sae_process` | `process_all-data` (+ `_men`) | `areas.rds`, `survey_indicators_sexbehav.csv` |
| `sae_fit` | `fit_multi-sexbehav-sae` (+ `_men`) | `best-multi-sexbehav-sae.csv`, fitted INLA model |
| `sae_sample` | `process_sampling` (+ `_men`) | posterior samples of the linear predictor |
| `sae_differentiate` | `process_differentiate-high-risk` (+ `_men`) | `best-3p1-multi-sexbehav-sae.csv` (means, medians, 95% intervals) |
| `sae_prevalence_lor` | `process_prevalence_lor.R` | `prevalence_lor.csv` |

Every task takes `version`, `sex` (`"female"`/`"male"`; not `sae_prevalence_lor`, which does both) and `reference`.

## Model

Multinomial model of three risk groups (`nosex12m`, `sexcohab`, `sexnonregplus`), fitted as Poisson with an observation-level random effect (the "Poisson trick") in R-INLA. The response is the Kish effective count. Model 2 is used: IID category, age × country × category and country × category effects, a Besag spatial × category effect and an IID year × category effect. Each country is modelled at its analysis level from hivtools-data's `sexbehav_analysis_level.csv`, published in the pooled `aaa_data_survey_sexbehav` packet (`area_level` there).

`sae_prevalence_lor`: for each country and sex, a quasibinomial regression of national HIV prevalence by risk group gives log odds ratios against all, for ages 15–29 and 30–49. Countries with no usable data, or with unstable fits (CAF, BEN, ZWE; ZAF and GMB men), use the estimate pooled over all countries (`iso3 = "SSA"` in the output).

## Changes from upstream

- `sex` is an orderly parameter, replacing the duplicated `_men` tasks.
- The country list and admin levels are read from the pooled packet's `sexbehav_analysis_level.csv` instead of being hardcoded in multi.utils. `shared/sae_countries_nov2025.csv` keeps the Nov 2025 settings (34 countries; BWA is level 3 there, 2 in hivtools-data) for `reference = TRUE`.
- With `reference = FALSE`, the pooled packet and the BDI areas (pre-2026 boundaries) are pinned by ID in `shared/sae_utils.R` (`sae_pooled_id`, `sae_areas_id`).
- Settings that multi-agyw hardcoded are kept: three categories, Model 2 only, PHIA included, no space × time interactions. For men, observations with fewer than three categories are dropped, as in its "temporary fix".
- `functions.R` is sourced with `local = TRUE`. Otherwise `multinomial_model()` cannot see the data and the `tryCatch` turns the error into a silent `NULL`.
- Diagnostic plots are `print()`ed, so the PDFs are not blank.
- `sae_differentiate` reads the samples as an orderly dependency instead of a hand-copied file.
- `sae_prevalence_lor` always fits `sexpaid12m`. The Nov 2025 script skipped it whenever `pivot_wider` ordered that column after `all` (`across(nosex12m:all)`), leaving it NA in 21 country-sex combinations. In sparse cells the fit is degenerate (|LOR| about 19), in both versions.

## Validation

With `reference = TRUE`, `sae_process` reads the Nov 2025 inputs from `SHIPP_NOV2025_DIR` instead of hivtools-data:

- `process_all-data[_men]/survey_indicators_sexbehav.csv`
- `process_areas/`: the two boundary files from multi-agyw `src/process_areas`
- `hiv_prevalence/{women,men}/hiv_indicators_sexbehav.csv` (for `sae_prevalence_lor`)

- `sae_process` (2026-11-10): 34 countries, 3,263 areas and 123 surveys per sex, as in Nov 2025.
- `sae_prevalence_lor` (2026-11-10): 35 countries × 2 sexes. All 259 non-missing Nov 2025 values are reproduced to within 2e-7. The 19 that differ are the `sexpaid12m` values the original left NA.
- `sae_fit` → `sae_differentiate`: runs end to end for both sexes on a two-country subset (LSO, SWZ). Full comparison of `estimate_smoothed` with naomi.resources `{female,male}_best-3p1-multi-sexbehav-sae.csv`: pending (`shipp_testing/sae_validation/`).

## Not yet done

- Seed for `sae_sample`. `inla.posterior.sample(seed = )` forces a single thread, so it was left unseeded.
- Writing per-country files for naomi.resources.
