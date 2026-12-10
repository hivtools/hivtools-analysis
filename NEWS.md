# hivtools.analysis 0.2.0

* Add SHIPP sexual-behaviour small-area model, ported from multi-agyw (`d59da33`, Adam Howes, Katie Risher): `sae_process` → `sae_fit` → `sae_sample` → `sae_differentiate`, plus `sae_prevalence_lor`. `sex` is an orderly parameter, replacing the duplicated `_men` tasks. Helpers from multi.utils are in `shared/sae_utils.R`; countries and levels come from the pooled packet's `sexbehav_analysis_level.csv`. See `docs/shipp-sae.md`.
* Add `reference` parameter to the SAE tasks: `TRUE` reads the Nov 2025 SHIPP inputs (`SHIPP_NOV2025_DIR`) to check the port reproduces that run. `sae_prevalence_lor` reproduces all non-missing Nov 2025 values (to 2e-7). Full model comparison pending.
* `sae_prevalence_lor` always fits the `sexpaid12m` group. The Nov 2025 script dropped it by accident in 21 country-sex combinations.
* Add `seed` parameter to `sae_differentiate` (default 1).
* `sae_fit`: add `theta_start` parameter (INLA start values; it still optimises from there) and cap INLA at 4 threads, as the default 14 (Hessian step) and 8 (integration step) ran out of memory on a 40 GB PC. An INLA failure now stops the task with its message.
* Fix the SAE random-effect priors: the prior name was given as `prec = "pc.prec"` (and `rho = "pc.cor1"`) instead of `prior = `, so INLA used loggamma(2.5, 0.01) instead of the PC prior P(σ > 2.5) = 0.01. The `tau_pc()` fix changes Model 2 (production); the AR1 fix is only in Models 3–4, which are not run.

# hivtools.analysis 0.1.0

* Set up hivtools-analysis as an orderly2 repo for downstream survey analyses. Survey extraction stays in hivtools-data; tasks here pull its published packets from the shared Dropbox archive.
* Add breastfeeding duration model by maternal HIV status, ported from InfantFeedingAnalysis (Rob Glaubius, `7a18b95`). `bf_fit` runs the joint Stan fit on `aaa_data_survey_breastfeeding`; `bf_outputs` writes `bf-post-hiv.csv`, `bf-pars-ceff.csv`, `bf-pars-reff.csv` and a fit-check PDF. Validated against the original code: input data identical for all 65 surveys, and the fit samples the same posterior (medians within 0.5 pp). (#1)
* Update `bf-model.stan` array declarations to `array[]` syntax, which current Stan requires. The model is otherwise unchanged.
* Add `seed` parameter to `bf_fit` (default `20210518`). Previously fits were unseeded, so re-running gave different point estimates; now outputs are reproducible.
* Add `vignettes/run_breastfeeding_analysis.Rmd`, a step-by-step guide to setting up, pulling the input packet and running the analysis.
* Add DESCRIPTION (version and dependencies) and MIT licence.
