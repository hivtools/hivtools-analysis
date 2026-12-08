# SHIPP SAE speed-up experiments

Three ways to make the sexual-behaviour small-area model cheaper, compared
with the validated `reference = TRUE` packets (Nov 2025 inputs). Not part of
the orderly pipeline.

| Method | What changes | Expected result |
|---|---|---|
| `inla_full` | Nothing: today's fit (all ~1.5M cells), for subset comparisons | Same as baseline |
| `inla_obs` | Variant 1: fit only cells with data; predictions rebuilt from the effects | Same model, so point estimates equal to numerical noise |
| `tmb` | Variant 3: same model in TMB, multinomial likelihood, no `obs_idx` effects | Close, not identical (different approximation) |

All three then use variant 2: draw only the random effects (a few thousand
numbers per draw) and rebuild predictions, instead of drawing INLA's Predictor
(~1.5M per draw, 12 GB for 1000).

## Inputs

`shipp_testing/sae_speedups/baseline/<sex>/` in Dropbox (or set
`SAE_BASELINE_DIR`), copied from the Windows packets (see `SOURCE.txt`):

- `areas.rds`, `survey_indicators_sexbehav.csv`: the inputs of the baseline fit
- `best-multi-sexbehav-sae.csv`: baseline `sae_fit` output
- `best-3p1-multi-sexbehav-sae.csv`: baseline `sae_differentiate` output

Countries and levels: `shared/sae_countries_nov2025.csv`. Make the baseline
folder available offline first.

## Packages

INLA, TMB, Matrix, MASS, naomi, sf, spdep, dplyr, tidyr, readr. TMB needs a
C++ compiler (Xcode command-line tools on the Mac, Rtools on Windows).
`matrixStats` is used if installed (faster quantiles).

## Running

From this folder. Start with a small subset; there the baseline packets don't
apply (different model), so compare against `inla_full` on the same subset:

```sh
Rscript run_experiment.R sex=female method=inla_full iso3=MWI,ZMB,ZWE samples=200
Rscript run_experiment.R sex=female method=inla_obs  iso3=MWI,ZMB,ZWE samples=200
Rscript run_experiment.R sex=female method=tmb       iso3=MWI,ZMB,ZWE samples=200
Rscript compare.R run=out/female_inla_obs_MWI-ZMB-ZWE against=out/female_inla_full_MWI-ZMB-ZWE
Rscript compare.R run=out/female_tmb_MWI-ZMB-ZWE      against=out/female_inla_full_MWI-ZMB-ZWE
```

Then the full model against the baseline packets (no `inla_full` needed):

```sh
Rscript run_experiment.R sex=female method=inla_obs
Rscript run_experiment.R sex=female method=tmb
Rscript compare.R run=out/female_inla_obs
Rscript compare.R run=out/female_tmb
```

Options: `samples` (default 1000), `threads` (INLA, e.g. `8:1`), `theta`
(INLA start values), `seed`, `out`.

Each run writes `out/<run>/`: `results.rds` (per row: keys, `prob_fit`, and
`prob_mean/median/lower/upper` from the draws), `info.csv` (rows, step times,
θ, checks), `log.txt`. INLA runs also write `inla_group_sums.csv`.

**Memory:** `info.csv` has R's own peak (`r_peak_mb`); INLA runs as a separate
program, so watch its peak in Activity Monitor (or run under `/usr/bin/time -l`).

## Checks built in

- `inla_*`: the effects plus the `obs_idx` effect must reproduce INLA's own
  linear predictor on the fitted rows (`rebuild_check_max_abs` in `info.csv`;
  ~1e-4 or less is rounding in INLA's experimental mode, a layout mistake would
  be order 0.1–1).
- `compare.R` stops unless every row joins to the baseline with the same
  area, age, year, indicator and survey.

## What to look at

- Times (`time_fit_s`, `time_sample_s`) and peak memory against the baseline
  (female fit ~8.5 h on the Mac; sampling ~5.5 h on Windows, 28 GB peak).
- `inla_obs`: `prob_fit` differences should be at noise level (the baseline
  itself matched Nov 2025 to 4e-4); θ should match the baseline's
  (female 2.5038 0.9134 1.8568 2.0350 4.7458; male 2.4544 -0.4915 1.7164 2.3282 4.1166).
- Samples (all methods): differences in `prob_lower/upper` relative to the
  interval width should be small and centred on 0 (Monte Carlo noise).
- `tmb`: θ against INLA's, and `width_ratio_minus_1` (TMB doesn't integrate
  over θ, so intervals may be slightly narrower).

## Smoke test (Windows, 2026-12-08, LSO only, 20 draws, 2 threads)

| | inla_full | inla_obs |
|---|---|---|
| Rows in fit | 5,670 | 1,260 |
| Fit | 7.8 s | 4.2 s |
| Sampling | 21.8 s | 8.5 s |
| θ | 2.79848 1.32745 5.52019 4.8751 4.01702 | 2.79846 1.32749 5.52018 4.87511 4.01702 |
| Rebuild check | 5.9e-5 | 3.0e-5 |

`prob_fit` max difference 2.2e-4. Sample summaries differed by up to 0.1, as
expected from 20 draws. INLA's group sums were all ~0, so `constr = TRUE`
applies per group, as `sexbehav_tmb.cpp` assumes. TMB not tested: no C++
compiler on the Windows PC.

## Known approximations in `tmb`

- Sum-to-zero constraints are soft (sd 0.001 × n), per group (each column),
  matching INLA (see the smoke test).
- ICAR: scaled per connected component as INLA's `scale.model`; islands are
  N(0, 1/τ). INLA's handling of islands may differ slightly.
- θ uncertainty comes only from the Gaussian joint approximation, not INLA's
  integration over θ.
