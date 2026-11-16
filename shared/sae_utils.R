## Helpers for the SHIPP sexual-behaviour small-area model (sae_* tasks).
##
## Vendored from multi.utils (Adam Howes, MIT licence), krisher1/multi.utils
## branch expand_countries at 3e555d7, which multi-agyw@d59da33 used. Copied
## unchanged except that the country configuration (priority_iso3(),
## analysis_level(), admin1_level()) is read from a CSV instead of hardcoded.

## Country configuration: one row per country, in the order the model indexes
## areas. sae_countries.csv matches hivtools-data's extraction levels;
## sae_countries_nov2025.csv is multi.utils@3e555d7, for reproducing the
## Nov 2025 SHIPP run.
sae_countries <- function(reference = FALSE) {
  file <- if (reference) "sae_countries_nov2025.csv" else "sae_countries.csv"
  utils::read.csv(file)
}

## Named vectors, as multi.utils::analysis_level() / admin1_level() returned
sae_analysis_level <- function(countries) {
  stats::setNames(countries$analysis_level, countries$iso3)
}

sae_admin1_level <- function(countries) {
  stats::setNames(countries$admin1_level, countries$iso3)
}

## INLA priors
tau_fixed <- function(x) {
  list(prec = list(initial = log(x), fixed = TRUE))
}

tau_pc <- function(x, u, alpha) {
  list(prec = list(prec = "pc.prec", param = c(u, alpha), initial = log(x)))
}

## Categorical -> consecutive integer index for INLA random effects
to_int <- function(x) {
  as.integer(as.factor(x))
}

stable_softmax <- function(x) {
  x <- x - max(x)
  exp(x) / sum(exp(x))
}

constrain_interval <- function(x, lower = 0, upper = 1, verbose = TRUE) {
  if (verbose) {
    message(
      paste0(
        "There are: ", sum(x < lower), " values < ", lower, " and ", sum(x > upper),
        " values > ", upper, ". If they exist, these values have been set to be inside [0, 1]!"
      )
    )
  }
  x <- pmin(upper, x)
  x <- pmax(lower, x)
  x
}

cbpalette <- function() {
  c("#56B4E9", "#009E73", "#E69F00", "#F0E442", "#0072B2", "#D55E00", "#CC79A7", "#999999")
}
