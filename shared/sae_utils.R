## Helpers for the SHIPP sexual-behaviour small-area model (sae_* tasks).
##
## Vendored from multi.utils (Adam Howes, MIT licence), krisher1/multi.utils
## branch expand_countries at 3e555d7, which multi-agyw@d59da33 used. Copied
## unchanged except that the country configuration (priority_iso3(),
## analysis_level(), admin1_level()) is read from a CSV instead of hardcoded.

## hivtools-data packets used when reference = FALSE. Pinned so that a later
## push can't change a run's inputs. BDI areas are the pre-2026 boundaries,
## which the pooled BDI survey rows use.
sae_pooled_id <- "20261211-130959-1f4c4c13"
sae_areas_id <- c(BDI = "20260819-093958-4a1724e2")

## Country configuration: one row per country, in the order the model indexes
## areas. reference = FALSE: the pooled packet's sexbehav_analysis_level.csv,
## which the task must have pulled into depends/. reference = TRUE:
## sae_countries_nov2025.csv (multi.utils@3e555d7), the Nov 2025 SHIPP run.
sae_countries <- function(reference = FALSE) {
  if (reference) {
    return(utils::read.csv("sae_countries_nov2025.csv"))
  }
  x <- utils::read.csv("depends/sexbehav_analysis_level.csv")
  names(x)[names(x) == "area_level"] <- "analysis_level"
  x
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
  list(prec = list(prior = "pc.prec", param = c(u, alpha), initial = log(x)))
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

## Parallel lapply that runs the same on macOS, Linux and Windows.
##
## Forking (mclapply) is used where the OS supports it, and a PSOCK cluster
## (parLapply) on Windows, which can't fork. Each element of X gets its own
## L'Ecuyer-CMRG stream, drawn in order from the session's RNG state, so the
## results depend only on the seed: not on the OS, the backend or the number of
## cores. Needs RNGkind("L'Ecuyer-CMRG") and set.seed() first.
##
##   backend <- sae_parallel_start()
##   res <- sae_lapply(X, FUN, backend, ...)
##   sae_parallel_stop(backend)
##
## FUN must be self-contained: on Windows it runs in a fresh R session, so pass
## anything it needs through `...` and call package functions as pkg::fun().
sae_parallel_start <- function(cores = max(1, parallel::detectCores() - 2)) {
  type <- if (cores == 1) {
    "serial"
  } else if (.Platform$OS.type == "windows") {
    "psock"
  } else {
    "fork"
  }
  ## makePSOCKcluster() draws a random port from the session's RNG; restore the
  ## state so starting a cluster doesn't change the results
  seed <- get0(".Random.seed", envir = globalenv(), inherits = FALSE)
  cl <- if (type == "psock") parallel::makePSOCKcluster(cores) else NULL
  if (!is.null(seed)) assign(".Random.seed", seed, envir = globalenv())
  message("sae_parallel_start: ", type, " backend, ", cores, " core(s)")
  list(type = type, cores = cores, cl = cl)
}

sae_parallel_stop <- function(backend) {
  if (!is.null(backend$cl)) parallel::stopCluster(backend$cl)
  invisible(NULL)
}

## One RNG stream per element; advances the session's RNG state past them, so
## successive calls get fresh streams.
sae_rng_streams <- function(n) {
  if (RNGkind()[1] != "L'Ecuyer-CMRG") {
    stop("Call RNGkind(\"L'Ecuyer-CMRG\") and set.seed() before sae_lapply()")
  }
  s <- get(".Random.seed", envir = globalenv())
  streams <- vector("list", n)
  for (j in seq_len(n)) {
    s <- parallel::nextRNGStream(s)
    streams[[j]] <- s
  }
  assign(".Random.seed", parallel::nextRNGStream(s), envir = globalenv())
  streams
}

sae_lapply <- function(X, FUN, backend, ...) {
  jobs <- Map(function(x, seed) list(x = x, seed = seed),
              X, sae_rng_streams(length(X)))
  ## The serial backend runs the jobs in this session, and they reset the RNG
  ## state: put it back afterwards so the next call gets the same streams on
  ## every backend
  next_seed <- get(".Random.seed", envir = globalenv())
  on.exit(assign(".Random.seed", next_seed, envir = globalenv()))
  worker <- function(job, FUN, ...) {
    assign(".Random.seed", job$seed, envir = globalenv())
    FUN(job$x, ...)
  }
  ## Detach both functions from their enclosing environments: otherwise a PSOCK
  ## cluster serialises those environments (here, all of the task's data) to
  ## the workers with every job. Done on every backend so a FUN that isn't
  ## self-contained fails on the Mac too, not only on Windows.
  environment(worker) <- globalenv()
  environment(FUN) <- globalenv()
  res <- switch(backend$type,
    serial = lapply(jobs, worker, FUN, ...),
    fork = parallel::mclapply(jobs, worker, FUN, ..., mc.cores = backend$cores),
    psock = parallel::parLapply(backend$cl, jobs, worker, FUN, ...)
  )
  failed <- vapply(res, inherits, logical(1), "try-error")
  if (any(failed)) {
    stop("sae_lapply: ", sum(failed), " job(s) failed; first error: ",
         res[[which(failed)[1]]])
  }
  res
}
