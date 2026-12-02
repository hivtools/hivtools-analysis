orderly::orderly_strict_mode()

params <- orderly::orderly_parameters(version = "2026", sex = "female", reference = FALSE,
                                      n_samples = 1000)

orderly::orderly_description(
  display = "SHIPP small-area model: posterior samples",
  long = "Samples of the linear predictor from the fitted multinomial model,
  drawn in batches of 20 to limit memory. Ported from multi-agyw@d59da33
  process_sampling / _men (Adam Howes, Katie Risher). Use n_samples = 1000
  for final results; 100 is enough for testing."
)

orderly::orderly_dependency(
  "sae_fit",
  "latest(parameter:version == this:version && parameter:sex == this:sex && parameter:reference == this:reference)",
  c("depends/best-multi-sexbehav-sae-fit.rds" = "best-multi-sexbehav-sae-fit.rds")
)

orderly::orderly_artefact(
  description = "Posterior samples of the linear predictor from the multinomial model",
  files = "multi-sexbehav-sae-samples.rds"
)

library(dplyr)
library(INLA)

S <- params$n_samples
#' Each inla.posterior.sample() call has ~100 s of fixed set-up, so batches are
#' as large as memory allows: 20 peaked at ~28 GB with the fit loaded
batch_size <- 20
stopifnot(S %% batch_size == 0)
n_batch <- S / batch_size

fit_file <- "depends/best-multi-sexbehav-sae-fit.rds"

#' orderly runs with echo = FALSE, so print() isn't seen: optional progress file
progress <- function(...) {
  if (nzchar(Sys.getenv("SAE_PROGRESS_FILE"))) {
    cat(format(Sys.time(), "%Y-%m-%d %H:%M"), params$sex, ..., "\n",
        file = Sys.getenv("SAE_PROGRESS_FILE"), append = TRUE)
  }
}

#' Each sample is the linear predictor only (selection = Predictor), as a
#' numeric vector. Batches go to disk and are combined after the fit is freed:
#' the fit (about 22 GB in memory) plus 1000 samples (about 12 GB) is more than
#' R's 32 GB limit on a 32 GB Mac.
#'
#' Batches go to a temporary folder, or to the environment variable
#' SAE_BATCH_DIR if set. With SAE_BATCH_DIR, a run that is interrupted (e.g. by
#' a Windows Update restart) can be re-run and reuses the batches already
#' saved. The folder's KEY file ties its batches to this fit (md5) and these
#' settings; a mismatch is an error rather than a silent mix. The folder is
#' deleted once the samples are combined. No seed is set for
#' inla.posterior.sample(), so draws from two sessions are as valid as from one.
batch_dir <- Sys.getenv("SAE_BATCH_DIR")
if (nzchar(batch_dir)) {
  dir.create(batch_dir, recursive = TRUE, showWarnings = FALSE)
  key <- sprintf("fit md5 %s; batch_size %d; n_samples %d",
                 unname(tools::md5sum(fit_file)), batch_size, S)
  key_file <- file.path(batch_dir, "KEY")
  if (file.exists(key_file)) {
    if (!identical(readLines(key_file), key)) {
      stop("SAE_BATCH_DIR '", batch_dir, "' holds batches for another fit or settings (",
           readLines(key_file), "). Empty it or use another folder.")
    }
  } else {
    if (length(list.files(batch_dir, "\\.rds$")) > 0) {
      stop("SAE_BATCH_DIR '", batch_dir, "' has batches but no KEY file")
    }
    writeLines(key, key_file)
  }
} else {
  batch_dir <- tempfile("sae_sample_")
  dir.create(batch_dir)
}

batch_file <- function(i) file.path(batch_dir, sprintf("%04d.rds", i))
todo <- which(!file.exists(batch_file(seq_len(n_batch))))
if (length(todo) < n_batch) {
  message("Reusing ", n_batch - length(todo), " batches from ", batch_dir)
  progress("reusing", n_batch - length(todo), "saved batches from", batch_dir)
}

if (length(todo) > 0) {
  fit <- readRDS(fit_file)
  for (i in todo) {
    print(i)
    samples_sub <- inla.posterior.sample(n = batch_size, result = fit,
                                         selection = list(Predictor = 0))
    stopifnot(all(startsWith(rownames(samples_sub[[1]]$latent), "Predictor:")))
    #' Write then rename, so an interrupted save never leaves a partial batch
    tmp <- paste0(batch_file(i), ".tmp")
    saveRDS(lapply(samples_sub, function(s) unname(s$latent[, 1])), tmp, compress = FALSE)
    stopifnot(file.rename(tmp, batch_file(i)))
    rm(samples_sub)
    progress("batch", i, "of", n_batch)
  }
  rm(fit)
}

gc()

eta_samples <- list()
for (i in seq_len(n_batch)) {
  eta_samples <- c(eta_samples, readRDS(batch_file(i)))
}
stopifnot(length(eta_samples) == S,
          length(unique(lengths(eta_samples))) == 1)

saveRDS(eta_samples, "multi-sexbehav-sae-samples.rds")
unlink(batch_dir, recursive = TRUE)
