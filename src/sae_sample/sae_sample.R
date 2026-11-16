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

fit <- readRDS("depends/best-multi-sexbehav-sae-fit.rds")

#' Each sample is the linear predictor only (selection = Predictor), as a
#' numeric vector. Batches go to disk and are combined after the fit is freed:
#' the fit (about 22 GB in memory) plus 1000 samples (about 12 GB) is more than
#' R's 32 GB limit on a 32 GB Mac.
batch_dir <- tempfile("sae_sample_")
dir.create(batch_dir)

for (i in seq_len(n_batch)) {
  print(i)
  samples_sub <- inla.posterior.sample(n = batch_size, result = fit,
                                       selection = list(Predictor = 0))
  stopifnot(all(startsWith(rownames(samples_sub[[1]]$latent), "Predictor:")))
  saveRDS(lapply(samples_sub, function(s) unname(s$latent[, 1])),
          file.path(batch_dir, sprintf("%04d.rds", i)), compress = FALSE)
  rm(samples_sub)
  #' orderly runs with echo = FALSE, so print() isn't seen: optional progress file
  if (nzchar(Sys.getenv("SAE_PROGRESS_FILE"))) {
    cat(format(Sys.time(), "%Y-%m-%d %H:%M"), params$sex, "batch", i, "of", n_batch, "\n",
        file = Sys.getenv("SAE_PROGRESS_FILE"), append = TRUE)
  }
}

rm(fit)
gc()

eta_samples <- list()
for (i in seq_len(n_batch)) {
  f <- file.path(batch_dir, sprintf("%04d.rds", i))
  eta_samples <- c(eta_samples, readRDS(f))
  unlink(f)
}
unlink(batch_dir, recursive = TRUE)

saveRDS(eta_samples, "multi-sexbehav-sae-samples.rds")
