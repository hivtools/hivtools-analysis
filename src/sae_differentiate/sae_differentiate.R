orderly::orderly_strict_mode()

params <- orderly::orderly_parameters(version = "2026", sex = "female", reference = FALSE,
                                      seed = 1)

orderly::orderly_description(
  display = "SHIPP small-area model: summarised estimates",
  long = "Posterior and posterior-predictive summaries (mean, median, 95%
  interval) of the risk-group proportions, from the samples of the multinomial
  model. Ported from multi-agyw@d59da33 process_differentiate-high-risk / _men
  (Adam Howes, Katie Risher). The split of sexnonregplus into sexnonreg and
  sexpaid12m with a logistic model was already switched off there and is not
  ported."
)

query <- "latest(parameter:version == this:version && parameter:sex == this:sex && parameter:reference == this:reference)"
orderly::orderly_dependency(
  "sae_fit", query,
  c("depends/best-multi-sexbehav-sae.csv" = "best-multi-sexbehav-sae.csv")
)
orderly::orderly_dependency(
  "sae_sample", query,
  c("depends/multi-sexbehav-sae-samples.rds" = "multi-sexbehav-sae-samples.rds")
)

orderly::orderly_artefact(
  description = "Smoothed district estimates of risk-group proportions with uncertainty",
  files = "best-3p1-multi-sexbehav-sae.csv"
)

orderly::orderly_shared_resource("sae_utils.R")

library(dplyr)
library(readr)

source("sae_utils.R")

df_3 <- read_csv("depends/best-multi-sexbehav-sae.csv", show_col_types = FALSE)

eta_samples <- readRDS("depends/multi-sexbehav-sae-samples.rds")
S <- length(eta_samples)

#' A row for each observation and a column for each sample. Built from the list
#' directly (no matrix copy) to keep memory to one copy of the samples. Each
#' sample is a numeric vector, or a one-column data frame in older packets.
eta_samples_df <- as.data.frame(
  setNames(lapply(eta_samples, function(x) if (is.data.frame(x)) x[[1]] else x),
           paste0("X", seq_len(S)))
)
rm(eta_samples)

#' Add identifier columns
#' This assumes that the rows of eta_samples_df correspond to rows of df_3
#' It would be preferable if there were an identifier columns to be more
#' sure that this is correct, but I'm not sure it can be provided by R-INLA
eta_samples_df <- eta_samples_df %>%
  mutate(
    #' To split by
    obs_idx = df_3$obs_idx,
    #' To sample predictive
    #' When n_eff_kish is missing there is no survey for that observation,
    #' so the posterior predictive is meaningless. Setting to zero may save
    #' some computation, but probably better to filter out entirely.
    n_eff_kish_new = floor(ifelse(is.na(df_3$n_eff_kish), 0, df_3$n_eff_kish))
  )

#' Posterior predictive draws (rmultinom) run in parallel via sae_lapply(): forks
#' on macOS/Linux, a PSOCK cluster on Windows. Each observation gets its own
#' L'Ecuyer stream, so results depend only on the seed, not on the OS or cores
RNGkind("L'Ecuyer-CMRG")
set.seed(params$seed)
backend <- sae_parallel_start()

#' Manipulate the samples from the three category multinomial-Poisson model
#' (eta_samples_df) to generate samples of the probabilities, summarised via
#' the mean, median and 95% credible interval. Processed in chunks of ndiv
#' observations to limit memory.
ndiv <- 1000
full_eta_samples_df <- eta_samples_df
full_df <- list()
n_iter <- ceiling(n_distinct(eta_samples_df$obs_idx) / ndiv)
obs_idx_all <- unique(full_eta_samples_df$obs_idx)
full_df_3 <- df_3

#' Helper functions
row_summary <- function(df, ...) unname(apply(df, MARGIN = 1, ...))
median <- function(x) quantile(x, 0.5, na.rm = TRUE)
lower <- function(x) quantile(x, 0.025, na.rm = TRUE)
upper <- function(x) quantile(x, 0.975, na.rm = TRUE)

for (i in 1:n_iter) {
  print(i)
  start_time <- Sys.time()

  chunk <- obs_idx_all[((i - 1) * ndiv + 1):min((i * ndiv), nrow(full_eta_samples_df))]
  eta_samples_df <- full_eta_samples_df %>%
    filter(obs_idx %in% chunk)
  df_3 <- full_df_3 %>%
    filter(obs_idx %in% chunk)

  samples <- eta_samples_df %>%
    split(.$obs_idx) %>%
    sae_lapply(function(x, S) {

      #' 1. Take softmax of the eta samples

      #' Remove the information columns
      eta_samples <- x[1:S]
      #' Normalise each column (to avoid overflow of softmax)
      eta_samples <- apply(eta_samples, MARGIN = 2, FUN = function(x) x - max(x))
      #' Exponentiate (can be done outside apply)
      #' WARNING: These aren't samples from lambda posterior!
      lambda_samples <- exp(eta_samples)
      #' Calculate samples from posterior of probabilities
      prob_samples <- apply(lambda_samples, MARGIN = 2, FUN = function(x) x / sum(x))

      #' 2. Calculate predictive samples (including sampling variability)

      n_eff_kish_new <- x[["n_eff_kish_new"]]
      prob_predictive_samples <- apply(prob_samples, MARGIN = 2, FUN = function(x) {
        stats::rmultinom(n = 1, size = n_eff_kish_new, prob = x) / n_eff_kish_new
      })

      #' 3. Return list allowing extraction of each set of samples
      #' (1) nosex12m, (2) sexcohab, (3) sexnonregplus
      list(
        lambda = data.frame(lambda_samples),
        prob = data.frame(prob_samples),
        prob_predictive = data.frame(prob_predictive_samples)
      )

    }, backend, S = S)

  #' Includes lambda samples for nosex12m, sexcohab and sexnonregplus
  lambda_samples_df <- bind_rows(lapply(samples, "[[", "lambda"))
  stopifnot(nrow(df_3) == nrow(lambda_samples_df))

  prob_samples_df <- bind_rows(lapply(samples, "[[", "prob"))
  stopifnot(nrow(df_3) == nrow(prob_samples_df))

  prob_predictive_samples_df <- bind_rows(lapply(samples, "[[", "prob_predictive"))
  stopifnot(nrow(df_3) == nrow(prob_predictive_samples_df))

  #' Quantile of the observation within posterior predictive
  prob_predictive_quantile <- prob_predictive_samples_df %>%
    mutate(estimate = df_3$estimate_raw) %>%
    apply(MARGIN = 1, function(x) {
      estimate <- x[S + 1]
      samples <- x[1:S]
      if (all(is.na(samples))) return(NA)
      else ecdf(samples)(estimate)
    })

  #' Calculate mean, median, lower and upper for the lambda and prob_predictive samples
  #' As well as adding the column for the observation quantile within posterior predictive
  df_3 <- df_3 %>%
    mutate(
      lambda_mean = row_summary(lambda_samples_df, mean),
      lambda_median = row_summary(lambda_samples_df, median),
      lambda_lower = row_summary(lambda_samples_df, lower),
      lambda_upper = row_summary(lambda_samples_df, upper),
      prob_predictive_mean = row_summary(prob_predictive_samples_df, mean),
      prob_predictive_median = row_summary(prob_predictive_samples_df, median),
      prob_predictive_lower = row_summary(prob_predictive_samples_df, lower),
      prob_predictive_upper = row_summary(prob_predictive_samples_df, upper),
      prob_predictive_quantile = prob_predictive_quantile
    )

  df <- df_3 %>%
    arrange(obs_idx)

  stopifnot(nrow(df) == nrow(prob_samples_df))

  #' Calculate mean, median, lower and upper for the prob samples
  df <- df %>%
    mutate(
      prob_mean = row_summary(prob_samples_df, mean),
      prob_median = row_summary(prob_samples_df, median),
      prob_lower = row_summary(prob_samples_df, lower),
      prob_upper = row_summary(prob_samples_df, upper)
    )

  full_df[[i]] <- df

  print(Sys.time() - start_time)

  rm(samples)
}

sae_parallel_stop(backend)

full_df <- do.call(rbind, full_df)

write_csv(full_df, "best-3p1-multi-sexbehav-sae.csv")
