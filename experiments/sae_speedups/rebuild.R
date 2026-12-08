## Predictions from the model's random effects instead of INLA's Predictor.
## Effects are stacked in one vector in INLA's summary.random layout: for a
## grouped effect, group g holds rows (g - 1) * n + 1:n. The obs_idx effect is
## left out: it is the same for the 3 categories of an observation, so it
## cancels in the softmax.

effect_layout <- function(n) {
  len <- c(cat_idx = n$cat, age_idx = n$age * n$iso3 * n$cat, iso3_idx = n$iso3 * n$cat,
           area_idx = n$area * n$cat, year_idx = n$year * n$cat)
  data.frame(effect = names(len), len = unname(len),
             offset = c(0, cumsum(len)[-length(len)]))
}

## Sparse design matrix: eta = A %*% effects, one row per df row
design_matrix <- function(df, n) {
  lay <- effect_layout(n)
  off <- setNames(lay$offset, lay$effect)
  cols <- cbind(
    off[["cat_idx"]] + df$cat_idx,
    off[["age_idx"]] + (df$iso3_cat_idx - 1) * n$age + df$age_idx,
    off[["iso3_idx"]] + (df$cat_idx - 1) * n$iso3 + df$iso3_idx,
    off[["area_idx"]] + (df$cat_idx - 1) * n$area + df$area_idx,
    off[["year_idx"]] + (df$cat_idx - 1) * n$year + df$year_idx
  )
  Matrix::sparseMatrix(i = rep(seq_len(nrow(df)), 5), j = as.vector(cols), x = 1,
                       dims = c(nrow(df), sum(lay$len)))
}

## Softmax within each observation. Rows come in consecutive triplets (df is
## arranged by obs_idx with 3 rows each); m is rows x draws.
softmax_triplets <- function(m) {
  m <- as.matrix(m)
  i1 <- seq(1, nrow(m), by = 3)
  e1 <- m[i1, , drop = FALSE]; e2 <- m[i1 + 1, , drop = FALSE]; e3 <- m[i1 + 2, , drop = FALSE]
  mx <- pmax(e1, e2, e3)
  e1 <- exp(e1 - mx); e2 <- exp(e2 - mx); e3 <- exp(e3 - mx)
  s <- e1 + e2 + e3
  out <- matrix(0, nrow(m), ncol(m))
  out[i1, ] <- e1 / s; out[i1 + 1, ] <- e2 / s; out[i1 + 2, ] <- e3 / s
  out
}

row_quantiles <- function(p, probs) {
  if (requireNamespace("matrixStats", quietly = TRUE)) {
    return(matrixStats::rowQuantiles(p, probs = probs, type = 7))
  }
  t(apply(p, 1, stats::quantile, probs = probs, names = FALSE, type = 7))
}

## Mean, median and 95% interval of the category probabilities from effect
## draws (effects x S). Done in chunks of observations to bound memory.
summarise_draws <- function(df, A, draws, chunk_obs = 10000) {
  stopifnot(nrow(df) %% 3 == 0,
            all(df$obs_idx[seq(1, nrow(df), 3)] == df$obs_idx[seq(3, nrow(df), 3)]))
  n_obs <- nrow(df) / 3
  out <- vector("list", ceiling(n_obs / chunk_obs))
  for (k in seq_along(out)) {
    obs <- ((k - 1) * chunk_obs + 1):min(k * chunk_obs, n_obs)
    rows <- as.vector(rbind(3 * obs - 2, 3 * obs - 1, 3 * obs))
    p <- softmax_triplets(A[rows, , drop = FALSE] %*% draws)
    q <- row_quantiles(p, c(0.025, 0.5, 0.975))
    out[[k]] <- data.frame(row = rows, prob_mean = rowMeans(p), prob_median = q[, 2],
                           prob_lower = q[, 1], prob_upper = q[, 3])
  }
  out <- do.call(rbind, out)
  out[order(out$row), -1]
}

## Prediction from effect means: softmax of the mean linear predictor, as
## sae_fit.R's estimate_smoothed
prob_from_means <- function(A, effect_mean) {
  as.vector(softmax_triplets(matrix(as.vector(A %*% effect_mean), ncol = 1)))
}

## Keys written with every result, to join to the baseline
result_keys <- function(df) {
  df[, c("obs_idx", "cat_idx", "indicator", "year", "age_group", "area_id", "survey_id")]
}
