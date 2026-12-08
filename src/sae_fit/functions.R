#' Fit multinomial model using Poisson trick.
#'
#' @param formula A formula object passed to `R-INLA`.
#' @param model A string containing the name of the model.
#' @return A dataframe adding columns to `df`.
multinomial_model <- function(formula, model_name) {

  message(paste0("Begin fitting ", model_name, "."))

  fit <- inla(formula, data = df, family = 'xPoisson',
              control.predictor = list(link = 1),
              control.compute = list(dic = TRUE, waic = TRUE,
                                     cpo = TRUE, config = TRUE),
              # control.inla = list(strategy = "gaussian"),
              inla.mode = "experimental",
              #' inla_threads and control_mode are set in sae_fit.R
              num.threads = inla_threads,
              control.mode = control_mode,
              verbose = TRUE,
              debug = TRUE,
              safe = TRUE)

  message(paste0("Completed fitting ", model_name, "."))

  message("Begin post-processing")

  df <- df %>%
    mutate(
      #' Add mean of linear predictor
      eta = fit$summary.linear.predictor$mean
    ) %>%
    #' Softmax within each observation. Grouped mutate, not split/lapply (very slow
    #' with ~660k groups); row order is unchanged as df is arranged by obs_idx.
    mutate(prob_mean = stable_softmax(eta), .by = obs_idx) %>%
    #' Remove eta
    select(-eta) %>%
    #' Add model identifier
    mutate(model = model_name)

  message("Completed post-processing")

  return(list(df = df, fit = fit))
}
