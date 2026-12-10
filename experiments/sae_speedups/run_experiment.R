## One speed-up experiment: fit, rebuild predictions, sample, summarise.
##
##   Rscript run_experiment.R sex=female method=inla_obs
##   Rscript run_experiment.R sex=female method=tmb iso3=MWI,ZMB,ZWE samples=200
##
## method:
##   inla_full  current approach: all ~1.5M cells in the INLA fit (formula2)
##   inla_obs   variant 1: only cells with data; same model (every effect keeps
##              all its levels, so constraints are unchanged)
##   tmb        variant 3: same model in TMB, multinomial likelihood
##   aghq       same TMB template; adaptive Gauss-Hermite quadrature over theta
##              (k points per dimension), so draws integrate over theta
##   tmbstan    same TMB template; full NUTS MCMC (reference, small subsets only)
## All methods then do variant 2: draw the random effects only and rebuild
## predictions per draw (rebuild.R), instead of drawing INLA's Predictor.
##
## Other options: iso3 (comma-separated subset; default all), samples (1000),
## threads (INLA num.threads, e.g. 8:1), theta (INLA start values,
## comma-separated), seed (1), out (output folder, default ./out),
## k (aghq, 3), chains, iter, adapt_delta, max_treedepth (tmbstan: 4, 2000
## with half warm-up, 0.95, 12), rank_fix (TMB methods, 1; 0 = the old
## soft-constraint density, which biases IID precisions up; see the .cpp),
## prior (TMB methods: pc, or loggamma = what INLA fits with tau_pc()).
## Inputs come from SAE_BASELINE_DIR/<sex> (see README).

args <- commandArgs(TRUE)
opt <- list(sex = "female", method = "inla_obs", iso3 = "", samples = "1000",
            threads = "", theta = "", seed = "1", out = "out",
            k = "3", chains = "4", iter = "2000",
            adapt_delta = "0.95", max_treedepth = "12", rank_fix = "1", prior = "pc")
for (a in args) {
  kv <- strsplit(a, "=", fixed = TRUE)[[1]]
  stopifnot(length(kv) == 2, kv[1] %in% names(opt))
  opt[[kv[1]]] <- kv[2]
}
stopifnot(opt$sex %in% c("female", "male"),
          opt$method %in% c("inla_full", "inla_obs", "tmb", "aghq", "tmbstan"),
          opt$prior %in% c("pc", "loggamma"))

here <- local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f) == 1) dirname(normalizePath(f)) else getwd()
})
source(file.path(here, "prep.R"))
source(file.path(here, "rebuild.R"))

home <- Sys.getenv(if (.Platform$OS.type == "windows") "USERPROFILE" else "HOME")
baseline_root <- Sys.getenv("SAE_BASELINE_DIR",
  file.path(home, "Avenir Health Dropbox", "Rachel Esra", "shipp_testing", "sae_speedups", "baseline"))
in_dir <- file.path(baseline_root, opt$sex)
#' From the repo, or next to this script when run from a standalone copy
countries_csv <- file.path(here, "..", "..", "shared", "sae_countries_nov2025.csv")
if (!file.exists(countries_csv)) countries_csv <- file.path(here, "sae_countries_nov2025.csv")

iso3 <- if (nzchar(opt$iso3)) strsplit(opt$iso3, ",")[[1]] else NULL
S <- as.integer(opt$samples)
run_name <- paste(c(opt$sex, opt$method, if (!is.null(iso3)) paste(iso3, collapse = "-"),
                    if (opt$prior != "pc") opt$prior), collapse = "_")
out_dir <- file.path(opt$out, run_name)
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
log_line <- function(...) {
  line <- paste(format(Sys.time(), "%H:%M:%S"), ...)
  message(line)
  cat(line, "\n", file = file.path(out_dir, "log.txt"), append = TRUE)
}
timing <- list()
timed <- function(step, expr) {
  log_line("start", step)
  t <- system.time(val <- force(expr))[["elapsed"]]
  timing[[step]] <<- t
  log_line("end", step, sprintf("(%.0f s)", t))
  val
}
invisible(gc(reset = TRUE))

prep <- timed("prep", sae_prep_from_dir(in_dir, opt$sex, countries_csv, iso3))
df <- prep$df
n <- prep$n
lay <- effect_layout(n)
A <- design_matrix(df, n)
df_fit <- if (opt$method == "inla_full") df else df[!is.na(df$x_eff), ]
log_line(sprintf("rows: %d in total, %d in the fit; %d observations with data",
                 nrow(df), nrow(df_fit), dplyr::n_distinct(df$obs_idx[!is.na(df$x_eff)])))

set.seed(as.integer(opt$seed))
info <- list()

if (opt$method %in% c("inla_full", "inla_obs")) {
  library(INLA)
  tau_pc <- function(x, u, alpha) list(prec = list(prec = "pc.prec", param = c(u, alpha), initial = log(x)))
  tau_fixed <- function(x) list(prec = list(initial = log(x), fixed = TRUE))
  hyp <- tau_pc(x = 0.001, u = 2.5, alpha = 0.01)
  adjM <- prep$adjM

  if (opt$method == "inla_full") {
    #' As sae_fit.R formula2
    formula <- x_eff ~ -1 + f(obs_idx, model = "iid", hyper = tau_fixed(0.000001)) +
      f(cat_idx, model = "iid", constr = TRUE, hyper = hyp) +
      f(age_idx, model = "iid", group = iso3_cat_idx, control.group = list(model = "iid"),
        constr = TRUE, hyper = hyp) +
      f(iso3_idx, model = "iid", group = cat_idx, control.group = list(model = "iid"),
        constr = TRUE, hyper = hyp) +
      f(area_idx, model = "besag", graph = adjM, scale.model = TRUE, group = cat_idx,
        control.group = list(model = "iid"), constr = TRUE, hyper = hyp) +
      f(year_idx, model = "iid", group = cat_idx, control.group = list(model = "iid"),
        constr = TRUE, hyper = hyp)
  } else {
    #' Same model; values and ngroup fixed to the full set of levels, so effects
    #' for levels with no data (and the sum-to-zero constraints over them) are
    #' the same as in the full fit
    formula <- x_eff ~ -1 + f(obs_idx, model = "iid", hyper = tau_fixed(0.000001)) +
      f(cat_idx, model = "iid", constr = TRUE, hyper = hyp, values = seq_len(n$cat)) +
      f(age_idx, model = "iid", group = iso3_cat_idx, ngroup = n$iso3 * n$cat,
        control.group = list(model = "iid"), constr = TRUE, hyper = hyp, values = seq_len(n$age)) +
      f(iso3_idx, model = "iid", group = cat_idx, ngroup = n$cat, control.group = list(model = "iid"),
        constr = TRUE, hyper = hyp, values = seq_len(n$iso3)) +
      f(area_idx, model = "besag", graph = adjM, scale.model = TRUE, group = cat_idx, ngroup = n$cat,
        control.group = list(model = "iid"), constr = TRUE, hyper = hyp) +
      f(year_idx, model = "iid", group = cat_idx, ngroup = n$cat, control.group = list(model = "iid"),
        constr = TRUE, hyper = hyp, values = seq_len(n$year))
  }

  control_mode <- if (nzchar(opt$theta)) {
    list(theta = as.numeric(strsplit(opt$theta, ",")[[1]]), restart = TRUE)
  } else {
    list()
  }
  inla_args <- list(formula, data = df_fit, family = "xPoisson",
                    control.predictor = list(link = 1),
                    control.compute = list(dic = TRUE, waic = TRUE, cpo = TRUE, config = TRUE),
                    control.mode = control_mode, inla.mode = "experimental", verbose = TRUE)
  if (nzchar(opt$threads)) inla_args$num.threads <- opt$threads
  fit <- timed("fit", do.call(inla, inla_args))

  info$theta <- paste(signif(fit$mode$theta, 6), collapse = ",")
  info$inla_cpu_s <- sum(fit$cpu.used)

  #' Effect means in the stacked layout; each must have its full length
  effect_mean <- unlist(lapply(lay$effect, function(e) {
    m <- fit$summary.random[[e]]$mean
    stopifnot(length(m) == lay$len[lay$effect == e])
    m
  }))

  #' Check the rebuild: effects + obs_idx effect must reproduce INLA's own
  #' linear predictor on the fitted rows
  sr <- fit$summary.random$obs_idx
  eta_fit <- as.vector(design_matrix(df_fit, n) %*% effect_mean) + sr$mean[match(df_fit$obs_idx, sr$ID)]
  info$rebuild_check_max_abs <- max(abs(eta_fit - fit$summary.linear.predictor$mean[seq_len(nrow(df_fit))]))
  log_line("rebuild check, max |eta diff| on fitted rows:", signif(info$rebuild_check_max_abs, 3))

  #' How INLA applied constr = TRUE to grouped effects: sums of the means by group
  group_sums <- do.call(rbind, lapply(c("age_idx", "iso3_idx", "area_idx", "year_idx"), function(e) {
    m <- fit$summary.random[[e]]$mean
    g <- rep(seq_len(length(m) / switch(e, age_idx = n$age, iso3_idx = n$iso3,
                                        area_idx = n$area, year_idx = n$year)),
             each = switch(e, age_idx = n$age, iso3_idx = n$iso3, area_idx = n$area, year_idx = n$year))
    s <- tapply(m, g, sum)
    data.frame(effect = e, n_groups = length(s), max_abs_group_sum = max(abs(s)), total_sum = sum(m))
  }))
  write.csv(group_sums, file.path(out_dir, "inla_group_sums.csv"), row.names = FALSE)

  prob_fit <- prob_from_means(A, effect_mean)

  sel <- setNames(as.list(rep(0, nrow(lay))), lay$effect)
  latent_names <- unlist(lapply(seq_len(nrow(lay)), function(k) paste0(lay$effect[k], ":", seq_len(lay$len[k]))))
  draws <- timed("sample", {
    batch <- 100
    d <- list()
    for (b in seq_len(ceiling(S / batch))) {
      s <- inla.posterior.sample(n = min(batch, S - (b - 1) * batch), result = fit, selection = sel)
      d[[b]] <- sapply(s, function(x) x$latent[latent_names, 1])
      log_line("sample batch", b)
    }
    do.call(cbind, d)
  })
  rm(fit)
}

if (opt$method %in% c("tmb", "aghq", "tmbstan")) {
  library(TMB)
  library(Matrix)

  #' Scaled ICAR structure: each connected component scaled so the geometric
  #' mean of its marginal variances (under sum to zero) is 1, as INLA's
  #' scale.model; singletons become N(0, 1/tau)
  area_structure <- function(adjM) {
    W <- Matrix(adjM, sparse = TRUE)
    nn <- nrow(W)
    nb <- lapply(seq_len(nn), function(i) which(adjM[i, ] != 0))
    comp <- rep(NA_integer_, nn)
    k <- 0L
    for (i in seq_len(nn)) {
      if (!is.na(comp[i])) next
      k <- k + 1L
      comp[i] <- k
      queue <- i
      while (length(queue)) {
        v <- queue[1]; queue <- queue[-1]
        new <- nb[[v]][is.na(comp[nb[[v]]])]
        comp[new] <- k
        queue <- c(queue, new)
      }
    }
    Q <- as(Diagonal(x = Matrix::rowSums(W)) - W, "CsparseMatrix")
    size <- tabulate(comp)
    comp_out <- rep(-1L, nn)
    j <- 0L
    for (c in seq_along(size)) {
      idx <- which(comp == c)
      if (size[c] == 1) {
        Q[idx, idx] <- 1
      } else {
        sigma <- MASS::ginv(as.matrix(Q[idx, idx]))
        Q[idx, idx] <- Q[idx, idx] * exp(mean(log(diag(sigma))))
        comp_out[idx] <- j
        j <- j + 1L
      }
    }
    list(Q = as(Q, "CsparseMatrix"), comp = comp_out, n_comp = j, rank = nn - j)
  }
  ar <- area_structure(prep$adjM)
  info$area_components <- ar$n_comp
  info$area_singletons <- sum(ar$comp < 0)

  obs_id <- match(df_fit$obs_idx, unique(df_fit$obs_idx))
  data <- list(
    y = df_fit$x_eff, obs = obs_id - 1L, ytot = as.vector(tapply(df_fit$x_eff, obs_id, sum)),
    cat = df_fit$cat_idx - 1L, age = df_fit$age_idx - 1L, iso3cat = df_fit$iso3_cat_idx - 1L,
    iso3 = df_fit$iso3_idx - 1L, area = df_fit$area_idx - 1L, year = df_fit$year_idx - 1L,
    Q_area = ar$Q, area_comp = ar$comp, n_comp = ar$n_comp, area_rank = ar$rank,
    pc_u = 2.5, pc_alpha = 0.01, constr_sd = 0.001,
    rank_fix = as.integer(opt$rank_fix), prior_type = as.integer(opt$prior == "loggamma")
  )
  par <- list(
    log_tau = rep(0, 5), u_cat = rep(0, n$cat),
    u_age = matrix(0, n$age, n$iso3 * n$cat), u_iso3 = matrix(0, n$iso3, n$cat),
    u_area = matrix(0, n$area, n$cat), u_year = matrix(0, n$year, n$cat)
  )
  random <- c("u_cat", "u_age", "u_iso3", "u_area", "u_year")
  info$rank_fix <- data$rank_fix
  info$prior <- opt$prior

  timed("compile", {
    cpp <- file.path(here, "sexbehav_tmb.cpp")
    TMB::compile(cpp)
    dyn.load(TMB::dynlib(sub("\\.cpp$", "", cpp)))
  })
  obj <- MakeADFun(data, par, random = random, DLL = "sexbehav_tmb", silent = TRUE)
  #' Random effects in the stacked layout, from a vector named by parameter
  effect_of <- function(v) unlist(lapply(random, function(r) v[names(v) == r]))
}

if (opt$method == "tmb") {
  opt_fit <- timed("fit",
    nlminb(obj$par, obj$fn, obj$gr, control = list(iter.max = 1000, eval.max = 1000, trace = 1)))
  info$theta <- paste(signif(opt_fit$par, 6), collapse = ",")
  info$tmb_convergence <- opt_fit$convergence
  info$tmb_message <- opt_fit$message

  mu <- obj$env$last.par.best
  effect_mode <- effect_of(mu)
  stopifnot(length(effect_mode) == sum(lay$len))
  prob_fit <- prob_from_means(A, effect_mode)

  draws <- timed("sample", {
    sdr <- sdreport(obj, getJointPrecision = TRUE)
    Qj <- sdr$jointPrecision
    stopifnot(identical(rownames(Qj), names(mu)))
    L <- Matrix::Cholesky(Qj, super = TRUE)
    z <- matrix(rnorm(length(mu) * S), ncol = S)
    x <- as.matrix(Matrix::solve(L, Matrix::solve(L, z, system = "Lt"), system = "Pt"))
    x <- x + mu
    rownames(x) <- names(mu)
    x[names(mu) %in% random, , drop = FALSE]
  })
  stopifnot(nrow(draws) == sum(lay$len))
}

if (opt$method == "aghq") {
  quad <- timed("fit", aghq::marginal_laplace_tmb(obj, k = as.integer(opt$k),
                                                    startingvalue = obj$par))
  info$k <- as.integer(opt$k)
  info$theta <- paste(signif(quad$optresults$mode, 6), collapse = ",")
  draws <- timed("sample", {
    smp <- aghq::sample_marginal(quad, M = S)
    x <- smp$samps
    rn <- names(obj$env$last.par.best)[obj$env$random]
    stopifnot(nrow(x) == length(rn))
    rownames(x) <- rn
    #' Reorder to the stacked layout (u_cat, u_age, ...)
    do.call(rbind, lapply(random, function(r) x[rownames(x) == r, , drop = FALSE]))
  })
  stopifnot(nrow(draws) == sum(lay$len))
  #' Probabilities at the posterior mean of the effects, as for INLA
  prob_fit <- prob_from_means(A, rowMeans(draws))
}

if (opt$method == "tmbstan") {
  #' Start the chains at the empirical Bayes optimum
  timed("init", nlminb(obj$par, obj$fn, obj$gr, control = list(iter.max = 1000, eval.max = 1000)))
  chains <- as.integer(opt$chains)
  sfit <- timed("fit", tmbstan::tmbstan(obj, chains = chains, iter = as.integer(opt$iter),
                                          cores = chains, init = "last.par.best", laplace = FALSE,
                                          control = list(adapt_delta = as.numeric(opt$adapt_delta),
                                                         max_treedepth = as.integer(opt$max_treedepth)),
                                          seed = as.integer(opt$seed)))
  sm <- rstan::summary(sfit)$summary
  info$rhat_max <- max(sm[, "Rhat"], na.rm = TRUE)
  info$ess_min <- min(sm[, "n_eff"], na.rm = TRUE)
  info$divergent <- rstan::get_num_divergent(sfit)
  info$treedepth_max_hits <- rstan::get_num_max_treedepth(sfit)
  saveRDS(sfit, file.path(out_dir, "tmbstan_fit.rds"))
  draws <- timed("sample", {
    m <- as.matrix(sfit)
    pn <- names(obj$env$last.par.best)
    stopifnot(ncol(m) == length(pn) + 1)  # + lp__
    info$theta <- paste(signif(colMeans(m[, c(pn == "log_tau", FALSE), drop = FALSE]), 6), collapse = ",")
    keep <- round(seq(1, nrow(m), length.out = min(S, nrow(m))))
    x <- t(m[keep, seq_along(pn), drop = FALSE])
    rownames(x) <- pn
    do.call(rbind, lapply(random, function(r) x[rownames(x) == r, , drop = FALSE]))
  })
  stopifnot(nrow(draws) == sum(lay$len))
  rm(sfit)
  prob_fit <- prob_from_means(A, rowMeans(draws))
}

summ <- timed("summarise", summarise_draws(df, A, draws))
res <- cbind(result_keys(df), prob_fit = prob_fit, summ)
saveRDS(res, file.path(out_dir, "results.rds"))

info <- c(list(sex = opt$sex, method = opt$method, iso3 = opt$iso3, samples = S,
               rows_total = nrow(df), rows_fit = nrow(df_fit),
               n_effects = sum(lay$len)),
          setNames(timing, paste0("time_", names(timing), "_s")),
          info,
          #' gc() has 7 columns in R >= 4.x; the last is max used (Mb)
          r_peak_mb = sum(gc()[, ncol(gc())]))
write.csv(as.data.frame(info), file.path(out_dir, "info.csv"), row.names = FALSE)
log_line("done:", out_dir)
