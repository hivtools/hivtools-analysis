## Compare an experiment's results with the validated baseline packets, or
## with another run (for country subsets, where the baseline is not comparable).
##
##   Rscript compare.R run=out/female_inla_obs
##   Rscript compare.R run=out/female_tmb_MWI-ZMB-ZWE against=out/female_inla_full_MWI-ZMB-ZWE
##
## Point estimates: prob_fit vs estimate_smoothed (baseline sae_fit) or prob_fit.
## Samples: prob_mean/median/lower/upper vs baseline sae_differentiate, or the
## other run. Interval differences are also given relative to the interval width.
## Expect ~0 for inla_obs point estimates (same model), Monte Carlo noise for
## samples, and real (method) differences for tmb.

args <- commandArgs(TRUE)
opt <- list(run = "", against = "baseline")
for (a in args) {
  kv <- strsplit(a, "=", fixed = TRUE)[[1]]
  opt[[kv[1]]] <- kv[2]
}
stopifnot(nzchar(opt$run))

library(dplyr)

res <- readRDS(file.path(opt$run, "results.rds"))
info <- read.csv(file.path(opt$run, "info.csv"))
keys <- c("indicator", "year", "age_group", "area_id", "survey_id")

if (opt$against == "baseline") {
  stopifnot(!nzchar(info$iso3) || is.na(info$iso3))
  home <- Sys.getenv(if (.Platform$OS.type == "windows") "USERPROFILE" else "HOME")
  root <- Sys.getenv("SAE_BASELINE_DIR",
    file.path(home, "Avenir Health Dropbox", "Rachel Esra", "shipp_testing", "sae_speedups", "baseline"))
  dir <- file.path(root, info$sex)
  read <- function(f, cols) readr::read_csv(file.path(dir, f), col_select = all_of(cols),
                                            show_col_types = FALSE, guess_max = 1e6)
  base <- read("best-3p1-multi-sexbehav-sae.csv",
               c("obs_idx", "cat_idx", keys, "estimate_smoothed",
                 "prob_mean", "prob_median", "prob_lower", "prob_upper")) %>%
    rename(prob_fit = estimate_smoothed)
} else {
  base <- readRDS(file.path(opt$against, "results.rds"))
}

m <- inner_join(res, base, by = c("obs_idx", "cat_idx"), suffix = c("", "_base"))
stopifnot(nrow(m) == nrow(res), nrow(m) == nrow(base))
for (k in keys) {
  a <- m[[k]]; b <- m[[paste0(k, "_base")]]
  stopifnot(identical(is.na(a), is.na(b)), all(a == b, na.rm = TRUE))
}

stat <- function(d) c(max_abs = max(abs(d)), p99_abs = unname(quantile(abs(d), 0.99)),
                      median_abs = median(abs(d)), mean = mean(d))
width <- m$prob_upper_base - m$prob_lower_base
tab <- rbind(
  prob_fit = stat(m$prob_fit - m$prob_fit_base),
  prob_mean = stat(m$prob_mean - m$prob_mean_base),
  prob_median = stat(m$prob_median - m$prob_median_base),
  prob_lower = stat(m$prob_lower - m$prob_lower_base),
  prob_upper = stat(m$prob_upper - m$prob_upper_base),
  lower_rel_width = stat((m$prob_lower - m$prob_lower_base) / width),
  upper_rel_width = stat((m$prob_upper - m$prob_upper_base) / width),
  width_ratio_minus_1 = stat((m$prob_upper - m$prob_lower) / width - 1)
)
by_iso3 <- m %>%
  mutate(iso3 = substr(area_id, 1, 3)) %>%
  group_by(iso3) %>%
  summarise(max_abs_prob_fit = max(abs(prob_fit - prob_fit_base)),
            max_abs_prob_mean = max(abs(prob_mean - prob_mean_base)),
            median_width_ratio = median((prob_upper - prob_lower) / (prob_upper_base - prob_lower_base)),
            .groups = "drop")

name <- paste0("compare_vs_", if (opt$against == "baseline") "baseline" else basename(opt$against))
write.csv(tab, file.path(opt$run, paste0(name, ".csv")))
write.csv(by_iso3, file.path(opt$run, paste0(name, "_by_iso3.csv")), row.names = FALSE)

cat("\n", opt$run, "vs", opt$against, "\n")
print(signif(tab, 3))
cat("\nrun info:\n")
print(t(info))
