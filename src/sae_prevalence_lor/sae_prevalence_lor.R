orderly::orderly_strict_mode()

params <- orderly::orderly_parameters(version = "2026", reference = FALSE)

orderly::orderly_description(
  display = "SHIPP: HIV prevalence log odds ratios by risk group",
  long = "Log odds ratios of HIV prevalence in each sexual risk group relative
  to all, by country, sex and broad age (15-29, 30-49), from national survey
  estimates, via a quasibinomial regression. Countries with no usable survey
  data, or known unstable fits, use estimates pooled over all countries.
  Ported from the Nov 2025 SHIPP processing script (process_prevalence_lor.R).
  With reference = TRUE, reads the Nov 2025 inputs instead."
)

orderly::orderly_shared_resource("sae_utils.R", "sae_countries_nov2025.csv")

orderly::orderly_artefact(
  description = "Prevalence log odds ratios by country, sex and risk group (iso3 SSA = pooled)",
  files = "prevalence_lor.csv"
)

library(dplyr)
library(readr)
library(tidyr)

source("sae_utils.R")

if (params$reference) {
  #' SHIPP_NOV2025_DIR/hiv_prevalence/{women,men}/hiv_indicators_sexbehav.csv
  ref_dir <- Sys.getenv("SHIPP_NOV2025_DIR")
  if (!nzchar(ref_dir)) stop("Set SHIPP_NOV2025_DIR to run with reference = TRUE")
  read_ref <- function(x) {
    read_csv(file.path(ref_dir, "hiv_prevalence", x, "hiv_indicators_sexbehav.csv"),
             col_types = cols(.default = "c"))
  }
  hiv <- bind_rows(read_ref("women"), read_ref("men"))
} else {
  orderly::orderly_dependency(
    "aaa_data_survey_sexbehav",
    sae_pooled_id,
    c("depends/hiv_indicators_sexbehav.csv" = "hiv_indicators_sexbehav.csv",
      "depends/sexbehav_analysis_level.csv" = "sexbehav_analysis_level.csv")
  )
  hiv <- read_csv("depends/hiv_indicators_sexbehav.csv", col_types = cols(.default = "c"))
}

#' Risk-group columns are "all", "0" or "1"; keep them as text
hiv <- hiv %>%
  mutate(estimate = as.numeric(estimate)) %>%
  filter(
    indicator == "prevalence",
    nosex12m != "0", sexcohab != "0", sexnonreg != "0", sexpaid12m != "0",
    !age_group %in% c("Y015_024", "Y015_049", "Y025_049")
  ) %>%
  mutate(behav = case_when(
    nosex12m == "1" ~ "nosex12m", sexcohab == "1" ~ "sexcohab",
    sexnonreg == "1" ~ "sexnonreg", sexpaid12m == "1" ~ "sexpaid12m",
    TRUE ~ "all"
  ))

#' Per-country quasibinomial fits that are degenerate (NA or divergent
#' coefficients) in the Nov 2025 data
force_pool <- function(iso3, sex) {
  iso3 %in% c("CAF", "BEN", "ZWE") || (iso3 %in% c("ZAF", "GMB") && sex == "male")
}

#' Log odds ratio of each risk group vs all, from a no-intercept regression
#' on survey x age prevalence estimates
lor_fit <- function(dat) {
  dat <- dat %>%
    select(behav, survey_id, area_id, age_group, estimate) %>%
    pivot_wider(names_from = behav, values_from = estimate) %>%
    pivot_longer(any_of(c("nosex12m", "sexcohab", "sexnonreg", "sexpaid12m", "all")),
                 names_to = "behav", values_to = "estimate") %>%
    filter(!is.na(estimate)) %>%
    mutate(
      all_id = as.numeric(behav == "all"),
      nosex12m_id = as.numeric(behav == "nosex12m"),
      sexcohab_id = as.numeric(behav == "sexcohab"),
      sexnonreg_id = as.numeric(behav == "sexnonreg"),
      sexpaid12m_id = as.numeric(behav == "sexpaid12m")
    )
  fit <- function(ages) {
    m <- glm(estimate ~ -1 + all_id + nosex12m_id + sexcohab_id + sexnonreg_id + sexpaid12m_id,
             family = quasibinomial(link = "logit"),
             data = filter(dat, age_group %in% ages))
    (coef(m) - coef(m)[["all_id"]])[-1]
  }
  #' The Nov 2025 script used across(nosex12m:all), which skipped sexpaid12m
  #' whenever pivot_wider put that column after "all", leaving its LOR NA in
  #' 21 country-sex combinations. Here it is always fitted. Where cells are
  #' sparse the fit is degenerate (|LOR| ~ 19), as in the Nov 2025 values.
  #' TODO: decide how to handle degenerate sexpaid12m LORs.
  lor_y <- fit(c("Y015_019", "Y020_024", "Y025_029"))
  lor_o <- fit(c("Y030_034", "Y035_039", "Y040_044", "Y045_049"))
  data.frame(lor_15to29 = lor_y, lor_30to49 = lor_o, srb_group = names(lor_y))
}

iso3s <- sae_countries(params$reference)$iso3

lor <- list()
for (s in c("female", "male")) {
  hiv_s <- filter(hiv, sex == s)
  pooled <- lor_fit(hiv_s)
  lor[[s]] <- bind_rows(
    data.frame(iso3 = "SSA", sex = s, pooled),
    bind_rows(lapply(iso3s, function(x) {
      hiv_x <- filter(hiv_s, area_id == x)
      use_pooled <- nrow(hiv_x) == 0 || force_pool(x, s)
      if (use_pooled) message("Using pooled data for ", x, " (", s, ")")
      data.frame(iso3 = x, sex = s, if (use_pooled) pooled else lor_fit(hiv_x))
    }))
  )
}
lor <- bind_rows(lor)
rownames(lor) <- NULL

write_csv(lor, "prevalence_lor.csv", na = "")
