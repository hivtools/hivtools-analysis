## Data prep for the SHIPP SAE model: the same steps as src/sae_fit/sae_fit.R
## (lines 99-288 at 6e707cc), without the PDFs. Index definitions and row order
## must stay identical so results join to the baseline packets on obs_idx.

library(dplyr)
library(sf)
library(tidyr)

to_int <- function(x) as.integer(as.factor(x))

stable_softmax <- function(x) {
  x <- x - max(x)
  exp(x) / sum(exp(x))
}

## areas: areas.rds from sae_process; ind: survey_indicators_sexbehav.csv;
## countries: iso3, analysis_level, admin1_level. iso3 = NULL for all
## countries, or a subset (then the model differs from the baseline packets).
sae_prep <- function(areas, ind, countries, sex, top_year = 2025, iso3 = NULL) {
  if (!is.null(iso3)) {
    stopifnot(all(iso3 %in% countries$iso3))
    countries <- countries[countries$iso3 %in% iso3, ]
    areas <- areas[areas$iso3 %in% iso3, ]
    ind <- ind[substr(ind$survey_id, 1, 3) %in% iso3, ]
  }
  analysis_level <- setNames(countries$analysis_level, countries$iso3)
  admin1_level <- setNames(countries$admin1_level, countries$iso3)

  ind$estimate <- pmin(pmax(ind$estimate, 0), 1)

  areas <- areas %>%
    select(area_id, area_name, area_level, area_level_label,
           parent_area_id, area_sort_order, center_x, center_y) %>%
    mutate(iso3 = substr(area_id, 1, 3)) %>%
    left_join(data.frame(iso3 = names(analysis_level), analysis_level = unname(analysis_level)),
              by = "iso3")

  areas_model <- areas %>%
    filter(area_level == analysis_level) %>%
    left_join(
      areas %>%
        st_drop_geometry() %>%
        filter(area_level <= analysis_level) %>%
        naomi::spread_areas() %>%
        select(area_id, area_id_aggr = paste0("area_id", admin1_level)),
      by = "area_id"
    ) %>%
    arrange(area_sort_order) %>%
    mutate(area_idx = row_number())

  sf_use_s2(FALSE)
  adjM <- spdep::poly2nb(areas_model)
  adjM <- spdep::nb2mat(adjM, style = "B", zero.policy = TRUE)
  colnames(adjM) <- rownames(adjM)

  df <- crossing(
    indicator = c("nosex12m", "sexcohab", "sexnonregplus"),
    year = 1999:top_year,
    age_group = c("Y015_019", "Y020_024", "Y025_029", "Y030_034", "Y035_039",
                  "Y040_044", "Y045_049"),
    areas_model %>%
      st_drop_geometry() %>%
      select(area_id, area_name, area_idx, area_sort_order, center_x, center_y)
  )

  df <- df %>%
    left_join(
      ind %>%
        mutate(year = as.integer(substr(survey_id, 4, 7)),
               x_eff = n_eff_kish * estimate) %>%
        select(indicator, survey_id, year, area_id, age_group,
               n_clusters, n_observations, n_eff_kish,
               x_eff, estimate, ci_lower, ci_upper),
      by = c("indicator", "year", "age_group", "area_id")
    )

  df <- mutate(df,
    year_idx = to_int(year),
    iso3_idx = to_int(substr(area_id, 1, 3)),
    age_idx = to_int(age_group),
    cat_idx = to_int(indicator),
    type_idx = to_int(ifelse(is.na(survey_id), "Missing", substr(survey_id, 8, 11))),
    iso3_cat_idx = to_int(interaction(iso3_idx, cat_idx)),
    obs_idx = to_int(interaction(age_idx, area_idx, year_idx, type_idx))
  ) %>%
    arrange(obs_idx)

  if (sex == "male") {
    #' As sae_fit.R / multi-agyw "TEMPORARY FIX"
    df <- df %>%
      group_by(obs_idx) %>%
      filter(length(unique(cat_idx)) == 3) %>%
      ungroup()
  }
  stopifnot(n_distinct(df$obs_idx) * 3 == nrow(df))

  n <- list(cat = 3L, age = 7L, iso3 = max(df$iso3_idx), area = nrow(areas_model),
            year = max(df$year_idx))
  stopifnot(max(df$iso3_cat_idx) == n$iso3 * n$cat,
            max(df$area_idx) == n$area)

  list(df = df, adjM = adjM, n = n)
}

## Reads the baseline inputs from <dir> (see README) and runs sae_prep()
sae_prep_from_dir <- function(dir, sex, countries_csv, iso3 = NULL) {
  areas <- readRDS(file.path(dir, "areas.rds"))
  ind <- readr::read_csv(file.path(dir, "survey_indicators_sexbehav.csv"), show_col_types = FALSE)
  countries <- utils::read.csv(countries_csv)
  sae_prep(areas, ind, countries, sex, iso3 = iso3)
}
