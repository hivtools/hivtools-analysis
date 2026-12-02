orderly::orderly_strict_mode()

params <- orderly::orderly_parameters(version = "2026", sex = "female", reference = FALSE)

orderly::orderly_description(
  display = "SHIPP small-area model: pooled inputs",
  long = "Areas and survey sexual risk-group indicators for one sex, for all
  countries in the model. Ported from multi-agyw@d59da33 process_all-data
  (Adam Howes, Katie Risher). With reference = TRUE, reads the Nov 2025 SHIPP
  inputs instead, to check the port reproduces that run."
)

orderly::orderly_shared_resource("sae_utils.R", "sae_countries_nov2025.csv")

orderly::orderly_artefact(
  description = "Areas (all levels) for the model countries, and survey indicators for one sex",
  files = c("areas.rds", "survey_indicators_sexbehav.csv")
)
orderly::orderly_artefact(
  description = "Data checks: areas, indicators by survey, spouse definition comparison",
  files = c("areas.pdf", "survey_indicators_sexbehav.pdf", "spouse-comparison.pdf",
            "spouse-livesaway.pdf")
)

library(dplyr)
library(ggplot2)
library(readr)
library(sf)
library(tidyr)

source("sae_utils.R")

stopifnot(params$sex %in% c("female", "male"))

if (!params$reference) {
  orderly::orderly_dependency(
    "aaa_data_survey_sexbehav",
    sae_pooled_id,
    c("depends/survey_indicators_sexbehav.csv" = "survey_indicators_sexbehav.csv",
      "depends/sexbehav_analysis_level.csv" = "sexbehav_analysis_level.csv")
  )
}

countries <- sae_countries(params$reference)
priority_iso3 <- countries$iso3

if (params$reference) {
  #' Nov 2025 SHIPP inputs. SHIPP_NOV2025_DIR holds:
  #'   process_all-data[_men]/survey_indicators_sexbehav.csv (multi-agyw output)
  #'   process_areas/: the two boundary files from multi-agyw@d59da33 src/process_areas
  ref_dir <- Sys.getenv("SHIPP_NOV2025_DIR")
  if (!nzchar(ref_dir)) stop("Set SHIPP_NOV2025_DIR to run with reference = TRUE")

  #' As multi-agyw@d59da33 process_areas: ETH and MLI from the 2024 Naomi
  #' boundaries, all other countries from 2024_ssa_all_levels.geojson
  areas <- readRDS(file.path(ref_dir, "process_areas", "naomi-2024-final-combined_boundaries_2025-11-13.rds")) %>%
    st_make_valid() %>%
    select(-spectrum_region_code, -center_x, -center_y, -name) %>%
    mutate(country = "", region = "") %>%
    filter(iso3 %in% c("ETH", "MLI"))

  extra_areas <- read_sf(file.path(ref_dir, "process_areas", "2024_ssa_all_levels.geojson")) %>%
    st_make_valid() %>%
    filter(!iso3 %in% c("ETH", "MLI"))

  areas <- areas %>%
    bind_rows(extra_areas) %>%
    mutate(center = sf::st_point_on_surface(geometry),
           center_x = sf::st_coordinates(center)[, 1],
           center_y = sf::st_coordinates(center)[, 2]) %>%
    select(-center)

  areas <- bind_rows(lapply(priority_iso3, function(x) filter(areas, iso3 == x)))

  ind_dir <- if (params$sex == "female") "process_all-data" else "process_all-data_men"
  ind <- read_csv(file.path(ref_dir, ind_dir, "survey_indicators_sexbehav.csv"), show_col_types = FALSE)
} else {
  for (x in priority_iso3) {
    query <- if (x %in% names(sae_areas_id)) {
      sae_areas_id[[x]]
    } else {
      sprintf('latest(parameter:version == this:version && parameter:iso3 == "%s")', x)
    }
    orderly::orderly_dependency(
      "aaa_data_areas",
      query,
      setNames("naomi_areas.geojson", file.path("depends", paste0(tolower(x), "_areas.geojson")))
    )
  }

  areas <- bind_rows(lapply(priority_iso3, function(x) {
    read_sf(file.path("depends", paste0(tolower(x), "_areas.geojson"))) %>%
      mutate(iso3 = x)
  }))

  ind <- read_csv("depends/survey_indicators_sexbehav.csv", show_col_types = FALSE) %>%
    filter(sex == params$sex, substr(survey_id, 1, 3) %in% priority_iso3)
}

stopifnot(nrow(ind) > 0, all(ind$sex == params$sex))
stopifnot(setequal(unique(areas$iso3), priority_iso3))

pdf("areas.pdf", h = 11, w = 6.25)
plot(areas$geometry)
dev.off()

#' Every country has areas at its analysis level
n_areas <- areas %>%
  st_drop_geometry() %>%
  inner_join(countries, by = "iso3") %>%
  filter(area_level == analysis_level) %>%
  count(iso3)
stopifnot(setequal(n_areas$iso3, priority_iso3))

saveRDS(areas, "areas.rds")
write_csv(ind, "survey_indicators_sexbehav.csv", na = "")

pdf("survey_indicators_sexbehav.pdf", h = 10, w = 6.25)

p_ind <- ind %>%
  filter(indicator %in% c("nosex12m", "sexcohab", "sexnonregplus", "sexcohabspouse", "sexnonregspouseplus")) %>%
  group_by(indicator, survey_id) %>%
  summarise(estimate = mean(estimate), .groups = "drop") %>%
  mutate(
    iso3 = substr(survey_id, 1, 3),
    year = as.numeric(substr(survey_id, 4, 7)),
    type = substr(survey_id, 8, 11)
  ) %>%
  ggplot(aes(x = year, y = estimate, col = type)) +
  geom_point() +
  facet_grid(iso3 ~ indicator) +
  theme_minimal()
print(p_ind)

dev.off()

pdf("spouse-comparison.pdf", h = 5, w = 4)

p_spouse <- ind %>%
  filter(
    area_id %in% priority_iso3,
    indicator %in% c("sexcohab", "sexcohabspouse", "sexnonreg", "sexnonregspouse")
  ) %>%
  mutate(
    spouse_indicator = grepl("spouse", indicator, fixed = TRUE)
  ) %>%
  split(.$area_id) %>%
  lapply(function(x)
    ggplot(x, aes(x = spouse_indicator, y = estimate, group = spouse_indicator, fill = indicator)) +
    geom_bar(stat = "identity", alpha = 0.8, width = 0.5) +
    facet_grid(age_group ~ survey_id, space = "free_x", scales = "free_x", switch = "x") +
    scale_color_manual(values = cbpalette()) +
    lims(y = c(0, 1)) +
    labs(x = "") +
    theme_minimal() +
    theme(
      axis.text.x = element_blank(),
      plot.title = element_text(face = "bold"),
      legend.position = "bottom",
      strip.placement = "outside"
    )
  )
invisible(lapply(p_spouse, print))

dev.off()

pdf("spouse-livesaway.pdf", h = 4, w = 6.25)

spouselivesaway <- ind %>%
  filter(
    area_id %in% priority_iso3,
    indicator %in% c("sexcohab", "sexcohabspouse", "sexnonreg", "sexnonregspouse"),
    age_group == "Y015_024"
  ) %>%
  pivot_wider(
    names_from = indicator,
    id_cols = c("survey_id", "area_id", "age_group"),
    values_from = estimate
  ) %>%
  select(survey_id, area_id, age_group, sexcohab:sexnonregspouse) %>%
  mutate(
    spouselivesaway = sexcohabspouse - sexcohab,
    spouselivesaway2 = sexnonreg - sexnonregspouse
  )

print(
  ggplot(spouselivesaway, aes(x = survey_id, y = spouselivesaway, col = area_id)) +
    geom_point() +
    theme_minimal() +
    theme(axis.text.x = element_text(angle = -90, hjust = 0))
)

print(
  ggplot(spouselivesaway, aes(x = spouselivesaway, y = spouselivesaway2, col = area_id)) +
    geom_point() +
    lims(x = c(0, 0.2), y = c(0, 0.2)) +
    theme_minimal()
)

dev.off()
