# BAYESIAN HIERARCHICAL SPATIAL LOGISTIC REGRESSION

library(readr)
library(dplyr)
library(sf)
library(spdep)
library(INLA)
library(ggplot2)
library(stringr)
library(tidyr)
library(tibble)
library(purrr)
library(RColorBrewer)

# ===============================
# 1. USER SETTINGS
# ===============================

input_csv <- "~/Documents/Yellow_Fever/csv_06/inputs/yellow_fever_covariates06.csv"
counties_shp <- "~/Documents/Yellow_Fever/inputs/counties.gpkg"
output_dir <- "~/Documents/Yellow_Fever/csv_06/outputs"

occurrence_col <- "manuscript_occurence"

county_csv_col <- "county"
county_shp_col <- "county"

lulc_reference_class <- "Agriculture"

# ===============================
# 2. VARIABLES TO EXCLUDE FROM MODELLING
# ===============================


vars_exclude_from_model <- c("EVI", "MIR")

dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

scenario_dir <- file.path(output_dir, occurrence_col)
dir.create(scenario_dir, showWarnings = FALSE, recursive = TRUE)

graph_file <- file.path(scenario_dir, "kenya_counties.graph")

# ===============================
# 3. LOAD DATA
# ===============================

df <- read_csv(input_csv, show_col_types = FALSE)
counties <- st_read(counties_shp, quiet = TRUE)

names(df) <- names(df) %>%
  str_trim() %>%
  str_to_lower() %>%
  str_replace_all("\\s+", "_")

names(counties) <- names(counties) %>%
  str_trim() %>%
  str_to_lower()

# ===============================
# 4. STANDARDISE EXPECTED COLUMN NAMES
# ===============================

df <- df %>%
  rename(
    county = all_of(county_csv_col),
    mean_population_density = any_of(c("population_density", "mean_population_density")),
    mean_aedes_probability = any_of(c("aedes_probability", "mean_aedes_probability")),
    mean_altitude = any_of(c("altitude", "mean_altitude")),
    lulc_label = any_of(c("lulc_label", "lulc")),
    annual_mean_temperature_c = any_of(c("annual_mean_temperature", "annual_mean_temperature_c")),
    annual_precipitation = any_of(c("annual_precipitation")),
    mean_humanfootprint = any_of(c("human_footprint", "humanfootprint", "mean_humanfootprint")),
    mean_temp_seasonality = any_of(c("temperature_seasonality", "mean_temp_seasonality")),
    mean_precipitation_seasonality = any_of(c("precipitation_seasonality", "mean_precipitation_seasonality")),
    latitude = any_of(c("latitude")),
    EVI = any_of(c("evi", "EVI")),
    MIR = any_of(c("mir", "MIR"))
  )

# ===============================
# 5. CLEAN COUNTY NAMES
# ===============================

clean_county <- function(x) {
  x %>%
    as.character() %>%
    str_to_lower() %>%
    str_trim() %>%
    str_replace_all("[^a-z]", "")
}

df <- df %>%
  mutate(county_clean = clean_county(county))

counties <- counties %>%
  mutate(
    county = as.character(.data[[county_shp_col]]),
    county_clean = clean_county(county)
  )

# ===============================
# 6. JOIN DATA TO SHAPEFILE
# ===============================

counties <- counties %>%
  arrange(county_clean) %>%
  mutate(county_id = row_number())

county_lookup <- counties %>%
  st_drop_geometry() %>%
  select(county_clean, county_shp = county, county_id)

county_df <- df %>%
  left_join(county_lookup, by = "county_clean")

unmatched <- county_df %>%
  filter(is.na(county_id))

if (nrow(unmatched) > 0) {
  print(unmatched)
  stop("Some county names did not match the shapefile.")
}

county_df <- county_df %>%
  arrange(county_id)

# ===============================
# 7. PREPARE COVARIATES
# ===============================

county_df <- county_df %>%
  mutate(
    yf_occurrence = as.integer(.data[[occurrence_col]]),
    
    log_pop_density = log1p(mean_population_density),
    log_precipitation = log1p(annual_precipitation),
    
    popdens_z = as.numeric(scale(log_pop_density)),
    aedes_z = as.numeric(scale(mean_aedes_probability)),
    altitude_z = as.numeric(scale(mean_altitude)),
    temp_z = as.numeric(scale(annual_mean_temperature_c)),
    precip_z = as.numeric(scale(log_precipitation)),
    humanfoot_z = as.numeric(scale(mean_humanfootprint)),
    temp_season_z = as.numeric(scale(mean_temp_seasonality)),
    precip_season_z = as.numeric(scale(mean_precipitation_seasonality)),
    latitude_z = as.numeric(scale(latitude)),
    evi_z = as.numeric(scale(EVI)),
    mir_z = as.numeric(scale(MIR)),
    
    lulc_label = relevel(
      as.factor(lulc_label),
      ref = lulc_reference_class
    )
  )

# ===============================
# 8. CREATE SPATIAL GRAPH
# ===============================

counties_model_base <- counties %>%
  filter(county_id %in% county_df$county_id) %>%
  arrange(county_id) %>%
  mutate(model_county_id = row_number())

model_lookup <- counties_model_base %>%
  st_drop_geometry() %>%
  select(county_clean, model_county_id)

nb <- poly2nb(counties_model_base, queen = TRUE)
nb2INLA(graph_file, nb)

# ===============================
# 9. MODEL DATA
# ===============================

model_df <- county_df %>%
  left_join(model_lookup, by = "county_clean") %>%
  arrange(model_county_id)

# ===============================
# 10. COUNTY LABEL POINTS
# ===============================

label_points <- counties_model_base %>%
  st_point_on_surface() %>%
  mutate(label = county)

# ===============================
# 11. VARIABLE DEFINITIONS
# ===============================

raw_numeric_vars <- c(
  "mean_population_density",
  "mean_aedes_probability",
  "mean_altitude",
  "annual_mean_temperature_c",
  "annual_precipitation",
  "mean_humanfootprint",
  "mean_temp_seasonality",
  "mean_precipitation_seasonality",
  "latitude",
  "EVI",
  "MIR"
)

model_var_lookup <- tibble(
  raw_var = c(
    "mean_population_density",
    "mean_aedes_probability",
    "mean_altitude",
    "annual_mean_temperature_c",
    "annual_precipitation",
    "mean_humanfootprint",
    "mean_temp_seasonality",
    "mean_precipitation_seasonality",
    "latitude",
    "EVI",
    "MIR"
  ),
  model_var = c(
    "popdens_z",
    "aedes_z",
    "altitude_z",
    "temp_z",
    "precip_z",
    "humanfoot_z",
    "temp_season_z",
    "precip_season_z",
    "latitude_z",
    "evi_z",
    "mir_z"
  ),
  clean_label = c(
    "Population density",
    "Aedes probability",
    "Altitude",
    "Annual mean temperature",
    "Annual precipitation",
    "Human footprint",
    "Temperature seasonality",
    "Precipitation seasonality",
    "Latitude",
    "EVI",
    "MIR"
  )
)

model_vars_to_use <- model_var_lookup %>%
  filter(!raw_var %in% vars_exclude_from_model) %>%
  pull(model_var)

raw_vars_to_use <- model_var_lookup %>%
  filter(!raw_var %in% vars_exclude_from_model) %>%
  pull(raw_var)

cat("\nVariables excluded from modelling:\n")
print(vars_exclude_from_model)

cat("\nVariables included in modelling:\n")
print(raw_vars_to_use)

# ===============================
# 12. FINAL MODEL DATA FILTER
# ===============================

required_model_cols <- c(
  "yf_occurrence",
  model_vars_to_use,
  "lulc_label",
  "model_county_id"
)

model_df <- model_df %>%
  filter(if_all(all_of(required_model_cols), ~ !is.na(.)))

cat("\nCounties in model:", nrow(model_df), "\n")
cat("YF-positive counties:", sum(model_df$yf_occurrence), "\n")

if (sum(model_df$yf_occurrence) < 2) {
  stop("Fewer than 2 positive counties. Model cannot be fitted reliably.")
}

# ===============================
# 13. MAP HELPER WITH COUNTY LABELS
# ===============================

plot_county_attribute_map <- function(map_data, fill_col, title, output_file, binary = FALSE) {
  
  if (binary) {
    
    map_data <- map_data %>%
      mutate(
        binary_fill = factor(
          .data[[fill_col]],
          levels = c(0, 1),
          labels = c("0", "1")
        )
      )
    
    p <- ggplot(map_data) +
      geom_sf(aes(fill = binary_fill), color = "white", linewidth = 0.2) +
      geom_sf_text(data = label_points, aes(label = label), size = 2.1) +
      scale_fill_manual(
        values = c("0" = "yellow", "1" = "red"),
        name = title,
        drop = FALSE,
        na.value = "grey90"
      )
    
  } else {
    
    p <- ggplot(map_data) +
      geom_sf(aes(fill = .data[[fill_col]]), color = "white", linewidth = 0.2) +
      geom_sf_text(data = label_points, aes(label = label), size = 2.1) +
      scale_fill_distiller(
        palette = "YlOrRd",
        direction = 1,
        name = title,
        na.value = "grey90"
      )
  }
  
  p <- p +
    labs(title = title) +
    theme_minimal() +
    theme(
      panel.grid = element_blank(),
      axis.text = element_blank(),
      axis.title = element_blank(),
      plot.title = element_text(face = "bold")
    )
  
  ggsave(output_file, p, width = 9, height = 8, bg = "white", dpi = 300)
  
  return(p)
}

# ===============================
# 14. ATTRIBUTE MAPS
# ===============================

attribute_titles <- c(
  "Yellow Fever Occurrence",
  model_var_lookup$clean_label
)

names(attribute_titles) <- c(
  occurrence_col,
  model_var_lookup$raw_var
)

attribute_map_df <- counties_model_base %>%
  left_join(
    model_df %>%
      select(
        county_clean,
        all_of(occurrence_col),
        all_of(raw_numeric_vars),
        lulc_label
      ),
    by = "county_clean"
  )

for (att in names(attribute_titles)) {
  
  plot_county_attribute_map(
    map_data = attribute_map_df,
    fill_col = att,
    title = attribute_titles[[att]],
    output_file = file.path(scenario_dir, paste0("county_attribute_map_", att, ".png")),
    binary = att == occurrence_col
  )
}

# ===============================
# 15. CORRELATION HEATMAP FUNCTION
# ===============================

plot_correlation_heatmap <- function(data, vars, label_lookup, output_prefix, title) {
  
  cor_data <- data %>%
    select(all_of(vars))
  
  cor_matrix <- cor(cor_data, use = "complete.obs")
  
  write_csv(
    as.data.frame(cor_matrix) %>%
      rownames_to_column("covariate"),
    file.path(scenario_dir, paste0(output_prefix, ".csv"))
  )
  
  high_cor <- which(
    abs(cor_matrix) >= 0.70 & abs(cor_matrix) < 1,
    arr.ind = TRUE
  )
  
  high_cor_pairs <- data.frame(
    var1 = rownames(cor_matrix)[high_cor[, 1]],
    var2 = colnames(cor_matrix)[high_cor[, 2]],
    correlation = cor_matrix[high_cor]
  ) %>%
    filter(var1 < var2) %>%
    mutate(
      var1 = recode(var1, !!!setNames(label_lookup$clean_label, label_lookup$raw_var)),
      var2 = recode(var2, !!!setNames(label_lookup$clean_label, label_lookup$raw_var))
    ) %>%
    arrange(desc(abs(correlation)))
  
  write_csv(
    high_cor_pairs,
    file.path(scenario_dir, paste0("highly_correlated_", output_prefix, ".csv"))
  )
  
  clean_levels <- label_lookup %>%
    filter(raw_var %in% vars) %>%
    pull(clean_label)
  
  cor_long <- as.data.frame(cor_matrix) %>%
    rownames_to_column("var1") %>%
    pivot_longer(
      cols = -var1,
      names_to = "var2",
      values_to = "correlation"
    ) %>%
    mutate(
      var1_clean = recode(var1, !!!setNames(label_lookup$clean_label, label_lookup$raw_var)),
      var2_clean = recode(var2, !!!setNames(label_lookup$clean_label, label_lookup$raw_var)),
      var1_clean = factor(var1_clean, levels = clean_levels),
      var2_clean = factor(var2_clean, levels = clean_levels)
    )
  
  cor_plot <- ggplot(cor_long, aes(x = var2_clean, y = var1_clean, fill = correlation)) +
    geom_tile(color = "white") +
    geom_text(aes(label = round(correlation, 2)), size = 3) +
    scale_fill_gradient2(
      low = "blue",
      mid = "white",
      high = "red",
      midpoint = 0,
      limits = c(-1, 1),
      name = "Correlation"
    ) +
    labs(
      title = title,
      x = NULL,
      y = NULL
    ) +
    theme_minimal() +
    theme(
      axis.text.x = element_text(angle = 45, hjust = 1),
      plot.title = element_text(face = "bold", hjust = 0.5),
      panel.grid = element_blank()
    )
  
  ggsave(
    file.path(scenario_dir, paste0(output_prefix, ".png")),
    cor_plot,
    width = 10,
    height = 8,
    bg = "white",
    dpi = 300
  )
  
  return(cor_plot)
}

# ===============================
# 16. CORRELATION HEATMAPS
# ===============================

cor_vars_all <- raw_numeric_vars

cor_vars_without_evi_mir <- setdiff(
  raw_numeric_vars,
  c("EVI", "MIR")
)

plot_correlation_heatmap(
  data = model_df,
  vars = cor_vars_all,
  label_lookup = model_var_lookup,
  output_prefix = paste0("correlation_matrix_all_covariates_", occurrence_col),
  title = "Correlation Matrix of Yellow Fever Covariates"
)

plot_correlation_heatmap(
  data = model_df,
  vars = cor_vars_without_evi_mir,
  label_lookup = model_var_lookup,
  output_prefix = paste0("correlation_matrix_without_EVI_MIR_", occurrence_col),
  title = "Correlation Matrix of Yellow Fever Covariates Excluding EVI and MIR"
)

# ===============================
# 17. FIT BAYESIAN SPATIAL MODEL
# ===============================

fixed_terms <- paste(model_vars_to_use, collapse = " + ")

formula_text <- paste0(
  "yf_occurrence ~ ",
  fixed_terms,
  " + lulc_label + ",
  "f(model_county_id, model = 'bym2', graph = graph_file, scale.model = TRUE, ",
  "hyper = list(",
  "prec = list(prior = 'pc.prec', param = c(1, 0.01)), ",
  "phi = list(prior = 'pc', param = c(0.5, 0.5))",
  "))"
)

formula_yf <- as.formula(formula_text)

model_yf <- inla(
  formula_yf,
  family = "binomial",
  Ntrials = 1,
  data = model_df,
  control.predictor = list(
    compute = TRUE,
    link = 1
  ),
  control.compute = list(
    dic = TRUE,
    waic = TRUE,
    cpo = TRUE,
    config = TRUE,
    return.marginals.predictor = TRUE
  )
)

# ===============================
# 18. EXTRACT POSTERIOR RISKS
# ===============================

predictions <- model_df %>%
  mutate(
    posterior_probability = model_yf$summary.fitted.values$mean,
    lower_95_CrI = model_yf$summary.fitted.values$`0.025quant`,
    upper_95_CrI = model_yf$summary.fitted.values$`0.975quant`,
    CrI_width = upper_95_CrI - lower_95_CrI,
    risk_class = case_when(
      posterior_probability >= 0.75 ~ "Very high",
      posterior_probability >= 0.50 ~ "High",
      posterior_probability >= 0.25 ~ "Moderate",
      TRUE ~ "Low"
    )
  ) %>%
  arrange(desc(posterior_probability)) %>%
  mutate(risk_rank = row_number())

write_csv(
  predictions,
  file.path(scenario_dir, paste0("posterior_predictions_", occurrence_col, ".csv"))
)

# ===============================
# 19. EXPORT MODEL SUMMARIES
# ===============================

fixed_effects <- as.data.frame(model_yf$summary.fixed) %>%
  rownames_to_column("covariate") %>%
  mutate(
    occurrence_scenario = occurrence_col,
    stable = case_when(
      covariate == "(Intercept)" ~ NA,
      `0.025quant` > 0 ~ TRUE,
      `0.975quant` < 0 ~ TRUE,
      TRUE ~ FALSE
    )
  )

write_csv(
  fixed_effects,
  file.path(scenario_dir, paste0("fixed_effects_", occurrence_col, ".csv"))
)

hyperparameters <- as.data.frame(model_yf$summary.hyperpar) %>%
  rownames_to_column("parameter") %>%
  mutate(occurrence_scenario = occurrence_col)

write_csv(
  hyperparameters,
  file.path(scenario_dir, paste0("hyperparameters_", occurrence_col, ".csv"))
)

model_metrics <- tibble(
  occurrence_scenario = occurrence_col,
  n_counties = nrow(model_df),
  n_positive = sum(model_df$yf_occurrence),
  DIC = model_yf$dic$dic,
  WAIC = model_yf$waic$waic,
  mean_log_CPO = mean(log(model_yf$cpo$cpo), na.rm = TRUE)
)

write_csv(
  model_metrics,
  file.path(scenario_dir, paste0("model_metrics_", occurrence_col, ".csv"))
)

# ===============================
# 20. POSTERIOR COVARIATE EFFECTS PLOT
# ===============================

effect_label_lookup <- model_var_lookup %>%
  select(model_var, clean_label)

effect_df <- fixed_effects %>%
  filter(covariate != "(Intercept)") %>%
  mutate(
    covariate_label = case_when(
      covariate %in% effect_label_lookup$model_var ~
        recode(covariate, !!!setNames(effect_label_lookup$clean_label, effect_label_lookup$model_var)),
      str_detect(covariate, "lulc_label") ~ str_replace(covariate, "lulc_label", "LULC: "),
      TRUE ~ covariate
    ),
    covariate_label = str_replace_all(covariate_label, "_", " "),
    effect_direction = case_when(
      `0.025quant` > 0 ~ "Positive effect",
      `0.975quant` < 0 ~ "Negative effect",
      TRUE ~ "Uncertain"
    )
  )

effect_plot <- ggplot(
  effect_df,
  aes(
    x = reorder(covariate_label, mean),
    y = mean,
    ymin = `0.025quant`,
    ymax = `0.975quant`
  )
) +
  geom_hline(yintercept = 0, linetype = "dashed") +
  geom_pointrange(aes(shape = effect_direction), linewidth = 0.5) +
  coord_flip() +
  labs(
    title = paste("Posterior Covariate Effects:", occurrence_col),
    x = NULL,
    y = "Posterior mean log-odds effect with 95% credible interval",
    shape = "Effect direction"
  ) +
  theme_minimal() +
  theme(
    panel.grid.minor = element_blank(),
    plot.title = element_text(face = "bold")
  )

ggsave(
  file.path(scenario_dir, paste0("posterior_covariate_effects_", occurrence_col, ".png")),
  effect_plot,
  width = 9,
  height = 7,
  bg = "white",
  dpi = 300
)

# ===============================
# 21. RISK MAP AND CREDIBLE INTERVAL MAP
# ===============================

map_df <- counties_model_base %>%
  left_join(
    predictions %>%
      select(
        county_clean,
        posterior_probability,
        lower_95_CrI,
        upper_95_CrI,
        CrI_width,
        risk_rank,
        risk_class,
        yf_occurrence
      ),
    by = "county_clean"
  )

risk_map <- ggplot(map_df) +
  geom_sf(aes(fill = posterior_probability), color = "white", linewidth = 0.2) +
  geom_sf_text(data = label_points, aes(label = label), size = 2.1) +
  scale_fill_distiller(
    name = "Posterior\nprobability",
    palette = "YlOrRd",
    direction = 1,
    na.value = "grey90"
  ) +
  labs(
    title = paste(
      "Bayesian Spatial Small-Area Yellow Fever Risk Estimation:",
      occurrence_col
    )
  ) +
  theme_minimal() +
  theme(
    panel.grid = element_blank(),
    axis.text = element_blank(),
    axis.title = element_blank(),
    plot.title = element_text(face = "bold")
  )

ggsave(
  file.path(scenario_dir, paste0("risk_map_", occurrence_col, ".png")),
  risk_map,
  width = 9,
  height = 8,
  bg = "white",
  dpi = 300
)

cri_map <- ggplot(map_df) +
  geom_sf(aes(fill = CrI_width), color = "white", linewidth = 0.2) +
  geom_sf_text(data = label_points, aes(label = label), size = 2.1) +
  scale_fill_distiller(
    name = "95% CrI\nwidth",
    palette = "YlOrRd",
    direction = 1,
    na.value = "grey90"
  ) +
  labs(
    title = paste(
      "Posterior Uncertainty Map:",
      occurrence_col
    )
  ) +
  theme_minimal() +
  theme(
    panel.grid = element_blank(),
    axis.text = element_blank(),
    axis.title = element_blank(),
    plot.title = element_text(face = "bold")
  )

ggsave(
  file.path(scenario_dir, paste0("credible_interval_width_map_", occurrence_col, ".png")),
  cri_map,
  width = 9,
  height = 8,
  bg = "white",
  dpi = 300
)

# ===============================
# 22. PRINT OUTPUTS
# ===============================

cat("\n========================================\n")
cat("BAYESIAN SPATIAL MODEL SUMMARY\n")
cat("========================================\n")

cat("\nMODEL FORMULA\n")
print(formula_yf)

cat("\nMODEL FIT METRICS\n")
print(model_metrics)

cat("\nFIXED EFFECTS\n")
print(round(model_yf$summary.fixed, 4))

cat("\nHYPERPARAMETERS\n")
print(round(model_yf$summary.hyperpar, 4))

cat("\nTOP-RISK COUNTIES\n")
top_risk <- predictions %>%
  select(
    county,
    yf_occurrence,
    posterior_probability,
    lower_95_CrI,
    upper_95_CrI,
    CrI_width,
    risk_class,
    risk_rank
  ) %>%
  arrange(risk_rank)

print(top_risk)

cat("\nDone. Outputs saved to:\n", scenario_dir, "\n")