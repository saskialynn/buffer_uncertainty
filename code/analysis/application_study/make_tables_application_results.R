

# ==============================================================================
# Purpose:        Make Table 4: WAICs for all models in application study
#                 Make Table S5: Posterior summaries for each competing method 
#                   in application study 
#
# Data Inputs:    Results (output) from Fixed/Single/SpatialBuffers models: ..._POSTERIOR_SUMMARIES.rds
#                 Input data used to fit Fixed/Single/SpatialBuffers models
#                 Madagascar map geometry
#                 Locations of health facilities
#
# Dependencies:   get_summary_by_cluster() 
#                 application_results_lookup_tables.R
#
# Output:         Plotted maps of results
# ==============================================================================

##########################
# Setup
##########################
library(here)
source(here("setup_header.R"))

source(file.path(analysis_dir, "EpiBuffer_resultssummary_fxns.R"))
source(file.path(analysis_dir, "application_study/application_results_lookup_tables.R"))

#######################
# GLOBAL PARAMETERS
#######################
model_xw_type <- "x_adjusted_NOwts_w_urbanrural"

# Load data and names based on global parameters
model_input_name <- model_input_lookup[model_xw_type]
model_results_dir <- file.path(results_dir, model_xw_type)
model_input <- readRDS(file.path(cleandata_dir, model_input_name))
full_data <- model_input$full_data

###########################
# GLOBAL HELPER FUNCTIONS
############################
# Apply bold formatting to the raw mean and SE values before formatting
bold_format <- function(value, condition) {
  if (condition) {
    return(cell_spec(sprintf("%.2f", value), bold = TRUE))
  }
  return(sprintf("%.2f", value))
}

bold_format_latex <- function(value, condition) {
  if (condition) {
    return(cell_spec(sprintf("%.2f", value), "latex", bold = TRUE))
  }
  return(sprintf("%.2f", value))
}

################################################################################
# Table 4 - WAIC TABLE: 
# All models (columns), all exposures (rows)
################################################################################
exposure_indicators <- c("0", "1", "2")

waic_results <- list()

# Loop through exposure indicators
for (exposure_indicator in exposure_indicators) {
  # Define model subfolders
  for (i in seq_along(model_folders)) {
    model_folder <- model_folders[i]
    model_name <- model_names[i]
    
    # Construct folder path
    folder_path <- file.path(model_results_dir, 
                             paste0("Exposure", exposure_indicator), 
                             model_folder)
    
    # List all .rds files in the folder
    rds_files <- list.files(folder_path, pattern = "_POSTERIOR_SUMMARIES\\.rds$", full.names = TRUE)
    for (rds_file in rds_files) {
      data <- readRDS(rds_file)
      waic_results[[paste0("Exposure", exposure_indicator, "_", model_name)]] <- data$waic
    }
  }
}

# Convert waic_results list to a dataframe
waic_df <- do.call(rbind, lapply(names(waic_results), function(name) {
  parts <- strsplit(name, "_")[[1]]  # Split by "_"
  exposure <- gsub("Exposure", "", parts[1])  # Extract exposure number
  model <- parts[2]  # Extract model type
  waic <- waic_results[[name]]["waic"]
  pwaic <- waic_results[[name]]["pwaic"]
  
  data.frame(
    exposure = as.numeric(exposure),
    model = model,
    waic = waic,
    pwaic = pwaic
  )
}))

### LaTeX formatted table
table_latex <- waic_df %>%
  #pivot_wider(names_from = model, values_from = c(waic, pwaic)) %>%
  mutate(global_min_waic = min(waic, na.rm = TRUE)) %>%
  mutate(
    waic_fmt = purrr::map2_chr(waic, waic == global_min_waic, ~bold_format_latex(.x, .y)),
    value_fmt = paste0(waic_fmt, " (", sprintf("%.2f", pwaic), ")"), 
    Exposure = recode(exposure, !!!exposure_indicator_lookup), 
    model = recode(model, !!!model_name_lookup)
  ) %>%
  dplyr::select(Exposure, model, value_fmt) %>%
  pivot_wider(names_from = model, values_from = value_fmt)

kbl(table_latex, 
    caption = paste0("Model Fit Results (WAIC, (pWAIC)) for All Models and Exposure Definitions (", 
                     model_xw_type_lookup[model_xw_type], ")"),
    escape = FALSE, 
    format = "latex", 
    booktabs = T) %>%
  add_header_above(c(" " = 1, "Model Type" = ncol(table_latex) - 1)) %>%  # Merges the model columns under one header
  kable_classic(full_width = FALSE, html_font = "Cambria") %>%
  collapse_rows(columns = 1, valign = "top", latex_hline = "major")

################################################################################
# Table S5 - PARAMETER POSTERIOR SUMMARIES TABLE: 
# All models (columns); single exposure
################################################################################

############
# Setup 
############
exposure_indicator <- "0"
exposure_name <- exposure_indicator_lookup[exposure_indicator]

################################################################  
# Helper functions 
################################################################ 
# Extract Posterior Summaries for Each Model 
posterior_min_max <- function(df, 
                              var_name,
                              param_col = "posterior.mean", 
                              lower_col = "lower95", 
                              upper_col = "upper95") {
  
  df <- df %>% filter(parameter == var_name)
  
  min_row <- df %>% # Minimum value row
    dplyr::filter(.data[[param_col]] == min(.data[[param_col]], na.rm = TRUE)) %>%
    dplyr::slice(1)
  
  max_row <- df %>% # Maximum value row
    dplyr::filter(.data[[param_col]] == max(.data[[param_col]], na.rm = TRUE)) %>%
    dplyr::slice(1)
  
  min_max <- data.frame(
    variable = var_name,
    min_value = round(min_row[[param_col]], 2),
    min_lower = round(min_row[[lower_col]], 2),
    min_upper = round(min_row[[upper_col]], 2),
    max_value = round(max_row[[param_col]], 2),
    max_lower = round(max_row[[lower_col]], 2),
    max_upper = round(max_row[[upper_col]], 2)
  ) 
  return(min_max)
}

################################################################  
# Apply Function to Extract Posterior Summaries for Each Model 
################################################################  
all_results_summary <- list()
for (i in seq_along(model_folders)) {
  model_folder <- model_folders[i]
  model_name <- model_names[i]
  print(model_name)
  folder_path <- file.path(model_results_dir, 
                           paste0("Exposure", exposure_indicator), 
                           model_folder)
  
  rds_files <- list.files(folder_path, 
                          pattern = "_POSTERIOR_SUMMARIES\\.rds$",
                          full.names = TRUE)
  for (rds_file in rds_files) {
    all_results_summary[[model_name]] <- readRDS(rds_file)
  }
}

cluster_summaries <- lapply(model_names, function(mn) {
  get_summary_by_cluster(mn, 
                         all_results_summary, 
                         exposure_indicator, 
                         full_data, 
                         exponentiate_theta = TRUE)
})
names(cluster_summaries) <- model_names

allmodels_cluster_summary_long <- map_dfr(
  names(cluster_summaries),
  ~ cluster_summaries[[.x]]$cluster_summary_long %>%
    mutate(model = .x)
)

summary_list <- list()
for (i in seq_along(model_folders)) {
  model_name <- model_names[i]
  
  all_var_summary <- cluster_summaries[[model_name]]$cluster_summary_long
  all_var_min_max <- do.call(rbind, lapply(
    unique(all_var_summary$parameter),
    function(v) {
      posterior_min_max(
        all_var_summary,
        var_name = v,
        param_col = "posterior.median",
        lower_col = "hdi.lower95",
        upper_col = "hdi.upper95")
    }))
  
  all_var_min_max$exposure_id <- exposure_indicator
  all_var_min_max$model <- model_name
  
  summary_list[[length(summary_list) + 1]] <- all_var_min_max
}

posterior_summary_df <- dplyr::bind_rows(summary_list)

# Format values: 
# If single value (min = max): value (lower95, upper95)
# If a value has a range (min and max): format into one cell
posterior_summary_df <- posterior_summary_df %>%
  mutate(
    value_fmt = ifelse(
      is.na(max_value) | min_value == max_value,
      paste0(
        sprintf("%.2f", min_value), " (", 
        sprintf("%.2f", min_lower), ", ", 
        sprintf("%.2f", min_upper), ")"),
      paste0(
        sprintf("%.2f", min_value), " (", 
        sprintf("%.2f", min_lower), ", ", 
        sprintf("%.2f", min_upper), ") – ",
        sprintf("%.2f", max_value), " (", 
        sprintf("%.2f", max_lower), ", ", 
        sprintf("%.2f", max_upper), ")")
    )
  ) 

# Map to nice names stored in lookup tables
table_df <- posterior_summary_df %>%
  dplyr::select(variable, model, value_fmt) %>%
  mutate( 
    parameter = recode(variable, !!!parameter_fortable_lookup, .default = variable),
    label = recode(variable, !!!beta_levels_lookup, .default = "-"),
    model = recode(model, !!!model_name_lookup)
  ) %>%
  pivot_wider(names_from = model, values_from = value_fmt) %>%
  mutate(row_id = row_number(), 
         across(-variable, ~replace_na(.x, "-")))

# make clean indented sub labels
table_df <- table_df %>%
  group_by(parameter) %>%
  mutate(is_grouped = any(label != "-")) %>%
  ungroup() %>%
  mutate(label = ifelse(is_grouped, paste0("\\hspace{1em}", label), "")) # indent Label 

# insert parent row only for grouped Parameters
table_temp <- table_df %>% 
  filter(is_grouped) %>%
  distinct(parameter, .keep_all = TRUE) %>%
  mutate(across(-c(parameter, row_id), ~"")) %>% # empty cells
  mutate(row_id = row_id - 1)

table_pretty <- rbind(table_df, table_temp) %>% 
  arrange(row_id) %>% 
  mutate(Parameter = ifelse(label == "", parameter, label)) %>%
  dplyr::select(Parameter, everything(), 
                -variable, -parameter, -label, -is_grouped, -row_id)

# LaTeX table
kbl(table_pretty, 
    caption = paste0("Posterior Median (95\\% HDI) for Parameters of Interest by Model, Exposure = ", 
                     exposure_name, ", ", model_xw_type_lookup[model_xw_type]),
    escape = FALSE, 
    format = "latex", 
    booktabs = T, 
    align = c("l", rep("c", length(model_names)))) %>%
  add_header_above(c(" " = 1, "Model Type" = length(model_names))) %>%  
  kable_classic(full_width = FALSE, html_font = "Cambria") %>%
  collapse_rows(columns = 1, valign = "top", latex_hline = "none") %>%
  add_footnote("For parameters that have varying values across outcome units, 
               posterior means are reported as a range of the minimum posterior 
               mean observed across all locations (with corresponding 95% HDI) 
               and maximum posterior mean observed across all locations (with 95% HDI)", 
               notation = "none",
               threeparttable = T)

