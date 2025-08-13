
# ==============================================================================
# Purpose:        Make simulation study results tables: 
#                 Table 2 (Posterior MSE)
#                 Table 3 (Proportion of Smallest WAIC, by Model and Setting)
#                 Supplementary Tables (Posterior bias, emperical coverage, hdi length)
#
# Data Inputs:    
#
# Dependencies:   sim_data_function()
#                 EpiBuffers::SingleBuffer(), EpiBuffer::SpatialBuffers() 
#                 compute_waic()
#                 mcmc_diagnostics_singlebuffer(), mcmc_diagnostics_spatialbuffer()
#                 compute_metrics()
#
# Data Outputs:   Model results from fitting the SpatialBuffers function
# ==============================================================================

###############
# Setup
###############
library(here)
source(here("setup_header.R"))

source(file.path(analysis_dir, "sim_study/simstudy_results_lookup_tables.R"))

##########################
# Set GLOBAL Parameters 
##########################
exposure_indicator <- "0"
exposure_name <- exposure_indicator_lookup[exposure_indicator]
sim_name <- "_NOwts"
data_path <- file.path(sim_results_dir, paste0("exposure", exposure_indicator, sim_name))

# Variables to extract metrics for
variables <- c("Radius", "Theta", "ExpTheta", "Beta1")

# Define columns to bold min values
metrics_to_bold_min <- c("waic", "bias", "mae", "mse")
metrics_to_bold_max <- c("ec_ci_mean", "ec_hdi_mean")

###############################################################################
#  Read All Sim Settings per Sim Metrics Data
###############################################################################
data_name <- paste0("results_AllMetricsPerSim_exposure", exposure_indicator)

all_files <- list.files(path = data_path, 
                        pattern = paste0("^", data_name, ".*\\.rds$"), 
                        full.names = TRUE)

# Extract simsetting# from each file path
names_list <- gsub(".*(simsetting[0-9]+).*", "\\1", all_files)

all_settings <- setNames(lapply(all_files, readRDS), names_list)

#############################################
# GLOBAL Helper Functions
#############################################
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

# Helper function that accesses the mapping
get_param_label <- function(sim_setting, parameter, label_mappings) {
  mapping <- label_mappings[[sim_setting]]
  if (is.null(mapping)) {
    mapping <- label_mappings[["default"]]
  }
  mapping[[parameter]]
}

###############################################################################
# Table 3: SMALLEST WAIC across all model types
#         Rows = Sim Settings
#         Columns = Single, SCBR P=0, SVBR P=1
###############################################################################
waic_wins_all <- purrr::map(all_settings, function(setting) {
  setting$waic_metrics %>%
    dplyr::select(sim_id, model, waic) %>%
    pivot_wider(names_from = model, values_from = waic) %>%
    mutate(
      best_model = pmap_chr(
        list(single, spatial0, spatial1), 
        function(single, spatial0, spatial1) {
          waics <- c(single = single, spatial0 = spatial0, spatial1 = spatial1)
          names(waics)[which.min(waics)]
        })
    ) %>%
    count(best_model, name = "n_wins") %>%
    mutate(proportion = n_wins / sum(n_wins))
})

# Combine all settings into one data frame
waic_wins_summary <- bind_rows(waic_wins_all, .id = "setting_id")

# Pivot wider: rows = setting_id, columns = models, cells = proportions
waic_wins_table <- waic_wins_summary %>%
  dplyr::select(setting_id, best_model, proportion) %>%
  pivot_wider(names_from = best_model, values_from = proportion, values_fill = 0) %>%
  arrange(setting_id) %>%
  mutate(
    setting_id = map_chr(setting_id, # rename sim_settings
                         ~ get_param_label(.x, 
                                           "setting_name", 
                                           sim_param_label_mappings))
  )

# Rename model columns using model_name_lookup
waic_wins_table_pretty <- waic_wins_table %>%
  rename_with(~ model_name_lookup[.x] %||% .x, .cols = -setting_id)
# %||% = use the left-hand side if it's not NULL; otherwise, use the right-hand side


# Display with kableExtra
waic_wins_table_pretty %>%
  kable(format = "latex", 
        booktabs = TRUE,
        digits = 2, 
        escape = FALSE,
        align = "lccc", 
        caption = "Proportion of Smallest WAIC, by Model and Setting") %>%
  kable_styling(full_width = FALSE, position = "center")


###############################################################################
# Table 2 and Supplementary Tables: 
#       Summary of single metric across ALL SIM SETTINGS
#       (All sim settings, SEPARATE TABLE PER METRIC)
###############################################################################
summary_by_metric_table <- function(all_settings, 
                                    param_names, 
                                    metric_var,
                                    exposure_name,
                                    model_name_mappings, 
                                    param_label_mappings = NULL,
                                    caption = NULL) {
  # Create a summary caption if none provided
  if (is.null(caption)) {
    caption <- paste0("Mean ", metric_var, " (SE) by Parameter, Model, and Simulation Setting ",
                      "(Exposure: ", exposure_name, ")")
  }
  
  # Create label mapping if none provided
  if (is.null(param_label_mappings)) {
    param_label_mappings <- list(
      "default" = c(
        radius   = "Radius",
        theta    = "Theta",
        exptheta = "ExpTheta",
        beta1    = "Beta", 
        waic     = "WAIC"
      )
    )
  }
  
  # for programatically referencing column names
  metric_var <- tolower(metric_var)
  metric_sym <- rlang::sym(metric_var) 
  
  # Collect summary statistics across all settings and parameter metrics
  summary_df <- purrr::map_dfr(names(all_settings), function(setting_name) {
    purrr::map_dfr(param_names, function(param) {
      metric_data <- all_settings[[setting_name]][[paste0(param, "_metrics")]]
      
      metric_data %>%
        dplyr::group_by(model) %>%
        dplyr::summarise(
          mean_val = mean(!!metric_sym),
          se_val = sd(!!metric_sym) / sqrt(dplyr::n()),
          .groups = "drop"
        ) %>%
        dplyr::mutate(
          sim_setting = setting_name,
          parameter = param
        ) %>%
        dplyr::ungroup() %>%
        dplyr::group_by(sim_setting, parameter) %>%
        dplyr::mutate(
          min_val = if(metric_var %in% metrics_to_bold_min) min(abs(mean_val), na.rm = TRUE) else NA,
          max_val = if(metric_var %in% metrics_to_bold_max) max(mean_val, na.rm = TRUE) else NA,
          mean_val_fmt = purrr::map2_chr( # apply fxn once per row to get bolding
            mean_val,
            (!is.na(min_val) & abs(mean_val) == min_val) | (!is.na(max_val) & mean_val == max_val),
            ~ bold_format_latex(.x, .y)
          )
        )
    })
  }) %>% dplyr::ungroup()
  
  # Format and pivot the table for LaTeX output
  summary_pretty <- summary_df %>%
    dplyr::mutate(
      model = recode(model, !!!model_name_mappings),
      param_label = map2_chr(sim_setting, parameter, # base R eq: mapply
                             ~ get_param_label(.x, 
                                               .y, 
                                               param_label_mappings)), 
      sim_setting =  map_chr(sim_setting, ~ get_param_label(.x, 
                                                            "setting_name", 
                                                            param_label_mappings)),
      mean_se = paste0(mean_val_fmt, " (", sprintf("%.2f", se_val), ")")
    ) %>%
    dplyr::select(sim_setting, param_label, model, mean_se) %>%
    tidyr::pivot_wider(
      names_from = model,
      values_from = mean_se
    ) %>%
    dplyr::rename(Parameter = param_label) 
  
  row_ranges <- summary_pretty %>%
    dplyr::mutate(row_index = dplyr::row_number()) %>%
    dplyr::group_by(sim_setting) %>%
    dplyr::summarise(start = min(row_index), end = max(row_index), .groups = "drop") %>%
    data.frame()
  
  table <- summary_pretty %>%
    dplyr::select(-sim_setting) %>%
    kbl(format = "latex",
        booktabs = TRUE,
        align = "lccc",
        caption = caption,
        escape = FALSE) %>%
    kable_classic() %>%
    add_header_above(c(" " = 1, "Model Type" = 3))
  
  # programmatically pack rows by sim_setting
  unique_settings <- unique(row_ranges$sim_setting)
  
  table <- purrr::reduce(unique_settings, function(tbl, setting) {
    start_row <- row_ranges[row_ranges$sim_setting == setting, "start"]
    end_row   <- row_ranges[row_ranges$sim_setting == setting, "end"]
    
    pack_rows(tbl, setting, start_row, end_row)
  }, 
  .init = table # first value to start the accumulation
  )
  
  return(table)
}


waic_table <- summary_by_metric_table(all_settings, 
                                      param_names = "waic", 
                                      metric_var = "waic", 
                                      exposure_name = exposure_name, 
                                      model_name_mappings = model_name_lookup,
                                      param_label_mappings = sim_param_label_mappings)

bias_table <- summary_by_metric_table(all_settings,
                                      param_names = c("radius", "theta", "exptheta", "beta1"),
                                      metric_var = "Bias", 
                                      exposure_name = exposure_name,
                                      model_name_mappings = model_name_lookup,
                                      param_label_mappings = sim_param_label_mappings)

mae_table <- summary_by_metric_table(all_settings,
                                     param_names = c("radius", "theta", "exptheta", "beta1"),
                                     metric_var = "MAE", 
                                     exposure_name = exposure_name,
                                     model_name_mappings = model_name_lookup,
                                     param_label_mappings = sim_param_label_mappings)

mse_table <- summary_by_metric_table(all_settings,
                                     param_names = c("radius", "theta", "exptheta", "beta1"),
                                     metric_var = "MSE", 
                                     exposure_name = exposure_name,
                                     model_name_mappings = model_name_lookup,
                                     param_label_mappings = sim_param_label_mappings)

ec_table <- summary_by_metric_table(all_settings,
                                    param_names = c("radius", "theta", "exptheta", "beta1"),
                                    metric_var = "EC_hdi_mean", 
                                    exposure_name = exposure_name,
                                    model_name_mappings = model_name_lookup,
                                    param_label_mappings = sim_param_label_mappings)

hdi_table <- summary_by_metric_table(all_settings,
                                    param_names = c("radius", "theta", "exptheta", "beta1"),
                                    metric_var = "hdi_length", 
                                    exposure_name = exposure_name,
                                    model_name_mappings = model_name_lookup,
                                    param_label_mappings = sim_param_label_mappings)




