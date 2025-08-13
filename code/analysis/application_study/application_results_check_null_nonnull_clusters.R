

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

################################################################################
# Investigating Null vs. Non-Null Clusters
################################################################################
# Note: 
# exp*theta should always be evaluated with theta on the log odds scale so that
# the null value is the same for both exposure and theta (0)
# theta individually should be evaluated on the OR scale 

# get theta values on log-odds scale (don't exponentiate)
cluster_summaries_logodds <- lapply(model_names, function(mn) {
  get_summary_by_cluster(mn,
                         all_results_summary,
                         exposure_indicator,
                         full_data,
                         exponentiate_theta = FALSE)
})
names(cluster_summaries_logodds) <- model_names

allmodels_cluster_summary_logodds_long <- map_dfr(
  names(cluster_summaries),
  ~ cluster_summaries_logodds[[.x]]$cluster_summary_long %>%
    mutate(model = .x)
)

# Proportion of intervals that contain null value for radius, theta, exptheta
null_interval_logodds_prop <- allmodels_cluster_summary_logodds_long %>%
  filter(!str_starts(parameter, "beta") & !str_starts(parameter, "gamma")) %>%
  group_by(model, parameter) %>%
  summarise(
    proportion_zero_in_hdi = mean(
      # Check if 0 is in the HDI interval for each unique cluster
      cluster %in% unique(cluster[hdi.lower95 <= 0 & hdi.upper95 >= 0])),
    .groups = "drop")
print(null_interval_logodds_prop)

null_interval_or_prop <- allmodels_cluster_summary_long %>%
  filter(!str_starts(parameter, "beta") & !str_starts(parameter, "gamma")) %>%
  group_by(model, parameter) %>%
  summarise(
    # Proportion of unique clusters where 1 is in the HDI interval for theta
    proportion_zero_in_hdi =  mean(
      (parameter %in% c("exptheta") & (cluster %in% unique(cluster[hdi.lower95 <= 0 & hdi.upper95 >= 0])))),
    proportion_one_in_hdi = mean(
      (parameter %in% c("exptheta", "theta") & (cluster %in% unique(cluster[hdi.lower95 <= 1 & hdi.upper95 >= 1])))), 
    .groups = "drop")
print(null_interval_or_prop)

############################
# Non-Null Clusters only 
############################
# ExpTheta posterior interval does NOT contain 0
non_null_exptheta_or <- allmodels_cluster_summary_long %>%
  filter(!str_starts(parameter, "beta") & !str_starts(parameter, "gamma")) %>%
  group_by(cluster, model) %>%
  filter(
    # Drop any cluster/model if for 'exptheta', the HDI contains 0
    !any((parameter == "exptheta" & hdi.lower95 <= 0 & hdi.upper95 >= 0))
  ) %>%
  ungroup()

# are there cases where theta is null when exptheta is not?
temp <- non_null_exptheta_or %>% 
  group_by(cluster, model) %>%
  filter(
    !any((parameter == "theta" & hdi.lower95 <= 1 & hdi.upper95 <= 1) | 
           (parameter == "theta" & hdi.lower95 >= 1 & hdi.upper95 >= 1))
  )
# this is probably due to changes in significance when exponentiating the thetas
# unique(temp$cluster) %in% discordant_df$cluster

# Theta_OR posterior interval does NOT contain 1
non_null_theta_or <- allmodels_cluster_summary_long %>%
  filter(!str_starts(parameter, "beta") & !str_starts(parameter, "gamma")) %>%
  group_by(cluster, model) %>%
  filter(
    # Drop any cluster/model if for 'exptheta', the HDI contains 0
    # OR for 'theta', the HDI contains 1
    !any((parameter == "theta" & hdi.lower95 <= 1 & hdi.upper95 >= 1))
  ) %>%
  ungroup()

# ExpTheta posterior interval does NOT contain 0 AND Theta_OR posterior interval does NOT contain 1
non_null_all_or <- allmodels_cluster_summary_long %>%
  filter(!str_starts(parameter, "beta") & !str_starts(parameter, "gamma")) %>%
  group_by(cluster, model) %>%
  filter(
    # Drop any cluster/model if for 'exptheta', the HDI contains 0
    # OR for 'theta', the HDI contains 1
    !any((parameter == "exptheta" & hdi.lower95 <= 0 & hdi.upper95 >= 0) | 
           (parameter == "theta" & hdi.lower95 <= 1 & hdi.upper95 >= 1))
  ) %>%
  ungroup()

################################################################################
#### Look at individual clusters to give some values in the manuscript
################################################################################
# Cluster with maximum radius value
max_radius_row <- non_null_all_or %>%
  filter(model == "spatial0", parameter == "radius") %>%
  slice_max(posterior.median, n = 1)
max_radius_cluster_or <- allmodels_cluster_summary_long %>% filter(cluster == max_radius_row$cluster)

# Extract the relevant data for the cluster
# temp <- all_results_summary$spatial1$theta_thinned_samples 
# colnames(temp) <- c(full_data$v001, "mcmc_iteration")
# theta_values <- temp[, colnames(temp) == cluster_of_interest][, 1]
# theta_values <- data.frame(theta = theta_values, theta_or = exp(theta_values))

# Get cluster with minimum radius value
min_radius_row <- non_null_all_or %>%
  filter(model == "spatial0", parameter == "radius") %>%
  slice_min(posterior.median, n = 1)
min_radius_cluster_or <- allmodels_cluster_summary_long %>% filter(cluster == min_radius_row$cluster)

# Cluster with maximum theta value
max_theta_row <- non_null_all_or %>%
  filter(model == "spatial1", parameter == "theta") %>%
  slice_max(posterior.median, n = 1)
max_theta_cluster_or <- allmodels_cluster_summary_long %>% filter(cluster == max_theta_row$cluster)
max_theta_cluster_or %>% filter(model == "spatial1")

# Cluster with minimum theta value
min_theta_row <- non_null_all_or %>%
  filter(model == "spatial1", parameter == "theta") %>%
  slice_min(posterior.median, n = 1)
min_theta_cluster_or <- allmodels_cluster_summary_long %>% filter(cluster == min_theta_row$cluster)
min_theta_cluster_or %>% filter(model == "spatial1")


################################################################################
# Null Clusters only
################################################################################
# UNEXPOSED Clusters 
unexposed_clusters <- apply(model_input$exposure_dists, 1, function(x) all(x > 20))
sum(apply(model_input$exposure_dists, 1, function(x) all(x > 20)))

unexposed_clusters_ids <- names(unexposed_clusters[unexposed_clusters])
unexposed_clusters_id <- substr(unexposed_clusters_ids, nchar(unexposed_clusters_ids) - 2, 
                                nchar(unexposed_clusters_ids))

unexposed_df <- allmodels_cluster_summary_logodds_long %>% filter((cluster %in% unexposed_clusters_id))

# for clusters that never have a distance <= 20, 
# get summary stats on their distance to nearest cluster
min_dists <- apply(model_input$exposure_dists[unexposed_clusters, , drop = FALSE], 1, min)
summary_stats <- list(
  count_unexposed = sum(unexposed_clusters),
  mean_min_dist = mean(min_dists),
  range_min_dist = range(min_dists)
)

# Null Clusters WITH EXPOSURE OPPORTUNITY
exposed_df <- allmodels_cluster_summary_logodds_long %>% filter(!(cluster %in% unexposed_clusters_id))
null_effect_clusters <- exposed_df %>%
  filter(
    parameter %in% c("exptheta"),
    hdi.lower95 <= 0,
    hdi.upper95 >= 0
  ) %>% dplyr::select(cluster)

exposed_null_df <- exposed_df %>% filter(cluster %in% null_effect_clusters$cluster)







