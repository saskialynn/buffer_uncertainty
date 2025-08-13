
# ==============================================================================
# Purpose:        Prep data for ArcGIS to make Figure 3
#
# Data Inputs:    Results (output) from Fixed/Single/SpatialBuffers models: ..._POSTERIOR_SUMMARIES.rds
#                 Input data used to fit Fixed/Single/SpatialBuffers models
#                 Locations of health facilities
#
# Dependencies:   get_summary_by_cluster() 
#                 plot_radius_exptheta_map()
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

################################################################################
# GLOBAL PARAMETERS
################################################################################
model_xw_type <- "x_adjusted_NOwts_w_urbanrural"
model_results_dir <- file.path(results_dir, model_xw_type)

# Load data and names based on global parameters
model_input_name <- model_input_lookup[model_xw_type]
model_input <- readRDS(file.path(cleandata_dir, model_input_name))
full_data <- model_input$full_data
exposure_indicator <- 0
radius_max <- 20

hfs <- read.csv(file.path(cleandata_dir, 
                          "00_SSA_MFL_(130219)_hfs_MD_only_NoDuplicates_gisnoNAfiltered.csv"))

######### Save csv of health facilities used in analysis #########
# Identify facilities that were part of the analysis
# (i.e. facilities that were within radius_max of at least 1 cluster)
# exposure_dists_full <- model_input$exposure_dists
# exposure_dists_small <- model_input$exposure_dists[, !apply(model_input$exposure_dists > radius_max, 2, all)]
# hfs_select <- hfs %>% dplyr::filter(hfs_id %in% colnames(exposure_dists_small))
# write.csv(exposure_dists_small, file.path(main_path, "data_for_ArcGIS_maps", "exposure_dists_small.csv"))
# write.csv(hfs_select, file.path(main_path, "data_for_ArcGIS_maps", "hfs_finalanalysis_within20km.csv"))


######################################
# Posterior Summaries for Each Model
######################################
all_results_summary <- list()
for (i in seq_along(model_folders)) {
  model_folder <- model_folders[i]
  model_name <- model_names[i]
  
  folder_path <- file.path(model_results_dir, paste0("Exposure", exposure_indicator), model_folder)
  
  rds_files <- list.files(folder_path, 
                          pattern = "_POSTERIOR_SUMMARIES\\.rds$",
                          full.names = TRUE)
  for (rds_file in rds_files) {
    all_results_summary[[model_name]] <- readRDS(rds_file)
  }
}

############################## 
# Extract and save for each model
#############################
for(i in seq_along(model_folders)){
  model_name <- model_names[i]
  model_id <- paste0(model_xw_type, "_exposure", exposure_indicator, "_", model_name)
  
  all_summary <- get_summary_by_cluster(model_name, 
                                            all_results_summary, 
                                            exposure_indicator, 
                                            full_data, 
                                            exponentiate_theta = FALSE)
  cluster_summary <- all_summary$cluster_summary %>%
    mutate(exptheta_not_null = ifelse(
      hdi.lower95.exptheta <= 0 & hdi.upper95.exptheta >= 0, 
      0, posterior.median.exptheta))
  
  # add cluster location information
  full_input <- full_data %>% 
    dplyr::select(DHSID, geometry, type_of_residence_f, URBAN_RURA) %>%
    dplyr::distinct(across(-DHSID), .keep_all = TRUE) 
  
  full_results <- cbind(full_input, cluster_summary)
  
  full_results_cluster <- full_results %>%
    mutate(
      lon = st_coordinates(geometry)[, 1],  # Extract longitude
      lat = st_coordinates(geometry)[, 2]   # Extract latitude
    ) %>%
    dplyr::select(-geometry)
  
  write.csv(full_results_cluster, file.path(results_dir, "data_for_ArcGIS_maps",
                                            paste0("full_results_cluster_", 
                                                   model_id, ".csv")))
}

# for_david <- full_results_cluster %>% dplyr::select(DHSID, lon, lat)
# write.csv(for_david, "origins_for_david.csv")

# within_dist <- data.frame(model_input$v%*%exposure_dists_small < results_posterior_summary$radius_posterior_summary$posterior.mean)
# within_dist$cluster <- model_input$full_data$DHSID
# temp <- within_dist %>% filter(cluster == "MD202100000503") %>% dplyr::select(-cluster)
# colnames(temp)[temp[1, ] == TRUE]
# 
# temp2 <- exposure_dists_small[rownames(exposure_dists_small) == "MD202100000503", colnames(temp)[temp[1, ] == TRUE]]

