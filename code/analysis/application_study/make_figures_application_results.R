
# ==============================================================================
# Purpose:        Make Figure 2: Results of fitting Fixed/Single/Spatial Buffer
#                 functions, plotted on study area map
#
# Data Inputs:    Results (output) from Fixed/Single/SpatialBuffers models: ..._POSTERIOR_SUMMARIES.rds
#                 Input data used to fit Fixed/Single/SpatialBuffers models
#                 Madagascar map geometry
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

source(file.path(analysis_dir, "EpiBuffer_visualizeresults_fxns.R"))
source(file.path(analysis_dir, "EpiBuffer_resultssummary_fxns.R"))
source(file.path(analysis_dir, "application_study/application_results_lookup_tables.R"))

#######################
# GLOBAL PARAMETERS
#######################
model_xw_type <- "x_adjusted_NOwts_w_urbanrural"

# Load data and names based on global parameters
model_input_name <- model_input_lookup[model_xw_type]
exposure_indicator <- "0"
model_results_dir <- file.path(results_dir, model_xw_type)

#############
# Load Data
#############
model_input <- readRDS(file.path(cleandata_dir, model_input_name))
full_data <- model_input$full_data

madagascar_geometry <- sf::st_read(file.path(cleandata_dir,
                                             "shps_provinces_added/sdr_subnational_boundaries_with_provinces_added_by_saskia.shp"))

hfs <- read.csv(file.path(cleandata_dir, "00_SSA_MFL_(130219)_hfs_MD_only_NoDuplicates_gisnoNAfiltered.csv"))
hfs_sf <- sf::st_as_sf(hfs, coords = c("longitude", "latitude"), crs = 4326)

#######################################
# Posterior Summaries for Each Model
#######################################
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

cluster_summaries <- lapply(model_names, function(mn) {
  get_summary_by_cluster(mn, 
                         all_results_summary, 
                         exposure_indicator, 
                         full_data, 
                         exponentiate_theta = FALSE)
})
names(cluster_summaries) <- model_names

# allmodels_cluster_summary_long <- map_dfr(
#   names(cluster_summaries),
#   ~ cluster_summaries[[.x]]$cluster_summary_long %>%
#     mutate(model = .x)
# )

#######################################
# Make Figure 2
#######################################
plot_radius_exptheta_map(
  model_input = model_input, 
  cluster_summaries = cluster_summaries, 
  madagascar_geometry = madagascar_geometry, 
  hfs_sf = hfs_sf, 
  model_name = "spatial1", 
  model_xw_type = model_xw_type,
  exposure_indicator = exposure_indicator,
  model_xw_type_lookup = model_xw_type_lookup,
  exposure_indicator_lookup = exposure_indicator_lookup,
  pretty_label_mappings = pretty_label_mappings_expression,
  exptheta_lim = c(0, 4.0),
  radius_max = 20,
  province_name = "TOLIARA", 
  y_stat = "median",
  interval_type = "hdi",
  save_plot = TRUE, 
  save_dir = model_results_dir
)

# To make figure without legend: 
# plot_no_legend <- plot_radius_exptheta_map(....,
#                                           save_plot = FALSE) +
#   labs(title = NULL) +
#   theme(legend.position = "none")
# Then save this plot:
# ggsave(
#   paste0("fixed_", model_xw_type, 
#          "_exposure", exposure_indicator, 
#          "_radius_exptheta_map_", y_stat, "_nolegend.png"),
#   plot = p_fixed,
#   device = "png",
#   width = 20, height = 20, units = "cm",
#   path = file.path(results_dir, paste0("Exposure", exposure_indicator)))

