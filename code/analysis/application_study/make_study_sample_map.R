
# ==============================================================================
# Purpose:        Make Figure 1: Study area map, with clusters and health facility
#                 locations
#
# Data Inputs:    Input data used to fit Fixed/Single/SpatialBuffers models
#                 Madagascar map geometry
#                 Locations of health facilities
#
# Dependencies:   application_results_lookup_tables.R
#
# Output:         Plotted maps of study area
# ==============================================================================


##########################
# Setup
##########################
library(here)
source(here("setup_header.R"))

source(file.path(analysis_dir, "application_study/application_results_lookup_tables.R"))

#######################
# GLOBAL PARAMETERS
#######################
model_xw_type <- "x_adjusted_NOwts_w_urbanrural"
model_input_name <- model_input_lookup[model_xw_type]

#############
# Load Data
#############
model_input <- readRDS(file.path(cleandata_dir, model_input_name))
full_data <- model_input$full_data

madagascar_geometry <- sf::st_read(file.path(cleandata_dir,
                                             "shps_provinces_added/sdr_subnational_boundaries_with_provinces_added_by_saskia.shp"))

hfs <- read.csv(file.path(cleandata_dir, "00_SSA_MFL_(130219)_hfs_MD_only_NoDuplicates_gisnoNAfiltered.csv"))
hfs_sf <- sf::st_as_sf(hfs, coords = c("longitude", "latitude"), crs = 4326)

########################################################################
# Figure 1 - Map of Study Area: 
## cluster locations 
#   - shaded by proportion of woman with ANC = 1; 
#   - size proportional to sample size
## healthcare facility locations
########################################################################
# Cluster coordinates
cluster_sf <- model_input$full_data %>% 
  dplyr::select(DHSID, v001, geometry, type_of_residence_f, URBAN_RURA) %>%
  st_as_sf(crs = 4326) 

cluster_sf <- model_input$full_data %>%
  group_by(v001) %>%
  summarise(
    sample_size = n(),
    count_anc4vs = sum(rh_anc_4vs == 1, na.rm = TRUE),
    proportion_anc4vs = count_anc4vs / sample_size,
    DHSID = first(DHSID),
    type_of_residence_f = first(type_of_residence_f),
    URBAN_RURA = first(URBAN_RURA),
    geometry = first(geometry)
  ) %>%
  st_as_sf(crs = 4326)

cluster_sf <- cluster_sf %>%
  mutate(URBAN_RURA = factor(URBAN_RURA, 
                             levels = c("U", "R"), 
                             labels = c("Urban", "Rural")))

# Madagascar geometry
madagascar_wgs <- st_transform(madagascar_geometry, crs = 4326)
madagascar_province_wgs <- madagascar_wgs %>% 
  dplyr::filter(PROVINC == "TOLIARA")

# Filter health facilities within Toliara province
hfs_toliara <- hfs_sf %>%
  st_transform(crs = st_crs(madagascar_province_wgs)) %>%  # ensure matching CRS
  st_filter(madagascar_province_wgs)

# Filter to health facilities included in the study: facilities within radius_max of at least one cluster
exposure_dists_small <- model_input$exposure_dists[, !apply(model_input$exposure_dists > 20, 2, all)]
hfs_sf_select <- hfs_sf %>% 
  dplyr::filter(hfs_id %in% colnames(exposure_dists_small))

######################################################
# Panel A: Map of Madagascar with Toliaria highlighted
#####################################################
md_map <- ggplot() +
  geom_sf(data = madagascar_wgs, fill = NA, color = "#332288", size = 0.5) +  # outlines for all provinces
  geom_sf(data = madagascar_province_wgs, fill = "#CDB4DB", color = "black", size = 0.5) +  # fill Toliara
  #coord_sf(xlim = c(43, 48), ylim = c(-26, -18), expand = FALSE) +
  theme_void() 

ggsave("madagascar_map_toliara_highlight.png",
       plot = md_map,
       device = "png",
       width = 40, height = 20, units = "cm",
       path = plots_dir)

##########################################################
# Panels B, C: Map study area with faceting by Urban/Rural
#########################################################
# Plot only including health facilities included in study 
# (facilities within radius_max of at least one cluster)
plot_simple <- ggplot() +
  # Madagascar province boundary
  geom_sf(data = madagascar_province_wgs, fill = NA, color = "#332288", size = 0.5) +
  # Health facilities
  geom_sf(data = hfs_sf_select, 
          aes(shape = "Health Facility", color = "Health Facility"), 
          size = 2, alpha = 0.9, fill = "darkred") +
  # Clusters
  geom_sf(data = cluster_sf, 
          aes(fill = proportion_anc4vs, size = sample_size, shape = "Cluster", color = "Cluster"), 
          alpha = 0.8) +
  
  facet_wrap(~URBAN_RURA) +
  coord_sf(xlim = c(43, 48), ylim = c(-26, -18), expand = FALSE) +
  theme_void() +
  # Legends
  labs(
    fill = "Proportion ANC 4+",
    size = "Sample Size",
    shape = "Type",
    color = "Type" #,
    # title = "ANC Coverage and Health Facilities in Toliara"
  ) +
  scale_fill_viridis_c(limits = c(0, 1)) +
  scale_shape_manual(values = c("Cluster" = 22, "Health Facility" = 21)) +
  scale_color_manual(values = c("Cluster" = "black", "Health Facility" = "darkred")) +
  # Override size legend to show squares
  guides(
    size = guide_legend(override.aes = list(shape = 22, color = "black")),
    shape = guide_legend(override.aes = list(size = 4, 
                                             color = c("black", "darkred"), 
                                             fill = c("grey70", "darkred"))),
    color = "none"  
  ) +
  theme(
    plot.title = element_text(hjust = 0.5),
    strip.text = element_text(size = 16, face = "bold"),
    legend.title = element_text(size = 14, face = "bold"),
    legend.text = element_text(size = 12),
    legend.key.size = unit(1.2, "lines"),
    legend.spacing = unit(0.5, "cm")
  )

ggsave("madagascar_anc_study_sample_map_simple.png",
  plot = plot_simple,
  device = "png",
  width = 40, height = 20, units = "cm",
  path = plots_dir)


# Alternate plot: including all health facilities 
# plot_full <- ggplot() +
#   geom_sf(data = madagascar_province_wgs, fill = NA, color = "#332288", size = 0.5) +
#   geom_sf(data = hfs_toliara, 
#           aes(shape = "Health Facility", color = "Health Facility"), 
#           size = 2, alpha = 0.9, fill = "darkred") +
#   geom_sf(data = cluster_sf, 
#           aes(fill = proportion_anc4vs, size = sample_size, shape = "Cluster", color = "Cluster"), 
#           alpha = 0.8) +
#   
#   facet_wrap(~URBAN_RURA) +
#   coord_sf(xlim = c(43, 48), ylim = c(-26, -18), expand = FALSE) +
#   theme_void() +
#   labs(
#     fill = "Proportion ANC 4+",
#     size = "Sample Size",
#     shape = "Type",
#     color = "Type",
#     title = "ANC Coverage and Health Facilities in Toliara"
#   ) +
#   scale_fill_viridis_c(limits = c(0, 1)) +
#   scale_shape_manual(values = c("Cluster" = 22, "Health Facility" = 21)) +
#   scale_color_manual(values = c("Cluster" = "black", "Health Facility" = "darkred")) +
#   guides(
#     size = guide_legend(override.aes = list(shape = 22, color = "black")),
#     shape = guide_legend(override.aes = list(size = 4, 
#                                              color = c("black", "darkred"), 
#                                              fill = c("grey70", "darkred"))),
#     color = "none"  
#   ) +
#   theme(
#     plot.title = element_text(hjust = 0.5),
#     strip.text = element_text(size = 16, face = "bold")
#   )
# 
# ggsave("madagascar_anc_study_sample_map_full.png",
#        plot = plot_full,
#        device = "png",
#        width = 40, height = 20, units = "cm",
#        path = plots_dir)
