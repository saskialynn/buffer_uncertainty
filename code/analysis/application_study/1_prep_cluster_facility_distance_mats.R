
#...............................................................................
# Purpose: 			Tidy health facility data (remove missing and non-unique locations).
#               Tidy cluster / facility distance matrix computed in ArcGIS (remove
#               locations with high degree of missingness).
# Data inputs: 	
#               Health Facility Locations - 00 SSA MFL (130219).csv
#                 - Downloaded from Maina et al. (Nature Scientific Data)
#              ArcGIS distance matrix - facilities_clusters_distancematrix_10kmtolerance.csv
#                 - Computed in ArcGIS using DHS cluster locations and valid health 
#                   facility locations
# Data outputs: 
#               Cleaned Health Facility locations
#               Tidied cluster / health facility distance matrix
#...............................................................................


##########################
# Setup
##########################
library(here)
source(here("setup_header.R")) 

################################################
# Point locations of Health Facilities
################################################
hfs <- read.csv(file.path(rawdata_dir, 'Health_Facilities/00 SSA MFL (130219).csv'),
                 header = TRUE)

# Keep locations in Madagascar, with non missing lat/lon, and unique geometries
hfs <- hfs %>% dplyr::filter(Country == "Madagascar")    # n = 2677
hfs <- hfs %>% dplyr::filter(!is.na(Lat) & !is.na(Long)) # n = 2664
hfs_sf <- st_as_sf(hfs, coords = c("Long", "Lat"), crs = 4326)
hfs_sf <- hfs_sf[!duplicated(st_geometry(hfs_sf)), ]     # n = 2647
hfs_sf$hfs_id <- paste0("facility_", seq(1,nrow(hfs_sf)))

saveRDS(hfs_sf, file.path(cleandata_dir, "00_SSA_MFL_(130219)_hfs_MD_only_NoDuplicates.rds"))

coords <- st_coordinates(hfs_sf)
hfs_md <- st_drop_geometry(hfs_sf)
hfs_md <- data.frame(hfs_md, 
                     latitude = coords[, "Y"], 
                     longitude = coords[, "X"])

write.csv(hfs_md, file.path(cleandata_dir, "00_SSA_MFL_(130219)_hfs_MD_only_NoDuplicates.csv"))

################################################################################
# Format ArcGIS cluster/facility distance matrix
################################################################################
# Load the ArcGIS distance matrix (computed in ArcGIS)
distmat_gis <- read.csv(file.path(rawdata_dir, 
                                  "ArcGIS_distance_mats/facilities_clusters_distancematrix_10kmtolerance.csv"))
distmat_gis <- distmat_gis %>% dplyr::select(Name, Total_Kilometers)
distmat_gis <- distmat_gis %>%
  separate(Name, into = c("cluster", "hfs"), sep = " - ")

# Convert the data frame into a wide format matrix
distmat_gis_wide <- distmat_gis %>%
  spread(key = hfs, value = Total_Kilometers)
rownames(distmat_gis_wide) <- distmat_gis_wide$cluster
distmat_gis_wide <- distmat_gis_wide %>%
  dplyr::select(cluster, mixedsort(names(distmat_gis_wide)[-1]))
distmat_gis_wide <- distmat_gis_wide[,-1]

write.csv(distmat_gis_wide, file.path(rawdata_dir, 
                                      "ArcGIS_distance_mats/facilities_clusters_distancematrix_10kmtolerance_formatted.csv"))

# Evaluate missing data
gis <- distmat_gis_wide

na_prop_hfs_gis <- colMeans(is.na(gis))
na_hfs_gis_id <- na_prop_hfs_gis %>% data.frame() %>% filter(. > 0.8)
na_prop_cluster_gis <- rowMeans(is.na(gis))
na_cluster_gis_id <- na_prop_cluster_gis %>% data.frame() %>% filter(. > 0.8)

# drop the na columns
gis_no_na <- gis[,na_prop_hfs_gis <= 0.8]
gis_no_na <- gis_no_na[na_prop_cluster_gis <= 0.8, ] # final dim: 639 x 2598

write.csv(gis_no_na, file.path(cleandata_dir, "GIS_facilities_clusters_distancematrix_10kmtolerance_NONAs.csv"))

################################################################################
# Filter Health Facility data to same facilities in distance matrix
################################################################################
hfs <- read.csv(file.path(cleandata_dir,
                          "00_SSA_MFL_(130219)_hfs_MD_only_NoDuplicates.csv"))  
gis_no_na <- read.csv(file.path(cleandata_dir, "GIS_facilities_clusters_distancematrix_10kmtolerance_NONAs.csv"))

hfs <- hfs %>% filter(hfs_id %in% colnames(gis_no_na)) %>% dplyr::select(-X)

write.csv(hfs, file.path(cleandata_dir, "00_SSA_MFL_(130219)_hfs_MD_only_NoDuplicates_gisnoNAfiltered.csv"))




