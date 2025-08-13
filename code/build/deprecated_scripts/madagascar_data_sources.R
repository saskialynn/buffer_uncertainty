##########################
# Seed & File Paths
##########################
source("~/Documents/GitHub/buffer__uncertainty/setup_header.R") # loads packages and filepaths

############################################################################## 
# Load Files Defining Spatial Domain of Interest
############################################################################## 

### Analysis Data (covariates for n = 650 villages)
analysis <- read.csv(file.path(local_computer_dir, 
                               "DHS-Madagascar/DHS-Madagascar-Data/MDGC81FL/MDGC81FL.csv"), header = TRUE)

### Shapefile: Point locations of villages
villages <- sf::st_read(file.path(local_computer_dir, 'DHS-Madagascar/DHS-Madagascar-Data/MDGE81FL/MDGE81FL.shp'))

# extract latitude and longitude
# villages_lat_lon <- st_coordinates(villages) %>% as.data.frame()
# colnames(villages_lat_lon) <- c("village_latitude", "village_longitude")
# villages_lat_lon <- SpatialPoints(villages_lat_lon)

# Geometries of regions in madagascar
madagascar <- sf::st_read(file.path(local_computer_dir, "DHS-Madagascar/DHS-Madagascar-Data/sdr_subnational_boundaries_2024-01-25/shps/sdr_subnational_boundaries.shp"))
# Source: spatialdata.dhsprogram.com/boundaries/#view=table&countryId=MD

### Point locations of Health Facilities
# hfs_shp <- sf::st_read(file.path(local_computer_dir, 'DHS-Madagascar/DHS-Madagascar-Data/health_facilities_shapefiles/madagascar.shp'))
# hfs_shp <- hfs_shp[!duplicated(hfs_shp$geometry), ]
# hfs_shp <- hfs_shp[(hfs_shp$amenity == "pharmacy"),]  # Pharmacies only

# hfs <- read.csv(file.path(local_computer_dir, "DHS-Madagascar/DHS-Madagascar-Data/Health_Facilities/madagascar.csv"),  header = TRUE)
# hfs <- hfs[!duplicated(hfs[,1:2]),]  # Removing duplicate locations
# hfs <- hfs[(hfs$amenity == "pharmacy"),]  # Pharmacies only
# hfs <- hfs %>% filter(!is.na(X)) # remove missing lat / long
# hfs_sf <- st_as_sf(hfs, coords = c("X", "Y"), crs = 4326)

# Alternative data set for health facility locations
hfs2 <- read.csv(file.path(local_computer_dir, 'DHS-Madagascar/DHS-Madagascar-Data/Health_Facilities_2/00 SSA MFL (130219).csv'),
                 header = TRUE)
hfs2 <- hfs2 %>% dplyr::filter(Country == "Madagascar") # n = 2677
hfs2 <- hfs2 %>% dplyr::filter(!is.na(Lat) & !is.na(Long)) # n = 2664
hfs2_sf <- st_as_sf(hfs2, coords = c("Long", "Lat"), crs = 4326)
hfs_sf <- hfs2_sf
hfs_sf <- hfs_sf[!duplicated(st_geometry(hfs_sf)), ]

### OSM calculated car duration villages / pharmacies matrix
# pharmacies_car_matrix <- read.csv(file.path(localcleandata_dir, "madagascar_durations_matrix.csv"))
hfs_walking_time <- read.csv(file.path(localcleandata_dir, "madagascar_durations_foot_hfs2647_matrix.csv"))
hfs_walking_time <- t(hfs_walking_time[,-1]) # rows = villages, columns = hfs
hfs_walking_distances <- read.csv(file.path(localcleandata_dir, "madagascar_distances_foot_hfs2647_matrix.csv"))
hfs_walking_distances <- t(hfs_walking_distances[,-1])

### Walking time to health facilities
library(stars)
walking_time <- read_stars(file.path(local_computer_dir,
                                     'DHS-Madagascar/DHS-Madagascar-Data/walking_time_to_healthcare/2020_walking_only_travel_time_to_healthcare.geotiff'))
# walking_time <- raster::raster(file.path(local_computer_dir,
#                                          'DHS-Madagascar/DHS-Madagascar-Data/walking_time_to_healthcare/2020_walking_only_travel_time_to_healthcare.geotiff'))

# Crop the raster layer to the extent of Madagascar
walking_time_madagascar <- st_crop(walking_time, madagascar)

# Convert madagascar walking time raster to sf
sf_use_s2(FALSE) # this is needed for converting raster to sf
walking_time_mad_sf <- st_as_sf(walking_time_madagascar)
colnames(walking_time_mad_sf) <- c("walking_time_to_healthcare", "geometry")
# Extract walking times at village locations
sf_use_s2(TRUE) # switch back on for further calculations
# match points in the villages object to polygons in the walking_time_mad_sf object 
# based on whether the points are within the polygons.
walking_time_villages <- st_join(villages, 
                                 walking_time_mad_sf, 
                                 join = st_within)

# Combine extracted walking times with village IDs
library(mapview)
sf_use_s2(FALSE)
walking_time_map <- mapview(walking_time_madagascar,
                            maxpixels =  1439042)
# # Add the health facilities points to the map
walking_time_map + mapview(villages, color = "red")

#mapview(hfs_sf) + mapview(villages, color = "red")
walking_time_map + 
  mapview(walking_time_villages, zcol = "walking_time_to_healthcare")