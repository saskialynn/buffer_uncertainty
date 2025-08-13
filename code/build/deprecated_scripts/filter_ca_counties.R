# Filter CA Counties
##########
# Setup
##########
library(sf)
library(spData)
library(rjags)
library(bayesplot)
library(dplyr)
library(purrr)
library(ggplot2)
library(tidyr)
library(stringr)
library(measurements)
library(units)
library(rlist)
library(tigris)
setwd("/Users/saskiacomess/Documents/GitHub/buffer__uncertainty")
source("set_bufferproject_vars.R")

# 3310 is a projected crs, so ok for buffering operations 
# Reg: products.aspose.app/gis/en/epsg/code-3310
proj_crs <- 3310

#################################
# California CAFO Location Data 
# (true locations, not simulated)
#################################
exp_dat <- read.csv(file.path(cafo_path, "CA_permit_matched_cafos_final.csv"))

# Convert CAFO data to SF object with 'geometry' feature
exp_sf <- st_as_sf(exp_dat, 
                   coords = c("longitude", "latitude"), 
                   crs = 4269) %>%
  st_transform(project_CRS)

#################################################
#### Simulate Health // People Location Data ####
#################################################
# load US state geometries
data(us_states) 
ca_geom <- us_states %>% filter(NAME == "California")
# load CA counties geometries
ca_counties <- counties(state = "CA")
# st_crs(ca_counties) #NAD83, EPSG 4269
ca_counties <- ca_counties %>%
  st_transform(project_CRS)

# Plot CAFOs overlayed on CA Counties
ggplot() +
  geom_sf(data = ca_counties) +
  geom_sf(data = exp_sf) 

# assign counties to CAFOs
exp_sf_county <- exp_sf %>%
  st_intersection(ca_counties)

# count CAFOs by county
temp_count <- lengths(st_intersects(ca_counties, exp_sf)) 
cafo_count_county <- cbind(county_fp = ca_counties$COUNTYFP, 
                           county_name = ca_counties$NAME, 
                           county_cafo_count = temp_count) %>%
  data.frame() %>%
  mutate(county_cafo_count = as.numeric(county_cafo_count)) %>%
  arrange(county_cafo_count)

# plot(cafo_count_county$county_cafo_count)

select_county <- cafo_count_county %>%
  dplyr::filter(county_cafo_count > 30) %>%
  dplyr::select(county_name)

exp_sf_select_county <- exp_sf %>%
  dplyr::filter(County %in% select_county$county_name)








