#...............................................................................
## Purpose: 
#     Filter Madagascar cohort data based on inclusion criteria
#     Prepare / format input data for EpiBuffer models 
#     
## Data inputs: 
#     Tidied cluster/facility distance matrix (computed in ArcGIS and tidied)
#     DHS outcome and covariate data

## Data outputs: 
#     Data formatted for SingleBuffer function
#     Data formatted for SpatialBuffers function
#...............................................................................

##########################
# Setup
##########################
library(here)
source(here("setup_header.R"))
today_date <- format(Sys.Date(), "%m%d%Y")

##############################################
# Specify options / names for this analysis
##############################################
select_province <- "TOLIARA"    # geographic area (province) of interest
dist_type <- "GISnoNA"          # distance matrix data name
analysis_level <- "individual"  # unit of analysis = individual women
w_covar <- "UrbanRural"         # covariates in the w matrix
x_covar <- "TRUE_NOwts"         # covariates in the x matrix

##############
# Load Data
##############
# Cluster/Facility Distance Matrix
GISnoNA <- read.csv(file.path(cleandata_dir, "GIS_facilities_clusters_distancematrix_10kmtolerance_NONAs.csv"))
ps_dists <- get(dist_type)
rownames(ps_dists) <- ps_dists$X
ps_dists <- ps_dists[,-1] %>% as.matrix()

# Outcome and Covariate Data
analysis_anc <- readRDS(file.path(cleandata_dir, paste0("analysis_anc_full_MD_sample_", analysis_level, ".rds")))

############################################
# Filter data based on exclusion criteria
############################################
# TOLIARA Province only 
analysis_anc <- analysis_anc %>% 
  sf::st_drop_geometry() %>%
  dplyr::filter(PROVINCE == select_province)

# Women who had a birth in the reference period of interest
analysis_anc <- analysis_anc %>% dplyr::filter(birth_in_ref_period == 1) 

# Non-missing ANC visit information
table(analysis_anc$rh_anc_numvs, useNA = "always") 
table(analysis_anc$rh_anc_4vs, useNA = "always") 
analysis_anc <- analysis_anc[!is.na(analysis_anc$rh_anc_numvs), ]
analysis_anc <- analysis_anc[analysis_anc$rh_anc_numvs != 9, ] 

# Clusters present in distance matrix
analysis_anc <- analysis_anc %>% filter(DHSID %in% rownames(ps_dists)) 

# saveRDS(analysis_anc_5yr,  file = file.path(cleandata_dir, "analysis_anc_5yr_gisnonafilter_individual_TOLIARA.rds"))

###########################################
# Align outcome and distance matrix data
###########################################
# Filter cluster/facility distance matrix to same clusters in analysis_anc
# n_ind_unique x m (distance between each cluster and each exposure source)
ps_dists <- ps_dists[rownames(ps_dists) %in% analysis_anc$DHSID,] # 109 x 2598

################################################################################
# Format Data for EpiBuffer Functions
#   y (outcome), x (covariates), trials are needed for Single and SpatialBuffers
################################################################################
### x: matrix of covariates
if(x_covar == "TRUE_NOwts" ){
  # All ``predisposing covariates":
  select_covariates <- c("mom_age_at_birth_bin", 
                         "marital_status", 
                         "highest_educ_bin", 
                         "stable_employment",
                         "birth_order_first", 
                         "religion")
  select_covariates_factors <- select_covariates
  # convert factor variables to factors
  # keep as data for now to avoid losing factor information
  x_unstandardized <- analysis_anc %>%
    dplyr::select(all_of(select_covariates)) %>%
    mutate(across(all_of(select_covariates_factors), 
                  ~ factor(.x, levels = sort(unique(as.numeric(.x)))))) 
  x <- x_unstandardized
  ### x: model matrix, with intercept column (needed for EpiBuffer models)
  x_model_mat <- model.matrix( ~ ., data = x)
  
}
if(analysis_level == "individual"){
  rownames(x) <- analysis_anc$caseid
  rownames(x_unstandardized) <- analysis_anc$caseid
  rownames(x_model_mat) <- analysis_anc$caseid
}

### y: Outcome
if(analysis_level == "individual"){
  y <- analysis_anc$rh_anc_4vs 
  names(y) <- analysis_anc$caseid
}

### trials
n_ind <- nrow(x) # n_ind: total number of individual outcome units 
if(analysis_level == "individual"){
  trials <- rep(1, n_ind)
}else if(analysis_level == "cluster"){
  trials <- as.numeric(analysis_anc$num_women_cluster)
}

#######################
# Single Buffer Input
#######################
model_input_single <- list(x = x_model_mat, 
                           x_unstandardized = x_unstandardized,
                           y = as.matrix(y), 
                           trials = trials, 
                           offset = NULL,
                           likelihood_indicator = 0)

##############################################################################
# Spatial Buffer Input
#     SpatialBuffers needs additional inputs: v, w, exposure_dists, full_dists
##############################################################################
### v: index vector indicating unique location row in exposure_dists for each outcome unit
n_ind_unique <- length(unique(analysis_anc$DHSID)) # n_ind_unique: number of unique locations
analysis_anc_unique_clusters <- analysis_anc %>% 
  dplyr::distinct(DHSID, .keep_all = TRUE)
analysis_anc_sf <- st_as_sf(analysis_anc_unique_clusters)

v <- match(analysis_anc$DHSID, analysis_anc_unique_clusters$DHSID) 

# check: v maps correctly to DHSID
all(analysis_anc$DHSID == analysis_anc_unique_clusters$DHSID[v])

### Computational approximation: Sample knot locations
# here - don't use approximation, use all unique locations for knots
set.seed(123)
n_grid <- nrow(analysis_anc_sf) 
grid_sample <- sort(sample(1:nrow(analysis_anc_sf), size = n_grid, replace = FALSE))
grid_locs_sf <- analysis_anc_sf[grid_sample, ] # sample unique locations

# Combine cluster locations and grid locations, and calculate distances
all_locs_sf <- rbind(analysis_anc_sf, grid_locs_sf)
full_dist_mat <- as.matrix(st_distance(all_locs_sf)) # straight line distance (meters)
full_dist_mat_scaled <- drop_units(as.matrix(full_dist_mat / (1000*1000)))
grid_names <- paste0("grid_", grid_locs_sf$DHSID)
rownames(full_dist_mat_scaled) <- c(analysis_anc_unique_clusters$DHSID, grid_names)
colnames(full_dist_mat_scaled) <- c(analysis_anc_unique_clusters$DHSID, grid_names)

# saveRDS(full_dist_mat_scaled, file.path(cleandata_dir, "cluster_gridfull_full_dists_scaled.rds"))

### w: spatial covariates
if(w_covar == "UrbanRural"){
  # type_of_residence: Urban = 1, Rural = 2
  w_unstandardized <- data.frame(urban = ifelse(analysis_anc_sf$type_of_residence == 1, 1, 0))
  w <- model.matrix( ~ ., data = w_unstandardized)
}
rownames(w) <- analysis_anc_sf$DHSID
rownames(w_unstandardized) <- analysis_anc_sf$DHSID

################################################################################
# NOTE: make sure all input is ordered correctly
# v maps each individual to a row in exposure_dists and w;
# rows must be ordered consistently with location indexing: 
# row i corresponds to location_id[i], where location_id[v[j]] is the location for outcome unit j.
################################################################################
# Check: rows of x match original analysis_anc order (reference order)
all(analysis_anc$caseid == rownames(x_model_mat))

# Check: analysis_anc cluster order matches rows of w
all(unique(analysis_anc$DHSID) == rownames(w))
all(analysis_anc_sf$DHSID == rownames(w))

# Check: indexes in v point to correct rows in w
all(analysis_anc$DHSID == rownames(w)[v])

# Reorder the rows of ps_dists to match the column order of v
all(rownames(ps_dists) == analysis_anc_sf$DHSID)
ps_dists <- ps_dists[match(analysis_anc_sf$DHSID, rownames(ps_dists)), , drop = FALSE]
all(rownames(ps_dists) == analysis_anc_sf$DHSID)
all(analysis_anc$DHSID == rownames(ps_dists)[v])

# Check: 1:n_ind rows of full_dist_mat_scaled match rows of w
all(rownames(full_dist_mat_scaled)[1:n_ind_unique] == rownames(w))

# Check: 1:n_ind columns of full_dist_mat_scaled match rows of w
all(colnames(full_dist_mat_scaled)[1:n_ind_unique] == rownames(w))

# Save SpatialBuffers input
model_input_spatial <- list(x = x_model_mat, # scaled
                            x_unstandardized = x_unstandardized,
                            y = y, 
                            w = w, # scaled
                            w_unstandardized = w_unstandardized,
                            v = v,
                            grid_sample = grid_sample,
                            exposure_dists = ps_dists,
                            full_dists = full_dist_mat_scaled,
                            trials = trials, 
                            offset = NULL,
                            likelihood_indicator = 0, 
                            full_data = analysis_anc)

filename <- sprintf("%s/%s_%sANC_Wcovar%s_Xcovar%s_gridsize%s_fulldistsdiv1e6_%s_%s.rds",
                    cleandata_dir,
                    today_date,
                    analysis_level,
                    w_covar,
                    x_covar,
                    n_grid,
                    dist_type, 
                    select_province)
saveRDS(model_input_spatial, filename)

