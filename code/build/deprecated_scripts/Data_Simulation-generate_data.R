###############
# Packages
###############
library(fields)
library(msm)
library(mnormt)
library(ggplot2)
library(dplyr)
library(sf)
library(mapview)
library(units)
library(mvtnorm)

##########################
# Seed & File Paths
##########################
set.seed(658)
local_path <- file.path("/Users/saskiacomess/Library/CloudStorage/Dropbox/Stanford/9_Research/4_Exposure_Buffer_Uncertainty")
out_dat_path <- file.path("/Users/saskiacomess/Documents/GitHub/buffer__uncertainty/data/clean")
build_dat_path <- file.path("/Users/saskiacomess/Documents/GitHub/buffer__uncertainty/code/build")
source(file.path(build_dat_path, "Data_Simulation_all_fxns.R"))

################################################
# Load Files Defining Spatial Domain of Interest
###############################################
# Analysis Data (covariates)
analysis <- read.csv(file.path(local_path, "DHS-Madagascar/DHS-Madagascar-Data/MDGC81FL/MDGC81FL.csv"), header = TRUE)

# Point locations of villages
villages<-sf::st_read(file.path(local_path, 'DHS-Madagascar/DHS-Madagascar-Data/MDGE81FL/MDGE81FL.shp'))
# extract latitude and longitude
villages_lat_lon <- st_coordinates(villages) %>% as.data.frame()
colnames(villages_lat_lon) <- c("village_latitude", "village_longitude")

# Geometries of regions in madagascar
madagascar <- sf::st_read(file.path(local_path, "DHS-Madagascar/DHS-Madagascar-Data/sdr_subnational_boundaries_2024-01-25/shps/sdr_subnational_boundaries.shp"))
# Source: spatialdata.dhsprogram.com/boundaries/#view=table&countryId=MD

# Point locations of Health Facilities
hfs <- read.csv(file.path(local_path, "DHS-Madagascar/DHS-Madagascar-Data/Health_Facilities/madagascar.csv"),  header = TRUE)
hfs_no_NA <- hfs %>% filter(!is.na(X))
hfs_sf <- st_as_sf(hfs_no_NA, coords = c("X", "Y"), crs = 4326)

###############################################################
# Global Settings
###############################################################
likelihood <- "Gaussian"  # options: Gaussian, Bernoulli, Negative Binomial
r_increment <- 100/1000 # distance increments (units: kilometers) for radius sequence
max_radius <- 5000/1000 # maximum possible radius for radius_true (units: kilometers)
n_source <- nrow(hfs_sf) # number of sources to simulate
n_receiver <- nrow(villages) # number of receivers to simulate
n_sim <- 10
###############################################################
# Source and receiver locations
###############################################################
#####################
# Option 1: Sample
#####################
# Randomly sample source and receiver points from provided geometries
# Assuming 'geometries' is an sf object containing geometries to sample from
# source_receiver_locs <- sample_locations(geometries = madagascar, 
#                                          n_source = n_source, 
#                                          n_receiver = n_receiver)

###################################
# Option 2: Use Observed Locations
###################################
# If using actual Madagascar locations
source_receiver_locs <- list(receiver_points = villages$geometry, 
                             source_points = hfs_sf$geometry)

###############################################################
# Distances Between Individuals and Point Sources
###############################################################
# Before running st_distance: 
# make source receiver and source geometries have same CRS
# st_distance can handle latitude/longitude (geographic CRS)
source_receiver_dists <- sf::st_distance(source_receiver_locs$receiver_points, 
                                         source_receiver_locs$source_points) %>% 
  data.frame() %>% as.matrix()
# returns pairwise distance (in meters) of each receiver / source pair
# rows: receivers ; columns: sources

# convert distance matrix to kilometers
source_receiver_dists <- source_receiver_dists / 1000

###############################################################
# True Radius
###############################################################
# apply function
true_radii <- list()
for(n in 1:n_sim){
  true_radii[[n]] <- sample_true_radii(receiver_locs = source_receiver_locs$receiver_points, 
                                       min_radius = 0.001, 
                                       max_radius = max_radius, 
                                       sigma2_phi_true = 0.1, # variance of spatial covariance
                                       rho_phi_true = 1e-1, # 1e-5 (for meters)
                                       gamma_true = 1, # c(1, 1)
                                       single_radius = FALSE) 
}
names(true_radii) <- paste0("trueradii_sim_", 1:n_sim, 
                            "-minradius_", 0.001, 
                            "-maxradius_", max_radius, 
                            "-sigma2phi_", 0.1, 
                            "-rhophi_", 0.1, 
                            "-gamma_", 1)
#colnames(true_radii) <- c("delta_star", "psi_star")

###############################################################
# True Exposure
###############################################################
## Run true exposure function

## Single True Radius
# spherical_corr_exp_single_rtrue <- compute_true_exposure(exposure_kernel = "spherical",  # spherical, buffer_count, inv_dist_weight
#                                                          radius_true = true_radii, # vector of true radii
#                                                          r_increment = r_increment, # distance between radii of interest
#                                                          max_radius = max_radius, # maximum radius of possible effect
#                                                          source_receiver_dists = source_receiver_dists, # matrix of source/receiver pair distances. 
#                                                          n_receiver = n_receiver)

## Varying True Radii
# Spherical Kernel 
spherical_corr_exp <- list()
for(n in 1:n_sim){
  spherical_corr_exp[[n]] <- compute_true_exposure(exposure_kernel = "spherical",  # spherical, buffer_count, inv_dist_weight
                                                   radius_true = true_radii[[n]]$radius_true, # vector of true radii
                                                   r_increment = r_increment, # distance between radii of interest
                                                   max_radius = max_radius, # maximum radius of possible effect
                                                   source_receiver_dists = source_receiver_dists, # matrix of source/receiver pair distances. 
                                                   n_receiver = n_receiver)
}

# Buffer Count Kernel 
buffer_count_exp <- list()
for(n in 1:n_sim){
  buffer_count_exp[[n]] <- compute_true_exposure(exposure_kernel = "buffer_count",  # spherical, buffer_count, inv_dist_weight
                                                 radius_true = true_radii[[n]]$radius_true, # vector of true radii
                                                 r_increment = r_increment, # distance between radii of interest
                                                 max_radius = max_radius, # maximum radius of possible effect
                                                 source_receiver_dists = source_receiver_dists, # matrix of source/receiver pair distances. 
                                                 n_receiver = n_receiver)
}

# Inverse Distance Squared Kernel
inv_dist_exp <- list()
for(n in 1:n_sim){
  inv_dist_exp[[n]] <- compute_true_exposure(exposure_kernel = "inv_dist_weight",  # spherical, buffer_count, inv_dist_weight
                                             radius_true = true_radii[[n]]$radius_true, # vector of true radii
                                             r_increment = r_increment, # distance between radii of interest
                                             max_radius = max_radius, # maximum radius of possible effect
                                             source_receiver_dists = source_receiver_dists, # matrix of source/receiver pair distances. 
                                             n_receiver = n_receiver)
}

###############################################################
# Covariates & Outcome Simulation
###############################################################
spherical_covar_outcome <- list()
buffer_count_covar_outcome <- list()
inv_dist_covar_outcome <- list()
for(n in 1:n_sim){
  spherical_covar_outcome[[n]] <- generate_covar_outcome(n_receiver = n_receiver, 
                                                         likelihood = "Gaussian", 
                                                         true_exposure = spherical_corr_exp[[n]]$true_exposure)
  buffer_count_covar_outcome[[n]] <- generate_covar_outcome(n_receiver = n_receiver, 
                                                            likelihood = "Gaussian", 
                                                            true_exposure = buffer_count_exp[[n]]$true_exposure)
  inv_dist_covar_outcome[[n]] <- generate_covar_outcome(n_receiver = n_receiver, 
                                                        likelihood = "Gaussian", 
                                                        true_exposure = inv_dist_exp[[n]]$true_exposure)
}

spherical_dat_full <- list(true_radii = true_radii, 
                           exposure = spherical_corr_exp, 
                           covar_outcome = spherical_covar_outcome)
saveRDS(spherical_dat_full, 
     file.path(out_dat_path, "simulation_data_rmax_5km/spherical_dat_full.rds"))

buffercount_dat_full <- list(true_radii = true_radii, 
                             exposure = buffer_count_exp, 
                             covar_outcome = buffer_count_covar_outcome)
saveRDS(buffercount_dat_full, 
        file.path(out_dat_path, "simulation_data_rmax_5km/buffercount_dat_full.rds"))

invdist_dat_full <- list(true_radii = true_radii, 
                         exposure = inv_dist_exp, 
                         covar_outcome = inv_dist_covar_outcome)
saveRDS(invdist_dat_full, 
        file.path(out_dat_path, "simulation_data_rmax_5km/invdist_dat_full.rds"))


# spherical_sim_dat_full <- cbind(subject_id = seq(1, n_receiver, 1),
#                                 y = spherical_covar_outcome$y, 
#                                 spherical_covar_outcome$x, 
#                                 true_radius = true_radii$radius_true,
#                                 true_exposure_sphere,
#                                 w = true_radii$w,
#                                 latitude = villages_lat_lon$village_latitude, 
#                                 longitude = villages_lat_lon$village_longitude,
#                                 concentric_exposure_sphere)
# 
# spherical_sim_dat_full <- spherical_sim_dat_full %>%
#   data.frame() %>%
#   select(-V11) %>% # remove radius=0 exposure
#   rename_at(vars(starts_with("V")), ~paste0("radius_", seq(r_increment, max_radius, by = r_increment)))
# 
# write.csv(spherical_sim_dat_full, file.path(out_dat_path, "spherical_sim_dat_varying_radii_5km_full.csv"))
# write.csv(annuli_exposure_sphere, file.path(out_dat_path, "annuli_exposure_sphere_varying_radiii_5km.csv"))
# write.csv(concentric_exposure_sphere, file.path(out_dat_path, "concentric_exposure_sphere_varying_radiii_5km.csv"))
# write.csv(annuli_counts_sphere, file.path(out_dat_path, "annuli_counts_spherei_5km.csv"))
# 

################################################################################
### for Baek 2017 Replication data - generate repeated values for same subject ID
# Create an empty data frame to store the results
x <- spherical_covar_outcome$x
true_exposure <- true_exposure_sphere
result_matrix <- data.frame(subject_id = integer(),
                            y = numeric(),
                            intercept = numeric(),
                            cv_1 = numeric(),
                            cv_2 = numeric(),
                            true_exposure = numeric())
num_simulations <- 5

if (likelihood == "Gaussian") {
  beta0_true <- -1.00
  beta1_true <- 0.20
  sigma2_epsilon_true <- 0.10
  offset <- rep(0.00, times = n_receiver)
}

# Loop through each subject
for (i in 1:n_receiver) {
  # Generate num_simulations values of y for each subject
  for (j in 1:num_simulations) {
    eij = rnorm(1, mean=0, sd=sqrt(1)) ## errors
    y <- rnorm(n = 1,
               mean = (offset 
                       + beta0_true*x[i,"intercept"] + 0.5*x[i,"cv_1"] + 0.4*x[i,"cv_2"]
                       + beta1_true*true_exposure[i]), 
               sd = sqrt(sigma2_epsilon_true)) + eij
    
    # Create a data frame with subject ID, y value, and x values
    result_row <- data.frame(subject_id = i,
                             y = y,
                             intercept = x[i, "intercept"],
                             cv_1 = x[i, "cv_1"],
                             cv_2 = x[i, "cv_2"],
                             true_exposure = true_exposure[i])
    
    # Bind the result_row to the result_matrix
    result_matrix <- rbind(result_matrix, result_row)
  }
}
rownames(result_matrix) <- NULL
subject_id <- seq(1, n_receiver, by = 1)
annuli_counts_sphere <- cbind(annuli_counts_sphere, subject_id) %>% data.frame()

sim_dat_w_duplicates <- left_join(result_matrix, annuli_counts_sphere, 
                                  by = "subject_id")
write.csv(sim_dat_w_duplicates, file.path(out_dat_path, "spherical_sim_dat_w_duplicates_varying_radii.csv"))

################################################################################
################################################################################
################################################################################
## removed code for true exposure
# if(exposure_kernel == "dl_gaussian"){
#   true_dl_mat <- matrix(nrow = n_ind, ncol = n_lag)
#   for(i in 1:n_ind){ # for each individual
#     
#     #scale <- abs(rnorm(1, mean = 5/3, sd = .5)) # scale needs to be positive
#     #scale <- abs(rnorm(1, mean = radius_true[i], sd = .1*sqrt(radius_true[i])))
#     scale <- radius_true[i]
#     # larger scale means coefficients decrease slower as a function of distance
#     # so larger radius_true should have larger scale parameter
#     
#     size <- rnorm(1, mean=0.1, sd=.1)
#     
#     true_dl_mat[i,] <- size*dnorm(radius_seq, sd=scale)/dnorm(0, sd=scale)
#     # compute DL coeff at each radius, where the density is centered around radius_true for individual i
#     # coefficients at larger radii are scaled smaller compare to coefficients at smaller radii
#     # effect decreases as radius increases (modeling decay)
#   }
#   # exposure is count in each radius multiplied by corresponding coefficient
#   count_temp <- matrix(nrow = n_ind, ncol = n_lag)
#   for(j in 1:n_lag){
#     # count number of sources in each radius bin
#     if(j==1){
#       count_temp[,j]<-rowSums(dists <= radius_seq[j])
#     }else{
#       count_temp[,j]<-rowSums(dists <= radius_seq[j] & dists > radius_seq[j-1])
#     }
#     true_exp_mat[,j] <- true_dl_mat[,j]*count_temp[,j]
#     
#     # true exposure for person i is:
#     # the sum over all radii of the dl coeff for radius j times the count of sources in radius j
#     true_exposure <- rowSums(true_exp_mat)
#   }
#   
# }else if(exposure_kernel == "buffer_count"){
#   for(j in 1:n_lag){
#     # counts of sources within each radius in radius_seq
#     true_exp_mat[,j] <- rowSums(dists <= radius_seq[j])
#   }
#   # true exposure for person i is: 
#   # count of sources within radius_true 
#   true_exposure <- rep(NA, times = n_ind)
#   for(i in 1:n_ind){
#     true_exposure[i]<-sum(dists[i,] <= radius_true[i])
#   }
#   
# }else if(exposure_kernel == "inv_dist_weight"){
#   for(j in 1:n_lag){
#     # inverse distance squared, out to radius of interest
#     true_exp_mat[,j] <- rowSums(1/(dists <= radius_seq[j])^2)
#   }
#   # true exposure for person i is: 
#   # inverse distance squared truncated at radius_true
#   true_exposure <- rep(NA, times = n_ind)
#   for(i in 1:n_ind){
#     true_exposure[i]<-sum(1/(dists[i,] <= radius_true[i])^2)
#   }
# }
# 
# ################################################################################
# # Visualize the DL coefficients vs. radius_true
# plot_data <- data.frame(
#   radius_true = rep(radius_true, each = n_lag),
#   dl_coefficient = as.vector(t(true_dl_mat)),
#   individual = rep(1:n_ind, each = n_lag)
# )
# 
# # Plot the distributed lag coefficients relative to true radius
# ggplot(plot_data %>% filter(individual < 20), 
#        aes(x = radius_true, y = dl_coefficient, color = factor(individual))) +
#   geom_line() +
#   geom_point() +
#   labs(title = "Distributed Lag Coefficients Relative to True Radius",
#        x = "True Radius",
#        y = "Distributed Lag Coefficient") +
#   theme_minimal()
################################################################################
