##########################
# Seed & File Paths
##########################
today_date <- format(Sys.Date(), "%m%d%Y")
source("~/Documents/GitHub/buffer__uncertainty/setup_header.R") # loads packages and filepaths
source("/Users/saskiacomess/Documents/GitHub/buffer__uncertainty/code/analysis/EpiBuffer_savedata_visualize_fxns.R")

###### Load Input Data and Previous Model Fit Results ########
#input_data_name <- "10172024_model_input_data_spatialbuffer_binomialANC_WcovarFALSE_gridsize100_fulldistsdiv1e6_gis_no_na"
#input_data_name <- "09132024_model_input_data_spatialbuffer_binomialANC_WcovarFALSE_gridsize638_fulldistsdiv1e6_gis_no_na"
input_data_name <- "10172024_model_input_data_spatialbuffer_binomialANC_Wcovarlatlon_gridsize100_fulldistsdiv1e6_gis_no_na"
#input_data_name <- "10072024_model_input_data_spatialbuffer_binomialANC_Wcovarlatlon_gridsize638_fulldistsdiv1e6_gis_no_na"

job_id <- "Sherlock54491429"
optional_name_addition <- "_model3c_v2UPDATE" # switch to full grid 
exposure_type <- "closest"
mcmc_samples <- 2e+05
seed <- 2468

if(is.na(job_id)) results_data_filename <- sprintf("%s_%s_mcmcsamples%s_seed%s_SpatialBufferResults%s.rds", 
                                                   input_data_name, 
                                                   exposure_type, 
                                                   mcmc_samples, 
                                                   seed, 
                                                   optional_name_addition)
if(!is.na(job_id)) results_data_filename <- sprintf("%s_%s_%s_mcmcsamples%s_seed%s_SpatialBufferResults%s.rds", 
                                                    job_id, 
                                                    input_data_name, 
                                                    exposure_type, 
                                                    mcmc_samples, 
                                                    seed, 
                                                    optional_name_addition)

results <- readRDS(file.path(sherlock_output_dir, results_data_filename)) 

input <- readRDS(file.path(cleandata_dir, sprintf("%s.rds", input_data_name)))

exposure_list <-readRDS(file.path(cleandata_dir, "09112024_model_input_exposure_list_clean_IQRscaled_gis_no_na.rds"))

if(exposure_type == "closest"){
  exposure_id <- "model_exposure_closest_binseq_cluster"
}else if(exposure_type == "counts"){
  exposure_id <- "model_exposure_concentric_dist_cluster" 
}else if(exposure_type == "spherical"){
  exposure_id <- "model_exposure_concentric_spherical_cluster"
}

input$exposure <- exposure_list[[exposure_id]]

# format results: remove burn_in, thin by factor
results_df <- make_SpatialBuffer_df(results, 
                                    input,
                                    burn_in = 50000,
                                    thin = 10,
                                    save = FALSE)

################## Input Data for Generating Simulated Data ####################
n_ind <- nrow(results_df$x)

ind_dists <- data.frame(results_df$full_dists[1:n_ind, 1:n_ind])
ind_dists <- drop_units(ind_dists)

ps_dists <- read.csv(file.path(cleandata_dir, "GIS_facilities_clusters_distancematrix_10kmtolerance_NONAs.csv"))
rownames(ps_dists) <- ps_dists$X
ps_dists <- ps_dists %>% dplyr::filter(X %in% rownames(ind_dists)) %>% dplyr::select(-X) # units: km

max_radius <- 10 # max_radius must be the same as the maximum in the exposure matrix

trials <- results_df$trials

x <- as.matrix(results_df$x)

w <- as.matrix(results_df$w)

ind_locs <- as.data.frame(results_df$w_unstandardized)

## True parameter values (from real data fit, after burn_in and thinning)
# POSTERIOR MEDIANS
gamma_true <- results_df$gammas %>% 
  dplyr::select(-mcmc_iteration) %>% 
  dplyr::summarise(across(everything(), \(x) median(x, na.rm = TRUE)))

other_param <- results_df$results_other_var %>%
  dplyr::select(rho_phi, theta_keep) %>%
  dplyr::summarise(across(everything(), \(x) median(x, na.rm = TRUE)))

beta_true <- results_df$betas %>%
  dplyr::select(-mcmc_iteration) %>%
  dplyr::summarise(across(everything(), \(x) median(x, na.rm = TRUE)))

all_param_true <- cbind(other_param, gamma_true, beta_true)

###################### Function to generate Simulated Data #####################

sim_data_function <- function(ind_dists,     # Distances between all locations
                              ps_dists,      # Distances between locations (rows) and point sources (columns)
                              max_radius,    # Maximum buffer radius
                              trials,        # Denominators for all locations
                              x,             # Design matrix 1
                              w,             # Design matrix 2
                              ind_locs,      # x, y coordinates of locations
                              all_param_true, # gamma, beta, theta_keep, rho_phi
                              sample_size,   # Number of n_ind to sample
                              grid_size,     # size of grid approximation (grid_size <= sample_size)
                              exposure_mat,  # exposure matrix at pre-specified radius_seq
                              sim_setting   # Simulation setting:  1 (single radius); 2 (symmetric radii); 3 (extreme radii)
){  
  
  ###############
  # Load Packages
  ###############
  library(mnormt)
  library(sf)
  
  ################
  # Global Settings
  ################
  n_ind <- nrow(x)
  
  ##################
  # Sample Locations
  ##################
  # Ensure sample_size is not greater than n_ind
  if(sample_size > n_ind) stop("Sample size cannot be larger than the total number of individuals.")
  if(grid_size > sample_size) stop("Grid size cannot be larger than the total number sampled of individuals.")
  
  # Randomly sample `sample_size` number of rows (locations)
  sampled_indices_unsorted <- sample(1:n_ind, sample_size)
  sampled_indices <- sort(sampled_indices_unsorted, decreasing = FALSE)
  
  # Subset the input matrices according to the sampled locations
  ind_dists_sampled <- ind_dists[sampled_indices, sampled_indices]
  ps_dists_sampled <- ps_dists[sampled_indices, , drop = FALSE]  # Keep all columns
  trials_sampled <- trials[sampled_indices]
  x_sampled <- x[sampled_indices, , drop = FALSE]  # Keep all columns
  w_sampled <- w[sampled_indices, , drop = FALSE]  # Keep all columns
  ind_locs_sampled <- ind_locs[sampled_indices, , drop = FALSE]
  exposure_mat_sampled <- exposure_mat[sampled_indices, ,drop = FALSE]
  
  #########################
  # True Parameter Settings
  #########################
  # Extract parameters from all_param_true
  rho_phi_true <- all_param_true$rho_phi
  theta_keep_true <- all_param_true$theta_keep
  gamma_true <- as.matrix(as.numeric(all_param_true[ , grepl("^gamma", names(all_param_true))]))
  beta_true <- as.matrix(as.numeric(all_param_true[ , grepl("^beta", names(all_param_true))]))
  
  # Spatial covariance between all individuals
  spatial_cov <- exp(-rho_phi_true*ind_dists_sampled) 
  
  # phi_true ~ MVN(0, spatial_cov)
  # sample from multivariate normal distribution
  phi_true <- mnormt::rmnorm(n = 1,
                             mean = 0.00, 
                             varcov = spatial_cov)
  
  # compute psi_i^*: continuous latent parameter for radius
  if(sim_setting == 1){ # single radius
    radius_trans_true <- rep(gamma_true[1],
                             times = sample_size)
    w_sampled <- NA
  }
  if(sim_setting == 2){
    radius_trans_true <- gamma_true[1] + phi_true
    w_sampled <- w_sampled[,1]
  }
  if(sim_setting == 3){
    radius_trans_true <- w_sampled%*%gamma_true + phi_true
    w_sampled <- w_sampled
  }
  
  # transform to delta_i^*: [0, max_radius] continuous latent parameter for radius
  radius_true <- max_radius*pnorm(radius_trans_true)
  
  exposure_true <- rep(NA, times = sample_size)
  
  # true exposure: closest facility within radius_true for each individual (yes / no: 1/0)
  for(j in 1:sample_size){
    exposure_true[j] <- max(as.numeric(ps_dists[j,] <= radius_true[j]))
  }
  
  # Simulate outcome from Binomial Distribution
  # logit(p) = log(p / 1-p) = x*\beta + \theta*exposure
  logit_p <- x_sampled %*% beta_true + theta_keep_true * exposure_true
  
  ###########
  # Outcome
  ##########
  probs <- (1.00/(1.00 + exp(-logit_p)))
  y <- rbinom(n = sample_size,
              size = trials_sampled,
              p = probs)
  
  ######################################
  # Sample grid points for approximation
  ######################################
  grid_sample <- sample(1:nrow(ind_locs_sampled), 
                        size = grid_size, replace = FALSE)
  grid_locs <- ind_locs_sampled[grid_sample, , drop = FALSE]
  
  # Combine the individual locations with the grid locations
  all_locs <- rbind(ind_locs_sampled, grid_locs)
  all_locs_sf <- st_as_sf(all_locs, 
                          coords = c("longitude", "latitude"), 
                          crs = 4326)
  
  full_dist_mat <- st_distance(all_locs_sf) # straight line distance
  full_dist_mat_scaled <- as.matrix(full_dist_mat / (1000*1000)) # convert meters to km
  grid_names <- paste0("grid_", 1:grid_size)
  rownames(full_dist_mat_scaled) <- c(rownames(ind_locs_sampled), grid_names)
  colnames(full_dist_mat_scaled) <- c(rownames(ind_locs_sampled), grid_names)
  
  # also save full version (no grid approximation)
  grid_sample_full <- sample(1:nrow(ind_locs_sampled), 
                             size = nrow(x_sampled), replace = FALSE)
  grid_locs_full <- ind_locs_sampled[grid_sample_full, , drop = FALSE]
  
  # Combine the individual locations with the grid locations
  all_locs_full <- rbind(ind_locs_sampled, grid_locs_full)
  all_locs_full_sf <- st_as_sf(all_locs_full, 
                               coords = c("longitude", "latitude"), 
                               crs = 4326)
  
  full_dist_full_mat <- st_distance(all_locs_full_sf) # straight line distance
  full_dist_full_mat_scaled <- as.matrix(full_dist_full_mat / (1000*1000)) # convert meters to km
  grid_names <- paste0("grid_", 1:nrow(x_sampled))
  rownames(full_dist_full_mat_scaled) <- c(rownames(ind_locs_sampled), grid_names)
  colnames(full_dist_full_mat_scaled) <- c(rownames(ind_locs_sampled), grid_names)
  
  # save all data in one list
  input_gridapprox <- list(x = x_sampled,
                           y = y,
                           w = w_sampled,
                           full_dists = full_dist_mat_scaled,
                           trials = trials_sampled,
                           offset = input$offset,
                           radius_seq = input$radius_seq, 
                           likelihood_indicator = input$likelihood_indicator,
                           exposure = exposure_mat_sampled,
                           exposure_true = exposure_true,
                           sampled_indices = sampled_indices,
                           radius_true = radius_true, 
                           probs_true = probs, 
                           all_param_true = all_param_true)
  
  input_nogridapprox <- list(x = x_sampled,
                             y = y,
                             w = w_sampled,
                             full_dists = full_dist_full_mat_scaled,
                             trials = trials_sampled,
                             offset = input$offset,
                             radius_seq = input$radius_seq, 
                             likelihood_indicator = input$likelihood_indicator,
                             exposure = exposure_mat_sampled,
                             sampled_indices = sampled_indices,
                             radius_true = radius_true, 
                             probs_true = probs, 
                             all_param_true = all_param_true)
  input <- list(input_gridapprox = input_gridapprox, 
                input_nogridapprox = input_nogridapprox)
  return(input)
  
}


set.seed(1234)
simdat_set1 <- sim_data_function(ind_dists = ind_dists, # Distances between all locations
                                 ps_dists = ps_dists,   # Distances between locations (rows) and point sources (columns)
                                 max_radius = 10,       # Maximum buffer radius
                                 trials = trials,       # Denominators for all locations
                                 x= x,                  # Design matrix 1
                                 w = w,                 # Design matrix 2
                                 ind_locs = ind_locs,
                                 all_param_true = all_param_true, # gamma, beta, theta_keep, rho_phi
                                 sample_size = 500,
                                 grid_size = 50,
                                 exposure_mat = input$exposure,
                                 sim_setting = 1)
dat <- simdat_set1$input_gridapprox
model <- glm(formula = cbind(dat$y, dat$trials - dat$y) ~ dat$x[,-1] + dat$exposure_true, family = binomial())
model$coefficients

simdat_set2 <- sim_data_function(ind_dists = ind_dists,     # Distances between all locations
                                 ps_dists = ps_dists,      # Distances between locations (rows) and point sources (columns)
                                 max_radius = 10,    # Maximum buffer radius
                                 trials = trials,        # Denominators for all locations
                                 x= x,             # Design matrix 1
                                 w = w,             # Design matrix 2
                                 ind_locs = ind_locs,
                                 all_param_true = all_param_true, # gamma, beta, theta_keep, rho_phi
                                 sample_size = sample_size,
                                 grid_size = 50,
                                 exposure_mat = input$exposure,
                                 sim_setting = 2)

simdat_set3 <- sim_data_function(ind_dists = ind_dists,     # Distances between all locations
                                 ps_dists = ps_dists,      # Distances between locations (rows) and point sources (columns)
                                 max_radius = 10,    # Maximum buffer radius
                                 trials = trials,        # Denominators for all locations
                                 x= x,             # Design matrix 1
                                 w = w,             # Design matrix 2
                                 ind_locs = ind_locs,
                                 all_param_true = all_param_true, # gamma, beta, theta_keep, rho_phi
                                 sample_size = sample_size,
                                 grid_size = 50,
                                 exposure_mat = input$exposure,
                                 sim_setting = 3)
# Save simulated data sets
save_name <- sprintf("simdat_params%s_samplesize%s", 
                     job_id, 
                     sample_size)

# Function to update input and save simulated data
save_sim_data <- function(sim_data, 
                          save_name, 
                          sim_setting) {
  
  # Create the full save name with sim_setting
  save_path <- file.path(cleandata_dir, sprintf("%s_simsetting%s.rds", 
                                                save_name, 
                                                sim_setting))
  # Save the updated input object as an RDS file
  saveRDS(sim_data, save_path)
}

# Save simulated data sets for each sim_setting
save_sim_data(simdat_set1, save_name, 1)


par(mfrow = c(3,2))
hist(simdat_set1$probs)
hist(simdat_set2$probs)
hist(simdat_set3$probs)

hist(simdat_set2$radius_true)
hist(simdat_set3$radius_true)






# Old simulation code for JSM
##########################
# Helper Functions
# ##########################
# # source(file.path(build_dir, "Data_Simulation_all_fxns.R"))
# generate_covar_outcome <- function(n_ind, 
#                                    likelihood_indicator, 
#                                    true_exposure, # 1 x n_ind
#                                    true_betas, # 1 x ncol(x) 
#                                    true_theta, 
#                                    trials = NULL,
#                                    sim_covar = TRUE, 
#                                    x = NULL, 
#                                    true_radii = NULL,
#                                    offset = NULL) {
#   #### Covariates ####
#   if(sim_covar == TRUE){
#     cv_1 <- rpois(n_ind, 45)  # e.g. age
#     cv_2 <- rbinom(n_ind, 1, 0.5)  # e.g. sex
#     intercept <- matrix(1, nrow = n_ind, ncol = 1)
#     x <- cbind(intercept, cv_1, cv_2)
#     colnames(x) <- c("intercept", "cv_1", "cv_2")
#   }
#   
#   if(is.null(offset)){
#     offset <- rep(0.00, times = n_ind)
#   }
#   
#   if (likelihood_indicator == 1) { # "Gaussian"
#     sigma2_epsilon_true <- 0.10 # use the posterior mean from the model fit instead of setting this
#     #eij <- rnorm(n_ind, mean = 0, sd = sqrt(1)) ## errors
#     y <- rnorm(n = n_ind,
#                mean = (offset + (x %*% true_betas) + (true_exposure * true_theta)), 
#                sd = sqrt(sigma2_epsilon_true)) #+ eij
#   }
#   
#   # if(likelihood == "Negative Binomial"){
#   #   r_true <- 100
#   # }
#   
#   if(likelihood_indicator == 0){ # "Binomial"
#     
#     logit_p <- offset + (x %*% true_betas)  +  (true_exposure * true_theta)
#     p <- 1.00/(1.00 + exp(-logit_p))
#     # Simulate counts using the Binomial distribution with varying number of trials per cluster
#     y <- rbinom(n = n_ind,
#                 size = trials,
#                 prob = p)
#   }
#   
#   # if(likelihood_indicator == 3){ # "Negative Binomial"
#   #   
#   #   logit_p <- offset + (x %*% true_betas) +  (true_exposure %*% true_theta)
#   #   p <- 1.00/(1.00 + exp(-logit_p))
#   #   y <- rnbinom(n = n_ind,
#   #                size = r_true,
#   #                prob = (1.00 - p))
#   #   
#   # }
#   
#   return(list(n_ind = n_ind, 
#               x = x, 
#               y = y, 
#               likelihood_indicator = likelihood_indicator,
#               trials = trials, 
#               p = p,
#               true_radii = true_radii,
#               true_exposure = true_exposure,
#               true_betas = true_betas, 
#               true_theta = true_theta))
# }
# 
# ################################################
# # Load Data
# ###############################################
# dist_type <- "gis_no_na" # gis_shared, osrm_shared, gis_no_na, osrm_no_na
# 
# analysis_anc_cluster <- readRDS(file.path(localcleandata_dir, paste0("analysis_anc_cluster_", dist_type, ".rds")))
# 
# analysis <- read.csv(file.path(local_computer_dir, "DHS-Madagascar/DHS-Madagascar-Data/MDGC81FL/MDGC81FL.csv"), header = TRUE)
# analysis <- analysis %>% filter(DHSID %in% analysis_anc_cluster$DHSID)
# 
# # Point locations of clusters
# cluster <- sf::st_read(file.path(local_computer_dir, 'DHS-Madagascar/DHS-Madagascar-Data/MDGE81FL/MDGE81FL.shp'))
# cluster <- cluster %>% filter(DHSID %in% analysis_anc_cluster$DHSID)
# 
# # make sure radius_seq_dist is the same as what was used to create the exposure datasets
# # in data_prep_anc_MD.R script
# radius_seq <- seq(0, 25, by = .2) # 1km increments
# 
# ### WALKING DISTANCES
# gis_no_na <- read.csv(file.path(localcleandata_dir, "GIS_facilities_clusters_distancematrix_10kmtolerance_NONAs.csv"))
# osrm_no_na <- read.csv(file.path(localcleandata_dir, "OSRM_madagascar_distances_foot_hfs2647_matrix_NONAs.csv"))
# gis_shared <- read.csv(file.path(localcleandata_dir, "GIS_facilities_clusters_distancematrix_10kmtolerance_NONAs_SHAREDwOSRM.csv"))
# osrm_shared <- read.csv(file.path(localcleandata_dir, "OSRM_madagascar_distances_foot_hfs2647_matrix_NONAs_SHAREDwGIS.csv"))
# 
# hfs_distances <- get(dist_type)
# rownames(hfs_distances) <- hfs_distances$X
# hfs_distances <- hfs_distances[,-1]
# 
# ################################################
# # Deal with NAs
# ###############################################
# # exclude cluster 12 (it has no women with births in ref period)
# hfs_distances_clean <- hfs_distances[rownames(hfs_distances) %in% analysis_anc_cluster$DHSID,]
# 
# # filter other datasets to have same clusters and facilities
# analysis <- analysis %>% filter(DHSID %in% rownames(hfs_distances_clean))
# analysis_anc_cluster <- analysis_anc_cluster %>% filter(DHSID %in% rownames(hfs_distances_clean))
# 
# ################################################
# # Previous model fitting results
# ###############################################
# #singlebuffer_concentriccount_res <- readRDS(file.path(localcleandata_dir, "07262024_singlebuffer_binomial_cluster_concentriccountdiv100_maxrad25km_gis_results.rds"))
# spatialbuffer_concentriccount_res <- readRDS(file.path(localcleandata_dir, 
#                                                        paste0("08142024_spatialbuffer_binomial_cluster_concentriccountdiv100_maxrad25km_results_", 
#                                                               dist_type, ".rds")))
# 
# ###############################################################
# # Global Settings
# ###############################################################
# burn_in <- 15000
# n_sample <- 200 # sample 100 clusters per simulated data set
# n_sims <- 1000
# 
# ###############################################################
# # Sim Data 1: Single True Radius
# ###############################################################
# likelihood <- spatialbuffer_concentriccount_res$likelihood_indicator  # options: Gaussian, Bernoulli, Negative Binomial
# radius_seq <- spatialbuffer_concentriccount_res$radius_seq 
# max_radius <- max(radius_seq) # maximum possible radius for radius_true (units: kilometers)
# 
# x <- spatialbuffer_concentriccount_res$x
# x_unstandardized <- spatialbuffer_concentriccount_res$x_unstandardized
# trials <- spatialbuffer_concentriccount_res$trials
# exposure <- spatialbuffer_concentriccount_res$exposure
# 
# n_source <- ncol(hfs_distances_clean) # number of sources to simulate
# # n_ind <- nrow(x) # number of receivers to simulate
# 
# singlebuffer_simdat_list <- vector("list", n_sims)
# 
# beta_post_concentriccount <- spatialbuffer_concentriccount_res$betas %>%
#   filter(mcmc_iteration > burn_in) %>%
#   dplyr::select(-mcmc_iteration) %>%
#   summarise(across(everything(), median))
# 
# theta_post_concentriccount <- spatialbuffer_concentriccount_res$results_other_var[,c("theta_keep", "mcmc_iteration")] %>%
#   data.frame() %>%
#   filter(mcmc_iteration > burn_in) %>%
#   dplyr::select(-mcmc_iteration) %>%
#   summarise(across(everything(), median))
# 
# set.seed(123)
# for (sim in 1:n_sims){
#   ###############################################################
#   # Sub-sample n_sample clusters
#   ###############################################################
#   select_clusters <- sort(sample(1:nrow(x), n_sample))
#   select_clusters_id <- analysis_anc_cluster[select_clusters,]$DHSID
#   x_sample <- x_unstandardized[rownames(x_unstandardized) %in% select_clusters_id,]
#   x_sample <- scale(x_sample) %>% as.matrix() # standardize columns of x
#   x_sample <- cbind(1, x_sample) # manually add intercept column to x (our model doesn't do this by default)
#   
#   trials_sample <- trials[sort(select_clusters)]
#   
#   ###############################################################
#   # True Radius: Single true radius
#   ###############################################################
#   # take the posterior mean (or mode?) radius and add some noise
#   # radii <- singlebuffer_concentriccount_res$radii
#   # radii_post_mean <- mean(radii[(burn_in + 1):length(radii)])
#   # true_radii <- rnorm(1, mean = radii_post_mean, sd = 1)
#   
#   # sample uniformly from 0 to 25 to get the single radius true
#   true_radii <- runif(n = 1, min = 0, max = 25) # units: km
#   
#   ###############################################################
#   # True Exposure
#   ###############################################################
#   # compute exposure at true_radius value
#   hfs_distances_clean_sample <- hfs_distances_clean[rownames(hfs_distances_clean) %in% select_clusters_id,]
#   exposure_sample <- exposure[select_clusters,]
#   # closest facility within distance true_radii?
#   # closest_facility_distance <- apply(hfs_distances_clean_sample %>% dplyr::select(-cluster_id), 
#   #                                    1, min, na.rm = TRUE)
#   # true_exp_closest_hfs <- ifelse(closest_facility_distance < true_radii, 1, 0) 
#   
#   # count of facilities within distance true_radii?
#   true_exp_count_hfs <- apply(hfs_distances_clean_sample, 
#                               1, function(x) sum(x < true_radii, na.rm = TRUE))
#   
#   ###############################################################
#   # Covariates & Outcome Simulation
#   ###############################################################
#   simdat_concentriccount_single <- generate_covar_outcome(n_ind = n_sample, 
#                                                           likelihood_indicator = likelihood, 
#                                                           true_exposure = true_exp_count_hfs/100, # 1 x n_ind
#                                                           true_betas = t(as.matrix(beta_post_concentriccount)), # 1 x ncol(x) 
#                                                           true_theta = theta_post_concentriccount[,"theta_keep"], 
#                                                           trials = trials_sample,
#                                                           sim_covar = FALSE, 
#                                                           x = x_sample, 
#                                                           true_radii = true_radii,
#                                                           offset = NULL)
#   
#   simdat_concentriccount_single$sampled_clusters_id <- select_clusters_id
#   simdat_concentriccount_single$radius_seq <- radius_seq
#   simdat_concentriccount_single$exposure <- exposure_sample
#   
#   # Check AIC of sim dat model
#   y <- simdat_concentriccount_single$y
#   naive_model_results <- matrix(ncol = 6, nrow = length(radius_seq))
#   colnames(naive_model_results) <- c("radius", "theta_coef", "CI_2.5", "CI_97.5", "p_value", "aic")
#   x_sample_glm <- x_sample[,-1]
#   
#   for(j in 2:length(radius_seq)){
#     print(j)
#     exp_variable <- paste0("exp_", radius_seq[j])
#     formula_str <- paste("cbind(y, trials_sample - y) ~ x_sample_glm + exposure_sample[, '", exp_variable, "']", sep = "")
#     formula <- as.formula(formula_str)
#     
#     fit <- glm(formula, family = binomial)
#     
#     naive_model_results[j, "radius"] <- radius_seq[j]
#     naive_model_results[j, "aic"] <- AIC(fit)
#     exp_var_fitcall <- paste("exposure_sample[, \"", exp_variable, "\"]", sep = "")
#     
#     naive_model_results[j, "theta_coef"] <- coef(summary(fit))[exp_var_fitcall, "Estimate"]
#     
#     confint_vals <- confint(fit)
#     naive_model_results[j, "p_value"] <- coef(summary(fit))[exp_var_fitcall, "Pr(>|z|)"]
#     naive_model_results[j, c("CI_2.5", "CI_97.5")] <- confint_vals[exp_var_fitcall, ]
#   }
#   
#   simdat_concentriccount_single$glm_fit_results <- naive_model_results
#   
#   singlebuffer_simdat_list[[sim]] <- simdat_concentriccount_single
#   
# }
# 
# saveRDS(singlebuffer_simdat_list, file.path(localcleandata_dir, 
#                                             paste0(today_date, "_simdat_concentriccount_single_", 
#                                                    dist_type, ".rds")))
# 
# # Combine AIC data from all simulations into one data frame
# # aic_data <- lapply(1:n_sims, function(sim) {
# #   data.frame(
# #     sim = sim,
# #     singlebuffer_simdat_list[[sim]]$glm_fit_results
# #   )
# # }) %>% bind_rows()
# # 
# # min_aic_summary <- aic_data %>%
# #   group_by(sim) %>%
# #   dplyr::summarize(
# #     min_aic = min(aic),
# #     radius = radius[which.min(aic)],
# #     #true_radius = true_radius[which.min(aic)],
# #     theta_coef = theta_coef[which.min(aic)],
# #     true_theta = theta_post_concentriccount[,"theta_keep"]
# #   )
# # 
# # # Plot the AIC values for each simulated dataset
# # single_aic_plot <- ggplot(aic_data, aes(x = radius, y = aic)) +
# #   geom_line(aes(group = sim), color = "blue") +
# #   #geom_vline(aes(xintercept = true_radius), color = "red", linetype = "dashed") +
# #   facet_wrap(~ sim, scales = "free_y") +
# #   labs(title = "AIC vs. Radius for Each Simulated Dataset (Single Radius Data)",
# #        x = "Radius (km)",
# #        y = "AIC") +
# #   theme_minimal()
# 
# # ggsave(paste0(today_date, "_aicplot_simdat_concentriccount_single_", dist_type, ".png"), 
# #        plot = spatial_aic_plot,
# #        device = "png", 
# #        width = 40, height = 20, units = "cm", 
# #        path = plots_dir)
# 
# 
# 
# 
# ###############################################################
# # Sim Data 2: Geographically Varying True Radii
# ###############################################################
# likelihood <- spatialbuffer_concentriccount_res$likelihood_indicator  # options: Gaussian, Bernoulli, Negative Binomial
# radius_seq <- spatialbuffer_concentriccount_res$radius_seq 
# max_radius <- max(radius_seq) # maximum possible radius for radius_true (units: kilometers)
# 
# x <- spatialbuffer_concentriccount_res$x
# x_unstandardized <- spatialbuffer_concentriccount_res$x_unstandardized
# trials <- spatialbuffer_concentriccount_res$trials
# exposure <- spatialbuffer_concentriccount_res$exposure
# w <- spatialbuffer_concentriccount_res$w
# w_unstandardized <- spatialbuffer_concentriccount_res$w_unstandardized
# full_dists <- as.matrix(spatialbuffer_concentriccount_res$full_dists)
# 
# n_source <- ncol(hfs_distances_clean) # number of sources to simulate
# 
# spatialbuffer_simdat_list <- vector("list", n_sims)
# 
# for (sim in 741:n_sims){
#   print(paste0("sim = ", sim))
#   ###############################################################
#   # Sub-sample n_sample clusters
#   ###############################################################
#   select_clusters <- sort(sample(1:nrow(x), n_sample))
#   select_clusters_id <- analysis_anc_cluster[select_clusters,]$DHSID
#   
#   #### Limit data to sub-sampled clusters
#   x_sample <- x_unstandardized[rownames(x_unstandardized) %in% select_clusters_id,]
#   x_sample <- scale(x_sample) %>% as.matrix() # standardize columns of x
#   x_sample <- cbind(1, x_sample) # manually add intercept column to x (our model doesn't do this by default)
#   
#   trials_sample <- trials[sort(select_clusters)]
#   
#   w_sample <- w_unstandardized[rownames(w_unstandardized) %in% select_clusters_id,]
#   w_sample <- scale(w_sample) %>% as.matrix() # standardize columns 
#   w_sample <- cbind(1, w_sample) # manually add intercept column
#   
#   # subset full_dists to select clusters and the grid
#   full_dists_sample <- full_dists[c(select_clusters, (nrow(x)+1):nrow(full_dists)), 
#                                   c(select_clusters, (nrow(x)+1):nrow(full_dists))]
#   
#   ###############################################################
#   # True Radii: spatially correlated
#   ###############################################################
#   # use previous fit results to get reasonable values for sigma2_phi, rho_phi and gammas
#   param_post_median_concentriccount <- spatialbuffer_concentriccount_res$results_other_var %>% 
#     filter(mcmc_iteration > burn_in) %>%
#     dplyr::select(-mcmc_iteration) %>%
#     summarise(across(everything(), median))
#   
#   param_post_median_concentriccount <- spatialbuffer_concentriccount_res$results_other_var %>% 
#     filter(mcmc_iteration > burn_in) %>%
#     dplyr::select(-mcmc_iteration) %>%
#     summarise(across(everything(), median))
#   
#   sigma2_phi_true <- param_post_median_concentriccount[,"sigma2_phi"]/100
#   rho_phi_true <- param_post_median_concentriccount[,"rho_phi"]
#   
#   gammas_post_median_concentriccount <- spatialbuffer_concentriccount_res$gammas %>% 
#     filter(mcmc_iteration > burn_in) %>%
#     dplyr::select(-mcmc_iteration) %>%
#     summarise(across(everything(), median))
#   
#   gammas_true <- t(as.matrix(gammas_post_median_concentriccount))
#   #gammas_true <- as.matrix(c(0, 0, 0, 0), nrow = 4)
#   
#   # compute covariance between sampled clusters (using straight-line distance)
#   analysis_anc_cluster_sample <- analysis_anc_cluster %>% filter(DHSID %in% select_clusters_id)
#   analysis_anc_cluster_sf <- st_as_sf(analysis_anc_cluster_sample)
#   cluster_dist_mat <- st_distance(analysis_anc_cluster_sf)
#   cluster_dist_mat <- as.matrix(cluster_dist_mat)/1000 # convert to km
#   cluster_dist_mat <- drop_units(cluster_dist_mat)
#   
#   spatial_cov <- sigma2_phi_true * exp(-rho_phi_true * cluster_dist_mat)
#   
#   # sample phi_true based on the spatial_cov (which depends on sigma2_phi and rho_phi)
#   mu <- rep(0, nrow(spatial_cov))
#   phi_true <- mvtnorm::rmvnorm(n = 1,
#                                mean = mu,
#                                sigma = as.matrix(spatial_cov)) %>% as.vector()
#   
#   ###############################################################
#   # True Radii
#   ###############################################################
#   # psi_i_star = ln(delta_i_star / (m - delta_i_star)) = w_i%*%gamma_true + phi_true_i
#   psi_star_true <- w_sample%*%gammas_true + phi_true
#   delta_star_true <- (exp(psi_star_true)*max_radius)/(1 + exp(psi_star_true)) # ensures that delta_star_true is in [0,m]
#   true_radii_spatial <- delta_star_true
#   
#   ###############################################################
#   # True Exposure
#   ###############################################################
#   # compute exposure at true_radius value
#   # count of facilities within distance true_radii?
#   true_exp_count_hfs <- numeric(length(true_radii_spatial))
#   hfs_distances_clean_sample <- hfs_distances_clean[rownames(hfs_distances_clean) %in% select_clusters_id,]
#   exposure_sample <- exposure[select_clusters,]
#   
#   for(i in 1:length(true_radii_spatial)){ # loop over clusters
#     true_exp_count_hfs[i] <- sum(hfs_distances_clean_sample[i,] <= true_radii_spatial[i])
#   } 
#   
#   # Save the result with parameter values
#   spatial_radii <- list(sigma2_phi_true = sigma2_phi_true, 
#                         rho_phi_true = rho_phi_true, 
#                         gammas_true = gammas_true,
#                         spatial_cov_true = spatial_cov, 
#                         phi_true = phi_true,
#                         psi_star_true = psi_star_true, 
#                         radii_spatial_true = true_radii_spatial, 
#                         exp_true = true_exp_count_hfs)
#   
#   ###############################################################
#   # Covariates & Outcome Simulation
#   ###############################################################
#   beta_post_concentriccount <- spatialbuffer_concentriccount_res$betas %>%
#     filter(mcmc_iteration > burn_in) %>%
#     dplyr::select(-mcmc_iteration) %>%
#     summarise(across(everything(), median))
#   
#   theta_post_concentriccount <- spatialbuffer_concentriccount_res$results_other_var %>%
#     filter(mcmc_iteration > burn_in) %>%
#     dplyr::select(-mcmc_iteration) %>%
#     summarise(across(everything(), median))
#   
#   simdat_concentriccount_spatial <- generate_covar_outcome(n_ind = n_sample, 
#                                                            likelihood_indicator = likelihood, 
#                                                            true_exposure = spatial_radii$exp_true / 100, # 1 x n_ind
#                                                            true_betas = t(as.matrix(beta_post_concentriccount)), # 1 x ncol(x) 
#                                                            true_theta = theta_post_concentriccount[,"theta_keep"], 
#                                                            trials = trials_sample,
#                                                            true_radii = spatial_radii$radii_spatial_true,
#                                                            sim_covar = FALSE, 
#                                                            x = x_sample, 
#                                                            offset = NULL)
#   simdat_concentriccount_spatial$sampled_clusters_id <- select_clusters_id
#   simdat_concentriccount_spatial$radius_seq <- radius_seq
#   simdat_concentriccount_spatial$exposure <- exposure_sample
#   simdat_concentriccount_spatial$w <- w_sample
#   simdat_concentriccount_spatial$full_dists <- full_dists_sample
#   
#   # Fit NAIVE model (as if it was single radius data)
#   # Check AIC of sim dat model
#   y <- simdat_concentriccount_spatial$y
#   naive_model_results <- matrix(ncol = 6, nrow = length(radius_seq))
#   colnames(naive_model_results) <- c("radius", "theta_coef", "CI_2.5", "CI_97.5", "p_value", "aic")
#   x_sample_glm <- x_sample[,-1]
#   
#   for(j in 2:length(radius_seq)){
#     print(j)
#     exp_variable <- paste0("exp_", radius_seq[j])
#     formula_str <- paste("cbind(y, trials_sample - y) ~ x_sample_glm + exposure_sample[, '", exp_variable, "']", sep = "")
#     formula <- as.formula(formula_str)
#     
#     fit <- glm(formula, family = binomial)
#     
#     naive_model_results[j, "radius"] <- radius_seq[j]
#     naive_model_results[j, "aic"] <- AIC(fit)
#     exp_var_fitcall <- paste("exposure_sample[, \"", exp_variable, "\"]", sep = "")
#     
#     # add check for if coefficient is NA (due to singularities or other reasons)
#     if (exp_var_fitcall %in% rownames(coef(summary(fit)))) {
#       naive_model_results[j, "theta_coef"] <- coef(summary(fit))[exp_var_fitcall, "Estimate"]
#       confint_vals <- confint(fit)
#       naive_model_results[j, "p_value"] <- coef(summary(fit))[exp_var_fitcall, "Pr(>|z|)"]
#       naive_model_results[j, c("CI_2.5", "CI_97.5")] <- confint_vals[exp_var_fitcall, ]
#     } else {
#       # If not present, store NA
#       naive_model_results[j, "theta_coef"] <- NA
#       naive_model_results[j, "p_value"] <- NA
#       naive_model_results[j, c("CI_2.5", "CI_97.5")] <- NA
#     }
#     
#   }
#   
#   simdat_concentriccount_spatial$glm_fit_results <- naive_model_results
#   
#   simdat_concentriccount_spatial <- c(simdat_concentriccount_spatial, 
#                                       spatial_radii)
#   spatialbuffer_simdat_list[[sim]] <- simdat_concentriccount_spatial
# } 
# 
# saveRDS(spatialbuffer_simdat_list, file.path(localcleandata_dir, 
#                                              paste0(today_date, 
#                                                     "_simdat_concentriccount_spatial_", dist_type, ".rds")))
# 
# # Visualize radii distributions
# true_radii_list <- list()
# 
# # Loop through each element in the spatial_radii_cov_settings list to extract true_radii
# for (i in 1:length(spatialbuffer_simdat_list)) {
#   true_radii <- spatialbuffer_simdat_list[[i]]$true_radii
#   true_radii_df <- data.frame(true_radii = true_radii, setting = i)
#   true_radii_list[[i]] <- true_radii_df
# }
# # Combine all data frames into a single data frame
# true_radii_combined <- bind_rows(true_radii_list)
# 
# # Visualize radii histograms by setting
# spatial_radii_hist <- ggplot(true_radii_combined, aes(x = true_radii)) +
#   geom_histogram(binwidth = 1, fill = "blue", alpha = 0.7) +
#   facet_wrap(~ setting, scales = "free", ncol = 3) +
#   labs(title = "Histogram of True Radii from Each Spatially Varying Simulated Data Set",
#        x = "True Radii",
#        y = "Frequency") +
#   theme_minimal()
# ggsave(paste0(today_date, "_spatial_radii_hist_", dist_type, ".png"), 
#        plot = spatial_radii_hist,
#        device = "png", 
#        width = 40, height = 20, units = "cm", 
#        path = plots_dir)
# 
# # Combine AIC data from all simulations into one data frame
# aic_data <- lapply(1:n_sims, function(sim) {
#   data.frame(
#     sim = sim,
#     spatialbuffer_simdat_list[[sim]]$glm_fit_results
#   )
# }) %>% bind_rows()
# 
# min_aic_summary <- aic_data %>%
#   group_by(sim) %>%
#   dplyr::summarize(
#     min_aic = min(aic),
#     radius = radius[which.min(aic)],
#     #true_radius = true_radius[which.min(aic)],
#     theta_coef = theta_coef[which.min(aic)],
#     true_theta = theta_post_concentriccount[,"theta_keep"]
#   )
# 
# # Plot the AIC values for each simulated dataset
# spatial_aic_plot <- ggplot(aic_data, aes(x = radius, y = aic)) +
#   geom_line(aes(group = sim), color = "blue") +
#   #geom_vline(aes(xintercept = true_radius), color = "red", linetype = "dashed") +
#   facet_wrap(~ sim, scales = "free_y") +
#   labs(title = "AIC vs. Radius for Each Simulated Dataset (Spatial Radii Data)",
#        x = "Radius (km)",
#        y = "AIC") +
#   theme_minimal()
# 
# ggsave(paste0(today_date, "_aicplot_simdat_concentriccount_spatial_", dist_type, ".png"), 
#        plot = spatial_aic_plot,
#        device = "png", 
#        width = 40, height = 20, units = "cm", 
#        path = plots_dir)


# save.image(file.path(localcleandata_dir, 
#                      paste0(today_date, 
#                             "_datasimulation_workspace.Rdata")))




################################################################################
### for Baek 2017 Replication data - generate repeated values for same subject ID
# Create an empty data frame to store the results
# x <- spherical_covar_outcome$x
# true_exposure <- true_exposure_sphere
# result_matrix <- data.frame(subject_id = integer(),
#                             y = numeric(),
#                             intercept = numeric(),
#                             cv_1 = numeric(),
#                             cv_2 = numeric(),
#                             true_exposure = numeric())
# num_simulations <- 5
# 
# if (likelihood == "Gaussian") {
#   beta0_true <- -1.00
#   beta1_true <- 0.20
#   sigma2_epsilon_true <- 0.10
#   offset <- rep(0.00, times = n_ind)
# }
# 
# # Loop through each subject
# for (i in 1:n_ind) {
#   # Generate num_simulations values of y for each subject
#   for (j in 1:num_simulations) {
#     eij = rnorm(1, mean=0, sd=sqrt(1)) ## errors
#     y <- rnorm(n = 1,
#                mean = (offset 
#                        + beta0_true*x[i,"intercept"] + 0.5*x[i,"cv_1"] + 0.4*x[i,"cv_2"]
#                        + beta1_true*true_exposure[i]), 
#                sd = sqrt(sigma2_epsilon_true)) + eij
#     
#     # Create a data frame with subject ID, y value, and x values
#     result_row <- data.frame(subject_id = i,
#                              y = y,
#                              intercept = x[i, "intercept"],
#                              cv_1 = x[i, "cv_1"],
#                              cv_2 = x[i, "cv_2"],
#                              true_exposure = true_exposure[i])
#     
#     # Bind the result_row to the result_matrix
#     result_matrix <- rbind(result_matrix, result_row)
#   }
# }
# rownames(result_matrix) <- NULL
# subject_id <- seq(1, n_ind, by = 1)
# annuli_counts_sphere <- cbind(annuli_counts_sphere, subject_id) %>% data.frame()
# 
# sim_dat_w_duplicates <- left_join(result_matrix, annuli_counts_sphere, 
#                                   by = "subject_id")
# write.csv(sim_dat_w_duplicates, file.path(out_dat_path, "spherical_sim_dat_w_duplicates_varying_radii.csv"))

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
