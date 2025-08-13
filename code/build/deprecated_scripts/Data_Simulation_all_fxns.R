
###############################################################
# Functions needed for generating simulated data
###############################################################

###############
# Packages
###############
library(fields)
library(msm)
library(mnormt)
library(dplyr)
library(sf)
library(units)
library(mvtnorm)

###############################################################
# Covariates & Outcome Simulation 
###############################################################
generate_covar_outcome <- function(n_receiver, 
                                   likelihood, 
                                   true_exposure, # 1 x n_ind
                                   true_betas, # 1 x ncol(x) 
                                   true_theta, 
                                   trials = NULL,
                                   sim_covar = TRUE, 
                                   x = NULL, 
                                   offset = NULL) {
  #### Covariates ####
  if(sim_covar == TRUE){
    cv_1 <- rpois(n_receiver, 45)  # e.g. age
    cv_2 <- rbinom(n_receiver, 1, 0.5)  # e.g. sex
    intercept <- matrix(1, nrow = n_receiver, ncol = 1)
    x <- cbind(intercept, cv_1, cv_2)
    colnames(x) <- c("intercept", "cv_1", "cv_2")
  }
  
  if(is.null(offset)){
    offset <- rep(0.00, times = n_receiver)
  }
  
  if (likelihood == "Gaussian") {
    sigma2_epsilon_true <- 0.10
    #eij <- rnorm(n_receiver, mean = 0, sd = sqrt(1)) ## errors
  }
  
  # if(likelihood == "Negative Binomial"){
  #   r_true <- 100
  #   
  # }
  
  if (likelihood == "Gaussian") {
    y <- rnorm(n = n_receiver,
               mean = (offset + (x %*% true_betas) + (true_exposure %*% true_theta)), 
               sd = sqrt(sigma2_epsilon_true)) #+ eij
  }
  if(likelihood == "Binomial"){
    
    logit_p <- offset + (x %*% true_betas)  +  (true_exposure %*% true_theta)
    
    p <- 1.00/(1.00 + exp(-logit_p))
    
    # Simulate counts using the Binomial distribution with varying number of trials per cluster
    y <- rbinom(n = n_receiver,
                size = trials,
                prob = p)
    
  }
  
  # if(likelihood == "Negative Binomial"){
  #   
  #   logit_p <- offset + (x %*% true_betas) +  (true_exposure %*% true_theta)
  #   
  #   p <- 1.00/(1.00 + exp(-logit_p))
  #   y <- rnbinom(n = n_receiver,
  #                size = r_true,
  #                prob = (1.00 - p))
  #   
  # }
  
  return(list(x = x, y = y, 
              true_exposure = true_exposure,
              true_betas = true_betas, 
              true_theta = true_theta))
}

# spherical_covar_outcome <- generate_covar_outcome(n_receiver = n_receiver, 
#                                                   likelihood = "Gaussian", 
#                                                   true_exposure = true_exposure_sphere)
# true_radius <- true_radii
# spherical_sim_dat_full <- cbind(y = spherical_covar_outcome$y, 
#                                 spherical_covar_outcome$x, 
#                                 true_radius, 
#                                 true_exposure_sphere,
#                                 annuli_counts_sphere)
# write.csv(spherical_sim_dat_full, file.path(out_dat_path, "spherical_sim_dat_single_radius_full_5km.csv"))
# write.csv(annuli_exposure_sphere, file.path(out_dat_path, "annuli_exposure_sphere_single_radius_5km.csv"))
# write.csv(concentric_exposure_sphere, file.path(out_dat_path, "concentric_exposure_sphere_single_radius_5km.csv"))




###############################################################
# Functions I'm not using anymore
###############################################################

###############################################################
# Source and receiver locations
###############################################################
#####################
# Option 1: Sample
#####################
# Function to sample source and receiver locations
sample_locations <- function(n_source = 10, 
                             n_receiver = 10, 
                             geometries = NULL) {
  if (is.null(geometries)) {
    # Sample from unit square if no geometries provided
    source_points <- data.frame(x = runif(n_source),
                                y = runif(n_source)) %>%
      st_as_sf(., coords = c("x", "y"))
    receiver_points <- data.frame(x = runif(n_receiver), 
                                  y = runif(n_receiver)) %>%
      st_as_sf(., coords = c("x", "y"))
    
  } else {
    # Sample from provided geometries
    source_points <- st_sample(geometries, 
                               size = n_source, 
                               type = "random")
    receiver_points <- st_sample(geometries, 
                                 size = n_receiver, 
                                 type = "random")
  }
  
  return(list(source_points = source_points, receiver_points = receiver_points))
}



###############################################################
# True Radius
###############################################################
# Function to sample true radii
sample_true_radii <- function(receiver_locs, 
                              min_radius, # units: kilometers
                              max_radius, # units: kilometers
                              sigma2_phi_true = 1, # variance of spatial covariance
                              rho_phi_true = 1e-5, # rate of spatial covariance decay (range of spatial correlation)
                              # 1e-5 default is appropriate if dist_mat is in meters
                              gamma_true = 0, # c(0,0)
                              single_radius) {
  
  if(single_radius == TRUE){
    
    radius_true <- (max_radius - min_radius)/2
    
  }else if(single_radius == FALSE){
    n_ind <- length(receiver_locs)
    w <- matrix(NA,
                nrow = n_ind,
                ncol = 1)
    #w[,1] <- 1
    w[,1] <- rnorm(n = n_ind, 
                   mean = 0, 
                   sd = 1)
    
    receiver_dist_mat <- sf::st_distance(receiver_locs) %>%
      data.frame() %>%
      units::drop_units()
    receiver_dist_mat <- receiver_dist_mat/1000
    
    spatial_cov <- (sigma2_phi_true*exp(-rho_phi_true*receiver_dist_mat))
    
    #phi_true <- rmnorm(n = 1, mean = 0, varcov = spatial_cov)
    mu <- rep(0, nrow(spatial_cov))
    phi_true <- mvtnorm::rmvnorm(n = 1,
                                 mean = mu,
                                 sigma = as.matrix(spatial_cov)) %>% as.vector()
    
    # psi_i_star = ln(delta_i_star / (m - delta_i_star)) = w_i%*%gamma_true + phi_true_i
    psi_star_true <- w%*%gamma_true + phi_true
    delta_star_true <- (exp(psi_star_true)*max_radius)/(1 + exp(psi_star_true)) #ensures that delta_star_true is in [0,m]
    radius_true <- delta_star_true
    df <- data.frame(cbind(radius_true, psi_star_true, w))
    colnames(df) <- c("radius_true", "psi_star_true", "w")
    return(df)
  }
}


###############################################################
# True Exposure
###############################################################
# function to compute spherical spatial correlation structure 
# fxn computes spatial correlation in each radius increment, assuming < corr with > distance
# at dist > true_radius, correlation is zero
compute_spatial_correlation <- function(true_radius, 
                                        r_increment){
  
  phi <- 1/true_radius # controls the range of spatial correlation
  
  # Initialize an empty vector to store spatial correlations
  spatial_correlation <- numeric(length = floor(true_radius / r_increment) + 1)
  
  # Compute spatial correlation at each increment of size r
  for (i in 1:length(spatial_correlation)) {
    r <- (i - 1) * r_increment
    if (r <= 1 / phi) { 
      spatial_correlation[i] <- 1 - 1.5 * phi * r + 0.5 * (phi * r)^3
    } else {
      spatial_correlation[i] <- 0
    }
  }
  return(spatial_correlation)
}


compute_true_exposure <- function(exposure_kernel,  # spherical, buffer_count, inv_dist_weight
                                  radius_true, # vector of true radii
                                  r_increment, # distance between radii of interest
                                  max_radius, # maximum radius of possible effect
                                  source_receiver_dists, # matrix of source/receiver pair distances. 
                                  n_receiver, 
                                  single_radius = FALSE) {
  ## compute things needed for all choices of exposure_kernel
  #source_receiver_dists <- source_receiver_dists %>% units::drop_units()
  radius_seq <- seq(0, max_radius, by = r_increment)
  n_lag <- length(radius_seq)
  
  ## Initialize empty matrixes to store values
  annuli_counts <- matrix(nrow = n_receiver, ncol = n_lag)
  
  # true_exposure: single true exposure value for each individual i
  true_exposure <- rep(NA, times = n_receiver)
  
  # annuli_exposure: exposure in each annulis, computed with appropriate kernel
  # concentric_exposure: total exposure from 0 out to r of interest
  # used later for model fitting
  annuli_exposure <- matrix(nrow = n_receiver, ncol = n_lag)
  concentric_exposure <- matrix(nrow = n_receiver, ncol = n_lag)
  
  # counts of sources within each annulus in radius_seq
  for(j in 1:n_lag){
    if (j == 1) {
      # For the first annulus, count sources within radius_seq[1]
      annuli_counts[, j] <- rowSums(source_receiver_dists <= radius_seq[j])
    } else {
      # For subsequent annuli, count sources within the annulus defined by radius_seq[j-1] and radius_seq[j]
      annuli_counts[, j] <- rowSums(source_receiver_dists <= radius_seq[j] & source_receiver_dists > radius_seq[j - 1])
    }
  }
  
  if(exposure_kernel == "spherical"){
    all_spatial_corr <- lapply(radius_true, function(x) {
      compute_spatial_correlation(x, 
                                  r_increment = r_increment)
    })
    
    # convert all_spatial_corr to a matrix of dimension n_receiver x n_lag
    padded_all_spatial_corr <- lapply(all_spatial_corr, function(x) {
      if (length(x) < n_lag) {
        c(x, rep(0, n_lag - length(x))) # Pad shorter vectors with zeros
      } else {
        x
      }})
    
    # Convert list of padded vectors into a matrix
    all_spatial_corr_matrix <- do.call(rbind, padded_all_spatial_corr)
    
    if(single_radius == TRUE){
      all_spatial_corr_matrix <- matrix(rep(all_spatial_corr_matrix, each = n_receiver), 
                                        nrow = n_receiver, byrow = FALSE)
    }
    # Scale spatial correlations, if wanted
    scaled_spatial_corr_matrix <- ifelse(all_spatial_corr_matrix > 0, 
                                         all_spatial_corr_matrix*1, # change to >1 if want to scale up
                                         0) %>% as.matrix()
    
    # true exposure for person i is: sum_(j < radius_true)(count of sources in radius_j * correlation_j) 
    for(i in 1:n_receiver){
      # true_exposure[i] computes the sum of the product of counts and weights for each individual (i)
      true_exposure[i] <- sum(annuli_counts[i, ]*scaled_spatial_corr_matrix[i,])
      # annuli_exposure[i, ] computes the product of counts and weights for each annulus for each individual (i)
      annuli_exposure[i,] <- as.vector(annuli_counts[i, ]*scaled_spatial_corr_matrix[i,])
      
      # concentric_exposure[i, j] computes the cumulative sum of the product of 
      # counts and weights up to each radius r_j for each individual (i)
      cum_sum <- 0
      for (j in 1:n_lag) {
        cum_sum <- cum_sum + annuli_counts[i, j] * scaled_spatial_corr_matrix[i, j]
        concentric_exposure[i, j] <- cum_sum
      }
    }
  }
  else if(exposure_kernel == "buffer_count"){
    annuli_exposure <- annuli_counts # for buffer_count, these are same
    
    for(j in 1:n_lag){
      concentric_exposure[,j] <- rowSums(source_receiver_dists <= radius_seq[j])
    }
    
    # true exposure for person i is: total count of sources within radius_true
    for(i in 1:n_receiver){
      if(single_radius == TRUE){
        true_exposure[i] <- sum(source_receiver_dists[i,] <= radius_true)
      }else{
        true_exposure[i] <- sum(source_receiver_dists[i,] <= radius_true[i])
      }
    }
    
  }else if(exposure_kernel == "inv_dist_weight"){
    for (j in 1:n_lag) {
      if (j == 1) {
        # For the first annulus, compute inverse distance squared for all sources within radius_seq[1]
        distances_within_radius <- source_receiver_dists[source_receiver_dists <= radius_seq[j]]
        if (length(distances_within_radius) > 0) {
          annuli_exposure[, j] <- sum(1 / distances_within_radius^2)
          concentric_exposure[, j] <- sum(1 / distances_within_radius^2)
        } else {
          annuli_exposure[, j] <- 0
          concentric_exposure[, j] <- 0
        }
      } else {
        # For subsequent annuli, compute inverse distance squared for sources within the annulus defined by radius_seq[j-1] and radius_seq[j]
        distances_within_radius_annuli <- source_receiver_dists[source_receiver_dists <= radius_seq[j] & source_receiver_dists > radius_seq[j - 1]]
        if (length(distances_within_radius_annuli) > 0) {
          annuli_exposure[, j] <- sum(1 / (distances_within_radius_annuli)^2)
        } else {
          annuli_exposure[, j] <- 0
        }
        
        distances_within_radius_concentric <- source_receiver_dists[source_receiver_dists <= radius_seq[j]]
        if (length(distances_within_radius_concentric) > 0){
          concentric_exposure[, j] <- sum(1 / (distances_within_radius_concentric)^2)
        } else{
          concentric_exposure[,j] <- 0
        }
      }
    }
    # true exposure for person i is: inverse distance squared truncated at radius_true
    
    for (i in 1:n_receiver) {
      if(single_radius == TRUE){
        distances_within_radius <- source_receiver_dists[i, source_receiver_dists[i, ] <= radius_true]
      }else{
        # Find distances within the radius_true for individual i
        distances_within_radius <- source_receiver_dists[i, source_receiver_dists[i, ] <= radius_true[i]]
      }
      # Calculate inverse distance squared for each source within radius_true
      true_exposure[i] <- sum(1 / distances_within_radius^2)
    }
  }
  # Return a named list with all computed values
  return(list(
    exposure_kernel = exposure_kernel,
    annuli_counts = annuli_counts,
    true_exposure = true_exposure,
    annuli_exposure = annuli_exposure,
    concentric_exposure = concentric_exposure
  ))
}

## Run true exposure function
## Single True Radius
# spherical_corr_exp_single_rtrue <- compute_true_exposure(exposure_kernel = "spherical",  # spherical, buffer_count, inv_dist_weight
#                                                          radius_true = true_radii, # vector of true radii
#                                                          r_increment = r_increment, # distance between radii of interest
#                                                          max_radius = max_radius, # maximum radius of possible effect
#                                                          source_receiver_dists = source_receiver_dists, # matrix of source/receiver pair distances.
#                                                          n_receiver = n_receiver, 
#                                                          single_radius = TRUE)
# annuli_counts_sphere <- spherical_corr_exp_single_rtrue[["annuli_counts"]]
# true_exposure_sphere <- spherical_corr_exp_single_rtrue[["true_exposure"]]
# annuli_exposure_sphere <- spherical_corr_exp_single_rtrue[["annuli_exposure"]]
# concentric_exposure_sphere <- spherical_corr_exp_single_rtrue[["concentric_exposure"]]







