
# ==============================================================================
# EpiBuffer Output Helper Functions: Summarize Output ----
# PURPOSE: 
#   Helper functions to summarize outputs from EpiBuffer models
#     calculate_mode
#     compute_max_exp
#     compute_exposure
#     recover_true_eta
#     recover_true_theta
#     get_posterior_samples_radius
#     get_posterior_samples_theta
#     get_posterior_samples_othervar
#     compute_posterior_summary
#     get_summary_by_cluster
# DEPENDENCIES: 
#   Standard packages: dplyr, tidyr, HDInterval
# ==============================================================================

library(dplyr)
library(tidyr)
library(HDInterval)
# -----------------------------------------------------------------------------#
# FUNCTION: calculate_mode ----
# PURPOSE: 
#   Compute the mode of some data
# INPUT:
#   x: a vector
# OUTPUT:
#   Numeric vector, mode.
# -----------------------------------------------------------------------------#
calculate_mode <- function(x) {
  ux <- unique(x)
  ux[which.max(tabulate(match(x, ux)))]
}
# -----------------------------------------------------------------------------#

# -----------------------------------------------------------------------------#
# FUNCTION: compute_max_exp ----
# PURPOSE: 
#   Compute the maximum exposure given the maximum radius. This value serves as 
#   a necessary scaling factor used in EpiBuffer models.
# INPUT: 
#   b_radius:        Integer, maximum radius.
#   exposure_dists:  (n_ind_unique x m) matrix, pairwise distances between each 
#                    location and each exposure source.
#   v:               (n_ind x n_ind_unique) matrix, indicator matrix for locations 
#                    of the n_ind individuals.
# OUTPUT:
#   Numeric scalar, the maximum possible exposure.
# -----------------------------------------------------------------------------#

compute_max_exp <- function(b_radius, 
                            exposure_dists, 
                            v){
  # Validate inputs
  if (!is.numeric(b_radius) || length(b_radius) != 1) {
    stop("b_radius must be a single numeric value.")
  }
  if (!is.matrix(exposure_dists) || !is.matrix(v)) {
    stop("exposure_dists and v must be matrices.")
  }
  
  # v%*%exposure_dists = (n_ind x n_ind_unique)(n_ind_unique x m) = (n_ind x m)
  v_exposure_dists <- (v%*%exposure_dists) # (n_ind x m)
  n_ind <- nrow(v_exposure_dists)
  m <- ncol(exposure_dists) # number of exposure sources
  
  # maximum possible exposure - i.e. max count of facilities in max radius
  max_radius_mat <- matrix(b_radius, nrow = n_ind, ncol = m)
  max_exp_vec <- rowSums(v_exposure_dists < max_radius_mat)
  max_exp <- max(max_exp_vec)
  return(max_exp)
}
# -----------------------------------------------------------------------------#

# -----------------------------------------------------------------------------#
# FUNCTION: compute_exposure ----
# PURPOSE:
#   Compute exposure for a provided vector of radius values.
# INPUT:
#   exposure_definition_indicator: Integer indicator (0, 1, 2), specifying exposure type:
#                                  0: Cumulative counts.
#                                  1: Spherical correlation.
#                                  2: Binary exposure.
#   radius_max:       Numeric, maximum possible radius.
#   exposure_dists: (n_ind_unique x m) matrix, pairwise distances between each 
#                   unique location and each exposure source.
#   v:              (n_ind x n_ind_unique) matrix, indicator matrix for locations 
#                   of the n_ind individuals.
#   radius_vec:     (1 x n_ind) vector, radius for each individual.
# DEPENDENCIES:
#   compute_max_exp()
# OUTPUT:
#   Numeric vector of exposure value for each individual.
# -----------------------------------------------------------------------------#
compute_exposure <- function(exposure_definition_indicator, 
                             div_m_max = FALSE,
                             m_max = NULL,
                             radius_max = NULL, 
                             exposure_dists, 
                             v, 
                             radius_vec
){
  
  # Initialize variables
  # m <- ncol(exposure_dists) # number of exposure sources
  
  # v_exposure_dists: distance between unique individuals and exposure points
  v_exposure_dists <- (v%*%exposure_dists) # (n_ind x m)
  n_ind <- nrow(v_exposure_dists) # number of individuals
  
  # 1. determine maximum possible exposure 
  # max_exp <- compute_max_exp(radius_max = radius_max, 
  #                            exposure_dists = exposure_dists, 
  #                            v = v)
  
  # 2. compute exposure
  if(exposure_definition_indicator == 0){ # "cumulative_count"
    exposure <- rowSums(v_exposure_dists < radius_vec) 
  }
  # if(exposure_definition_indicator == 1){ # "spherical"
  #   # radius is the distance over which correlation is nonzero
  #   spherical_correlation <- ifelse(
  #     # Self-correlation (fitted radius is 0; individual and exposure source co-located)
  #     radius_vec == 0 & v_exposure_dists == 0, 1,  
  #     ifelse(
  #       # No correlation when radius_vec = 0 (and individual and exposure source not co-located): 
  #       # this means that the spatial effect does not extend beyond the point location. 
  #       # i.e. each location is essentially independent of any other.
  #       radius_vec == 0, 0,  
  #       # Otherwise, compute spherical correlation
  #       (1 - 1.5 * (v_exposure_dists / radius_vec) + 0.5 * (v_exposure_dists / radius_vec)^3)
  #     )
  #   )
  if(exposure_definition_indicator == 1){ # "spherical"
    # radius is the distance over which correlation is nonzero
    spherical_correlation <- (1 - 
                                1.5 * (v_exposure_dists / radius_vec) + 
                                0.5 * (v_exposure_dists / radius_vec)^3)
    
    # Apply mask: Set spatial correlation to 0 where distance exceeds the radius
    mask <- v_exposure_dists < radius_vec
    spherical_correlation[!mask] <- 0 
    exposure <- rowSums(spherical_correlation) #/ max_exp
  }
  if(exposure_definition_indicator == 2){ # "binary"
    exposure <- apply(v_exposure_dists < radius_vec, 1, max)
    # exposure <- rowMaxs(matrix(as.numeric(v_exposure_dists < radius_vec),
    #                            nrow = n_ind,
    #                            ncol = m))
  }
  if(div_m_max == TRUE){
    exposure <- exposure / m_max
  }
  return(exposure)
}
# -----------------------------------------------------------------------------#


# -----------------------------------------------------------------------------#
# FUNCTION: recover_true_eta ----
# PURPOSE:
#   Convert fitted eta to eta on original scaling. 
# INPUT:
#   etas_fitted:  vector, fitted etas returned from EpiBuffer function
#   m_max:        Numeric, maximum possible exposure
#   radius_range: double, minimum and maximum possible radius values
# OUTPUT:
#   Numeric vector of unscaled etas.
# -----------------------------------------------------------------------------#
recover_true_eta <- function(etas_fitted, 
                             m_max, 
                             radius_range){
  a <- radius_range[1]
  b <- radius_range[2]
  p_d <- nrow(etas_fitted) - 1
  
  if(p_d > 2){ 
    stop("Function does not support p_d > 2. Please ensure p_d <= 2.")
  }
  etas_true <- matrix(NA, 
                      nrow = nrow(etas_fitted), # p_d
                      ncol = ncol(etas_fitted)) # mcmc_samples
  if(p_d == 0){
    
    etas_true[1,] <- (1/m_max)*etas_fitted[1,]
    
  }else if(p_d == 1){
    
    etas_true[1,] <- (1/m_max)*(etas_fitted[1,] -
                                  (a/(b - a))*etas_fitted[2,])
    
    etas_true[2,] <- (1/m_max)*((1/(b - a))*etas_fitted[2,])
    
  }else if(p_d == 2){
    
    etas_true[1,] <- (1/m_max)*(etas_fitted[1,] -
                                  (a/(b - a))*etas_fitted[2,] + 
                                  (a^2/(b - a)^2)*etas_fitted[3,]
    )
    
    etas_true[2,] <- (1/m_max)*((1/(b - a))*etas_fitted[2,] - 
                                  (2*a)/(b-a)^2*etas_fitted[3,]
    )
    
    etas_true[3,] <- (1/m_max)*(1/(b-a)^2*etas_fitted[3,])
    
  }
  return(as.matrix(etas_true))
}

# -----------------------------------------------------------------------------#
# FUNCTION: recover_true_theta ----
# PURPOSE:
#   Convert fitted theta to theta on original scaling. 
# INPUT:
#   etas_fitted:  vector, fitted etas returned from EpiBuffer function
#   m_max:        Numeric, maximum possible exposure
#   radius_range: double, minimum and maximum possible radius values
# OUTPUT:
#   Numeric vector of unscaled thetas.
# -----------------------------------------------------------------------------#
recover_true_theta <- function(thetas_fitted, 
                               m_max){
  thetas_true <- thetas_fitted / m_max
  return(as.data.frame(thetas_true))
}

# -----------------------------------------------------------------------------#
# FUNCTION: get_posterior_samples_radius ----
# PURPOSE:
#   Remove burn in and thinnging from radius samples from EpiBuffer by:
#   - Applying burn-in and thinning factors.
# INPUT:
#   results_radius: Matrix, posterior radius samples from EpiBuffer 
#                   Rows = outcome units. Columns = MCMC iterations.
#   burn_in:        Numeric, number of burn in iterations to discard.
#   thin:           Numeric, thinning factor to apply to mcmc samples.
# DEPENDENCIES: 
#   calculate_mode()
#   dplyr, tidyr
# OUTPUT:
#   Dataframe of posterior samples after burnin and thinning removed
# -----------------------------------------------------------------------------#
get_posterior_samples_radius <- function(results_radius, 
                                         burn_in, 
                                         thin){
  # Validate inputs
  if (!is.matrix(results_radius)) {
    stop("results_radius must be a matrix with MCMC iterations as rows and individuals as columns.")
  }
  if (!is.numeric(burn_in) || burn_in < 0) {
    stop("burn_in must be a non-negative numeric value.")
  }
  if (!is.numeric(thin) || thin <= 0) {
    stop("thin must be a positive numeric value.")
  }
  
  # Reorganize radius df: Rows = MCMC iterations; columns = outcome units.
  if(ncol(results_radius) > 1){ #SpatialBuffer
    radius_df <- data.frame(t(results_radius)) 
  }else if(ncol(results_radius) == 1){ #SingleBuffer
    radius_df <- data.frame(results_radius)
    colnames(radius_df) <- c("radius")
  }
  
  radius_df$mcmc_iteration <- seq(1, nrow(radius_df))
  mcmc_samples <- max(radius_df$mcmc_iteration)
  keep_set <- seq((burn_in + 1), mcmc_samples, thin)
  radius_df <- radius_df[keep_set,] 
  
  return(radius_df)
}

# -----------------------------------------------------------------------------#
# FUNCTION: get_posterior_samples_theta ----
# PURPOSE:
#   Summarizes the posterior distribution of theta samples from EpiBuffer by:
#   - unscaling the thetas
#   - Applying burn-in and thinning factors.
# INPUT:
#   results_theta: Matrix, posterior theta samples from EpiBuffer 
#                   Rows = outcome units. Columns = MCMC iterations.
#   b_radius:       Numeric, maximum possible radius.
#   exposure_dists: (n_ind_unique x m) matrix, pairwise distances between each 
#                   unique location and each exposure source.
#   v:              (n_ind x n_ind_unique) matrix, indicator matrix for locations 
#                   of the n_ind individuals.
#   burn_in:        Numeric, number of burn in iterations to discard.
#   thin:           Numeric, thinning factor to apply to mcmc samples.
# DEPENDENCIES: 
#   calculate_mode()
#   dplyr, tidyr
# OUTPUT:
#   Dataframe of UNSCALED posterior samples after burnin and thinning removed
# -----------------------------------------------------------------------------#
get_posterior_samples_theta <- function(results_theta, 
                                        m_max,
                                        burn_in, 
                                        thin){
  # Reorganize radius df: Rows = MCMC iterations; columns = outcome units.
  if(nrow(results_theta) > 1){ #SpatialBuffer
    theta_df <- data.frame(t(results_theta)) 
  }else if(nrow(results_theta) == 1){ #SingleBuffer
    theta_df <- data.frame(t(results_theta))
    colnames(theta_df) <- c("theta")
  }
  
  # unscale thetas
  theta_df <- recover_true_theta(theta_df, m_max = m_max)
  
  theta_df$mcmc_iteration <- seq(1, nrow(theta_df))
  mcmc_samples <- max(theta_df$mcmc_iteration)
  
  keep_set <- seq((burn_in + 1), mcmc_samples, thin)
  theta_df <- theta_df[keep_set, ]
  return(theta_df)
}

# -----------------------------------------------------------------------------#
# FUNCTION: get_posterior_samples_othervar ----
# PURPOSE:
#   Summarizes the posterior distribution of beta, eta, gamma, rho_phi samples from EpiBuffer by:
#   - Applying burn-in and thinning factors.
#   - Unscale the etas
# INPUT:
#   results:        Matrix, posterior samples from EpiBuffer 
#                   Rows = outcome units. Columns = MCMC iterations.
#   radius_range:   radius_lower and radius_upper used to fit results
#   burn_in:        Numeric, number of burn in iterations to discard.
#   thin:           Numeric, thinning factor to apply to mcmc samples.
# DEPENDENCIES: 
#   calculate_mode()
#   dplyr, tidyr
# OUTPUT:
#   Dataframe of posterior samples after burnin and thinning removed
# -----------------------------------------------------------------------------#
# compute posterior summaries for beta, eta, gamma, rho_phi
get_posterior_samples_othervar <- function(results, 
                                           model_input,
                                           exposure_indicator, 
                                           burn_in, 
                                           thin, 
                                           radius_range){
  beta_df <- data.frame(t(results$beta))
  colnames(beta_df) <- paste0("beta", (seq(1:ncol(beta_df))-1))
  
  # return the etas both as they come from SpatialBuffer and unscaled
  eta_unscaled <- recover_true_eta(etas_fitted = results$eta, 
                                   m_max = results$exposure_scale, 
                                   radius_range = radius_range)
  
  eta_unscaled_df <- data.frame(t(eta_unscaled))
  colnames(eta_unscaled_df) <- paste0("eta.unscaled", (seq(1:ncol(eta_unscaled_df))-1))
  
  eta_df <- data.frame(t(results$eta))
  colnames(eta_df) <- paste0("eta.fitted", (seq(1:ncol(eta_df))-1))
  
  # exp*theta
  # Reorganize radius df: Rows = MCMC iterations; columns = outcome units.
  if(ncol(results$radius) > 1){ #SpatialBuffer
    radius_df <- data.frame(t(results$radius)) 
  }else if(ncol(results$radius) == 1){ #SingleBuffer
    radius_df <- data.frame(results$radius)
    colnames(radius_df) <- c("radius")
  }
  
  radius_df$mcmc_iteration <- seq(1, nrow(radius_df))
  mcmc_samples <- max(radius_df$mcmc_iteration)
  keep_set <- seq((burn_in + 1), mcmc_samples, thin)
  radius_df <- radius_df[keep_set,] 
  
  # Reorganize radius df: Rows = MCMC iterations; columns = outcome units.
  if(nrow(results$theta) > 1){ #SpatialBuffer
    theta_df <- data.frame(t(results$theta)) 
  }else if(nrow(results$theta) == 1){ #SingleBuffer
    theta_df <- data.frame(t(results$theta))
    colnames(theta_df) <- c("theta")
  }
  
  # unscale thetas
  theta_df <- recover_true_theta(theta_df, m_max = results$exposure_scale) %>% data.frame()
  theta_df <- theta_df[keep_set, , drop = FALSE] %>% as.matrix()
  
  # compute exposure for each individual (on each mcmc iteration)
  radius_df <- radius_df %>% dplyr::select(-mcmc_iteration)
  exposure <- apply(radius_df[1:nrow(radius_df), , drop = FALSE], 1, function(radius_row) {
    compute_exposure(
      exposure_definition_indicator = exposure_indicator, 
      div_m_max = FALSE,
      exposure_dists = model_input$exposure_dists, 
      v = model_input$v, 
      radius_vec = radius_row
    )
  }) # rows = individuals, columns = mcmc iterations
  exposure <- t(exposure) # rows = mcmc iterations, columns = individuals
  
  if(ncol(theta_df) == 1){ # 1 value per mcmc iteration
    # multpily theta vector with each row 
    exposure_times_theta <- exposure * matrix(theta_df, 
                                              nrow = nrow(exposure), 
                                              ncol = ncol(exposure), 
                                              byrow = FALSE)
  }else if(ncol(theta_df) > 1){
    exposure_times_theta <- exposure * theta_df
  }
  
  
  if(!is.null(results$gamma)){
    gamma_df <- data.frame(t(results$gamma))
    colnames(gamma_df) <- paste0("gamma", (seq(1:ncol(gamma_df))-1))
  }
  
  if(!is.null(results$rho_phi)){
    rho_phi_df <- data.frame(results$rho_phi)
    colnames(rho_phi_df) <- paste0("rhophi", (seq(1:ncol(rho_phi_df))-1))
  }
  
  if(!is.null(results$gamma)){
    allvar_df <- cbind(beta_df, eta_df, eta_unscaled_df, gamma_df, rho_phi_df)
  }else{
    allvar_df <- cbind(beta_df, eta_df, eta_unscaled_df)
  }
  
  allvar_df$mcmc_iteration <- seq(1, nrow(allvar_df))
  allvar_df <- allvar_df[keep_set, ] 

  return(list(allvar_thinned_samples = allvar_df, 
              exposure_thinned_samples = exposure,
              exp_theta_thinned_samples = exposure_times_theta))
}

# -----------------------------------------------------------------------------#
# FUNCTION: compute_posterior_summary ----
# PURPOSE:
#   Summarizes the posterior distribution of input data
#   - Posterior mean, HDI lower and upper 95, CI lower and upper 95
#   - If exponentiate = TRUE: take exp() of posterior values before computing 
#                             mean and intervals
# INPUT:
#   thinned_samples: Matrix, posterior samples after burn in and thinning removed 
#                   Rows = MCMC iterations. Columns = MCMC outcome units.
# DEPENDENCIES: 
#   dplyr, tidyr, HDInterval
# OUTPUT:
#   Dataframe of poster.mean, hdi.lower95, hdi.upper95, ci.lower95, ci.upper95
# -----------------------------------------------------------------------------#
compute_posterior_summary <- function(thinned_samples, 
                                      exponentiate = FALSE){
  if(exponentiate == TRUE){
    summary_df <- thinned_samples %>% 
      dplyr::select(-mcmc_iteration) %>%
      mutate(across(everything(), exp)) %>% # exponentiate before taking means and intervals
      dplyr::summarise(across(everything(), list( # apply to each column (individual)
        posterior.median = ~median(.),
        posterior.mean = ~mean(.),
        hdi.lower95 = ~hdi(., credMass = 0.95)[["lower"]],
        hdi.upper95 = ~hdi(., credMass = 0.95)[["upper"]],
        ci.lower95 = ~quantile(., 0.025),
        ci.upper95 = ~quantile(., 0.975)
      ))) %>%
      pivot_longer(cols = everything(), names_to = c("cluster", ".value"), names_sep = "_")
  }else if(exponentiate == FALSE){
    summary_df <- thinned_samples %>%
      dplyr::select(-mcmc_iteration) %>%
      dplyr::summarise(across(everything(), list( # apply to each column (individual)
        posterior.median = ~median(.),
        posterior.mean = ~mean(.),
        hdi.lower95 = ~hdi(., credMass = 0.95)[["lower"]],
        hdi.upper95 = ~hdi(., credMass = 0.95)[["upper"]],
        ci.lower95 = ~quantile(., 0.025),
        ci.upper95 = ~quantile(., 0.975)
      ))) %>%
      pivot_longer(cols = everything(), names_to = c("cluster", ".value"), names_sep = "_")
  }
  return(summary_df)
  
}

# -----------------------------------------------------------------------------#
# FUNCTION: get_summary_by_cluster ----
# PURPOSE:
#   Summarizes the posterior distribution of input data
#   - Posterior mean, HDI lower and upper 95, CI lower and upper 95
#   - If exponentiate = TRUE: take exp() of posterior values before computing 
#                             mean and intervals
# INPUT:
#   thinned_samples: Matrix, posterior samples after burn in and thinning removed 
#                   Rows = MCMC iterations. Columns = MCMC outcome units.
# DEPENDENCIES: 
#   dplyr, tidyr, HDInterval
# OUTPUT:
#   Dataframe of poster.mean, hdi.lower95, hdi.upper95, ci.lower95, ci.upper95
# -----------------------------------------------------------------------------#
# Reshape data to long format and save one observation per cluster
get_summary_by_cluster <- function(model_name, 
                                   all_results_summary, 
                                   exposure_indicator, 
                                   full_data, 
                                   exponentiate_theta = FALSE) {
  print(model_name)
  n_ind <- nrow(full_data)
  
  if(model_name %in% c("fixed", "single")) {
    radius <- compute_posterior_summary(all_results_summary[[model_name]]$radius_thinned_samples, 
                                        exponentiate = FALSE) %>%
      slice(rep(1, n_ind)) 
    
    theta <- compute_posterior_summary(all_results_summary[[model_name]]$theta_thinned_samples, 
                                      exponentiate = exponentiate_theta) %>%
      slice(rep(1, n_ind)) 
    
  } else {
    radius <-  compute_posterior_summary(all_results_summary[[model_name]]$radius_thinned_samples, 
                                         exponentiate = FALSE)
    theta <- compute_posterior_summary(all_results_summary[[model_name]]$theta_thinned_samples, 
                                       exponentiate = exponentiate_theta) 
  }

  exptheta_all <- data.frame(all_results_summary[[model_name]]$exp_theta_thinned)
  exptheta_all$mcmc_iteration <- rownames(exptheta_all)
  exptheta <- compute_posterior_summary(exptheta_all)
  
  exptheta_post_summary <- exptheta %>%
    mutate(cluster = str_extract(cluster, "X\\D*(\\d{3})") %>% str_remove_all("X\\D*")) %>%
    mutate(cluster = as.numeric(cluster)) %>%
    distinct(cluster, .keep_all = TRUE) %>%
    rename_with(~ paste0(.x, ".exptheta"), -cluster)
  
  radius_post_summary_cluster <- radius %>%
    mutate(cluster = as.numeric(full_data$v001)) %>%
    #add_count(across(cluster), name = "cluster_count") %>%
    distinct(across(everything()), .keep_all = TRUE) %>%
    rename_with(~ paste0(.x, ".radius"), -cluster)
  
  theta_post_summary_cluster <- theta %>%
    mutate(cluster = as.numeric(full_data$v001)) %>%
    #add_count(across(cluster), name = "cluster_count") %>%
    distinct(across(everything()), .keep_all = TRUE) %>%
    rename_with(~ paste0(.x, ".theta"), -cluster) 
  
  beta_post_summary <- compute_posterior_summary(
    all_results_summary[[model_name]]$othervar_thinned_samples %>% dplyr::select(starts_with("beta"), mcmc_iteration), 
    exponentiate = TRUE) %>%
    dplyr::mutate(parameter = cluster, 
                  cluster = "global", 
                  cluster_id_seq = 0, 
                  exptheta.hdi.NULL = NA)
  
  if(model_name %in% c("spatial0", "spatial1")){
    gamma_post_summary <- compute_posterior_summary(
      all_results_summary[[model_name]]$othervar_thinned_samples %>% dplyr::select(starts_with("gamma"), mcmc_iteration), 
      exponentiate = FALSE)  %>%
      dplyr::mutate(parameter = cluster, 
                    cluster = "global", 
                    cluster_id_seq = 0, 
                    exptheta.hdi.NULL = NA) 
    
  }
  
  cluster_summary <- full_join(radius_post_summary_cluster, 
                               theta_post_summary_cluster, 
                               by = "cluster") %>%
    full_join(exptheta_post_summary, by = "cluster") %>%
    mutate(cluster_id_seq = row_number())
  
  # Add indicator of exptheta posterior interval containing NULL value (0)
  cluster_summary <- cluster_summary %>%
    mutate(
      exptheta.hdi.NULL = if_else(
        hdi.lower95.exptheta <= 0 & hdi.upper95.exptheta >= 0,
        1L, 0L
      )
    )
  
  cluster_summary_long <- cluster_summary %>%
    pivot_longer(cols = -c(cluster, cluster_id_seq, exptheta.hdi.NULL), 
                 names_to = c(".value", "parameter"),
                 names_pattern = "(posterior\\.mean|posterior\\.median|hdi.lower95|hdi.upper95|ci.lower95|ci.upper95)\\.(radius|theta|exptheta)")
  
  col_order <- colnames(cluster_summary_long)
  
  beta_post_summary <- beta_post_summary %>% 
    dplyr::select(all_of(col_order)) # same col order 
  
  if(model_name %in% c("fixed", "single")){ # no gamma parameter
    cluster_summary_long <- rbind(cluster_summary_long, beta_post_summary)
  }else if(model_name %in% c("spatial0", "spatial1")){
    gamma_post_summary <- gamma_post_summary %>% 
      dplyr::select(all_of(col_order)) # same col order 
    cluster_summary_long <- rbind(cluster_summary_long, beta_post_summary, gamma_post_summary)
    
  }
  
  return(list(cluster_summary_long = cluster_summary_long, 
              cluster_summary = cluster_summary))
}






