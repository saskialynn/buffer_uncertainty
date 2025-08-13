
# EpiBuffer Output Helper Functions: Calculate MCMC Diagnostics ----
# PURPOSE: 
#   Helper functions to calculate MCMC diagnostics from outputs of EpiBuffer models
# DEPENDENCIES: 
#   code package
library(coda)

# -----------------------------------------------------------------------------#
# FUNCTION: mcmc_diagnostics_singlebuffer
# PURPOSE: 
#     Compute MCMC diagnostics (effective sample size, Geweke diagnostic) 
#     for the output of EpiBuffer::SingleBuffer.
# INPUTS:
#   results: List, output from EpiBuffer::SingleBuffer 
#   burn_in: Number of initial MCMC samples to discard.
#   thin: Thinning factor for MCMC samples.
#
# Outputs:
#   List, containing:
#     - n_eff: Effective sample size for each parameter.
#     - geweke: Geweke diagnostic z-scores for each parameter.
#     - n_eff_min: Minimum effective sample size across all parameters.
#     - geweke_range: Range of Geweke diagnostic z-scores.
#     - geweke_count_large: Number of parameters with large Geweke z-scores.
# -----------------------------------------------------------------------------#
mcmc_diagnostics_singlebuffer <- function(results, 
                                          burn_in, 
                                          thin){
  # Burnin and thinning
  keep_set <- seq(from = (burn_in + 1), to = ncol(results$beta), by = thin)
  
  all <- rbind(
    results$beta[ ,keep_set], # beta: 5 x mcmc
    results$radius[keep_set], # radius: 1 x mcmc
    results$theta[keep_set])  # theta: 1 x mcmc
  
  all <- t(all)
  
  # Compute diagnostics
  n_eff <- rep(NA, times = ncol(all))
  geweke <- rep(NA, times = ncol(all))
  
  for(j in 1:ncol(all)){
    n_eff[j] <- coda::effectiveSize(all[,j])
    geweke[j] <- coda::geweke.diag(all[,j])[[1]]
  }
  
  n_eff_min <- min(n_eff, na.rm = TRUE)
  n_eff_median <- median(n_eff, na.rm = TRUE)
  geweke_range <- range(geweke, na.rm = TRUE)
  geweke_count_large <- sum(abs(geweke) > qnorm(1.00 - (0.05/ncol(all))/2))
  
  diagnostics <- list(n_eff = n_eff, 
                      geweke = geweke, 
                      n_eff_min = n_eff_min, 
                      n_eff_median = n_eff_median,
                      geweke_range = geweke_range, 
                      geweke_count_large = geweke_count_large)
  return(diagnostics)
  
}
# -----------------------------------------------------------------------------#

# -----------------------------------------------------------------------------#
# FUNCTION: mcmc_diagnostics_spatialbuffer
# PURPOSE: 
#     Compute MCMC diagnostics (effective sample size, Geweke diagnostic) 
#     for the output of EpiBuffer::SpatialBuffers.
# INPUTS:
#   results: List, output from EpiBuffer::SpatialBuffers 
#   burn_in: Number of initial MCMC samples to discard.
#   thin: Thinning factor for MCMC samples.
#
# Outputs:
#   List, containing:
#     - n_eff_min: Minimum effective sample size across all parameters.
#     - n_eff_median: Median effective sample size across all parameters.
#     - geweke_range: Range of Geweke diagnostic z-scores.
#     - geweke_count_large: Number of parameters with large Geweke z-scores.
#     - diagnostics_df: Data frame of diagnostics for each parameter.
# -----------------------------------------------------------------------------#

mcmc_diagnostics_spatialbuffer <- function(results, 
                                           burn_in, 
                                           thin){
  # Burn-in and thinning
  keep_set <- seq(from = (burn_in + 1), to = ncol(results$beta), by = thin)
  
  # Create data frame of all variables to compute diagnostics on
  # stack variables so columns are mcmc samples
  all <- rbind(
    results$beta[ ,keep_set],  # beta: 5 x mcmc
    results$gamma[,keep_set],  # gamma: 4 x mcmc
    results$rho_phi[keep_set], # rho_phi: mcmc x 1
    results$radius[,keep_set], # radius: n_ind x mcmc
    results$theta[,keep_set]   # theta: n_ind x mcmc
  )
  
  all <- t(all) # columns are parameters, rows are mcmc samples (thinned)
  
  # Dynamically name the columns based on the size of each parameter
  beta_names <- paste0("beta", 1:nrow(results$beta))
  gamma_names <- paste0("gamma", 1:nrow(results$gamma))
  rho_phi_name <- "rho_phi"
  radius_names <- paste0("radius", 1:nrow(results$radius))
  theta_names <- paste0("theta", 1:nrow(results$theta))
  
  colnames(all) <- c(beta_names, gamma_names, rho_phi_name, radius_names, theta_names)
  
  # Compute diagnostics
  n_eff <- rep(NA, times = ncol(all))
  geweke <- rep(NA, times = ncol(all))
  
  for(j in 1:ncol(all)){ # compute for each column of all (each parameter)
    
    n_eff[j] <- coda::effectiveSize(all[,j])
    geweke[j] <- coda::geweke.diag(all[,j])[[1]]
    
  }
  
  n_eff_min <- min(n_eff, na.rm = TRUE)
  n_eff_median <- median(n_eff, na.rm = TRUE)
  geweke_range <- range(geweke, na.rm = TRUE)
  geweke_count_large_vector <- (abs(geweke) > qnorm(1.00 - (0.05/ncol(all))/2))
  geweke_count_large <- sum(abs(geweke) > qnorm(1.00 - (0.05/ncol(all))/2))
  
  # Create a dataframe with n_eff, geweke, and unusually large z score flag
  diagnostics_df <- data.frame(
    parameter = colnames(all),
    n_eff = n_eff,
    geweke = geweke,
    geweke_large_z = geweke_count_large_vector
  )
  
  diagnostics <- list(n_eff_min = n_eff_min, 
                      n_eff_median = n_eff_median,
                      geweke_range = geweke_range, 
                      geweke_count_large = geweke_count_large, 
                      diagnostics_df = diagnostics_df)
  return(diagnostics)
  
}



# par(mfrow = c(1,2))
# hist(n_eff)
# hist(geweke) # histogram of z-scores from the geweke test
# # you don't want to see really large values of the z-score
# 
# # check the "bad" geweke values
# abs(geweke) > qnorm(1.00 - (0.05/ncol(all))/2)
# betas <- results$beta
# hist(betas[3, keep_set])
# plot(betas[3,keep_set], type = "l")
# 
# hist(results$radius[keep_set])
# plot(results$radius[keep_set], type = "l")
# 
# hist(results$theta_keep[keep_set])
# plot(results$theta_keep[keep_set], type = "l")


