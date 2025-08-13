
# package dependencies
library(tidyr)
library(ggplot2)
library(dplyr)
library(mnormt)
library(gridExtra)
library(HDInterval)

# custom function dependencies
# only needed if you want to check recover_true_eta() 
# source(file.path(analysis_dir, "EpiBuffer_resultssummary_fxns.R"))

# -----------------------------------------------------------------------------#
# FUNCTION: sim_data_function ----
# PURPOSE:
#   Generate simulated data from a binomial distribution. 
# INPUT:
#   Global Settings ------------------------------------------------------------
#   sim_setting:        Numeric Indicator
#                         0: Null association (theta = 0)
#                         1: single radius, single theta
#                         2: varying radii, single theta
#                         3: varying radii, varying theta
#   exposure_indicator: Numeric Indicator
#                         0 (counts) 
#                         1 (binary presence/absence)
#   max_radius:         Numeric; maximum possible radius
#                       Must be SAME VALUE used as max_radius for fitting data application
#                       units: SAME as data application (kilometers)
#   seed:               Numeric; set seed for reproducibility 

#   Input from REAL DATA ------------------------------------------------------
#   m_max:              Numeric; maximum possible exposure from the FULL data application
#   unique_dists:       Numeric Matrix, pair-wise distance matrix for all locations
#                       (n_ind_unique x n_ind_unique)
#                       units: SAME as data application (kilometers/1e6)
#   unique_ps_dists:    Numeric Matrix, pairwise cluster / facility distance matrix
#                       (n_ind_unique x facility_count) 
#                       units: SAME as data application (kilometers)

#   trials:             Numeric vector; trials in binomial distribution
#   x:                  Numeric matrix; covariate matrix
#   w:                  Numeric matrix; spatial covariate matrix
#   v:                  Indicator matrix; unique locations matrix 
#                       (n_ind x n_ind_unique)

#   TRUE PARAMETERS Input ------------------------------------------------------
#   (based on posterior samples from fitting on real data with same exposure_indicator and max_radius)
#   beta_true:          Numeric; coefficients on x matrix 
#   gamma_true:         Numeric; coefficients on w matrix
#   eta_true:           Numeric; coefficients on radius polynomial
#                       use SCALED etas DIRECTLY RETURNED by EpiBuffer Model
#                       fit using the SAME max_radius and m_max
#   rho_phi_true:       Numeric; spatial covariance parameter

#  Controlling Plotting ----------------------------------------------------------
#   save_plot:        TRUE / FALSE; option to save plots of simulated data
#                     Default: FALSE
#   descriptive_name: Character; descriptive name for saving plot
#                     Default: NULL
#   save_dir:         file.path; location to save plots if save_plot == TRUE
#                     Default: NULL

# OUTPUT:
#   list; simulated data, containing 
#       y, radius_true, theta_true_scaled, theta_true_unscaled, 
#       exposure_true_scaled, exposure_true_unscaled, probabilities
#   NOTE: theta_true is scaled by m_max 
#   NOTE: exposure_true is scaled by m_max
# -----------------------------------------------------------------------------#
sim_data_function <- function(exposure_indicator, 
                              unique_dists,     
                              unique_ps_dists, 
                              max_radius,       
                              trials,           
                              x,                
                              w,                
                              v,   
                              beta_true, 
                              gamma_true, 
                              eta_true_scaled, 
                              rho_phi_true, 
                              m_max, 
                              sim_setting, 
                              seed, 
                              descriptive_name = NULL, 
                              save_plot = FALSE,
                              save_dir = NULL){     
  
  ################
  # Global Settings
  ################
  n_ind <- nrow(x)
  n_unique <- ncol(v)
  
  spatial_cov <- exp(-rho_phi_true*unique_dists)
  
  phi_true <- mnormt::rmnorm(n = 1,
                             mean = 0.00, 
                             varcov = spatial_cov)
  
  if(sim_setting == 0){ # no effect (theta = 0)
    
    radius_trans_true <- rep(0.00, times = n_ind)
    theta_true_scaled <- rep(0.00, times = n_ind)
    
  }
  
  # True theta and radius (depends on sim setting)
  if(sim_setting == 1){ # single radius, single \theta
    
    radius_trans_true <- rep(gamma_true[1], times = n_ind) 
    theta_true_scaled <- rep(eta_true_scaled[1], times = n_ind)
    
  }
  
  if(sim_setting == 2){ # varying radii, single \theta
    
    radius_trans_true <- v%*%(w%*%gamma_true) + v%*%phi_true
    theta_true_scaled <- rep(eta_true_scaled[1], times = n_ind) # theta = eta0 (pd = 0 setting)
    
  }
  
  if(sim_setting == 3){ # varying radii, varying \theta
    
    radius_trans_true <- v%*%(w%*%gamma_true) + v%*%phi_true
    radius_true <- max_radius*pnorm(radius_trans_true)
    
    # theta is coefficient on the radius (not on radius_trans!)
    theta_true_scaled <- cbind(1, (radius_true/max_radius))%*%eta_true_scaled # pd = 1 setting
    # eta_true should also be SCALED by max_radius because we are multiply by scaled radius
    # (i.e. eta_true are values directly returned by Single/SpatialBuffer, fit using same max_radius)
    
    # QUICK TEST
    # eta_true_unscaled <- recover_true_eta(as.matrix(eta_true_scaled), m_max = m_max, radius_range = c(0, 20))
    # theta_true_unscaled <- cbind(1, radius_true)%*%eta_true_unscaled
    # table(theta_true_scaled/m_max - theta_true_unscaled < 1e-5) 
  }
  
  theta_true_unscaled <- theta_true_scaled / m_max
  
  radius_true <- as.vector(max_radius*pnorm(radius_trans_true))
  
  # True exposure
  exposure_true_unscaled <- rep(NA, times = n_ind)
  if(exposure_indicator == 0){ # counts
    v_exposure_dists <- (v%*%unique_ps_dists)
    exposure_true_unscaled <- rowSums(v_exposure_dists < radius_true) 
    exposure_true_scaled <- exposure_true_unscaled / m_max
    # for(j in 1:n_ind){
    #   exposure_true_temp[j] <- sum(unique_ps_dists[c(1:n_unique)[v[j,] == 1],] < radius_true[j])
    # }
  }
  if(exposure_indicator == 2){ # presence/absence
    # exposed if at least one facility is within distance radius_true
    for(j in 1:n_ind){ 
      exposure_true_unscaled[j] <- max(
        as.numeric(unique_ps_dists[c(1:n_unique)[v[j,] == 1],] <= radius_true[j])
      )
      exposure_true_scaled <- exposure_true_unscaled # m_max = 1
    }
  }
  
  ########
  # Outcome
  ########
  # Simulate outcome from Binomial Distribution
  # logit(p) = log(p / 1-p) = x*\beta + \theta*exposure
  logit_p <- x%*%beta_true + theta_true_scaled*exposure_true_scaled
  probs <- (1.00/(1.00 + exp(-logit_p)))
  y <- rbinom(n = n_ind,
              size = trials,
              p = probs)
  #hist((1.00/(1.00 + exp(-logit_p))))
  
  #################
  # Plotting (Optional)
  #################
  if(save_plot == TRUE){
    plot_radius <- ggplot(data.frame(radius_true = radius_true), aes(x = radius_true)) +
      geom_histogram(bins = 50, fill = "darkblue", alpha = 0.7) +
      labs(title = "Histogram of Radius", x = "Radius", y = "Frequency") +
      theme_minimal()
    
    plot_theta <- ggplot(data.frame(theta_true_unscaled = theta_true_unscaled), aes(x = theta_true_unscaled)) +
      geom_histogram(bins = 50, fill = "darkgreen", alpha = 0.7) +
      labs(title = "Histogram of Theta", x = "Theta", y = "Frequency") +
      theme_minimal()
    
    plot_prob <- ggplot(data.frame(prob = (1.00 / (1.00 + exp(-logit_p)))), aes(x = prob)) +
      geom_histogram(bins = 50, fill = "purple", alpha = 0.7) +
      labs(title = paste0("Histogram of Predicted Probabilities, (Count y=1: ", sum(y), ")"), 
           x = "Probability", y = "Frequency") +
      theme_minimal()
    
    combined_plot <- gridExtra::grid.arrange(
      plot_radius, 
      plot_theta, 
      plot_prob,
      ncol = 3, 
      top = paste0("Simulated Data, Setting", sim_setting, ", seed = ", seed)
    )
    
    today_date <- format(Sys.Date(), "%m%d%Y")
    ggsave(
      paste0(today_date, "simdata_setting", sim_setting, "_seed", seed, "_", descriptive_name, ".png"),
      plot = combined_plot,
      device = "png", 
      width = 40, height = 20, units = "cm", 
      path = save_dir)
    
    print(table(y))
  }
  
  ################
  # Return sim dat
  ################
  return(list(y = y,
              radius_true = radius_true,
              theta_true_scaled = theta_true_scaled,
              theta_true_unscaled = theta_true_unscaled, 
              exposure_true_scaled = exposure_true_scaled, 
              exposure_true_unscaled = exposure_true_unscaled, 
              probs_true = probs))
  
}

# Updated version of function that works with v as a vector instead of matrix
sim_data_function_v_vec <- function(exposure_indicator, 
                                    unique_dists,     
                                    unique_ps_dists, 
                                    max_radius,       
                                    trials,           
                                    x,                
                                    w,                
                                    v,   
                                    beta_true, 
                                    gamma_true, 
                                    eta_true_scaled, 
                                    rho_phi_true, 
                                    m_max, 
                                    sim_setting, 
                                    seed, 
                                    descriptive_name = NULL, 
                                    save_plot = FALSE,
                                    save_dir = NULL){     
  
  ################
  # Global Settings
  ################
  n_ind <- nrow(x)
  n_unique <- ncol(v)
  
  spatial_cov <- exp(-rho_phi_true*unique_dists)
  
  phi_true <- mnormt::rmnorm(n = 1,
                             mean = 0.00, 
                             varcov = spatial_cov)
  
  # extract w and phi for each individual based on location
  v_w <- w[v, , drop = FALSE]         # (n_ind x p_w)
  v_phi <- phi_true[v , drop = FALSE] # (n_ind x 1)
  
  
  if(sim_setting == 0){ # no effect (theta = 0)
    
    radius_trans_true <- rep(0.00, times = n_ind)
    theta_true_scaled <- rep(0.00, times = n_ind)
    
  }
  
  # True theta and radius (depends on sim setting)
  if(sim_setting == 1){ # single radius, single \theta
    
    radius_trans_true <- rep(gamma_true[1], times = n_ind) 
    theta_true_scaled <- rep(eta_true_scaled[1], times = n_ind)
    
  }
  
  if(sim_setting == 2){ # varying radii, single \theta
    
    radius_trans_true <- (v_w%*%gamma_true) + v_phi
    theta_true_scaled <- rep(eta_true_scaled[1], times = n_ind) # theta = eta0 (pd = 0 setting)
    
  }
  
  if(sim_setting == 3){ # varying radii, varying \theta
    
    radius_trans_true <- (v_w%*%gamma_true) + v_phi
    radius_true <- max_radius*pnorm(radius_trans_true)
    
    # theta is coefficient on the radius (not on radius_trans!)
    theta_true_scaled <- cbind(1, (radius_true/max_radius))%*%eta_true_scaled # pd = 1 setting
    # eta_true should also be SCALED by max_radius because we are multiply by scaled radius
    # (i.e. eta_true are values directly returned by Single/SpatialBuffer, fit using same max_radius)
    
    # QUICK TEST
    # eta_true_unscaled <- recover_true_eta(as.matrix(eta_true_scaled), m_max = m_max, radius_range = c(0, 20))
    # theta_true_unscaled <- cbind(1, radius_true)%*%eta_true_unscaled
    # table(theta_true_scaled/m_max - theta_true_unscaled < 1e-5) 
  }
  
  theta_true_unscaled <- theta_true_scaled / m_max
  
  radius_true <- as.vector(max_radius*pnorm(radius_trans_true))
  
  # True exposure
  exposure_true_unscaled <- rep(NA, times = n_ind)
  if(exposure_indicator == 0){ # counts
    v_exposure_dists <- unique_ps_dists[v, , drop = FALSE]
    exposure_true_unscaled <- rowSums(v_exposure_dists < radius_true) 
    exposure_true_scaled <- exposure_true_unscaled / m_max
    # for(j in 1:n_ind){
    #   exposure_true_temp[j] <- sum(unique_ps_dists[c(1:n_unique)[v[j,] == 1],] < radius_true[j])
    # }
  }
  if(exposure_indicator == 2){ # presence/absence
    # exposed if at least one facility is within distance radius_true
    for(j in 1:n_ind){ 
      exposure_true_unscaled[j] <- max(
        as.numeric(unique_ps_dists[c(1:n_unique)[v[j,] == 1],] <= radius_true[j])
      )
      exposure_true_scaled <- exposure_true_unscaled # m_max = 1
    }
  }
  
  ########
  # Outcome
  ########
  # Simulate outcome from Binomial Distribution
  # logit(p) = log(p / 1-p) = x*\beta + \theta*exposure
  logit_p <- x%*%beta_true + theta_true_scaled*exposure_true_scaled
  probs <- (1.00/(1.00 + exp(-logit_p)))
  y <- rbinom(n = n_ind,
              size = trials,
              p = probs)
  #hist((1.00/(1.00 + exp(-logit_p))))
  
  ################
  # Return sim dat
  ################
  return(list(y = y,
              radius_true = radius_true,
              theta_true_scaled = theta_true_scaled,
              theta_true_unscaled = theta_true_unscaled, 
              exposure_true_scaled = exposure_true_scaled, 
              exposure_true_unscaled = exposure_true_unscaled, 
              probs_true = probs))
  
}


# -----------------------------------------------------------------------------#
# FUNCTION: compute_metrics ----
# PURPOSE:
#   Compute fit metrics (bias, mse, mae, etc) for EpiBuffer models fit on simulated data
# INPUT:
#   Global Settings ------------------------------------------------------------
#   exposure_indicator: Numeric Indicator
#                         0 (counts) 
#                         1 (binary presence/absence)
#   burn_in:            Numeric; number of burnin iterations to remove from mcmc_samples
#   thin:               Numeric; thinning factor to apply to mcmc_samples
#   unscale_posterior_thetas: TRUE / FALSE
#                       if TRUE: posterior_theta_samples / posterior_samples$exposure_scale
#                       if theta_true = theta_true_unscaled then use unscale_posterior_thetas = TRUE
#                       recommended to always compare theta_true_unscaled to unscaled theta posterior samples
#                       in case scaling factor differs between full data and sim data

#   REAL DATA Inputs ------------------------------------------------------
#   unique_ps_dists:    Numeric Matrix, pairwise cluster / facility distance matrix
#                       (n_ind_unique x facility_count) 
#                       units: SAME as data application (kilometers)
#   v:                  Indicator matrix; unique locations matrix 
#                       (n_ind x n_ind_unique)

#   TRUE VALUES Input ------------------------------------------------------
#   radius_true:        Numeric vector; true radii values for n_ind outcome units
#   theta_true:         Numeric vector; true theta values for n_ind outcome units 
#                       NOTE: recommend using theta_true = theta_true_unscaled
#   beta_true:          Numeric; true beta values
#   exposure_true:      Numeric vector; true exposure for n_ind outcome units
#                       NOTE: if using theta_true_unscaled, use exposure_true_unscaled

# OUTPUT:
#   list; simulated data, containing 
#       y, radius_true, theta_true_scaled, theta_true_unscaled, 
#       exposure_true_scaled, exposure_true_unscaled, probabilities
#   NOTE: theta_true is scaled by m_max 
#   NOTE: exposure_true is scaled by m_max
# -----------------------------------------------------------------------------#
compute_metrics <- function(posterior_samples, 
                            exposure_indicator,
                            radius_true, 
                            theta_true, 
                            unscale_posterior_thetas = TRUE,
                            beta_true,
                            gamma_true,
                            exposure_true,
                            n_ind, 
                            n_unique, 
                            unique_ps_dists, 
                            v, 
                            burn_in, 
                            thin){
  #-----------------------------------------------------------------------------
  # 0. apply burn_in and thin factor
  #    Reorganize radius, theta, beta dfs: 
  #    Rows = MCMC iterations; columns = outcome units.
  #-----------------------------------------------------------------------------
  if(ncol(posterior_samples$radius) > 1){ #SpatialBuffer
    radius_df <- data.frame(t(posterior_samples$radius))
  }else if(ncol(posterior_samples$radius) == 1){ #SingleBuffer
    radius_df <- data.frame(matrix(rep(posterior_samples$radius, n_ind), # replicate radii samples for each outcome unit
                                   ncol = n_ind, 
                                   byrow = FALSE))
  }
  
  if(nrow(posterior_samples$theta) > 1){ #SpatialBuffer
    theta_df <- data.frame(t(posterior_samples$theta)) 
  }else if(nrow(posterior_samples$theta) == 1){ #SingleBuffer
    theta_df <- data.frame(matrix(rep(posterior_samples$theta, n_ind), # replicate theta samples for each outcome unit
                                  ncol = n_ind, 
                                  byrow = FALSE))
  }
  
  beta_df <- data.frame(t(posterior_samples$beta))
  
  mcmc_samples <- nrow(radius_df)
  keep_set <- seq((burn_in + 1), mcmc_samples, thin)
  radius_df <- radius_df[keep_set, , drop = FALSE] # samples x n_ind
  theta_df <- theta_df[keep_set, , drop = FALSE]   # samples x n_ind
  beta_df <- beta_df[keep_set, , drop = FALSE]     # samples x n_ind
  
  if(unscale_posterior_thetas == TRUE){
    ### UNSCALE POSTERIOR THETA SAMPLES
    theta_df <- theta_df / posterior_samples$exposure_scale
  }
  
  #-----------------------------------------------------------------------------
  # RADIUS
  #-----------------------------------------------------------------------------
  # bias = difference between fitted radius and radius_true for each individual(i) 
  #         at each mcmc iteration (j) (radius_df[j,i] - radius_true[i])
  radius_diffs <- sweep(radius_df, 2, radius_true, "-") # subtract radius_true ACROSS columns (subtract from each row)
  # output: radius_diffs[j, i] = radius_df[j, i] - radius_true[i]
  # identical((radius_df[,101] - radius_true[101]), radius_diffs[,101])
  
  # average bias = average the differences for each person, 
  #                then take the mean of the individual biases
  bias <- mean(colMeans(radius_diffs)) # take overall mean across all individual means
  
  # some checks: 
  # radius_true_mat <- matrix(radius_true, nrow = nrow(radius_df), ncol = ncol(radius_df), byrow = TRUE)
  # temp2 <- radius_df - radius_true_mat
  # identical(temp2, radius_diffs)
  
  # average MAE: take absolute value of each difference 
  #              and then average, by individual, then across individuals
  mae <- mean(colMeans(abs(radius_diffs)))
  
  # average MSE 
  # take MSE at each iteration then average 
  mse <- mean(colMeans(radius_diffs^2))
  
  # compute 95% CI for each individual based on their posterior samples
  ci <- t(apply(radius_df, 2, quantile, probs = c(0.025, 0.975))) # quantile of each column (individual)
  
  # compute CI length, average across individuals
  ci_length <- mean(ci[,2] - ci[,1])
  
  # check if true value falls into individual 95% CI
  ec_ci <- as.numeric(
    (radius_true <= ci[,2]) & (radius_true >= ci[,1])
  )
  
  # average CI coverage
  ec_ci_mean <- mean(ec_ci)
  
  # compute 95% HDI for each individual based on their posterior samples
  hdi <- t(apply(radius_df, 2, hdi, credMass = 0.95))
  
  # compute hdi length, average across individuals
  hdi_length <- mean(hdi[,2] - hdi[,1])
  
  # check if true value falls into individual 95% hdi
  ec_hdi <- as.numeric(
    (radius_true <= hdi[,2]) & (radius_true >= hdi[,1])
  )
  
  # average HDI coverage
  ec_hdi_mean <- mean(ec_hdi)
  
  # power: probability of correctly detecting a true effect
  if(sum(radius_true != 0) != 0){ # if some radii != 0
    power <- mean((ci[,1] > 0)) # can't have negative radius, so one sided only
  }else{power <- NA}
  
  # type I error: probability of falsely detecting an effect when there is none 
  if(sum(radius_true == 0) != 0){ # if some radii == 0
    type1_error <- mean((ci[,1] > 0 | ci[,2] < 0)) 
  }else{type1_error <- NA}
  
  radius_metrics <- list(
    bias = bias, 
    mae = mae, 
    mse = mse, 
    ci_length = ci_length, 
    ec_ci_mean = ec_ci_mean, 
    hdi_length = hdi_length, 
    ec_hdi_mean = ec_hdi_mean,
    power = power, 
    type1_error = type1_error
  )
  #-----------------------------------------------------------------------------
  # THETA
  #-----------------------------------------------------------------------------
  theta_diffs <- sweep(theta_df, 2, theta_true, "-") 
  #identical((theta_df[,101] - theta_true[101]), theta_diffs[,101])
  bias <- mean(colMeans(theta_diffs)) 
  mae <- mean(colMeans(abs(theta_diffs)))
  mse <- mean(colMeans(theta_diffs^2))
  ci <- t(apply(theta_df, 2, quantile, probs = c(0.025, 0.975)))
  ci_length <- mean(ci[,2] - ci[,1])
  ec_ci <- as.numeric((theta_true <= ci[,2]) & (theta_true >= ci[,1]))
  ec_ci_mean <- mean(ec_ci)
  hdi <- t(apply(theta_df, 2, hdi, credMass = 0.95))
  hdi_length <- mean(hdi[,2] - hdi[,1])
  ec_hdi <- as.numeric(
    (theta_true <= hdi[,2]) & (theta_true >= hdi[,1])
  )
  ec_hdi_mean <- mean(ec_hdi)
  
  if(sum(theta_true != 0) != 0){ # if some theta != 0
    power <- (ci[,1] > 0) | (ci[,2] < 0)
    power <- mean(power) 
  }else{power <- NA}
  
  if(sum(theta_true == 0) != 0){ # if some theta == 0
    type1_error <- mean((ci[,1] > 0 | ci[,2] < 0)) 
  }else{type1_error <- NA}
  
  theta_metrics <- list(
    bias = bias, 
    mae = mae, 
    mse = mse, 
    ci_length = ci_length, 
    ec_ci_mean = ec_ci_mean, 
    hdi_length = hdi_length, 
    ec_hdi_mean = ec_hdi_mean,
    power = power, 
    type1_error = type1_error
  )
  
  #-----------------------------------------------------------------------------
  # EXPOSURE*THETA
  #-----------------------------------------------------------------------------
  # 1. Obtain exposure*theta for each individual and mcmc_sample 
  #    1a. Calculate exposure
  #        compute whether at least one exposure distance is within the radius for 
  #        each individual and MCMC sample
  
  # v_exposure_dists: distance from each individual to each facility 
  v_exposure_dists <- (v%*%unique_ps_dists) # (n_ind x facility_count)
  
  exposure_fitted <- matrix(nrow = nrow(radius_df), # rows = mcmc_samples
                            ncol = ncol(radius_df)) # col = n_ind
  
  if(exposure_indicator == 0){ # counts
    # compute raw (unscaled) exposure
    for(j in 1:ncol(radius_df)){ # loop over individuals
      exposure_fitted[,j] <- apply(radius_df[, j, drop = FALSE], # for each individual
                                   1,                            # apply to each row (mcmc_iteration)
                                   function(r){
                                     sum(v_exposure_dists[j,] <= r)
                                   })
      # quick checks: these should match
      # exposure_fitted[1,1] # person 1, iteration 1
      # table(radius_df[1,1] >= v_exposure_dists[1,]) # person 1, iteration 1
      
      # exposure_fitted[53, 185] # person 185, iteration 53
      # table(radius_df[53, 185] >= v_exposure_dists[185,])
      
      # exposure_fitted[1000, 499] # person 499, iteration 1000
      # table(radius_df[1000, 499] >= v_exposure_dists[499,])
      
      if(unscale_posterior_thetas == FALSE){
        # scale the exposure fitted
        exposure_fitted <- exposure_fitted / posterior_samples$exposure_scale
      }
    }
  }
  if(exposure_indicator == 2){ # presence/absence
    for(j in 1:ncol(radius_df)){ # loop over individuals
      exposure_fitted[,j] <- apply(radius_df[, j, drop = FALSE], # for each individual
                                   1,                            # apply to each row (mcmc_iteration)
                                   function(r){
                                     max(v_exposure_dists[j,] <= r) # is radius[i,j] >= at least 1 exposure_dist?
                                   })
    }
    # quick checks: these should match
    # colSums(exposure_fitted)
    # table(radius_df[,11] >= min(v_exposure_dists[11,]))
    # table(radius_df[,22] >= min(v_exposure_dists[22,]))
    # table(radius_df[,169] >= min(v_exposure_dists[169,]))
    
  }
  
  #   1b. Compute exposure*theta
  ind_exptheta <- exposure_fitted * theta_df # rows = mcmc_samples, col = individuals
  
  # 2. take mean of exposure*theta for each individual (1 x n_ind vector)
  ind_exptheta_mean <- colMeans(ind_exptheta)
  
  # 3. subtract exposure_true*theta_true for each individual (depending on sim_setting, may differ by individual)
  true_exptheta <- exposure_true*theta_true
  diff <- ind_exptheta_mean - true_exptheta
  
  # average bias: average the differences
  bias <- mean(diff)
  
  # average MAE: take absolute value of each difference and then average
  mae <- mean(abs(diff))
  
  # average MSE
  mse <- mean(diff^2) 
  
  # compute 95% CI for each individual based on their posterior samples
  ci <- apply(ind_exptheta, 2, quantile, probs = c(0.025, 0.975))
  ci <- t(ci)
  ci_length <- mean(ci[,2] - ci[,1])
  
  # check if true exposure*theta falls into individual 95% CI
  # (true_value <= upper95) & (true_value >= lower95)
  ec_ci <- as.numeric(
    (true_exptheta <= ci[,2]) & (true_exptheta >= ci[,1])
  )
  
  # average CI: average CI coverage
  ec_ci_mean <- mean(ec_ci)
  
  hdi <- t(apply(ind_exptheta, 2, hdi, credMass = 0.95))
  hdi_length <- mean(hdi[,2] - hdi[,1])
  ec_hdi <- as.numeric(
    (true_exptheta <= hdi[,2]) & (true_exptheta >= hdi[,1])
  )
  ec_hdi_mean <- mean(ec_hdi)
  
  # power: probability of correctly detecting a true effect
  #        proportion of cases where the credible interval excludes zero when there 
  #        is a true effect (true_exptheta ≠ 0)
  # power <- as.numeric(cr[1] > 0)  # One-sided
  if(sum(true_exptheta != 0) != 0){ 
    power <- mean((ci[,1] > 0 | ci[,2] < 0)[true_exptheta != 0])
  }else{power <- NA}
  
  # type I error: probability of falsely detecting an effect when there is none 
  if(sum(true_exptheta == 0) != 0){
    type1_error <- mean((ci[,1] > 0 | ci[,2] < 0)[true_exptheta == 0]) 
  }else{type1_error <- NA}
  
  exptheta_metrics <- list(
    bias = bias, 
    mae = mae, 
    mse = mse, 
    ci_length = ci_length, 
    ec_ci_mean = ec_ci_mean, 
    hdi_length = hdi_length, 
    ec_hdi_mean = ec_hdi_mean,
    power = power, 
    type1_error = type1_error
  )
  
  #-----------------------------------------------------------------------------
  # BETA1
  #-----------------------------------------------------------------------------
  beta1 <- beta_df[ ,2]
  beta1_true <- beta_true[2]
  
  beta_diffs <- beta1 - beta1_true
  bias <- mean(beta_diffs) # same as doing: mean(beta1) - beta1_true
  mae <- mean(abs(beta_diffs))
  mse <- mean(beta_diffs^2)
  ci <- quantile(beta1, probs = c(0.025, 0.975))
  ci_length <- mean(ci[2] - ci[1])
  ec_ci <- as.numeric((beta1_true <= ci[2]) & (beta1_true >= ci[1]))
  ec_ci_mean <- mean(ec_ci)
  hdi <- t(apply(beta_df, 2, hdi, credMass = 0.95))
  hdi_length <- mean(hdi[,2] - hdi[,1])
  ec_hdi <- as.numeric(
    (beta_true <= hdi[,2]) & (beta_true >= hdi[,1])
  )
  ec_hdi_mean <- mean(ec_hdi)
  
  # power: probability of correctly detecting a true effect
  if(beta1_true != 0){
    power <- mean((ci[1] > 0 | ci[2] < 0))
  }else{power <- NA}
  
  
  # type I error: probability of falsely detecting an effect when there is none 
  if(beta1_true == 0){
    type1_error <- mean((ci[1] > 0 | ci[2] < 0)) 
  }else{type1_error <- NA}
  
  beta1_metrics <- list(
    bias = bias, 
    mae = mae, 
    mse = mse, 
    ci_length = ci_length, 
    ec_ci_mean = ec_ci_mean, 
    hdi_length = hdi_length, 
    ec_hdi_mean = ec_hdi_mean,
    power = power, 
    type1_error = type1_error
  )
  
  #-----------------------------------------------------------------------------
  # GAMMA1
  #-----------------------------------------------------------------------------
  if(!is.null(gamma_true)){ #SpatialBuffer
    gamma_df <- data.frame(t(posterior_samples$gamma))
    gamma_df <- gamma_df[keep_set, , drop = FALSE]
    gamma1 <- gamma_df[ ,2]
    gamma1_true <- gamma_true[2]
    
    gamma_diffs <- gamma1 - gamma1_true
    bias <- mean(gamma_diffs)
    mae <- mean(abs(gamma_diffs))
    mse <- mean(gamma_diffs^2)
    ci <- quantile(gamma1, probs = c(0.025, 0.975))
    ci_length <- mean(ci[2] - ci[1])
    ec_ci <- as.numeric((gamma1_true <= ci[2]) & (gamma1_true >= ci[1]))
    ec_ci_mean <- mean(ec_ci)
    hdi <- t(apply(gamma_df, 2, hdi, credMass = 0.95))
    hdi_length <- mean(hdi[,2] - hdi[,1])
    ec_hdi <- as.numeric(
      (gamma_true <= hdi[,2]) & (gamma_true >= hdi[,1])
    )
    ec_hdi_mean <- mean(ec_hdi)
    
    if(gamma1_true != 0){
      power <- mean((ci[1] > 0 | ci[2] < 0))
    }else{power <- NA}
    
    
    # type I error: probability of falsely detecting an effect when there is none 
    if(gamma1_true == 0){
      type1_error <- mean((ci[1] > 0 | ci[2] < 0)) 
    }else{type1_error <- NA}
    
    gamma1_metrics <- list(
      bias = bias, 
      mae = mae, 
      mse = mse, 
      ci_length = ci_length, 
      ec_ci_mean = ec_ci_mean, 
      hdi_length = hdi_length, 
      ec_hdi_mean = ec_hdi_mean,
      power = power, 
      type1_error = type1_error
    )
    
    return(list(
      radius_metrics = radius_metrics, 
      theta_metrics = theta_metrics, 
      exptheta_metrics = exptheta_metrics, 
      beta1_metrics = beta1_metrics, 
      gamma1_metrics = gamma1_metrics
    ))
  }else{
    return(list(
      radius_metrics = radius_metrics, 
      theta_metrics = theta_metrics, 
      exptheta_metrics = exptheta_metrics, 
      beta1_metrics = beta1_metrics
    ))
  }
}


# power[j]<-as.numeric(results_mvn[[j]]$cri[1] > 0)  #One-sided
# typeI[j]<-as.numeric((results_mvn[[j]]$cri[1] > 0) | (results_mvn[[j]]$cri[2] < 0))  #\theta=0 only





