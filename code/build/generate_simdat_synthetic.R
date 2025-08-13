
## Adapted from JW_Simulating_data_with_test_01172025.txt
source("~/Documents/GitHub/buffer__uncertainty/setup_header.R") # loads packages and filepaths
source(file.path(analysis_dir, "EpiBuffer_waic_fxns.R"))
source(file.path(analysis_dir, "EpiBuffer_mcmcdiagnostics_fxns.R"))
source(file.path(analysis_dir, "EpiBuffer_visualizeresults_fxns.R"))

library(EpiBuffer)
# -----------------------------------------------------------------------------#
## sim_dat_function()
# PURPOSE:
#   Generate simulated data using real data as baseline inputs
# INPUT:
#   unique_dists      Distances between all unique locations
#   unique_ps_dists   Distances between unique locations (rows) and point sources (columns)
#   max_radius        Maximum buffer radius (assumes the minimum = 0)
#   trials            Binomial denominators for all datapoints
#   x                 Design matrix 1
#   w                 Design matrix 2
#   v                 Spatial clustering matrix
#   sim_setting       Simulation setting:  
#                         0  (no effect)
#                         1 (single radius, single \theta); 
#                         2 (varying radii, single \theta); 
#                         3 (varying radii, varying \theta) 
# DEPENDENCIES: 
#   mnormt package
# OUTPUT:
#   
# -----------------------------------------------------------------------------#

sim_data_function <- function(unique_dists,     
                              unique_ps_dists, 
                              max_radius,       
                              trials,           
                              x,                
                              w,                
                              v,                
                              sim_setting, 
                              seed
){     
  
  library(mnormt)
  library(ggplot2)
  library(gridExtra)
  
  ################
  # Global Settings
  ################
  n_ind <- nrow(x)
  n_unique <- ncol(v)
  #par(mfrow = c(1,3))
  
  ########################
  # True Parameter Settings
  ########################
  beta_true <- c(-2.00, 0.50)
  gamma_true <- 1.00
  eta_true <- c(1.50, 4.95)
  rho_phi_true <- 0.10
  
  spatial_cov <- exp(-rho_phi_true*unique_dists)
  
  phi_true <- rmnorm(n = 1,
                     mean = 0.00, 
                     varcov = spatial_cov)
  
  if(sim_setting == 0){ # no effect
    
    radius_trans_true <- rep(0.00, times = n_ind)
    theta_true <- rep(0.00, times = n_ind)
    
  }
  
  # True theta and radius (depends on sim setting)
  if(sim_setting == 1){ # single radius, single \theta
    
    radius_trans_true <- rep(gamma_true[1], times = n_ind)
    theta_true <- rep(eta_true[1],
                      times = n_ind)
    
  }
  
  if(sim_setting == 2){ # varying radii, single \theta
    
    radius_trans_true <- v%*%(w%*%gamma_true) + v%*%phi_true
    theta_true <- rep(eta_true[1], times = n_ind)
    
  }
  
  if(sim_setting == 3){ # varying radii, varying \theta
    
    radius_trans_true <- v%*%(w%*%gamma_true) + v%*%phi_true
    radius_true<-max_radius*pnorm(radius_trans_true)
    theta_true<-cbind(1, (radius_true/max_radius))%*%eta_true # pd = 1 setting
    
  }
  
  radius_true <- max_radius*pnorm(radius_trans_true)
  #hist(radius_true)
  
  # True exposure
  # exposed if at least one facility is within distance radius_true
  exposure_true <- rep(NA, times = n_ind)
  for(j in 1:n_ind){ 
    exposure_true[j] <- max(
      as.numeric(unique_ps_dists[c(1:n_unique)[v[j,] == 1],] <= radius_true[j])
    )
  }
  
  #hist(theta_true)
  
  ########
  # Outcome
  ########
  # Simulate outcome from Binomial Distribution
  # logit(p) = log(p / 1-p) = x*\beta + \theta*exposure
  logit_p <- x%*%beta_true + theta_true*exposure_true
  y <- rbinom(n = n_ind,
              size = trials,
              p = (1.00/(1.00 + exp(-logit_p))))
  #hist((1.00/(1.00 + exp(-logit_p))))
  
  #################
  # Plotting
  #################
  plot_radius <- ggplot(data.frame(radius_true = radius_true), aes(x = radius_true)) +
    geom_histogram(bins = 50, color = "black", fill = "blue", alpha = 0.7) +
    labs(title = "Histogram of Radius", x = "Radius", y = "Frequency") +
    theme_minimal()
  
  plot_theta <- ggplot(data.frame(theta_true = theta_true), aes(x = theta_true)) +
    geom_histogram(bins = 50, color = "black", fill = "darkgreen", alpha = 0.7) +
    labs(title = "Histogram of Theta", x = "Theta", y = "Frequency") +
    theme_minimal()
  
  plot_prob <- ggplot(data.frame(prob = (1.00 / (1.00 + exp(-logit_p)))), aes(x = prob)) +
    geom_histogram(bins = 50, color = "black", fill = "purple", alpha = 0.7) +
    labs(title = "Histogram of Predicted Probabilities", x = "Probability", y = "Frequency") +
    theme_minimal()
  
  combined_plot <- gridExtra::grid.arrange(
    plot_radius, 
    plot_theta, 
    plot_prob,
    ncol = 3, 
    top = paste0("Simulated Data, Setting: ", sim_setting, ", Seed: ", seed)
  )
  
  today_date <- format(Sys.Date(), "%m%d%Y")
  # ggsave(
  #   paste0(today_date, "simdata_setting", sim_setting, "_seed", seed, ".png"),
  #   plot = combined_plot,
  #   device = "png", 
  #   width = 40, height = 20, units = "cm", 
  #   path = plots_dir)
  ################
  # Return sim dat
  ################
  return(list(y = y,
              radius_true = radius_true,
              theta_true = theta_true))
  
}


########
# Testing
########
library(fields)

################################
# CHOOSE SEED FOR USE THROUGHOUT
################################
seed <- 462
set.seed(seed) 

n_ind <- 200 # total individuals
n_unique <- 100 # unique locations

# v: unique locations matrix
v <- matrix(0, nrow = n_ind, ncol = n_unique) # initialize matrix with all zeros
for(j in 1:n_unique){ # iterate over unique locations
  # assign 1 to two consecutive rows of column j 
  # (these rows correspond to indices (1 + 2*(j-1)) and (2 + 2*(j-1)))
  # note this onlyworks if n_ind = 2 x n_unique
  v[(c(1:2) + 2*(j-1)), j] <- 1
}

# cluster locations & distance matrix
unique_locs <- matrix(runif(2*n_unique), ncol = 2)
unique_dists <- rdist(unique_locs)
diag(unique_dists) <- 0.00

# cluster locations with grid appended
full_dists <- rdist(rbind(unique_locs, unique_locs))

# facility locations
ps_locs <- matrix(runif(2*25), ncol = 2)

# cluster / facility distance matrix
unique_ps_dists <- rdist(unique_locs, ps_locs)

# trials
trials <- rpois(n = n_ind, lambda = 5) + 1

# x: covariate matrix
x <- matrix(1, nrow = n_ind, ncol = 1)
x <- cbind(x, rnorm(n = n_ind))

# w: spatial covariate matrix
w <- matrix(1, nrow = n_unique, ncol = 1)

# set maximum radius
max_radius <- 0.15


# -----------------------------------------------------------------------------
########################
# SPECIFY PARAMETERS
#########################
sim_setting <- 2

mcmc_samples <- 10000
burnin <- 5000
thin <- 1

# SingleBuffer metropolis variances
metrop_var_radius <- 0.03

# SpatialBuffer metropolis variances
metrop_var_gamma <- 0.01
metrop_var_phi_star <- 0.05
metrop_var_rho_phi <- 0.20
# -----------------------------------------------------------------------------

##########################
# Generate Simulated Data
##########################
sim_data <- sim_data_function(unique_dists,
                              unique_ps_dists,
                              max_radius,
                              trials,
                              x,
                              w,
                              v,
                              sim_setting = sim_setting, 
                              seed = seed
)

y <- sim_data$y
radius_true <- sim_data$radius_true
theta_true <- sim_data$theta_true

############################
# Fit SINGLEBUFFER, pd = 0
###########################
set.seed(seed)
results_single <- SingleBuffer(mcmc_samples = mcmc_samples,
                               y = y,
                               x = x,
                               v = v,
                               radius_range = c(0.00, max_radius),
                               exposure_definition_indicator = 2,
                               exposure_dists = unique_ps_dists,
                               p_d = 0,
                               metrop_var_radius = metrop_var_radius,
                               likelihood_indicator = 0,
                               trials = trials,
                               waic_info_indicator = 1)

waic_single <- compute_waic(results = results_single,
                            burn_in = burnin, 
                            thin = thin)

mcmc_diagnostics_single <- mcmc_diagnostics_singlebuffer(results = results_single,
                                                         burn_in = burnin,
                                                         thin = thin)

plot_title <- sprintf("SingleBuffer: Sim Data Setting = %s, Likelihood = 0, Exposure = 2, p_d = 0, seed = %s, Metrop_variance_radius = %s",
                      sim_setting,
                      seed,
                      metrop_var_radius)
save_name <- paste0("singlebuffer_simdata_setting", sim_setting, "_pd0_seed", seed)

plots_single <- plot_SingleBuffer_results_simdata(results = results_single,
                                                  radius_true = radius_true,
                                                  theta_true = theta_true,
                                                  plot_title = plot_title,
                                                  save_string = save_name,
                                                  burn_in = burnin,
                                                  thin = thin)

############################
# Fit SPATIALBUFFER, pd = 0
###########################
set.seed(seed)
results_spatial0 <- SpatialBuffers(mcmc_samples = mcmc_samples,
                                   y = y,
                                   x = x,
                                   w = w,
                                   v = v,
                                   radius_range = c(0.00, max_radius),
                                   exposure_definition_indicator = 2,
                                   exposure_dists = unique_ps_dists,
                                   p_d = 0,
                                   full_dists = full_dists,
                                   metrop_var_gamma = metrop_var_gamma,
                                   metrop_var_phi_star = rep(metrop_var_phi_star, times = ncol(v)),
                                   metrop_var_rho_phi = metrop_var_rho_phi,
                                   likelihood_indicator = 0,
                                   trials = trials,
                                   waic_info_indicator = 1
)

waic_spatial0 <- compute_waic(results = results_spatial0,
                              burn_in = burnin, 
                              thin = thin)

mcmc_diagnostics_spatial0 <- mcmc_diagnostics_spatialbuffer(results = results_spatial0,
                                                            burn_in = burnin,
                                                            thin = thin)

plot_title <- sprintf("SpatialBuffer: Sim Data Setting = %s, Likelihood = 0, Exposure = 2, p_d = 0, seed = %s, metrop_var: gamma = %s, phi_star = %s, rho_phi = %s",
                      sim_setting, 
                      seed,
                      metrop_var_gamma, 
                      metrop_var_phi_star, 
                      metrop_var_rho_phi)
save_name <- paste0("spatialbuffer_simdata_setting", sim_setting, "_pd0_seed", seed)

plots_spatial0 <- plot_SpatialBuffer_results_simdata(results = results_spatial0, 
                                                     pd_model = 0, 
                                                     radius_true = radius_true, 
                                                     theta_true = theta_true,
                                                     theta_abline = FALSE, 
                                                     radius_abline = TRUE,
                                                     plot_title = plot_title, 
                                                     save_string = save_name,
                                                     burn_in = burnin, 
                                                     thin = thin)

############################
# Fit SPATIALBUFFER, pd = 1
###########################
set.seed(seed)
results_spatial1 <- SpatialBuffers(mcmc_samples = mcmc_samples,
                                   y = y,
                                   x = x,
                                   w = w,
                                   v = v,
                                   radius_range = c(0.00, max_radius),
                                   exposure_definition_indicator = 2,
                                   exposure_dists = unique_ps_dists,
                                   p_d = 1,
                                   full_dists = full_dists,
                                   metrop_var_gamma = metrop_var_gamma,
                                   metrop_var_phi_star = rep(metrop_var_phi_star, times = ncol(v)),
                                   metrop_var_rho_phi = metrop_var_rho_phi,
                                   likelihood_indicator = 0,
                                   trials = trials,
                                   waic_info_indicator = 1
)

waic_spatial1 <- compute_waic(results = results_spatial1,
                              burn_in = burnin, 
                              thin = thin)

mcmc_diagnostics_spatial1 <- mcmc_diagnostics_spatialbuffer(results = results_spatial1,
                                                            burn_in = burnin,
                                                            thin = thin)

plot_title <- sprintf("SpatialBuffer: Sim Data Setting = %s, Likelihood = 0, Exposure = 2, p_d = 1, seed = %s, metrop_var: gamma = %s, phi_star = %s, rho_phi = %s",
                      sim_setting, 
                      seed,
                      metrop_var_gamma, 
                      metrop_var_phi_star, 
                      metrop_var_rho_phi)
save_name <- paste0("spatialbuffer_simdata_setting", sim_setting, "_pd1_seed", seed)

plots_spatial1 <- plot_SpatialBuffer_results_simdata(results = results_spatial1, 
                                                     pd_model = 1, 
                                                     radius_true = radius_true, 
                                                     theta_true = theta_true,
                                                     theta_abline = TRUE, 
                                                     radius_abline = TRUE,
                                                     plot_title = plot_title, 
                                                     save_string = save_name,
                                                     burn_in = burnin, 
                                                     thin = thin)
final_summary <- list(
  waic_single = waic_single, 
  mcmc_diagnostics_single = mcmc_diagnostics_single, 
  waic_spatial0 = waic_spatial0, 
  mcmc_diagnostics_spatial0 = mcmc_diagnostics_spatial0, 
  waic_spatial1 = waic_spatial1, 
  mcmc_diagnostics_spatial1 = mcmc_diagnostics_spatial1
)



# check etas for sim_setting = 3
# SingleBuffer with pd = 0 (theta = eta0)
etas_single <- results_single$eta[,5001:10000]
thetas_single <- results_single$theta[,5001:10000]
table(etas_single == thetas_single) # all true, as we would expect

# SpatialBuffer with pd = 0 (theta = eta0)
etas_spatial0 <- results_spatial0$eta[,5001:10000]
theta_spatial0 <- results_spatial0$theta[,5001:10000]
table(etas_spatial0 == theta_spatial0[1,]) # all true, as we would expect
etas_spatial0_unscaled <- recover_true_eta(results_spatial0$eta, 
                                           m_max = results_spatial0$exposure_scale, 
                                           radius_range = c(0, 0.15))
mean(etas_spatial0_unscaled[,5001:10000])
# model is mis-specified - fitting pd=0 when dgp is pd=1
# the estimated eta_0 seems to be trying to account for eta_0 and eta_1 at the same time


# SingleBuffer with pd = 1 (theta = eta0 + eta1*radius)
# this is the correctly specified model for this sim setting
etas_spatial1 <- results_spatial1$eta[,5001:10000]
theta_spatial1 <- results_spatial1$theta[,5001:10000]
etas_spatial1_unscaled <- recover_true_eta(results_spatial1$eta, 
                                           m_max = results_spatial1$exposure_scale, 
                                           radius_range = c(0, 0.15))
rowMeans(etas_spatial1_unscaled[,5001:10000]) # these are not correct - way off actually
radii_spatial1 <- results_spatial1$radius[,5001:10000]

compute_thetas <- etas_spatial1_unscaled[1,5001:10000] + (etas_spatial1_unscaled[2,5001:10000]*radii_spatial1)
compute_thetas_mean <- rowMeans(compute_thetas)
fitted_thetas_mean <- rowMeans(theta_spatial1)

plot(fitted_thetas_mean, compute_thetas_mean)


# eta1 <- (results_spatial1$theta[,5001:10000] - results_spatial1$eta[1,5001:10000])/results_spatial1$radius[,5001:10000]
# eta0 <- results_spatial1$theta[,5001:10000] - results_spatial1$eta[1,5001:10000]*results_spatial1$radius[,5001:10000]
# rowMeans(eta1)







