
# ==============================================================================
# Purpose:        Fit SingleBuffer, SpatialBuffers (p=0) and SpatialBuffers (p=1)
#                 on simulated data (simulation study)
#
# HPC Note:       This R script is formatted for execution on a high-performance 
#                 computing (HPC) cluster. It is intended to be submitted and run 
#                 via an accompanying .sh bash script (e.g., using SLURM). 
#                 The corresponding .sh script for this script is: 
#                 2a_run_simstudy_realinputs.sh
#
# Data Inputs:    Pre-formatted data suitable for EpiBuffer::SpatialBuffers fxn
#
# Dependencies:   sim_data_function()
#                 EpiBuffers::SingleBuffer(), EpiBuffer::SpatialBuffers() 
#                 compute_waic()
#                 mcmc_diagnostics_singlebuffer(), mcmc_diagnostics_spatialbuffer()
#                 compute_metrics()
#
# Data Outputs:   Model results from fitting the SpatialBuffers function
# ==============================================================================


##################### DEPENDENCIES #########################


##################################
# Load Packages and Set File Paths 
#################################
library(tools)
library(EpiBuffer)
library(dplyr)
library(gridExtra)
library(ggplot2)

# HPC path
if(dir.exists("/home/users/saskiaco")){
  current_directory <- getwd()
  project_root <- file.path(current_directory, "buffer_uncertainty")
  readdata_dir <- file.path(project_root, "data/clean")
  writedata_dir <- file.path(project_root, "output/model_fit_results")
  sim_writedata_dir <- file.path(project_root, "output/sim_study_results")
  analysis_dir <- file.path(project_root, "code/analysis")
  plots_dir <- file.path(project_root, "output/plots")
  
  job_id <- Sys.getenv("SLURM_JOB_ID")
  job_prefix <- paste0("Sherlock", job_id)
  
  source(file.path(analysis_dir, "EpiBuffer_waic_fxns.R"))
  source(file.path(analysis_dir, "EpiBuffer_mcmcdiagnostics_fxns.R"))
  source(file.path(analysis_dir, "EpiBuffer_visualizeresults_fxns.R"))
  source(file.path(analysis_dir, "EpiBuffer_resultssummary_fxns.R"))
  source(file.path(analysis_dir, "EpiBuffer_simstudy_fxns.R"))
  source(file.path(analysis_dir, "EpiBuffer_extract_acceptance_rates_fxns.R"))
  
}

################################## 
# Read ARGUMENTS & Set BASE PARAMS 
################################## 
args <- commandArgs(trailingOnly = TRUE)

# Simulation Setting Parameters
sim_num <- as.numeric(args[1])   # simulation we are currently running
print(paste0("sim_num = ", sim_num))

sim_data_bundled_name <- as.character(args[2])
print(paste0("sim_input_data_name = ", sim_data_bundled_name))

exposure_indicator <- as.numeric(args[3])
print(paste0("exposure_indicator = ", exposure_indicator))

sim_setting <- as.numeric(args[4])
print(paste0("sim_setting = ", sim_setting))

n_ind <- as.numeric(args[5])
print(paste0("n_ind = ", n_ind))

max_radius <- as.numeric(args[6])
print(paste0("max_radius = ", max_radius))

# MCMC Parameters
mcmc_samples <- as.numeric(args[7])
burnin <- as.numeric(args[8])
thin <- as.numeric(args[9])

# SingleBuffer metropolis variances
metrop_var_radius <- as.numeric(args[10])
print(paste0("metrop_var_radius = ", metrop_var_radius))

# SpatialBuffer metropolis variances
metrop_var_gamma_p0 <- as.numeric(args[11])
print(paste0("metrop_var_gamma_p0 = ", metrop_var_gamma_p0))

metrop_var_gamma_p1 <- as.numeric(args[12])
print(paste0("metrop_var_gamma_p1 = ", metrop_var_gamma_p1))

metrop_var_phi_star <- as.numeric(args[13])
print(paste0("metrop_var_phi_star = ", metrop_var_phi_star))

metrop_var_rho_phi <- as.numeric(args[14])
print(paste0("metrop_var_rho_phi = ", metrop_var_rho_phi))

# Dynamic Folder Paths
save_folder <- as.character(args[15])
print(paste0("save_folder = ", save_folder))

log_dir <- trimws(args[16])
print(paste0("log_dir = ", log_dir))
log_file <- trimws(args[17])
print(paste0("log_file = ", log_file))

sim_writedata_dir <- trimws(args[18])
sim_plots_dir <- trimws(args[19])

########################## 
# Load Necessary DATA 
########################## 
sim_data_bundled <- readRDS(file.path(readdata_dir, sim_data_bundled_name))

# Data used to fit EpiBuffer Model
input_data <- sim_data_bundled$input_data

# Results from fitting EpiBuffer Model on real data (posterior summaries)
results_pd1 <- sim_data_bundled$results_pd1
results_pd0 <- sim_data_bundled$results_pd0

# Distance matrix: locations x facilities
exposure_dists <- input_data$exposure_dists

# Exposure scaling
exposure_scale <- results_pd0$exposure_scale

################################################
# Create Empty Storage Lists for Results
################################################
metrop_var_params <- list(
  metrop_var_radius = metrop_var_radius, 
  metrop_var_gamma_p0 = metrop_var_gamma_p0, 
  metrop_var_gamma_p1 = metrop_var_gamma_p1, 
  metrop_var_phi_star = metrop_var_phi_star, 
  metrop_var_rho_phi = metrop_var_rho_phi
)

# for each sim store: waic, pwaic, bias, mse, mae, ec_ci/hdi, ci/hdi_length, exposure*theta
# for vars: radius, theta, beta1; and for each model (3 total)
storage <-  matrix(ncol = 9, nrow = 1)
colnames(storage) <- c("bias", "mae", "mse", 
                       "ci_length", "ec_ci_mean", "hdi_length", "ec_hdi_mean", 
                       "power", "type1error")

waic_storage <- matrix(ncol = 2, nrow = 1)
colnames(waic_storage) <- c("waic", "pwaic")

convergence_storage <- matrix(ncol = 3, nrow = 1)
colnames(convergence_storage) <- c("n_eff_min", "n_eff_median", "geweke_count_large")

# acceptance rates storage
# For single: only "radius"
acceptance_single <- matrix(ncol = 1, nrow = 1)
colnames(acceptance_single) <- "radius"

# For spatial0 and spatial1: gamma_min, gamma_max, phi_star_min, phi_star_max, rho_phi
acceptance_spatial <- matrix(ncol = 5, nrow = 1)
colnames(acceptance_spatial) <- c("gamma_min", "gamma_max", 
                                  "phi_star_min", "phi_star_max", "rho_phi")

all_single_metrics <- list(radius_metrics = storage, 
                           theta_metrics = storage, 
                           exptheta_metrics = storage, 
                           beta1_metrics = storage, 
                           gamma1_metrics = storage,
                           waic_metrics = waic_storage, 
                           convergence_metrics = convergence_storage,
                           final_metrop_acceptances = acceptance_single)


all_spatial0_metrics <- 
  all_spatial1_metrics <- list(radius_metrics = storage, 
                               theta_metrics = storage, 
                               exptheta_metrics = storage, 
                               beta1_metrics = storage, 
                               gamma1_metrics = storage,
                               waic_metrics = waic_storage, 
                               convergence_metrics = convergence_storage, 
                               final_metrop_acceptances = acceptance_spatial)


################################################
# Specify True Parameter Settings
################################################
seed <- 100 + sim_num
print(paste0("seed = ", seed))
set.seed(seed)
betas_keep <- c("beta0", "beta6")
x_var_keep <- c("(Intercept)", "stable_employment1") 

# betas: posterior median of thinned samples 
beta_true <- results_pd1$othervar_thinned_samples %>%
  dplyr::select(all_of(betas_keep)) %>%
  dplyr::summarise(across(everything(), median)) %>%
  as.numeric()
print(paste0("beta0_true = ", beta_true[1]))
print(paste0("beta1_true = ", beta_true[2]))

rho_phi_true <- results_pd1$othervar_thinned_samples %>%
  dplyr::select(rhophi0) %>%
  dplyr::summarise(across(everything(), median)) %>%
  as.numeric()
print(paste0("rho_phi_true = ", rho_phi_true))

# For gamma and eta, sample from their posterior distributions
gamma_sample <- sample(1:nrow(results_pd1$othervar_thinned_samples), 1)
gamma0_true <- results_pd1$othervar_thinned_samples$gamma0[gamma_sample]
gamma1_true <- results_pd1$othervar_thinned_samples$gamma1[gamma_sample]
print(paste0("gamma0_true = ", gamma0_true))
print(paste0("gamma1_true = ", gamma1_true))
gamma_true <- c(gamma0_true, gamma1_true)

# sample from FITTED eta (no unscaling applied)
eta_sample <- sample(1:nrow(results_pd1$othervar_thinned_samples), 1)
if(sim_setting == 3){ 
  eta_true <- c(results_pd1$othervar_thinned_samples$eta.fitted0[eta_sample], 
                results_pd1$othervar_thinned_samples$eta.fitted1[eta_sample])
  print(paste0("eta0_true = ", eta_true[1]))
  print(paste0("eta1_true = ", eta_true[2]))
}else{ # use eta_true_pd0 for sim_setting = 0, 1, 2
  eta_true <- results_pd0$othervar_thinned_samples$eta.fitted0[eta_sample] 
  print(paste0("eta0_true = ", eta_true))
}

####################################
# Create Simulated Data Set
####################################
set.seed(seed)
n_ind_max <- nrow(input_data$v)

# sample individuals
individual_sample_index <- sort(sample(1:n_ind_max, size = n_ind, replace = FALSE))
sample_ids <- input_data$full_data[individual_sample_index, c("caseid", "DHSID")]   
individual_id <- sample_ids$caseid
location_id <- unique(sample_ids$DHSID)

# v: unique locations matrix (n_ind x n_ind_unique)
# v <- input_data$v[rownames(input_data$v) %in% individual_id, 
#                   colnames(input_data$v) %in% location_id] %>% as.matrix()
# all(colnames(v) == location_id) 
# all(rownames(v) == individual_id)

# v: indicator vector
v_temp <- input_data$v[rownames(input_data$v) %in% individual_id, 
                       colnames(input_data$v) %in% location_id] %>% as.matrix()
all(colnames(v_temp) == location_id) 
all(rownames(v_temp) == individual_id)
v <- max.col(v_temp, ties.method = "first")  # returns column index for each row

# full_dists: pair-wise distance matrix for all locations and grid points
# (n_ind_unique + n_grid) x (n_ind_unique + n_grid)
# cluster locations & distance matrix
locations_w_grid_id <- c(location_id, paste0("grid_", location_id))
full_dists <- input_data$full_dists[colnames(input_data$full_dists) %in% locations_w_grid_id, 
                                    rownames(input_data$full_dists) %in% locations_w_grid_id]


# unique_dists: pair-wise distance matrix for all locations
# (n_ind_unique x n_ind_unique)
unique_dists <- input_data$full_dists[colnames(input_data$full_dists) %in% location_id, 
                                      rownames(input_data$full_dists) %in% location_id]
all(colnames(unique_dists) == location_id) 

# unique_ps_dists: cluster / facility distance matrix
# keep all facilities 
unique_ps_dists <- exposure_dists[rownames(exposure_dists) %in% location_id,]
unique_ps_dists  <- unique_ps_dists[match(location_id, 
                                          rownames(unique_ps_dists)), , drop = FALSE] %>% as.matrix()
all(rownames(unique_ps_dists) == location_id) 
# only retain necessary facilities based on max_radius
unique_ps_dists <- unique_ps_dists[, !apply(unique_ps_dists > max_radius, 2, all)]

# trials: individuals per location
# modeling Bernoulli data - each individual is a trial
trials <- rep(1, n_ind)

# x: covariate matrix
x <- input_data$x[individual_id, x_var_keep]
all(rownames(x) == individual_id)

# w: spatial covariate matrix - Urban/Rural Indicator
# n_unique <- ncol(v) # unique locations
n_unique <- length(unique(v)) # unique locations
w <- input_data$w[rownames(input_data$w) %in% location_id, , drop = FALSE] %>% as.matrix()
all(rownames(w) == location_id)

# Generate sim data
set.seed(seed)
sim_data <- sim_data_function(exposure_indicator = exposure_indicator,
                              unique_dists = unique_dists,
                              unique_ps_dists = unique_ps_dists,
                              max_radius = max_radius,
                              trials = trials,
                              x = x,
                              w = w,
                              v = v,
                              beta_true = beta_true, 
                              gamma_true = gamma_true, 
                              eta_true_scaled = eta_true, 
                              rho_phi_true = rho_phi_true,
                              sim_setting = sim_setting, 
                              m_max = exposure_scale,
                              seed = seed)

y <- sim_data$y
radius_true <- sim_data$radius_true

theta_true_scaled <- sim_data$theta_true_scaled 
theta_true_unscaled <- sim_data$theta_true_unscaled
table(theta_true_scaled/exposure_scale == theta_true_unscaled)

exposure_true_scaled <- sim_data$exposure_true_scaled
exposure_true_unscaled <- sim_data$exposure_true_unscaled
table(exposure_true_scaled*exposure_scale == exposure_true_unscaled)

all_true_values <- list(seed = seed,
                        sim_input_data_name = sim_data_bundled_name,
                        sample_ids = sample_ids,
                        x = x, 
                        w = w, 
                        beta_true = beta_true, 
                        rho_phi_true = rho_phi_true, 
                        eta_true = eta_true, 
                        gamma_true = gamma_true, 
                        y = y, 
                        radius_true = radius_true, 
                        theta_true_scaled = theta_true_scaled, 
                        theta_true_unscaled = theta_true_unscaled,
                        exposure_true_scaled = exposure_true_scaled, 
                        exposure_true_unscaled = exposure_true_unscaled,
                        exposure_scale = exposure_scale)

#############################################################################
# Fit SINGLEBUFFER
#############################################################################
print("Fitting SINGLEBUFFER") # DO NOT DELETE/CHANGE - needed to extract acceptance rates
set.seed(seed)
res_single <- EpiBuffer::SingleBuffer(mcmc_samples = mcmc_samples,
                                      y = y, 
                                      x = x, 
                                      v = v,
                                      radius_range = c(0.00, max_radius),
                                      exposure_definition_indicator = exposure_indicator,
                                      exposure_dists = unique_ps_dists,
                                      metrop_var_radius = metrop_var_radius,
                                      likelihood_indicator = 0,
                                      trials = trials,
                                      waic_info_indicator = 1)

waic_single <- compute_waic(results = res_single, burn_in = burnin, thin = thin)
diag_single <- mcmc_diagnostics_singlebuffer(results = res_single, burn_in = burnin, thin = thin)
metrics_single <- compute_metrics(posterior_samples = res_single, 
                                  exposure_indicator = exposure_indicator, 
                                  radius_true = radius_true, 
                                  theta_true = theta_true_unscaled, 
                                  unscale_posterior_thetas = TRUE, 
                                  beta_true = beta_true, 
                                  gamma_true = NULL, 
                                  exposure_true = exposure_true_unscaled, 
                                  n_ind = n_ind, 
                                  n_unique = n_unique, 
                                  unique_ps_dists = unique_ps_dists, 
                                  v = v, 
                                  burn_in = burnin, 
                                  thin = thin)

print(paste0("[SINGLE] Geweke z-range: ", paste(range(diag_single$geweke_range), collapse = ", ")))
print(paste0("[SINGLE] Geweke count large: ", diag_single$geweke_count_large))
print("Done Fitting SINGLEBUFFER")

res_single$r <- NULL
res_single$sigma2_epsilon <- NULL

########################################################
# Fit SPATIALBUFFER, pd = 0
########################################################
start_time <- Sys.time()
print("Fitting SPATIALBUFFER, pd = 0") # DO NOT DELETE/CHANGE - needed to extract acceptance rates
set.seed(seed)
res_spatial0 <- EpiBuffer::SpatialBuffers(mcmc_samples = mcmc_samples,
                                          y = y, 
                                          x = x, 
                                          w = w, 
                                          v = v,
                                          radius_range = c(0.00, max_radius),
                                          exposure_definition_indicator = exposure_indicator,
                                          exposure_dists = unique_ps_dists,
                                          p_d = 0,
                                          full_dists = full_dists,
                                          metrop_var_gamma = rep(metrop_var_gamma_p0, times = ncol(w)),
                                          metrop_var_phi_star = rep(metrop_var_phi_star, times = ncol(v)),
                                          metrop_var_rho_phi = metrop_var_rho_phi,
                                          likelihood_indicator = 0,
                                          trials = trials,
                                          waic_info_indicator = 1)
end_time <- Sys.time()
end_time - start_time

waic_spatial0 <- compute_waic(results = res_spatial0, burn_in = burnin, thin = thin)
diag_spatial0 <- mcmc_diagnostics_spatialbuffer(results = res_spatial0, burn_in = burnin, thin = thin)
metrics_spatial0 <- compute_metrics(posterior_samples = res_spatial0, 
                                    exposure_indicator = exposure_indicator,
                                    radius_true = radius_true, 
                                    theta_true = theta_true_unscaled, 
                                    unscale_posterior_thetas = TRUE,
                                    beta_true = beta_true, 
                                    gamma_true = gamma_true,
                                    exposure_true = exposure_true_unscaled, 
                                    n_ind = n_ind, 
                                    n_unique = n_unique, 
                                    unique_ps_dists = unique_ps_dists, 
                                    v = v, 
                                    burn_in = burnin, 
                                    thin = thin)
print(paste0("[SPATIAL0] Geweke z-range: ", paste(range(diag_spatial0$geweke_range), collapse = ", ")))
print(paste0("[SPATIAL0] Geweke count large: ", diag_spatial0$geweke_count_large))

res_spatial0$r <- NULL
res_spatial0$sigma2_epsilon <- NULL

########################################################
# Fit SPATIALBUFFER, pd = 1
########################################################
start_time <- Sys.time()
print("Fitting SPATIALBUFFER, pd = 1") # DO NOT DELETE/CHANGE - needed to extract acceptance rates
set.seed(seed)
res_spatial1 <- EpiBuffer::SpatialBuffers(mcmc_samples = mcmc_samples,
                                          y = y,
                                          x = x,
                                          w = w,
                                          v = v,
                                          radius_range = c(0.00, max_radius),
                                          exposure_definition_indicator = exposure_indicator,
                                          exposure_dists = unique_ps_dists,
                                          p_d = 1,
                                          full_dists = full_dists,
                                          metrop_var_gamma = rep(metrop_var_gamma_p1, times = ncol(w)),
                                          metrop_var_phi_star = rep(metrop_var_phi_star, times = ncol(v)),
                                          metrop_var_rho_phi = metrop_var_rho_phi,
                                          likelihood_indicator = 0,
                                          trials = trials,
                                          waic_info_indicator = 1
)
end_time <- Sys.time()
end_time - start_time

waic_spatial1 <- compute_waic(results = res_spatial1, burn_in = burnin, thin = thin)
diag_spatial1 <- mcmc_diagnostics_spatialbuffer(results = res_spatial1, burn_in = burnin, thin = thin)
metrics_spatial1 <- compute_metrics(posterior_samples = res_spatial1, 
                                    exposure_indicator = exposure_indicator,
                                    radius_true = radius_true, 
                                    theta_true = theta_true_unscaled, 
                                    unscale_posterior_thetas = TRUE,
                                    beta_true = beta_true, 
                                    gamma_true = gamma_true,
                                    exposure_true = exposure_true_unscaled, 
                                    n_ind = n_ind, 
                                    n_unique = n_unique, 
                                    unique_ps_dists = unique_ps_dists, 
                                    v = v, 
                                    burn_in = burnin, 
                                    thin = thin)
print(paste0("[SPATIAL1] Geweke z-range: ", paste(range(diag_spatial1$geweke_range), collapse = ", ")))
print(paste0("[SPATIAL1] Geweke count large: ", diag_spatial1$geweke_count_large))
#sink() # CLOSE SINK

res_spatial1$r <- NULL
res_spatial1$sigma2_epsilon <- NULL

################################################################################
# Extract final acceptance rates to save
################################################################################
temp_acceptances <- extract_final_acceptance_from_combined(log_file)

# Map model names to match original naming convention
name_map <- list(
  single = "SINGLEBUFFER",
  spatial0 = "SPATIALBUFFER, pd = 0",
  spatial1 = "SPATIALBUFFER, pd = 1"
)

# Remap and extract
final_acceptances <- lapply(names(name_map), function(name) temp_acceptances[[name_map[[name]]]])
names(final_acceptances) <- names(name_map)

################################################################################
# Save everything
################################################################################
# Save SINGLE results
all_single_metrics[["waic_metrics"]][1, ] <- unlist(waic_single)
all_single_metrics[["convergence_metrics"]][1, ] <- c(diag_single$n_eff_min, diag_single$n_eff_median, diag_single$geweke_count_large)
all_single_metrics[["radius_metrics"]][1, ] <- unlist(metrics_single[["radius_metrics"]])
all_single_metrics[["theta_metrics"]][1, ] <- unlist(metrics_single[["theta_metrics"]])
all_single_metrics[["exptheta_metrics"]][1, ] <- unlist(metrics_single[["exptheta_metrics"]])
all_single_metrics[["beta1_metrics"]][1, ] <- unlist(metrics_single[["beta1_metrics"]])
all_single_metrics[["final_metrop_acceptances"]][1, ] <- final_acceptances$single[["radius Acceptance"]]


# Save SPATIAL0 results
all_spatial0_metrics[["waic_metrics"]][1, ] <- unlist(waic_spatial0)
all_spatial0_metrics[["convergence_metrics"]][1, ] <- c(diag_spatial0$n_eff_min, diag_spatial0$n_eff_median, diag_spatial0$geweke_count_large)
all_spatial0_metrics[["radius_metrics"]][1, ] <- unlist(metrics_spatial0[["radius_metrics"]])
all_spatial0_metrics[["theta_metrics"]][1, ] <- unlist(metrics_spatial0[["theta_metrics"]])
all_spatial0_metrics[["exptheta_metrics"]][1, ] <- unlist(metrics_spatial0[["exptheta_metrics"]])
all_spatial0_metrics[["beta1_metrics"]][1, ] <- unlist(metrics_spatial0[["beta1_metrics"]])
all_spatial0_metrics[["gamma1_metrics"]][1, ] <- unlist(metrics_spatial0[["gamma1_metrics"]])
all_spatial0_metrics[["final_metrop_acceptances"]][1, ] <- c(
  final_acceptances$spatial0[["gamma Acceptance (min)"]],
  final_acceptances$spatial0[["gamma Acceptance (max)"]],
  final_acceptances$spatial0[["phi_star Acceptance (min)"]],
  final_acceptances$spatial0[["phi_star Acceptance (max)"]],
  final_acceptances$spatial0[["rho_phi Acceptance"]]
)

# Save SPATIAL0 results
all_spatial1_metrics[["waic_metrics"]][1, ] <- unlist(waic_spatial1)
all_spatial1_metrics[["convergence_metrics"]][1, ] <- c(diag_spatial1$n_eff_min, diag_spatial1$n_eff_median, diag_spatial1$geweke_count_large)
all_spatial1_metrics[["radius_metrics"]][1, ] <- unlist(metrics_spatial1[["radius_metrics"]])
all_spatial1_metrics[["theta_metrics"]][1, ] <- unlist(metrics_spatial1[["theta_metrics"]])
all_spatial1_metrics[["exptheta_metrics"]][1, ] <- unlist(metrics_spatial1[["exptheta_metrics"]])
all_spatial1_metrics[["beta1_metrics"]][1, ] <- unlist(metrics_spatial1[["beta1_metrics"]])
all_spatial1_metrics[["gamma1_metrics"]][1, ] <- unlist(metrics_spatial1[["gamma1_metrics"]])
all_spatial1_metrics[["final_metrop_acceptances"]][1, ] <- c(
  final_acceptances$spatial1[["gamma Acceptance (min)"]],
  final_acceptances$spatial1[["gamma Acceptance (max)"]],
  final_acceptances$spatial1[["phi_star Acceptance (min)"]],
  final_acceptances$spatial1[["phi_star Acceptance (max)"]],
  final_acceptances$spatial1[["rho_phi Acceptance"]]
)

# Combine everything 
sim_results <- list(
  true_values = all_true_values, 
  single_samples = res_single,
  single_metrics = all_single_metrics, 
  spatial0_samples = res_spatial0,
  spatial0_metrics = all_spatial0_metrics, 
  spatial1_samples = res_spatial1,
  spatial1_metrics = all_spatial1_metrics, 
  metrop_var_params = metrop_var_params 
)

# Save the results for this iteration
saveRDS(sim_results, file = file.path(sim_writedata_dir, 
                                      paste0("results_exposure", exposure_indicator, 
                                             "_simsetting", sim_setting,
                                             "_sim", sim_num,
                                             ".rds")))

################################################################################
# Plot results for all models
################################################################################
print("Plotting...")
plots_single <- plot_SingleBuffer_results_simdata(results = res_single,
                                                  radius_true = radius_true,
                                                  theta_true = theta_true_unscaled,
                                                  plot_title = "SingleBuffer",
                                                  save_plot = FALSE,
                                                  burn_in = burnin,
                                                  thin = thin)

plots_spatial0 <- plot_SpatialBuffer_results_simdata(results = res_spatial0,
                                                     pd_model = 0,
                                                     radius_true = radius_true,
                                                     theta_true = theta_true_unscaled,
                                                     theta_abline = FALSE,
                                                     radius_abline = TRUE,
                                                     plot_title = "SVBR-CE",
                                                     save_plot = FALSE,
                                                     burn_in = burnin,
                                                     thin = thin)
# Determine abline setting depending on sim_setting
if(sim_setting == 0 | sim_setting == 1 | sim_setting == 2){
  theta_abline_setting = FALSE
}else{theta_abline_setting = TRUE}
plots_spatial1 <- plot_SpatialBuffer_results_simdata(results = res_spatial1,
                                                     pd_model = 1,
                                                     radius_true = radius_true,
                                                     theta_true = theta_true_unscaled,
                                                     theta_abline = theta_abline_setting,
                                                     radius_abline = TRUE,
                                                     plot_title = "SVBR-VE, p=1",
                                                     save_plot = FALSE,
                                                     burn_in = burnin,
                                                     thin = thin)

plot_title <- sprintf("Results, Sim %s: Sim Data Setting = %s, Likelihood = 0, Exposure = %s",
                      sim_num, sim_setting, exposure_indicator)

plot_save_name <- paste0("results_exposure", exposure_indicator, 
                         "_simsetting", sim_setting,
                         "_sim", sim_num)

# Build and save combined plot
combined_plot <- gridExtra::grid.arrange(plots_single, 
                                         plots_spatial0, plots_spatial1,
                                         layout_matrix = rbind(c(1, 1), c(2, 3)),
                                         top = plot_title)


ggplot2::ggsave(paste0(plot_save_name, ".png"),
                plot = combined_plot,
                device = "png", 
                width = 40, height = 20, units = "cm", 
                path = sim_plots_dir)




