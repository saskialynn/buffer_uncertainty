
# ==============================================================================
# Purpose:        Fit EpiBuffer::SpatialBuffers model on Toliara Province data  
#                 to investigate the relationship between distance to health 
#                 facilities and odds of receiving ≥4 ANC visits
#
# HPC Note:       This R script is formatted for execution on a high-performance 
#                 computing (HPC) cluster. It is intended to be submitted and run 
#                 via an accompanying .sh bash script (e.g., using SLURM). 
#                 The corresponding .sh script for this script is: 
#                 6a_run_fit_SpatialBuffers.sh
#
# Data Inputs:    Pre-formatted data suitable for EpiBuffer::SpatialBuffers fxn
#
# Dependencies:   compute_waic()
#                 mcmc_diagnostics_spatialbuffer()
#                 EpiBuffer::SpatialBuffers()
#
# Data Outputs:   Model results from fitting the SpatialBuffers function
# ==============================================================================

#########
# Setup
#########
library(EpiBuffer)
library(tools)
library(sf)

# HPC path
if(dir.exists("/home/users/saskiaco")){
  current_directory <- getwd()
  project_root <- file.path(current_directory, "buffer_uncertainty")
  readdata_dir <- file.path(project_root, "data/clean")
  writedata_dir <- file.path(project_root, "output/model_fit_results")
  analysis_dir <- file.path(project_root, "code/analysis")
  plots_dir <- file.path(project_root, "output/plots")
  
  job_id <- Sys.getenv("SLURM_JOB_ID")
  job_prefix <- paste0("Sherlock", job_id)
  
  source(file.path(analysis_dir, "EpiBuffer_waic_fxns.R"))
  source(file.path(analysis_dir, "EpiBuffer_mcmcdiagnostics_fxns.R"))
  source(file.path(analysis_dir, "EpiBuffer_visualizeresults_fxns.R"))
}

################################## 
# Read ARGUMENTS & Set BASE PARAMS 
################################## 
args <- commandArgs(trailingOnly = TRUE)

model_input_name <- as.character(args[1])
print(paste0("model_input = ", model_input_name))

model_input_basename <- tools::file_path_sans_ext(model_input_name)

# Load data
model_input_spatial <- readRDS(file.path(readdata_dir, model_input_name))

# Set parameters 
n_w <- ncol(model_input_spatial$w)
n_grid <- length(model_input_spatial$grid_sample)

metrop_var_gamma <- as.numeric(args[2])
print(paste0("metrop_var_gamma = ", metrop_var_gamma))
metrop_var_gamma <- rep(metrop_var_gamma, n_w)

metrop_var_phi_star <- as.numeric(args[3])
print(paste0("metrop_var_phi_star = ", metrop_var_phi_star))
metrop_var_phi_star <- rep(metrop_var_phi_star, n_grid)

metrop_var_rho_phi <- as.numeric(args[4])
print(paste0("metrop_var_rho_phi = ", metrop_var_rho_phi))

mcmc_samples <- as.numeric(args[5])
print(paste0("mcmc_samples = ", mcmc_samples))

# define other indicators: exposure, radius_range, seed, optional_name_addition
exposure_definition_indicator <- as.numeric(args[6])
print(paste0("exposure_definition_indicator = ", exposure_definition_indicator))

radius_range_lower <- as.numeric(args[7])
radius_range_upper <- as.numeric(args[8])
print(paste0("radius_range_lower = ", radius_range_lower))
print(paste0("radius_range_upper = ", radius_range_upper))

p_d <- as.numeric(args[9])
print(paste0("p_d = ", p_d))

seed <- as.numeric(args[10])
print(paste0("seed = ", seed))

optional_name_addition <- as.character(args[11])
if(is.na(optional_name_addition) | optional_name_addition == "NA") optional_name_addition = ""
print(paste0("optional_name_addition = ", optional_name_addition))

burnin <- as.numeric(args[12])
print(paste0("burn_in = ", burnin))

thin <- as.numeric(args[13])
print(paste0("thin = ", thin))

########################### 
# Filter Exposure Sources 
############################
exposure_dists_small <- model_input_spatial$exposure_dists[, 
                                                           !apply(model_input_spatial$exposure_dists > radius_range_upper, 
                                                                  2, 
                                                                  all)]
print(paste0("ncol(exposure_dist_small) = ", ncol(exposure_dists_small)))

########################### 
# Make Save Names 
############################
save_name <- sprintf("%s_%s_likelihood%s_exposure%s_pd%s_mcmcsamples%s_seed%s_SpatialBufferIndividualResults%s.rds",
                     job_prefix,
                     model_input_basename,
                     model_input_spatial$likelihood_indicator,
                     exposure_definition_indicator, 
                     p_d,
                     mcmc_samples, 
                     seed, 
                     optional_name_addition)

########################### 
# Fit SpatialBuffer Model 
############################
start_time <- Sys.time()
print("Running SpatialBuffer model...")
set.seed(seed)
results_spatial <- EpiBuffer::SpatialBuffers(mcmc_samples = mcmc_samples, 
                                             y = as.matrix(model_input_spatial$y), 
                                             x = as.matrix(model_input_spatial$x), # scaled
                                             w = as.matrix(model_input_spatial$w), # scaled
                                             v = as.matrix(model_input_spatial$v),
                                             radius_range = c(radius_range_lower, radius_range_upper), 
                                             exposure_definition_indicator = exposure_definition_indicator,
                                             exposure_dists = exposure_dists_small, # distance from exposure sources to locations
                                             p_d = p_d,
                                             full_dists = model_input_spatial$full_dists, # distance between locations (+ grid)
                                             trials = model_input_spatial$trials,
                                             likelihood_indicator = model_input_spatial$likelihood_indicator,
                                             metrop_var_gamma = metrop_var_gamma,
                                             metrop_var_phi_star = metrop_var_phi_star, 
                                             metrop_var_rho_phi= metrop_var_rho_phi, 
                                             waic_info_indicator = 1
) 
end_time <- Sys.time()
end_time - start_time

print("mean negative two log likelihood:")
mean(results_spatial$neg_two_loglike)

########################################
# Compute Model Fit & MCMC Diagnostics 
########################################
waic <- unlist(compute_waic(results = results_spatial,
                            burn_in = burnin, 
                            thin = thin))
print(paste0("WAIC = ", waic["waic"]))
print(paste0("pWAIC = ", waic["pwaic"]))

mcmc_diagnostics <- mcmc_diagnostics_spatialbuffer(results = results_spatial,
                                                   burn_in = burnin,
                                                   thin = thin)
print(paste0("n_eff_min = ", mcmc_diagnostics$n_eff_min))
print(paste0("n_eff_median = ", mcmc_diagnostics$n_eff_median))
print("geweke_range = ")
print(mcmc_diagnostics$geweke_range)
print(paste0("geweke_count_large = ", mcmc_diagnostics$geweke_count_large))

# save model fit results
results_spatial_w_diagnostics <- list(results = results_spatial, 
                                      waic = waic,
                                      mcmc_diagnostics = mcmc_diagnostics)

########################### 
# Save Model Fit Results 
############################
saveRDS(results_spatial_w_diagnostics, 
        file = file.path(writedata_dir, save_name))


