
# ==============================================================================
# Purpose:        Summarize results from EpiBuffer::SpatialBuffers model
#
# HPC Note:       This R script is formatted for execution on a high-performance 
#                 computing (HPC) cluster. It is intended to be submitted and run 
#                 via an accompanying .sh bash script (e.g., using SLURM). 
#                 The corresponding .sh script for this script is: 
#                 6b_run_summarize_SpatialBuffers.sh
#
# Data Inputs:    
#                 Results (output) from SpatialBuffers model
#
# Dependencies:   compute_waic()
#                 mcmc_diagnostics_spatialbuffer()
#                 get_posterior_samples_radius()
#                 get_posterior_samples_theta()
#                 get_posterior_samples_othervar()
# Data Outputs:   
#                 Model fit statistics and thinned samples, saved 
#                 as model_input_name_POSTERIOR_SUMMARIES.rds
# ==============================================================================

#########
# Setup
#########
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
  source(file.path(analysis_dir, "EpiBuffer_resultssummary_fxns.R"))
}

################################## 
# Read ARGUMENTS & Set BASE PARAMS 
################################## 
args <- commandArgs(trailingOnly = TRUE)

results_name <- as.character(args[1])
print(paste0("results_name = ", results_name))
results_basename <- tools::file_path_sans_ext(results_name)

model_input_name <- as.character(args[2])
print(paste0("model_input_name = ", model_input_name))
results_basename <- tools::file_path_sans_ext(results_name)

# Load data
results_list <- readRDS(file.path(writedata_dir, results_name))
results <- results_list$results
model_input <- readRDS(file.path(readdata_dir, model_input_name))

burnin <- as.numeric(args[3])
print(paste0("burnin = ", burnin))
thin <- as.numeric(args[4])
print(paste0("thin = ", thin))

radius_lower <- as.numeric(args[5])
radius_upper <- as.numeric(args[6])
radius_range <- c(radius_lower, radius_upper)
exposure_definition_indicator <- as.numeric(args[7])
p_d <- as.numeric(args[8])

########################################
# Compute Model Fit & MCMC Diagnostics 
########################################
# re-compute in case different burnin or thin desired
waic <- unlist(compute_waic(results = results,
                            burn_in = burnin, 
                            thin = thin))
print(paste0("WAIC = ", waic["waic"]))
print(paste0("pWAIC = ", waic["pwaic"]))

mcmc_diagnostics <- mcmc_diagnostics_spatialbuffer(results = results,
                                                   burn_in = burnin,
                                                   thin = thin)
print(paste0("n_eff_min = ", mcmc_diagnostics$n_eff_min))
print(paste0("n_eff_median = ", mcmc_diagnostics$n_eff_median))
print("geweke_range = ")
print(mcmc_diagnostics$geweke_range)
print(paste0("geweke_count_large = ", mcmc_diagnostics$geweke_count_large))

########################################
# Compute Posterior Summaries 
########################################
radius_samples <- get_posterior_samples_radius(results$radius, 
                                               burn_in = burnin, 
                                               thin = thin)

theta_samples <- get_posterior_samples_theta(results$theta, 
                                             m_max = results$exposure_scale,
                                             burn_in = burnin, 
                                             thin = thin)

othervar_samples <- get_posterior_samples_othervar(results, 
                                                   model_input,
                                                   exposure_indicator = exposure_definition_indicator,
                                                   burn_in = burnin, 
                                                   thin = thin, 
                                                   radius_range = radius_range)

all_samples <- list(waic = waic, 
                    mcmc_diagnostics = mcmc_diagnostics, 
                    radius_thinned_samples = radius_samples,
                    theta_thinned_samples = theta_samples, 
                    othervar_thinned_samples = othervar_samples$allvar_thinned_samples, 
                    exposure_thinned_samples = othervar_samples$exposure_thinned_samples,
                    exp_theta_thinned_samples = othervar_samples$exp_theta_thinned_samples, 
                    exposure_scale = results$exposure_scale)

########################### 
# Save Model Fit Results
############################
save_name <- sprintf("%s_POSTERIOR_SUMMARIES.rds",
                     results_basename)

saveRDS(all_samples, file = file.path(writedata_dir, save_name))







