

# ==============================================================================
# Purpose:        Extract fit metrics from sim study results for single simsetting
#                 including mcmc diagnostics, waic, and thinned samples
#
# HPC Note:       This R script is formatted for execution on a high-performance 
#                 computing (HPC) cluster. It is intended to be submitted and run 
#                 via an accompanying .sh bash script (e.g., using SLURM). 
#                 The corresponding .sh script for this script is: 
#                 2
#
# Data Inputs:    simulation results (output from 2a_hpc_simstudy_realinputs.R), 
#                 (loaded from file.path(sim_writedata_dir, folder_name, paste0("simsetting", sim_setting)))                  
#
# Dependencies:   get_posterior_samples_radius()
#                 get_posterior_samples_theta()
#
# Data Outputs:  "results_AllMetricsPerSim_", NAME, ".rds"
#                "results_AllSimsThinnedData_", NAME, ".rds"
# ==============================================================================

# sherlock path
if(dir.exists("/home/users/saskiaco")){
  project_root <- file.path("/scratch/users/saskiaco/buffer_uncertainty")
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
  
}

library(stringr)
library(dplyr)
library(tidyr)
library(future.apply)  # for parallel apply

##################################
# Read ARGUMENTS & Set BASE PARAMS 
##################################
n_workers <- max(1, as.integer(Sys.getenv("SLURM_CPUS_PER_TASK")) - 1)
print(paste0("Using n_workers = ", n_workers))

args <- commandArgs(trailingOnly = TRUE)

exposure_indicator <- as.numeric(args[1])
print(paste0("exposure_indicator = ", exposure_indicator))

sim_setting <- as.numeric(args[2])
print(paste0("sim_setting = ", sim_setting))

mcmc_samples <- as.numeric(args[3])
burnin <- as.numeric(args[4])
thin <- as.numeric(args[5])

folder_name <- as.character(args[6])
print(paste0("folder name = ", folder_name))

data_path <- file.path(sim_writedata_dir, folder_name, paste0("simsetting", sim_setting))
NAME <- paste0("exposure", exposure_indicator, "_simsetting", sim_setting)

##################################
# Load simulation results
##################################
result_files <- list.files(data_path, 
                           pattern = paste0("^results_exposure", exposure_indicator, 
                                            "_simsetting", sim_setting, 
                                            "_sim[0-9]+\\.rds$"), full.names = TRUE)
if (length(result_files) == 0) {
  stop(paste("No results found for", sim_setting))
}

##################################
# Process files in parallel 
##################################
model_names <- c("single", "spatial0", "spatial1")

metrics_per_sim <- list()
data_list_by_sim_id <- list()

plan(multisession, workers = n_workers) 
results <- future_lapply(result_files, function(file) {
  print(file)
  data <- readRDS(file)
  sim_id <- str_extract(file, "sim\\d+")  # Extract simulation ID
  
  # Store metrics per file
  per_file_metrics <- list()
  
  for (model in model_names) {
    model_metrics <- data[[paste0(model, "_metrics")]]
    
    for (metric in names(model_metrics)) {
      metrics_with_sim_id <- data.frame(model_metrics[[metric]],
                                        sim_id = sim_id,
                                        model = model,
                                        stringsAsFactors = FALSE)
      per_file_metrics[[metric]] <- bind_rows(per_file_metrics[[metric]], 
                                              metrics_with_sim_id)
    }
  }
  
  # remove burnin and thin
  radius_thinned <- get_posterior_samples_radius(data[[paste0(model, "_samples")]]$radius, 
                                                 burn_in = burnin, 
                                                 thin = thin)
  theta_thinned <- get_posterior_samples_theta(data[[paste0(model, "_samples")]]$theta, 
                                               burn_in = burnin, 
                                               thin = thin, 
                                               m_max = data[["true_values"]]$exposure_scale)
  
  # Thin other var: 
  beta_df <- data.frame(t(data[[paste0(model, "_samples")]]$beta))
  colnames(beta_df) <- paste0("beta", (seq(1:ncol(beta_df))-1))
  
  eta_df <- data.frame(t(data[[paste0(model, "_samples")]]$eta))
  colnames(eta_df) <- paste0("eta.fitted", (seq(1:ncol(eta_df))-1))
  
  if(!is.null(data[[paste0(model, "_samples")]]$gamma)){
    gamma_df <- data.frame(t(data[[paste0(model, "_samples")]]$gamma))
    colnames(gamma_df) <- paste0("gamma", (seq(1:ncol(gamma_df))-1))
  }
  
  if(!is.null(data[[paste0(model, "_samples")]]$rho_phi)){
    rho_phi_df <- data.frame(data[[paste0(model, "_samples")]]$rho_phi)
    colnames(rho_phi_df) <- paste0("rhophi", (seq(1:ncol(rho_phi_df))-1))
  }
  
  if(!is.null(data[[paste0(model, "_samples")]]$gamma)){
    othervar_thinned <- cbind(beta_df, eta_df, gamma_df, rho_phi_df)
  }else{
    othervar_thinned <- cbind(beta_df, eta_df)
  }
  
  othervar_thinned$mcmc_iteration <- seq(1, nrow(othervar_thinned))
  keep_set <- seq((burnin + 1), mcmc_samples, thin)
  othervar_thinned <- othervar_thinned[keep_set, ] 
  
  data_thinned <- list(radius = radius_thinned, 
                       theta = theta_thinned, 
                       othervar = othervar_thinned)
  
  # Return both metrics and data for later assembly
  list(sim_id = sim_id, metrics = per_file_metrics, data = data_thinned)
})
plan(sequential) 

############################################
# Split combined results into separate lists
###########################################
metrics_per_sim <- lapply(results, function(x) x$metrics)
data_list_by_sim_id <- setNames(lapply(results, function(x) x$data),
                                sapply(results, function(x) x$sim_id))

###################################
# Combine all files' metrics
##################################
all_metric_names <- names(metrics_per_sim[[1]])
all_metrics <- list()

for (metric in all_metric_names) {
  all_metrics[[metric]] <- bind_rows(lapply(metrics_per_sim, function(x) x[[metric]]))
}

###################################
# Save 
##################################
saveRDS(all_metrics, file.path(data_path, paste0("results_AllMetricsPerSim_", NAME, ".rds")))
saveRDS(data_list_by_sim_id, file.path(data_path, paste0("results_AllSimsThinnedData_", NAME, ".rds")))


