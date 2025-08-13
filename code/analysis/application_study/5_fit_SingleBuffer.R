
# ==============================================================================
# Purpose: 			Fit EpiBuffer::SingleBuffer model on Toliaria Province data
#               to investigate relationship between distance to health facilities
#               and odds of recieivng >=4 ANC visits
# Data inputs: 	
#              Pre-formatted data suitable for EpiBuffer::SingleBuffer function
# Data outputs: 
#             Model results from fitting the SingleBuffers function
# ==============================================================================

###############
# Setup
###############
library(here)
library(EpiBuffer)

source(here("setup_header.R"))
source(file.path(analysis_dir, "EpiBuffer_waic_fxns.R"))
source(file.path(analysis_dir, "EpiBuffer_mcmcdiagnostics_fxns.R"))
source(file.path(analysis_dir, "EpiBuffer_visualizeresults_fxns.R"))
source(file.path(analysis_dir, "application_study/application_results_lookup_tables.R"))

######################
# GLOBAL PARAMETERS
######################
model_xw_type <- "x_adjusted_NOwts_w_urbanrural"
seed <- 1234
mcmc_samples <- 550000
burnin <- 50000
thin <- 50
radius_range_lower <- 0
radius_range_upper <- 20
radius_range <- c(radius_range_lower, radius_range_upper)
likelihood_indicator <- 0

#############
# Load data
#############
model_input_name <- model_input_lookup[model_xw_type]
model_input_basename <- tools::file_path_sans_ext(model_input_name)
model_input <- readRDS(file.path(cleandata_dir, model_input_name))

########################
# Fitting SingleBuffer
########################
exposure_indicators <- c(0, 1)
metrop_var_radius <- c(3.5, 3.5)

# extract all of the list items from model_input
list2env(model_input, envir = .GlobalEnv)

# save acceptance rates (printed to console) to txt file
sink(file.path(results_dir, model_xw_type, 
               paste0(model_input_basename, 
                      "_SingleBuffer_AcceptanceRates_seed", seed, 
                      ".txt")), split = TRUE)
var_index <- 1

for (e in 1:length(exposure_indicators)) {
  
  exposure_indicator <- exposure_indicators[e]
  
  # Update exposure_dists
  filtered_exposure_dists <- exposure_dists[, !apply(exposure_dists > radius_range_upper, 2, all)]
  
  # Print the current combination of parameters
  cat("Fitting model with radius_range_upper =", radius_range_upper,
      ", exposure_definition_indicator =", exposure_indicator,
      "metrop_var_radius =", metrop_var_radius[var_index], "\n")
  
  # Fit model
  start_time <- Sys.time()
  
  set.seed(seed)
  
  results <- SingleBuffer(mcmc_samples = mcmc_samples,
                          y = y,
                          x = x,
                          v = v,
                          radius_range = radius_range,
                          exposure_definition_indicator = exposure_indicator,
                          exposure_dists = filtered_exposure_dists,
                          metrop_var_radius = metrop_var_radius[var_index],
                          likelihood_indicator = likelihood_indicator,
                          trials = trials,
                          waic_info_indicator = 1)
  end_time <- Sys.time()
  
  print(end_time - start_time)
  
  # compute diagnostics and create plots
  print("Computing WAIC")
  waic <- unlist(compute_waic(results, burn_in = burnin, thin = thin))
  print(waic)
  
  print("Computing MCMC Diagnostics ")
  mcmc_diagnostics <- mcmc_diagnostics_singlebuffer(results,
                                                    burn_in = burnin,
                                                    thin = thin)
  print(mcmc_diagnostics)
  
  print("Plotting")
  results_name <- sprintf("%s_likelihood%s_exposure%s_mcmcsamples%s_seed%s_SingleBufferIndividualResults.rds",
                          model_input_basename,
                          likelihood_indicator,
                          exposure_indicator, 
                          mcmc_samples, 
                          seed)
  
  plots <- plot_SingleBuffer_results_realdata(results = results,
                                              plot_title = results_name,
                                              save_string = results_name,
                                              burn_in = burnin,
                                              thin = thin)
  # Save results
  results_save_name <- results_name
  
  results_full <- list(
    results = results,
    waic = waic,
    mcmc_diagnostics = mcmc_diagnostics,
    parameters = list(
      radius_range_upper = radius_range_upper,
      exposure_definition_indicator = exposure_indicator,
      metrop_var_radius = metrop_var_radius[var_index]
    ),
    runtime = end_time - start_time
  )
  
  save_path_exp <- file.path(results_dir, 
                             model_xw_type, 
                             paste0("Exposure", exposure_indicator), 
                             "SingleBuffer")
  
  saveRDS(results_full,
          file = file.path(save_path_exp,
                           results_save_name))
  
  var_index <- var_index + 1
}
sink()

##########################################
# Compute and save posterior summaries
##########################################
exposure_indicators <- c(0, 1)

# Loop over exposures types
for(exposure_indicator in exposure_indicators){
  print(exposure_indicator)
  results_basename <- paste0(model_input_basename,
                             "_likelihood0_exposure", exposure_indicator, 
                             "_mcmcsamples550000_seed1234_SingleBufferIndividualResults.rds")
  save_path_exp <- file.path(results_dir, 
                             model_xw_type, 
                             paste0("Exposure", exposure_indicator), 
                             "SingleBuffer")
  
  results_full <- readRDS(file.path(save_path_exp, results_basename))
  results <- results_full$results
  
  radius_samples <- get_posterior_samples_radius(results$radius, 
                                                 burn_in = burnin, 
                                                 thin = thin)
  
  theta_samples <- get_posterior_samples_theta(results$theta, 
                                               m_max = results$exposure_scale,
                                               burn_in = burnin, 
                                               thin = thin)
  
  othervar_samples <- get_posterior_samples_othervar(results, 
                                                     model_input,
                                                     exposure_indicator = exposure_indicator,
                                                     burn_in = burnin, 
                                                     thin = thin, 
                                                     radius_range = radius_range)
  
  all_samples <- list(waic = results_full$waic, 
                      mcmc_diagnostics = results_full$mcmc_diagnostics, 
                      radius_thinned_samples = radius_samples,
                      theta_thinned_samples = theta_samples, 
                      othervar_thinned_samples = othervar_samples$allvar_thinned_samples, 
                      exposure_thinned_samples = othervar_samples$exposure_thinned_samples,
                      exp_theta_thinned_samples = othervar_samples$exp_theta_thinned_samples, 
                      exposure_scale = results$exposure_scale)
  
  ########################### Make Save Names ############################
  # Create the save_name by appending the exposure_type and the date
  save_name <- sprintf("%s_POSTERIOR_SUMMARIES.rds",
                       tools::file_path_sans_ext(results_basename))
  
  ########################### Save Model Fit Results ############################
  saveRDS(all_samples, 
          file = file.path(save_path_exp, save_name))
}






