
readdata_dir <- file.path("/Users/saskiacomess/Documents/GitHub/buffer__uncertainty/data/clean")

load(file.path(readdata_dir, 
               "CLEANENV_09132024_model_input_data_spatialbuffer_binomialANC_WcovarFALSE_gridsize638_fulldistsdiv1e6_gis_no_na.rds"))
full_dists_real <- full_dists
exposure_real <- model_exposure
radius_seq_real <- radius_seq
trials_real <- trials
w_real <- w
x_real <- x
y_real <- y

load(file.path(readdata_dir, "JW_10042024_saskia_sim.RData"))
full_dists_sim <- full_dists
exposure_sim <- model_exposure
radius_seq_sim <- radius_seq
trials_sim <- trials
w_sim <- w
x_sim <- x
y_sim <- y

rm(full_dists, model_exposure, radius_seq, trials, w, x, y)

# List of combinations for y, x, exposure, w, full_dists, and trials
combinations <- list(
  list(y = y_sim, x = x_sim, exposure = exposure_sim, w = w_sim, full_dists = full_dists_sim, trials = trials_sim),
  list(y = y_sim, x = x_sim, exposure = exposure_sim, w = w_sim, full_dists = full_dists_real, trials = trials_sim),
  list(y = y_sim, x = x_sim, exposure = exposure_sim, w = w_real, full_dists = full_dists_sim, trials = trials_sim),
  list(y = y_sim, x = x_sim, exposure = exposure_sim, w = w_real, full_dists = full_dists_real, trials = trials_sim),
  list(y = y_sim, x = x_sim, exposure = exposure_real, w = w_sim, full_dists = full_dists_sim, trials = trials_sim),
  list(y = y_sim, x = x_sim, exposure = exposure_real, w = w_sim, full_dists = full_dists_real, trials = trials_sim),
  list(y = y_sim, x = x_sim, exposure = exposure_real, w = w_real, full_dists = full_dists_sim, trials = trials_sim),
  list(y = y_sim, x = x_sim, exposure = exposure_real, w = w_real, full_dists = full_dists_real, trials = trials_sim),
  list(y = y_sim, x = x_real, exposure = exposure_sim, w = w_sim, full_dists = full_dists_sim, trials = trials_sim),
  list(y = y_sim, x = x_real, exposure = exposure_sim, w = w_sim, full_dists = full_dists_real, trials = trials_sim),
  list(y = y_sim, x = x_real, exposure = exposure_sim, w = w_real, full_dists = full_dists_sim, trials = trials_sim),
  list(y = y_sim, x = x_real, exposure = exposure_sim, w = w_real, full_dists = full_dists_real, trials = trials_sim),
  list(y = y_sim, x = x_real, exposure = exposure_real, w = w_sim, full_dists = full_dists_sim, trials = trials_sim),
  list(y = y_sim, x = x_real, exposure = exposure_real, w = w_sim, full_dists = full_dists_real, trials = trials_sim),
  list(y = y_sim, x = x_real, exposure = exposure_real, w = w_real, full_dists = full_dists_sim, trials = trials_sim),
  list(y = y_sim, x = x_real, exposure = exposure_real, w = w_real, full_dists = full_dists_real, trials = trials_sim),
  
  list(y = y_real, x = x_sim, exposure = exposure_sim, w = w_sim, full_dists = full_dists_sim, trials = trials_real),
  list(y = y_real, x = x_sim, exposure = exposure_sim, w = w_sim, full_dists = full_dists_real, trials = trials_real),
  list(y = y_real, x = x_sim, exposure = exposure_sim, w = w_real, full_dists = full_dists_sim, trials = trials_real),
  list(y = y_real, x = x_sim, exposure = exposure_sim, w = w_real, full_dists = full_dists_real, trials = trials_real),
  list(y = y_real, x = x_sim, exposure = exposure_real, w = w_sim, full_dists = full_dists_sim, trials = trials_real),
  list(y = y_real, x = x_sim, exposure = exposure_real, w = w_sim, full_dists = full_dists_real, trials = trials_real),
  list(y = y_real, x = x_sim, exposure = exposure_real, w = w_real, full_dists = full_dists_sim, trials = trials_real),
  list(y = y_real, x = x_sim, exposure = exposure_real, w = w_real, full_dists = full_dists_real, trials = trials_real),
  list(y = y_real, x = x_real, exposure = exposure_sim, w = w_sim, full_dists = full_dists_sim, trials = trials_real),
  list(y = y_real, x = x_real, exposure = exposure_sim, w = w_sim, full_dists = full_dists_real, trials = trials_real),
  list(y = y_real, x = x_real, exposure = exposure_sim, w = w_real, full_dists = full_dists_sim, trials = trials_real),
  list(y = y_real, x = x_real, exposure = exposure_sim, w = w_real, full_dists = full_dists_real, trials = trials_real),
  list(y = y_real, x = x_real, exposure = exposure_real, w = w_sim, full_dists = full_dists_sim, trials = trials_real),
  list(y = y_real, x = x_real, exposure = exposure_real, w = w_sim, full_dists = full_dists_real, trials = trials_real),
  list(y = y_real, x = x_real, exposure = exposure_real, w = w_real, full_dists = full_dists_sim, trials = trials_real),
  list(y = y_real, x = x_real, exposure = exposure_real, w = w_real, full_dists = full_dists_real, trials = trials_real)
)

# Prepare an empty data frame to store the results
results_df <- data.frame(y_type = character(), 
                         x_type = character(),
                         exposure_type = character(),
                         w_type = character(),
                         full_dists_type = character(),
                         trials_type = character(),
                         mean_neg_two_loglike = numeric(),
                         stringsAsFactors = FALSE)

# Iterate over each combination
for (i in seq_along(combinations)) {
  # Print the current iteration number to track progress
  print(paste("Running combination", i, "of", length(combinations)))
  
  # Extract the components from each combination
  comb <- combinations[[i]]
  y <- comb$y
  x <- comb$x
  exposure <- comb$exposure
  w <- comb$w
  full_dists <- comb$full_dists
  trials <- comb$trials
  
  library(EpiBuffer)
  set.seed(456)
  # Fit the model using SpatialBuffers
  results <- SpatialBuffers(mcmc_samples = 100,
                            y = y,
                            x = x,
                            radius_seq = radius_seq_real,  # Assuming radius_seq_real is constant
                            exposure = exposure,
                            w = w,
                            full_dists = full_dists,
                            metrop_var_rho_theta = 1.0,
                            metrop_var_gamma = rep(0.01, 2),
                            metrop_var_phi_star = rep(0.01, 638),
                            metrop_var_rho_phi = 0.15,
                            likelihood_indicator = 0,
                            trials = trials)
  
  # Calculate the mean of neg_two_loglike
  mean_neg_two_loglike <- mean(results$neg_two_loglike)
  
  # Record the combination used and the result
  results_df <- rbind(results_df, 
                      data.frame(y_type = ifelse(identical(y, y_sim), "sim", "real"),
                                 x_type = ifelse(identical(x, x_sim), "sim", "real"),
                                 exposure_type = ifelse(identical(exposure, exposure_sim), "sim", "real"),
                                 w_type = ifelse(identical(w, w_sim), "sim", "real"),
                                 full_dists_type = ifelse(identical(full_dists, full_dists_sim), "sim", "real"),
                                 trials_type = ifelse(identical(trials, trials_sim), "sim", "real"),
                                 mean_neg_two_loglike = mean_neg_two_loglike))
}

# Print or save the results
#print(results_df)
write.csv(results_df, 
          file.path("/Users/saskiacomess/Documents/GitHub/buffer__uncertainty/output/model_fit_results/real_vs_sim_dat_test_results_slclaptop.csv"), 
          row.names = TRUE)

results_laptop <- results_df
results_pc <- read.csv("/Users/saskiacomess/Documents/GitHub/buffer__uncertainty/output/model_fit_results/real_vs_sim_dat_test_results_GISPC.csv")[,-1]

library(dplyr)
results_combined <- inner_join(
  results_laptop, 
  results_pc, 
  by = c("y_type", "x_type", "exposure_type", "w_type", "full_dists_type", "trials_type"),
  suffix = c("_laptop", "_pc")  # Add suffixes to distinguish between the two sources
)

results_combined <- results_combined %>%
  mutate(results_agree_strict = ifelse(mean_neg_two_loglike_laptop == mean_neg_two_loglike_pc, 1, 0))

# Define a small tolerance
tolerance <- 1e-5  # Adjust this value based on your precision needs

# Add a column 'results_agree' to indicate if the values from laptop and PC are approximately the same
results_combined <- results_combined %>%
  mutate(results_agree_tolerance = ifelse(abs(mean_neg_two_loglike_laptop - mean_neg_two_loglike_pc) < tolerance, 1, 0))

write.csv(results_combined, 
          file.path("/Users/saskiacomess/Documents/GitHub/buffer__uncertainty/output/model_fit_results/real_vs_sim_dat_test_results_COMBINED.csv"), 
          row.names = TRUE)


# results<-SpatialBuffers(mcmc_samples = 100,
#         
#                         y = y_real,
#                         
#                         x = x_real,
#                         
#                         radius_seq = radius_seq_real,
#                         
#                         exposure = model_exposure_real,
#                         
#                         w = w,
#                         
#                         full_dists = full_dists,
#                         
#                         metrop_var_rho_theta = 1.0,
#                         
#                         metrop_var_gamma = rep(0.01, 2),
#                         
#                         metrop_var_phi_star = rep(0.01, 638),
#                         
#                         metrop_var_rho_phi = 0.15,
#                         
#                         likelihood_indicator = 0,
#                         
#                         trials = trials_real_numeric)
# 
# mean(results$neg_two_loglike)