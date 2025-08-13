# EpiBuffer Output Helper Functions: Calculate WAIC ----
# PURPOSE: 
#   Helper functions to calculate WAIC from outputs of EpiBuffer models
# DEPENDENCIES: 
#   none

#################
# WAIC Calculation
#################
compute_waic <- function(results, 
                         burn_in, 
                         thin){
  mcmc_samples <- length(results$r)
  
  keep_set <- seq((burn_in + 1), mcmc_samples, thin)
  
  piece <- results$log_density[,keep_set]
  
  llpd <- sum(log(rowMeans(exp(piece)))) # Gelman (2013), (eq 5)
  
  PWAIC_2 <- sum(apply(piece, 1, var)) # Gelman 2013, (eq 11)
  
  WAIC_2 <- -2*(llpd - PWAIC_2)
  return(list(waic = WAIC_2, pwaic = PWAIC_2))
}

# -----------------------------------------------------------------------------#
## COMPUTE_WAIC ----
# PURPOSE:
#   Compute WAIC based on output from EpiBuffer model.
#   This function works on raw output - EpiBuffer functions have since been updated
#   to provide precomputed log_density, to make WAIC calculation easier - use
#   compute_waic() for that output
# INPUT:
#   results:        list, output from EpiBuffer::SpatialBuffers() or SingleBuffer()
#   input:          list, input data for EpiBuffer model
#   exposure_definition_indicator: Integer indicator (0, 1, 2), specifying exposure type:
#                                  0: Cumulative counts.
#                                  1: Spherical correlation.
#                                  2: Binary exposure.
#   b_radius:       Numeric, maximum possible radius.
#   mcmc_samples:   Numeric, number of mcmc samples used to produce results
#   buffer_type:    Character, specifying buffer type:
#                                  "single": SingleBuffer() model
#                                  "spatial": SpatialBuffers() model
#   burn_in:        Numeric, number of burn in iterations to use on results
#   thin:           Numeric, thinning factor to use on results
# DEPENDENCIES:
#   compute_max_exp()
#   compute_exposure()
# OUTPUT:
#   Numeric vector of exposure value for each individual.
# -----------------------------------------------------------------------------#
# source(file.path(analysis_dir, "EpiBuffer_resultssummary_fxns.R"))
# 
# compute_waic_from_scratch <- function(results, 
#                                       input,
#                                       exposure_definition_indicator,
#                                       b_radius,
#                                       mcmc_samples, 
#                                       buffer_type, 
#                                       burn_in, 
#                                       thin){
#   # Input validation
#   if (!is.list(results) || !is.list(input)) {
#     stop("'results' and 'input' must be lists.")
#   }
#   if (!is.numeric(exposure_definition_indicator) || 
#       !exposure_definition_indicator %in% c(0, 1, 2)) {
#     stop("'exposure_definition_indicator' must be 0, 1, or 2.")
#   }
#   if (!is.numeric(b_radius) || b_radius <= 0) {
#     stop("'b_radius' must be a positive number.")
#   }
#   if (!is.numeric(mcmc_samples) || mcmc_samples <= 0) {
#     stop("'mcmc_samples' must be a positive number.")
#   }
#   if (!is.character(buffer_type) || !buffer_type %in% c("single", "spatial")) {
#     stop("'buffer_type' must be either 'single' or 'spatial'.")
#   }
#   if (!is.numeric(burn_in) || burn_in < 0 || burn_in >= mcmc_samples) {
#     stop("'burn_in' must be a non-negative number less than 'mcmc_samples'.")
#   }
#   if (!is.numeric(thin) || thin <= 0) {
#     stop("'thin' must be a positive number.")
#   }
#   
#   # Extract desired variables from input list
#   n_ind <- nrow(input$x)
#   likelihood_indicator <- input$likelihood_indicator # 0 = Binomial, 1 = Gaussian, 2 = Negative Binomial 
#   x <- input$x
#   y <- input$y
#   trials <- input$trials
#   offset <- ifelse(is.null(input$offset), rep(0, n_ind), input$offset)
#   
#   # Extract desired variables from results list
#   betas <- as.matrix(t(results$beta)) # rows = mcmc_iterations
#   theta <- as.matrix(t(results$theta)) # rows = mcmc_iterations, columns = n_ind
#   theta <- theta / compute_max_exp(b_radius = b_radius, 
#                                    exposure_dists = input$exposure_dists, 
#                                    v = input$v)
#   radius <- as.matrix(t(results$radius))
#   r <- as.matrix(results$r) # only needed for negative binomial
#   sigma2_epsilon <- as.matrix(results$sigma2_epsilon) # only needed for Gaussian
#   
#   # MCMC burn_in and thinning
#   keep_set <- seq((burn_in + 1), mcmc_samples, thin) # indexes of obs to keep
#   piece <- matrix(NA, nrow = length(keep_set), ncol = n_ind) 
#   # matrix to store log-like value at each mcmc iteration (row) for each observation (column)
#   
#   # Compute log-likelihoods for each MCMC sample (in selected keep_set)
#   for(j in 1:length(keep_set)){ 
#     keep_set_j <- keep_set[j]
#     # Compute exposure (Z) based on buffer type
#     #     select jth iteration radius
#     if(buffer_type == "single"){ 
#       radius_j <- radius[keep_set_j] # radius: vector of length mcmc_samples. 
#     }else if(buffer_type == "spatial"){ 
#       radius_j <- radius[keep_set_j,] # radius: matrix mcmc_samples x n_ind. 
#     }
#     
#     Z <- compute_exposure(
#       exposure_definition_indicator = exposure_definition_indicator, 
#       b_radius = b_radius, 
#       exposure_dists = input$exposure_dists, 
#       v = input$v, 
#       radius_vec = radius_j)
#     
#     # Compute log-likelihood based on likelihood indicator
#     if(likelihood_indicator == 1){ #Gaussian
#       
#       mu <- offset + (x %*% betas[keep_set_j,]) + Z*theta[keep_set_j,] 
#       piece[j,] <- dnorm(x = y,
#                          mean = mu,
#                          sd = sqrt(sigma2_epsilon[keep_set_j]),
#                          log = TRUE)
#       
#     }
#     
#     if(likelihood_indicator == 0){ #Binomial
#       
#       logit_p <- offset + (x %*% betas[keep_set_j,]) + Z*theta[keep_set_j,] 
#       p <- 1.00/(1.00 + exp(-logit_p))
#       piece[j,] <- dbinom(x = y,
#                           size = trials,
#                           prob = p,
#                           log = TRUE)
#       
#     }
#     
#     if(likelihood_indicator == 3){ # Negative Binomial
#       
#       logit_p <- offset + (x %*% betas[keep_set_j,]) + Z*theta[keep_set_j,] 
#       p <- 1.00/(1.00 + exp(-logit_p))
#       piece[j,] <- dnbinom(x = y,
#                            size = r[keep_set_j],
#                            prob = (1.00 - p),
#                            log = TRUE)
#     }
#     
#   }
#   
#   # Compute WAIC
#   #     definition from Gelman 2013: WAIC = -2*(llpd - pWAIC) (eq 13)
#   # First compute Log pointwise predictive density: 
#   #     lppd describes how well the model predicts the observed data
#   #     sum over the log of the expectation of the likelihood for each data point y_i
#   #     over the posterior distribution of the parameters \theta
#   lppd <- sum(log(colMeans(exp(piece)))) # Gelman (2013), (eq 5)
#   
#   # Second compute pWAIC2: effective number of parameters
#   #     Sum the variances of the log-likelihoods across all data points
#   #     Gelman 2013, (eq 11)
#   temp <- rep(NA, times = n_ind)
#   
#   for(j in 1:n_ind){
#     temp[j] <- var(piece[,j]) # variance of the log-likelihood
#   }
#   PWAIC_2 <- sum(temp)
#   
#   WAIC_2 <- -2*(lppd - PWAIC_2)
#   
#   return(list(WAIC_2 = WAIC_2, 
#               pWAIC_2 = PWAIC_2)) 
# }

# OLD FUNCTION - Works on output from discrete radii versions of models
# This function works directly on the output from SpatialBuffer() or SingleBuffer()
# compute_waic <- function(results, 
#                          input,
#                          exposure,
#                          mcmc_samples, 
#                          buffer_type, # "single" or "spatial"
#                          burn_in, 
#                          thin){
#   
#   n_ind <- nrow(input$x)
#   likelihood_indicator <- input$likelihood_indicator # 0 = Binomial, 1 = Gaussian, 2 = Negative Binomial 
#   radius_seq <- as.matrix(input$radius_seq)
#   
#   # pull out desired variables from results list
#   betas <- as.matrix(t(results$beta)) # rows = mcmc_iterations
#   
#   theta_keep <- as.matrix(t(results$theta_keep)) # rows = mcmc_iterations
#   
#   radius <- as.matrix(t(results$radius))
#   
#   r <- as.matrix(results$r) # only needed for negative binomial
#   
#   sigma2_epsilon <- as.matrix(results$sigma2_epsilon)# only needed for Gaussian
#   
#   if(is.null(input$offset)){
#     offset <- rep(0, n_ind)
#   }else{
#     offset <- inputs$offset
#   }
#   
#   x <- input$x
#   y <- input$y
#   trials <- input$trials
#   
#   keep_set <- seq((burn_in + 1), mcmc_samples, thin) # indexes of obs to keep
#   piece <- matrix(NA, nrow = length(keep_set), ncol = n_ind) 
#   # matrix to store log-like value at each mcmc iteration (row) for each observation (column)
#   
#   for(j in 1:length(keep_set)){ # per mcmc observation (in selected keep_set)
#     
#     if(buffer_type == "single"){ # everybody has same radius
#       radius_j <- radius[keep_set[j]] # radius: vector of length mcmc_samples. Select jth iteration
#       radius_pointer <- abs(radius_seq - radius_j) < .Machine$double.eps^0.5
#       Z <- exposure[ ,radius_pointer] # select column of exposure corresponding to select radius
#     }
#     
#     if(buffer_type == "spatial"){ # radii differ across individuals
#       Z <- as.numeric()
#       radius_j <- radius[keep_set[j],] # radius: matrix mcmc_samples x n_ind. Select jth iteration
#       for(k in 1:n_ind){ # select exposure value for each person at their select radius
#         radius_pointer <- abs(radius_seq - radius_j[k]) < .Machine$double.eps^0.5
#         Z[k] <- exposure[k, radius_pointer] # individual k's selected exposure
#       }
#     }
#     
#     if(likelihood_indicator == 1){ #Gaussian
#       
#       mu <- offset + (x %*% betas[keep_set[j],]) + Z*theta_keep[keep_set[j],] 
#       
#       piece[j,] <- dnorm(x = y,
#                          mean = mu,
#                          sd = sqrt(sigma2_epsilon[keep_set[j]]),
#                          log = TRUE)
#       
#     }
#     
#     if(likelihood_indicator == 0){ #Binomial
#       
#       logit_p <- offset + (x %*% betas[keep_set[j],]) + Z*theta_keep[keep_set[j],] 
#       p <- 1.00/(1.00 + exp(-logit_p))
#       
#       piece[j,] <- dbinom(x = y,
#                           size = trials,
#                           prob = p,
#                           log = TRUE)
#       
#     }
#     
#     if(likelihood_indicator == 3){ # Negative Binomial
#       
#       logit_p <- offset + (x %*% betas[keep_set[j],]) + Z*theta_keep[keep_set[j],] 
#       p <- 1.00/(1.00 + exp(-logit_p))
#       
#       piece[j,] <- dnbinom(x = y,
#                            size = r[keep_set[j]],
#                            prob = (1.00 - p),
#                            log = TRUE)
#     }
#     
#   }
#   
#   # Compute WAIC, definition from Gelman 2013: WAIC = -2*(llpd - pWAIC)
#   
#   # Log pointwise predictive density: how well the model predicts the observed data
#   # sum over the log of the expectation of the likelihood for each data point y_i
#   # over the posterior distribution of the parameters \theta
#   # Gelman 2013, eq 5
#   llpd <- sum(log(colMeans(exp(piece)))) 
#   
#   # pWAIC2: effective number of parameters
#   # Sum the variances of the log-likelihoods across all data points
#   # Gelman 2013, eq 11
#   temp <- rep(NA, times = n_ind)
#   
#   for(j in 1:n_ind){
#     temp[j]<-var(piece[,j]) # variance of the log-likelihood
#   }
#   PWAIC_2 <- sum(temp)
#   
#   WAIC_2 <- -2*(llpd - PWAIC_2)
#   
#   return(list(WAIC_2 = WAIC_2, 
#               pWAIC_2 = PWAIC_2)) # return PWAIC_2 as well (report both)
# }









# OLD FUNCTION - works on formatted results (results_df) created by make_SpatialBuffer_df function
##################################
# FUNCTION INPUTS
# results: list containing the following items
### x: covariates matrix
### y: outcome vector
### trials: vector of number of trials
### radius_seq: vector of radius sequence
### exposure: exposure matrix
### results_other_var: dataframe of fitted parameters from buffer uncertainty model; nrow = # mcmc samples
### betas: dataframe of fitted beta value from bu model; nrow = # mcmc samples
### radii: matrix (spatial) or vector (single) of fitted radii values from bu model
### offset: offset vector; if none, then offset = NULL 

# n_ind <- nrow(results$exposure)
# likelihood_indicator <- 0 
# mcmc_samples <- nrow(results$betas)
##################################
# example results setup: 
# results <- list(x = x, 
#                 y = y, 
#                 trials = trials, 
#                 radius_seq = radius_seq, 
#                 exposure = model_exposure_concentric_dist_cluster,
#                 other_var = spatialbuffer_concentriccount_allvar, 
#                 betas = spatialbuffer_concentriccount_beta, 
#                 radii = spatialbuffer_concentriccount_radius,
#                 offset = NULL
# )
# compute_waic <- function(results, 
#                          n_ind, 
#                          likelihood_indicator, # 0 = Binomial, 1 = Gaussian, 2 = Negative Binomial 
#                          mcmc_samples, 
#                          buffer_type, # "single" or "spatial"
#                          burn_in = 10000, 
#                          thin = 10){
#   # pull out desired variables from results list
#   betas <- results$betas 
#   if ("mcmc_iteration" %in% colnames(betas)){
#     betas <- betas %>% dplyr::select(-mcmc_iteration) # each row of betas is an mcmc_iteration
#   }
#   betas <- as.matrix(betas)
#   
#   theta_keep <- results$results_other_var[,"theta_keep"] %>% as.matrix()
#   
#   radius <- results$radii 
#   
#   if(!is.null(colnames(radius))){
#     if ("mcmc_iteration" %in% colnames(radius)){
#       radius <- radius %>% dplyr::select(-mcmc_iteration) # each row of betas is an mcmc_iteration
#     }
#   }
#   radius <- as.matrix(radius)
#   
#   radius_seq <- results$radius_seq %>% as.matrix()
#   
#   r <- results$results_other_var[,"r"] %>% as.matrix() # only needed for negative binomial
#   
#   sigma2_epsilon <- results$results_other_var[,"sigma2_epsilon"] %>% as.matrix() # only needed for Gaussian
#   
#   exposure <- results$exposure 
#   # exp_vars <- grep("^exp_", colnames(exposure), value = TRUE)
#   #exposure <- exposure[,exp_vars]/100 
#   
#   if(is.null(results$offset)){
#     offset <- rep(0, n_ind)
#   }else{
#     offset <- results$offset
#   }
#   
#   x <- results$x
#   y <- results$y
#   trials <- results$trials
#   
#   keep_set <- seq((burn_in + 1), mcmc_samples, thin) # indexes of obs to keep
#   piece <- matrix(NA, nrow = length(keep_set), ncol = n_ind) 
#   # matrix to store log-like value at each mcmc iteration (row) for each observation (column)
#   
#   for(j in 1:length(keep_set)){ # per mcmc observation (in selected keep_set)
#     
#     if(buffer_type == "single"){ # everybody has same radius
#       radius_j <- radius[keep_set[j]] # radius: vector of length mcmc_samples. Select jth iteration
#       radius_pointer <- abs(radius_seq - radius_j) < .Machine$double.eps^0.5
#       Z <- exposure[ ,radius_pointer] # select column of exposure corresponding to select radius
#     }
#     
#     if(buffer_type == "spatial"){ # radii differ across individuals
#       Z <- as.numeric()
#       radius_j <- radius[keep_set[j],] # radius: matrix mcmc_samples x n_ind. Select jth iteration
#       for(k in 1:n_ind){ # select exposure value for each person at their select radius
#         radius_pointer <- abs(radius_seq - radius_j[k]) < .Machine$double.eps^0.5
#         Z[k] <- exposure[k, radius_pointer] # individual k's selected exposure
#       }
#     }
#     
#     if(likelihood_indicator == 1){ #Gaussian
#       
#       mu <- offset + (x %*% betas[keep_set[j],]) + Z*theta_keep[keep_set[j],] 
#       
#       piece[j,] <- dnorm(x = y,
#                          mean = mu,
#                          sd = sqrt(sigma2_epsilon[keep_set[j]]),
#                          log = TRUE)
#       
#     }
#     
#     if(likelihood_indicator == 0){ #Binomial
#       
#       logit_p <- offset + (x %*% betas[keep_set[j],]) + Z*theta_keep[keep_set[j],] 
#       p <- 1.00/(1.00 + exp(-logit_p))
#       
#       piece[j,] <- dbinom(x = y,
#                           size = trials,
#                           prob = p,
#                           log = TRUE)
#       
#     }
#     
#     if(likelihood_indicator == 3){ # Negative Binomial
#       
#       logit_p <- offset + (x %*% betas[keep_set[j],]) + Z*theta_keep[keep_set[j],] 
#       p <- 1.00/(1.00 + exp(-logit_p))
#       
#       piece[j,] <- dnbinom(x = y,
#                            size = r[keep_set[j]],
#                            prob = (1.00 - p),
#                            log = TRUE)
#     }
#     
#   }
#   
#   # Compute WAIC, definition from Gelman 2013: WAIC = -2*(llpd - pWAIC)
#   
#   # Log pointwise predictive density: how well the model predicts the observed data
#   # sum over the log of the expectation of the likelihood for each data point y_i
#   # over the posterior distribution of the parameters \theta
#   # Gelman 2013, eq 5
#   llpd <- sum(log(colMeans(exp(piece)))) 
#   
#   # pWAIC2: effective number of parameters
#   # Sum the variances of the log-likelihoods across all data points
#   # Gelman 2013, eq 11
#   temp <- rep(NA, times = n_ind)
#   
#   for(j in 1:n_ind){
#     temp[j]<-var(piece[,j]) # variance of the log-likelihood
#   }
#   PWAIC_2 <- sum(temp)
#   
#   WAIC_2 <- -2*(llpd - PWAIC_2)
#   
#   return(list(WAIC_2 = WAIC_2, 
#                pWAIC_2 = PWAIC_2)) # return PWAIC_2 as well (report both)
# }




