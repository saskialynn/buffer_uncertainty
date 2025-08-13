###############################
# Generate simulated data sets
###############################

###############
# Set Parameters
################
# Fxn where r varies around global mean for individuals
sim_dat_fxn <- function(
    N_sims, # number of simulated data sets
    n, # number of observations
    ca_geom, # geography of interest
    exp_sf, # exposure data
    r_vary, # whether r should vary across observations n: TRUE / FALSE
    r_prior_increment, # radii in DU prior (in km)
    r_max, 
    r_true, 
    beta0_true, 
    beta1_true, 
    sigma2_true, 
    sigma2_r_true,
    seed = 1234
){
  set.seed(seed)
  yis <- data.frame(matrix(nrow = n, ncol = N_sims))
  ris <- data.frame(matrix(nrow = n, ncol = N_sims))
  Xirs <- data.frame(matrix(nrow = n, ncol = N_sims))
  cafo_count_rs <- list()
  dist_mat_N <- list()
  dist_kernels_N <- list()
  rs <- seq(1000, r_max, r_prior_increment)
  
  for(j in 1:N_sims){
    print(paste0("N_sims_j = ", j))
    # simulate locations of n individuals within CA boundaries
    y_sim <- st_sample(ca_geom, size = n) %>%
      st_as_sf() %>%
      st_transform(project_CRS) 
    
    ## precompute exposure values at each radius in the DU prior
    # compute buffer at each radius of interest
    y_sim_bufferall <- map(rs, ~ st_buffer(y_sim, .))
    # count CAFOs within each buffer of given radius
    cafo_count_all <- map(y_sim_bufferall, 
                          ~lengths(st_intersects(., exp_sf)))
    cafo_count_rs[[j]] <- cafo_count_all
    
    # compute distance between each individual and CAFO
    dist_mat_N[[j]] <- st_distance(y_sim, exp_sf) %>%
      as.data.frame()
    
    # true model: step function
    ## Y_i = beta_0 + (beta_1)*X_i(r_i = r_true)
    ## Count CAFOs in r km buffer around each individual
    if(r_vary == TRUE){
      # true buffer around each individual varies around the grand mean = r_true
      r_true_sample <- rnorm(n = n, mean = r_true, sd = sigma2_r_true)
      # can't have r<0
      r_true_sample <- ifelse(r_true_sample <= 0, r_true_sample*(-1), r_true_sample)
      #r_true_sample <- r_true_sample*1000
    }else{
      r_true_sample <- rep(r_true, n)
    }
    
    ris[,j] <- r_true_sample
    y_sim_buffertrue <- y_sim %>% 
      st_buffer(r_true_sample) # true buffer for each person i
    # mapview(y_sim_buffertrue)
    
    y_sim <- y_sim %>% 
      mutate(cafo_count = lengths(st_intersects(y_sim_buffertrue, exp_sf)), 
             yi = rnorm(n = n, mean = beta0_true + (beta1_true*cafo_count), sd = sigma2_true))
    
    yis[,j] <- y_sim %>% select(yi) %>% st_drop_geometry()
    Xirs[,j] <- y_sim %>% select(cafo_count) %>% st_drop_geometry() # Xirs =  CAFO count in true buffer
  }
  
  # Save simulated data
  if(r_vary == TRUE){
    file_name <- paste0("r_vary_", r_true, "-b0_", beta0_true, "-b1_", beta1_true, 
                        "-sigma2_", sigma2_true, "-seed_", seed, 
                        "-rprior_1000to", r_max, "by", r_prior_increment, 
                        ".RData")
  }else{
    file_name <- paste0("r_static_", r_true, "-b0_", beta0_true, "-b1_", beta1_true, 
                        "-sigma2_", sigma2_true, "-seed_", seed, 
                        "-rprior_1000to", r_max, "by", r_prior_increment, 
                        ".RData")
  }
  
  
  save(yis, cafo_count_rs, dist_mat_N, ris, 
       file = file.path(localcleandata_dir, file_name)
  )
  return(list(yis = yis, 
              cafo_count_rs = cafo_count_rs, 
              dist_mat_N = dist_mat_N, 
              ris = ris))
}
# (N_sims samples (columns) for n people (rows))

# Fxn with fixed r for all individuals
# sim_dat_fxn <- function(N_sims, # number of simulated data sets
#                         n, # number of observations
#                         ca_geom, # geography of interest
#                         exp_sf, # exposure data
#                         r_prior_increment, # radii in DU prior (in km)
#                         r_max, 
#                         r_true, 
#                         beta0_true, 
#                         beta1_true, 
#                         sigma2_true, 
#                         seed = 1234){
#   set.seed(seed)
#   yis <- data.frame(matrix(nrow = n, ncol = N_sims))
#   Xirs <- data.frame(matrix(nrow = n, ncol = N_sims))
#   cafo_count_rs <- list()
#   dist_mat_N <- list()
#   dist_kernels_N <- list()
#   rs <- seq(1000, r_max, r_prior_increment)
#   
#   for(j in 1:N_sims){
#     print(paste0("N_sims_j = ", j))
#     # simulate locations of n individuals within CA boundaries
#     y_sim <- st_sample(ca_geom, size = n) %>%
#       st_as_sf() %>%
#       st_transform(project_CRS) 
#     
#     ## precompute exposure values at each radius in the DU prior
#     # compute buffer at each radius of interest
#     y_sim_bufferall <- map(rs, ~ st_buffer(y_sim, .))
#     # count CAFOs within each buffer of given radius
#     cafo_count_all <- map(y_sim_bufferall, 
#                           ~lengths(st_intersects(., exp_sf)))
#     cafo_count_rs[[j]] <- cafo_count_all
#     
#     # compute distance between each individual and CAFO
#     dist_mat_N[[j]] <- st_distance(y_sim, exp_sf) %>%
#       as.data.frame()
#     
#     # true model: step function
#     ## Y_i = beta_0 + (beta_1)*X_i(r_i = r_true)
#     ## Count CAFOs in r km buffer around each individual
#     y_sim_buffertrue <- y_sim %>% 
#       st_buffer(r_true) # true buffer
#     
#     y_sim <- y_sim %>% 
#       mutate(cafo_count = lengths(st_intersects(y_sim_buffertrue, exp_sf)), 
#              yi = rnorm(n = n, mean = beta0_true + (beta1_true*cafo_count), sd = sigma2_true))
#     
#     yis[,j] <- y_sim %>% select(yi) %>% st_drop_geometry()
#     Xirs[,j] <- y_sim %>% select(cafo_count) %>% st_drop_geometry()
#   }
#   
#   # Save simulated data
#   file_name <- paste0("r_", r_true, "-b0_", beta0_true, "-b1_", beta1_true, 
#                       "-sigma2_", sigma2_true, "-seed_", seed, 
#                       "-rprior_1000to", r_max, "by", r_prior_increment, 
#                       ".RData")
#   
#   save(yis, cafo_count_rs, dist_mat_N, 
#        file = file.path(localcleandata_dir, file_name)
#   )
#   return(list(yis, cafo_count_rs, dist_mat_N))
# }
# # (N_sims samples (columns) for n people (rows))
