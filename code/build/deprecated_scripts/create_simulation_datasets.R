##############################
# Generate Simulated Data Sets
# for buffer uncertainty project
##############################

##########
# Setup
##########
setwd("/Users/saskiacomess/Documents/GitHub/buffer__uncertainty")
source("~/Documents/GitHub/buffer__uncertainty/setup_header.R")
source("set_bufferproject_vars.R")
source(file.path(build_dir, "generate_sim_dat_fxn.R"))
source(file.path(build_dir, "compute_kernels_fxn.R"))
source(file.path(analysis_dir, "load_sim_dat_fxn.R"))
# 3310 is a projected crs, so ok for buffering operations 
# Reg: products.aspose.app/gis/en/epsg/code-3310
proj_crs <- 3310

#################################
# California CAFO Location Data 
# (true locations, not simulated)
#################################
exp_dat <- read.csv(file.path(cafo_path, "CA_permit_matched_cafos_final.csv"))

# Convert CAFO data to SF object with 'geometry' feature
exp_sf <- st_as_sf(exp_dat, 
                   coords = c("longitude", "latitude"), 
                   crs = 4269) %>%
  st_transform(project_CRS)

#################################################
#### Simulate Health // People Location Data ####
#################################################
# load US state geometries
data(us_states) 
ca_geom <- us_states %>% filter(NAME == "California")


######################
# create simulated data for single setting
######################
dat_test <- sim_dat_fxn(
  N_sims = 10, # number of simulated data sets
  n = 1000, # number of observations
  ca_geom = ca_geom, # geography of interest
  exp_sf = exp_sf, # exposure data
  r_vary = TRUE, 
  r_prior_increment = 1000, # 1km
  r_max = 20000,
  r_true = 5000,
  beta0_true = 1,
  beta1_true = 0.2,
  sigma2_true = 0.1, 
  sigma2_r_true = 5000, 
  seed = 121314
)

dat_test <- sim_dat_fxn(
  N_sims = 10, # number of simulated data sets
  n = 1000, # number of observations
  ca_geom = ca_geom, # geography of interest
  exp_sf = exp_sf, # exposure data
  r_vary = FALSE, 
  r_prior_increment = 1000, # 1km
  r_max = 20000,
  r_true = 5000,
  beta0_true = 1,
  beta1_true = 0.2,
  sigma2_true = 0.1, 
  sigma2_r_true = 5000, # standard deviation in meters on log scale
  seed = 121314
)

######################
# Simulation Settings
######################
sim_settings <- data.frame(
  beta0_true = c(0, 0, 0, 0, 0, 1, 1, 1, 1, 1), 
  beta1_true = c(0, 0.2, 2, 0.2, 0.2, 0, 0.2, 2, 0.2, 0.2), 
  sigma2_true = c(0.1, 0.1, 0.1, 10, 0.1, 0.1, 0.1, 0.1, 10, 0.1), 
  r_true = c(5000, 5000, 5000, 5000, 3750, 5000, 5000, 5000, 5000, 3750)
)

#########################
# Generate Simulated Data
#########################
# All sim settings for course DU prior (1km increments)
for(i in 1:nrow(sim_settings)){
  print(paste0("sim_setting_i =", i))
  beta0_true <- sim_settings[i,"beta0_true"]
  beta1_true <- sim_settings[i,"beta1_true"]
  sigma2_true <- sim_settings[i,"sigma2_true"]
  r_true <- sim_settings[i,"r_true"]
  
  dat <- sim_dat_fxn(
    N_sims = 100, # number of simulated data sets
    n = 1000, # number of observations
    ca_geom = ca_geom, # geography of interest
    exp_sf = exp_sf, # exposure data
    r_vary = TRUE,
    r_prior_increment = 1000,
    r_max = 20000, 
    r_true = r_true, 
    beta0_true = beta0_true, 
    beta1_true = beta1_true, 
    sigma2_true = sigma2_true,
    seed = 121314
  )
}

######################
# Load Simulated Data (if necessary)
######################
dat_temp <- load_sim_dat(data_dir = localcleandata_dir, 
                         file_name_pattern = "^r_vary")
filenames_clean <- dat_temp[["filenames_clean"]]
all_yis <- dat_temp[["all_yis"]]
all_cafo_counts <- dat_temp[["all_cafo_counts"]]
all_dist_mats <- dat_temp[["all_dist_mats"]]
all_ris <- dat_temp[["all_ris"]]
rs_list <- lapply(filenames_clean, get_du_seq)

#########################
# Compute Kernels
#########################
# Gaussian kernel
for(j in 1:length(filenames)){ # each simulation setting
  print(paste0(filenames[j]))
  
  kernel_file_name <- paste0("gausskernel_", filenames_short[j])
  dist_kernels_N <- list()
  
  dist_mat_N <- all_dist_mats[[j]] # simulation setting j
  rs <- rs_list[[j]]
  rs <- rs/1000 
  
  for(k in 1:length(dist_mat_N)){ # each simulated data setting in setting j
    print(paste0("k = ", k))
    m <- ncol(dist_mat_N[[k]])
    n <- nrow(dist_mat_N[[k]])
    dist_mat <- matrix(unlist(dist_mat_N[[k]]), ncol = m) # 1000 x 1644 (n x m)
    dist_mat <- dist_mat / 1000 # km 
    dist_kernels_N[[k]] <- lapply(
      rs, compute_kernel_gauss, dist_mat = dist_mat, n = n, m = m
    )
  }
  save(dist_kernels_N, 
       file = file.path(localcleandata_dir, kernel_file_name))
}

# distance weighted counts kernel
for(j in 1:length(filenames)){ # each simulation setting
  print(paste0(filenames[j]))
  
  kernel_file_name <- paste0("distancewcount_kernel_", filenames_short[j])
  dist_kernels_N <- list()
  
  dist_mat_N <- all_dist_mats[[j]] # simulation setting j
  rs <- rs_list[[j]]
  rs <- rs/1000
  
  for(k in 1:length(dist_mat_N)){ # each simulated data setting in setting j
    print(paste0("k = ", k))
    m <- ncol(dist_mat_N[[k]])
    n <- nrow(dist_mat_N[[k]])
    dist_mat <- matrix(unlist(dist_mat_N[[k]]), ncol = m) # 1000 x 1644 (n x m)
    dist_mat <- dist_mat / 1000
    dist_kernels_N[[k]] <- lapply(
      rs, compute_kernel_distancewcount, dist_mat = dist_mat, n = n, m = m
    )
  }
  
  save(dist_kernels_N, 
       file = file.path(localcleandata_dir, kernel_file_name))
}

# All sim settings for fine DU prior (0.1km increments)
for(i in 1:nrow(sim_settings)){
  beta0_true <- sim_settings[i,"beta0_true"]
  beta1_true <- sim_settings[i,"beta1_true"]
  sigma2_true <- sim_settings[i,"sigma2_true"]
  r_true <- sim_settings[i,"r_true"]
  
  dat <- sim_dat_fxn(
    N_sims = 10, # number of simulated data sets
    n = 1000, # number of observations
    ca_geom = ca_geom, # geography of interest
    exp_sf = exp_sf, # exposure data
    r_prior_increment = 100,
    r_max = 20000, 
    r_true = r_true, 
    beta0_true = beta0_true, 
    beta1_true = beta1_true, 
    sigma2_true = sigma2_true
  )
}



# # pre-compute kernel values 
# filenames <- list.files(localcleandata_dir, 
#                         pattern = "^r_[50|37]", 
#                         full.names = TRUE)
# filenames_short <- list.files(localcleandata_dir, 
#                               pattern = "^r_[50|37]")
# filenames_clean <- gsub(".RData", "", filenames_short)
# 
# all_yis <- list()
# all_cafo_counts <- list()
# all_dist_mats <- list()
# for(i in 1:length(filenames)){
#   load(filenames[i])
#   all_yis[i] <- list(yis)
#   all_cafo_counts[i] <- list(cafo_count_rs)
#   all_dist_mats[i] <- list(dist_mat_N)
#   rm(yis)
#   rm(cafo_count_rs)
#   rm(dist_mat_N)
# }
# names(all_yis) <- filenames_clean
# names(all_cafo_counts) <- filenames_clean
# names(all_dist_mats) <- filenames_clean
# 
# rs_list <- lapply(filenames_clean, get_du_seq)
# 
# # Gaussian kernel
# for(j in 1:length(filenames)){ # each simulation setting
#   print(paste0(filenames[j]))
#   
#   kernel_file_name <- paste0("gausskernel_", filenames_short[j])
#   dist_kernels_N <- list()
#   
#   dist_mat_N <- all_dist_mats[[j]] # simulation setting j
#   rs <- rs_list[[j]]
#   rs <- rs/1000 
#   
#   for(k in 1:length(dist_mat_N)){ # each simulated data setting in setting j
#     print(paste0("k = ", k))
#     m <- ncol(dist_mat_N[[k]])
#     n <- nrow(dist_mat_N[[k]])
#     dist_mat <- matrix(unlist(dist_mat_N[[k]]), ncol = m) # 1000 x 1644 (n x m)
#     dist_mat <- dist_mat / 1000 # km 
#     dist_kernels_N[[k]] <- lapply(
#       rs, compute_kernel_gauss, dist_mat = dist_mat, n = n, m = m
#     )
#   }
#   save(dist_kernels_N, 
#        file = file.path(localcleandata_dir, kernel_file_name))
# }
# 
# # distance weighted counts kernel
# for(j in 1:length(filenames)){ # each simulation setting
#   print(paste0(filenames[j]))
#   
#   kernel_file_name <- paste0("distancewcount_kernel_", filenames_short[j])
#   dist_kernels_N <- list()
#   
#   dist_mat_N <- all_dist_mats[[j]] # simulation setting j
#   rs <- rs_list[[j]]
#   rs <- rs/1000
#   
#   for(k in 1:length(dist_mat_N)){ # each simulated data setting in setting j
#     print(paste0("k = ", k))
#     m <- ncol(dist_mat_N[[k]])
#     n <- nrow(dist_mat_N[[k]])
#     dist_mat <- matrix(unlist(dist_mat_N[[k]]), ncol = m) # 1000 x 1644 (n x m)
#     dist_mat <- dist_mat / 1000
#     dist_kernels_N[[k]] <- lapply(
#       rs, compute_kernel_distancewcount, dist_mat = dist_mat, n = n, m = m
#     )
#   }
#   
#   save(dist_kernels_N, 
#        file = file.path(localcleandata_dir, kernel_file_name))
# }

