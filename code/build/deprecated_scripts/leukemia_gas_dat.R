
##############
# Helper Fxns
##############
source("~/Documents/GitHub/buffer__uncertainty/setup_header.R")

dat_folder_name <- "DezielDat_2023-09-07"
local_healthdat_dir <- file.path(local_computer_dir, dat_folder_name)

library(readxl)

##############
# Load Data
##############

#### Dataset 01 (exp_1_finaltoshare): Primary Exposure ####
#' Data structure
#' Rows: 2,558 (cases = 428; controls = 2,130); Columns: 7,815
#' Columns = One column per well within 20km of each individual.  
#' Rows = One row per individual person.
#' Cells = planar distance (in meters) from the individual to the well.
#' NA values = Wells farther than 20km away have a blank value.

exp_1 <- read_xlsx(file.path(local_healthdat_dir, "exp_1_finaltoshare.xlsx"))

##########################################
# Format Data / Assign names appropriately
##########################################
n_ind <- nrow(exp_1) # number of individuals in the data

x <- matrix(1,
            nrow = n_ind,
            ncol = 1) # intercept vector

offset <- rep(0, times = n_ind) # if applicable, else zero

y <- exp_1$case # health outcome dat


# compute model_exposure matrix
model_exp_temp <- exp_1 %>% 
  select(-c("ID", "exposure_id", "case", "birthyear", "mothrace", 
            "mwic", "sex", "modeofdelivery", "wells"))

# Fxn to create exposure matrix
create_exp_mat <- function(dist_mat, dist_cutoff){
  # boolean matrix to indicate distances < dist_cutoff
  dist_bool <- dist_mat < dist_cutoff
  
  # replace NAs with 0 (FALSE also should be zero; TRUE = 1)
  dist_bool <- ifelse(is.na(dist_bool) | dist_bool == FALSE, 0, 1)
  
  # convert distances greater than dist_cutoff to zero
  dist_mat_zeros <- dist_mat * dist_bool
  dist_mat_zeros[dist_mat_zeros == 0] <- NA
  
  # compute inverse distance squared in distance cutoff
  inv_dist_sq <- rowSums(1/dist_mat_zeros^2, na.rm = TRUE) %>%
    as.data.frame()
  names(inv_dist_sq) <- paste0("inv_dist_le_", dist_cutoff)
  return(inv_dist_sq)
}

radius_seq <- seq(1000, 20000, 1000) # do everything in km instead of m
temp <- lapply(radius_seq, create_exp_mat, dist_mat = model_exp_temp)

model_exposure <- do.call(cbind.data.frame, temp)
# dim: n_ind x m 

m <- length(radius_seq) # number of radii categories (arbitrarily chosen by me)


########################################
# Run [1a] Single_radius-Single_slope.R
########################################
thinning <- 10000
# beta
beta_backup <- beta
# radius
radius_backup <- radius

model1a_output <- as.data.frame(beta)
colnames(model1a_output) <- c("beta0", "beta1")
model1a_output$radius <- radius
model1a_output$mcmc_seq <- seq(1, nrow(model1a_output), 1)

ggplot(data = model1a_output, aes(x = mcmc_seq, y = beta0)) + 
  geom_line()

ggplot(data = model1a_output, aes(x = beta0)) + 
  geom_histogram()

ggplot(data = model1a_output, aes(x = mcmc_seq, y = beta1)) + 
  geom_line()

ggplot(data = model1a_output, aes(x = beta1)) + 
  geom_histogram()

random_thinning <- sample(1:nrow(model1a_output), 1000)
ggplot(data = model1a_output[random_thinning,], aes(x = mcmc_seq, y = radius))+ 
  geom_line()

ggplot(data = model1a_output, aes(x = mcmc_seq, y = radius))+ 
  geom_line()

ggplot(data = model1a_output, aes(x = radius)) + 
  geom_histogram()

summary(model1a_output$beta0)
summary(model1a_output$beta1)
summary(model1a_output$radius)

########################################
# Run [1b] Single_radius-Single_slope.R
########################################
thinning <- 10000
# beta
beta_backup <- beta
# radius
radius_backup <- radius
# theta
theta_backup <- theta
theta_keep_backup <- theta_keep

model1b_output <- as.data.frame(beta)
colnames(model1b_output) <- c("beta")
model1b_output$radius <- radius
model1b_output$theta_keep <- theta_keep
model1b_output$mcmc_seq <- seq(1, nrow(model1b_output), 1)

ggplot(data = model1b_output, aes(x = mcmc_seq, y = beta)) + 
  geom_line()

ggplot(data = model1b_output, aes(x = beta)) + 
  geom_histogram()

ggplot(data = model1b_output, aes(x = mcmc_seq, y = theta_keep)) + 
  geom_line()

ggplot(data = model1b_output, aes(x = theta_keep)) + 
  geom_histogram()

ggplot(data = model1b_output, aes(x = mcmc_seq, y = radius))+ 
  geom_line()

ggplot(data = model1b_output, aes(x = radius)) + 
  geom_histogram()

summary(model1b_output$beta)
summary(model1b_output$theta_keep)
summary(model1b_output$radius)

















