
################## Completely Synthetic Data ############################
# adapted from JW_simdat_11112024.txt and JW_simdat_11152024.txt
simdata_dir <- file.path("/Users/saskiacomess/Documents/GitHub/buffer__uncertainty/data/simulation")

#####
#Seed
#####
seed <- 8436
set.seed(seed)
#set.seed(8436)
#########
#Packages
#########
library(mnormt)
library(fields)

################################################
# Settings and True Parameter Values
################################################
n_ind <- 200
n_ind_unique <- 200 # n_ind_unique <= n_ind
n_grid <- 200 # n_grid <= n_ind_unique
m <- 25
radius_range <- c(0.00, 0.15)
p_d <- 0

beta_true <- c(-2.50, -0.75)
gamma_true <- c(0.15, 0.25)
rho_phi_true <- 0.10
eta_true <- c(2, 1.50, -2.50)

likelihood <- "binomial"
exposure_type <- "cumulativecounts"

################
# Create Data
################
# v: unique locations matrix
v <- matrix(0, nrow = n_ind, ncol = n_ind_unique)
# Assign one person to each location to ensure each column has at least 1 person
assigned_rows <- 1:n_ind_unique
v[cbind(assigned_rows, 1:n_ind_unique)] <- 1 
# Assign remaining people randomly
remaining_rows <- setdiff(1:n_ind, assigned_rows) # Rows not yet assigned
random_cols <- sample(1:n_ind_unique, length(remaining_rows), replace = TRUE)
v[cbind(remaining_rows, random_cols)] <- 1

# x: covariates matrix 
x <- matrix(NA, nrow = n_ind, ncol = 2)
x[,1] <- 1
x[,2] <- rnorm(n = n_ind)

# ind_locs: unique locations
ind_locs <- matrix(runif(2*n_ind_unique), ncol = 2)

# ps_locs: point source (exposure) locations
ps_locs <- matrix(runif(2*m), ncol = 2)

# ind_dists: distance matrix between each unique location 
ind_dists <- rdist(ind_locs)
diag(ind_dists) <- 0.00

# ps_dists: distance matrix between unique locations and exposure locations
ps_dists <- rdist(ind_locs, ps_locs)

# trials
trials <- rpois(n = n_ind, lambda = 50)

# w: spatial covariates
w <- matrix(NA, nrow = n_ind_unique, ncol = 2)
w[,1] <- 1
w[,2] <- rnorm(n_ind_unique)

################################################
# Simulate radius, theta, outcome
################################################
# phi_true: spatial latent variables
spatial_cov <- exp(-rho_phi_true*ind_dists)
phi_true <- rmnorm(n = 1,
                   mean = 0.00, 
                   varcov = spatial_cov)
phi_true <- phi_true - mean(phi_true)

# radius
radius_trans_true <- (v%*%w)%*%gamma_true + v%*%phi_true
radius_true <- (radius_range[2] - radius_range[1])*pnorm(radius_trans_true) + radius_range[1]

# True Exposure
exposure_true <- rep(NA, times = n_ind)
ps_dists_nind <- (v%*%ps_dists)
for(j in 1:n_ind){
  exposure_true[j]<-sum(as.numeric(ps_dists_nind[j,] <= radius_true[j]))
}

# theta_true
if(p_d == 0){
  theta_true <- eta_true[1]
}else if(p_d == 1){
  theta_true <- eta_true[1]  + 
    eta_true[2]*((radius_true - radius_range[1])/(radius_range[2] - radius_range[1]))
}else if (p_d == 2){
  theta_true <- eta_true[1]  + 
    eta_true[2]*((radius_true - radius_range[1])/(radius_range[2] - radius_range[1])) +
    eta_true[3]*((radius_true - radius_range[1])/(radius_range[2] - radius_range[1]))^2
}

# y: outcome
logit_p <- x%*%beta_true + theta_true*exposure_true
p <- 1.00/(1.00 + exp(-logit_p))
y <- rbinom(n = n_ind, size = trials, p = p)
# y<-rnorm(n = n_ind, mean = logit_p, sd = 0.01)

# Grid: grid of points for computational efficiency ("knots")
set.seed(547)
grid_sample <- sample(1:nrow(ind_locs), size = n_grid, replace = FALSE) # sample unique locations
grid_locs <- ind_locs[grid_sample,]

# Combine individual locations with grid locations
all_locs <- rbind(ind_locs, grid_locs)

# Compute pairwise straightline distance between individual locations and grid points
full_dists <- rdist(all_locs)
# full_dists<-rdist(rbind(ind_locs, ind_locs))

save_name <- paste0("synthetic_simdat_", 
                    likelihood, "_", 
                    exposure_type, 
                    "_pd", p_d, 
                    "_nind", n_ind, 
                    "_grid", n_grid, 
                    "_nunique", n_ind_unique, 
                    "_seed", seed)

# save .rds
model_input_spatial <- list(y = y, 
                            x = x, # scaled
                            w = w, # scaled
                            v = v,
                            exposure_dists = ps_dists, # distance from exposure sources to locations
                            p_d = p_d,
                            full_dists = full_dists, # distance between locations (+ grid)
                            grid_sample = grid_sample,
                            trials = trials,
                            likelihood_indicator = 0)
saveRDS(model_input_spatial, file.path(simdata_dir, paste0(save_name, ".rds")))

# save .RData
save.image(file.path(simdata_dir, paste0(save_name, ".RData")))

# plot and save results
png(file.path(simdata_dir, paste0(save_name, ".png")), 
    width = 1600, height = 2000, res = 300)

par(mfrow = c(4, 2))
hist(radius_true)
plot(radius_true)

hist(exposure_true)
plot(exposure_true)

hist(theta_true)
plot(theta_true)

hist(p)
plot(p)
dev.off()
