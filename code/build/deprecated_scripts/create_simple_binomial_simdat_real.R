#Distance matrix: villages x facilities
ps_dists <- read.csv(file.path(cleandata_dir, "GIS_facilities_clusters_distancematrix_10kmtolerance_NONAs.csv"))
rownames(ps_dists) <- ps_dists$X
ps_dists <- ps_dists %>% dplyr::select(-X) # units: km

# Sample points for purpose of simulation
set.seed(547)
n_ind <- 100
index <- sample(1:nrow(ps_dists), n_ind, replace = FALSE)

# Distance matrix: villages x villages
analysis_anc_cluster <- readRDS(file.path(cleandata_dir, paste0("analysis_anc_cluster_gis_no_na", ".rds")))

# Subset distance matrixes appropriately
analysis_anc_cluster <- analysis_anc_cluster[index,]
keep_ids <- analysis_anc_cluster$DHSID
ps_dists <- ps_dists %>% dplyr::filter(rownames(.) %in% keep_ids)

# Create full_dists matrix (individual locations + grid)
analysis_anc_sf <- st_as_sf(analysis_anc_cluster)
coords <- st_coordinates(analysis_anc_sf)
ind_locs <- data.frame(analysis_anc_cluster[, -which(names(analysis_anc_cluster) == "geometry")],
                       latitude = coords[, "Y"],
                       longitude = coords[, "X"]) %>% dplyr::select(latitude, longitude)
rownames(ind_locs) <- keep_ids

ind_locs_sf <- st_as_sf(ind_locs,
                        coords = c("longitude", "latitude"), # (longitude, latitude)
                        crs = 4326)
ind_dists <- st_distance(ind_locs_sf)
ind_dists_scaled <- as.data.frame(ind_dists / (1000*1000)) %>% drop_units() # scale matrix


# grid of points for computational efficiency ("knots")
set.seed(547)
n_grid <- nrow(ind_locs)
grid_sample <- sample(1:nrow(ind_locs), size = n_grid, replace = FALSE)
grid_locs <- ind_locs[grid_sample,]

# Combine the individual locations with the grid locations
all_locs <- rbind(ind_locs, grid_locs)
all_locs_sf <- st_as_sf(all_locs,
                        coords = c("longitude", "latitude"), # (longitude, latitude)
                        crs = 4326)

# Compute pairwise straightline distance between all individuals and grid points
full_dist_mat <- st_distance(all_locs_sf) # straight line distance in meters
full_dist_mat_scaled <- as.data.frame(full_dist_mat / (1000*1000)) %>% drop_units() # scale matrix
grid_names <- paste0("grid_", rownames(grid_locs))
rownames(full_dist_mat_scaled) <- c(rownames(ind_locs), grid_names)
colnames(full_dist_mat_scaled) <- c(rownames(ind_locs), grid_names)
full_dists <- full_dist_mat_scaled

# Define radius-related latent variables: w, gamma, rho_phi, phi
w <- cbind(1, rnorm(n_ind), rnorm(n_ind))
gamma_true <- c(0.5, 0.25, 0.125)
rho_phi_true <- 2
spatial_cov <- exp(-rho_phi_true*ind_dists_scaled)
phi_true <- rmnorm(n = 1,
                   mean = 0.00,
                   varcov = spatial_cov)

radius_trans_true <- w%*%gamma_true + phi_true
max_radius <- 10
radius_true <- max_radius*pnorm(radius_trans_true)
# hist(radius_true)

exposure_true <- rep(NA, times = n_ind)
for(j in 1:n_ind){
  exposure_true[j] <- max(as.numeric(ps_dists[j,] <= radius_true[j]))
}

# Simulate outcome from Binomial Distribution
# logit(p) = log(p / 1-p) = x*\beta + \theta*exposure
x <- as.matrix(cbind(1, rnorm(n_ind), rnorm(n_ind)))
beta_true <- cbind(0.4, 0.25, -0.1)
eta_true <- cbind(0.1, 0.05, 0.025)
theta_true <- rep(NA, times = n_ind)
for(j in 1:n_ind){
  theta_true[j] <- eta_true[1] + eta_true[2]*radius_true[j] + eta_true[3]*radius_true[j]^2
}

logit_p <- x %*% t(beta_true) + theta_true * exposure_true
trials <- rpois(n_ind, lambda = 30)
probs <- (1.00/(1.00 + exp(-logit_p)))
y <- rbinom(n = n_ind,
            size = trials,
            p = probs)