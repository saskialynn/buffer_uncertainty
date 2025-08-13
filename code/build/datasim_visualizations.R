###############
# Packages
###############
library(fields)
library(msm)#
# library(mnormt)
library(ggplot2)
library(dplyr)
library(sf)
library(mapview)
library(units)
library(mvtnorm)
library(webshot)
library(htmlwidgets)

##########################
# Seed & File Paths
##########################
set.seed(658)
local_path <- file.path("/Users/saskiacomess/Library/CloudStorage/Dropbox/Stanford/9_Research/4_Exposure_Buffer_Uncertainty")
plot_path <- file.path("/Users/saskiacomess/Documents/GitHub/buffer__uncertainty/output/plots/simulation_data")
build_dat_path <- file.path("/Users/saskiacomess/Documents/GitHub/buffer__uncertainty/code/build")
out_dat_path <- file.path("/Users/saskiacomess/Documents/GitHub/buffer__uncertainty/data/clean")

source(file.path(build_dat_path, "Data_Simulation_all_fxns.R"))
################################################
# Load Files Defining Spatial Domain of Interest
###############################################
# Analysis Data (covariates)
analysis <- read.csv(file.path(local_path,
                               "DHS-Madagascar/DHS-Madagascar-Data/MDGC81FL/MDGC81FL.csv"),  
                     header = TRUE)

# Point locations of villages
villages<-sf::st_read(file.path(local_path, 
                                'DHS-Madagascar/DHS-Madagascar-Data/MDGE81FL/MDGE81FL.shp'))

# Geometries of regions in madagascar
madagascar <- sf::st_read(file.path(local_path, 
                                    "DHS-Madagascar/DHS-Madagascar-Data/sdr_subnational_boundaries_2024-01-25/shps/sdr_subnational_boundaries.shp"))
# Source: spatialdata.dhsprogram.com/boundaries/#view=table&countryId=MD

# Point locations of Health Facilities
hfs <- read.csv(file.path(local_path,
                          "DHS-Madagascar/DHS-Madagascar-Data/Health_Facilities/madagascar.csv"),  
                header = TRUE)
hfs_no_NA <- hfs %>% filter(!is.na(X))

hfs_sf <- st_as_sf(hfs_no_NA, 
                   coords = c("X", "Y"), 
                   crs = 4326)

madagascar_map <- mapview(madagascar, alpha.regions = 0.5) +
  mapview(hfs_sf, color = "red", cex = 3) +
  mapview(villages, color = "green", cex = 1)


################################################################################
# Visualize: 
# Distance vs. Correlation w Differing Parameterizations
################################################################################
visualize_distance_vs_correlation <- function(receiver_dist_mat, 
                                              sigma2_phi_value, 
                                              rho_phi_value, 
                                              plot_path) {

  # Compute spatial covariance matrix
  spatial_cov <- sigma2_phi_value * exp(-rho_phi_value * receiver_dist_mat)
  
  # Extract upper triangle elements
  upper_triangle_dist <- upper.tri(receiver_dist_mat)
  upper_triangle_spatial_cov <- upper.tri(spatial_cov)
  
  # Reshape the upper triangle elements into long format
  df <- data.frame(
    Distance = receiver_dist_mat[upper_triangle_dist],
    Spatial_Correlation = spatial_cov[upper_triangle_spatial_cov]
  )
  
  # Find the distance at which spatial correlation first equals zero
  zero_distance <- df$Distance[min(which(df$Spatial_Correlation <= 1e-2))]
  
  # Plot the spatial correlation as a function of distance
  # Define expressions for sigma and rho terms
  sigma_expr <- bquote(sigma[phi]^2 == .(sigma2_phi_value))
  rho_expr <- bquote(rho[phi] == .(rho_phi_value))
  
  p <- ggplot(df, aes(x = Distance, y = Spatial_Correlation)) +
    geom_point() +
    geom_vline(xintercept = zero_distance, color = "red", linetype = "dashed") + 
    labs(x = "Distance (km)", y = "Spatial Correlation", 
         title = bquote("Spatial Covariance vs Distance, " * .(sigma_expr) * ", " * .(rho_expr))
    ) +
    xlim(0, 500) + 
    theme_minimal()
  
  ggsave(file.path(plot_path, 
                   paste0("distance_vs_spatialcorr_plot_sigma2_", 
                          sigma2_phi_value, 
                          "rho_", rho_phi_value,
                          ".png")), 
         plot = p, 
         width = 8, height = 6)
}

# Example usage:
source_receiver_locs <- list(receiver_points = villages$geometry, 
                             source_points = hfs_sf$geometry)
receiver_dist_mat <- sf::st_distance(source_receiver_locs$receiver_points) %>%
  units::drop_units()
receiver_dist_mat <- receiver_dist_mat / 1000
# Visualize with sigma^2 = 1 and rho = 1e-5
visualize_distance_vs_correlation(receiver_dist_mat, 
                                  sigma2_phi_value = 1, 
                                  rho_phi_value = 1e-1,
                                  plot_path = plot_path)

visualize_distance_vs_correlation(receiver_dist_mat, 
                                  sigma2_phi_value = 0.1, 
                                  rho_phi_value = 1e-1,
                                  plot_path = plot_path)

# Visualize with sigma^2 = 1 and rho = 1e-4
visualize_distance_vs_correlation(receiver_dist_mat, 
                                  sigma2_phi_value = 1, 
                                  rho_phi_value = 1,
                                  plot_path = plot_path)

# Visualize with sigma^2 = 1 and rho = 1e-6
visualize_distance_vs_correlation(receiver_dist_mat, 
                                  sigma2_phi_value = 1, 
                                  rho_phi_value = 1e-2,
                                  plot_path = plot_path)



################################################################################
# Visualize: 
# Visualize sampled true radii with varying sigma2_phi values
################################################################################
generate_and_plot <- function(sigma2_phi_value, 
                              rho_phi_value,
                              gamma_value,
                              plot_path) {
  num_datasets <- 10
  true_radii_list <- lapply(1:num_datasets, function(i) {
    sample_true_radii(receiver_locs = source_receiver_locs$receiver_points, 
                      min_radius = 0.001, 
                      max_radius = max_radius, 
                      sigma2_phi_true = sigma2_phi_value,
                      rho_phi_true = rho_phi_value,
                      gamma_true = gamma_value,
                      single_radius = FALSE) 
  })
  
  
  # Combine the datasets into a single data frame
  true_radii_df <- do.call(rbind, true_radii_list)
  colnames(true_radii_df) <- c("radius_true", "psi_star_true", "w")
  
  # Add a column to identify the dataset
  true_radii_df$Dataset <- rep(1:num_datasets, each = nrow(true_radii_df)/num_datasets)
  
  #### Summary stats
  # Compute variance and mean of delta_star
  summary_df <- true_radii_df %>% 
    dplyr::group_by(Dataset) %>%
    dplyr::summarise(radius_true_mean = mean(radius_true),
                     radius_true_sd = sd(radius_true), 
                     psi_star_mean = mean(psi_star_true),
                     psi_star_sd = sd(psi_star_true))
  # Save the summary dataframe
  write.csv(summary_df, 
            file = file.path(plot_path, paste0("summary_df_", sigma2_phi_value, ".csv")), row.names = FALSE)
  
  #### Plotting
  # Define expressions for sigma and rho terms
  sigma_expr <- bquote(sigma[phi]^2 == .(sigma2_phi_value))
  rho_expr <- bquote(rho[phi] == .(rho_phi_value))
  gamma_expr <- bquote(gamma == .(gamma_value))
  gamma_name <- paste0(gamma_value[1], "_", gamma_value[2])
  # Plot sampled radii
  p1 <- ggplot(true_radii_df, aes(x = psi_star_true, y = radius_true)) + 
    geom_point() +
    facet_wrap(~ Dataset, ncol = 5) +
    labs(x = "Psi Star", y = "True Radius", 
         title = bquote("Sampled Radii, " * .(sigma_expr) * ", " * .(rho_expr))) + 
    theme_minimal()
  ggsave(file.path(plot_path, 
                   paste0("sampled_radii_psi_star_plot_sigma2_", 
                          sigma2_phi_value, 
                          "rho_", rho_phi_value,
                          "gamma_", gamma_name,
                          ".png")), 
         plot = p1, 
         width = 8, height = 6)
  
  p2 <- ggplot(true_radii_df, aes(x = radius_true)) + 
    geom_histogram() +
    facet_wrap(~ Dataset, ncol = 5) +
    labs(x = "True Radius", y = "Frequency", 
         title = bquote("Histogram of True Radii, " * .(sigma_expr) * ", " * .(rho_expr))) + 
    theme_minimal()
  ggsave(file.path(plot_path, 
                   paste0("sampled_radii_histogram_sigma2_", 
                          sigma2_phi_value, 
                          "rho_", rho_phi_value,
                          "gamma_", gamma_name,
                          ".png")), 
         plot = p2, 
         width = 8, height = 6)
  
}


# Call the function for different sigma2_phi values
sigma2_phi_values <- c(0.01, 0.1, 1, 10)

likelihood <- "Gaussian"  # options: Gaussian, Bernoulli, Negative Binomial
r_increment <- 100/1000 # distance increments (units: kilometers) for radius sequence
max_radius <- 5000/1000 # maximum possible radius for radius_true (units: kilometers)
n_source <- nrow(hfs_sf) # number of sources to simulate
n_receiver <- nrow(villages) # number of receivers to simulate

for (sigma2_phi_value in sigma2_phi_values) {
  generate_and_plot(sigma2_phi_value = sigma2_phi_value, 
                    rho_phi_value = 1e-1,
                    gamma_value = 1,
                    plot_path = plot_path)
}

############################################
# Visualize spherical correlation exposure 
spherical_sim_dat <- read.csv(file.path(out_dat_path, "spherical_sim_dat_varying_radii_5km_full.csv"))
spherical_sim_dat <- spherical_sim_dat[,-1]

spherical_concetric_exp <- read.csv(file.path(out_dat_path, "concentric_exposure_sphere_varying_radii_5km.csv"))
spherical_annuli_exp <- read.csv(file.path(out_dat_path, "annuli_exposure_sphere_varying_radii_5km.csv"))

Lag <- seq(0.1, 5, 0.1)
compute_spatial_correlation <- function(true_radius, 
                                        r_increment){
  
  phi <- 1/true_radius # controls the range of spatial correlation
  
  # Initialize an empty vector to store spatial correlations
  spatial_correlation <- numeric(length = floor(true_radius / r_increment) + 1)
  
  # Compute spatial correlation at each increment of size r
  for (i in 1:length(spatial_correlation)) {
    r <- (i - 1) * r_increment
    if (r <= 1 / phi) { 
      spatial_correlation[i] <- 1 - 1.5 * phi * r + 0.5 * (phi * r)^3
    } else {
      spatial_correlation[i] <- 0
    }
  }
  return(spatial_correlation)
}

all_spatial_corr <- lapply(spherical_sim_dat$true_radius, function(x) {
  compute_spatial_correlation(x, 
                              r_increment = r_increment)
})

# convert all_spatial_corr to a matrix of dimension n_receiver x n_lag
padded_all_spatial_corr <- lapply(all_spatial_corr, function(x) {
  if (length(x) < length(Lag)) {
    c(x, rep(0, length(Lag) - length(x))) # Pad shorter vectors with zeros
  } else {
    x
  }})

# Convert list of padded vectors into a matrix
all_spatial_corr_matrix <- do.call(rbind, padded_all_spatial_corr) %>% as.data.frame()
colnames(all_spatial_corr_matrix) <- Lag

# Convert the matrix to a data frame suitable for ggplot
n_persons <- nrow(all_spatial_corr_matrix)
n_distances <- ncol(all_spatial_corr_matrix)
# Reshape the correlation matrix to long format
all_spatial_corr_long <- tidyr::pivot_longer(all_spatial_corr_matrix, 
                                             cols = everything(), 
                                             names_to = "Lag", 
                                             values_to = "Correlation")
all_spatial_corr_long$village <- rep(1:n_persons, each = n_distances)
all_spatial_corr_long$Lag <- as.numeric(all_spatial_corr_long$Lag)

# Plot the correlation for each person as a function of distance
plot <- ggplot(all_spatial_corr_long %>% dplyr::filter(village < 300), aes(x = Lag, 
                                                                           y = Correlation, 
                                                                           group = village, 
                                                                           color = factor(village))) +
  scale_color_discrete(guide = "none") +  # Remove the legend
  geom_line(alpha = 0.5) +
  labs(x = "Distance", y = "Correlation", title = "Correlation vs. Distance for Random Subset of Villages") +
  theme_minimal()

ggsave(file.path(plot_path, 
                 "distance_vs_spatialcorr_spherical_kernel_sim_dat.png"), 
       plot = plot, 
       width = 8, height = 6)


###############################################################################
# Visualize a single selected simulated data set

data_complete <- read.csv(file.path(out_dat_path, "spherical_sim_dat_varying_radii_5km_full.csv"))

hist <- ggplot(data_complete, aes(x = true_radius)) + 
  geom_histogram(color = "violetred", fill = "violet") + 
  ggtitle("Distribution of True Radii") + 
  xlab("True Radius (km)") + 
  theme_minimal()

y_vs_radii <- ggplot(data_complete, aes(x = true_radius, y = y)) + 
  geom_point(color = "violetred", fill = "violet") + 
  ggtitle("Outcome (y) vs. True Radius") + 
  xlab("True Radius (km)") + 
  theme_minimal()

y_vs_exp <- ggplot(data_complete, aes(x = true_exposure_sphere, y = y)) + 
  geom_point(color = "violetred", fill = "violet") + 
  ggtitle("Outcome (y) vs. True Exposure") + 
  xlab("True Exposure (Spherical)") + 
  theme_minimal()

y_vs_eq <- ggplot(data_complete, aes(x = 0.2*true_exposure_sphere + 0.5*cv_1 + 0.4*cv_2, y = y)) + 
  geom_point(color = "violetred", fill = "violet") + 
  ggtitle("y = 0.2*Exposure + 0.5*CV_1 + 0.4*CV_2") + 
  xlab("0.2*Exposure + 0.5*CV_1 + 0.4*CV_2") + 
  theme_minimal()

library(gridExtra)
# Combine the plots into a grid
combined_plot <- grid.arrange(hist, y_vs_radii, y_vs_exp, y_vs_eq, ncol = 2)

ggsave(file.path(plot_path, 
                 "selected_sim_dataset_vis_rmax_5km.png"), 
       plot = combined_plot, 
       width = 8, height = 6)


