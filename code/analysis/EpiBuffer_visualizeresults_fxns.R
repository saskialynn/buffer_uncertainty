
# ==============================================================================
# EpiBuffer Output Helper Functions: Visualize Results ----
# PURPOSE: 
#   Helper functions to plot outputs of EpiBuffer models: 
#     plot_radius_exptheta_map
#     plot_SpatialBuffer_results_realdata
#     plot_SpatialBuffer_results_simdata
#     plot_SpatialBuffer_gamma
#     plot_SpatialBuffer_beta
#     plot_SpatialBuffer_radii_trace
#     plot_SingleBuffer_results_realdata
#     plot_SingleBuffer_results_simdata
# DEPENDENCIES: 
#   Custom functions from EpiBuffer_resultssummary_fxns.R: 
#       compute_radius_posterior_summary(), compute_theta_posterior_summary()
#   Standard packages: ggplot2, dplyr, tidyr, gridExtra
#   File paths: plots_dir
# ==============================================================================

library(tools)
library(ggplot2)
library(dplyr)
library(tidyr)
library(gridExtra)
source(file.path(analysis_dir, "EpiBuffer_resultssummary_fxns.R"))

# -----------------------------------------------------------------------------
# FUNCTION: plot_radius_exptheta_map ----
# PURPOSE:
#   Plot radii posterior means or median on map of Madagascar
#   colored by exposure*theta value
#   using results from SpatialBuffer analysis
# INPUT:
#   model_input:    Data used as input to fit SpatialBuffer model. Should include
#                   full_data dataframe with DHSID and geometry columns
#   cluster_summaries: posterior summary of results, one per cluster
#   madagascar_geometry: hfs object with geometry of madagascar
#                        must contain PROVINC column with names that correspond to 
#                        select_province name
#   hfs_sf:  sf object containing geometries of exposure locations
#   model_name: "fixed", "single", "spatial0", "spatial1"
#   model_xw_name: x and w covariate specification
#   exposure_indicator: 0, 1, 2
#   model_xw_type_lookup: lookup table for nice model names
#   exposure_indicator_lookup: lookup table for nice exposure names
#   pretty_label_mappings: lookkup tale for nice model names
#   exptheta_lim: numeric limits on exposure*theta range
#   radius_max: maximum radius value (km)
#   province_name: Character, name of province that analysis was conducted on; 
#                    must correspond to value in PROVINC column of madagascar_geometry
#   y_stat: "mean" or "median"
#   interval_type: "ci" or "hdi"
#   save_plot: TRUE or FALSE
# DEPENDENCIES: 
#   compute_radius_posterior_summary(),
#   dplyr, sf, ggplot2, gridExtra, ggsave().
# OUTPUT:
#   A plot saved as a PNG file in the specified directory.
# -----------------------------------------------------------------------------
plot_radius_exptheta_map <- function(model_input, 
                                     cluster_summaries, 
                                     madagascar_geometry, 
                                     hfs_sf, 
                                     model_name, 
                                     model_xw_type,
                                     exposure_indicator,
                                     model_xw_type_lookup,
                                     exposure_indicator_lookup,
                                     pretty_label_mappings,
                                     exptheta_lim,
                                     radius_max = 20,
                                     province_name = "TOLIARA", 
                                     y_stat = c("mean", "median"),
                                     interval_type = c("ci", "hdi"),
                                     save_plot = TRUE, 
                                     save_dir = NULL) {
  
  y_stat <- match.arg(y_stat)
  interval_type <- match.arg(interval_type)
  
  y_col_radius <- paste0("posterior.", y_stat, ".radius")
  y_col_exptheta <- paste0("posterior.", y_stat, ".exptheta")
  y_col_exptheta_hdi_null <- "exptheta_hdi_NULL"
  
  label_map <- pretty_label_mappings[[model_name]]
  exposure_name_pretty <- exposure_indicator_lookup[exposure_indicator]
  model_xw_type_pretty <- model_xw_type_lookup[model_xw_type]
  
  cluster_summary <- cluster_summaries[[model_name]][["cluster_summary"]]
  
  # Cluster coordinates
  coords_sf <- model_input$full_data %>% 
    dplyr::select(DHSID, v001, geometry, type_of_residence_f, URBAN_RURA) %>%
    st_as_sf(crs = 4326) %>% 
    distinct(v001, .keep_all = TRUE)
  
  coords_sf <- bind_cols(coords_sf, cluster_summary)
  
  # Project for buffering
  coords_sf_proj <- st_transform(coords_sf, crs = 32738)
  
  # Buffer each point by posterior.radius (km -> m)
  coords_sf_buffered <- st_buffer(coords_sf_proj, dist = coords_sf[[y_col_radius]] * 1000)
  
  # Back to WGS84 for plotting
  coords_sf_buffered_wgs <- st_transform(coords_sf_buffered, crs = 4326)
  
  # Madagascar geometry
  madagascar_wgs <- st_transform(madagascar_geometry, crs = 4326)
  madagascar_province_wgs <- madagascar_wgs %>% 
    dplyr::filter(PROVINC == province_name)
  
  # Filter facilities within radius_max of at least one cluster
  exposure_dists_small <- model_input$exposure_dists[, !apply(model_input$exposure_dists > radius_max, 2, all)]
  hfs_sf_wgs <- st_transform(hfs_sf, crs = 4326)
  hfs_sf_wgs_select <- hfs_sf_wgs %>% 
    dplyr::filter(hfs_id %in% colnames(exposure_dists_small))
  
  #message("Max posterior ", y_stat, " exp*theta = ", max(cluster_summary[[y_col_exptheta]], na.rm = TRUE))
  #message("Min posterior ", y_stat, " exp*theta = ", min(cluster_summary[[y_col_exptheta]], na.rm = TRUE))
  
  message("Max posterior ", y_stat, " exp*theta (significant only) = ", 
          max(cluster_summary %>% filter(exptheta.hdi.NULL != 1) %>% pull(.data[[y_col_exptheta]]), na.rm = TRUE))
  
  message("Min posterior ", y_stat, " exp*theta (significant only) = ", 
          min(cluster_summary %>% filter(exptheta.hdi.NULL != 1) %>% pull(.data[[y_col_exptheta]]), na.rm = TRUE))
  
  # Prepare data with explicit "type" columns for legend mapping
  coords_sf_buffered_wgs <- coords_sf_buffered_wgs %>%
    mutate(cluster_type = case_when(
      exptheta.hdi.NULL == 0 ~ "Cluster (Exp × Theta Not Null)",
      exptheta.hdi.NULL == 1 ~ "Cluster (Exp × Theta Null)"
    ))
  
  # Plot
  plot <- ggplot() +
    # Province outline
    geom_sf(data = madagascar_province_wgs, fill = NA, color = "#332288", size = 0.5) +
    
    # Health Facility Locations
    geom_sf(data = hfs_sf_wgs_select %>% mutate(type = "Health Facility"),
            aes(color = type), shape = 21, fill = "darkred", size = 2, alpha = 0.9, show.legend = "point") +
    
    # Grey buffers (NULL clusters)
    geom_sf(data = coords_sf_buffered_wgs %>% filter(exptheta.hdi.NULL == 1), 
            fill = "grey80", alpha = 0.7, color = NA, show.legend = FALSE) +
    
    # Colored buffers (significant clusters)
    geom_sf(data = coords_sf_buffered_wgs %>% filter(exptheta.hdi.NULL == 0), 
            aes(fill = .data[[y_col_exptheta]]), alpha = 0.7, color = NA) +
    
    # Cluster outlines (Not Null and Null) — shape enforced via color mapping
    geom_sf(data = coords_sf_buffered_wgs, 
            aes(color = cluster_type), fill = NA, size = 2, stroke = 0.8, show.legend = "point") +
    
    coord_sf(xlim = c(43, 48), ylim = c(-26, -18), expand = FALSE) +
    theme_void() +
    
    # labs(
    #   fill = glue::glue("Exposure × Theta\nPosterior {stringr::str_to_title(y_stat)}"),
    #   color = "Type"
    # ) +
    
    labs(
      fill = bquote(
        z*"{"*bold(s)[j]*"; "*delta*"("*bold(s)[j]*")"*"}" ~
          theta*"{"*delta*"("*bold(s)[j]*")"*"}" ~
          .(paste0("\nPosterior ", stringr::str_to_title(y_stat)))
      ),
      color = "Type"
    ) + 
    
    scale_fill_viridis_c(
      limits = exptheta_lim,
      na.value = "grey80",  
      guide = guide_colorbar(order = 2)
    ) +
    
    scale_color_manual(
      values = c(
        "Health Facility" = "darkred", 
        "Cluster (Exp × Theta Not Null)" = "black", 
        "Cluster (Exp × Theta Null)" = "grey50"
      ),
      breaks = c(
        "Health Facility", 
        "Cluster (Exp × Theta Not Null)", 
        "Cluster (Exp × Theta Null)"
      ),
      labels = c(
        "Health Facility", 
        expression(
          "Cluster: "*z*"{"*bold(s)[j]*"; "*delta*"("*bold(s)[j]*")"*"}" ~
            theta*"{"*delta*"("*bold(s)[j]*")"*"}"
        ),
        expression(
          "Cluster: "*z*"{"*bold(s)[j]*"; "*delta*"("*bold(s)[j]*")"*"}" ~
            theta*"{"*delta*"("*bold(s)[j]*")"*"}"*" (Null)"
        )
      ),
      guide = guide_legend(
        order = 1,
        override.aes = list(
          shape = 21,   # Circle
          fill = c("darkred", NA, "grey50"),  # red fill for HF, NA (empty) for clusters
          stroke = 0.8,
          size = 4
        )
      )
    )+
    theme(
      plot.title = element_text(hjust = 0.5),
      legend.position = "right",
      strip.text = element_text(size = 16, face = "bold"),
      legend.title = element_text(size = 14, face = "bold"),
      legend.text = element_text(size = 12),
      legend.key.size = unit(1.2, "lines"),
      legend.spacing = unit(0.5, "cm")
    )
  if (save_plot) {
    ggsave(
      paste0(model_name, "_", model_xw_type, 
             "_exposure", exposure_indicator, 
             "_radius_exptheta_map_", y_stat, ".png"),
      plot = plot,
      device = "png",
      dpi = 400,
      width = 20, height = 20, units = "cm",
      path = file.path(save_dir, paste0("Exposure", exposure_indicator)))
  } else {
    print(plot)
  }
}

# -----------------------------------------------------------------------------
# FUNCTION: plot_SpatialBuffer_results_realdata ----
# PURPOSE:
#   Generate and save plots summarizing the results from a SpatialBuffer analysis
#   where the input data are real data (i.e. true parameter values unknown)
#   Produces the following plots: 
#   histograms for posterior means or modes of radius and theta
#   traceplot and histogram of negative log-likelihood
# INPUT:
#   results_full: List, output from SpatialBuffer analysis, including posterior 
#                 samples of radius, theta, and negative log-likelihood.
#   results_posterior_summary: output from compute_radius_posterior_summary and
#                               compute_theta_posterior_summary
#   NOTE: input either results_full or results_posterior_summary - not both!
#   exposure_times_theta: precomputed exposure at posterior mean radii
#                         times posterior mean theta
#   radius_plot_type: "mean" or "median"; which posterior summary to plot
#   plot_title:   Character, title for the combined plot; can be NULL
#   save_string:  Character, base name for the saved plot file.
#   burn_in:      Numeric, number of burn-in iterations to discard.
#                 NULL if inputing results_posterior_summary
#   thin:         Numeric, thinning factor for MCMC samples.
#                 NULL if inputing results_posterior_summary
# DEPENDENCIES: 
#   compute_radius_posterior_summary(), compute_theta_posterior_summary(), 
#   ggplot2, gridExtra, ggsave().
# OUTPUT:
#   A combined plot saved as a PNG file in the specified directory.
# -----------------------------------------------------------------------------
plot_SpatialBuffer_results_realdata <- function(results_full = NULL,
                                                results_posterior_summary = NULL,
                                                exposure_times_theta,
                                                plot_type = "median", # median, mean
                                                radius_max = 20, 
                                                plot_title,
                                                save_string, 
                                                burn_in = NULL,
                                                thin = NULL){
  today_date <- format(Sys.Date(), "%m%d%Y")
  
  if(!is.null(results_full)){ # if full results (all samples) provided
    mcmc_samples <- length(results_full$neg_two_loglike)
    keep_set <- seq((burn_in + 1), mcmc_samples, thin)
    
    ## RADII ###
    radius_post_summary <- compute_radius_posterior_summary(results_full$radius, 
                                                            burn_in = burn_in, 
                                                            thin = thin)
    radius_post_summary <- cbind(radius_post_summary, exp_theta = exposure_times_theta)
    
    theta_post_summary <- compute_theta_posterior_summary(results_theta = results_full$theta, 
                                                          m_max = results_full$exposure_scale, 
                                                          burn_in = burn_in, 
                                                          thin = thin)
  }
  
  if(!is.null(results_posterior_summary)){ # if summary results provided
    radius_post_summary <- cbind(results_posterior_summary$radius_posterior_summary, exp_theta = exposure_times_theta)
    theta_post_summary <- results_posterior_summary$theta_posterior_summary
  }
  
  radius_post_summary$exp_theta_nonzero <- ifelse(radius_post_summary$exp_theta != 0, 
                                                  1, 0) %>% as.factor()
  
  radius_post_summary_cluster <- radius_post_summary %>%
    dplyr::distinct(across(-cluster), .keep_all = TRUE)
  
  theta_post_summary_cluster <- theta_post_summary %>%
    dplyr::distinct(across(-cluster), .keep_all = TRUE)
  
  if(plot_type == "median"){
    save_string_new <- paste0(tools::file_path_sans_ext(save_string), "_median.png")
    
    radius_hist <- ggplot(radius_post_summary , aes(x = posterior.median)) + 
      geom_histogram(bins = 40, fill = "#332288", color = "black") + 
      xlab("Posterior Median of Radius (km) by Unit of Analysis") + 
      theme_bw() + 
      theme(axis.text.x=element_text(size=12))
    
    radius_scatter <- ggplot(radius_post_summary_cluster, 
                             aes(x = cluster, y = posterior.median)) + 
      geom_point(aes(color = exp_theta_nonzero)) + 
      geom_errorbar(aes(ymin = lower95, ymax = upper95, 
                        color = exp_theta_nonzero))  + 
      ylim(0, radius_max) +
      xlab("Cluster") + ylab("Radius Posterior Median with 95% CI") +
      theme_bw() + 
      theme(axis.text.x=element_blank()) + 
      scale_color_manual(name = "Exposure*Theta", 
                         values = c("#332288", "#AA4499"),  
                         labels = c("=0", "!=0"))
    
    if(nrow(theta_post_summary_cluster) == 1){ #single theta fitted for all outcome units
      theta_hist <- ggplot(theta_post_summary_cluster, 
                           aes(x = cluster, y = posterior.median)) + 
        geom_point() + 
        geom_errorbar(aes(ymin = lower95, ymax = upper95))  + 
        ylim(theta_post_summary_cluster$lower95 - 1, 
             theta_post_summary_cluster$upper95 + 1) + 
        xlab("All Clusters") + ylab("Theta Posterior Median with 95% CI") +
        theme_bw() + 
        theme(axis.text.x=element_blank())
    }else{
      theta_hist <- ggplot(theta_post_summary , aes(x = posterior.median)) + 
        geom_histogram(bins = 40, fill = "#332288", color = "black") +
        xlab("Posterior Median of Theta by Unit of Analysis") + 
        theme_bw() + 
        theme(axis.text.x=element_text(size=12))
    }
    
    
  }else if(plot_type == "mean"){
    save_string_new <- paste0(tools::file_path_sans_ext(save_string), "_mean.png")
    
    radius_hist <- ggplot(radius_post_summary , aes(x = posterior.mean)) + 
      geom_histogram(bins = 40, fill = "#332288", color = "black") + 
      xlab("Posterior Mean of Radius (km) by Unit of Analysis") + 
      theme_bw() + 
      theme(axis.text.x=element_text(size=12))
    
    radius_scatter <- ggplot(radius_post_summary_cluster, 
                             aes(x = cluster, y = posterior.mean)) + 
      geom_point(aes(color = exp_theta_nonzero)) + 
      geom_errorbar(aes(ymin = lower95, ymax = upper95, 
                        color = exp_theta_nonzero))  + 
      ylim(0, radius_max) +
      xlab("Cluster") + ylab("Radius Posterior Mean with 95% CI") +
      theme_bw() + 
      theme(axis.text.x=element_blank()) + 
      scale_color_manual(name = "Exposure*Theta", 
                         values = c("#332288", "#AA4499"),  # Adjust colors as needed
                         labels = c("=0", "!=0"))
    
    if(nrow(theta_post_summary_cluster) == 1){ #single theta fitted for all outcome units
      theta_hist <- ggplot(theta_post_summary_cluster, 
                           aes(x = cluster, y = posterior.mean)) + 
        geom_point() + 
        geom_errorbar(aes(ymin = lower95, ymax = upper95))  + 
        ylim(theta_post_summary_cluster$lower95 - 1, 
             theta_post_summary_cluster$upper95 + 1) + 
        xlab("All Clusters") + ylab("Theta Posterior Mean with 95% CI") +
        theme_bw() + 
        theme(axis.text.x=element_blank())
    }else{
      theta_hist <- ggplot(theta_post_summary , aes(x = posterior.mean)) + 
        geom_histogram(bins = 40, fill = "#332288", color = "black") +
        xlab("Posterior Mean of Theta by Unit of Analysis") + 
        theme_bw() + 
        theme(axis.text.x=element_text(size=12))
    }
  }
  
  ## NEGATIVE TWO LOG LIKELIHOOD ##
  if(!is.null(results_full)){
    likelihood_df <- data.frame(results_full$neg_two_loglike)
    colnames(likelihood_df) <- "negative_two_loglikelihood"
    likelihood_df$mcmc_iteration <- seq(1, nrow(likelihood_df))
    likelihood_df <- likelihood_df[keep_set, ] %>% filter(mcmc_iteration > burn_in)
    
    loglike_traceplot <- ggplot(likelihood_df, 
                                aes(x = mcmc_iteration, y = negative_two_loglikelihood)) +
      geom_line(size = 1) + 
      xlab("MCMC Iteration") +
      ylab("-2 * Log-Likelihood") + 
      theme_bw() + 
      theme(axis.text.x=element_text(size=12))
    
    loglike_hist <- ggplot(likelihood_df, 
                           aes(x = negative_two_loglikelihood)) + 
      geom_histogram(bins = 40) + 
      xlab("-2 * Log-Likelihood") + 
      theme_bw() + 
      theme(axis.text.x=element_text(size=12))
    
    ## COMBINE ALL PLOTS IN ONE FIGURE ##
    combined_plot <- grid.arrange(
      radius_hist, 
      radius_scatter,
      theta_hist, 
      loglike_traceplot, 
      ncol = 2, 
      top = plot_title
    )
  }
  
  if(!is.null(results_posterior_summary)){
    ## COMBINE ALL PLOTS IN ONE FIGURE ##
    combined_plot <- grid.arrange(
      radius_hist, 
      radius_scatter,
      theta_hist, 
      ncol = 2, 
      top = plot_title
    )
  }
  
  ggsave(
    save_string_new,
    plot = combined_plot,
    device = "png", 
    width = 40, height = 20, units = "cm", 
    path = plots_dir)
}
# -----------------------------------------------------------------------------

# -----------------------------------------------------------------------------
# FUNCTION: plot_SpatialBuffer_results_simdata ----
# PURPOSE:
#   Generate and save plots summarizing the results from a SpatialBuffer analysis.
#   where the input data are simulated (i.e. true parameter values known)
#   Produces the following plots: 
#   histograms for posterior means or modes of radius and theta, with true
#   values of parameters indicated on plot
#   traceplot and histogram of negative log-likelihood
# INPUT:
#   results:      List, output from SpatialBuffer analysis, including posterior 
#                 samples of radius, theta, and negative log-likelihood.
#   theta_true:   Numeric, True value(s) of theta
#   radius_true:  Numeric, True value(s) of radius
#   plot_title:   Character, title for the combined plot.
#   save_string:  Character, base name for the saved plot file.
#   burn_in:      Numeric, number of burn-in iterations to discard.
#   thin:         Numeric, thinning factor for MCMC samples.
# DEPENDENCIES: 
#   compute_radius_posterior_summary(), compute_theta_posterior_summary(), 
#   ggplot2, gridExtra, ggsave().
# OUTPUT:
#   A combined plot saved as a PNG file in the specified directory.
# -----------------------------------------------------------------------------
# plot Spatial Buffer results - simulation study version
plot_SpatialBuffer_results_simdata <- function(results, 
                                               pd_model,
                                               theta_true, 
                                               radius_true,
                                               theta_abline, 
                                               radius_abline,
                                               burn_in, 
                                               thin,
                                               plot_title,
                                               save_plot,
                                               save_string = NULL) {
  today_date <- format(Sys.Date(), "%m%d%Y")
  mcmc_samples <- length(results$neg_two_loglike)
  keep_set <- seq((burn_in + 1), mcmc_samples, thin)
  
  ## RADII ###
  radii_thinned <- get_posterior_samples_radius(results$radius, 
                                                burn_in = burn_in, 
                                                thin = thin)
  radius_post_summary <- compute_posterior_summary(radii_thinned, 
                                                   exponentiate = FALSE)
  
  radius_post_summary$radius_true <- radius_true
  
  # compute_theta_posterior_summary uses m_max to unscale the thetas
  thetas_thinned <- get_posterior_samples_theta(results$theta, 
                                                m_max = results$exposure_scale, 
                                                burn_in = burn_in, 
                                                thin = thin)
  theta_post_summary <- compute_posterior_summary(thetas_thinned, 
                                                  exponentiate = FALSE)
  theta_post_summary$theta_true <- theta_true
  
  radius_scatter <- ggplot(radius_post_summary, 
                           aes(x = radius_true, y = posterior.median)) + 
    geom_point() + 
    # geom_errorbar(aes(ymin = lower95, ymax = upper95), # Add credible intervals
    #               width = 0.2, 
    #               color = "grey", alpha = 0.6) + 
    xlim(0, 20) + 
    ylim(0, 20) +
    xlab("True Radius") +
    ylab("Radius Posterior Median") + 
    theme_bw()
  if(radius_abline == TRUE){
    radius_scatter <- radius_scatter + geom_abline(slope = 1, intercept = 0, color = "red") 
  }
  
  if(pd_model > 0){
    
    theta_scatter <- ggplot(theta_post_summary, 
                            aes(x = theta_true, y = posterior.median)) + 
      geom_point() + 
      # geom_errorbar(aes(ymin = lower95, ymax = upper95), # Add credible intervals
      #               width = 0.2, 
      #               color = "grey", alpha = 0.6) + 
      #xlim(min(theta_true)-1, max(theta_true)+1) + 
      ylim(min(theta_true, theta_post_summary$posterior.median), 
           max(theta_true, theta_post_summary$posterior.median)) +
      xlab("True Theta") +
      ylab("Theta Posterior Median") + 
      theme_bw()
    
    if(theta_abline == TRUE){
      theta_scatter <- theta_scatter + geom_abline(slope = 1, intercept = 0, color = "red") 
    }
    
    theta_plot <- theta_scatter
  }else if(pd_model == 0){ # all columns are identical
    # UNSCALE posterior THETAS
    #theta_df <- data.frame(t(results$theta)) / results$exposure_scale
    #theta_df <- data.frame(theta = theta_df[,1])
    theta_df <- data.frame(theta = thetas_thinned[,1])
    theta_hist <- ggplot(theta_df, aes(x = theta)) + 
      geom_histogram(bins = 40) + 
      geom_vline(xintercept = theta_true, color = "red") +
      xlab("Theta Posterior Samples") + 
      theme_bw() + 
      theme(axis.text.x=element_text(size=12))
    theta_plot <- theta_hist
  }
  
  
  ## NEGATIVE TWO LOG LIKELIHOOD ##
  likelihood_df <- data.frame(results$neg_two_loglike)
  colnames(likelihood_df) <- "negative_two_loglikelihood"
  likelihood_df$mcmc_iteration <- seq(1, nrow(likelihood_df))
  likelihood_df <- likelihood_df[keep_set, ] %>% filter(mcmc_iteration > burn_in)
  
  loglike_traceplot <- ggplot(likelihood_df, 
                              aes(x = mcmc_iteration, y = negative_two_loglikelihood)) +
    geom_line(size = 1) + 
    xlab("MCMC Iteration") +
    ylab("-2 * Log-Likelihood") + 
    theme_bw() + 
    theme(axis.text.x=element_text(size=12))
  
  loglike_hist <- ggplot(likelihood_df, 
                         aes(x = negative_two_loglikelihood)) + 
    geom_histogram(bins = 40) + 
    xlab("-2 * Log-Likelihood") + 
    theme_bw() + 
    theme(axis.text.x=element_text(size=12))
  
  #blank_plot <- grid::nullGrob()
  
  ## COMBINE ALL PLOTS IN ONE FIGURE ##
  combined_plot <- grid.arrange(
    radius_scatter,
    theta_plot, 
    loglike_traceplot, 
    loglike_hist,
    ncol = 2, 
    top = plot_title
  )
  
  if(save_plot == TRUE){
    ggsave(
      paste0(today_date, "_", tools::file_path_sans_ext(save_string), ".png"),
      plot = combined_plot,
      device = "png", 
      width = 40, height = 20, units = "cm", 
      path = plots_dir)
  }
  return(combined_plot)
}

# -----------------------------------------------------------------------------
# FUNCTION: plot_SpatialBuffer_gamma, plot_SpatialBuffer_beta ----
# PURPOSE:
#   Generate and save plots summarizing the results from a SpatialBuffer analysis.
# INPUT:
#   results:      List, output from SpatialBuffer analysis, including posterior 
#                 samples of radius, theta, and negative log-likelihood.
#   save_string:  Character, base name for the saved plot file.
#   burn_in:      Numeric, number of burn-in iterations to discard.
#   thin:         Numeric, thinning factor for MCMC samples.
# DEPENDENCIES: 
#   ggplot2, tools
# OUTPUT:
#   A plot saved as a PNG file in the specified directory.
# -----------------------------------------------------------------------------
plot_SpatialBuffer_gamma <- function(results, 
                                     save_string, 
                                     burn_in, 
                                     thin){
  
  today_date <- format(Sys.Date(), "%m%d%Y")
  gamma_df <- data.frame(t(results$gamma))
  colnames(gamma_df) <- paste0("gamma_", 1:ncol(gamma_df))
  gamma_df$mcmc_iteration <- seq(1, nrow(gamma_df), 1)
  keep_set <- seq((burn_in + 1), nrow(gamma_df), thin)
  gamma_df <- gamma_df[keep_set,]
  
  gammas_long <- gamma_df %>%
    pivot_longer(cols = -mcmc_iteration, 
                 names_to = "gamma_type", 
                 values_to = "gamma_value")
  
  # Create the traceplot for each gamma column using facet_wrap
  gamma_traceplot <- ggplot(gammas_long, 
                            aes(x = mcmc_iteration, y = gamma_value)) +
    geom_line() +
    facet_wrap(~gamma_type, scales = "free_y") +  # One plot per gamma
    labs(title = "Traceplots of Gammas",
         x = "MCMC Iteration",
         y = "Gamma Value") + 
    theme_bw() +
    theme(axis.text.y = element_text(size = 12))
  
  ggsave(
    paste0(tools::file_path_sans_ext(save_string), "_gammatraceplots.png"),
    plot = gamma_traceplot,
    device = "png", 
    width = 40, height = 20, units = "cm", 
    path = plots_dir)
  
}

plot_SpatialBuffer_beta <- function(results, 
                                    save_string, 
                                    burn_in, 
                                    thin){
  
  today_date <- format(Sys.Date(), "%m%d%Y")
  beta_df <- data.frame(t(results$beta))
  colnames(beta_df) <- paste0("beta_", 1:ncol(beta_df))
  beta_df$mcmc_iteration <- seq(1, nrow(beta_df), 1)
  keep_set <- seq((burn_in + 1), nrow(beta_df), thin)
  beta_df <- beta_df[keep_set,]
  
  betas_long <- beta_df %>%
    pivot_longer(cols = -mcmc_iteration, 
                 names_to = "beta_type", 
                 values_to = "beta_value")
  
  # Create the traceplot for each gamma column using facet_wrap
  beta_traceplot <- ggplot(betas_long, 
                           aes(x = mcmc_iteration, y = beta_value)) +
    geom_line() +
    facet_wrap(~beta_type, scales = "free_y") +  # One plot per gamma
    xlab("MCMC Iteration") +
    ylab("Beta Value") +
    theme_bw() +
    theme(axis.text.y = element_text(size = 12))
  
  ggsave(
    paste0(tools::file_path_sans_ext(save_string), "_betatraceplots.png"),
    plot = beta_traceplot,
    device = "png", 
    width = 40, height = 20, units = "cm", 
    path = plots_dir)
  
}

# -----------------------------------------------------------------------------
# FUNCTION: plot_SpatialBuffer_radii_trace ----
# PURPOSE:
#   Generate and save plots summarizing the results from a SpatialBuffer analysis.
# INPUT:
#   results:      List, output from SpatialBuffer analysis, including posterior 
#                 samples of radius, theta, and negative log-likelihood.
#   cluster_ids:  IDs of the cluster membership for each obs. 
#                 Must be in SAME ORDER as results
#   save_string:  Character, base name for the saved plot file.
#   burn_in:      Numeric, number of burn-in iterations to discard.
#   thin:         Numeric, thinning factor for MCMC samples.
# DEPENDENCIES: 
#   ggplot2, tools
# OUTPUT:
#   A plot saved as a PNG file in the specified directory.
# -----------------------------------------------------------------------------
plot_SpatialBuffer_radii_trace <- function(results, 
                                           save_string,
                                           burn_in, 
                                           thin, 
                                           cluster_ids = NULL,
                                           sampled_obs = NULL,
                                           num_radii_sample = 12,
                                           random_seed = 123){
  today_date <- format(Sys.Date(), "%m%d%Y")
  
  # randomly sample some radii to create traceplots
  # don't allow re-sampling from same cluster
  set.seed(random_seed) # for reproducibility
  if(is.null(sampled_obs)){
    unique_clusters <- unique(cluster_ids)  # Get all unique clusters
    sampled_clusters <- sample(unique_clusters, num_radii_sample)  # Sample clusters
    sampled_obs <- cluster_ids %in% sampled_clusters & !duplicated(cluster_ids)
  }
  
  # Create a data frame suitable for ggplot - long format
  results_df <- data.frame(t(results$radius)) # after transpose: rows = mcmc_samples, col = individuals
  selected_radii_data <- results_df[ , sampled_obs]
  colnames(selected_radii_data) <- sampled_clusters
  selected_radii_data$mcmc_iteration <- seq(1, nrow(selected_radii_data), 1)
  keep_set <- seq((burn_in + 1), nrow(selected_radii_data), thin)
  selected_radii_data <- selected_radii_data[keep_set,]
  
  long_radii_data <- tidyr::pivot_longer(
    data = selected_radii_data,
    cols = -mcmc_iteration,       # All columns except 'mcmc_iteration'
    names_to = "Outcome_Unit",    # The new column name for the original column names
    values_to = "Radius"          # The new column name for the values
  )
  
  # Plot traceplots using ggplot
  radii_traceplot <- ggplot(long_radii_data, 
                            aes(x = mcmc_iteration, y = Radius, color = Outcome_Unit)) +
    geom_line() +
    facet_wrap(~ Outcome_Unit, scales = "free_y") +
    labs(title = "Traceplots of Radius for Randomly Sampled Outcome Units",
         x = "MCMC Iteration",
         y = "Radius") +
    ylim(0, 20) +
    theme_bw() + 
    theme(legend.position = "none")
  
  ggsave(paste0(tools::file_path_sans_ext(save_string), "_selectradiitraceplots.png"), 
         plot = radii_traceplot,
         device = "png", 
         width = 40, height = 20, units = "cm", 
         path = plots_dir)
  
}

# -----------------------------------------------------------------------------
# FUNCTION: plot_SingleBuffer_results_realdata ----
# PURPOSE:
#   Generate and save plots summarizing the results from a SingleBuffer analysis.
#   Produces the following plots: 
#   
# INPUT:
#   results:      List, output from SingleBuffer analysis, including posterior 
#                 samples of radius, theta, and negative log-likelihood.
#   plot_title:   Character, title for the combined plot.
#   save_string:  Character, base name for the saved plot file.
#   burn_in:      Numeric, number of burn-in iterations to discard.
#   thin:         Numeric, thinning factor for MCMC samples.
# DEPENDENCIES: 
#   
# OUTPUT:
#   A combined plot saved as a PNG file in the specified directory.
# -----------------------------------------------------------------------------
plot_SingleBuffer_results_realdata <- function(results, 
                                               plot_title,
                                               save_string, 
                                               burn_in,
                                               thin){
  today_date <- format(Sys.Date(), "%m%d%Y")
  mcmc_samples <- length(results$radius)
  results_df <- data.frame(radius = results$radius, 
                           theta = t(results$theta) / results$exposure_scale,
                           neg_two_loglike = results$neg_two_loglike,
                           mcmc_iteration = seq(1, mcmc_samples, 1))
  
  keep_set <- seq((burn_in + 1), mcmc_samples, thin)
  results_df <- results_df[keep_set,]
  
  radius_traceplot <- ggplot(results_df, aes(x = mcmc_iteration, y = radius)) + 
    geom_line(size = 1) + 
    xlab("MCMC Iteration") + 
    ylab("Radius (km)") +
    theme_bw() + 
    theme(axis.text.y=element_text(size=12))
  
  radius_hist <- ggplot(results_df, aes(x = radius)) + 
    geom_histogram(bins = 40) + 
    xlab("Radius (km)") + 
    theme_bw() + 
    theme(axis.text.x=element_text(size=12))
  
  theta_traceplot <- ggplot(results_df, aes(x = mcmc_iteration, y = theta)) + 
    geom_line() + 
    xlab("MCMC Iteration") + 
    ylab("Theta") +
    theme_bw()  + 
    theme(axis.text.y=element_text(size=12))
  
  theta_hist <- ggplot(results_df, aes(x = theta)) + 
    geom_histogram(bins = 40) + 
    xlab("Theta") + 
    theme_bw() + 
    theme(axis.text.x=element_text(size=12))
  
  loglike_traceplot <- ggplot(results_df, aes(x = mcmc_iteration, y = neg_two_loglike)) +
    geom_line(size = 1) + 
    xlab("MCMC Iteration") +
    ylab("-2*log(likelihood)") + 
    theme_bw() + 
    theme(axis.text.x=element_text(size=12))
  
  loglike_hist <- ggplot(results_df, aes(x = neg_two_loglike)) + 
    geom_histogram(bins = 40) + 
    xlab("-2*log(likelihood)") + 
    theme_bw() + 
    theme(axis.text.x=element_text(size=12))
  
  combined_plot <- grid.arrange(radius_traceplot, 
                                radius_hist, 
                                theta_traceplot, 
                                theta_hist, 
                                loglike_traceplot,
                                loglike_hist,
                                ncol = 2, 
                                top = plot_title)
  
  ggsave(paste0(today_date, "_", save_string, ".png"), 
         plot = combined_plot,
         device = "png", 
         width = 40, height = 20, units = "cm", 
         path = plots_dir)
  return(combined_plot)
}

# -----------------------------------------------------------------------------
# FUNCTION: plot_SingleBuffer_results_simdata ----
# PURPOSE:
#   Generate and save plots summarizing the results from a SingleBuffer analysis.
#   when the input data are simualted (ie true parameter values known)
#   Produces the following plots: 
#   
# INPUT:
#   results:      List, output from SingleBuffer analysis, including posterior 
#                 samples of radius, theta, and negative log-likelihood.
#   plot_title:   Character, title for the combined plot.
#   save_string:  Character, base name for the saved plot file.
#   burn_in:      Numeric, number of burn-in iterations to discard.
#   thin:         Numeric, thinning factor for MCMC samples.
# DEPENDENCIES: 
#   
# OUTPUT:
#   A combined plot saved as a PNG file in the specified directory.
# -----------------------------------------------------------------------------
plot_SingleBuffer_results_simdata <- function(results, 
                                              theta_true, 
                                              radius_true,
                                              burn_in,
                                              thin,
                                              plot_title,
                                              save_plot, 
                                              save_string = NULL) {
  today_date <- format(Sys.Date(), "%m%d%Y")
  
  mcmc_samples <- length(results$radius)
  results_df <- data.frame(radius = results$radius, 
                           theta = t(results$theta) / results$exposure_scale, #UNSCALE THETA POSTERIOR SAMPLES
                           neg_two_loglike = results$neg_two_loglike,
                           mcmc_iteration = seq(1, mcmc_samples, 1))
  
  keep_set <- seq((burn_in + 1), mcmc_samples, thin)
  results_df <- results_df[keep_set,]
  
  # Create plots
  radius_traceplot <- ggplot(results_df, aes(x = mcmc_iteration, y = radius)) + 
    geom_line(size = 1) + 
    geom_hline(yintercept = radius_true, color = "red") +
    xlab("MCMC Iteration") + 
    ylab("Radius") +
    theme_bw() + 
    theme(axis.text.y=element_text(size=12))
  
  radius_hist <- ggplot(results_df, aes(x = radius)) + 
    geom_histogram(bins = 40) + 
    geom_vline(xintercept = radius_true, color = "red") +
    xlab("Radius Posterior Samples") + 
    theme_bw() + 
    theme(axis.text.x=element_text(size=12))
  
  theta_traceplot <- ggplot(results_df, aes(x = mcmc_iteration, y = theta)) + 
    geom_line() + 
    geom_hline(yintercept = theta_true, color = "red") +
    xlab("MCMC Iteration") + 
    ylab("Theta") +
    theme_bw()  + 
    theme(axis.text.y=element_text(size=12))
  
  theta_hist <- ggplot(results_df, aes(x = theta)) + 
    geom_histogram(bins = 40) + 
    geom_vline(xintercept = theta_true, color = "red") +
    xlab("Theta Posterior Samples") + 
    theme_bw() + 
    theme(axis.text.x=element_text(size=12))
  
  loglike_traceplot <- ggplot(results_df, aes(x = mcmc_iteration, y = neg_two_loglike)) +
    geom_line(size = 1) + 
    xlab("MCMC Iteration") +
    ylab("-2*log(likelihood)") + 
    theme_bw() + 
    theme(axis.text.x=element_text(size=12))
  
  loglike_hist <- ggplot(results_df, aes(x = neg_two_loglike)) + 
    geom_histogram(bins = 40) + 
    xlab("-2*log(likelihood)") + 
    theme_bw() + 
    theme(axis.text.x=element_text(size=12))
  
  combined_plot <- grid.arrange(radius_traceplot, 
                                radius_hist, 
                                theta_traceplot, 
                                theta_hist, 
                                loglike_traceplot,
                                loglike_hist,
                                ncol = 2, 
                                top = plot_title)
  
  # Save the combined plot
  if(save_plot == TRUE){
    ggsave(paste0(today_date, "_", save_string, ".png"), 
           plot = combined_plot,
           device = "png", 
           width = 40, height = 20, units = "cm", 
           path = plots_dir)
  }
  
  return(combined_plot)
}
