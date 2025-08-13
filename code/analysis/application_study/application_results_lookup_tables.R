
#...............................................................................
## Lookup tables for tidy names associated with Madagascar/ANC models
#...............................................................................

# Names of folders where results are stored
model_folders <- c("FixedBuffer", "SingleBuffer", "SpatialBuffer0", "SpatialBuffer1")

# Simple/shorthand model names
model_names <- c("fixed", "single", "spatial0", "spatial1")

# Maps shorthand xw model name to tidy names of different parameterizations 
# of the x and w model covariates
model_xw_type_lookup <- c(
  "x_intercept_w_intercept" = "x: Intercept, w: Intercept",
  "x_adjusted_wts_w_intercept" = "x: Adjusted (w/ wts), w: Intercept",
  "x_adjusted_wts_w_urbanrural" = "x: Adjusted (w/ wts), w: Urban/Rural",
  "x_adjusted_wts_w_intercept_stratified_urban_rural" = "x: Adjusted (w/ wts), w: Intercept (Stratified Urban/Rural)", 
  "x_adjusted_NOwts_w_urbanrural" = "x: Adjusted, w: Urban/Rural"
)

# Mapes shorthand xw model names to names of saved .rds input data used to fit 
# model depending on x and w covariates
model_input_lookup <- c(
  "x_intercept_w_intercept" = "04052025_individualANC_WcovarFALSE_XcovarFALSE_gridsize109_fulldistsdiv1e6_GISnoNA_TOLIARA.rds",
  "x_adjusted_wts_w_intercept" = "01102025_individualANC_WcovarFALSE_gridsize109_fulldistsdiv1e6_GISnoNA_TOLIARA.rds",
  "x_adjusted_wts_w_urbanrural" = "04052025_individualANC_WcovarUrbanRural_XcovarTRUE_gridsize109_fulldistsdiv1e6_GISnoNA_TOLIARA.rds", 
  "x_adjusted_NOwts_w_urbanrural" =  "05032025_individualANC_WcovarUrbanRural_XcovarTRUE_NOwts_gridsize109_fulldistsdiv1e6_GISnoNA_TOLIARA.rds"
)

# Maps exposure indicators to tidy names of exposures
exposure_indicator_lookup <- c(
  "0" = "Counts", 
  "1" = "Spherical", 
  "2" = "Presence/Absence"
)

# Maps shorthand model names to tidy model names
model_name_lookup <- c(
  "fixed" = "FixedBR (5km)",
  "single" = "SingleBR",
  "spatial0" = "SVBR-CE",
  "spatial1" = "SVBR-VE (p=1)",
  "default" = NULL
)

# Maps shorthand model name to tidy names for model and associated parameters
# using LaTeX formatting (e.g. for use in LaTeX table formatting)
pretty_label_mappings_latex <- list(
  "fixed" = c(
    model    = "FixedBR (5km)",
    radius   = "$\\delta = 5km$",
    theta    = "$\\theta$",
    exptheta = "$\\text{z}(\\textbf{s}_j;\\ \\delta) \\times \\theta$"
  ),
  "single" = c(
    model    = "SingleBR",
    radius   = "$\\delta$",
    theta    = "$\\theta$",
    exptheta = "$\\text{z}(\\textbf{s}_j;\\ \\delta) \\times \\theta$"
  ),
  "spatial0" = c(
    model    = "SVBR-CE",
    radius   = "$\\delta(\\textbf{s}_j)$",
    theta    = "$\\theta$",
    exptheta = "$\\text{z}(\\textbf{s}_j;\\ \\delta(\\textbf{s}_j)) \\times \\theta$"
  ),
  "spatial1" = c(
    model    = "SVBR-VE (p=1)",
    radius   = "$\\delta(\\textbf{s}_j)$",
    theta    = "$\\theta(\\textbf{s}_j)$",
    exptheta = "$\\text{z}(\\textbf{s}_j;\\ \\delta(\\textbf{s}_j)) \\times \\theta(\\textbf{s}_j)$"
  ), 
  "default" = NULL
)

# Maps shorthand model name to tidy names for model and associated parameters
# using expression formatting (e.g. for use in figure labels, ggplot)
pretty_label_mappings_expression <- list(
  "fixed" = c(
    model    = "FixedBR (5km)",
    radius   = "delta == 5 * km",
    theta    = "theta",
    exptheta = "z(s[j], delta) * theta"
  ),
  "single" = c(
    model    = "SingleBR",
    radius   = "delta",
    theta    = "theta",
    exptheta = "z(s[j], delta) * theta"
  ),
  "spatial0" = c(
    model    = "SVBR-CE",
    radius   = "delta(s[j])",
    theta    = "theta",
    exptheta = "z(s[j], delta(s[j])) * theta"
  ),
  "spatial1" = c(
    model    = "SVBR-VE (p=1)",
    radius   = "delta(s[j])",
    theta    = "theta(s[j])",
    exptheta = "z(s[j], delta(s[j])) * theta(s[j])"
  ),
  "default" = NULL
)

# Maps parameter names to tidy high-level labels for covariates in application models
parameter_fortable_lookup <- c(
  "radius"   = "Radius (km)",
  "theta"    = "Theta (OR)",
  "exptheta" = "Exposure x Theta",
  "beta0"    = "Intercept (OR)",
  "beta1"    = "Maternal age (OR)",
  "beta2"    = "Maternal age (OR)",
  "beta3"    = "Marital Status (OR)",
  "beta4"    = "Education (OR)",
  "beta5"    = "Education (OR)",
  "beta6"    = "Employed (OR)",
  "beta7"    = "First Birth (OR)",
  "beta8"    = "Religion (OR)",
  "beta9"    = "Religion (OR)",
  "beta10"   = "Survey weight (OR)",
  "gamma0"   = "$\\gamma_0$",
  "gamma1"   = "$\\gamma_{Urban}$"
)

# Maps beta names to levels of beta factor variables, tidy name
beta_levels_lookup <- c(
  "beta1" = "[20–35)",
  "beta2" = "[35–50)",
  "beta3" = "Married/Cohabiting",
  "beta4" = "Primary",
  "beta5" = "Secondary or higher",
  "beta6" = "Yes",
  "beta7" = "Yes",
  "beta8" = "Muslim or Traditional",
  "beta9" = "None"
)


