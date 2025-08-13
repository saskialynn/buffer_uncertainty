
# Lookup tables for sim study results
exposure_indicator_lookup <- c(
  "0" = "Counts", 
  "1" = "Spherical", 
  "2" = "Presence/Absence"
)

model_name_lookup <- c(
  "fixed" = "Fixed (5km)",
  "single" = "SingleBR",
  "spatial0" = "SVBR-CE",
  "spatial1" = "SVBR-VE (p=1)",
  "default" = NULL
)

sim_param_label_mappings <- list(
  "simsetting0" = c(
    setting_name = "No Effect",
    radius   = "$\\delta$",
    theta    = "$\\theta = 0$",
    exptheta = "$z(\\textbf{s}_j;\\ \\delta) \\times \\theta$",
    beta1    = "$\\beta$", 
    waic = "WAIC"
  ),
  "simsetting1" = c(
    setting_name = "Single Radius \\& Effect",
    radius   = "$\\delta$",
    theta    = "$\\theta$",
    exptheta = "$z(\\textbf{s}_j;\\ \\delta) \\times \\theta$",
    beta1    = "$\\beta$", 
    waic = "WAIC"
  ),
  "simsetting2" = c(
    setting_name = "Varying Radii \\& Single Effect",
    radius   = "$\\delta(\\textbf{s}_j)$",
    theta    = "$\\theta$",
    exptheta = "$z(\\textbf{s}_j;\\ \\delta(\\textbf{s}_j)) \\times \\theta$",
    beta1    = "$\\beta$", 
    waic = "WAIC"
  ),
  "simsetting3" = c(
    setting_name = "Varying Radii \\& Effect",
    radius   = "$\\delta(\\textbf{s}_j)$",
    theta    = "$\\theta(\\textbf{s}_j)$",
    exptheta = "$z(\\textbf{s}_j;\\ \\delta(\\textbf{s}_j)) \\times \\theta(\\textbf{s}_j)$",
    beta1    = "$\\beta$",
    waic = "WAIC"
  ), 
  "default" = NULL
)

pretty_label_mappings_latex <- list(
  "fixed" = c(
    model    = "Fixed (5km)",
    radius   = "$\\delta = 5km$",
    theta    = "$\\theta$",
    exptheta = "$z(\\textbf{s}_j;\\ \\delta) \\times \\theta$"
  ),
  "single" = c(
    model    = "SingleBR",
    radius   = "$\\delta$",
    theta    = "$\\theta$",
    exptheta = "$z(\\textbf{s}_j;\\ \\delta) \\times \\theta$"
  ),
  "spatial0" = c(
    model    = "SVBR-CE",
    radius   = "$\\delta(\\textbf{s}_j)$",
    theta    = "$\\theta$",
    exptheta = "$z(\\textbf{s}_j;\\ \\delta(\\textbf{s}_j)) \\times \\theta$"
  ),
  "spatial1" = c(
    model    = "SVBR-VE (p=1)",
    radius   = "$\\delta(\\textbf{s}_j)$",
    theta    = "$\\theta(\\delta(\\textbf{s}_j))$",
    exptheta = "$z(\\textbf{s}_j;\\ \\delta(\\textbf{s}_j)) \\times \\theta(\\textbf{s}_j)$"
  ), 
  "default" = NULL
)

pretty_label_mappings_expression <- list(
  "fixed" = c(
    model    = "Fixed (5km)",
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


