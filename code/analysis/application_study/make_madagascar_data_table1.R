
# ==============================================================================
# Purpose:        Create Table 1: Description of study sample
#
# Data Inputs:    Results (output) from SpatialBuffers model
#
# Dependencies:   application_results_lookup_tables.R
# Output:         Formatted LaTeX Table 1 
# ==============================================================================

##########################
# Setup
##########################
library(here)
source(here("setup_header.R"))

source(file.path(analysis_dir, "application_study/application_results_lookup_tables.R"))

#####################
# GLOBAL PARAMETERS
#####################
model_xw_type <- "x_adjusted_NOwts_w_urbanrural"

# Load data and names based on global parameters
model_input_name <- model_input_lookup[model_xw_type]
model_results_dir <- file.path(results_dir, model_xw_type)
model_input <- readRDS(file.path(cleandata_dir, model_input_name))
data <- model_input$full_data

################################################################################
# Make Table 1: demographic characteristics by ANC status
################################################################################
select_covariates <- c("mom_age_at_birth_bin_f", 
                       "marital_status_f", 
                       "highest_educ_f", 
                       "stable_employment_f",
                       "birth_order_first_f", 
                       "religion_f",   
                       "type_of_residence_f")

total_n <- nrow(data)

table1 <- lapply(select_covariates, function(var) {
  data %>%
    group_by(rh_anc_4vs, .data[[var]]) %>%
    summarise(count = n(), .groups = "drop") %>%
    group_by(rh_anc_4vs) %>%
    mutate(percent = sprintf("%.2f", 100 * count / sum(count)), 
           variable = var) %>%
    rename(level = .data[[var]])
}) %>% 
  bind_rows() %>% ungroup()

# Format tables for LaTeX
table1 <- table1 %>%
  mutate(
    ANC = factor(rh_anc_4vs, levels = c(0, 1), labels = c("ANC_l4", "ANC_ge4")),
    count = comma(round(count)),
    percent = percent,
    variable = recode(variable, 
                      "birth_order_first_f" = "Parity",
                      "highest_educ_f" = "Education", 
                      "marital_status_f" = "Marital Status", 
                      "mom_age_at_birth_bin_f" = "Age (Years)", 
                      "religion_f" = "Religion", 
                      "stable_employment_f" = "Employed", 
                      "type_of_residence_f" = "Residence"
                      ), 
    level = str_replace_all(level, "_or_", "/"),
    level = str_replace_all(level, "(?<=[a-z])(?=[A-Z])", " ")
  ) %>%
  dplyr::select(variable, level, ANC, count, percent) %>%
  pivot_wider(
    names_from = ANC,
    values_from = c(count, percent)
  ) %>%
  arrange(variable, level)

# Create indented labels for variable levels
table1 <- table1 %>%
  mutate(
    level = paste0("\\hspace{1em}", level),
    row_id = row_number()
  ) %>%
  dplyr::select(row_id, variable, level, 
                count_ANC_l4, percent_ANC_l4, count_ANC_ge4, percent_ANC_ge4)

table_temp <- table1  %>% 
  distinct(variable, .keep_all = TRUE) %>%
  mutate(across(-c(variable, row_id), ~ "")) %>% # empty cells
  mutate(row_id = row_id - 1)

table1_pretty <- rbind(table1, table_temp) %>% 
  arrange(row_id) %>% 
  mutate(Variable = ifelse(level == "", variable, level)) %>%
  dplyr::select(Variable, everything(), -variable, -level, -row_id)

# LaTeX table
kbl(table1_pretty, 
    caption = paste0("Description of the study sample, (n =", total_n, ") by antenatal care (ANC) status for the Madagascar (Toliara Province) case study"),
    escape = FALSE, 
    format = "latex", 
    booktabs = TRUE,
    col.names = c("Characteristic", "Count (n)", "Percent (\\%)", "Count (n)", "Percent (\\%)")) %>%
  add_header_above(c(" " = 1, "ANC $\\\\textless 4$" = 2, "ANC $\\\\ge 4$" = 2), escape = FALSE) %>%
  kable_classic(full_width = FALSE, html_font = "Cambria") %>%
  collapse_rows(columns = 1, valign = "top", latex_hline = "none")



