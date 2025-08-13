

# ==============================================================================
# Purpose:        Bundle results of fitting SpatialBuffer (p = 0, p = 1) on 
#                 Madagascar ANC data for use in simulation study (generating
#                 simulated data sets based on real data and fitted parameter
#                 values)
#
# Data Inputs:    input data used to fit SpatialBuffer function
#                 results from fitting SpatialBuffer the input data (posterior samples)
#
# Data Outputs:   sims_input_bundled_exposure_....: bundled input data and posterior
#                 samples
# ==============================================================================


####################################################
# Load Helper Files and Packages
####################################################
library(here)
source(here("setup_header.R"))
source(file.path(analysis_dir, "application_study/application_results_lookup_tables.R"))
library(tools)

#################################################################
# Load Posterior Results from EpiBuffer Model of Interest
#################################################################

# Specify fitted model posteriors to use (for model, exposure of interest)
##### FOR EXPOSURE = 0 SIM STUDY (WITH WEIGHTS)
# exposure <- 0
# model_xw_type <- "x_adjusted_wts_w_intercept"
# job_id_0 <- "Sherlock59603840"
# job_id_1 <- "Sherlock59603868"

##### FOR EXPOSURE = 2 SIM STUDY (WITH WEIGHTS)
# model_xw_type <- "x_adjusted_wts_w_intercept"
# exposure <- 2
# job_id_0 <- "Sherlock59513935"
# job_id_1 <- "Sherlock59754617"

##### FOR EXPOSURE = 0 SIM STUDY (NO WEIGHTS)
model_xw_type <- "x_adjusted_NOwts_w_urbanrural"
exposure <- 0
job_id_0 <- "Sherlock64516006"
job_id_1 <- "Sherlock64675930"

##### FOR EXPOSURE = 2 SIM STUDY (NO WEIGHTS)
# model_xw_type <- "x_adjusted_NOwts_w_urbanrural"
# exposure <- 2
# job_id_0 <- "Sherlock64529197"
# job_id_1 <- "Sherlock64941368"

# Find data used to fit specified EpiBuffer Model
model_input_name <- model_input_lookup[model_xw_type]

# Set up results location paths
main_path <- file.path(writedata_dir, "FINAL_anc_model_results")
results0_path <- file.path(main_path, 
                           model_xw_type, 
                           paste0("Exposure", exposure),
                           "SpatialBuffer0",
                           paste0(
                             job_id_0, "_",
                             file_path_sans_ext(model_input_name), "_",
                             "likelihood0_exposure", exposure, 
                             "_pd0_mcmcsamples550000_seed4848_SpatialBufferIndividualResults_POSTERIOR_SUMMARIES.rds"))

results1_path <- file.path(main_path, 
                           model_xw_type, 
                           paste0("Exposure", exposure),
                           "SpatialBuffer1",
                           paste0(
                             job_id_1, "_",
                             file_path_sans_ext(model_input_name), "_",
                             "likelihood0_exposure", exposure, 
                             "_pd1_mcmcsamples550000_seed4848_SpatialBufferIndividualResults_POSTERIOR_SUMMARIES.rds"))

# Load all data
input_data <- readRDS(file.path(readdata_dir, model_input_name))

results_pd0 <- readRDS(results0_path)

results_pd1 <- readRDS(results1_path)

# Save everything as a single RDS file
save_name <- paste0("sims_input_bundled_exposure", exposure, 
                    "_posteriors_", job_id_0, "_", job_id_1, 
                    ".rds")

saveRDS(list(input_data = input_data, 
             results_pd1 = results_pd1, 
             results_pd0 = results_pd0),
        file = file.path(cleandata_dir, save_name)
)

