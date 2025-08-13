#!/bin/bash
#BATCH --begin=now
#SBATCH --job-name=temp_name 		# Descriptive job name
#SBATCH --mail-type=ALL			# Send email on ALL job events
#SBATCH --mail-user=name@email.edu	# Change to relevant email for notifications
#SBATCH --partition=temp_partition	# npc particition
#SBATCH --time=48:00:00			# Max wall time
#SBATCH --cpus-per-task=1		# CPU cores per task
#SBATCH --mem=60G 			# Memory allocation

# Load necessary modules
module load R
module load physics udunits gdal geos  # Required for 'sf' package

# Move to working directory
cd $SCRATCH

# Define the parameters for the R script
# Args: [1] model_input_name, 
#	[2] metrop_var_gamma, [3] metrop_var_phi_star, [4] metrop_var_rho_phi
#       [5] mcmc_samples, [6] exposure_definition_indicator, [7] radius_range_lower, [8] radius_range_upper, 
#       [9] p_d, [10]  seed, [11] optional_name_addition
#	[12] burnin, [13] thin

model_input_name="data.rds"  # data, pre-formatted for SpatialBuffers function
metrop_var_gamma=0.005       # make variance smaller to increase acceptance
metrop_var_phi_star=0.1	     # make variance smaller to increase acceptance
metrop_var_rho_phi=0.2       # make variance smaller to increase acceptance
mcmc_samples=550000   
exposure_definition_indicator=0
radius_range_lower=0
radius_range_upper=20
p_d=1
seed=4848
optional_name_addition=NA  
burnin=50000
thin=50

# Run the R script with the provided parameters
Rscript /path/to/6a_sherlock_run_SpatialBuffer_individualbinomial_byprovince_anc_models.R \
    $model_input_name  $metrop_var_gamma $metrop_var_phi_star  $metrop_var_rho_phi \
    $mcmc_samples $exposure_definition_indicator $radius_range_lower $radius_range_upper \
    $p_d $seed $optional_name_addition $burnin $thin

