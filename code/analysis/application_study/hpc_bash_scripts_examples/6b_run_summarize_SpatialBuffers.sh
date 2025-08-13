#!/bin/bash
#BATCH --begin=now
#SBATCH --job-name=temp_name 		# Descriptive job name
#SBATCH --mail-type=ALL			# Send email on ALL job events
#SBATCH --mail-user=name@email.edu	# Change to relevant email for notifications
#SBATCH --partition=temp_partition	# npc particition
#SBATCH --time=2:00:00			# Max wall time
#SBATCH --cpus-per-task=1		# CPU cores per task
#SBATCH --mem=80G 			# Memory allocation

# Load necessary modules
module load R
module load physics udunits gdal geos  # Required for 'sf' package

# Move to working directory
cd $SCRATCH

# Define the parameters for the R script
# Args: [1] results_name, [2] model_input_name, 
# 	[3] burnin, [4] thin, [5] radius_lower, 
#       [6] radius_upper, [7] exposure_definition_indicator, [8] p_d

results_name="results.rds"  # results from fitting SpatialBuffer function on data.rds
model_input_name="data.rds" # pre-formatted data used as input for SpatialBuffer function 
burnin=50000
thin=50
radius_lower=0
radius_upper=20
exposure_definition_indicator=0
p_d=1

# Run the R script with the provided parameters
Rscript /path/to/6b_sherlock_summarize_SpatialBuffer_individualbinomial_results.R \
    $results_name $model_input_name $burnin $thin $radius_lower $radius_upper $exposure_definition_indicator $p_d
