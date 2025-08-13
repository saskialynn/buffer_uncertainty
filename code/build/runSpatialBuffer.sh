#!/bin/bash
#BATCH --begin=now
#SBATCH --job-name=spatial_closest_grid100_model_110ksamples
#SBATCH --mail-type=ALL
#SBATCH --mail-user=saskiaco@stanford.edu
#SBATCH --partition=hns
#SBATCH --time=24:00:00
#SBATCH --cpus-per-task=4
#SBATCH --mem=10G
#SBATCH -C "[CPU_FRQ:2.75GHz|CPU_FRQ:2.80GHz]" 

cd $SCRATCH
module load R

# Define the parameters for the R script
#model_input_name="09182024_model_input_data_spatialbuffer_binomialANC_Wcovarlatlon_gridsize638_fulldistsdiv1e6_gis_no_na.rds"
model_input_name="09182024_model_input_data_spatialbuffer_binomialANC_Wcovarlatlon_gridsize100_fulldistsdiv1e6_gis_no_na.rds"
metrop_var_rho_theta=2.25  
metrop_var_gamma=0.0784      
metrop_var_phi_star=0.0361      
metrop_var_rho_phi=0.25
mcmc_samples=110000        
exposure_type="closest"    

# Pass the parameters to the R script

Rscript /scratch/users/saskiaco/buffer_uncertainty/code/analysis/sherlock_run_EpiBuffer_clusterbinomial_anc_models.R \
    $model_input_name  $metrop_var_rho_theta $metrop_var_gamma $metrop_var_phi_star \
    $metrop_var_rho_phi $mcmc_samples $exposure_type


