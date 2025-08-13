{\rtf1\ansi\ansicpg1252\cocoartf2822
\cocoatextscaling0\cocoaplatform0{\fonttbl\f0\fswiss\fcharset0 Helvetica;}
{\colortbl;\red255\green255\blue255;}
{\*\expandedcolortbl;;}
\margl1440\margr1440\vieww24920\viewh16540\viewkind0
\pard\tx720\tx1440\tx2160\tx2880\tx3600\tx4320\tx5040\tx5760\tx6480\tx7200\tx7920\tx8640\pardirnatural\partightenfactor0

\f0\fs24 \cf0 #!/bin/bash\
#SBATCH --job-name=some_name\
#SBATCH --array=1-500%100    # Array range (1 to n_sims) and max 100 jobs running at once\
#SBATCH --mail-type=ALL\
#SBATCH --mail-user=email@place.edu\
#SBATCH --partition=choose_partition\
#SBATCH --time=5:00:00\
##SBATCH --mem=30G \
#SBATCH -C "[CPU_FRQ:2.75GHz|CPU_FRQ:2.80GHz]"\
\
cd $SCRATCH\
module load R\
\
# Define the parameters for the R script\
# Args: [1] sim_num, [2] sim_data_bundled_name\
#       [3] exposure [4]sim_setting, [5] n_ind, [6] max_radius, \
#	    [7] mcmc_samples, [8] burnin, [9] thin\
#	    [10] metrop_var_radius, [11] metrop_var_gamma_p0, [12] metrop_var_gamma_p1, \
#       [13] metrop_var_phi_star, [14] metrop_var_rho_phi, \
#       [15] save_folder, [16] log_dir\
\
sim_num=$SLURM_ARRAY_TASK_ID\
sim_data_bundled_name="sims_input_bundled_exposure0_posteriors_\'85.rds"\
exposure=0\
sim_setting=3\
n_ind=500\
max_radius=20\
mcmc_samples=50000\
burnin=30000\
thin=2\
metrop_var_radius=0.01\
metrop_var_gamma_p0=0.005\
metrop_var_gamma_p1=0.005\
metrop_var_phi_star=0.1\
metrop_var_rho_phi=0.2\
save_folder=\'93folder_name\'94\
\
# --------------------------\
# Define and create directories\
# --------------------------\
save_folder_sub="$save_folder/simsetting$sim_setting"\
log_subdir="/scratch/users/saskiaco/buffer_uncertainty/slurm/sims/$save_folder_sub"\
mkdir -p "$log_subdir"\
\
# Redirect SLURM stdout and stderr to dynamic log file\
slurm_log_file="$log_subdir/slurm_$\{SLURM_ARRAY_JOB_ID\}_sim_$\{SLURM_ARRAY_TASK_ID\}.out"\
exec > "$slurm_log_file" 2>&1\
\
save_dir="/scratch/users/saskiaco/buffer_uncertainty/output/sim_study_results/$save_folder_sub"\
mkdir -p "$save_dir"\
\
plots_dir="$save_dir/sim_plots"\
mkdir -p "$plots_dir"\
\
# Pass the parameters to the R script\
Rscript /scratch/users/saskiaco/buffer_uncertainty/code/analysis/sherlock_simstudy_realinputs.R \\\
    $sim_num $sim_data_bundled_name \\\
    $exposure $sim_setting $n_ind $max_radius $mcmc_samples $burnin $thin \\\
    $metrop_var_radius $metrop_var_gamma_p0 $metrop_var_gamma_p1 $metrop_var_phi_star $metrop_var_rho_phi \\\
    $save_folder $log_subdir $slurm_log_file $save_dir $plots_dir\
}