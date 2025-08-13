# simple test to see why results are differing
#load("/Users/saskiacomess/Documents/GitHub/buffer__uncertainty/saskia_test.Rdata")

####################################################################################
############ Set File Paths ############
# local path 
if(dir.exists("/Users/saskiacomess/Documents/Github/buffer__uncertainty")){
  project_root <- "/Users/saskiacomess/Documents/Github/buffer__uncertainty"
  setwd(project_root)
  
  rawdata_dir <- file.path(project_root, "data/raw")
  readdata_dir <- file.path(project_root, "data/clean")
  writedata_dir <- file.path(project_root, "output/model_fit_results")
  build_dir <- file.path(project_root, "code/build")
  analysis_dir <- file.path(project_root, "code/analysis")
  plots_dir <- file.path(project_root, "output/plots")
  maps_dir <- file.path(project_root, "output/maps")
  tables_dir <- file.path(project_root, "output/tables")
} 

# sherlock path
if(dir.exists("/home/users/saskiaco")){
  print("Running on Sherlock")
  current_directory <- getwd()
  project_root <- file.path(current_directory, "buffer_uncertainty")
  
  rawdata_dir <- file.path(project_root, "data/raw")
  
  readdata_dir <- file.path(project_root, "data/clean")
  print(readdata_dir)
  writedata_dir <- file.path(project_root, "output/model_fit_results")
  
  build_dir <- file.path(project_root, "code/build")
  analysis_dir <- file.path(project_root, "code/analysis")
  plots_dir <- file.path(project_root, "output/plots")
  maps_dir <- file.path(project_root, "output/maps")
  tables_dir <- file.path(project_root, "output/tables")
}

#load(file.path(readdata_dir, "saskia_binomial_test.RData"))
#load(file.path(readdata_dir, "saskia_test.RData"))
load(file.path(readdata_dir, "JW_10042024_saskia_sim.RData"))

library(EpiBuffer)

set.seed(456)

results<-SpatialBuffers(mcmc_samples = 100,
                        
                        y = y,
                        
                        x = x,
                        
                        radius_seq = radius_seq,
                        
                        exposure = model_exposure,
                        
                        w = w,
                        
                        full_dists = full_dists,
                        
                        metrop_var_rho_theta = 1.0,
                        
                        metrop_var_gamma = rep(0.01, 2),
                        
                        metrop_var_phi_star = rep(0.01, 300),
                        
                        metrop_var_rho_phi = 0.15,
                        
                        likelihood_indicator = 0,
                        
                        trials = trials)

mean(results$neg_two_loglike)