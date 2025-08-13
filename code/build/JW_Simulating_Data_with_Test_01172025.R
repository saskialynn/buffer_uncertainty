sim_data_function<-function(unique_dists,     #Distances between all unique locations
                            unique_ps_dists,  #Distances between unique locations (rows) and point sources (columns)
                            max_radius,       #Maximum buffer radius (assumes the minimum = 0)
                            trials,           #Binomial denominators for all datapoints
                            x,                #Design matrix 1
                            w,                #Design matrix 2
                            v,                #Spatial clustering matrix
                            sim_setting){     #Simulation setting:  0 (no effect)
  #                     1 (single radius, single \theta); 
  #                     2 (varying radii, single \theta); 
  #                     3 (varying radii, varying \theta) 
  
  ########
  #Package
  ########
  library(mnormt)
  
  ################
  #Global Settings
  ################
  n_ind<-nrow(x)
  n_unique<-ncol(v)
  par(mfrow = c(1,3))
  
  ########################
  #True Parameter Settings
  ########################
  beta_true<-c(-2.00,
               0.50)
  gamma_true<-1.00
  eta_true<-c(1.50,
              4.95)
  rho_phi_true<-0.10
  
  spatial_cov<-exp(-rho_phi_true*unique_dists)
  phi_true<-rmnorm(n = 1,
                   mean = 0.00, 
                   varcov = spatial_cov)
  
  if(sim_setting == 0){
    
    radius_trans_true<-rep(0.00,
                           times = n_ind)
    theta_true<-rep(0.00,
                    times = n_ind)
    
  }
  
  if(sim_setting == 1){
    
    radius_trans_true<-rep(gamma_true[1],
                           times = n_ind)
    theta_true<-rep(eta_true[1],
                    times = n_ind)
    
  }
  
  if(sim_setting == 2){
    
    radius_trans_true<-v%*%(w%*%gamma_true) +
      v%*%phi_true
    theta_true<-rep(eta_true[1],
                    times = n_ind)
    
  }
  
  if(sim_setting == 3){
    
    radius_trans_true<-v%*%(w%*%gamma_true) +
      v%*%phi_true
    radius_true<-max_radius*pnorm(radius_trans_true)
    theta_true<-cbind(1, (radius_true/max_radius))%*%eta_true
    
  }
  
  radius_true<-max_radius*pnorm(radius_trans_true)
  hist(radius_true)
  exposure_true<-rep(NA,
                     times = n_ind)
  for(j in 1:n_ind){
    exposure_true[j]<-max(as.numeric(unique_ps_dists[c(1:n_unique)[v[j,] == 1],] <= radius_true[j]))
  }
  
  hist(theta_true)
  logit_p<-x%*%beta_true +
    theta_true*exposure_true
  
  ########
  #Outcome
  ########
  y<-rbinom(n = n_ind,
            size = trials,
            p = (1.00/(1.00 + exp(-logit_p))))
  hist((1.00/(1.00 + exp(-logit_p))))
  
  return(list(y = y,
              radius_true = radius_true,
              theta_true = theta_true))
  
}


########
#Testing
########
library(fields)
set.seed(462)

n_ind<-200
n_unique<-100
v<-matrix(0,
          nrow = n_ind,
          ncol = n_unique)
for(j in 1:n_unique){
  v[(c(1:2) + 2*(j-1)), j]<-1
}

unique_locs<-matrix(runif(2*n_unique),
                    ncol = 2)
ps_locs<-matrix(runif(2*25),
                ncol = 2)
unique_dists<-rdist(unique_locs)
diag(unique_dists)<-0.00
unique_ps_dists<-rdist(unique_locs,
                       ps_locs)
trials<-rpois(n = n_ind,
              lambda = 5) +
  1
x<-matrix(1,
          nrow = n_ind,
          ncol = 1)
x<-cbind(x,
         rnorm(n = n_ind))
w<-matrix(1,
          nrow = n_unique,
          ncol = 1)
max_radius<-0.15

sim_data<-sim_data_function(unique_dists,
                            unique_ps_dists,
                            max_radius,
                            trials,
                            x,
                            w,
                            v,
                            3)
y<-sim_data$y
radius_true<-sim_data$radius_true
theta_true<-sim_data$theta_true

full_dists<-rdist(rbind(unique_locs,
                        unique_locs))

library(EpiBuffer)
set.seed(462) #saskia added
results0<-SingleBuffer(mcmc_samples = 10000,
                       y = y,
                       x = x,
                       v = v,
                       radius_range = c(0.00, max_radius),
                       exposure_definition_indicator = 2,
                       exposure_dists = unique_ps_dists,
                       p_d = 0,
                       metrop_var_radius = 0.03,
                       likelihood_indicator = 0,
                       trials = trials,
                       waic_info_indicator = 1)

#################
#WAIC Calculation
#################
results<-results0
mcmc_samples<-length(results$r)
burnin<-5000
thin<-1
keep_set<-seq((burnin + 1),
              mcmc_samples,
              thin)
piece<-results$log_density[,keep_set]

llpd<-sum(log(rowMeans(exp(piece))))

temp<-rep(NA, 
          times = nrow(piece))
for(j in 1:nrow(piece)){
  temp[j]<-var(piece[j,])
}
PWAIC_2<-sum(temp)
WAIC_2<- -2*(llpd - PWAIC_2)
WAIC_2

set.seed(462) # saskia added
results1<-SpatialBuffers(mcmc_samples = 10000,
                         y = y,
                         x = x,
                         w = w,
                         v = v,
                         radius_range = c(0.00, max_radius),
                         exposure_definition_indicator = 2,
                         exposure_dists = unique_ps_dists,
                         p_d = 0,
                         full_dists = full_dists,
                         metrop_var_gamma = 0.01,
                         metrop_var_phi_star = rep(0.05, times = ncol(v)),
                         metrop_var_rho_phi = 0.20,
                         likelihood_indicator = 0,
                         trials = trials,
                         waic_info_indicator = 1)

#################
#WAIC Calculation
#################
results<-results1
mcmc_samples<-length(results$r)
burnin<-5000
thin<-1
keep_set<-seq((burnin + 1),
              mcmc_samples,
              thin)
piece<-results$log_density[,keep_set]

llpd<-sum(log(rowMeans(exp(piece))))

temp<-rep(NA, 
          times = nrow(piece))
for(j in 1:nrow(piece)){
  temp[j]<-var(piece[j,])
}
PWAIC_2<-sum(temp)
WAIC_2<- -2*(llpd - PWAIC_2)
WAIC_2

set.seed(462) # saskia added
results2<-SpatialBuffers(mcmc_samples = 10000,
                         y = y,
                         x = x,
                         w = w,
                         v = v,
                         radius_range = c(0.00, max_radius),
                         exposure_definition_indicator = 2,
                         exposure_dists = unique_ps_dists,
                         p_d = 1,
                         full_dists = full_dists,
                         metrop_var_gamma = 0.01,
                         metrop_var_phi_star = rep(0.05, times = ncol(v)),
                         metrop_var_rho_phi = 0.20,
                         likelihood_indicator = 0,
                         trials = trials,
                         waic_info_indicator = 1)

#################
#WAIC Calculation
#################
results<-results2
mcmc_samples<-length(results$r)
burnin<-5000
thin<-1
keep_set<-seq((burnin + 1),
              mcmc_samples,
              thin)
piece<-results$log_density[,keep_set]

llpd<-sum(log(rowMeans(exp(piece))))

temp<-rep(NA, 
          times = nrow(piece))
for(j in 1:nrow(piece)){
  temp[j]<-var(piece[j,])
}
PWAIC_2<-sum(temp)
WAIC_2<- -2*(llpd - PWAIC_2)
WAIC_2


