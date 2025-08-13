###############
#Packages
###############
library(fields)
library(msm)
library(mnormt)

#############
#Seed
#############
set.seed(788)

##############
# Helper Fxns
##############
source("~/Documents/GitHub/buffer__uncertainty/setup_header.R")


################################################################
#Global Settings
################################################################
likelihood<-"Gaussian"  #Gaussian, Bernoulli, Negative Binomial

###################################
#Point Source Locations
###################################
n_ps<-100
ps_locs<-matrix(runif(n = (n_ps*2),
                      min = 0.00,
                      max = 1.00), 
                nrow = n_ps,
                ncol = 2)

#####################################
#Individual Locations
#####################################
n_ind<-500
ind_locs<-matrix(runif(n = (n_ind*2),
                       min = 0.00,
                       max = 1.00), 
                 nrow = n_ind,
                 ncol = 2)

################################################
#Distances Between Individuals and Point Sources
################################################
dists<-rdist(ind_locs,
             ps_locs)

###############################################################
#True Parameter Settings
###############################################################
m<-100
w<-matrix(NA,
          nrow = n_ind,
          ncol = 2)
w[,1]<-1
w[,2]<-rnorm(n = n_ind)
gamma_true<-c(20,
              5.00)
sigma2_phi_true<-1.00
rho_phi_true<-0.75
spatial_cov<-sigma2_phi_true*exp(-rho_phi_true*rdist(ind_locs))
phi_true<-rmnorm(n = 1,
                 mean = 0.00, 
                 varcov = spatial_cov)
delta_star_true<-w%*%gamma_true +
  phi_true
radius_pointer_true<-ceiling(delta_star_true)
radius_pointer_true[radius_pointer_true < 1]<-1
radius_pointer_true[radius_pointer_true > m]<-m

radius_seq<-seq(0.00,
                sqrt(2.00),
                length.out = m)
radius_true<-radius_seq[radius_pointer_true]
true_exposure<-rep(NA,
                   times = n_ind)
for(j in 1:n_ind){
  true_exposure[j]<-sum(dists[j,] <= radius_true[j])
}

if(likelihood == "Gaussian"){
  
  beta0_true<- -1.00
  beta1_true<-5.00
  sigma2_epsilon_true<-0.10
  offset<-rep(0.00,
              times = n_ind)
  
}

if(likelihood == "Bernoulli"){
  
  beta0_true<- -4.00
  beta1_true<-0.25
  offset<-rep(0.00,
              times = n_ind)
  
}

if(likelihood == "Negative Binomial"){
  
  beta0_true<- -1.00
  beta1_true<-5.00
  offset<-rep(0.00,
              times = n_ind)
  r_true<-100
  
}

#############################################
#Outcome
#############################################
x<-matrix(1,
          nrow = n_ind,
          ncol = 1)

if(likelihood == "Gaussian"){
  y<-rnorm(n = n_ind,
           mean = (offset +
                     beta0_true + 
                     beta1_true*true_exposure), 
           sd = sqrt(sigma2_epsilon_true))
}

if(likelihood == "Bernoulli"){
  
  logit_p<-offset +
    beta0_true +  
    beta1_true*true_exposure
  p<-1.00/(1.00 + exp(-logit_p))
  y<-rbinom(n = n_ind,
            size = 1,
            prob = p)
  hist(p)
  
}

if(likelihood == "Negative Binomial"){
  
  logit_p<-offset +
    beta0_true +  
    beta1_true*true_exposure
  p<-1.00/(1.00 + exp(-logit_p))
  y<-rnbinom(n = n_ind,
             size = r_true,
             prob = (1.00 - p))
  hist(p)
  
}

######################################################
#Radii for Modeling
######################################################
model_exposure<-matrix(NA,
                       nrow = n_ind,
                       ncol = m)
for(j in 1:m){
  model_exposure[,j]<-rowSums(dists <= radius_seq[j])
}

######################################################
# Visualize Simulated Data
# ######################################################
# library(ggplot2)
# library(tidyr)
# library(dplyr)
# dists_df <- data.frame(dists)
# dists_df$indiv_id <- seq(1, nrow(dists_df), by =1)
# dists_df_long <- dists_df %>%
#   pivot_longer(
#     cols = !indiv_id, 
#     names_to = "pollution_source", 
#     values_to = "distance"
#   )
# radius_true_df <- data.frame(radius_true)
# radius_true_df$indiv_id <- seq(1, nrow(radius_true_df), by = 1)
# 
# true_exposure_df <- data.frame(true_exposure)
# true_exposure_df$indiv_id <- seq(1, nrow(true_exposure_df), by = 1)
# 
# dists_df_long <- dplyr::left_join(dists_df_long, radius_true_df, 
#                                   by = "indiv_id")
# # histogram of distances between individuals and point sources (dists)
# simdat_varyr_dist_hist <- ggplot(dists_df_long, aes(x = distance)) + 
#   geom_histogram(bins = 50) + 
#   theme_bw() + 
#   ggtitle("Distances between all individuals\nand all point sources")  + 
#   theme(axis.text.x=element_text(size=12)) + 
#   xlim(0, 1.5)
# ggsave("simdat_varyr_dist_hist.png", 
#        plot = simdat_varyr_dist_hist,
#        device = "png", 
#        width = 5.35, 
#        height = 5.49, 
#        path = plots_dir)
# 
# # histogram of radius_true
# simdat_varyr_radiustrue_hist <- ggplot(radius_true_df, aes(x = radius_true)) + 
#   geom_histogram(bins = 50) + 
#   theme_bw() + 
#   ggtitle("True Radius")  + 
#   theme(axis.text.x=element_text(size=12)) + 
#   xlab("True Radius") + 
#   xlim(0, 1.5) 
# ggsave("simdat_varyr_radiustrue_hist.png", 
#        plot = simdat_varyr_radiustrue_hist,
#        device = "png", 
#        width = 5.35, 
#        height = 5.49, 
#        path = plots_dir)
# 
# # histogram of true_exposure
# simdat_trueexposure_hist <- ggplot(true_exposure_df, aes(x = true_exposure)) + 
#   geom_histogram(bins = 40) + 
#   theme_bw() + 
#   ggtitle("True Exposure\n(Pollution Source Count in r_true)")  + 
#   theme(axis.text.x=element_text(size=12)) + 
#   xlab("True Exposure") 
# 
# ggsave("simdat_trueexposure_hist.png", 
#        plot = simdat_trueexposure_hist,
#        device = "png", 
#        width = 5.35, 
#        height = 5.49, 
#        path = plots_dir)






