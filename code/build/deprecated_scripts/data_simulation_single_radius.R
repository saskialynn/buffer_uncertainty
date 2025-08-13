
##############################################
# Simulate simplified exposure / health data
##############################################
library(fields)
#set.seed(658)
#set.seed(123)
set.seed(456)

# Simulate locations of pollution sources
n_ps <- 1000
# for each point, draw a latitude and longitude (n = 2*n_ps)
# on the unit squre (min = 0, max = 1)
ps_locs <- matrix(runif(n = n_ps*2, 
                        min = 0.00,
                        max = 1.00), 
                  nrow = n_ps,
                  ncol = 2)

# Simulate locations of people (individuals)
n_ind <- 100
ind_locs <- matrix(runif(n = n_ind*2,
                         min = 0.00,
                         max = 1.00), 
                   nrow = n_ind,
                   ncol = 2)

# Distance matrix
dists <- rdist(ind_locs, # rows = individuals
               ps_locs) # columns = pollution sources

# Compute true exposure
r_true <- 0.20
exposure <- rowSums(dists <= r_true)

# Simulate health effect using true parameters
beta0_true <- -1.00
beta1_true <- 0.05
sigma2_epsilon_true <- 0.50

y <- rnorm(n = n_ind,
           mean = (beta0_true + beta1_true*exposure), 
           sd = sqrt(sigma2_epsilon_true))

# Create sequence of radii
m <- 50
r_seq <- seq(0.00,
           sqrt(2), # length of diagonal in unit square - maximum distance
           length.out = m)

# Pre-compute exposure at each radius in the sequence for each individual
exp_possible <- matrix(NA,
                     nrow = n_ind,
                     ncol = m)
# counts of pollution sources in each distance buffer
for(j in 1:m){
  exp_possible[,j] <- rowSums(dists <= r_seq[j])
}



