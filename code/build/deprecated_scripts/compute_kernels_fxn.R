
## Helper fxns
get_du_seq <- function(filenames_clean){
  # Get r DU prior sequence from file name
  temp_name <- filenames_clean
  rprior_start <- str_extract(temp_name, pattern = "(?<=rprior_)(.*)(?=to)") %>%
    as.numeric()
  rprior_end <- str_extract(temp_name, pattern = "(?<=to)(.*)(?=by)") %>%
    as.numeric()
  rprior_increment <- str_extract(temp_name, pattern = "(?<=by)(.*)") %>%
    as.numeric()
  rs <- seq(rprior_start, rprior_end, by = rprior_increment)
  return(rs)
}

get_true_param_val <- function(filenames_clean){
  # Get true parameter values from file name
  temp_name <- filenames_clean
  beta0_true <- str_extract(temp_name, pattern = "(?<=b0_)(.*)(?=-b1)") %>%
    as.numeric()
  beta1_true <- str_extract(temp_name, pattern = "(?<=b1_)(.*)(?=-sigma2)") %>%
    as.numeric()
  r_true <- str_extract(temp_name, pattern = "(?<=r_)(.*)(?=-b0)") %>%
    as.numeric()
  true_param_val <- list(beta0_true = beta0_true, 
                         beta1_true = beta1_true, 
                         r_true = r_true)
  return(true_param_val)
}

######################
# Kernels
# fxns take output from sim_dat_fxn
######################
# (Simplified)  Gaussian Kernel
# compute_kernel_gauss <- function(dist_mat, n, m, r){
#   print(paste0("r = ", r))
#   temp <- matrix(nrow = n, ncol = m)
#   temp2 <- matrix(nrow = n, ncol = 1)
#   for(i in 1:n){
#     #print(paste0("i = ", i))
#     for(j in 1:m){
#       temp[i,j] <- ifelse(dist_mat[i,j] < r, exp(-(dist_mat[i,j]^2) / r^2), 0)
#     }
#     temp2 <- rowSums(temp) # sum all CAFO exposure for person i
#   }
#   return(temp2)
# }

compute_kernel_gauss <- function(dist_mat, n, m, r){
  print(paste0("r = ", r))
  dist_mat_bool <- dist_mat < r
  gauss_kernel_dist_mat <- exp(-(dist_mat^2) / r^2)
  temp <- rowSums(gauss_kernel_dist_mat*dist_mat_bool)
  return(temp)
}



# Distance weighted counts
# cafo_count should be single simulated data set for single simulation setting
compute_kernel_distancewcount <- function(dist_mat, n, m, r){
  print(paste0("r = ", r))
  dist_mat_inv <- 1/dist_mat
  dist_mat_bool <- dist_mat < r
  temp <- rowSums(dist_mat_inv*dist_mat_bool)
  return(temp)
}



