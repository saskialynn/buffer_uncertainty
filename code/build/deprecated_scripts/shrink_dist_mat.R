
library(units)
#################################
# Shrink Distance Matrix 
#################################
### Purpose ###
# To drop distances in rectangular distance matrix beyond specified cutoff, 
# producing a ragged array. 
# Then converts ragged array into (smaller) distance matrix, padded with NAs

### Arguments ###
# dist_mat: a rectangular distance matrix. Can be a matrix with or without units
# dist_cutoff: integer value beyond which distances in dist_mat will be dropped
#################################

shrink_dist_mat <- function(dist_mat, 
                            dist_cutoff){
  # boolean matrix to indicate distances < dist_cutoff
  dist_bool <- drop_units(dist_mat) < dist_cutoff
  
  # maximum number of columns needed in padded small distance matrix
  total_col <- max(rowSums(dist_bool)) 
  
  # convert distances greater than dist_cutoff to zero
  dist_mat_zeros <- drop_units(dist_mat) * dist_bool
  
  # collapse columns to create ragged array
  drop_zeros <- function(x){
    non_zero_index <- x != 0
    x_nozero <- x[non_zero_index]
  }
  
  dist_mat_small <- apply(dist_mat_zeros, 1, drop_zeros)
  
  # convert ragged array to rectangular matrix padded with NAs
  dist_mat_small <- lapply(dist_mat_small, function(x) c(x, rep(NA, total_col - length(x))))
  dist_mat_small_df <- lapply(dist_mat_small, unlist) %>% as.data.frame() %>% t() 
  #dist_mat_small_df <- dist_mat_small_df / 1000
  #dist_mat_small_df <- round(dist_mat_small_df, 3)
  dist_mat_small_df <- dist_mat_small_df %>% as.data.frame()
  return(dist_mat_small_df)
}

