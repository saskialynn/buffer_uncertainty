
# Functions to extract acceptance rates from log files

# If Single, Spatial0, Spatial1 are all saved in separate log files: 
extract_final_acceptance <- function(log_file) {
  lines <- readLines(log_file)
  
  # Find the index for Progress: 100%
  progress_idx <- which(grepl("^Progress: 100%", lines))
  if (length(progress_idx) == 0) return(NULL)
  
  # Extract following lines (up to the next separator or end of file)
  post_progress_lines <- lines[(progress_idx+1):min(length(lines), progress_idx+6)]
  accept_lines <- post_progress_lines[grepl("Acceptance", post_progress_lines)]
  
  # Extract key-value pairs
  accept_values <- list()
  for (line in accept_lines) {
    # Example line: "gamma Acceptance (min): 11%"
    parts <- unlist(strsplit(line, ":"))
    if (length(parts) < 2) next
    key <- trimws(parts[1])
    val <- trimws(gsub("%", "", parts[2]))
    accept_values[[key]] <- as.numeric(val)
  }
  
  return(accept_values)
}

# List of log files to combine
# log_files <- list(
#   single = file.path(log_dir, paste0("log_setting", sim_setting, "_single_sim", sim_num, ".txt")),
#   spatial0 = file.path(log_dir, paste0("log_setting", sim_setting, "_spatial0_sim", sim_num, ".txt")),
#   spatial1 = file.path(log_dir, paste0("log_setting", sim_setting, "_spatial1_sim", sim_num, ".txt"))
# )
# 
# # Extract Final Acceptances
# final_acceptances <- lapply(log_files, extract_final_acceptance)


# If all output is saved in a single file
extract_final_acceptance_from_combined <- function(log_file) {
  lines <- readLines(log_file)
  
  # Identify where each model section starts
  section_starts <- grep('^\\[1\\] "Fitting', lines)
  section_starts <- c(section_starts, length(lines) + 1)  # Add end of file as final boundary
  
  results <- list()
  
  for (i in seq_len(length(section_starts) - 1)) {
    section_name_line <- lines[section_starts[i]]
    section_name <- gsub('^\\[1\\] "Fitting ', '', section_name_line)
    section_name <- gsub('"$', '', section_name)
    
    # Extract section lines
    section_lines <- lines[(section_starts[i] + 1):(section_starts[i + 1] - 1)]
    
    # Find the final Progress: 100% in this section
    progress_idx <- which(grepl("^Progress: 100%", section_lines))
    if (length(progress_idx) == 0) next
    
    final_progress_idx <- tail(progress_idx, 1)
    post_progress_lines <- section_lines[(final_progress_idx + 1):min(length(section_lines), final_progress_idx + 10)]
    accept_lines <- post_progress_lines[grepl("Acceptance", post_progress_lines)]
    
    # Parse acceptance lines
    accept_values <- list()
    for (line in accept_lines) {
      parts <- unlist(strsplit(line, ":"))
      if (length(parts) < 2) next
      key <- trimws(parts[1])
      val <- trimws(gsub("%", "", parts[2]))
      accept_values[[key]] <- as.numeric(val)
    }
    
    results[[section_name]] <- accept_values
  }
  
  return(results)
}


