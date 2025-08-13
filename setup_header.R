##################
# Header Script
##################

######################################################
# Packages needed across many scripts
######################################################
library(dplyr)
library(ggplot2)
library(ggsurvey)
library(glmnet)
library(grid)
library(gridExtra)
library(gtools)
library(haven)
library(here)
library(HDInterval)
library(kableExtra)
library(labelled)
library(MASS)
library(mnormt)
library(mvtnorm)
library(naniar)
library(purrr)
library(raster)
library(reshape2)
library(RColorBrewer)
library(scales)
library(sf)
library(stringr)
library(survey)
library(tidyr)
library(units)

########################################################################
# File Paths
########################################################################
project_root    <- here::here() 

rawdata_dir     <- file.path(project_root, "data/raw")
cleandata_dir   <- file.path(project_root, "data/clean")
results_dir     <- file.path(project_root, "output/application_study_results")
sim_results_dir <- file.path(project_root, "output/sim_study_results")
plots_dir       <- file.path(project_root, "output/plots")
maps_dir        <- file.path(project_root, "output/maps")
tables_dir      <- file.path(project_root, "output/tables")

build_dir       <- file.path(project_root, "code/build")
analysis_dir    <- file.path(project_root, "code/analysis")

