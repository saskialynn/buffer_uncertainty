
#...............................................................................
# Purpose: 			Compute clean ANC variables and covariates from raw DHS data
#               Merge with village location information
# Data inputs: 	
#               DHS INDIVIDUAL RECODE DATA - MDIR81SD/MDIR81FL.SAS7BDAT
#                 - One record for every eligible woman
#                 - all the data collected in the women's questionnaire 
#                   plus some variables from the household questionnaire. 
#                 - Up to 20 births in the birth history, and up to 6 children under age 5, 
#                   for whom pregnancy and postnatal care as well as immunization and health data 
#                   were collected, can be found in this file. 
#              GEOGRAPHIC DATA: CLUSTER POINT LOCATIONS - MDGE81FL/MDGE81FL.shp
#                 - Explanation of DHS recode file types: dhsprogram.com/data/Dataset-Types.cfm
# Data outputs: 
#               Individual level demographic covariates and outcome (anc visit) variables
#               with location information (clusters) merged
#               File name: analysis_anc_full_MD_sample_individual.rds
# ----------------------------------------------------------------------------
# Specific variables created in this file are:
# ---- Demographic indicators: 
# birth01_age           "Current age of child" (in months) (for most recent birth)
# birth_in_ref_period   "Most recent birth within reference period"
# birth_order           "Birth order of most recent birth (continuous)" 
# birth_order_first     "Most recent birth is first birth" 
# mom_age_at_birth      "Mother's approximate age at delivery" 
# type_of_residence     "Urban vs. Rural Residence"
# respondent_current_age "Respondent age at time of survey"
# highest_educ          "Highest education level"
# religion              "Religion"
# wealth_index          "Wealth index combined"
# health_insurance      "Covered by health insurance"
# marital_status        "Current marital status"
# stable_employment     "Employment status in past 12 months"

# ----- ANC visit indicators: 
# rh_anc_numvs		    "Number of ANC visits" (binned)
# rh_anc_numvs_full   "Number of ANC visits (continuous)".
# rh_anc_4vs			    "Attended 4+ ANC visits"
# ----------------------------------------------------------------------------

# Code Adapted From: Shireen Assaf, github.com/DHSProgram/DHS-Indicators-R
# ANC code: github.com/DHSProgram/DHS-Indicators-R/blob/main/Chap09_RH/DHS8/RH_ANC.R
#...............................................................................

# ******************************************************************************
# Useful Resources for DHS Data: 
# In MD_2021_DHS_05012024_1848_202777/MDIR81SD/ open MDIR81FL.FRQ (or .FRW or .MAP) - contains variable level definitions
# Can query specific survey questions here: https://questiondatabase.dhsprogram.com/index.cfm
# Allows you to see coding of response variables
# Ch 8 of Guide to DHS Statistics (DHS 8) computes PNC / ANC
# dhsprogram.com/pubs/pdf/DHSG1/Guide_to_DHS_Statistics_DHS-8.pdf
# ******************************************************************************

##########################
# Setup
##########################
library(here)
source(here("setup_header.R")) # loads packages and filepaths

###############################################################################
# Load Data
###############################################################################
IRdata <- read_sas(file.path(rawdata_dir, "MD_2021_DHS_05012024_1848_202777/MDIR81SD/MDIR81FL.SAS7BDAT"))
IRdata_vars <- as.data.frame(colnames(IRdata))
IRdata_vars$var_label <- labelled::var_label(IRdata)

villages <- sf::st_read(file.path(rawdata_dir, 'MDGE81FL/MDGE81FL.shp'))
villages <- villages %>% dplyr::select(DHSID, DHSCLUST, DHSREGNA, URBAN_RURA, geometry)

###############################################################################
# Demographic Variables
###############################################################################
colnames(IRdata) <- tolower(colnames(IRdata))

IRdata <- IRdata %>% mutate(wt = v005/1000000)

# Specify Reference Period: last 5 years (60 months) matches DHS final report
IRdata <- IRdata %>% mutate(period = 60)

# NOTE: _01 indicates most recent birth (youngest child). 
# Can check this: IRdata$b19_01 < IRdata$b19_02 is always true, 
# except when IRdata$b19_01 == IRdata$b19_02 (twins)

# AGE OF CHILD: b19 = current age of child (in months)
# If b19_01 is not available in the data use v008 - b3_01
if ("TRUE" %in% (!("b19_01" %in% names(IRdata))))
  IRdata [[paste("b19_01")]] <- NA
if ("TRUE" %in% all(is.na(IRdata $b19_01)))
{ b19_included <- 0} else { b19_included <- 1}

if (b19_included==1) {
  IRdata <- IRdata %>%
    mutate(birth01_age = b19_01)
} else {
  IRdata <- IRdata %>%
    mutate(birth01_age = v008 - b3_01)
}

# What does it mean if b19 is NA? -> investigate
# https://dhsprogram.com/pubs/pdf/DHSG4/Recode7_Map_31Aug2018_DHSG4.pdf
# compare v208 (births in last five years) to age
# v208 = 0 means No births in last five years
table(age_na = is.na(IRdata$birth01_age), birth_past5 = IRdata$v208, useNA = "always")
# all instances of birth01_age = NA have v208 = 0 (no births in past 5 years)
# age is missing because there was not a birth to report within past 5 years

# BIRTH DURING REF PERIOD INDICATOR
IRdata <- IRdata %>%
  mutate(
    birth_in_ref_period = case_when(
      birth01_age < period ~ 1,
      birth01_age > period ~ 0),
    birth_in_ref_period_f = factor(birth_in_ref_period, labels = c("No", "Yes"))
  ) %>%
  set_variable_labels(birth_in_ref_period = "Most recent birth within reference period")
# IRdata_full <- IRdata
# IRdata <- IRdata %>% dplyr::filter(birth_in_ref_period == 1) # n = 9,315
# when period = 5 years, matches v208 (births in last 5 years)
#table(birth_in_ref = IRdata$birth_in_ref_period, v208 = IRdata$v208)

# BIRTH ORDER (for most recent birth; number of the births from first to last)
table(bo_na = is.na(IRdata$bord_01), birth_past5 = IRdata$v208, useNA = "always")
IRdata <- IRdata %>% 
  mutate(birth_order = bord_01,
         birth_order_first = case_when(
           bord_01 == 1 ~ 1, # most recent birth is first birth
           bord_01 > 1 ~ 0,  # most recent birth has parity > 1
           is.na(bord_01) ~ NA), 
         birth_order_first_f = factor(birth_order_first, 
                                      level = c(1, 0), 
                                      labels = c("First", "Not First"))
  ) %>%
  set_variable_labels(birth_order = "Birth order of most recent birth", 
                      birth_order_first = "Most recent birth was first birth", 
                      birth_order_first_f = "Most recent birth was first birth, Factor")
table(IRdata$birth_order, IRdata$birth_order_first_f, useNA = "always")

# MOTHER's (approximate) AGE AT TIME OF BIRTH (continuous and binned)
# https://userforum.dhsprogram.com/index.php?t=msg&goto=1459&S=Google
IRdata <- IRdata %>% 
  mutate(mom_age_at_birth = 
           round((b3_01 - v011)/12) # v012 - round(IRdata$b19_01/12)
  ) %>%
  set_variable_labels(mom_age_at_birth = "Mother's approximate age at delivery")

# check: mom_age_at_birth > current age?
temp <- IRdata[!is.na(IRdata$mom_age_at_birth) & IRdata$mom_age_at_birth > IRdata$v012,] 
temp <- data.frame(temp) %>% dplyr::select(mom_age_at_birth, v012, v011, b3_01)

IRdata <- IRdata %>%
  mutate(
    mom_age_at_birth_bin = case_when(
      mom_age_at_birth < 20 ~ 1,  # [12, 20); teenage
      mom_age_at_birth >= 20 & mom_age_at_birth < 35 ~ 2,  # [20-35); normal maternal age range
      mom_age_at_birth >= 35 ~ 3  # [35, 50); advanced maternal age
    ),
    mom_age_at_birth_bin_f = factor(
      mom_age_at_birth_bin,
      levels = c(1, 2, 3),
      labels = c("Teenage: [12-20)", "Normal: [20-35)", "Advanced: [35-59)")
    )
  ) %>%
  set_variable_labels(mom_age_at_birth_bin = "Maternal age at delivery, binned", 
                      mom_age_at_birth_bin_f = "Maternal age at delivery, binned, Factor")
table(IRdata$mom_age_at_birth, IRdata$mom_age_at_birth_bin_f, useNA = "always")

# URBAN/RURAL RESIDENCE, EDUCATION, RELIGION, WEALTH
IRdata <- IRdata %>%
  mutate(
    type_of_residence = v025, # no missings
    type_of_residence_f = factor(
      v025,
      levels = c(1, 2),
      labels = c("Urban", "Rural")
    ),
    respondent_current_age = v012,  # Leave as numeric
    highest_educ = v106, # no missings
    # collapse secondary and higher, because higher is small category
    highest_educ_bin = case_when(
      highest_educ == 0 ~ 0, # No education
      highest_educ == 1 ~ 1, # Primary
      highest_educ == 2 | highest_educ == 3 ~ 2, # Secondary or higher
      highest_educ == 9 ~ NA
    ), 
    highest_educ_f = factor(
      highest_educ_bin,
      levels = c(0, 1, 2),
      labels = c("NoEducation", "Primary", "Secondary or Higher")
    ),
    wealth_index = v190,
    wealth_index_f = factor( # https://www.idhsdata.org/idhs-action/variables/WEALTHQ#codes_section
      v190, # quintiles of wealth (1 = poorest, 5 = wealthiest)
      levels = c(1, 2, 3, 4, 5),
      labels = c("Poorest(Q1)", "LowerMiddle(Q2)", 
                 "Middle(Q3)", "UpperMiddle(Q4)", "Wealthiest(Q5)")), 
    health_insurance = v481, 
    health_insurance_f = factor(
      v481, 
      levels = c(0, 1), 
      labels = c("No", "Yes")
    )
  )
table(IRdata$type_of_residence_f, useNA = "always")
table(IRdata$highest_educ, IRdata$highest_educ_f, useNA = "always")


# MARRIAGE STATUS
IRdata <- IRdata %>%
  mutate(marital_status = case_when(
    v501 == 1 | v501 == 2 ~ 1,  # Married (1) or Cohabitating (2)
    v501 == 0 | v501 == 3 | v501 == 4 | v501 == 5 ~ 0
    # Never married (0), Widowed (3), Divorced (4), Separated (5)
    # no missing values in v501
  ), 
  marital_status_f = factor(marital_status,
                            levels = c(0, 1), 
                            labels = c("Never_or_Widowed_or_Divorced_or_Separated",
                                       "Married_or_Cohabitating"))
  )
table(IRdata$marital_status_f, useNA = "always")

# EMPLOYMENT
# https://github.com/DHSProgram/DHS-Indicators-R/blob/main/Chap03_RC/RC_CHAR_WM.R
IRdata <- IRdata %>%
  mutate(stable_employment = 
           case_when( # no missing values in v731
             v731 == 0 | v731 == 1 ~ 0, 
             # 0 = "Not employed in last 12 months"
             # 1 = "Not currently working but was employed in last 12 months"
             v731 == 2 | v731 == 3 ~ 1, # Currently employed
             v731 == 9 ~ NA), # Missing
         stable_employment_f = factor(stable_employment, 
                                      levels = c(0, 1), 
                                      labels = c("No", "Yes"))) %>%
  set_variable_labels(stable_employment = "Employment status")
table(IRdata$stable_employment_f, useNA = "always")

# RELIGION
IRdata <- IRdata %>% 
  mutate(religion = # https://userforum.dhsprogram.com/index.php?t=tree&goto=6799&&srch=madagascar+religion#page_top
           case_when( # no missing values in v130
             v130 == 1 | v130 == 2 | v130 == 6 ~ 1, # CHRISTIAN 
             # (1 = Catholic, 2 = FJKM/FLM/Anglikana, 3 = Other christian)
             # FJKM/FLM/Anglikana: Protestant denomination / Protestant denomination / Anglican
             v130 == 3 | v130 == 4 | v130 == 96 ~ 2, # OTHER
             # MUSLIM (3), TRADITIONAL (4), OTHER (96)
             v130 == 5 ~ 3 # NoReligion
           ), 
         religion_f = factor(religion,
                             levels = c(1, 2, 3),
                             labels = c("Christian", "OtherReligion",  "NoReligion"))
  ) %>%
  set_variable_labels(religion = "Maternal religion", 
                      religion_f = "Maternal religion, factor")
table(IRdata$religion_f, useNA = "always")

###############################################################################
# ANC visit indicators 
###############################################################################
# Number of ANC visits in 4 categories that match the table in the final report
# rh_anc_numvs		  "Number of ANC visits" (number of visits summarize in categories)
# rh_anc_numvs_full- continuous; don't categorize number of visits
IRdata <- IRdata %>%
  mutate(
    rh_anc_numvs = case_when(
      m14_1 == 0 ~ 0,                # No visits
      m14_1 == 1 ~ 1,                # 1 visit
      m14_1 %in% c(2, 3) ~ 2,        # 2 or 3 visits
      m14_1 >= 4 & m14_1 <= 90 ~ 3,  # 4 or more visits
      m14_1 > 90 ~ NA,               # Don't know/missing
    ),
    rh_anc_numvs_f = factor(
      rh_anc_numvs,
      levels = c(0, 1, 2, 3),
      labels = c("None", "1", "2-3", "4+")
    ),
    rh_anc_numvs_full = case_when(
      m14_1 < 90 ~ m14_1,  # Keep original number of visits
      m14_1 > 90 ~ NA,     # Don't know/missing
    )
  ) %>%
  set_variable_labels(rh_anc_numvs = "Number of ANC visits (binned)", 
                      rh_anc_numvs = "Number of ANC visits (binned), Factor", 
                      rh_anc_numvs_full = "Number of ANC visits, continuous")

# 4+ ANC visits  
IRdata <- IRdata %>%
  mutate(rh_anc_4vs =
           case_when(
             rh_anc_numvs == 3 ~ 1,
             rh_anc_numvs %in% c(0, 1, 2)   ~ 0 ), 
         rh_anc_4vs_f = factor(rh_anc_4vs, 
                               levels = c(0,1), 
                               labels=c("No", "Yes"))) %>%
  set_variable_labels(rh_anc_4vs = "Attended 4+ ANC visits", 
                      rh_anc_4vs = "Attended 4+ ANC visits, Factor")

###############################################################################
# Export and Save Data 
###############################################################################
IRdata_anc_indicators <- IRdata %>% dplyr::select(
  caseid, 
  wt,
  v000, 
  v001, 
  v002, 
  v021,                   # primary sampling unit
  v022,                   # Sample strata for sampling errors
  # ---- Demographic indicators: 
  birth01_age,            # "Current age of child" (in months) (for most recent birth)
  birth_in_ref_period,    # "Most recent birth within reference period"
  birth_in_ref_period_f,
  birth_order,            # "Birth order of most recent birth (continuous)"
  birth_order_first,      # "Most recent birth is first birth"
  birth_order_first_f, 
  mom_age_at_birth,       # "Mother's approximate age at delivery"
  mom_age_at_birth_bin, 
  mom_age_at_birth_bin_f,
  type_of_residence,
  type_of_residence_f,     # "Urban vs. Rural Residence"
  respondent_current_age,  # "Respondent age at time of survey"
  highest_educ,
  highest_educ_bin,
  highest_educ_f,          # "Highest education level"
  religion,
  religion_f,              # "Religion"
  wealth_index,
  wealth_index_f,          # "Wealth index combined"
  health_insurance,        # Has health insurance
  health_insurance_f, 
  marital_status,
  marital_status_f,        # Current marital status
  stable_employment,
  stable_employment_f,     # Currently employed
  # ----- ANC visit indicators:
  rh_anc_numvs,		         # "Number of ANC visits" (binned)
  rh_anc_numvs_f,
  rh_anc_numvs_full,       # "Number of ANC visits (continuous)".
  rh_anc_4vs,			         # "Attended 4+ ANC visits"
  rh_anc_4vs_f
)

# writing as csv loses factor information
# write.csv(IRdata_anc_indicators, file.path(cleandata_dir, "IRdata_anc_indicators.csv"))

saveRDS(IRdata_anc_indicators, file.path(cleandata_dir, "IRdata_anc_indicators_full_MD_sample.rds"))

######################################
# Add location information 
######################################
# add cluster location information to ANC data
# https://dhsprogram.com/data/Merging-Datasets.cfm#CP_JUMP_8045
analysis_anc <- merge(IRdata_anc_indicators, villages, 
                      by.x = "v001", by.y = "DHSCLUST", all.x = TRUE)
analysis_anc <- analysis_anc %>% mutate(URBAN_RURA = as.factor(URBAN_RURA))

# Map Regions to Provinces 
region_to_province <- data.frame(
  DHSREGNA = c(
    "DIANA", "SAVA", 
    "ITASY", "ANALAMANGA", "VAKINANKARATRA", "BONGOLAVA", 
    "SOFIA", "BOENY", "BETSIBOKA", "MELAKY", 
    "ALAOTRA MANGORO", "ATSINANANA", "ANALANJIROFO", 
    "AMORON I MANIA", "MATSIATRA AMBONY", "VATOVAVY FITOVINANY", "ATSIMO ATSINANANA", "IHOROMBE", 
    "MENABE", "ATSIMO ANDREFANA", "ANDROY", "ANOSY"
  ),
  PROVINCE = c(
    "ANTSIRANANA", "ANTSIRANANA", 
    "ANTANANARIVO", "ANTANANARIVO", "ANTANANARIVO", "ANTANANARIVO", 
    "MAHAJANGA", "MAHAJANGA", "MAHAJANGA", "MAHAJANGA", 
    "TOAMASINA", "TOAMASINA", "TOAMASINA", 
    "FIANARANTSOA", "FIANARANTSOA", "FIANARANTSOA", "FIANARANTSOA", "FIANARANTSOA", 
    "TOLIARA", "TOLIARA", "TOLIARA", "TOLIARA"
  )
)

# add province information to dataframe
analysis_anc <- merge(analysis_anc, region_to_province, by = "DHSREGNA", all.x = TRUE)

saveRDS(analysis_anc, file.path(cleandata_dir, "analysis_anc_full_MD_sample_individual.rds"))




