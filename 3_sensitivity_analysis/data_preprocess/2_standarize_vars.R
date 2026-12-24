#Author: Penghao Xia
#Date: 2024-06-05
#Last time adapted: 2026-11-05

################################################################################
#This script is to standardize continuous variables, including:
## DT, Open (including sub-dimensions), ART, SCI, age, BFI items, and CAQ items
################################################################################
rm(list=ls())
path_out = 'data/study_3_2025_creativity_measures/sensitivity_analysis/study_3_2025_creativity_measures_scaled.csv'

# read and prepare data ########################################################
path_all = 'data/study_3_2025_creativity_measures/sensitivity_analysis/study_3_2025_creativity_measures.csv'
data_all = read.csv(path_all, header=T)

# standardization ##############################################################
# select the continuous variables to be standardized
cols_cov = c('age')
cols_cre = c('Open', 'Open_aes', 'Open_intel', 'Open_imagin',
             'ART', 'SCI', 'DT', 'occu_cre_ave',
             names(data_all)[grep('BFI_', names(data_all))],
             names(data_all)[grep('caq_', names(data_all))])

cols_to_std = c(cols_cov, cols_cre)

# keep the raw age before standardization
data_all[, 'age_raw'] = data_all[, 'age']

# check the mean and variance before standardization (mean != 0 and variance != 1)
apply(data_all[cols_to_std], 2, mean, na.rm=T)
apply(data_all[cols_to_std], 2, var, na.rm=T)

# standardization
data_all[, cols_to_std] = scale(data_all[, cols_to_std])

# recheck the mean and variance to see if the standardization succeeded
apply(data_all[cols_to_std], 2, mean, na.rm=T)
apply(data_all[cols_to_std], 2, var, na.rm=T)

# write out the cleaned data ###################################################
write.csv(data_all, path_out, row.names=F)
nrow(read.csv(path_out, header=T)) == nrow(data_all) # double check the output
