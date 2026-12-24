#Author: Penghao Xia
#Date: 2024-06-07
#Last time adapted: 2024-11-27

################################################################################
# This script is to check consistence between zyg and sex
################################################################################
rm(list=ls())
path_out = 'data/study_3_2025_creativity_measures/study_3_2025_creativity_measures_QCed.csv'

# define the functions to be used ##############################################
check_zyg_sex_coherence = function(data, fid, iid, zyg, sex, zyg_value, equal) {
  # select people of specific zyg
  data_check = na.exclude(data[, c(fid, iid, zyg, sex)])
  data_check = data_check[data_check[, zyg] == zyg_value, ]
  
  # select families with complete twins
  fams_twin  = names(table(data_check[, fid])[table(data_check[, fid]) == 2])
  data_check = data_check[data_check[, fid] %in% fams_twin, ]
  
  # change data_check to the wide format
  data_check_wide = reshape(data_check, direction='wide', idvar=fid, timevar=iid, sep='')
  
  # compare sex between members in the same familiy
  table_compare = table(data_check_wide[, c(paste0(sex, c(1, 2)))])
  
  if (equal) {
    # situations where sex should be the same
    rows_inconsist = data_check_wide[, paste0(sex, 1)] != data_check_wide[, paste0(sex, 2)]
    data_inconsist = data_check_wide[rows_inconsist, ]
    num_inconsist  = sum(rows_inconsist)
  } else {
    # situations where sex should be different
    rows_inconsist = data_check_wide[, paste0(sex, 1)] == data_check_wide[, paste0(sex, 2)]
    data_inconsist = data_check_wide[rows_inconsist, ]
    num_inconsist  = sum(rows_inconsist)
  }
  
  cat(num_inconsist, 'families with zyg does not match sex.\n')
  return(data_inconsist)
}

# read and prepare data ########################################################
path_all = 'data/study_3_2025_creativity_measures/study_3_2025_creativity_measures_QCed.csv'
data_all = read.csv(path_all, header=T)

# check coherence between zyg and sex #######################################
fid = 'pairnr'
iid = 'tvab'
zyg = 'zyg'
sex = 'sex'

inconsist_mz   = check_zyg_sex_coherence(data_all, fid, iid, zyg, sex, zyg_value=1, equal=T)
inconsist_dzs  = check_zyg_sex_coherence(data_all, fid, iid, zyg, sex, zyg_value=2, equal=T)
inconsist_dzo  = check_zyg_sex_coherence(data_all, fid, iid, zyg, sex, zyg_value=4, equal=F)
# No twins with incoherent sex and zyg.

# write out the cleaned data ###################################################
# No need to output the data
# write.csv(data_all, path_out, row.names=F)
# nrow(read.csv(path_out, header=T)) == nrow(data_all) # double check the output
