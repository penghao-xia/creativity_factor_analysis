#Author: Penghao Xia
#Date: 2024-06-05
#Last time adapted: 2024-06-05

################################################################################
# This script is to
#1. check the distributions of continuous (and ordinal) creativity measures
#2. winsorize the outliers in continuous measures
################################################################################
rm(list=ls())
path_out = 'data/study_3_2025_creativity_measures/study_3_2025_creativity_measures_QCed.csv'

path_data = 'data/study_3_2025_creativity_measures/study_3_2025_creativity_measures.csv'
data      = read.csv(path_data, header=T)


# 2. winsorize outliers ########################################################
cols_cre = c('Open', 'Open_aes', 'Open_intel', 'Open_imagin',
             'ART', 'SCI', 'DT', 'occu_cre_ave',
             names(data)[grep('^caq_|BFI_', names(data))]) # CAQ and BFI raw items

## the same function in '0.2_QC_divergent_thinking.R'
winsorize = function(data, var, id='twinnr') {
  data_check = na.exclude(data[, c(id, var)])

  mean_var = mean(data_check[, var])
  sd_var = sd(data_check[, var])

  bound_lower = mean_var-3*sd_var
  bound_upper = mean_var+3*sd_var
  row_outliers_low = data_check[, var] < bound_lower
  row_outliers_up  = data_check[, var] > bound_upper
  num_outliers = sum(row_outliers_low)+sum(row_outliers_up)

  id_outliers_low = data_check[row_outliers_low, id]
  id_outliers_up  = data_check[row_outliers_up, id]
  id_outliers = c(id_outliers_low, id_outliers_up)

  data[data[, id] %in% id_outliers_low, var] = bound_lower
  data[data[, id] %in% id_outliers_up, var]  = bound_upper

  cat(num_outliers, ' outliers have been winsorized for ', var, '.\n', sep='')
  return(list('data'=data, 'id_outliers'=id_outliers))
}

# 9 outliers have been winsorized for Open.
# 0 outliers have been winsorized for Open_aes.
# 0 outliers have been winsorized for Open_intel.
# 0 outliers have been winsorized for Open_imagin.
# 163 outliers have been winsorized for ART.
# 240 outliers have been winsorized for SCI.
# 0 outliers have been winsorized for occu_cre_ave.

## try winsorize creativity vars except for DT
cols_test = c(cols_cre[cols_cre != 'DT'])
test = data[, c('twinnr', cols_test)]

for (var in cols_test) {
  test = winsorize(test, var)$data
}
### check the distribution after winsorization
names(test) = c('twinnr', paste0(cols_test, '_wined'))
for (var in paste0(cols_test, '_wined')) {hist(test[, var], main=var)}

## winsorize the to-be-used creativity measures except for DT (winsorized before), binary creativity employment,
vars_to_wins = cols_cre[!cols_cre %in% c('DT')]
vars_to_wins = vars_to_wins[!grepl('^caq_|BFI_', vars_to_wins)]
for (var in vars_to_wins) {
  data = winsorize(data, var)$data
}

# check the distribution after winsorization ###################################
summary_cre = data.frame()
cols_check = c('Open_aes', 'Open_intel', 'Open_imagin', 'ART', 'SCI', 'DT', 'occu_cre_ave')

for (col in cols_check) {
  data_col = na.exclude(data[, col])
  mean_col = mean(data_col)
  min_col  = min(data_col)
  max_col  = max(data_col)
  sd_col   = sd(data_col)
  n_col    = length(data_col)

  summary_cre[col, c('M', 'Min', 'Max', 'SD', 'N')] = c(mean_col, min_col, max_col, sd_col, n_col)
}
write.csv(summary_cre, 'results/var_continuous_summary.csv')

# check the distribution of binary variables by the way
summary_bi = data.frame()
cols_bi = c('cre_narrow_max', 'cre_non_art_max')

for (col in cols_bi) {
  data_col = na.exclude(data[col])
  summary_bi[col, '0'] = sum(data_col == 0)
  summary_bi[col, '1'] = sum(data_col == 1)
}
write.csv(summary_bi, 'results/var_binary_summary.csv')

# write out the cleaned data ###################################################
write.csv(data, path_out, row.names=F)

nrow(read.csv(path_out, header=T)) == nrow(data) # double check the output
nrow(data)
