#Author: Penghao Xia
#Date: 2024-05-06
#Last time adapted: 2024-05-06

################################################################################
#This script is to calculate the (zero-order) Pearson's correlations between creativity measures
################################################################################

rm(list=ls())

# read and prepare data ########################################################
path_efa = 'data/study_3_2025_creativity_measures/data_efa.csv'
path_cfa = 'data/study_3_2025_creativity_measures/data_cfa.csv'
data_efa = read.csv(path_efa, header=T)
data_cfa = read.csv(path_cfa, header=T)
data_all = rbind(data_efa, data_cfa)
## check if there are twins
sum(duplicated(data_all[, 'pairnr']))

# select columns to be used
cols_id  = c('twinnr', 'pairnr', 'tvab')
cols_cov = c('age', 'sex')
cols_var = c('Open', 'Open_aes', 'Open_intel', 'Open_imagin', 'occu_cre_ave', 'ART', 'SCI', 'DT',
             'cre_narrow_max', 'cre_non_art_max')
cols_bfi = names(data_all)[grep('^BFI_', names(data_all))]
cols_caq = names(data_all)[grep('^caq_', names(data_all))]

data_all = data_all[, c(cols_id, cols_cov, cols_var, cols_bfi, cols_caq)]

# select and rename columns
cols_cor = c('Open_aes', 'Open_intel', 'Open_imagin', 'occu_cre_ave', 'ART', 'SCI', 'DT')
data_all = data_all[cols_cor]
cols_new = c('O_Aes', 'O_Int', 'O_cre', 'OC', 'ART', 'SCI', 'DT')
names(data_all) = cols_new

# get the zero-order correlations between variables ############################
data_cor = rbind()
cor_result = data.frame()

# correlations with p-values
row_i = 1
for (i in seq(length(cols_new))) {
  for (j in seq(length(cols_new))) {
    if (i < j) {
      var_i = cols_new[i]
      var_j = cols_new[j]
      
      data_cor = na.exclude(data_all[, c(var_i, var_j)])
      
      r_result = cor.test(data_cor[, var_i], data_cor[, var_j],
                          method='pearson')
      
      cor_result[row_i, c('x', 'y')] = c(var_i, var_j)
      cor_result[row_i, 'r'] = r_result$estimate
      cor_result[row_i, 'p'] = r_result$p.value
      cor_result[row_i, 'n'] = nrow(data_cor)
      
      row_i = row_i + 1
    }
  }
}

# write out results --------
path_cor = 'results/cor_cre_pearson.csv'
write.csv(cor_result, path_cor)
