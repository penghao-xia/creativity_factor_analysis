#Author: Penghao Xia
#Date: 2025-04-08
#Last time adapted: 2025-09-08

################################################################################
#This script is to calculate the twin correlations
################################################################################

# Prepare workspace ############################################################
rm(list=ls())

dir_out_result = 'results/twin_modeling/'

# read and prepare data ########################################################
path_all = 'data/study_3_2025_creativity_measures/study_3_2025_creativity_measures_QCed.csv'
data_all = read.csv(path_all, header=T)

# select columns to be used
cols_id  = c('twinnr', 'pairnr', 'tvab', 'zyg')
cols_cov = c('age', 'sex')
cols_var = c('Open_aes', 'Open_intel', 'Open_imagin',
              'ART', 'SCI', 'DT', 'occu_cre_ave',
              'cre_narrow_max', 'cre_non_art_max')

data_all = data_all[, c(cols_id, cols_cov, cols_var)]
nrow(na.exclude(data_all)) # sample size 6167
# convert data from long to wide format
data_wide = reshape(data_all, timevar='tvab', idvar='pairnr', direction='wide', sep='')

# separate dzs and mz data
data_dzs = data_wide[data_wide['zyg1'] == 2, ]
data_dzo = data_wide[data_wide['zyg1'] == 4, ]
data_mz  = data_wide[data_wide['zyg1'] == 1, ]
data_dz  = data_wide[data_wide['zyg1'] == 2 | data_wide['zyg1'] == 4, ]

# calculate twin correlations ##################################################
twin_corMZ = data.frame()
twin_corDZ = data.frame()
twin_corDZS = data.frame()
twin_corDZO = data.frame()

# calculate only the pearson correlations for continuous variables
cols_var_continuous = c('Open_aes', 'Open_intel', 'Open_imagin', 'ART', 'SCI', 'DT', 'occu_cre_ave')
r_method = 'pearson' # as twin modeling calculates the pearson correlations

for (var in cols_var_continuous) {
    var1 = paste0(var, '1')
    var2 = paste0(var, '2')

    rMZ  = cor.test(data_mz[, var1], data_mz[, var2], use='pairwise', method=r_method)
    rDZ  = cor.test(data_dz[, var1], data_dz[, var2], use='pairwise', method=r_method)
    rDZS = cor.test(data_dzs[, var1], data_dzs[, var2], use='pairwise', method=r_method)
    rDZO = cor.test(data_dzo[, var1], data_dzo[, var2], use='pairwise', method=r_method)
  
    twin_corMZ[var, c('r', 'p', 'N_pair')] = c(rMZ$estimate, rMZ$p.value,
                                          nrow(na.exclude(data_mz[, c(var1, var2)])))
    twin_corDZ[var, c('r', 'p', 'N_pair')] = c(rDZ$estimate, rDZ$p.value,
                                          nrow(na.exclude(data_dz[, c(var1, var2)])))
    twin_corDZS[var, c('r', 'p', 'N_pair')] = c(rDZS$estimate, rDZS$p.value,
                                           nrow(na.exclude(data_dzs[, c(var1, var2)])))
    twin_corDZO[var, c('r', 'p', 'N_pair')] = c(rDZO$estimate, rDZO$p.value,
                                           nrow(na.exclude(data_dzo[, c(var1, var2)])))
}

write.csv(twin_corMZ, paste0(dir_out_result, 'twin_corMZ.csv'))
write.csv(twin_corDZ, paste0(dir_out_result, 'twin_corDZ.csv'))
write.csv(twin_corDZS, paste0(dir_out_result, 'twin_corDZS.csv'))
write.csv(twin_corDZO, paste0(dir_out_result, 'twin_corDZO.csv'))