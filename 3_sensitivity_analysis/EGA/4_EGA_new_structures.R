################################################################################
#This script is to run EGA on different sets of measures, without winsorization
################################################################################
rm(list=ls())
.libPaths('script/renv/library/macos/R-4.4/aarch64-apple-darwin20')
library(EGAnet)
library(psychTools)

packageVersion('EGAnet')

# read and prepare data ########################################################
path_ega = 'data/study_3_2025_creativity_measures/sensitivity_analysis/data_efa.csv'
data_all = read.csv(path_ega, header=T)

# select columns to be used
cols_id  = c('twinnr', 'pairnr', 'tvab')
cols_cov = c('age', 'sex')
cols_var = c('Open', 'Open_aes', 'Open_intel', 'Open_imagin', 'occu_cre_ave', 'ART', 'SCI', 'DT',
             'cre_narrow_max', 'cre_non_art_max')
cols_bfi = names(data_all)[grep('^BFI_', names(data_all))]
cols_caq = names(data_all)[grep('^caq_', names(data_all))]


# Test 1, using Openness total score ###########################################
# subset columns
cols_ega1_old = c('Open', 'occu_cre_ave', 'ART', 'SCI', 'DT')
cols_ega1_new = c('Open', 'OC', 'ART', 'SCI', 'DT')
data_ega1 = na.exclude(data_all[, cols_ega1_old])
names(data_ega1) = cols_ega1_new

# perform EGA
cre_ega1 = EGA(data=data_ega1, corr='pearson')
sum_fit1 = CFA(cre_ega1, estimator="WLS", data=data_ega1)
ega_cor1 = as.data.frame(cre_ega1$network) # the partial correlation from EGA after regularization

# check stability of the structure
cre_boot1 = bootEGA(data=data_ega1, seed=14)
cre_compare1 = compare.EGA.plots(cre_ega1, cre_boot1, labels=c("Empirical", "Bootstrap"))

summary(cre_boot1)
dimensionStability(cre_boot1)


# Test 2, using CAQ items ######################################################
# subset columns
cols_ega2_old = c('Open_aes', 'Open_intel', 'Open_imagin', 'occu_cre_ave', 'DT', cols_caq)
cols_ega2_new = c('O_Aes', 'O_Int', 'O_Cre', 'OC', 'DT', 'AchVis', 'AchMus', 'AchDan', 'AchWri', 'AchThe', 'AchInv', 'AchSci')
data_ega2 = na.exclude(data_all[, cols_ega2_old])
names(data_ega2) = cols_ega2_new

# perform EGA
cre_ega2 = EGA(data=data_ega2, corr='pearson')
sum_fit2 = CFA(cre_ega2, estimator="WLS", data=data_ega2)
ega_cor2 = as.data.frame(cre_ega2$network) # the partial correlation from EGA after regularization

# check stability of the structure
cre_boot2 = bootEGA(data=data_ega2, seed=14)
cre_compare2 = compare.EGA.plots(cre_ega2, cre_boot2, labels=c("Empirical", "Bootstrap"))


# to output plots and results ##################################################
# correlations between variables
dir_pcor = path_pcor1 = 'results/sensitivity_analysis/'
write.csv(ega_cor1, paste0(dir_pcor, 'pcor_ega_cre1.csv'))
write.csv(ega_cor2, paste0(dir_pcor, 'pcor_ega_cre2.csv'))

# output model fit
result_fit1 = t(data.frame(sum_fit1$fit.measures))
result_fit2 = t(data.frame(sum_fit2$fit.measures))

dir_fit_ega = 'results/sensitivity_analysis/EFA/new_structures/'
write.csv(result_fit1, paste0(dir_fit_ega, 'fit_ega_total_openness.csv'))
write.csv(result_fit2, paste0(dir_fit_ega, 'fit_ega_caq_items.csv'))

write.csv(cre_boot1$stability$item.stability$item.stability, paste0(dir_fit_ega, 'item_stability_total_openness.csv'))
write.csv(cre_boot2$stability$item.stability$item.stability, paste0(dir_fit_ega, 'item_stability_caq_items.csv'))
