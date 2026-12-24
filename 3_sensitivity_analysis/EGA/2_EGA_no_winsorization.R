################################################################################
#This script is to rerun EGA on non-winsorized data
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

data_all = data_all[, c(cols_id, cols_cov, cols_var, cols_bfi, cols_caq)]

# select and rename columns
cols_ega = c('Open_aes', 'Open_intel', 'Open_imagin', 'occu_cre_ave', 'ART', 'SCI', 'DT')
data_all = data_all[cols_ega]

## rename columns for visualization
cols_ega_new = c('O_Aes', 'O_Int', 'O_cre', 'OC', 'ART', 'SCI', 'DT')
names(data_all) = cols_ega_new


# Run EAG ######################################################################
data_all = na.exclude(data_all)

cre_ega = EGA(data=data_all, corr='pearson')
sum_fit = CFA(cre_ega, estimator="WLS", data=data_all)
ega_cor = as.data.frame(cre_ega$network) # the partial correlation from EGA after regularization

# check stability of the structure
cre_boot = bootEGA(data=data_all, seed = 14)
cre_compare = compare.EGA.plots(cre_ega, cre_boot, labels = c("Empirical", "Bootstrap"))

summary(cre_boot)
dimensionStability(cre_boot)


# Write out the results ########################################################
dir_fit_ega = 'results/sensitivity_analysis/EFA/no_winsorization/'
result_fit = t(data.frame(sum_fit$fit.measures))
write.csv(result_fit, paste0(dir_fit_ega, 'fit_ega.csv'))
write.csv(cre_boot$stability$item.stability$item.stability, paste0(dir_fit_ega, 'item_stability.csv'))
