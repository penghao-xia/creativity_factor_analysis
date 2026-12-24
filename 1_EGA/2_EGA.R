#Author: Penghao Xia
#Date: 2024-05-06
#Last time adapted: 2024-05-06

################################################################################
#This script is to conduct Exploratory Graph Analysis on creativity measures
################################################################################
rm(list=ls())
.libPaths('renv/library/macos/R-4.4/aarch64-apple-darwin20')
library(EGAnet)
library(psychTools)

packageVersion('EGAnet')

# read and prepare data ########################################################
path_ega = 'data/study_3_2025_creativity_measures/data_efa.csv'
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
cols_ega = c('Open_aes', 'Open_intel', 'Open_imagin', 'occu_cre_ave', 'ART', 'SCI', 'DT', 'cre_narrow_max', 'cre_non_art_max')
data_all = data_all[cols_ega]

# conduct Exploratory Graph Analysis ###########################################
## rename columns for visualization
cols_ega_new = c('O_Aes', 'O_Int', 'O_cre', 'OC', 'ART', 'SCI', 'DT', 'ArtJob', 'nonArtJob')
names(data_all) = cols_ega_new

# unique variable analysis
cre_uva = UVA(data=data_all)
cre_uva
# node_i node_j  wto
# SCI nonArtJob 0.268
# OC    ArtJob 0.256
# OC nonArtJob 0.250
cre_uva$keep_remove

## suggesting removing OC, but keeping nonArtJob
## try remove nonArtJob and keep OC
data_all[, 'nonArtJob'] = NULL
### redo unique variable analysis
cre_uva = UVA(data=data_all)
cre_uva
# node_i node_j   wto
# OC ArtJob 0.569
cre_uva$keep_remove

# perform EGA
cre_ega = EGA(data=cre_uva$reduced_data, corr='pearson')
sum_fit = CFA(cre_ega, estimator="WLS", data=cre_uva$reduced_data)
ega_cor = as.data.frame(cre_ega$network) # the partial correlation from EGA after regularization

# check stability of the structure
cre_boot = bootEGA(data = cre_uva$reduced_data, seed = 14)
cre_compare = compare.EGA.plots(cre_ega, cre_boot, labels = c("Empirical", "Bootstrap"))

summary(cre_boot)
dimensionStability(cre_boot)


# to output plots and results ##################################################
# correlations between variables
path_pcor = 'results/pcor_ega_cre.csv'
write.csv(ega_cor, path_pcor)

# output model fit
result_fit = t(data.frame(sum_fit$fit.measures))
path_fit_ega = 'results/EFA/fit_ega.csv'
write.csv(result_fit, path_fit_ega)
