# read project data
# prepare workspace ############################################################
rm(list=ls())
.libPaths('renv/library/macos/R-4.4/aarch64-apple-darwin20')

library(OpenMx)
source('twin_lego.R')
source('function_handle_covars.R')
mxOption(key='Number of Threads', value=parallel::detectCores()) # enable parallel computation
mxVersion() # check optimizer

source('miFunctions.R')
source('twin_model_toolbox.R')
source('twin_model_functions_multi.R')
source('twin_model_functions_bi.R')

dir_out = 'results/twin_modeling/multivariate_modeling/'
# read and prepare data ########################################################
path_long = 'data/study_3_2025_creativity_measures/data_long.csv'
path_wide = 'data/study_3_2025_creativity_measures/data_wide.csv'
path_pcor = 'results/cor_cre.csv'
data_long = read.csv(path_long, header=T)
data_wide = read.csv(path_wide, header=T)

vars = c('ART', 'Open_aes', 'Open_intel', 'Open_imagin', 'SCI', 'DT', 'occu_cre_ave')

# multivariate saturated modeling ##############################################
sat_model = twin_sat_multi(data_wide, cols_var=vars, code_mz=1, code_dzs=2, code_dzo=3,
                           code_female=0, code_male=1, control_age=T)

# compare the cross-twin-cross-trait correlations between MZ and DZ
ctct_diff = sat_model$cor_ctct$mz - 2*sat_model$cor_ctct$dz
# correlations among the artistic creativity measures
ctct_diff_art = ctct_diff[1:4, 1:4]
sum(ctct_diff_art[lower.tri(ctct_diff_art)])
# correlations among the scientific creativity measures
ctct_diff_sci = ctct_diff[5:7, 5:7]
sum(ctct_diff_sci[lower.tri(ctct_diff_sci)])

# write out saturated modeling results
write.csv(sat_model$comp_table, paste0(dir_out, 'sat_model_comparison.csv'), row.names=F)
write.csv(sat_model$cor_ctct$mz, paste0(dir_out, 'sat_model_ctct_cor_mz.csv'), row.names=F)
write.csv(sat_model$cor_ctct$dz, paste0(dir_out, 'sat_model_ctct_cor_dz.csv'), row.names=F)
write.csv(ctct_diff, paste0(dir_out, 'sat_model_ctct_cor_diff.csv'), row.names=F)
