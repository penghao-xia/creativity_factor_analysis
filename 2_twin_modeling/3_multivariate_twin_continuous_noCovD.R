# prepare workspace ############################################################
rm(list=ls())
.libPaths('renv/library/macos/R-4.4/aarch64-apple-darwin20')

library(OpenMx)
source('twin_lego.R')
source('templates/function_handle_covars.R')
mxOption(key='Number of Threads', value=parallel::detectCores()) # enable parallel computation
mxVersion() # check optimizer

source('miFunctions.R')
source('twin_model_toolbox.R')
source('twin_model_functions_multi.R')

options(width=145)

dir_out = 'results/twin_modeling/multivariate_modeling/'
# read and prepare data ########################################################
path_long = 'data/study_3_2025_creativity_measures/data_long.csv'
path_wide = 'data/study_3_2025_creativity_measures/data_wide.csv'
data_long = read.csv(path_long, header=T)
data_wide = read.csv(path_wide, header=T)

# saturated model ##############################################################
vars = c('ART', 'Open_aes', 'Open_intel', 'Open_imagin',  'SCI', 'occu_cre_ave', 'DT')
# fit the ACE saturated model
result_ADE = twin_axe_multi(data_wide, cols_vars=vars, code_mz=1, code_dzs=2, code_dzo=3,
                            code_female=0, code_male=1, control_age=T, control_sex=T,
                            ACE=F, intervals=F)
fitADE = result_ADE$models$fitADE
fitAE  = result_ADE$models$fitAE
sumADE = summary(fitADE)


# fit IP models ################################################################
# different combinations of common-A
list_clusters = list(
  'f1f2f3'=list(c('ART', 'Open_aes', 'Open_intel', 'Open_imagin',  'SCI', 'occu_cre_ave', 'DT'),
                c('ART', 'Open_aes', 'Open_intel', 'Open_imagin'),
                c('SCI', 'occu_cre_ave', 'DT')),
  'f1f2'=list(c('ART', 'Open_aes', 'Open_intel', 'Open_imagin',  'SCI', 'occu_cre_ave', 'DT'),
              c('ART', 'Open_aes', 'Open_intel', 'Open_imagin'))
)
list_models = list()

# IP1: 3-common-A --------------------------------------------------------------
IP1 = twin_ipm_multi(data_wide, name='IP1', vars=vars,
                     clusters_A=list_clusters[['f1f2f3']], clusters_X=NULL, clusters_E=NULL,
                     code_mz=1, code_dzs=2, code_dzo=3, code_female=0, code_male=1,
                     control_age=T, control_sex=T, ACE=F, extraTries=100, intervals=F)
mxCompare(fitADE, IP1)
list_models[['IP1']] = IP1

# IP2: 3-common-A D-constrained ------------------------------------------------
# remove shared D components
VD0 = labLower('VX', length(vars))

IP2 = mxModel(IP1, name='IP2')
IP2 = omxSetParameters(IP2, labels=VD0, free=F, values=0)
IP2 = mxTryHard(IP2, extraTries=100, intervals=F)

mxCompare(fitAE, IP2)
list_models[['IP2']] = IP2

# IP3: excluding A3 (scientific creativity) ------------------------------------
IP3 = twin_ipm_multi(data_wide, name='IP3', vars=vars,
                     clusters_A=list_clusters[['f1f2']], clusters_X=NULL, clusters_E=NULL,
                     code_mz=1, code_dzs=2, code_dzo=3, code_female=0, code_male=1,
                     control_age=T, control_sex=T, ACE=F, extraTries=100)
## constrain D components
IP3 = mxModel(IP3, name='IP3')
IP3 = omxSetParameters(IP3, labels=VD0, free=F, values=0)
IP3 = mxTryHard(IP3, extraTries=100, intervals=F)

mxCompare(fitADE, IP3)
list_models[['IP3']] = IP3


# organize results #############################################################
comp_to_ADE = mxCompare(fitADE, list_models)

comp_to_IP1 = as.data.frame(mxCompare(IP1, list(IP2)))
comp_to_IP2 = as.data.frame(mxCompare(IP2, list(IP3)))
comp_to_prev = rbind(comp_to_IP1, comp_to_IP2)

# write out the results ########################################################
dir_out = 'results/twin_modeling/multivariate_modeling/'
write.csv(comp_to_ADE, paste0(dir_out, 'compare_ADE_IPs.csv'))
write.csv(comp_to_prev, paste0(dir_out, 'compare_IPs.csv'))
write.csv(params_IP1, paste0(dir_out, 'params_IP1.csv'))
write.csv(params_IP2, paste0(dir_out, 'params_IP2.csv'))
write.csv(params_IP3, paste0(dir_out, 'params_IP3.csv'))
