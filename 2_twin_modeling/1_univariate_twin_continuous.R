#Author: Penghao Xia
#Date: 2024-07-24
#Last time adapted: 2025-09-08

################################################################################
#This script is to run saturated and ACE/ADE twin modeling on ART, SCI, DT, OC, and Openness (with sub-dimensions)
#1. univariate
#2. prepare the data for following up bivariate analyses
################################################################################

# prepare workspace ############################################################
rm(list=ls())
.libPaths('renv/library/macos/R-4.4/aarch64-apple-darwin20')
Sys.setenv(OMP_NUM_THREADS=parallel::detectCores()) # use all cores for computation, before library(OpenMx)

path_out_long = 'data/study_3_2025_creativity_measures/data_long.csv'
path_out_wide = 'data/study_3_2025_creativity_measures/data_wide.csv'

library(OpenMx)
mxOption(key='Number of Threads', value=parallel::detectCores()) # enable parallel computation

source('miFunctions.R') # functions for twin modeling writted by Hermine Maes
source('twin_model_functions_uni.R') # functions for univariate twin modeling
source('twin_model_toolbox.R') # other basic functions for twin modeling

# define the function to check the significance in the table of model comparison
extract_sig = function(table, model, col_compare, col_p, p_bar=0.01) {
  p = table[table[, col_compare] == model, col_p]
  p = p[!is.na(p)] # drop NA values
  
  sig = F
  if (p < 0.01) {sig = T}
  
  return(sig)
}

# define the function to to extract parameters and CIs from a univariate model and its nested models
extract_uni_results = function(models) {
  table_params = data.frame()
  table_stcovs = data.frame()
  i = 0
  for (model in models) {
    i = i+1
    name_model = names(models)[i]
    sum_model  = summary(model)
    
    params_model = as.data.frame(sum_model$parameters)
    stcovs_model = as.data.frame(sum_model$CI)
    
    if (nrow(params_model) != 0) {params_model[, 'model'] = name_model}
    if (nrow(stcovs_model) != 0) {stcovs_model[, 'model'] = name_model}
    
    table_params = rbind(table_params, params_model)
    table_stcovs = rbind(table_stcovs, stcovs_model)
  }
  return(list(table_params=table_params, table_stcovs=table_stcovs))
}


# read and prepare data ########################################################
path_all = 'data/study_3_2025_creativity_measures/study_3_2025_creativity_measures_QCed.csv'
data_all = read.csv(path_all, header=T)

# select columns to be used
cols_id  = c('twinnr', 'pairnr', 'tvab', 'zyg')
cols_cov = c('age', 'sex')
cols_var = c('Open', 'Open_aes', 'Open_intel', 'Open_imagin',
             'ART', 'SCI', 'DT', 'occu_cre_ave',
             'cre_narrow_max', 'cre_non_art_max')
data_all = data_all[, c(cols_id, cols_cov, cols_var)]

# shuffle tvab (the twib order)
data_all = shuffle_tvab(data_all, 'pairnr', 'twinnr', 'tvab', 'zyg', dzo=4, seed=14)


# 1. univariate saturated modeling #############################################
cols_x = c('DT', 'ART', 'SCI', 'occu_cre_ave',
           'Open', 'Open_aes', 'Open_intel', 'Open_imagin')
# initiate the arrays and tables to store results
list_data = c()
list_sat_model  = c()
list_acde_model = c()

list_no_age = c()
list_no_sex = c()

twin_cor = data.frame()

# fit univariate models
for (var in cols_x) {
  # prepare data for modeling
  cat('\nProcessing data for', var, '...\n')
  twin_cor_var   = data.frame()
  
  data_twin = prepareTwinData(data_all, 'pairnr', col_iid='tvab_new', 'zyg', 'sex', var,
                              1, 2, 4, code_sex=c(2, 1), cols_other=c('twinnr', 'age'),
                              cols_same=c('zyg', 'age'))
  ## track the created data
  name_data = paste0('twin_', var)
  assign(name_data, data_twin)
  list_data = c(list_data, name_data)
  
  # run univariate saturated model
  cat('\nRunning saturated model for', var, '...\n')
  uni_sat_model = twin_sat_uni(data_twin$data_wide, 'x', code_mz=1, code_dzs=2, code_dzo=3,
                               code_female=0, code_male=1, cov_var_age='age1')
  
  ## extract the estimated twin-correlations
  twin_cor_var[1, c('rMZ', 'rDZ')] = uni_sat_model$cor_list
  twin_cor = rbind(twin_cor, twin_cor_var)
  
  ## track the saturated models
  name_model = paste0('sat_', var)
  assign(name_model, uni_sat_model)
  list_sat_model = c(list_sat_model, name_model)
  
  cov_var_age = 'age1'
  cov_var_sex = 'sex'
  
  sig_age = extract_sig(uni_sat_model$comp_table, model='oneCOVca', 'comparison', 'p')
  sig_sex = extract_sig(uni_sat_model$comp_table, model='eqMsex', 'comparison', 'p')
  
  if (!sig_age) {
    cov_var_age = NA
    list_no_age = c(list_no_age, name_model)
  }
  
  # seems like all vars need sex to be controlled for, but not always for age
  if (!sig_age) { # if age is not significant in the saturated model
    cov_var_age = NA # then without including age as a covariate in the ACE/ADE model
    list_no_age = c(list_no_sex, name_model)
  }
  
  # run univariate ACE or ADE model
  cat('\nRunning ACE/ADE model for', var, '...\n')
  uni_acde_model = twin_model_uni(data_twin$data_wide, var='x',
                                  code_mz=1, code_dzs=2, code_dzo=3,
                                  cov_var_age=cov_var_age,
                                  cov_var_sex=cov_var_sex,
                                  uni_sat_model$cor_list)
  
  ## track the ACE/ADE models
  name_acde_model = paste0('acde_', var)
  assign(name_acde_model, uni_acde_model)
  list_acde_model = c(list_acde_model, name_acde_model)
}

# check modeling results #######################################################
# remember to check warnings(), to make sure no "Mx status RED"

# check the names of created data and univariate models
list_data
list_sat_model
list_acde_model

# check cross-twin correlations
rownames(twin_cor) = cols_x
twin_cor[, 'rMZ-2rDZ'] = twin_cor[, 'rMZ'] - 2*twin_cor[, 'rDZ']

## check if the correlations are similar in males
### the reported twin correlations were extracted from the females
twin_cor_m = data.frame()

for (x in cols_x) {
  best_model_x = get(sprintf('sat_%s', x))$best_model
  cor_mzm = best_model_x$MZm.corMZm$result[1, 2]
  cor_dzm = best_model_x$DZm.corDZm$result[1, 2]
  twin_cor_m[x, c('rMZ', 'rDZ')] = c(cor_mzm, cor_dzm)
}

twin_cor_m[, 'rMZ-2rDZ'] = twin_cor_m[, 'rMZ'] - 2*twin_cor_m[, 'rDZ']
twin_cor_m

# check the models without controlling for age
list_no_age

# check the models without the need to control for sex
list_no_sex

# organize results #############################################################
## saturated models
list_vars = cols_x
compair_sat = data.frame()
compair_uni = data.frame()

for (var in list_vars) {
  name_sat = paste('sat', var, sep='_')
  name_uni = paste('acde', var, sep='_')
  
  # organize saturated models
  if (name_sat %in% list_sat_model) {
    table_sat = as.data.frame(get(name_sat)$comp_table)
    table_sat[, 'x']   = var
    table_sat[, 'rMZ'] = get(name_sat)$cor_list[1]
    table_sat[, 'rDZ'] = get(name_sat)$cor_list[2]
    
    table_sat[, c('chisq', 'SBchisq')] = NULL
    compair_sat = rbind(compair_sat, table_sat)
  }
  
  # oragnize univariate models
  if (name_uni %in% list_acde_model) {
    table_uni = as.data.frame(get(name_uni)$table_list)
    table_uni[, 'x'] = var
    table_uni[, c('chisq', 'SBchisq')] = NULL
    compair_uni = rbind(compair_uni, table_uni)
  }
}

## univariate model results #####
params_uni = data.frame()
stcovs_uni = data.frame()

for (var in cols_var) {
  print(var)
  name_uni = paste('acde', var, sep='_')
  
  if (name_uni %in% list_acde_model) {
    models_uni = get(name_uni)$single_fits
    
    params_model = extract_uni_results(models_uni)$table_params
    stcovs_model = extract_uni_results(models_uni)$table_stcovs
    params_model[, 'x'] = var
    stcovs_model[, 'x'] = var
    
    params_uni = rbind(params_uni, params_model)
    stcovs_uni = rbind(stcovs_uni, stcovs_model)
  }
}

# 3. prepare data for the bivariate saturated modeling #########################
# merge QCed data of all phenotypes
data_QC_long = data.frame() # initiate the data frame for combining data sets

for (name in list_data) {
  data_long_name = get(name)$data_long
  # change x into the name of the phenotype
  names(data_long_name)[names(data_long_name) == 'x'] = gsub('twin_', '', name)
  
  if (nrow(data_QC_long) == 0) {
    data_QC_long = data_long_name
  } else {
    data_QC_long = merge_qc_long_data(data_QC_long, data_long_name, col_unique_id='twinnr')
  }
  rm(list=c('data_long_name')) # free cache
}

data_QC_wide = reshape(data_QC_long, idvar='fid', timevar='iid', sep='',
                       direction='wide')

# output #######################################################################
## write out the univariate modeling results
dir_out = 'results/twin_modeling/univariate_modeling/'
write.csv(compair_sat, paste0(dir_out, 'compair_sat.csv'), row.names=F)
write.csv(compair_uni, paste0(dir_out, 'compair_uni.csv'), row.names=F)

write.csv(params_uni, paste0(dir_out, 'params_uni.csv'), row.names=F)
write.csv(stcovs_uni, paste0(dir_out, 'stcovs_uni.csv'), row.names=F)

write.csv(twin_cor, paste0(dir_out, 'cor_cross_twin.csv'))
write.csv(twin_cor_m, paste0(dir_out, 'cor_cross_twin_male.csv'))

## write out the data for the downstream bivariate modeling
write.csv(data_QC_long, path_out_long, row.names=F)
write.csv(data_QC_wide, path_out_wide, row.names=F)