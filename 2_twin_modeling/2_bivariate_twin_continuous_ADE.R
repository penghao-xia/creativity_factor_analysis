#Author: Penghao Xia
#Date: 2024-09-12
#Last time adapted: 2025-11-20

################################################################################
#This script is to run bivariate modeling on DT, ART, SCI, OC, Openness sub-dimensions
################################################################################

# prepare workspace ############################################################
rm(list=ls())
.libPaths('renv/library/macos/R-4.4/aarch64-apple-darwin20')

Sys.setenv(OMP_NUM_THREADS=parallel::detectCores()) #before library(OpenMx)
library('OpenMx')
mxOption(key='Number of Threads', value=parallel::detectCores()) # enable parallel computation

source('miFunctions.R') # functions for twin modeling writted by Hermine Maes
source('twin_model_functions_bi.R') # functions for univariate twin modeling
source('twin_model_toolbox.R') # other basic functions for twin modeling

# read and prepare data ########################################################
path_long = 'data/study_3_2025_creativity_measures/data_long.csv'
path_wide = 'data/study_3_2025_creativity_measures/data_wide.csv'
path_pcor = 'results/cor_cre_pearson.csv'
data_long = read.csv(path_long, header=T)
data_wide = read.csv(path_wide, header=T)
pcor= read.csv(path_pcor, header=T)

# function to check the significance of covariates #############################
# define the function to check the significance in the table of model comparison
extract_sig = function(table, model, col_compare, col_p, p_bar=0.01) {
  p = table[table[, col_compare] == model, col_p]
  p = p[!is.na(p)] # drop NA values
  
  sig = F
  if (p < 0.01) {sig = T}
  
  return(sig)
}

# bivariate saturated modeling #################################################
## skip pairs with r < 0.1
pairs_skip = list()
pairs_low_r = pcor[pcor[, 'r'] < 0.1, c('x', 'y')]
for (i in seq(nrow(pairs_low_r))) {
  x_i = pairs_low_r[i, 'x']
  y_i = pairs_low_r[i, 'y']
  pairs_skip = append(pairs_skip, list(c(x_i, y_i)))
}
## rename variable names in pairs_skip
pairs_skip
pairs_skip[[1]] = c('Open_imagin', 'occu_cre_ave')
pairs_skip[[2]] = c('Open_imagin', 'DT')

names_var = c('Open_aes', 'Open_intel', 'Open_imagin', 'ART', 'SCI', 'occu_cre_ave', 'DT')
list_sat_models = c()
list_bi_models  = c()

for (i in seq(length(names_var))) { # loop over the vars in names_var
  x = names_var[i]
  
  for (j in seq(length(names_var))) { # loop over the vars  after x in names_var
    if (i >= j) {next}
    y = names_var[j]
    
    # skip the pairs in pairs_skip
    skip_ij = any(lapply(pairs_skip, function(pair) ((x %in% pair) & (y %in% pair))))
    if (skip_ij) {next}
    
    cat('\nAnalyzing', x, '-', y, '...\n')
    
    # run bivariate saturated model
    sat_model = twin_sat_bi(data_wide, x, y, code_mz=1, code_dzs=2, code_dzo=3,
                            code_female=0, code_male=1, cov_var_age='age1')
    
    name_sat_model = paste('sat', x, y, sep='_')
    assign(name_sat_model, sat_model) # store the saturated model
    list_sat_models = c(list_sat_models, name_sat_model)
  }
}

# check the saturated models ###################################################
# do check warnings(), to make sure no "Mx status RED"
# check the significance of covariates' effects
list_no_age = c()
list_no_sex = c()

for (modeling in list_sat_models) {
  age_sig = extract_sig(get(modeling)$comp_table, model='oneCOVca', col_compare='comparison', col_p='p')
  sex_sig = extract_sig(get(modeling)$comp_table, model='eqMsex', col_compare='comparison', col_p='p')
  
  if (!age_sig) {list_no_age=c(list_no_age, modeling)}
  if (!sex_sig) {list_no_sex=c(list_no_sex, modeling)}
}

# check the cross-twin-cross-trait correlations
twin_cor = data.frame()
twin_cor_m = data.frame()
twin_cor_f = data.frame()

for (sat_model in list_sat_models) {
  best_model_x = get(sat_model)$best_model
  cor_mzm = best_model_x$MZm.corMZm$result[1, 4]
  cor_dzm = best_model_x$DZm.corDZm$result[1, 4]
  cor_mzf = best_model_x$MZf.corMZf$result[1, 4]
  cor_dzf = best_model_x$DZf.corDZf$result[1, 4]
  
  twin_cor[sat_model, c('rMZ', 'rDZ')] = get(sat_model)$cor_list
  twin_cor_m[sat_model, c('rMZ', 'rDZ')] = c(cor_mzm, cor_dzm)
  twin_cor_f[sat_model, c('rMZ', 'rDZ')] = c(cor_mzf, cor_dzf)
}

twin_cor[, 'rMZ-2rDZ'] = twin_cor[, 'rMZ'] - 2*twin_cor[, 'rDZ']
twin_cor_m[, 'rMZ-2rDZ'] = twin_cor_m[, 'rMZ'] - 2*twin_cor_m[, 'rDZ']
twin_cor_f[, 'rMZ-2rDZ'] = twin_cor_f[, 'rMZ'] - 2*twin_cor_f[, 'rDZ']

# check which pairs need full sex limitation model
list_issue = c()
for (modeling in list_sat_models) {
  comp_table = get(modeling)$comp_table
  p_e_quanti = comp_table[comp_table[, 'comparison'] == 'E_quanti', 'p']
  p_e_quali  = comp_table[comp_table[, 'comparison'] == 'E_quali', 'p']
  p_e_quanti = p_e_quanti[!is.na(p_e_quanti)]
  p_e_quali  = p_e_quali[!is.na(p_e_quali)]
  
  if ((p_e_quanti <= 0.01) | (p_e_quali <= 0.01)) {list_issue = c(list_issue, modeling)}
}

# write out the estimated cross-twin-cross-trait correlations
dir_out = 'results/twin_modeling/bivariate_modeling_ADE/'
write.csv(twin_cor, paste0(dir_out, 'sat_model_ctct_cor.csv'))
write.csv(twin_cor_m, paste0(dir_out, 'sat_model_ctct_cor_male.csv'))

# run bivariate ACE/ADE model ##################################################
list_bi_models  = c()
for (i in seq(length(names_var))) { # loop over the vars in names_var
  x = names_var[i]
  
  for (j in seq(length(names_var))) { # loop over the vars  after x in names_var
    y = names_var[j]
    
    # get the bivariate saturated model
    name_sat_model = paste('sat', x, y, sep='_')
    if (!name_sat_model %in% list_sat_models) {next} # only for pairs with saturated model
    cat('\nAnalyzing', x, '-', y, '...\n')
    sat_model = get(name_sat_model)
    
    # check if the model has already been run
    name_bi_model  = paste('bi', x, y, sep='_')
    if (name_bi_model %in% list_bi_models) {next}
    
    cov_var_sex = 'sex'
    cov_var_age = 'age1'
    
    if (name_sat_model %in% list_no_sex) {
      cov_var_sex = NA
      cat('No sex in', x, '-', y, '...\n')
    }
    if (name_sat_model %in% list_no_age) {
      cov_var_age = NA
      cat('No age in', x, '-', y, '...\n')
    }
    
    # run bivariate ADE model
    bi_model = twin_model_bi(data_wide, x, y, cor_list=sat_model$cor_list,
                             code_mz=1, code_dzs=2, code_dzo=3,
                             cov_var_age=cov_var_age, cov_var_sex=cov_var_sex,
                             force_model='ADE', lbound=0, ubound=NA,
                             tryHard=F, intervals=T)
    
    assign(name_bi_model, bi_model) # store the bivariate ACE/ADE model
    list_bi_models = c(list_bi_models, name_bi_model)
  }
}

# organize results #############################################################
# remember to check warnings(), to make sure no "Mx status RED"

# table for saturated model comparisons
table_sat_models = data.frame()
# table for ACE/ADE model comparisons
table_bi_models = data.frame()
# table for bivariate modeling details
table_results = data.frame()
table_results_fullv = data.frame()
table_results_fulls = data.frame()
table_rp_full = data.frame()

## column names in the table
# ### variables
# table_results[seq(length(list_bi_models)), c('x', 'y')] = NA
# ### full sex limitation model
# table_results[, 'full_sex_need'] = F
# ### covariates
# table_results[, c('no_age', 'no_sex')] = NA

for (i in seq(length(names_var))) { # loop over the vars in names_var
  x = names_var[i]
  for (j in seq(length(names_var))) {
    y = names_var[j]
    
    # get the bivariate saturated model
    name_sat_model = paste('sat', x, y, sep='_')
    name_bi_model  = paste('bi', x, y, sep='_')
    if (!name_sat_model %in% list_sat_models) {next} # only for pairs with saturated model
    
    sat_model = get(name_sat_model)
    bi_model  = get(name_bi_model)
    
    # tables for model comparisons
    table_compare_sat = as.data.frame(sat_model$comp_table)
    table_compare_bi  = as.data.frame(bi_model$table_list)
    ## drop unnecessary columns c('chisq', 'SBchisq')
    cols_extra = c('chisq', 'SBchisq')
    table_compare_sat[, cols_extra] = NULL
    table_compare_bi[, cols_extra]  = NULL
    ## add columns c('x', 'y')
    table_compare_sat[, 'x'] = x
    table_compare_sat[, 'y'] = y
    table_compare_bi[, 'x']  = x
    table_compare_bi[, 'y']  = y
    ## move columns c('x', 'y') to the beginning
    cols_other = names(table_compare_sat)[!names(table_compare_sat) %in% c('x', 'y')]
    table_compare_sat = table_compare_sat[, c('x', 'y', cols_other)]
    table_compare_bi  = table_compare_bi[, c('x', 'y', cols_other)]
    ## add table_compare_sat and _bi to table_sat_models and table_bi_models
    table_sat_models = rbind(table_sat_models, table_compare_sat)
    table_bi_models  = rbind(table_bi_models, table_compare_bi)
    
    # extract results from the best model
    result_sv_i = bi_model$table_sv
    result_cor_i = bi_model$table_corr
    
    table_result_i = rbind(result_sv_i, result_cor_i)
    table_result_i['note'] = NULL
    
    table_result_i[, 'x'] = x
    table_result_i[, 'y'] = y
    table_result_i[, 'component'] = row.names(table_result_i)
    
    # extract results from the full model
    model_full_i = bi_model$models$fitADE
    component_names = c('VA11', 'VA21', 'VA22', 'VD11', 'VD21', 'VD22', 'VE11', 'VE21', 'VE22')
    ADE = T
    if (is.null(model_full_i)) { # if ACE model
      model_full_i = bi_model$models$fitACE
      component_names[component_names %in% c('VD11', 'VD21', 'VD22')] = c('VC11', 'VC21', 'VC22')
      ADE = F
    }
    ## unstandardized variances
    result_fullv_i = as.data.frame(summary(model_full_i)$parameters)
    result_fullv_i = result_fullv_i[result_fullv_i[, 'name'] %in% c('VA11', 'VA21', 'VA22',
                                                                    'VX11', 'VX21', 'VX22',
                                                                    'VE11', 'VE21', 'VE22'), ]
    ## standardized variances
    result_fulls_i = summary(model_full_i)$CI
    result_fulls_i = result_fulls_i[grepl('SV', rownames(result_fulls_i)), ]
    labels_S = c(paste0(('SA'), c(11, 21, 12, 22)),
                 paste0(('SD'), c(11, 21, 12, 22)),
                 paste0(('SE'), c(11, 21, 12, 22)))
    if (!ADE) { # if ACE model
      labels_S = c(paste0(('SA'), c(11, 21, 12, 22)),
                   paste0(('SC'), c(11, 21, 12, 22)),
                   paste0(('SE'), c(11, 21, 12, 22)))
    }
    rownames(result_fulls_i) = labels_S
    
    ### drop duplicated S_21 and extra column
    result_fulls_i = result_fulls_i[!grepl('21', rownames(result_fulls_i)), ]
    result_fulls_i[, 'note'] = NULL
    ## add variable names
    result_fulls_i[, 'x'] = x
    result_fulls_i[, 'y'] = y
    result_fulls_i[, 'name'] = rownames(result_fulls_i)
    table_results_fulls = rbind(table_results_fulls, result_fulls_i)
    
    result_cv_i = as.data.frame(summary(model_full_i)$CI)
    result_cv_i = result_cv_i[26, ]
    
    result_fullv_i = result_fullv_i[, c('name', 'Estimate', 'Std.Error')]
    result_fullv_i[, 'name_new'] = component_names
    result_fullv_i[, 'x'] = x
    result_fullv_i[, 'y'] = y
    result_cv_i[, 'x'] = x
    result_cv_i[, 'y'] = y
    
    table_results_fullv = rbind(table_results_fullv, result_fullv_i)
    table_rp_full = rbind(table_rp_full, result_cv_i)
    # find models needing full sex limitation models
    if (name_sat_model %in% list_issue) {
      table_result_i[, 'full_sex_need'] = T
    } else {
      table_result_i[, 'full_sex_need'] = F
    }
    
    # extract results from the saturated models (which covariates were considered)
    sig_age = sat_model$comp_table[sat_model$comp_table[, 'comparison'] == 'oneCOVca', 'p']
    sig_sex = sat_model$comp_table[sat_model$comp_table[, 'comparison'] == 'eqMsex', 'p']
    sig_age = sig_age[!is.na(sig_age)]
    sig_sex = sig_sex[!is.na(sig_sex)]
    sig_age = sig_age < 0.01
    sig_sex = sig_sex < 0.01
    
    table_result_i[, 'no_age'] = !sig_age
    table_result_i[, 'no_sex'] = !sig_sex
    
    table_results = rbind(table_results, table_result_i)
  }
}


# output the result of bivariate modeling ######################################
dir_out = 'results/twin_modeling/bivariate_modeling_ADE/'
write.csv(table_results_fullv, paste0(dir_out, 'bi_model_results_full_var.csv'), row.names=F)
write.csv(table_results_fulls, paste0(dir_out, 'bi_model_results_full_svar.csv'), row.names=F)
write.csv(table_rp_full, paste0(dir_out, 'bi_model_rp_full.csv'), row.names=F)
write.csv(table_results, paste0(dir_out, 'bi_model_results.csv'), row.names=F)
write.csv(table_sat_models, paste0(dir_out, 'sat_model_comparison.csv'), row.names=F)
write.csv(table_bi_models, paste0(dir_out, 'bi_model_comparison.csv'), row.names=F)
