#Author: Penghao Xia
#Twin Modeling Function based on script from: Sophie Perizonius (sophoe.perizonius@ae.mpg.de)
#Twin Modeling Function was originally from Hermine Maes
#Date: 2024-02-05
#Last time adapted: 2024-12-01

# univariate and bivariate modeling codes here are not used anymore!

# 1. functions for model construction ##########################################
# extend the algebra expression for covariates
extend_algebra_expression = function(expre_before, list_pairs) {
  length_terms = length(list_pairs)
  
  expre_pair = ''
  for (i in seq(length_terms)) {
    # combined each pair of beta-data
    beta_i = list_pairs[[i]][1]
    data_i = list_pairs[[i]][2]
    pair_i = paste0(beta_i, '%*%', data_i)
    
    # concatenate pairs
    if (i == 1) {
      expre_pair = pair_i
    } else {
      expre_pair = paste0(expre_pair, ', ', pair_i)
    }
  }
  
  # add expre_pair in 'cbind()'
  expre_pair = sprintf(' + cbind(%s)', expre_pair)
  expre = paste0(expre_before, expre_pair)
  
  return(expre)
}

# prepare Twin Data
# the function to prepare the data for twin modeling
prepareTwinData = function(data, col_fid, col_iid, col_zyg, col_sex, col_x,
                           zyg_mz, zyg_dzs, zyg_dzo, code_sex=c(0, 1), cols_other=c(), 
                           cols_same=c(), force_same=c()) {
  
  cols_reserved = c('fid', 'iid', 'zyg', 'sex', 'x') # colnames to be used/reserved by the function
  cols_mand_old = c(col_fid, col_iid, col_zyg, col_sex, col_x) # mandatory variables
  issue_info    = list()                # to store the rows to be dropped
  
  data_long = data[, c(cols_mand_old, cols_other)]
  ##############################################################################
  # Procedures
  # 0. check coding and recode
  # 0.1 rename colnames
  # 0.2 remove individuals missing: fid, iid, zyg, sex, or x
  # 0.3 recode zygosity
  # 0.4 check coding for iid and sex (if the number of variants is not 2)
  # 0.5 recode female as 0, male as 1
  # 1. remove duplicates (based on fid, iid)
  # 2. check cols_same coherence
  # 2.1 select families with complete twins, and change to wide format
  # for dzo twins, put females as twin1
  # 3. check sex coherence  (for dzo indicates opposite sex)
  # 4. prepare data_long, data_wide, mzfData, dzfData, mzmData, dzmData, dzoData
  ##############################################################################
  
  # 0. check coding and recode #################################################
  # 0.1 rename colnames
  
  names(data_long) = c(cols_reserved, cols_other)
  cat('\n', nrow(data_long), ' samples enterted data cleaning.\n', sep='')
  
  # 0.2 remove individuals missing: fid, iid, zyg, sex, or x
  rows_miss_mand = !complete.cases(data_long[, cols_reserved])
  
  if (sum(rows_miss_mand) > 0) {
    cat('\nNumber of NAs in mandatory columns:\n')
    print(apply(is.na(data_long[, cols_reserved]), 2, sum))
    
    issue_info = c(issue_info, list(data_miss_mand = data_long[rows_miss_mand, ]))
    data_long  = data_long[!rows_miss_mand, ]
    
    cat(sum(rows_miss_mand), ' rows missing mandatory variables have been excludeed from data_long.\n',
        nrow(data_long), ' rows left.\n',
        'Rows missing IDs, sex, or x are stored in "$issue_info$data_miss_mand"\n',
        sep='')
  }
  
  # 0.3 recode zygosity
  data_long[, 'zyg1'] = NA # initialize the column to store the recoded zygosity
  
  for (zyg_i in seq(3)) { # loop over (mz, dzs, and dzo)
    zyg_values = list(zyg_mz, zyg_dzs, zyg_dzo)[[zyg_i]]
    # find rows belong to the zyg group in focus
    con_zyg = data_long[, 'zyg'] %in% zyg_values
    con_zyg[is.na(con_zyg)] = F # ignore rows missing zyg (unncessary, but just in case)
    
    # recode zygosity
    data_long[con_zyg, 'zyg1'] = zyg_i
  }
  
  ## replace the original zyg column with zyg1
  data_long[, 'zyg']  = data_long[, 'zyg1']
  data_long[, 'zyg1'] = NULL # drop the extra column
  
  cat('\nZygosity has been recoded as : 1 (MZ), 2 (DZS), 3 (DZO); unknown zygosity will be denoted as 0.\n',
      sum(is.na(data_long[, 'zyg'])), ' individuals with unknown zygosity.\n', sep='')
  
  # 0.4 check coding for iid and sex (they are supposed be binary)
  if (length(unique(data_long[, 'iid'])) != 2) {stop('The number of IID types is not 2.')}
  
  sex_values = unique(data_long[, 'sex'])
  if (length(sex_values) != 2) {stop('The number of Sex types is not 2.')}
  
  # 0.5 make sure the coding is: 0 for female, 1 for male
  if (any(code_sex != c(0, 1))) {
    code_female = code_sex[1]
    code_male   = code_sex[2]
    data_long[, 'sex_backup'] = data_long[, 'sex']
    data_long[data_long[, 'sex_backup'] == code_female, 'sex'] = 0
    data_long[data_long[, 'sex_backup'] == code_male, 'sex'] = 1
    
    data_long[, 'sex_backup'] = NULL
    
    cat('\nSex has been recoded as : 0 (female), 1 (male).\n')
  } else { # if user didn't change code_sex, check if the sex coding should be changed
    if (any(!sex_values %in% c(0, 1))) {
      stop('Please specify the c(code_female, code_male) in code_sex!')
    }
  }
  
  # 1. check duplicated IDs ####################################################
  cat('\nchecking duplicated IDs ...\n')
  rows_dup_id = duplicated(data_long[, c('fid', 'iid')])
  if (sum(rows_dup_id) > 0) {stop(sum(rows_dup_id), 'duplicated fid & iid should be dropped.')}
  
  ## 2.1 in DZO pairs, set iid as 1 for female twins and 2 for male twins
  # separate twin families and singleton families
  member_count = table(data_long[, 'fid'])
  fam_sing     = names(member_count[member_count == 1])
  fam_twin     = names(member_count[member_count == 2])
  
  # for dzo twins, set iid for females as 1, males as 2
  fam_dzo = data_long[, 'zyg'] == 3
  fam_dzo[is.na(fam_dzo)] = F
  
  data_long[fam_dzo & data_long[, 'sex'] == 0, 'iid'] = 1 # NAs in sex has already been removed at Step 1
  data_long[fam_dzo & data_long[, 'sex'] == 1, 'iid'] = 2
  cat('\n In DZO twin-pairs, iid has been recoded: 1 for female, 2 for males.\n')
  
  # 2. check the coherence of variables within twin pairs ######################
  cat('\nchecking within-pair coherence ...\n')
  
  # change twin data from long to wide format 
  data_long_sing = data_long[data_long[, 'fid'] %in% fam_sing, ]
  data_long_twin = data_long[data_long[, 'fid'] %in% fam_twin, ]
  data_wide_twin = reshape(data_long_twin,
                           direction='wide', idvar='fid', timevar='iid', sep='')
  
  
  # check the coherence of zyg and cols_same ###################################
  data_wide_diff = NULL
  
  # automatically include zyg into cols_same
  if (any(c(col_zyg, col_sex) %in% cols_same)) { # the user included col_zyg and col_sex in cols_same
    cols_same = cols_same[!cols_same %in% c(col_zyg, col_sex)] # drop col_zyg and col_sex
  }
  cols_same = c('zyg', cols_same) # add 'zyg' (new name for the zygosity column), sex will be consider later
  
  for (var in cols_same) {
    rows_var1_na = is.na(data_wide_twin[, paste0(var, 1)])
    rows_var2_na = is.na(data_wide_twin[, paste0(var, 2)])
    
    # families with only var1 missing
    rows_var1_na_only = rows_var1_na & !rows_var2_na
    # families with only var2 missing
    rows_var2_na_only = rows_var2_na & !rows_var1_na
    
    # families with different but non-missing var1 and var2
    ## families with different var1 and var2
    rows_diff_var = data_wide_twin[, paste0(var, 1)] != data_wide_twin[, paste0(var, 2)]
    rows_diff_var[is.na(rows_diff_var)] = F # ignore rows missing var in focus
    
    if (sum(rows_diff_var)+sum(rows_var1_na_only)+sum(rows_var2_na_only) > 0) {
      # add issue data to data_wide_diff
      if (is.null(data_wide_diff)) { # for the first var found to have different values
        data_wide_diff = data_wide_twin[rows_var1_na_only|rows_var2_na_only|rows_diff_var, ]
      } else { # if this is not the first var found to have different values
        data_wide_diff = rbind(data_wide_diff, data_wide_twin[rows_diff_var, ])
      }
      
      # force var2 == var1, or remove those families
      if (var %in% force_same) {
        # assign var2 to var1, if only var1 is missing
        if (sum(rows_var1_na_only) > 0) {
          data_wide_twin[rows_var1_na_only, paste0(var, 1)] = data_wide_twin[rows_var1_na_only, paste0(var, 2)]
          cat('\n', sum(rows_var1_na_only), ' missing ', var, ' in twin1 have been forced as twin2 values.\n',
              sep='')
        }

        # assign var1 to var2, if only var2 is missing
        if (sum(rows_var2_na_only) > 0) {
          data_wide_twin[rows_var2_na_only, paste0(var, 2)] = data_wide_twin[rows_var2_na_only, paste0(var, 1)]
          cat('\n', sum(rows_var2_na_only), ' missing ', var, ' in twin2 have been forced as twin1 values.\n',
              sep='')
        }
        
        # for non-missing but different var1 and var2, force var2 to be the same as var1
        if (sum(rows_diff_var) > 0) {
          data_wide_twin[rows_diff_var, paste0(var, 2)] = data_wide_twin[rows_diff_var, paste0(var, 1)]
          cat('\n', sum(rows_diff_var), ' pairs of unmatched non-NA ', var, ' have been forced as twin1 values.\n',
              sep='')
        }
        
      } else {
        data_wide_twin = data_wide_twin[!(rows_var1_na_only|rows_var2_na_only|rows_diff_var), ]
        cat('\n', sum(rows_diff_var)+sum(rows_var1_na_only)+sum(rows_var2_na_only),
            ' families with unmatched ', var, ' have been excludeed.\n',
            sep='')
      }
    }
  }
  
  if (!is.null(data_wide_diff)) {
    issue_info = c(issue_info, list(data_wide_diff = data_wide_diff))
    warning('\nFamilies with unmatched zyg and cols_same are stored in "$issue_info$data_wide_diff"\n')
  }
  
  # code missing zyg as 0
  data_wide_twin[is.na(data_wide_twin['zyg1']), 'zyg1'] = 0
  data_wide_twin[is.na(data_wide_twin['zyg2']), 'zyg2'] = 0
  data_long_sing[is.na(data_long_sing['zyg']), 'zyg']   = 0
  
  # 3. check the coherence of sex ##############################################
  cat('\nchecking within-pair sex coherence ...\n')
  ## (families with unmatched zyg have been removed, no need to check zyg2)
  zyg_diff_sex = data_wide_twin[, 'zyg1'] == 3
  zyg_same_sex = data_wide_twin[, 'zyg1'] %in% c(1, 2)
  
  ## for dzo, find pairs without different sexes (i.e., with the same sex)
  ## (sex_coding defined in 0.3 as unique(data_long[, 'sex']))
  rows_issue_sex = zyg_diff_sex & (rowSums(data_wide_twin[ c('sex1', 'sex2')])) != 1 # 0+1 = 1
  ## for mz and dzs, find pairs with different sexes
  rows_issue_sex = rows_issue_sex | (zyg_same_sex & (data_wide_twin[, 'sex1'] != data_wide_twin[, 'sex2']))
  
  if (sum(rows_issue_sex) > 0) {
    issue_info = c(issue_info, list(data_wide_sex_unmatch = data_wide_twin[rows_issue_sex, ]))
    data_wide_twin = data_wide_twin[!rows_issue_sex, ]
    
    cat('\n', sum(rows_issue_sex), ' families with sex-pair does not match zygosity haven been excluded.\n',
        'Families with issue sex are stored in "$issue_info$data_wide_sex_unmatch"\n',
        sep='')
  }
  
  # 5. prepare data to return ##################################################
  cat('\npreparing data ...\n')
  # data_wide_twin back to long format
  cols_twin = c('zyg', 'sex', 'x', cols_other) # colnames in the long format
  var_pair = NULL # var names in the wide format
  for (var in cols_twin) {var_pair = c(var_pair, list(paste0(var, seq(2))))}
  data_long_twin = reshape(data_wide_twin,
                           direction = 'long', varying = var_pair, v.names = cols_twin,
                           idvar = 'fid', timevar = 'iid', times = c(1, 2), sep = '')
  
  # combine data_long_sing and data_long_twin into data_long again
  if (nrow(data_long_sing) == 0) {
    data_long_twin['twin'] = 1 # indicating this is one twin from a complete twin family
    data_long = data_long_twin
  } else {
    data_long_sing['twin'] = 0 # indicating this is not one twin from a complete twin family
    data_long_twin['twin'] = 1
    data_long = rbind(data_long_twin, data_long_sing)
  }
  
  #order individuals based on fid and iid
  cat('\nsorting data on fid and iid ...\n')
  data_long = data_long[order(data_long[, 'fid'], data_long[, 'iid']), ]
  
  cat('\n', nrow(data_long), ' rows left after comparing zyg, sex, and cols_same within twin pairs.\n',
      sep='')
  
  # generate wide-format data
  cat('\npreparding wide-format data ...\n')
  data_wide = reshape(data_long, direction='wide', idvar='fid', timevar='iid', sep='')
  
  data_long_twin = data_long[data_long[, 'twin'] == 1, ]
  data_wide_twin = reshape(data_long_twin, direction='wide', idvar='fid', timevar='iid', sep='')
  
  mzfData = data_wide_twin[data_wide_twin[, 'zyg1'] == 1 & data_wide_twin[, 'sex1'] == 0, ]
  mzmData = data_wide_twin[data_wide_twin[, 'zyg1'] == 1 & data_wide_twin[, 'sex1'] == 1, ]
  dzfData = data_wide_twin[data_wide_twin[, 'zyg1'] == 2 & data_wide_twin[, 'sex1'] == 0, ]
  dzmData = data_wide_twin[data_wide_twin[, 'zyg1'] == 2 & data_wide_twin[, 'sex1'] == 1, ]
  dzoData = data_wide_twin[data_wide_twin[, 'zyg1'] == 3, ]
  
  # remove Column twin
  cat('\nselecting mzData and dzData ...\n')
  data_long[, 'twin'] = NULL
  
  data_wide[, c('twin1', 'twin2')] = NULL
  mzfData[, c('twin1', 'twin2')] = NULL
  mzmData[, c('twin1', 'twin2')] = NULL
  dzfData[, c('twin1', 'twin2')] = NULL
  dzmData[, c('twin1', 'twin2')] = NULL
  dzoData[, c('twin1', 'twin2')] = NULL
  
  cat('\n$data_long, $data_wide, $mzfData, $mzmData, $dzfData, $dzmData, $dzoData are ready for Further analysis.\n')
  return(list(data_long = data_long, data_wide = data_wide,
              mzfData = mzfData, mzmData = mzmData, dzfData = dzfData, dzmData = dzmData,
              dzoData = dzoData, issue_info=issue_info))
}

# the function to shuffle tvab
shuffle_tvab = function(data, fid, iid, tvab, zyg, dzo, seed=NA) {
  if (!is.na(seed)) {set.seed(seed)}
  tvab_new = paste0(tvab, '_new')
  
  ## keep iid for DZO twins unchanged
  data_dzo = data[data[, zyg] == dzo, ]
  data     = data[data[, zyg] != dzo, ]
  
  ## shuffle tvab for complete families
  ### this will not affect families with only one member
  data[, tvab_new] = ave(data[, tvab], data[, fid], FUN=function(x) sample(x))
  
  ## randomly exchange 1 and 2 for tavb in incomplete families
  fam_sing  = names(table(data[, fid])[table(data[, fid]) == 1])
  data_sing = data[data[, fid] %in% fam_sing, ]
  tvab1 = data_sing[data_sing[, tvab] == 1, iid]
  tvab2 = data_sing[data_sing[, tvab] == 2, iid]
  
  tvab1_to2 = sample(tvab1, length(tvab1)%/%2)
  tvab2_to1 = sample(tvab2, length(tvab1)%/%2)
  
  data[data[, iid] %in% tvab1_to2, tvab_new] = 2
  data[data[, iid] %in% tvab2_to1, tvab_new] = 1
  
  ## re-add data_dzo to data
  data_dzo[, tvab_new] = data_dzo[, tvab]
  data = rbind(data, data_dzo)
  
  return(data)
}

# the function to combine prepared long-format data of two phenotypes for bivariate modeling
merge_qc_long_data = function(data_x, data_y, col_unique_id) {
  # sanity check
  ## any colnames ending with "_x" or "_y"
  issue_cols = c(grepl('_x$|_y$', names(data_x)), grepl('_x$|_y$', names(data_y)))
  if (any(issue_cols)) {
    stop('Make sure no colnames ending with "_x" or "_y"')
  }
  
  ## any missing unique_id
  col_unique_id = c(col_unique_id)
  if (length(col_unique_id) == 1) {
    rows_missing_id_x = is.na(data_x[, col_unique_id])
    rows_missing_id_y = is.na(data_y[, col_unique_id])
  } else if (length(col_unique_id) > 1) {
    rows_missing_id_x = apply(is.na(data_x[, col_unique_id]), 1, any)
    rows_missing_id_y = apply(is.na(data_y[, col_unique_id]), 1, any)
  }
  ### remove rows missing unique_id
  if (any(rows_missing_id_x)) {
    data_x = data_x[!rows_missing_id_x, ]
    cat(sum(rows_missing_id_x), 'rows missing unique_id have been removed from data_x.')
  }
  if (any(rows_missing_id_y)) {
    data_y = data_y[!rows_missing_id_y, ]
    cat(sum(rows_missing_id_y), 'rows missing unique_id have been removed from data_y.')
  }
  
  # merge data_x and data_y
  data_merged = merge(data_x, data_y, by=col_unique_id, suffixes=c('_x', '_y'))
  
  # check the merged data
  ## check duplicated unique_id
  rows_dup_id = duplicated(data_merged[, col_unique_id])
  if (sum(rows_dup_id) != 0) {
    warning(sum(rows_dup_id), 'duplicates of uniuqe_id exist in the merged data!')
  }
  
  ## check the coherence of the shared columns and merge shared columns
  cols_x = names(data_merged)[grep('_x$', names(data_merged))]
  cols_y = names(data_merged)[grep('_y$', names(data_merged))]
  cols_share = intersect(gsub('_x$', '', cols_x), gsub('_y$', '', cols_y))
  
  for (col in cols_share) {
    col_x = paste0(col, '_x')
    col_y = paste0(col, '_y')
    
    # if any rows with col_x != col_y
    rows_diff = data_merged[, col_x] != data_merged[, col_y]
    rows_diff[is.na(rows_diff)] = F # assign FALSE to rows with any missing values
    
    # stop, if any col_x != col_y
    if (any(rows_diff)) {
      stop(sum(rows_diff), 'rows with col_x != col_y in merging for variable:', col)
    }
    
    # merge col_x and col_y into col: assign col_y values to missing col_x
    rows_na_x = is.na(data_merged[, col_x])
    data_merged[rows_na_x, col_x] = data_merged[rows_na_x, col_y]
    
    ## remove col_y and rename col_x as col
    data_merged[, col_y] = NULL
    names(data_merged)[names(data_merged) == col_x] = col
  }
  return(data_merged)
}

# uniSATModel ##################################################################
# based on Sophie Perizonius' script (adapted from Hermine Maes' script)
# model_saturated = function(data_wide, col_x, col_y=NA, cov_var_age=NA, cov_other=NA, extraTries=20,
#                            start_ref='all', start_mean_adjust=-0.1, start_var_adjust=-0.1,
#                            sep='', verbose=F) {
#   
#   # adapted from Sophie Perizonius' script
#   # function usage: tests twin assumptions incl. sex differences
#   # variables:
#   #           data_wide = your twin data (NOTE: here make sure no na values in your covariate in twin_data)
#   #           col_x = your exposure variable, type: string (e.g. 'Primals')
#   #           col_y = your outcome variable, type: string (e.g. 'WellBeing')
#   #           cov_var_age = the colname for age (as a covariate), type: string (e.g. here 'age')
#   #           qcovs: quantitative covariates (other than age)
#   #           extraTries = the number for extra tries for mxTryHard
#   #           start_ref = the way to get the baseline for statring values: 'all' to use the mean/var in the total population
#   #                                                                        'min_zyg' to use the minimum mean/var across zyg+sex groups
#   #           start_mean_adjust = the value for adjusting the baseline to get the starting mean value (baseline_mean + start_mean_adjust)
#   #           start_var_adjust = the value for adjusting the baseline to get the starting variance value (baseline_var + start_var_adjust)
#   # returns:  a list of comparison table and the CTCT correlations estimated by the best fitting model
#   
#   x = paste(col_x, c(1, 2), sep=sep)
#   if (!is.na(col_y)) {
#     y = paste(col_y, c(1, 2), sep=sep)
#   }
#   
#   vars    = c(col_x, col_y)[!is.na(c(col_x, col_y))] # list of variables names
#   nv      = length(vars)                             # number of variables
#   ntv     = nv*2                                     # number of total variables
#   selVars = paste(vars, c(rep(1, nv), rep(2, nv)), sep=sep)
#   
#   # get long-format data for starting value (if start_ref=='all')
#   if (start_ref=='all') {
#     data_long = reshape(data_wide[, c('fid', selVars)], direction='long',
#                         idvar='fid', varying=selVars, v.names=vars)
#   }
#   
#   # check families with twins having different zyg values
#   num_diff_zyg = sum(na.exclude(data_wide)$zyg1 != na.exclude(data_wide)$zyg2)
#   if (num_diff_zyg > 0) {
#     stop(num_diff_zyg, ' families with twins having different zyg values!.\n')
#   }
#   
#   # Select Covariates for Analysis
#   covVars = c()
#   
#   ## age
#   if (!is.na(cov_var_age)) {
#     # change colname to 'age' for cov_var_age
#     names(data_wide)[names(data_wide) == cov_var_age] = 'age'
#     cov_var_age = 'age'
#     
#     covVars = c(covVars, 'age')
#   }
#   ## another cov
#   if (!is.na(cov_other)) {
#     covVars = c(covVars, paste(cov_other, c(1, 2), sep=sep))
#   }
#   
#   # Select Data for Analysis based on the zygosity groups
#   mzData  = subset(data_wide, zyg1 == 1 | zyg2 == 1, c(selVars, covVars))
#   dzData  = subset(data_wide, zyg1 == 2 | zyg1 == 3 | zyg2 == 2 | zyg2 == 3, c(selVars, covVars))
#   dzsData = subset(data_wide, zyg1 == 2 | zyg2 == 2, c(selVars, covVars))
#   dzoData = subset(data_wide, zyg1 == 3 | zyg2 == 3, c(selVars, covVars))
#   
#   mzfData = subset(data_wide, (zyg1 == 1 & sex1 == 0) | (zyg2 == 1 & sex2 == 0), c(selVars, covVars))
#   mzmData = subset(data_wide, (zyg1 == 1 & sex1 == 1) | (zyg2 == 1 & sex2 == 1), c(selVars, covVars))
#   dzfData = subset(data_wide, (zyg1 == 2 & sex1 == 0) | (zyg2 == 2 & sex2 == 0), c(selVars, covVars))
#   dzmData = subset(data_wide, (zyg1 == 2 & sex1 == 1) | (zyg2 == 2 & sex2 == 1), c(selVars, covVars))
#   
#   # Generate Descriptive Statistics, for the means and (co)variances. This might already give an indication for sex differences
#   m1 = round(colMeans(mzfData[, selVars], na.rm=TRUE), 4)
#   m2 = round(colMeans(dzfData[, selVars], na.rm=TRUE), 4)
#   m3 = round(colMeans(mzmData[, selVars], na.rm=TRUE), 4)
#   m4 = round(colMeans(dzmData[, selVars], na.rm=TRUE), 4)
#   m5 = round(colMeans(dzoData[, selVars], na.rm=TRUE), 4)
#   min_mean_x = min(m1, m2, m3, m4, m5)
#   
#   if (!is.na(col_y)) {
#     min_mean_x = min(m1[x], m2[x], m3[x], m4[x], m5[x])
#     min_mean_y = min(m1[y], m2[y], m3[y], m4[y], m5[y])
#   }
#   
#   c1 = round(cov(mzfData[, selVars], use="complete"), 4)
#   c2 = round(cov(dzfData[, selVars], use="complete"), 4)
#   c3 = round(cov(mzmData[, selVars], use="complete"), 4)
#   c4 = round(cov(dzmData[, selVars], use="complete"), 4)
#   c5 = round(cov(dzoData[, selVars], use="complete"), 4)
#   min_var_x = min(diag(c1), diag(c2), diag(c3), diag(c4), diag(c5))
#   
#   if (!is.na(col_y)) {
#     min_var_x = min(diag(c1)[x], diag(c2)[x], diag(c3)[x], diag(c4)[x], diag(c5)[x])
#     min_var_y = min(diag(c1)[y], diag(c2)[y], diag(c3)[y], diag(c4)[y], diag(c5)[y])
#   }
#   
#   # Set Starting Values
#   if (start_ref == 'min_zyg') {
#     svMe = min_mean_x + start_mean_adjust # start value for means
#     svVa = min_var_x + start_var_adjust   # start value for variances
#     if (!is.na(col_y)) {
#       svMe = c(svMe, min_mean_y+start_mean_adjust)
#       svVa = c(svVa, min_var_y+start_var_adjust)
#       
#       # starting values alter for cov equation (sex differences)
#       svCTCTMz  = min(c1[x[1], y[2]], c1[x[2], y[1]],
#                       c3[x[1], y[2]], c3[x[2], y[1]])
#       svCTCTDz  = min(c2[x[1], y[2]], c2[x[2], y[1]],
#                       c4[x[1], y[2]], c4[x[2], y[1]])
#       svCTCTDzo = min(c2[x[1], y[2]], c2[x[2], y[1]],
#                       c4[x[1], y[2]], c4[x[2], y[1]],
#                       c5[x[1], y[2]], c5[x[2], y[1]])
#     }
#   } else if (start_ref == 'all') {
#     svMe = mean(data_long[, col_x], na.rm=T) + start_mean_adjust # start value for means
#     svVa = var(data_long[, col_x], na.rm=T) + start_var_adjust   # start value for variances
#     if (!is.na(col_y)) {
#       svMe = c(svMe, mean(data_long[, col_y], na.rm=T) + start_mean_adjust)
#       svVa = c(svVa, var(data_long[, col_y], na.rm=T) + start_var_adjust)
#       
#       # starting values alter for cov equation (sex differences)
#       svCTCTMz  = mean(c(cov(mzData[, c(x[1], y[2])], use='complete')[1, 2],
#                          cov(mzData[, c(x[2], y[1])], use='complete')[1, 2]))
#       svCTCTDz  = mean(c(cov(dzsData[, c(x[1], y[2])], use='complete')[1, 2],
#                          cov(dzsData[, c(x[2], y[1])], use='complete')[1, 2]))
#       svCTCTDzo = mean(c(cov(dzoData[, c(x[1], y[2])], use='complete')[1, 2],
#                          cov(dzoData[, c(x[2], y[1])], use='complete')[1, 2]))
#     }
#   }
#   
#   # Drop NAs from data sets
#   mzfData = mzfData[complete.cases(mzfData[, c(selVars, covVars)]), ]
#   mzmData = mzmData[complete.cases(mzmData[, c(selVars, covVars)]), ]
#   dzfData = dzfData[complete.cases(dzfData[, c(selVars, covVars)]), ]
#   dzmData = dzmData[complete.cases(dzmData[, c(selVars, covVars)]), ]
#   dzoData = dzoData[complete.cases(dzoData[, c(selVars, covVars)]), ]
#   
#   # Create Labels
#   #Means, per group, per zygosity and overall mean
#   labMeMZf = labVars("meanMZf", selVars)
#   labMeDZf = labVars("meanDZf", selVars)
#   labMeMZm = labVars("meanMZm", selVars)
#   labMeDZm = labVars("meanDZm", selVars)
#   labMeDZo = labVars("meanDZo", selVars)
#   
#   labMeMZ  = labVars("meanMZ", selVars)
#   labMeDZ  = labVars("meanDZ", selVars)
#   
#   labMeZ   = labVars("meanZ", selVars)
#   
#   #labels for variance
#   labVaMZf = labDiag("covMZf",ntv)
#   labVaDZf = labDiag("covDZf",ntv)
#   labVaMZm = labDiag("covMZm",ntv)
#   labVaDZm = labDiag("covDZm",ntv)
#   labVaDZo = labDiag("covDZo",ntv)
#   
#   labVaMZ = labDiag("covMZ",ntv)
#   labVaDZ = labDiag("covDZ",ntv)
#   labVaZ  = labDiag("covZ",ntv)
#   
#   #lables for covariance
#   labCvMZf = labLower("covMZf", ntv)
#   labCvDZf = labLower("covDZf", ntv)
#   labCvMZm = labLower("covMZm", ntv)
#   labCvDZm = labLower("covDZm", ntv)
#   labCvDZo = labLower("covDZo",ntv)
#   
#   labCvMZ = labLower("covMZ",ntv)
#   labCvDZ = labLower("covDZ",ntv)
#   labCvZ  = labLower("covZ",ntv)
#   
#   if (!is.na(col_y)) {
#     labCvMZf[4] = labCvMZf[6] = "covMZfCTCT"
#     labCvDZf[4] = labCvDZf[6] = "covDZfCTCT"
#     labCvMZm[4] = labCvMZm[6] = "covMZmCTCT"
#     labCvDZm[4] = labCvDZm[6] = "covDZmCTCT"
#     labCvDZo[4] = labCvDZo[6] = "covDZoCTCT"
#     labCvMZ[4]  = labCvMZ[6]  = "covMZCTCT"
#     labCvDZ[4]  = labCvDZ[6]  = "covDZCTCT"
#     labCvZ[4]   = labCvZ[6]   = "covZCTCT"
#   }
#   
#   # remove families with missing covs
#   mzData  = mzData[complete.cases(mzData[, covVars]), ]
#   dzsData = dzsData[complete.cases(dzsData[, covVars]), ]
#   dzoData = dzoData[complete.cases(dzoData[, covVars]), ]
#   
#   mzfData = mzfData[complete.cases(mzfData[, covVars]), ]
#   mzmData = mzmData[complete.cases(mzmData[, covVars]), ]
#   dzfData = dzfData[complete.cases(dzfData[, covVars]), ]
#   dzmData = dzmData[complete.cases(dzmData[, covVars]), ]
#   
#   
#   # ----------------------------------------------------------------------------------------------------------------------
#   # PREPARE MODEL
#   # Create Algebra for expected Mean Matrices
#   meanMZf = mxMatrix(type="Full", nrow=1, ncol=ntv, free=TRUE, values=svMe, labels=labMeMZf, name="meanMZf")
#   meanDZf = mxMatrix(type="Full", nrow=1, ncol=ntv, free=TRUE, values=svMe, labels=labMeDZf, name="meanDZf")
#   meanMZm = mxMatrix(type="Full", nrow=1, ncol=ntv, free=TRUE, values=svMe, labels=labMeMZm, name="meanMZm")
#   meanDZm = mxMatrix(type="Full", nrow=1, ncol=ntv, free=TRUE, values=svMe, labels=labMeDZm, name="meanDZm")
#   meanDZo = mxMatrix(type="Full", nrow=1, ncol=ntv, free=TRUE, values=svMe, labels=labMeDZo, name="meanDZo")
#   
#   # Matrices for covariates
#   ## age
#   if (!is.na(cov_var_age)) {
#     # Add covariate age
#     defAge  = mxMatrix(type="Full", nrow=1, ncol=1, free=FALSE, labels=c("data.age"), name="age")
#     pathBf1 = mxMatrix(type="Full", nrow=1, ncol=1, free=TRUE, values= .01, label="bf11", name="bf1")
#     pathBm1 = mxMatrix(type="Full", nrow=1, ncol=1, free=TRUE, values= .01, label="bm11", name="bm1")
#     
#     if (!is.na(col_y)) {
#       pathBf2 = mxMatrix(type="Full", nrow=1, ncol=1, free=TRUE, values= .01, label="bf22", name="bf2")
#       pathBm2 = mxMatrix(type="Full", nrow=1, ncol=1, free=TRUE, values= .01, label="bm22", name="bm2")
#     }
#   }
#   ## another covariate
#   if (!is.na(cov_other)) {
#     label_def1 = paste0('data.', cov_other, 1)
#     name_def1  = paste0(cov_other, 1)
#     label_def2 = paste0('data.', cov_other, 2)
#     name_def2  = paste0(cov_other, 2)
#     
#     label_bf1 = paste0('bf1_', cov_other, 1)
#     name_bf1  = paste0('bf1_', cov_other)
#     label_bm1 = paste0('bm1_', cov_other, 1)
#     name_bm1  = paste0('bm1_', cov_other)
#     
#     ## only used for bi-variate modeling
#     label_bf2 = paste0('bf2_', cov_other, 2)
#     name_bf2  = paste0('bf2_', cov_other)
#     label_bm2 = paste0('bm2_', cov_other, 2)
#     name_bm2  = paste0('bm2_', cov_other)
#     
#     # Add covariate age
#     defCov1 = mxMatrix(type="Full", nrow=1, ncol=1, free=FALSE,
#                        labels=c(label_def1), name=name_def1)
#     defCov2 = mxMatrix(type="Full", nrow=1, ncol=1, free=FALSE,
#                        labels=c(label_def2), name=name_def2)
#     pathBf1_cov = mxMatrix(type="Full", nrow=1, ncol=1, free=TRUE, values= .01,
#                            label=label_bf1, name=name_bf1)
#     pathBm1_cov = mxMatrix(type="Full", nrow=1, ncol=1, free=TRUE, values= .01,
#                            label=label_bm1, name=name_bm1)
#     
#     if (!is.na(col_y)) {
#       pathBf2_cov = mxMatrix(type="Full", nrow=1, ncol=1, free=TRUE, values= .01,
#                              label=label_bf2, name=name_bf2)
#       pathBm2_cov = mxMatrix(type="Full", nrow=1, ncol=1, free=TRUE, values= .01,
#                              label=label_bm2, name=name_bm2)
#     }
#   }
#   
#   # Algebra for covariates
#   ## univariate
#   if (is.na(col_y)) { # univariate
#     if (!is.na(cov_var_age)) {
#       expre_MZf = 'meanMZf + cbind(bf1%*%age, bf1%*%age)'
#       expre_DZf = 'meanDZf + cbind(bf1%*%age, bf1%*%age)'
#       expre_MZm = 'meanMZm + cbind(bm1%*%age, bm1%*%age)'
#       expre_DZm = 'meanDZm + cbind(bm1%*%age, bm1%*%age)'
#       expre_DZo = 'meanDZo + cbind(bf1%*%age, bm1%*%age)'
#       
#       if (is.na(cov_other)) { # only covariate 'age'
#         expMeanMZf = mxAlgebraFromString(expre_MZf, name="expMeanMZf")
#         expMeanDZf = mxAlgebraFromString(expre_DZf, name="expMeanDZf")
#         expMeanMZm = mxAlgebraFromString(expre_MZm, name="expMeanMZm")
#         expMeanDZm = mxAlgebraFromString(expre_DZm, name="expMeanDZm")
#         expMeanDZo = mxAlgebraFromString(expre_DZo, name="expMeanDZo")
#       } else { # both age and another covariate
#         expre_MZf = extend_algebra_expression(expre_MZf,
#                                               list(c(name_bf1, name_def1), c(name_bf1, name_def2)))
#         expre_DZf = extend_algebra_expression(expre_DZf,
#                                               list(c(name_bf1, name_def1), c(name_bf1, name_def2)))
#         expre_MZm = extend_algebra_expression(expre_MZm,
#                                               list(c(name_bm1, name_def1), c(name_bm1, name_def2)))
#         expre_DZm = extend_algebra_expression(expre_DZm,
#                                               list(c(name_bm1, name_def1), c(name_bm1, name_def2)))
#         expre_DZo = extend_algebra_expression(expre_DZo,
#                                               list(c(name_bf1, name_def1), c(name_bm1, name_def2)))
#         
#         expMeanMZf = mxAlgebraFromString(expre_MZf, name="expMeanMZf")
#         expMeanDZf = mxAlgebraFromString(expre_DZf, name="expMeanDZf")
#         expMeanMZm = mxAlgebraFromString(expre_MZm, name="expMeanMZm")
#         expMeanDZm = mxAlgebraFromString(expre_DZm, name="expMeanDZm")
#         expMeanDZo = mxAlgebraFromString(expre_DZo, name="expMeanDZo")
#       }
#     } else if (!is.na(cov_other)) { # only non-age covariate
#       expre_MZf = extend_algebra_expression('meanMZf',
#                                             list(c(name_bf1, name_def1), c(name_bf1, name_def2)))
#       expre_DZf = extend_algebra_expression('meanDZf',
#                                             list(c(name_bf1, name_def1), c(name_bf1, name_def2)))
#       expre_MZm = extend_algebra_expression('meanMZm',
#                                             list(c(name_bm1, name_def1), c(name_bm1, name_def2)))
#       expre_DZm = extend_algebra_expression('meanDZm',
#                                             list(c(name_bm1, name_def1), c(name_bm1, name_def2)))
#       expre_DZo = extend_algebra_expression('meanDZo',
#                                             list(c(name_bf1, name_def1), c(name_bm1, name_def2)))
#       
#       expMeanMZf = mxAlgebraFromString(expre_MZf, name="expMeanMZf")
#       expMeanDZf = mxAlgebraFromString(expre_DZf, name="expMeanDZf")
#       expMeanMZm = mxAlgebraFromString(expre_MZm, name="expMeanMZm")
#       expMeanDZm = mxAlgebraFromString(expre_DZm, name="expMeanDZm")
#       expMeanDZo = mxAlgebraFromString(expre_DZo, name="expMeanDZo")
#     }
#   } else { # bivariate
#     if (!is.na(cov_var_age)) {
#       expre_MZf = 'meanMZf + cbind(bf1%*%age, bf2%*%age, bf1%*%age, bf2%*%age)'
#       expre_DZf = 'meanDZf + cbind(bf1%*%age, bf2%*%age, bf1%*%age, bf2%*%age)'
#       expre_MZm = 'meanMZm + cbind(bm1%*%age, bm2%*%age, bm1%*%age, bm2%*%age)'
#       expre_DZm = 'meanDZm + cbind(bm1%*%age, bm2%*%age, bm1%*%age, bm2%*%age)'
#       expre_DZo = 'meanDZo + cbind(bf1%*%age, bf2%*%age, bm1%*%age, bm2%*%age)'
#       
#       if (is.na(cov_other)) { # only covariate 'age'
#         expMeanMZf = mxAlgebraFromString(expre_MZf, name="expMeanMZf")
#         expMeanDZf = mxAlgebraFromString(expre_DZf, name="expMeanDZf")
#         expMeanMZm = mxAlgebraFromString(expre_MZm, name="expMeanMZm")
#         expMeanDZm = mxAlgebraFromString(expre_DZm, name="expMeanDZm")
#         expMeanDZo = mxAlgebraFromString(expre_DZo, name="expMeanDZo")
#         
#       } else { # both age and another covariate
#         expre_MZf = extend_algebra_expression(expre_MZf,
#                                               list(c(name_bf1, name_def1), c(name_bf2, name_def1),
#                                                    c(name_bf1, name_def2), c(name_bf2, name_def2)))
#         expre_DZf = extend_algebra_expression(expre_DZf,
#                                               list(c(name_bf1, name_def1), c(name_bf2, name_def1),
#                                                    c(name_bf1, name_def2), c(name_bf2, name_def2)))
#         expre_MZm = extend_algebra_expression(expre_MZm,
#                                               list(c(name_bm1, name_def1), c(name_bm2, name_def1),
#                                                    c(name_bm1, name_def2), c(name_bm2, name_def2)))
#         expre_DZm = extend_algebra_expression(expre_DZm,
#                                               list(c(name_bm1, name_def1), c(name_bm2, name_def1),
#                                                    c(name_bm1, name_def2), c(name_bm2, name_def2)))
#         expre_DZo = extend_algebra_expression(expre_DZo,
#                                               list(c(name_bf1, name_def1), c(name_bm2, name_def1),
#                                                    c(name_bf1, name_def2), c(name_bm2, name_def2)))
#         
#         expMeanMZf = mxAlgebraFromString(expre_MZf, name="expMeanMZf")
#         expMeanDZf = mxAlgebraFromString(expre_DZf, name="expMeanDZf")
#         expMeanMZm = mxAlgebraFromString(expre_MZm, name="expMeanMZm")
#         expMeanDZm = mxAlgebraFromString(expre_DZm, name="expMeanDZm")
#         expMeanDZo = mxAlgebraFromString(expre_DZo, name="expMeanDZo")
#       }
#     } else if (!is.na(cov_other)) { # only non-age covariate
#       expre_MZf = extend_algebra_expression('meanMZf',
#                                             list(c(name_bf1, name_def1), c(name_bf2, name_def1),
#                                                  c(name_bf1, name_def2), c(name_bf2, name_def2)))
#       expre_DZf = extend_algebra_expression('meanDZf',
#                                             list(c(name_bf1, name_def1), c(name_bf2, name_def1),
#                                                  c(name_bf1, name_def2), c(name_bf2, name_def2)))
#       expre_MZm = extend_algebra_expression('meanMZm',
#                                             list(c(name_bm1, name_def1), c(name_bm2, name_def1),
#                                                  c(name_bm1, name_def2), c(name_bm2, name_def2)))
#       expre_DZm = extend_algebra_expression('meanDZm',
#                                             list(c(name_bm1, name_def1), c(name_bm2, name_def1),
#                                                  c(name_bm1, name_def2), c(name_bm2, name_def2)))
#       expre_DZo = extend_algebra_expression('meanDZm',
#                                             list(c(name_bf1, name_def1), c(name_bm2, name_def1),
#                                                  c(name_bf1, name_def2), c(name_bm2, name_def2)))
#       
#       expMeanMZf = mxAlgebraFromString(expre_MZf, name="expMeanMZf")
#       expMeanDZf = mxAlgebraFromString(expre_DZf, name="expMeanDZf")
#       expMeanMZm = mxAlgebraFromString(expre_MZm, name="expMeanMZm")
#       expMeanDZm = mxAlgebraFromString(expre_DZm, name="expMeanDZm")
#       expMeanDZo = mxAlgebraFromString(expre_DZo, name="expMeanDZo")
#     }
#   }
#   
#   # if (length(covVars) != 0) { # legacy
#   #  expMeanMZf = mxAlgebra(expression=meanMZf + cbind(bf1%*%age, bf1%*%age), name="expMeanMZf")
#   #  expMeanDZf = mxAlgebra(expression=meanDZf + cbind(bf1%*%age, bf1%*%age), name="expMeanDZf")
#   #  expMeanMZm = mxAlgebra(expression=meanMZm + cbind(bm1%*%age, bm1%*%age), name="expMeanMZm")
#   #  expMeanDZm = mxAlgebra(expression=meanDZm + cbind(bm1%*%age, bm1%*%age), name="expMeanDZm")
#   #  expMeanDZo = mxAlgebra(expression=meanDZo + cbind(bf1%*%age, bm1%*%age), name="expMeanDZo")
#   #  
#   #  if (!is.na(col_y)) {
#   # expMeanMZf = mxAlgebra(expression=meanMZf + cbind(bf1%*%age, bf2%*%age, bf1%*%age, bf2%*%age), name="expMeanMZf")
#   # expMeanDZf = mxAlgebra(expression=meanDZf + cbind(bf1%*%age, bf2%*%age, bf1%*%age, bf2%*%age), name="expMeanDZf")
#   # expMeanMZm = mxAlgebra(expression=meanMZm + cbind(bm1%*%age, bm2%*%age, bm1%*%age, bm2%*%age), name="expMeanMZm")
#   # expMeanDZm = mxAlgebra(expression=meanDZm + cbind(bm1%*%age, bm2%*%age, bm1%*%age, bm2%*%age), name="expMeanDZm")
#   # expMeanDZo = mxAlgebra(expression=meanDZo + cbind(bf1%*%age, bf2%*%age, bm1%*%age, bm2%*%age), name="expMeanDZo")
#   #  }
#   # }
#   
#   # Create Algebra for expected Variance/Covariance Matrices
#   covMZf = mxMatrix(type="Symm", nrow=ntv, ncol=ntv, free=TRUE, values=valDiag(svVa,ntv), 
#                     labels=labCvMZf, name="covMZf")
#   covDZf = mxMatrix(type="Symm", nrow=ntv, ncol=ntv, free=TRUE, values=valDiag(svVa,ntv), 
#                     labels=labCvDZf, name="covDZf")
#   covMZm = mxMatrix(type="Symm", nrow=ntv, ncol=ntv, free=TRUE, values=valDiag(svVa,ntv), 
#                     labels=labCvMZm, name="covMZm")
#   covDZm = mxMatrix(type="Symm", nrow=ntv, ncol=ntv, free=TRUE, values=valDiag(svVa,ntv),
#                     labels=labCvDZm, name="covDZm")
#   covDZo = mxMatrix(type="Symm", nrow=ntv, ncol=ntv, free=TRUE, values=valDiag(svVa,ntv),
#                     labels=labCvDZo, name="covDZo")
#   
#   # Create correlation matrices cov2cor
#   corMZf = mxAlgebra(cov2cor(covMZf), name="corMZf")
#   corDZf = mxAlgebra(cov2cor(covDZf), name="corDZf")
#   corMZm = mxAlgebra(cov2cor(covMZm), name="corMZm")
#   corDZm = mxAlgebra(cov2cor(covDZm), name="corDZm")
#   corDZo = mxAlgebra(cov2cor(covDZo), name="corDZo")
#   
#   # Create Data Objects for Multiple Groups
#   dataMZf = mxData(observed=mzfData, type="raw")
#   dataDZf = mxData(observed=dzfData, type="raw")
#   dataMZm = mxData(observed=mzmData, type="raw")
#   dataDZm = mxData(observed=dzmData, type="raw")
#   dataDZo = mxData(observed=dzoData, type="raw")
#   
#   # Create Expectation Objects for Multiple Groups
#   expMZf = mxExpectationNormal(covariance="covMZf", means="meanMZf", dimnames=selVars)
#   expDZf = mxExpectationNormal(covariance="covDZf", means="meanDZf", dimnames=selVars)
#   expMZm = mxExpectationNormal(covariance="covMZm", means="meanMZm", dimnames=selVars)
#   expDZm = mxExpectationNormal(covariance="covDZm", means="meanDZm", dimnames=selVars)
#   expDZo = mxExpectationNormal(covariance="covDZo", means="meanDZo", dimnames=selVars)
#   
#   if (length(covVars) != 0) {
#     expMZf = mxExpectationNormal(covariance="covMZf", means="expMeanMZf", dimnames=selVars)
#     expDZf = mxExpectationNormal(covariance="covDZf", means="expMeanDZf", dimnames=selVars)
#     expMZm = mxExpectationNormal(covariance="covMZm", means="expMeanMZm", dimnames=selVars)
#     expDZm = mxExpectationNormal(covariance="covDZm", means="expMeanDZm", dimnames=selVars)
#     expDZo = mxExpectationNormal(covariance="covDZo", means="expMeanDZo", dimnames=selVars)
#   }
#   
#   funML = mxFitFunctionML()
#   
#   # Create Model Objects for Multiple Groups
#   modelMZf = mxModel(meanMZf, covMZf, corMZf, dataMZf, expMZf, funML, name="MZf")
#   modelDZf = mxModel(meanDZf, covDZf, corDZf, dataDZf, expDZf, funML, name="DZf")
#   modelMZm = mxModel(meanMZm, covMZm, corMZm, dataMZm, expMZm, funML, name="MZm")
#   modelDZm = mxModel(meanDZm, covDZm, corDZm, dataDZm, expDZm, funML, name="DZm")
#   modelDZo = mxModel(meanDZo, covDZo, corDZo, dataDZo, expDZo, funML, name="DZo")
#   
#   if (length(covVars) != 0) {
#     if (!is.na(cov_var_age)) {
#       if (is.na(cov_other)) { # only the covariate of age
#         pars = list(pathBf1, pathBm1)
#         defs = list(defAge)
#         if (!is.na(col_y)) {pars = c(pars, pathBf2, pathBm2)}
#         
#       } else if (!is.na(cov_other)) { # not only age, but aother covariate
#         pars = list(pathBf1, pathBm1, pathBf1_cov, pathBm1_cov)
#         defs = list(defAge, defCov1, defCov2)
#         if (!is.na(col_y)) {pars = c(pars, pathBf2, pathBm2, pathBf2_cov, pathBm2_cov)}
#       }
#       
#     } else {
#       if (!is.na(cov_other)) { # only a non-age covariate
#         pars = list(pathBf1_cov, pathBm1_cov)
#         defs = list(defCov1, defCov2)
#         if (!is.na(col_y)) {pars = c(pars, pathBf2_cov, pathBm2_cov)}
#       }
#     }
#     
#     
#     modelMZf = mxModel(pars, defs, meanMZf, expMeanMZf, covMZf, corMZf, dataMZf, expMZf, funML, name="MZf")
#     modelDZf = mxModel(pars, defs, meanDZf, expMeanDZf, covDZf, corDZf, dataDZf, expDZf, funML, name="DZf")
#     modelMZm = mxModel(pars, defs, meanMZm, expMeanMZm, covMZm, corMZm, dataMZm, expMZm, funML, name="MZm")
#     modelDZm = mxModel(pars, defs, meanDZm, expMeanDZm, covDZm, corDZm, dataDZm, expDZm, funML, name="DZm")
#     modelDZo = mxModel(pars, defs, meanDZo, expMeanDZo, covDZo, corDZo, dataDZo, expDZo, funML, name="DZo")
#   }
#   
#   
#   multi = mxFitFunctionMultigroup(c("MZf", "DZf", "MZm", "DZm", "DZo"))
#   
#   # Create Confidence Interval Objects
#   ciMean = mxCI(c('MZf.meanMZf', 'DZf.meanDZf', 'MZm.meanMZm', 'DZm.meanDZm', 'DZo.meanDZo'))
#   if (length(covVars) != 0) {
#     ciMean = mxCI(c('MZf.expMeanMZf', 'DZf.expMeanDZf', 'MZm.expMeanMZm', 'DZm.expMeanDZm', 'DZo.expMeanDZo'))
#   }
#   
#   ciCov  = mxCI(c("MZf.covMZf", "MZm.covMZm", "DZf.covDZf", "DZm.covDZm", "DZo.covDZo"))
#   ciCor  = mxCI(c("MZf.corMZf", "MZm.corMZm", "DZf.corDZf", "DZm.corDZm", "DZo.corDZo"))
#   
#   # Build Saturated Model with Confidence Intervals
#   modelSAT = mxModel("twoSATc", modelMZf, modelDZf, modelMZm, modelDZm, modelDZo,
#                      multi, ciCor, ciMean,  ciCov)
#   if (length(covVars) != 0) {
#     modelSAT = mxModel("twoSATc", pars, modelMZf, modelDZf, modelMZm, modelDZm, modelDZo,
#                        multi, ciCor, ciMean,  ciCov)
#   }
#   
#   # ----------------------------------------------------------------------------
#   # RUN MODEL
#   # 0. Run Saturated Model
#   fitSAT = mxTryHard(modelSAT, intervals=F, extraTries=extraTries)
#   #(sumSAT <- summary( fitSAT ))
#   
#   #Print correlation matrices
#   fitSAT$output$algebras$MZf.corMZf
#   fitSAT$output$algebras$DZf.corDZf
#   fitSAT$output$algebras$MZm.corMZm
#   fitSAT$output$algebras$DZm.corDZm
#   fitSAT$output$algebras$DZo.corDZo
#   
#   #-----------------------------------------------------------------------------
#   cor_pars_models = c(fitSAT$MZf.corMZf$result[2,1], fitSAT$DZf.corDZf$result[2,1])
#   if (!is.na(col_y)) {cor_pars_models = c(fitSAT$MZf.corMZf$result[4,1], fitSAT$DZf.corDZf$result[4,1])}
#   best_model = fitSAT
#   sat_model  = fitSAT
#   
#   #Test assumptions
#   submodels = c()
#   ## 1. Test the significance of covariate (age)
#   if (!is.na(cov_var_age)) {
#     if (verbose) {print('Checking the significance of age effect...')}
#     
#     modelCOV = mxModel(fitSAT, name="oneCOVca")
#     
#     if (is.na(col_y)) {
#       modelCOV = omxSetParameters(modelCOV, label=c("bf11", "bm11"), free=FALSE, values=0)
#     } else if (!is.na(col_y)) {
#       modelCOV = omxSetParameters(modelCOV, label=c("bf11", "bm11", "bf22", "bm22"),
#                                   free=FALSE, values=0)
#     }
#     fitCOV = mxRun(modelCOV)
#     
#     submodels = c(submodels, fitCOV)
#     
#     # if (mxCompare(fitSAT, fitCOV)[2, 'p'] > 0.01) {
#     #   warning('No significant effect of age!')
#     # }
#   }
#   
#   
#   ### 1.1 Test the significance of another covariate
#   if (!is.na(cov_other)) {
#     if (verbose) {cat('Checking the significance of', cov_other, '...')}
#     
#     modelCOV_other = mxModel(fitSAT, name="oneCOVca_other")
#     
#     if (is.na(col_y)) {
#       modelCOV_other = omxSetParameters(modelCOV_other, label=c(label_bf1, label_bm1), free=FALSE, values=0)
#     } else if (!is.na(col_y)) {
#       modelCOV_other = omxSetParameters(modelCOV_other, label=c(label_bf1, label_bm1, label_bf2, label_bm2),
#                                         free=FALSE, values=0)
#     }
#     
#     fitCOV_other = mxRun(modelCOV_other)
#     submodels = c(submodels, fitCOV_other)
#   }
#   
#   ## Test means
#   #Labels
#   mMZf = 'mMZf_SAT'
#   mDZf = 'mDZf_SAT'
#   mMZm = 'mMZm_SAT'
#   mDZm = 'mDZm_SAT'
#   
#   if (!is.na(col_y)) {
#     mMZf = c(mMZf, 'mMZf_oth')
#     mDZf = c(mDZf, 'mDZf_oth')
#     mMZm = c(mMZm, 'mMZm_oth')
#     mDZm = c(mDZm, 'mDZm_oth')
#   }
#   
#   ## 2. Constrain expected Means to be equal across twin order
#   if (verbose) {print('Checking the equaivalence of means across twins...')}
#   
#   modelEMO = mxModel(fitSAT, name="eqMeansTwin")
#   modelEMO = omxSetParameters(modelEMO, label=labMeMZf, free=TRUE, values=svMe, newlabels= mMZf)
#   modelEMO = omxSetParameters(modelEMO, label=labMeDZf, free=TRUE, values=svMe, newlabels= mDZf)
#   modelEMO = omxSetParameters(modelEMO, label=labMeMZm, free=TRUE, values=svMe, newlabels= mMZm)
#   modelEMO = omxSetParameters(modelEMO, label=labMeDZm, free=TRUE, values=svMe, newlabels= mDZm)
#   
#   fitEMO = mxRun(modelEMO, intervals=F)
#   submodels = c(submodels, fitEMO)
#   if (mxCompare(fitSAT, fitEMO)[2, 'p'] >= 0.01) { # extract twin correlations
#     cor_pars_models = c(fitEMO$MZf.corMZf$result[2,1], fitEMO$DZf.corDZf$result[2,1])
#     if (!is.na(col_y)) {cor_pars_models = c(fitSAT$MZf.corMZf$result[4,1], fitSAT$DZf.corDZf$result[4,1])}
#     best_model = fitEMO
#   } else {if (verbose) {print('Significant difference in means across twins - modelEMO')}}
#   
#   
#   ## 3. Constrain expected Means and Variance to be equal across twin order
#   if (verbose) {print('Checking the equaivalence of variances across twins...')}
#   
#   vMZf = 'vMZf_SAT'
#   vDZf = 'vDZf_SAT'
#   vMZm = 'vMZm_SAT'
#   vDZm = 'vDZm_SAT'
#   
#   if (!is.na(col_y)) {
#     vMZf = c(vMZf, 'vMZf_oth')
#     vDZf = c(vDZf, 'vDZf_oth')
#     vMZm = c(vMZm, 'vMZm_oth')
#     vDZm = c(vDZm, 'vDZm_oth')
#   }
#   
#   modelEMVO = mxModel(fitEMO, name="eqVarsTwin")
#   modelEMVO = omxSetParameters(modelEMVO, label=labVaMZf, free=TRUE, values=svVa, newlabels=vMZf)
#   modelEMVO = omxSetParameters(modelEMVO, label=labVaDZf, free=TRUE, values=svVa, newlabels=vDZf)
#   modelEMVO = omxSetParameters(modelEMVO, label=labVaMZm, free=TRUE, values=svVa, newlabels=vMZm)
#   modelEMVO = omxSetParameters(modelEMVO, label=labVaDZm, free=TRUE, values=svVa, newlabels=vDZm)
#   
#   fitEMVO = mxRun(modelEMVO, intervals=F)
#   # fitEMVO = mxTryHard(modelEMVO, intervals=F, extraTries=extraTries)
#   submodels = c(submodels, fitEMVO)
#   if (mxCompare(fitSAT, fitEMVO)[2, 'p'] >= 0.01) { # extract twin correlations
#     cor_pars_models = c(fitEMVO$MZf.corMZf$result[2,1], fitEMVO$DZf.corDZf$result[2,1])
#     if (!is.na(col_y)) {cor_pars_models = c(fitSAT$MZf.corMZf$result[4,1], fitSAT$DZf.corDZf$result[4,1])}
#     best_model = fitEMVO
#   } else {if (verbose) {print('Significant difference in variance across twins - modelEMVO')}}
#   
#   ## 4. Constrain expected Means and var to be equal across MZS-DZS
#   if (verbose) {print('Checking the equaivalence of means/variance between MZS and DZS...')}
#   
#   mZf = 'mZf_SAT'
#   mZm = 'mZm_SAT'
#   vZf = 'vZf_SAT'
#   vZm = 'vZm_SAT'
#   
#   if (!is.na(col_y)) {
#     mZf = c(mZf, 'mZf_oth')
#     mZm = c(mZm, 'mZm_oth')
#     vZf = c(vZf, 'vZf_oth')
#     vZm = c(vZm, 'vZm_oth')
#   }
#   
#   modelEMZ = mxModel(fitEMVO, name="eqMZyg")
#   modelEMZ = omxSetParameters(modelEMZ, labels=mMZf, free=TRUE, values=svMe, newlabels=mZf)
#   modelEMZ = omxSetParameters(modelEMZ, labels=mDZf, free=TRUE, values=svMe, newlabels=mZf)
#   modelEMZ = omxSetParameters(modelEMZ, labels=mMZm, free=TRUE, values=svMe, newlabels=mZm)
#   modelEMZ = omxSetParameters(modelEMZ, labels=mDZm, free=TRUE, values=svMe, newlabels=mZm)
#   
#   modelEMZ = omxSetParameters(modelEMZ, labels=vMZf, free=TRUE, values=svVa, newlabels=vZf)
#   modelEMZ = omxSetParameters(modelEMZ, labels=vDZf, free=TRUE, values=svVa, newlabels=vZf)
#   modelEMZ = omxSetParameters(modelEMZ, labels=vMZm, free=TRUE, values=svVa, newlabels=vZm)
#   modelEMZ = omxSetParameters(modelEMZ, labels=vDZm, free=TRUE, values=svVa, newlabels=vZm)
#   
#   fitEMZ = mxRun(modelEMZ, intervals=F)
#   # fitEMZ = mxTryHard(modelEMZ, intervals=F)
#   submodels = c(submodels, fitEMZ)
#   if (mxCompare(fitSAT, fitEMZ)[2, 'p'] >= 0.01) { # extract twin correlations
#     cor_pars_models = c(fitEMZ$MZf.corMZf$result[2,1], fitEMZ$DZf.corDZf$result[2,1])
#     if (!is.na(col_y)) {cor_pars_models = c(fitSAT$MZf.corMZf$result[4,1], fitSAT$DZf.corDZf$result[4,1])}
#     best_model = fitEMZ
#   } else {if (verbose) {print('Significant difference in means/variance between MZS and DZS - fitEMZ')}}
#   
#   ## 5. Constrain expected Means and vars to be equal across SS/OS
#   if (verbose) {print('Checking the equaivalence of means/variances between twins from same sex and opposite sex pairs...')}
#   
#   modelEMVP = mxModel(fitEMZ, name="oneEMVPca")
#   
#   if (is.na(col_y)) {
#     # uni-variate
#     modelEMVP = omxSetParameters(modelEMVP, label=c("mZf_SAT", labMeDZo[1]), free=TRUE, values=svMe[1], newlabels='mZf_SAT')
#     modelEMVP = omxSetParameters(modelEMVP, label=c("vZf_SAT", "covDZo11"), free=TRUE, values=svVa[1], newlabels='vZf_SAT')
#     
#     modelEMVP = omxSetParameters( modelEMVP, label=c("mZm_SAT", labMeDZo[2]), free=TRUE, values=svMe[1], newlabels='mZm_SAT')
#     modelEMVP = omxSetParameters( modelEMVP, label=c("vZm_SAT", "covDZo22"), free=TRUE, values=svVa[1], newlabels='vZm_SAT')
#   } else if (!is.na(col_y)) {
#     # bi-variate
#     modelEMVP = omxSetParameters(modelEMVP, label=c("mZf_SAT", labMeDZo[1]), free=TRUE, values=svMe[1], newlabels='mZf_SAT')
#     modelEMVP = omxSetParameters(modelEMVP, label=c("mZf_oth", labMeDZo[2]), free=TRUE, values=svMe[2], newlabels='mZf_oth')
#     modelEMVP = omxSetParameters(modelEMVP, label=c("vZf_SAT", "covDZo11"), free=TRUE, values=svVa[1], newlabels='vZf_SAT')
#     modelEMVP = omxSetParameters(modelEMVP, label=c("vZf_oth", "covDZo22"), free=TRUE, values=svVa[2], newlabels='vZf_oth')
#     
#     modelEMVP = omxSetParameters(modelEMVP, label=c("mZm_SAT", labMeDZo[3]), free=TRUE, values=svMe[1], newlabels='mZm_SAT')
#     modelEMVP = omxSetParameters(modelEMVP, label=c("mZm_oth", labMeDZo[4]), free=TRUE, values=svMe[2], newlabels='mZm_oth')
#     modelEMVP = omxSetParameters(modelEMVP, label=c("vZm_SAT", "covDZo33"), free=TRUE, values=svVa[1], newlabels='vZm_SAT')
#     modelEMVP = omxSetParameters(modelEMVP, label=c("vZm_oth", "covDZo44"), free=TRUE, values=svVa[2], newlabels='vZm_oth')
#   }
#   
#   fitEMVP = mxRun(modelEMVP, intervals=F)
#   submodels = c(submodels, fitEMVP)
#   if (mxCompare(fitSAT, fitEMVP)[2, 'p'] >= 0.01) { # extract twin correlations
#     cor_pars_models = c(fitEMVP$MZf.corMZf$result[2,1], fitEMVP$DZf.corDZf$result[2,1])
#     if (!is.na(col_y)) {cor_pars_models = c(fitSAT$MZf.corMZf$result[4,1], fitSAT$DZf.corDZf$result[4,1])}
#     best_model = fitEMVP
#   } else {if (verbose) {print('Significant difference in means/variances between twins from same sex and opposite sex pairs - fitEMVP')}}
#   
#   ## 6. Constrain expected Means and vars to be equal across sex
#   if (verbose) {print('Checking the equaivalence of means and variances across sex...')}
#   
#   mZ = 'mZ_SAT'
#   vZ = 'vZ_SAT'
#   
#   if (!is.na(col_y)) {
#     mZ = c(mZ, 'mZ_oth')
#     vZ = c(vZ, 'vZ_oth')
#   }
#   
#   modelEMs = mxModel(fitEMVP, name="eqMsex")
#   modelEMs = omxSetParameters(modelEMs, labels=c("mZf_SAT", "mZm_SAT"), free=TRUE, values=svMe[1], newlabels='mZ_SAT')
#   modelEMs = omxSetParameters(modelEMs, labels=c("vZf_SAT", "vZm_SAT"), free=TRUE, values=svVa[1], newlabels='vZ_SAT')
#   
#   if (!is.na(col_y)) {
#     modelEMs = omxSetParameters(modelEMs, labels=c("mZf_oth", "mZm_oth"), free=TRUE, values=svMe[2], newlabels='mZ_len')
#     modelEMs = omxSetParameters(modelEMs, labels=c("vZf_oth", "vZm_oth"), free=TRUE, values=svVa[2], newlabels='vZ_len')
#   }
#   
#   modelEMs = omxAssignFirstParameters(modelEMs)
#   fitEMs   = mxRun(modelEMs, intervals=F)
#   # fitEMs   = mxTryHard(modelEMs, intervals=F, extraTries=extraTries)
#   submodels = c(submodels, fitEMs)
#   if (mxCompare(fitSAT, fitEMs)[2, 'p'] >= 0.01) { # extract twin correlations
#     cor_pars_models = c(fitEMs$MZf.corMZf$result[2,1], fitEMs$DZf.corDZf$result[2,1])
#     if (!is.na(col_y)) {cor_pars_models = c(fitSAT$MZf.corMZf$result[4,1], fitSAT$DZf.corDZf$result[4,1])}
#     best_model = fitEMs
#   } else {if (verbose) {print('Significant difference in means/variances across sex - fitEMs')}}
#   
#   # 7. Quantitative and Qualitative sex differences
#   ## 7.1 Can the correlations be constrained for males and females?  MZM=MZF en DZM=DZF.(QUANTITATIEVE differences)
#   if (verbose) {print('Checking the equaivalence of cross-twin (cross-trait) covariance across sex...')}
#   
#   modelEqns = mxModel(fitEMVP, name="E_quanti")
#   if (is.na(col_y)) { # univariate
#     modelEqns = omxSetParameters(modelEqns, label=c("covMZf21", "covMZm21"), free=TRUE, values=.1, newlabels='covMZ')
#     modelEqns = omxSetParameters(modelEqns, label=c("covDZf21", "covDZm21"), free=TRUE, values=.1, newlabels='covDZs')
#   } else { # bi-variate
#     modelEqns = omxSetParameters(modelEqns, labels=c("covMZfCTCT", "covMZmCTCT"), free=TRUE, values=svCTCTMz, newlabels='covMZCTCT')
#     modelEqns = omxSetParameters(modelEqns, labels=c("covDZfCTCT", "covDZmCTCT"), free=TRUE, values=svCTCTDz, newlabels='covDZCTCT')
#   }
#   
#   fitEqns   = mxRun(modelEqns, intervals=F)
#   submodels = c(submodels, fitEqns)
#   if (mxCompare(fitSAT, fitEqns)[2, 'p'] >= 0.01) { # extract twin correlations
#     cor_pars_models = c(fitEqns$MZf.corMZf$result[2,1], fitEqns$DZf.corDZf$result[2,1])
#     if (!is.na(col_y)) {cor_pars_models = c(fitSAT$MZf.corMZf$result[4,1], fitSAT$DZf.corDZf$result[4,1])}
#     best_model = fitEqns
#   } else {if (verbose) {print('Significant difference in cross-twin (cross-trait) covariance across sex - fitEqns')}}
#   
#   ## 7.2 Can the correlations DZ twins be constrained? DOS = DZ (QUALITATIVE differences)
#   if (verbose) {print('Checking the equaivalence of cross-twin (cross-trait) covariance between DZO and DZS...')}
#   
#   modelEqls = mxModel(fitEqns, name="E_quali")
#   if (is.na(col_y)) { # univariate
#     modelEqls = omxSetParameters(modelEqls, label=c("covDZs", "covDZo21"), free=TRUE, values=.1, newlabels='covDZ')
#   } else { # bi-variate
#     modelEqls = omxSetParameters(modelEqls, labels=c("covDZCTCT", "covDZoCTCT"), free=TRUE, values=svCTCTDzo, newlabels='covDZCTCT')
#   }
#   
#   fitEqls   = mxRun(modelEqls, intervals=F)
#   submodels = c(submodels, fitEqls)
#   if (mxCompare(fitSAT, fitEqls)[2, 'p'] >= 0.01) { # extract twin correlations
#     cor_pars_models = c(fitEqls$MZf.corMZf$result[2,1], fitEqls$DZf.corDZf$result[2,1])
#     if (!is.na(col_y)) {cor_pars_models = c(fitSAT$MZf.corMZf$result[4,1], fitSAT$DZf.corDZf$result[4,1])}
#     best_model = fitEqls
#   } else {if (verbose) {print('Significant difference in cross-twin (cross-trait) covariance between DZO and DZS - fitEqls')}}
#   
#   SAT_comp_table = mxCompare(fitSAT, submodels)
#   return(list(comp_table=SAT_comp_table, cor_list=cor_pars_models,
#               best_model=best_model, sat_model=sat_model))
# }

# uniTwinModel #################################################################
# univariate ACDE model
# based on Sophie Perizonius' script (adapted from Hermine Maes' script)
# run_uniTM_ACDE = function(data_wide, var, comp_table, cor_list, cov_var_age=NA, cov_var_sex=NA, cov_other=NA, sep='',
#                           start_mean_adjust=-0.1, start_var_adjust=-0.1, svPa=0.2, svPe=0.5){
#   
#   # EXAMPLE USAGE 
#   # uniTM = run_uniTM_ACDE(twin_x$data_wide, 'x', c('age', 'sex_1', 'sex_2'), sat_x$comp_table, sat_x$cor_list)
#   
#   # function usage: given the cross-twin (CT) correlation runs bivariate ACE or ADE model (sex diff on means)
#   # arguments:
#   #           data_wide = twin data in wide format
#   #           var = your outcome variable, type: string (e.g. 'WellBeing')
#   # !!! allow covs to be empty and allow for more covariates
#   #           covs = your covariate(s), type: vector of strings e.g., c('age', 'sex1', 'sex2')
#   #           comp_table = the SAT comparison table returned by Function "model_saturated"
#   #           cor_list = the list of cross-twin (cross-trait) correlations returned by Function "model_saturated"
#   #           sep: in the column names (e.g., x1, x2), the character (e.g., '') between var and twin-identifier
#   # output:  
#   #           table_list = the full comparison list
#   #           AE_CI_list_s = the A and E standardized biv components with CIs
#   #           gen_cor = the biv genetic correlation with CIs
#   #           env_cor = the biv environmental correlation with CIs 
#   #           full_model_CIs = the A, C/D and E standardized biv components with CIs
#   
#   # # see if CT covariance can be equated, then simple model fit :)
#   # ct_equated = comp_table[comp_table[, 'comparison'] == 'quanti', 'p'] > 0.01
#   # ct_equated = ct_equated[!is.na(ct_equated)] # drop the NA (from the 1st row)
#   # 
#   # if(!ct_equated) {
#   #   warning('Full sex limitation model needed, this model is currently being written/under process by Sophie.')
#   # }
#     
#   # choose between ACE and ADE model as the starting model
#   model_start = 'ACE'
#   if (cor_list[1]/cor_list[2] > 2) { # if corMZ > 2*corDZ, choose ADE model
#     model_start = 'ADE'
#   }
#   
#   # preparation before modeling ################################################
#   # Select Variables for Analysis
#   vars = c(var) # list of variables names
#   nv   = 1      # number of variables
#   ntv  = nv*2   # number of total variables
#   
#   var1 = paste(var, 1, sep=sep)
#   var2 = paste(var, 2, sep=sep)
#   selVars = c(var1, var2)
#   
#   # Select Covariates for Analysis
#   covVars = c()
#   
#   ## age
#   if (!is.na(cov_var_age)) {
#     # change colname to 'age' for cov_var_age
#     names(data_wide)[names(data_wide) == cov_var_age] = 'age'
#     cov_var_age = 'age'
#     
#     covVars = c(covVars, 'age')
#   }
#   ## sex
#   if (!is.na(cov_var_sex)) {
#     covVars = c(covVars, paste(cov_var_sex, c(rep(1, nv), rep(2, nv)), sep=sep))
#   }
#   ## another cov
#   if (!is.na(cov_other)) {
#     covVars = c(covVars, paste(cov_other, c(rep(1, nv), rep(2, nv)), sep=sep))
#   }
#   
#   # remove rows with missing values
#   nrows_before = nrow(data_wide)
#   data_wide = data_wide[complete.cases(data_wide[, c(selVars, covVars)]), ]
#   nrows_change = nrows_before - nrow(data_wide)
#   if (nrows_change > 0) {cat(nrows_change, 'rows missing var or covs have been removed.\n')}
#   
#   # subset families of different zygosity values
#   mzData = subset(data_wide, zyg1==1 , c(selVars, covVars))
#   dzData = subset(data_wide, zyg1==2 | zyg2==3, c(selVars, covVars))
#   
#   # Generate Descriptive Statistics, for the means and (co)variances. 
#   m1 = round(colMeans(mzData, na.rm=TRUE), 4)
#   m2 = round(colMeans(dzData, na.rm=TRUE), 4)
#   min_mean = min(m1[var1], m1[var2], m2[var1], m2[var2])
#   
#   # set the starting values
#   svMe = c(min_mean-start_mean_adjust)  # start value for means
#   svPa = svPa                # start value for variance component A, C and D
#   svPe = svPe                # start value for variance component E
#   
#   # model construction #########################################################
#   # Create Matrices for Covariates and linear Regression Coefficients
#   ## age
#   if (!is.na(cov_var_age)) {
#     defL = mxMatrix(type="Full", nrow=1, ncol=1, free=FALSE, labels=c(paste0('data.', cov_var_age)), name="defL")
#     pathB1 = mxMatrix(type="Full", nrow=1, ncol=1, free=TRUE, values=0.01, label="b11", name="b1")
#     pathB2 = mxMatrix(type="Full", nrow=1, ncol=1, free=TRUE, values=0.01, label="b22", name="b2")
#   }
#   ## sex
#   if (!is.na(cov_var_sex)) {
#     defs1 = mxMatrix(type="Full", nrow=1, ncol=1, free=FALSE, labels=c(paste0('data.', cov_var_sex, 1)), name="defs1")
#     pathBs1 = mxMatrix(type="Full", nrow=1, ncol=1, free=TRUE, values=0.01, label="bs11", name="bs1")
#     defs2 = mxMatrix(type="Full", nrow=1, ncol=1, free=FALSE, labels=c(paste0('data.', cov_var_sex, 2)), name="defs2")
#     pathBs2 = mxMatrix(type="Full", nrow=1, ncol=1, free=TRUE, values=0.01, label="bs22", name="bs2")
#   }
#   ## cov_other
#   if (!is.na(cov_other)) {
#     name_cov1  = paste0('def_', cov_other, 1)
#     label_cov1 = paste0('data.', cov_other, 1)
#     name_cov2  = paste0('def_', cov_other, 2)
#     label_cov2 = paste0('data.', cov_other, 2)
#     
#     labelB_cov1 = paste0('b1_', cov_other, 1)
#     nameB_cov1  = paste0('b_', cov_other, 1)
#     labelB_cov2 = paste0('b2_', cov_other, 2)
#     nameB_cov2  = paste0('b_', cov_other, 2)
#     
#     def_cov1 = mxMatrix(type="Full", nrow=1, ncol=1, free=FALSE, labels=c(label_cov1), name=name_cov1)
#     def_cov2 = mxMatrix(type="Full", nrow=1, ncol=1, free=FALSE, labels=c(label_cov2), name=name_cov2)
#     pathB_cov1 = mxMatrix(type="Full", nrow=1, ncol=1, free=TRUE, values=0.01, label=labelB_cov1, name=nameB_cov1)
#     pathB_cov2 = mxMatrix(type="Full", nrow=1, ncol=1, free=TRUE, values=0.01, label=labelB_cov2, name=nameB_cov2)
#   }
#   
#   # Create Algebra for expected Mean Matrices
#   meanG = mxMatrix(type="Full", nrow=1, ncol=ntv, free=TRUE, values=svMe,
#                    labels=c("meanSAT", "meanopt"), name="meanG")
#   
#   ## expression for covariate algebra
#   if (length(covVars) != 0) {
#     expre_G = 'meanG'
#     expre_sex = ''
#     expre_age = ''
#     expre_other = ''
#     if (!is.na(cov_var_sex)) {
#       expre_sex = '+ cbind(defs2%*%bs2, defs1%*%bs1)'
#     }
#     if (!is.na(cov_var_age)) {
#       expre_age = '+ cbind(defL%*%b1, defL%*%b2)'
#     }
#     if (!is.na(cov_other)) {
#       expre_other = extend_algebra_expression('', list(c(nameB_cov1, name_cov1), c(nameB_cov2, name_cov2)))
#     }
#     
#     expre_G = paste0(expre_G, expre_sex, expre_age, expre_other)
#     expMeanG = mxAlgebraFromString(expre_G, name='expMeanG')
#   }
#   
#   # PREPARE MODEL
#   ## Matrices for Variance Components 
#   covA  = mxMatrix(type="Symm", nrow=nv, ncol=nv, free=TRUE, values=valDiag(svPa, nv),
#                    label=labLower("VA", nv), name="VA")
#   covCD = mxMatrix(type="Symm", nrow=nv, ncol=nv, free=TRUE, values=valDiag(svPa, nv),
#                    label=labLower("VCD", nv),name="VCD")
#   covE  = mxMatrix(type="Symm", nrow=nv, ncol=nv, free=TRUE, values=valDiag(svPe, nv),
#                    label=labLower("VE", nv), name="VE")
#   
#   ## Algebra for expected Variance/Covariance Matrices in MZ & DZ twins
#   ### Total covariance
#   covP = mxAlgebra(expression=VA+VCD+VE, name="V")
#   ### Covariance in MZ and DZ twins
#   covMZ = mxAlgebra(expression=VA+VCD, name="cMZ")
#   covDZ = mxAlgebra(expression=0.5%x%VA+VCD, name="cDZ") # ACE model by default
#   if (model_start == 'ADE') {
#     covDZ = mxAlgebra( expression=0.5%x%VA+0.25%x%VCD, name="cDZ" ) # ADE model
#   }
#   ### Expected covariance matrices
#   expCovMZ = mxAlgebra(expression=rbind(cbind(V, cMZ),
#                                         cbind(t(cMZ), V)), name="expCovMZ")
#   expCovDZ = mxAlgebra(expression=rbind(cbind(V, cDZ),
#                                         cbind(t(cDZ), V)), name="expCovDZ")
#   
#   ## Data Objects for Multiple Groups
#   dataMZ = mxData(observed=mzData, type="raw")
#   dataDZ = mxData(observed=dzData, type="raw")
#   
#   ## Expectation Objects for Multiple Groups
#   funML = mxFitFunctionML()
#   expMZ = mxExpectationNormal(covariance="expCovMZ", means="expMeanG", dimnames=selVars)
#   expDZ = mxExpectationNormal(covariance="expCovDZ", means="expMeanG", dimnames=selVars)
#   
#   ## Model Objects for Multiple Groups
#   pars = list(meanG, covA, covCD, covE, covP)
#   defs = list()
#   
#   if (!is.na(cov_var_sex)) {
#     pars = c(pars, list(pathBs1, pathBs2))
#     defs = c(defs, list(defs1, defs2))
#   }
#   if (!is.na(cov_var_age)) {
#     pars = c(pars, list(pathB1, pathB2))
#     defs = c(defs, list(defL))
#   }
#   if (!is.na(cov_other)) {
#     pars = c(pars, list(pathB_cov1, pathB_cov2))
#     defs = c(defs, list(def_cov1, def_cov2))
#   }
#   
#   modelMZ = mxModel(pars, defs, expMeanG, covMZ, expCovMZ, dataMZ, expMZ, funML, name="MZ") 
#   modelDZ = mxModel(pars, defs, expMeanG, covDZ, expCovDZ, dataDZ, expDZ, funML, name="DZ")
#   multi = mxFitFunctionMultigroup(c("MZ","DZ"))
#   
#   ## Algebra for Standardization 
#   matI = mxMatrix(type="Iden", nrow=nv, ncol=nv, name="I")
#   
#   ## Algebra for Variance Components (formatting output)
#   ### pre-standardized variance components
#   rowUV = rep('UV', nv)
#   colUV = rep(c('VA', 'VCD', 'VE'), each=nv)
#   estUV = mxAlgebra(expression=cbind(VA, VCD, VE), name="UV", dimnames=list(rowUV, colUV))
#   
#   ### standardized variance components
#   rowSV = rep('SV', nv)
#   colSV = rep(c('SA', 'SCD', 'SE'), each=nv)
#   estSV = mxAlgebra(expression=cbind(VA/V, VCD/V, VE/V), name="SV", dimnames=list(rowSV, colSV))
#   
#   ## Confidence Interval Objects
#   ciUV = mxCI(c("UV"))
#   ciSV = mxCI(c("SV"))
#   
#   ## ACE/ADE Model with Confidence Intervals
#   calc      = list(matI, estUV, estSV, ciSV)
#   modelACDE = mxModel("ACDEvc", pars, modelMZ, modelDZ, multi, calc)
#   
#   # Fit models #################################################################
#   ##1. ACE/ADE model
#   fitACDE = mxRun(modelACDE, intervals=T)
#   sumACDE = summary(fitACDE)
#   
#   #2. AE model (Drop C/D component)
#   modelAE = mxModel(fitACDE, name="twoAEvc")
#   modelAE = omxSetParameters(modelAE, labels=labLower("VCD", nv), free=FALSE, values=0)
#   fitAE = mxTryHard(modelAE, intervals=T)
#   
#   #3. CE model
#   if (model_start == 'ACE') {
#     # construction !!!
#     modelCE = mxModel(fitACDE, name="twoCEvc")
#     modelCE = omxSetParameters(modelCE, labels=labLower("VA", nv), free=FALSE, values=0)
#     # !!! why set the values as .6 ???
#     modelCE = omxSetParameters(modelCE, labels=labLower("VCD", nv), free=TRUE, values=.6)
#     fitCE = mxRun(modelCE, intervals=T)
#   }
#   
#   #4. E model
#   modelE = mxModel(fitAE, name="twoEvc")
#   modelE = omxSetParameters(modelE, labels=labLower("VA", nv), free=FALSE, values=0)
#   fitE = mxRun(modelE, intervals=T)
#   
#   if (model_start == 'ACE') {
#     table_list = mxCompare(fitACDE, list(fitAE, fitCE, fitE))
#     single_fits = list(fitACE=fitACDE, fitAE=fitAE, fitCE=fitCE, fitE=fitE)
#   } else if (model_start == 'ADE') {
#     table_list = mxCompare(fitACDE, list(fitAE, fitE))
#     single_fits = list(fitADE=fitACDE, fitAE=fitAE, fitE=fitE)
#   }
#   
#   # output results #############################################################
#   return(list(table_list=table_list, single_fits=single_fits))
# }

# biTwinModel ##################################################################
# the new bivariate model based on Sophie Perizonius' script (adapted from Hermine Maes' script)
# model_bivariate_sex = function(data_wide, col_x, col_y, comp_table, cor_list,
#                                cov_var_sex=NA, cov_var_age=NA, cov_other=NA,
#                                start_ref='all', start_mean_adjust=-0.1,
#                                svPa=0.2, svPe=0.5, sep='') {
#   
#   # function usage: given the CTCT correlation runs bivariate ACE or ADE model (sex diff on means)
#   # variables:
#   #           col_y = your outcome variable, type: string (e.g. 'WellBeing')
#   #           col_x = your exposure variable, type: string (e.g. 'Primals')
#   #           cols_cov = your covariate, type: vector of strings (e.g. here c('age', 'sex1', 'sex2')
#   #           data_wide = your twin data (NOTE: here make sure no NA values in twin_data) !!! no missing values in covs or any columns?
#   #           comp_table = the SAT comparison table returned by the function: model_saturated
#   #           cor_list = the CTCT correlation list returned by the previous function
#   # returns:  
#   #           table_list = the full comparison list
#   #           AE_CI_list_s = the A and E standardized biv components with CIs
#   #           gen_cor = the biv genetic correlation with CIs
#   #           env_cor = the biv environmental correlation with CIs 
#   #           full_model_CIs = the A, C/D and E standardized biv components with CIs
#   
#   # define variables for modeling ----------------------------------------------
#   ## Select Variables for Analysis
#   x = paste(col_x, c(1, 2), sep=sep)
#   y = paste(col_y, c(1, 2), sep=sep)
#   
#   vars = c(col_x, col_y) # list of variables names
#   nv   = 2 # number of variables
#   ntv  = nv*2 # number of total variables
#   
#   selVars = paste0(vars, c(rep(1,nv), rep(2,nv)))
#   
#   # get long-format data for starting value
#   if (start_ref == 'all') {
#     data_long = reshape(data_wide[, c('fid', selVars)], direction='long',
#                         idvar='fid', varying=selVars, v.names=vars)
#   }
#   
#   # check families with twins having different zyg values
#   num_diff_zyg = sum(na.exclude(data_wide)$zyg1 != na.exclude(data_wide)$zyg2)
#   if (num_diff_zyg > 0) {
#     stop(num_diff_zyg, ' families with twins having different zyg values!.\n')
#   }
#   
#   # Select Covariates for Analysis
#   covVars = c()
#   ## change cov_var_age to 'age' (using only the age from one twin, as each pair should have the same age)
#   if (!is.na(cov_var_sex)) {
#     covVars = c(covVars, 'sex1', 'sex2')
#   }
#   if (!is.na(cov_var_age)) {
#     names(data_wide)[names(data_wide) == cov_var_age] = 'age'
#     
#     covVars = c(covVars, 'age')
#   }
#   if (!is.na(cov_other)) {
#     covVars = c(covVars, paste(cov_other, c(1, 2), sep=sep))
#   }
#   
#   # Select Data for Analysis based on the zygosity groups
#   mzData = subset(data_wide, zyg1==1 | zyg2==1, c(selVars, covVars))
#   dzData = subset(data_wide, zyg1==2 | zyg1==3 | zyg2==2 | zyg2==3, c(selVars, covVars))
#   
#   # Generate Descriptive Statistics, for the means and (co)variances. 
#   m1 = round(colMeans(mzData[, selVars], na.rm=TRUE), 4)
#   m2 = round(colMeans(dzData[, selVars], na.rm=TRUE), 4)
#   min_mean_y = min(m1[x], m2[x])
#   min_mean_x = min(m1[y], m2[y])
#   
#   if (start_ref == 'all') {
#     svMe = c(mean(data_long[, col_x], na.rm=T)+start_mean_adjust,
#              mean(data_long[, col_y], na.rm=T)+start_mean_adjust)
#   } else if (start_ref == 'min_zyg') {
#     svMe = c(min_mean_x+start_mean_adjust, min_mean_y+start_mean_adjust)
#   }                                          # start value for means
#   svPa = svPa                                # start value for variance component A, and C
#   svPe = svPe                                # start value for variance component E
#   
#   # remove families with missing variables
#   mzData = mzData[complete.cases(mzData[, c(selVars, covVars)]), ]
#   dzData = dzData[complete.cases(dzData[, c(selVars, covVars)]), ]
#   
#   # # check if CTCT covariance can be equated
#   # p_e_quanti = comp_table[comp_table[, 'comparison'] == 'E_quanti', 'p']
#   # p_e_quali  = comp_table[comp_table[, 'comparison'] == 'E_quali', 'p']
#   # p_e_quanti = p_e_quanti[!is.na(p_e_quanti)]
#   # p_e_quali  = p_e_quali[!is.na(p_e_quali)]
#   # 
#   # if (length(c(p_e_quanti)) != 0 | length(c(p_e_quali)) != 0) {
#   #   if ((p_e_quanti <= 0.01) | (p_e_quali <= 0.01)) {
#   #     warning('Results of this model is unreliable, a full sex limitation model is needed!')
#   #   }
#   # }
#   
#   
#   # the part shared by ACE and ADE model
#   ## track paramters of covariates
#   defs = list()
#   pars = list()
#   
#   ## Create Matrices for Covariates and linear Regression Coefficients
#   if (length(covVars) != 0) {
#     if (!is.na(cov_var_sex)) {
#       defs1   = mxMatrix(type="Full", nrow=1, ncol=1, free=FALSE, labels=c("data.sex1"), name="defs1")
#       pathBs1 = mxMatrix(type="Full", nrow=1, ncol=1, free=TRUE, values=0.01, label="bs11", name="bs1")
#       defs2   = mxMatrix(type="Full", nrow=1, ncol=1, free=FALSE, labels=c("data.sex2"), name="defs2")
#       pathBs2 = mxMatrix(type="Full", nrow=1, ncol=1, free=TRUE, values=0.01, label="bs22", name="bs2")
#       
#       defs = c(defs, list(defs1, defs2))
#       pars = c(pars, list(pathBs1, pathBs2))
#     }
#     if (!is.na(cov_var_age)) {
#       defL    = mxMatrix(type="Full", nrow=1, ncol=1, free=FALSE, labels=c("data.age"), name="defL")
#       pathB1  = mxMatrix(type="Full", nrow=1, ncol=1, free=TRUE, values=0.01, label="b11", name="b1")
#       pathB2  = mxMatrix(type="Full", nrow=1, ncol=1, free=TRUE, values=0.01, label="b22", name="b2")
#       defs = c(defs, list(defL))
#       pars = c(pars, list(pathB1, pathB2))
#     }
#     
#     if (!is.na(cov_other)) {
#       name_cov1  = paste0('def_', cov_other, 1)
#       label_cov1 = paste0('data.', cov_other, 1)
#       name_cov2  = paste0('def_', cov_other, 2)
#       label_cov2 = paste0('data.', cov_other, 2)
#       
#       labelB_cov1 = paste0('b1_', cov_other, 1)
#       nameB_cov1  = paste0('b_', cov_other, 1)
#       labelB_cov2 = paste0('b2_', cov_other, 2)
#       nameB_cov2  = paste0('b_', cov_other, 2)
#       
#       def_cov1 = mxMatrix(type="Full", nrow=1, ncol=1, free=FALSE, labels=c(label_cov1), name=name_cov1)
#       def_cov2 = mxMatrix(type="Full", nrow=1, ncol=1, free=FALSE, labels=c(label_cov2), name=name_cov2)
#       pathB_cov1 = mxMatrix(type="Full", nrow=1, ncol=1, free=TRUE, values=0.01, label=labelB_cov1, name=nameB_cov1)
#       pathB_cov2 = mxMatrix(type="Full", nrow=1, ncol=1, free=TRUE, values=0.01, label=labelB_cov2, name=nameB_cov2)
#       
#       defs = c(defs, list(def_cov1, def_cov2))
#       pars = c(pars, list(pathB_cov1, pathB_cov2))
#     }
#   }
#   
#   ## Create Algebra for expected Mean Matrices
#   meanG    = mxMatrix(type="Full", nrow=1, ncol=ntv, free=TRUE, values=svMe,
#                       labels=c("meanSAT", "meanopt", "meanSAT", "meanopt"), name="meanG")
#   if (length(covVars) != 0) {
#     expre_G = 'meanG'
#     # sex1*beta_on_col_x, sex1*beta_on_col_y, sex2*beta_on_col_x, sex2*beta_on_col_y
#     if (!is.na(cov_var_sex)) {
#       expre_G = paste0(expre_G, '+ cbind(defs1%*%bs1,defs1%*%bs2,defs2%*%bs1,defs2%*%bs2)')
#     }
#     if (!is.na(cov_var_age)) {
#       expre_G = paste0(expre_G, '+ cbind(defL%*%b1,defL%*%b2,defL%*%b1,defL%*%b2)')
#     }
#     if (!is.na(cov_other)) {
#       expre_G = extend_algebra_expression(expre_G, list(c(name_cov1, nameB_cov1), c(name_cov1, nameB_cov2),
#                                                         c(name_cov2, nameB_cov1), c(name_cov2, nameB_cov2)))
#     }
#     expMeanG = mxAlgebraFromString(expre_G, name="expMeanG")
#   }
#   
#   # Choose between ACE and ADE
#   start_model = 'ACE'
#   if (cor_list[1]/cor_list[2] <= 2) {
#     start_model = 'ADE'
#   }
#   
#   # construct model
#   covA  = mxMatrix(type="Symm", nrow=nv, ncol=nv, free=TRUE, values=valDiag(svPa,nv),
#                    label=labLower("VA",nv), name="VA") 
#   covCD = mxMatrix(type="Symm", nrow=nv, ncol=nv, free=TRUE, values=valDiag(svPa,nv),
#                    label=labLower("VCD",nv), name="VCD")
#   covE  = mxMatrix(type="Symm", nrow=nv, ncol=nv, free=TRUE, values=valDiag(svPe,nv),
#                    label=labLower("VE",nv), name="VE")
#   
#   ## Create Algebra for expected Variance/Covariance Matrices in MZ & DZ twins
#   #Total covariance
#   covP = mxAlgebra(expression= VA+VCD+VE, name="V")
#   
#   #Covariance in MZ and DZ twins
#   covMZ = mxAlgebra(expression= VA+VCD, name="cMZ")
#   covDZ = mxAlgebra(expression= 0.5%x%VA+ VCD, name="cDZ")
#   if (start_model == 'ADE') {
#     covDZ = mxAlgebra(expression= 0.5%x%VA+ 0.25%x%VCD, name="cDZ")
#   }
#   
#   
#   #Expected covariance matrices
#   expCovMZ = mxAlgebra(expression = rbind(cbind(V, cMZ),
#                                           cbind(t(cMZ), V)), name="expCovMZ")
#   expCovDZ = mxAlgebra(expression = rbind(cbind(V, cDZ),
#                                           cbind(t(cDZ), V)), name="expCovDZ")
#   
#   
#   ## Create Data Objects for Multiple Groups
#   dataMZ = mxData(observed=mzData, type="raw")
#   dataDZ = mxData(observed=dzData, type="raw")
#   
#   
#   ## Create Expectation Objects for Multiple Groups
#   funML = mxFitFunctionML()
#   expMZ = mxExpectationNormal(covariance="expCovMZ", means="meanG", dimnames=selVars) 
#   expDZ = mxExpectationNormal(covariance="expCovDZ", means="meanG", dimnames=selVars)
#   if (length(covVars) != 0) {
#     expMZ = mxExpectationNormal(covariance="expCovMZ", means="expMeanG", dimnames=selVars) 
#     expDZ = mxExpectationNormal(covariance="expCovDZ", means="expMeanG", dimnames=selVars)
#   }
#   
#   
#   ## Create Model Objects for Multiple Groups
#   pars = c(pars, list(meanG, covA, covCD, covE, covP))
#   
#   if (length(covVars) != 0) {
#     modelMZ = mxModel(pars, defs, expMeanG, covMZ, expCovMZ, dataMZ, expMZ, funML, name="MZ") 
#     modelDZ = mxModel(pars, defs, expMeanG, covDZ, expCovDZ, dataDZ, expDZ, funML, name="DZ")
#   } else {
#     modelMZ = mxModel(pars, meanG, covMZ, expCovMZ, dataMZ, expMZ, funML, name="MZ") 
#     modelDZ = mxModel(pars, meanG, covDZ, expCovDZ, dataDZ, expDZ, funML, name="DZ")
#   }
#   
#   multi   = mxFitFunctionMultigroup( c("MZ","DZ"))
#   
#   ## Create Algebra for Standardization 
#   matI = mxMatrix(type="Iden", nrow=nv, ncol=nv, name="I")
#   
#   ## Calculate genetic,  environmental, and phenotypic correlations
#   corA  = mxAlgebra(expression=solve(sqrt(I*VA))%&%VA, name ="rA") 
#   corCD = mxAlgebra(expression=solve(sqrt(I*VCD))%&%VCD, name ="rCD")
#   corE  = mxAlgebra(expression=solve(sqrt(I*VE))%&%VE, name ="rE")
#   corP  = mxAlgebra(expression=solve(sqrt(I*V))%&%V, name ="rP") 
#   
#   ## Create Algebra for Variance Components (formatting output)
#   #Unstandardized variance components
#   rowUV = rep('UV',nv)
#   colUV = rep(c('VA','VCD','VE'),each=nv)
#   estUV = mxAlgebra( expression=cbind(VA,VCD,VE), name="UV", dimnames=list(rowUV,colUV))
#   
#   #Standardized variance components
#   rowSV = rep('SV',nv)
#   colSV = rep(c('SA','SCD','SE'),each=nv)
#   estSV = mxAlgebra(expression=cbind(VA/V,VCD/V,VE/V), name="SV", dimnames=list(rowSV,colSV))
#   
#   
#   #Correlations
#   rowcorr = rep('corr',nv)
#   colcorr = rep(c('rA','rCD','rE','rP'),each=nv)
#   estcorr = mxAlgebra(expression=cbind(rA,rCD,rE,rP), name="corr", dimnames=list(rowcorr,colcorr))
#   
#   
#   ## Create Confidence Interval Objects
#   ciUV   = mxCI(c("UV"))
#   ciSV   = mxCI(c("SV"))
#   cicorr = mxCI(c("corr"))
#   
#   ## Build Model with Confidence Intervals
#   calc = list(matI, corA, corCD, corE, corP, estUV, estSV, estcorr, ciSV, cicorr)
#   modelACDE = mxModel("twoACEvc", pars, modelMZ, modelDZ, multi, calc)
#   if (start_model == 'ADE') {
#     modelACDE = mxModel("twoADEvc", pars, modelMZ, modelDZ, multi, calc)
#   }
#   
#   # ----------------------------------------------------------------------------------------------------------------------
#   # RUN MODEL
#   
#   # Run ACE/ADE Model
#   fitACDE = mxRun(modelACDE, intervals=T)
#   sumACDE = summary(fitACDE)
#   
#   # prop% phenotypic covariance due to A #
#   o1 = sumACDE$CI[grep(pattern = mxEval(SV[1,2], fitACDE),sumACDE$CI$estimate), ]
#   # prop% phenotypic covariance due to C #
#   o2 = sumACDE$CI[grep(pattern = mxEval(SV[2,3], fitACDE),sumACDE$CI$estimate), ]
#   # prop% phenotypic covariance due to E #
#   o3 = sumACDE$CI[grep(pattern = mxEval(SV[1,6], fitACDE),sumACDE$CI$estimate), ]
#   
#   full_model_outcome = rbind(o1,o2,o3)
#   
#   a_corr  = sumACDE$CI[grep(pattern = mxEval(corr[1,2], fitACDE),sumACDE$CI$estimate), ][1, ]
#   cd_corr = sumACDE$CI[grep(pattern = mxEval(corr[1,4], fitACDE),sumACDE$CI$estimate), ][1, ]
#   e_corr  = sumACDE$CI[grep(pattern = mxEval(corr[1,6], fitACDE),sumACDE$CI$estimate), ][1, ]
#   p_corr  = sumACDE$CI[grep(pattern = mxEval(corr[1,8], fitACDE),sumACDE$CI$estimate), ][1, ]
#   table_corr = rbind(a_corr, cd_corr, e_corr, p_corr)
#   
#   rownames(table_corr) = c('rA', 'rC', 'rE', 'r')
#   if (start_model == 'ADE') {rownames(table_corr) = c('rA', 'rD', 'rE', 'r')}
#   
#   #Step 2: AE model. Drop all C components
#   modelAE = mxModel( fitACDE, name="twoAEvc" )
#   modelAE = omxSetParameters( modelAE, labels=labLower("VCD",nv), free=FALSE, values=0)
#   fitAE   = mxTryHard(modelAE, intervals=T)
#   mxCompare(fitACDE, fitAE)
#   
#   # fitGofs(fitAE); fitEsts(fitAE)
#   sumAE = summary(fitAE)
#   
#   
#   # prop% phenotypic covariance due to A
#   s1 = sumAE$CI[grep(pattern = mxEval(SV[1,2], fitAE),sumAE$CI$estimate), ]
#   # prop% phenotypic covariance due to E
#   s2 = sumAE$CI[grep(pattern = mxEval(SV[1,6], fitAE),sumAE$CI$estimate), ]
#   
#   AE_CI_outcome = rbind(s1, s2)
#   
#   if (mxCompare(fitACDE, fitAE)$p[2] > 0.01) {
#     # get the correlation estimates
#     a_corr  = sumAE$CI[grep(pattern = mxEval(corr[1,2], fitAE),sumAE$CI$estimate), ][1, ]
#     cd_corr = NA
#     e_corr  = sumAE$CI[grep(pattern = mxEval(corr[1,6], fitAE),sumAE$CI$estimate), ][1, ]
#     p_corr  = sumAE$CI[grep(pattern = mxEval(corr[1,8], fitAE),sumAE$CI$estimate), ][1, ]
#     table_corr = rbind(a_corr, e_corr, p_corr)
#     
#     rownames(table_corr) = c('rA', 'rE', 'r')
#   }
#   
#   #Step3: Run CE model for ACE model
#   modelCE = mxModel(fitACDE, name="twoCEvc")
#   modelCE = omxSetParameters(modelCE, labels=labLower("VA",nv), free=FALSE, values=0)
#   modelCE = omxSetParameters(modelCE, labels=labLower("VCD",nv), free=TRUE, values=.6)
#   fitCE   = mxRun(modelCE, intervals=F)
#   sumCE   = summary(fitCE)
#   mxCompare(fitACDE, fitCE)
#   # fitGofs(fitACDE); fitEsts(fitCE)
#   
#   if ((mxCompare(fitACDE, fitCE)$p[2] > 0.01) & (start_model == 'ACE')) {
#     # refit the CE model with CI estimates
#     fitCE  = mxRun(modelCE, intervals=T)
#     sumCE  = summary(fitCE)
#     # get the correlation estimates
#     a_corr = NA
#     c_corr = sumCE$CI[grep(pattern = mxEval(corr[1,4], fitCE),sumCE$CI$estimate), ][1, ]
#     e_corr = sumCE$CI[grep(pattern = mxEval(corr[1,6], fitCE),sumCE$CI$estimate), ][1, ]
#     p_corr = sumCE$CI[grep(pattern = mxEval(corr[1,8], fitCE),sumCE$CI$estimate), ][1, ]
#     table_corr = rbind(c_corr, e_corr, p_corr)
#     
#     rownames(table_corr) = c('rC', 'rE', 'r')
#   }
#   
#   #Step4: Run E model
#   modelE = mxModel(fitAE, name="twoEvc")
#   modelE = omxSetParameters(modelE, labels=labLower("VA",nv), free=FALSE, values=0)
#   fitE   = mxRun(modelE, intervals=F)
#   mxCompare(fitAE, fitE)
#   # fitGofs(fitE); fitEsts(fitE)
#   
#   if (mxCompare(fitACDE, fitE)$p[2] > 0.01) {
#     # refit the CE model with CI estimates
#     fitE  = mxRun(modelE, intervals=T)
#     sumE  = summary(fitE)
#     # get the correlation estimates
#     a_corr = NA
#     c_corr = NA
#     e_corr = sumE$CI[grep(pattern = mxEval(corr[1,6], fitE),sumE$CI$estimate), ][1, ]
#     p_corr = sumE$CI[grep(pattern = mxEval(corr[1,8], fitE),sumE$CI$estimate), ][1, ]
#     table_corr = rbind(e_corr, p_corr)
#     
#     rownames(table(table_corr)) = c('rE', 'r')
#   }
#   
#   if (start_model == 'ACE') {
#     table_list = mxCompare(fitACDE, c(fitAE, fitCE, fitE))
#   } else {
#     table_list = mxCompare(fitACDE, c(fitAE, fitE))
#   }
#   
#   if (start_model == 'ACE') {
#     return(list(table_list=table_list, table_corr=table_corr,
#                 AE_outcome=AE_CI_outcome, full_model_outcome=full_model_outcome,
#                 fitACE=fitACDE, fitAE=fitAE))
#   } else {
#     return(list(table_list=table_list, table_corr=table_corr,
#                 AE_outcome=AE_CI_outcome, full_model_outcome=full_model_outcome,
#                 fitADE=fitACDE, fitAE=fitAE))
#   }
#   
# }

# calculateCorA ################################################################
# This function is to calculate the genetic correlation between two traits
# based on the summary of the fitted bivariate twin model
calculateCorA  = function(model_summary) {
  sumParameter = model_summary$parameters
  VAs          = sumParameter[sumParameter$name %in% c('VA11', 'VA21', 'VA22'), 'Estimate']
  VA_matrix    = matrix(NA, 2, 2)
  
  VA_matrix[1, ] = VAs[1:2]
  VA_matrix[2, ] = VAs[2:3]
  
  corA = cov2cor(VA_matrix)[1, 2]
  seA  = sqrt((1-corA^2)/(model_summary$numObs-2))
  
  return(data.frame(corA=corA, se=seA))
}

# ACuniTwinModel #################################################################
#Function uniTwinModel is to run univariate twin modeling automatically
ACTwinModel = function(mzData, dzData, uniSATModel, alpha=0.01) {
  
  model_type = uniSATModel$model_type
  fitSAT     = uniSATModel$fitSAT
  sumstats   = uniSATModel$sumstats
  
  Mean  = sumstats$Mean
  Var   = sumstats$Var
  covDZ = sumstats$covDZ
  covMZ = sumstats$covMZ
  
  # # starting values for twin modeling ##########################################
  withC = grepl('C', model_type)
  withD = grepl('D', model_type)
  
  nv  = 1
  ntv = 2
  selVars = c('x1', 'x2')
  
  svMe    = Mean
  svVa    = Var
  
  svPA    = sqrt(0.4)
  svPE    = 0
  svPCD   = sqrt(0.3)
  
  # build up twin model ########################################################
  meanX = mxMatrix(type="Full", nrow=1, ncol=ntv, free=TRUE, values=svMe, labels=c("mean","mean"), name="meanX" )
  
  # Create Matrices for path coefficients
  pathA  = mxMatrix(type="Lower", nrow=nv, ncol=nv, free=T,
                    values=svPA, label="PA11", name="pathA")
  pathE  = mxMatrix(type="Lower", nrow=nv, ncol=nv, free=F,
                    values=svPE, label="PE11", name="pathE")
  pathCD = mxMatrix(type="Lower", nrow=nv, ncol=nv, free=T,
                    values=svPCD, label="PCD11", name="pathCD")
  
  # variance components based on path coefficients
  covA = mxAlgebra(expression=pathA%*%t(pathA), name="covA")
  covE = mxAlgebra(expression=pathE%*%t(pathE), name="covE")
  covCD = mxAlgebra(expression=pathCD%*%t(pathCD), name="covCD")
  
  # Create Algebra for expected Variance/Covariance Matrices
  covP  = mxAlgebra(expression = covA+covCD+covE, name="covP")
  covMZ = mxAlgebra(expression = covA+covCD, name="covMZ")
  
  if (withC) {covDZ = mxAlgebra(expression = 0.5%x%covA + covCD, name="covDZ")}        # ACE model
  if (withD) {covDZ = mxAlgebra(expression = 0.5%x%covA + 0.25%*%covCD, name="covDZ")} # ADE model
  
  expCovMZ = mxAlgebra(expression=rbind(cbind(covP, covMZ), cbind(t(covMZ), covP)), name="expCovMZ")
  expCovDZ = mxAlgebra(expression=rbind(cbind(covP, covDZ), cbind(t(covDZ), covP)), name="expCovDZ")
  
  # Create Data Objects for Multiple Groups
  dataMZ = mxData(observed=mzData, type="raw")
  dataDZ = mxData(observed=dzData, type="raw")
  
  # Create Expectation Objects for Multiple Groups
  expMZ = mxExpectationNormal(covariance="expCovMZ", means="meanX", dimnames=selVars)
  expDZ = mxExpectationNormal(covariance="expCovDZ", means="meanX", dimnames=selVars)
  funML = mxFitFunctionML()
  
  # Create Model Objects for Multiple Groups
  pars = list(meanX, pathA, pathCD, pathE, covA, covCD, covE, covP)
  
  modelMZ = mxModel(pars, covMZ, expCovMZ, dataMZ, expMZ, funML, name="MZ")
  modelDZ = mxModel(pars, covDZ, expCovDZ, dataDZ, expDZ, funML, name="DZ")
  multi   = mxFitFunctionMultigroup(c("MZ","DZ"))
  
  # Create Algebra for Variance Components
  rowVC = rep('VarComp', nv)
  colVC = rep(c('VA','VCD','VE','SA','SCD','SE'), each=nv)
  colVC = rep(c('VA','VCD','VE','SA','SCD','SE'), each=nv)
  estVC = mxAlgebra(expression=cbind(covA,covCD,covE,covA/covP,covCD/covP,covE/covP),
                    name="VarComp", dimnames=list(rowVC,colVC))
  
  # Create Confidence Interval Objects
  ciACDE = mxCI("VarComp[1,1:6]")
  
  # Build Model with Confidence Intervals
  modelACDE_p = mxModel("oneACDEpath", pars, modelMZ, modelDZ, multi, estVC, ciACDE)
  
  # Run and compare the twin model with the saturated model
  fitACDE_p = mxTryHard(modelACDE_p, intervals=T)
  sumACDE_p = summary(fitACDE_p)
  SAT_ACDE  = mxCompare(fitSAT, fitACDE_p)
  ACDE_p    = SAT_ACDE[2, 'p']
  
  ACDE_summary = summary(fitACDE_p)
  cat('\nComparing the ACE/ADE model to the saturated model...\n')
  print(SAT_ACDE)
  
  if (ACDE_p < alpha) {
    warning('The ACE/ADE model is significantly different from the saturated model.')
  }
  
  # organize twin modeling results
  table_CI = end_model_summary$CI
  rownames(table_CI) = c('VA', rep('VC', withC), rep('VD', withD), 'VE',
                         'VA/V', rep('VC/V', withC), rep('VD/V', withD), 'VE/V')
  
  
  cat('\n', end_model_name, 'has better fittness.\n')
  print(table_CI)
  
  return(list(model=get(end_model_name), model_fit = end_model_fit,
              model_summary=end_model_summary, table_variance=table_CI))
}