uniform_colname = function(data, vars1, vars2, vars_other=c()) {
  # uniform the variable names for twin modeling
  
  # ensure equal length between vars1 and vars2
  n_vars = length(vars1)
  if (n_vars != length(vars2)) {stop('Unequal lengths between vars1 & vars2!')}
  vars_new  = paste0('v', seq(n_vars))
  vars1_new = paste0('t1', vars_new)
  vars2_new = paste0('t2', vars_new)
  
  data = data[, c(vars1, vars2, vars_other)]
  names(data) = c(vars1_new, vars2_new, vars_other)
  
  return(data)
}

# calculate the starting values ################################################
estimat_svCovs = function(covs_wide, covs_long, start_var_adjust=-0.01, ctct_across_twin=T) {
  covs = covs_wide
  
  if (ctct_across_twin) { # if force cross-twin-cross-trait correlations to be the same across twins
    # make the left-bottom matrix symmetry (the 2nd half == the 1st half)
    nrows = nrow(covs)
    ncols = nrow(covs)
    labels_lb = covs[(nrows/2+1):nrows, 1:(nrows/2)]
    labels_lb[upper.tri(labels_lb)] = t(labels_lb)[upper.tri(t(labels_lb))]
    
    covs[(nrows/2+1):nrows, 1:(nrows/2)] = labels_lb
    
    # make the matrix symmetry (the upper triangle == the lower triangle)
    ## to copy the symmetry left-bottom matrix to the right-upper
    covs[upper.tri(covs)] = t(covs)[upper.tri(t(covs))]
  }
  
  # replace the left-upper and the right-bottom with covs_long
  nrows = nrow(covs)
  ncols = ncol(covs)
  covs[1:(nrows/2), 1:(ncols/2)] = covs_long
  covs[(nrows/2+1):nrows, (ncols/2+1):ncols] = covs_long
  
  svCovs = covs+start_var_adjust
  
  return(svCovs)
}

# Label-related functions ######################################################
label_covs = function(array, prefix='cov', ctct_across_twin=T) {
  # generate a matrix of covariance labels
  
  labels = c()
  for (i in seq(length(array))) {
    row_i = array[i]
    labels = c(labels, paste(prefix, row_i, array, sep='_'))
  }
  # convert array to matrix
  labels = matrix(labels, length(array), length(array))
  
  if (ctct_across_twin) { # if force cross-twin-cross-trait correlations to be the same across twins
    # make the left-bottom matrix symmetry (the 2nd half == the 1st half)
    nrows = nrow(labels)
    ncols = nrow(labels)
    labels_lb = labels[(nrows/2+1):nrows, 1:(nrows/2)]
    labels_lb[upper.tri(labels_lb)] = t(labels_lb)[upper.tri(t(labels_lb))]
    
    # assign labels_lb to labels
    labels[(nrows/2+1):nrows, 1:(nrows/2)] = labels_lb
  }
  
  # make the matrix symmetry (by assigning lower triangle to the upper)
  labels[upper.tri(labels)] = t(labels)[upper.tri(t(labels))]
  return(labels)
}

subset_labels = function(matrix, block) {
  # to subset the matrix based on the locations listed in block
  # block: coordinates of to-be-extracted cells;
  #e,g., list(seq(3), seq(3)) - the cells in the first 3 rows and 3 columns
  subset = matrix[block[[1]], block[[2]]]
  return(subset)
}

# constrain_matrix = function(matrix, block1, block2) {
#   # force block2 in matrix to be the same as block1 in matrix
#   
#   matrix[block2[[1]], block2[[2]]] = matrix[block1[[1]], block1[[2]]]
#   return(matrix)
# }

rename_ctct_labels = function(labels, vars, pattern) {
  # to rename the cross-twin-cross-trait (CTCT) covariance labels
  # block: coordinates of to-be-extracted cells;
  
  if (length(vars) < 2) {stop('At least two variables are needed for cross-twin covariances!')}
  
  # generate the cross-traits combinations
  cross_trait_combinations = c()
  for (i in seq(length(vars))) {
    for (j in seq(length(vars))) {
      if (i < j) {cross_trait_combinations = c(cross_trait_combinations, paste0(vars[i], vars[j]))}
    }
  }
  
  # using the input labels to form a matrix
  n = (sqrt(1 + 8 * length(labels)) - 1) / 2
  mat = matrix('', n, n)
  ## fill the labels to the diagonal and the lower triangle
  mat[lower.tri(mat, diag=T)] = labels
  
  # find the cross-twin-cross-trait labels (off-diagonal labels in the off-diagonal quadrants)
  nv = length(vars)
  labels_ctct = mat[(nv+1):(nv*2), 1:nv]
  labels_ctct_lower = labels_ctct[lower.tri(labels_ctct)]
  labels_ctct_upper = labels_ctct[upper.tri(labels_ctct)]
  
  # rename the labels
  for (i in seq(length(labels_ctct_lower))) {
    label_i1 = labels_ctct_lower[i]
    label_i2 = labels_ctct_upper[i]
    label_new_i = sprintf(pattern, cross_trait_combinations[i])
    
    labels[labels == label_i1] = label_new_i
    labels[labels == label_i2] = label_new_i
  }
  
  return(labels)
}

constrain_matrix = function(matrix, list_blocks, matrix_aim=NULL) {
  # force listed blocks in the matrix to be the same as each other or matrix_aim
  
  if (is.null(matrix_aim)) { # if matrix_aim is not specified
    # set block_aim as the first block in list_blocks
    block1 = list_blocks[[1]]
    matrix_aim = matrix[block1[[1]], block1[[2]]]
  }
  
  for (i in seq(length(list_blocks))) {
    block_i = list_blocks[[i]]
    matrix[block_i[[1]], block_i[[2]]] = matrix_aim
  }
  
  return(matrix)
}

separate_twin_data = function(data_wide, cols_zyg, cols_sex, cols_vars,
                              mz, dzs, dzo, female, male) {
  # to separate wide-format twin data based on zygosity and sex
  
  # check if zygosity matches within twin-pair
  if (length(cols_zyg) > 1) { # if there are separate zygosity columns
    matrix_zyg = table(data_wide[, cols_zyg])
    off_diag_sum = sum(matrix_zyg[row(matrix_zyg) != col(matrix_zyg)])
    if (off_diag_sum > 0) {stop('Twin-pairs with different zygosities!')}
    
    zyg = cols_zyg[1]
  }
  
  mzf_con = (data_wide[, zyg] %in% c(mz)) & (data_wide[, cols_sex[1]] == female) & (data_wide[, cols_sex[2]] == female)
  mzm_con = (data_wide[, zyg] %in% c(mz)) & (data_wide[, cols_sex[1]] == male) & (data_wide[, cols_sex[2]] == male)
  dzf_con = (data_wide[, zyg] %in% c(dzs)) & (data_wide[, cols_sex[1]] == female) & (data_wide[, cols_sex[2]] == female)
  dzm_con = (data_wide[, zyg] %in% c(dzs)) & (data_wide[, cols_sex[1]] == male) & (data_wide[, cols_sex[2]] == male)
  dzo_con = (data_wide[, zyg] %in% c(dzo))
  
  mzfData = data_wide[mzf_con, cols_vars]
  mzmData = data_wide[mzm_con, cols_vars]
  dzfData = data_wide[dzf_con, cols_vars]
  dzmData = data_wide[dzm_con, cols_vars]
  dzoData = data_wide[dzo_con, cols_vars]
  
  return(list(mzfData=mzfData, mzmData=mzmData,
              dzfData=dzfData, dzmData=dzmData, dzoData=dzoData))
}

summerize_vars = function(list_data, vars, vars1, vars2) {
  # calculate means and (co)variances for variables in vars, after
  #combining wide-format datasets in list_data, and
  #changing datasets from wide to long format
  
  data_long = data.frame()
  data_wide = data.frame()
  
  # ensure the same length between vars, var1, and var2
  unequal_len = length(vars) != length(vars1)
  unequal_len = length(vars) != length(vars2) | unequal_len
  if (unequal_len) {stop('Unequal lengths between vars, var1, and var2!')}
  
  # combine datasets in list_data
  for (i in seq(length(list_data))) {
    data_i1 = list_data[[i]][, vars1]
    data_i2 = list_data[[i]][, vars2]
    
    names(data_i1) = vars
    names(data_i2) = vars
    data_long = rbind(data_long, data_i1, data_i2) # wide to long format
    data_wide = rbind(data_wide, list_data[[i]][, c(vars1, vars2)])
  }
  
  # get the means and variances of variables
  means = colMeans(data_long, na.rm=T)
  covs_long = cov(data_long, use='pairwise')
  
  # get the covariances (including cross-twin-cross-trait covariances)
  covs_wide = cov(data_wide, use='pairwise')
  
  return(list(means=means, covs_long=covs_long, covs_wide=covs_wide))
}

# Expression-related functions #################################################
extend_algebra_expression = function(expre_before, list_pairs) {
  length_terms = length(list_pairs)
  
  expre_pair = ''
  for (i in seq(length_terms)) {
    # combined each pair of beta-data
    beta_i = lis
    t_pairs[[i]][1]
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
# Matrix-related functions #####################################################
find_ctct_cov = function(matrix) {
  n = nrow(matrix)
  if (n != ncol(matrix)) {stop('The input matrix must be square.')}
  
  # find the lower off-diagonal quadrant
  lower_left_matrix = matrix[(n/2+1):n, 1:(n/2)]
  
  return(lower_left_matrix)
}

lower_left_bottom = function(matrix, upper=F) {
  nrows = nrow(matrix)
  ncols = ncol(matrix)
  if (nrows != ncols) {stop('matrix must be square!')}
  if (nrows%%2 != 0) {stop('The numbers of rows and columns must be even!')}
  
  result = matrix(F, nrow=nrows, ncol=ncols)
  result_lb = result[(nrows/2+1):nrows, 1:(nrows/2)] # the left-bottom square
  if (upper) {
    result_lb[upper.tri(result_lb)] = T
  } else {
    result_lb[lower.tri(result_lb)] = T
  }
  
  # assign the left-bottom square to result
  result[(nrows/2+1):nrows, 1:(nrows/2)] = result_lb
  
  return(result)
}
