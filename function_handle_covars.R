generate_covars_mxMatrix_and_mxAlgebra_expressions = function(vars, covars,
                                                              covars_same_across_twins=c()) {
  defs = c()
  pars = c()
  
  expre_mzf = 'meanMZf'
  expre_dzf = 'meanDZf'
  expre_mzm = 'meanMZm'
  expre_dzm = 'meanDZm'
  expre_dzo = 'meanDZo'
  
  for (covar in covars) {
    covar1 = paste0(covar, 1)
    covar2 = paste0(covar, 2)
    if (covar %in% covars_same_across_twins) {
      covar1 = covar
      covar2 = covar
    }
    
    # create (the R object for) the covariate mxMatrix
    if (covar1 == covar2) { # if the covariate is shared within each twin-pair
      
      nameR_matrix_covar = paste0('def_', covar)                          # name of the R object
      value_matrix_covar = mxMatrix(type="Full", nrow=1, ncol=1, free=F,
                                    labels=c(paste0('data.', covar)),
                                    name=covar)                           # value of the R object
      assign(nameR_matrix_covar, value_matrix_covar, envir=.GlobalEnv)    # create the R object
      cat('Covariate mxMatrix:', nameR_matrix_covar, 'has been generated in the global environment.\n')
      
      # add the generated covariate mxMatrix to defs
      defs = c(defs, list(value_matrix_covar))
      rm(list=c('value_matrix_covar'))
    } else { # if the covariate is not shared within each twin-pair
      
      ## Twin 1
      nameR_matrix_covar1 = paste0('def_', covar1)
      value_matrix_covar1 = mxMatrix(type="Full", nrow=1, ncol=1, free=F,
                                     labels=c(paste0('data.', covar1)),
                                     name=covar1)
      assign(nameR_matrix_covar1, value_matrix_covar1, envir=.GlobalEnv)
      
      ## Twin 2
      nameR_matrix_covar2 = paste0('def_', covar2)
      value_matrix_covar2 = mxMatrix(type="Full", nrow=1, ncol=1, free=F,
                                     labels=c(paste0('data.', covar2)),
                                     name=covar2)
      assign(nameR_matrix_covar2, value_matrix_covar2, envir=.GlobalEnv)
      
      cat('Covariate mxMatrix:', nameR_matrix_covar1, 'and', nameR_matrix_covar2,
          'have been generated in the global environment.\n')
      
      # add the generated covariate mxMatrix to defs
      defs = c(defs, list(value_matrix_covar1, value_matrix_covar2))
      rm(list=c('value_matrix_covar1', 'value_matrix_covar2'))
    }
    
    
    # create (the R objects for) the mxMatrices and the expressions for the mxAlgebra of betas
    for (i in 1:length(vars)) {
      var = vars[i]
      # the effect/beta of the covariate on the i-th variable
      ## among females
      nameR_beta_f_i = paste('pathBf', covar, var, sep='_')                       # name of the R object of the mxMatrix
      label_beta_f_i = paste('bf', covar, var, sep='_')                           # label in the mxMatrix
      name_beta_f_i  = paste0(label_beta_f_i, i)                                  # name in the mxMatrix
      value_beta_f_i = mxMatrix(type="Full", nrow=1, ncol=1, free=T, values=0.01,
                                label=name_beta_f_i, name=label_beta_f_i)         # value of the R object (i.e., mxMatrix)
      assign(nameR_beta_f_i, value_beta_f_i, envir=.GlobalEnv)
      
      ## among males
      nameR_beta_m_i = paste('pathBm', covar, var, sep='_')
      label_beta_m_i = paste('bm', covar, var, sep='_')
      name_beta_m_i  = paste0(label_beta_m_i, i)
      value_beta_m_i = mxMatrix(type="Full", nrow=1, ncol=1, free=T, values=0.01,
                                label=name_beta_m_i, name=label_beta_m_i)
      assign(nameR_beta_m_i, value_beta_m_i, envir=.GlobalEnv)
      cat('Beta mxMatrix:', nameR_beta_f_i, 'and', nameR_beta_m_i, 'have been generated in the global environment.\n')
      
      # add the generated beta mxMatrices to pars
      pars = c(pars, list(value_beta_f_i, value_beta_m_i))
      
      # the mxAlgebra expression for the covariate's effect on the i-th variable
      if (i == 1) {
        # effects in females
        expre_beta_f1 = paste0(label_beta_f_i, '%*%', covar1) # on female Twin 1
        expre_beta_f2 = paste0(label_beta_f_i, '%*%', covar2) # on female Twin 2
        # effect in males
        expre_beta_m1 = paste0(label_beta_m_i, '%*%', covar1)
        expre_beta_m2 = paste0(label_beta_m_i, '%*%', covar2)
      } else {
        # effects in females
        expre_beta_f1 = paste0(expre_beta_f1, ', ', label_beta_f_i, '%*%', covar1)
        expre_beta_f2 = paste0(expre_beta_f2, ', ', label_beta_f_i, '%*%', covar2)
        # effect in males
        expre_beta_m1 = paste0(expre_beta_m1, ', ', label_beta_m_i, '%*%', covar1)
        expre_beta_m2 = paste0(expre_beta_m2, ', ', label_beta_m_i, '%*%', covar2)
      }
      
      # generate the beta mxAlgebra for the covariate
      expre_mzf_covar = sprintf('cbind(%s, %s)', expre_beta_f1, expre_beta_f2)
      expre_dzf_covar = sprintf('cbind(%s, %s)', expre_beta_f1, expre_beta_f2)
      expre_mzm_covar = sprintf('cbind(%s, %s)', expre_beta_m1, expre_beta_m2)
      expre_dzm_covar = sprintf('cbind(%s, %s)', expre_beta_m1, expre_beta_m2)
      expre_dzo_covar = sprintf('cbind(%s, %s)', expre_beta_f1, expre_beta_m2)
    }
    
    # combine the beta mxAlgebra expressions across variables
    expre_mzf = paste(expre_mzf, expre_mzf_covar, sep=' + ')
    expre_dzf = paste(expre_dzf, expre_dzf_covar, sep=' + ')
    expre_mzm = paste(expre_mzm, expre_mzm_covar, sep=' + ')
    expre_dzm = paste(expre_dzm, expre_dzm_covar, sep=' + ')
    expre_dzo = paste(expre_dzo, expre_dzo_covar, sep=' + ')
  }
  # generate defs, pars, and mxAlgebra expressions
  objects_to_generate = c('defs', 'pars',
                          'expre_mzf', 'expre_dzf', 'expre_mzm', 'expre_dzm', 'expre_dzo')
  for (object in objects_to_generate) {assign(object, get(object), envir=.GlobalEnv)}
  cat('Objects:', objects_to_generate, 'have been generated in the global environment.\n')
  
}

generate_covars_mxMatrix_and_mxAlgebra_expressions_ACDE = function(vars, covars, expre_mean='mean',
                                                                   defs=c(), pars=c(),
                                                                   covars_same_across_twins=c()) {
  defs = defs
  pars = pars
  
  expre_mean = expre_mean
  
  for (covar in covars) {
    covar1 = paste0(covar, 1)
    covar2 = paste0(covar, 2)
    if (covar %in% covars_same_across_twins) {
      covar1 = covar
      covar2 = covar
    }
    
    # create (the R object for) the covariate mxMatrix
    if (covar1 == covar2) { # if the covariate is shared within each twin-pair
      
      nameR_matrix_covar = paste0('def_', covar)                          # name of the R object
      value_matrix_covar = mxMatrix(type="Full", nrow=1, ncol=1, free=F,
                                    labels=c(paste0('data.', covar)),
                                    name=covar)                           # value of the R object
      assign(nameR_matrix_covar, value_matrix_covar, envir=.GlobalEnv)    # create the R object
      cat('Covariate mxMatrix:', nameR_matrix_covar, 'has been generated in the global environment.\n')
      
      # add the generated covariate mxMatrix to defs
      defs = c(defs, list(value_matrix_covar))
      rm(list=c('value_matrix_covar'))
    } else { # if the covariate is not shared within each twin-pair
      
      ## Twin 1
      nameR_matrix_covar1 = paste0('def_', covar1)
      value_matrix_covar1 = mxMatrix(type="Full", nrow=1, ncol=1, free=F,
                                     labels=c(paste0('data.', covar1)),
                                     name=covar1)
      assign(nameR_matrix_covar1, value_matrix_covar1, envir=.GlobalEnv)
      
      ## Twin 2
      nameR_matrix_covar2 = paste0('def_', covar2)
      value_matrix_covar2 = mxMatrix(type="Full", nrow=1, ncol=1, free=F,
                                     labels=c(paste0('data.', covar2)),
                                     name=covar2)
      assign(nameR_matrix_covar2, value_matrix_covar2, envir=.GlobalEnv)
      
      cat('Covariate mxMatrix:', nameR_matrix_covar1, 'and', nameR_matrix_covar2,
          'have been generated in the global environment.\n')
      
      # add the generated covariate mxMatrix to defs
      defs = c(defs, list(value_matrix_covar1, value_matrix_covar2))
      rm(list=c('value_matrix_covar1', 'value_matrix_covar2'))
    }
    
    
    # create (the R objects for) the mxMatrices and the expressions for the mxAlgebra of betas
    for (i in 1:length(vars)) {
      var = vars[i]
      # the effect/beta of the covariate on the i-th variable
      nameR_beta_i = paste('pathB', covar, var, sep='_')                      # name of the R object of the mxMatrix
      label_beta_i = paste('b', covar, var, sep='_')                          # label in the mxMatrix
      name_beta_i  = paste0(label_beta_i, i)                                  # name in the mxMatrix
      value_beta_i = mxMatrix(type="Full", nrow=1, ncol=1, free=T, values=0.01,
                              label=name_beta_i, name=label_beta_i)         # value of the R object (i.e., mxMatrix)
      assign(nameR_beta_i, value_beta_i, envir=.GlobalEnv)
      
      cat('Beta mxMatrix:', nameR_beta_i, 'has been generated in the global environment.\n')
      
      # add the generated beta mxMatrices to pars
      pars = c(pars, list(value_beta_i))
      
      # the mxAlgebra expression for the covariate's effect on the i-th variable
      if (i == 1) {
        # effects in females
        expre_beta1 = paste0(label_beta_i, '%*%', covar1) # on Twin 1
        expre_beta2 = paste0(label_beta_i, '%*%', covar2) # on Twin 2
      } else {
        # effects in females
        expre_beta1 = paste0(expre_beta1, ', ', label_beta_i, '%*%', covar1)
        expre_beta2 = paste0(expre_beta2, ', ', label_beta_i, '%*%', covar2)
      }
      
      # generate the beta mxAlgebra for the covariate
      expre_mean_covar = sprintf('cbind(%s, %s)', expre_beta1, expre_beta2)
    }
    
    # combine the beta mxAlgebra expressions across variables
    expre_mean = paste(expre_mean, expre_mean_covar, sep=' + ')
  }
  # generate defs, pars, and mxAlgebra expressions
  objects_to_generate = c('defs', 'pars', 'expre_mean')
  for (object in objects_to_generate) {assign(object, get(object), envir=.GlobalEnv)}
  cat('Objects:', objects_to_generate, 'have been generated in the global environment.\n')
  
}

