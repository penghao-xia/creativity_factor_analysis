twin_sat_bi = function(data_wide, col_x, col_y, code_mz, code_dzs, code_dzo,
                       code_female, code_male, cov_var_age=NA, cov_other=NA, sep='',
                       start_mean_adjust=-0.1, start_var_adjust=-0.1,
                       extraTries=20, verbose=F) {
  # adapted from Sophie Perizonius' script
  # function usage: tests twin assumptions incl. sex differences
  # variables:
  #           data_wide = your twin data (NOTE: here make sure no na values in your covariate in twin_data)
  #           col_x = your exposure variable, type: string
  #           col_y = your outcome variable, type: string
  #           code_mz, code_dzs, code_dzo: how MZ, DZS, and DZO twins are coded
  #           code_female, code_male: how females and males are coded
  #           cov_var_age = the colname for age
  #           cov_other: an extra covariate to be tested; NOT TESTED YET, USE WITH CAUTION
  #           extraTries = the number for extra tries for mxTryHard
  #           start_mean_adjust = the value for adjusting the baseline to get the starting mean value (baseline_mean + start_mean_adjust)
  #           start_var_adjust = the value for adjusting the baseline to get the starting variance value (baseline_var + start_var_adjust)
  
  x = paste(col_x, c(1, 2), sep=sep)
  y = paste(col_y, c(1, 2), sep=sep)
  
  vars    = c(col_x, col_y)                          # list of variables names
  nv      = length(vars)                             # number of variables
  ntv     = nv*2                                     # number of total variables
  selVars = paste(vars, c(rep(1, nv), rep(2, nv)), sep=sep)
  
  # check families with twins having different zyg values
  num_diff_zyg = sum(na.exclude(data_wide)$zyg1 != na.exclude(data_wide)$zyg2)
  if (num_diff_zyg > 0) {
    stop(num_diff_zyg, ' families with twins having different zyg values!.\n')
  }
  
  # select covariates for analysis ---------------------------------------------
  covVars = c()
  
  ## age
  if (!is.na(cov_var_age)) {
    # change colname to 'age' for cov_var_age
    names(data_wide)[names(data_wide) == cov_var_age] = 'age'
    cov_var_age = 'age'
    
    covVars = c(covVars, 'age')
  }
  ## another cov
  if (!is.na(cov_other)) {
    covVars = c(covVars, paste(cov_other, c(1, 2), sep=sep))
  }
  
  # select data for analysis based on the zygosity groups ----------------------
  dzsData = subset(data_wide, zyg1 == code_dzs | zyg2 == code_dzs, c(selVars, covVars, 'sex1', 'sex2'))
  dzoData = subset(data_wide, zyg1 == code_dzo | zyg2 == code_dzo, c(selVars, covVars, 'sex1', 'sex2'))
  dzData  = rbind(dzsData, dzoData)
  mzData  = subset(data_wide, zyg1 == code_mz | zyg2 == code_mz, c(selVars, covVars, 'sex1', 'sex2'))
  
  mzfData = subset(mzData, sex1 == code_female | sex2 == code_female, c(selVars, covVars))
  mzmData = subset(mzData, sex1 == code_male | sex2 == code_male, c(selVars, covVars))
  dzfData = subset(dzsData, sex1 == code_female | sex2 == code_female, c(selVars, covVars))
  dzmData = subset(dzsData, sex1 == code_male | sex2 == code_male, c(selVars, covVars))
  
  # set starting values --------------------------------------------------------
  start_mean_ref_x = mean(c(data_wide[, x[1]], data_wide[, x[2]]), na.rm=T)
  start_mean_ref_y = mean(c(data_wide[, y[1]], data_wide[, y[2]]), na.rm=T)
  start_var_ref_x  = var(c(data_wide[, x[1]], data_wide[, x[2]]), na.rm=T)
  start_var_ref_y  = var(c(data_wide[, y[1]], data_wide[, y[2]]), na.rm=T)
  
  svMe = c(start_mean_ref_x, start_mean_ref_y) + start_mean_adjust
  svVa = c(start_var_ref_x, start_var_ref_y) + start_var_adjust
  
  # starting values alter for cov equation (sex differences)
  svCTCTMz  = mean(c(cov(mzData[, c(x[1], y[2])], use='complete')[1, 2],
                     cov(mzData[, c(x[2], y[1])], use='complete')[1, 2]))
  svCTCTDz  = mean(c(cov(dzsData[, c(x[1], y[2])], use='complete')[1, 2],
                     cov(dzsData[, c(x[2], y[1])], use='complete')[1, 2]))
  svCTCTDzo = mean(c(cov(dzoData[, c(x[1], y[2])], use='complete')[1, 2],
                     cov(dzoData[, c(x[2], y[1])], use='complete')[1, 2]))
  
  # drop NAs from data sets ----------------------------------------------------
  mzfData = mzfData[complete.cases(mzfData[, c(selVars, covVars)]), ]
  mzmData = mzmData[complete.cases(mzmData[, c(selVars, covVars)]), ]
  dzfData = dzfData[complete.cases(dzfData[, c(selVars, covVars)]), ]
  dzmData = dzmData[complete.cases(dzmData[, c(selVars, covVars)]), ]
  dzoData = dzoData[complete.cases(dzoData[, c(selVars, covVars)]), ]
  
  # create labels --------------------------------------------------------------
  # means, per group, per zygosity and overall mean
  labMeMZf = labVars("meanMZf", selVars)
  labMeDZf = labVars("meanDZf", selVars)
  labMeMZm = labVars("meanMZm", selVars)
  labMeDZm = labVars("meanDZm", selVars)
  labMeDZo = labVars("meanDZo", selVars)
  labMeMZ  = labVars("meanMZ", selVars)
  labMeDZ  = labVars("meanDZ", selVars)
  labMeZ   = labVars("meanZ", selVars)
  
  # labels for variance
  labVaMZf = labDiag("covMZf", ntv)
  labVaDZf = labDiag("covDZf", ntv)
  labVaMZm = labDiag("covMZm", ntv)
  labVaDZm = labDiag("covDZm", ntv)
  labVaDZo = labDiag("covDZo", ntv)
  labVaMZ  = labDiag("covMZ", ntv)
  labVaDZ  = labDiag("covDZ", ntv)
  labVaZ   = labDiag("covZ", ntv)
  
  # labels for covariance
  labCvMZf = labLower("covMZf", ntv)
  labCvDZf = labLower("covDZf", ntv)
  labCvMZm = labLower("covMZm", ntv)
  labCvDZm = labLower("covDZm", ntv)
  labCvDZo = labLower("covDZo", ntv)
  labCvMZ  = labLower("covMZ", ntv)
  labCvDZ  = labLower("covDZ", ntv)
  labCvZ   = labLower("covZ", ntv)
  
  ## cross-twin-cross-twin covariances
  labCvMZf[4] = labCvMZf[6] = "covMZfCTCT"
  labCvDZf[4] = labCvDZf[6] = "covDZfCTCT"
  labCvMZm[4] = labCvMZm[6] = "covMZmCTCT"
  labCvDZm[4] = labCvDZm[6] = "covDZmCTCT"
  labCvDZo[4] = labCvDZo[6] = "covDZoCTCT"
  labCvMZ[4]  = labCvMZ[6]  = "covMZCTCT"
  labCvDZ[4]  = labCvDZ[6]  = "covDZCTCT"
  labCvZ[4]   = labCvZ[6]   = "covZCTCT"
  
  # Prepare models #############################################################
  # create algebra for expected mean matrices ----------------------------------
  meanMZf = mxMatrix(type="Full", nrow=1, ncol=ntv, free=T, values=svMe, labels=labMeMZf, name="meanMZf")
  meanDZf = mxMatrix(type="Full", nrow=1, ncol=ntv, free=T, values=svMe, labels=labMeDZf, name="meanDZf")
  meanMZm = mxMatrix(type="Full", nrow=1, ncol=ntv, free=T, values=svMe, labels=labMeMZm, name="meanMZm")
  meanDZm = mxMatrix(type="Full", nrow=1, ncol=ntv, free=T, values=svMe, labels=labMeDZm, name="meanDZm")
  meanDZo = mxMatrix(type="Full", nrow=1, ncol=ntv, free=T, values=svMe, labels=labMeDZo, name="meanDZo")
  
  # matrices for covariates ----------------------------------------------------
  # age
  if (!is.na(cov_var_age)) {
    defAge    = mxMatrix(type="Full", nrow=1, ncol=1, free=F, labels=c("data.age"), name="defAge")
    pathfAge1 = mxMatrix(type="Full", nrow=1, ncol=1, free=T, values= .01, label="bfAge1f", name="bfAge1")
    pathfAge2 = mxMatrix(type="Full", nrow=1, ncol=1, free=T, values= .01, label="bfAge2f", name="bfAge2")
    pathmAge1 = mxMatrix(type="Full", nrow=1, ncol=1, free=T, values= .01, label="bmAge1m", name="bmAge1")
    pathmAge2 = mxMatrix(type="Full", nrow=1, ncol=1, free=T, values= .01, label="bmAge2m", name="bmAge2")
  }
  # another covariate
  if (!is.na(cov_other)) {
    # create labels and names
    ## covariate data for twin1
    label_def1 = paste0('data.', cov_other, 1)
    name_def1  = paste0(cov_other, 1)
    ## covariate data for twin2
    label_def2 = paste0('data.', cov_other, 2)
    name_def2  = paste0(cov_other, 2)
    
    ## effect size in females on variable 1
    label_bf1 = paste0('bf_', cov_other, 1, 'f')
    name_bf1  = paste0('bf_', cov_other, 1)
    ## effect size in females on variable 2
    label_bf2 = paste0('bf_', cov_other, 2, 'f')
    name_bf2  = paste0('bf_', cov_other, 2)
    ## effect size in males on variable 1
    label_bm1 = paste0('bm_', cov_other, 1, 'm')
    name_bm1  = paste0('bm_', cov_other, 1)
    ## effect size on variable 2 in twin 2, 
    label_bm2 = paste0('bm_', cov_other, 2, 'm')
    name_bm2  = paste0('bm_', cov_other, 2)
    
    # create matrices
    ## data for twin1 and twin2
    defCov1 = mxMatrix(type="Full", nrow=1, ncol=1, free=F, labels=c(label_def1), name=name_def1)
    defCov2 = mxMatrix(type="Full", nrow=1, ncol=1, free=F, labels=c(label_def2), name=name_def2)
    ## effects in females on variable 1 and 2
    pathBf_cov1 = mxMatrix(type="Full", nrow=1, ncol=1, free=T, values=.01, label=label_bf1, name=name_bf1)
    pathBf_cov2 = mxMatrix(type="Full", nrow=1, ncol=1, free=T, values=.01, label=label_bf2, name=name_bf2)
    ## effects on variabe 2 in twin1 and twin2
    pathBm_cov1 = mxMatrix(type="Full", nrow=1, ncol=1, free=T, values=.01, label=label_bm1, name=name_bm1)
    pathBm_cov2 = mxMatrix(type="Full", nrow=1, ncol=1, free=T, values=.01, label=label_bm2, name=name_bm2)
  }
  
  # algebra for covariates -----------------------------------------------------
  if (!is.na(cov_var_age)) {
    expre_MZf = 'meanMZf + cbind(bfAge1%*%defAge, bfAge2%*%defAge, bfAge1%*%defAge, bfAge2%*%defAge)' 
    expre_DZf = 'meanDZf + cbind(bfAge1%*%defAge, bfAge2%*%defAge, bfAge1%*%defAge, bfAge2%*%defAge)'
    expre_MZm = 'meanMZm + cbind(bmAge1%*%defAge, bmAge2%*%defAge, bmAge1%*%defAge, bmAge2%*%defAge)'
    expre_DZm = 'meanDZm + cbind(bmAge1%*%defAge, bmAge2%*%defAge, bmAge1%*%defAge, bmAge2%*%defAge)'
    expre_DZo = 'meanDZo + cbind(bfAge1%*%defAge, bfAge2%*%defAge, bmAge1%*%defAge, bmAge2%*%defAge)'
  } else {
    expre_MZf = 'meanMZf'
    expre_DZf = 'meanDZf'
    expre_MZm = 'meanMZm'
    expre_DZm = 'meanDZm'
    expre_DZo = 'meanDZo'
  }
  
  if (!is.na(cov_other)) {
    expre_MZf = extend_algebra_expression(expre_MZf,
                                          list(c(name_bf1, name_def1), c(name_bf2, name_def1),
                                               c(name_bf1, name_def2), c(name_bf2, name_def2)))
    expre_DZf = extend_algebra_expression(expre_DZf,
                                          list(c(name_bf1, name_def1), c(name_bf2, name_def1),
                                               c(name_bf1, name_def2), c(name_bf2, name_def2)))
    expre_MZm = extend_algebra_expression(expre_MZm,
                                          list(c(name_bm1, name_def1), c(name_bm2, name_def1),
                                               c(name_bm1, name_def2), c(name_bm2, name_def2)))
    expre_DZm = extend_algebra_expression(expre_DZm,
                                          list(c(name_bm1, name_def1), c(name_bm2, name_def1),
                                               c(name_bm1, name_def2), c(name_bm2, name_def2)))
    expre_DZo = extend_algebra_expression(expre_DZo,
                                          list(c(name_bf1, name_def1), c(name_bf2, name_def1),
                                               c(name_bm1, name_def2), c(name_bm2, name_def2)))
  }
  
  expMeanMZf = mxAlgebraFromString(expre_MZf, name="expMeanMZf")
  expMeanDZf = mxAlgebraFromString(expre_DZf, name="expMeanDZf")
  expMeanMZm = mxAlgebraFromString(expre_MZm, name="expMeanMZm")
  expMeanDZm = mxAlgebraFromString(expre_DZm, name="expMeanDZm")
  expMeanDZo = mxAlgebraFromString(expre_DZo, name="expMeanDZo")
  
  # create algebra for expected variance/covariance matrices -------------------
  covMZf = mxMatrix(type="Symm", nrow=ntv, ncol=ntv, free=T, values=valDiag(svVa,ntv), 
                    labels=labCvMZf, name="covMZf")
  covDZf = mxMatrix(type="Symm", nrow=ntv, ncol=ntv, free=T, values=valDiag(svVa,ntv), 
                    labels=labCvDZf, name="covDZf")
  covMZm = mxMatrix(type="Symm", nrow=ntv, ncol=ntv, free=T, values=valDiag(svVa,ntv), 
                    labels=labCvMZm, name="covMZm")
  covDZm = mxMatrix(type="Symm", nrow=ntv, ncol=ntv, free=T, values=valDiag(svVa,ntv),
                    labels=labCvDZm, name="covDZm")
  covDZo = mxMatrix(type="Symm", nrow=ntv, ncol=ntv, free=T, values=valDiag(svVa,ntv),
                    labels=labCvDZo, name="covDZo")
  
  # create correlation matrices cov2cor ----------------------------------------
  corMZf = mxAlgebra(cov2cor(covMZf), name="corMZf")
  corDZf = mxAlgebra(cov2cor(covDZf), name="corDZf")
  corMZm = mxAlgebra(cov2cor(covMZm), name="corMZm")
  corDZm = mxAlgebra(cov2cor(covDZm), name="corDZm")
  corDZo = mxAlgebra(cov2cor(covDZo), name="corDZo")
  
  # create data objects for multiple groups ------------------------------------
  dataMZf = mxData(observed=mzfData, type="raw")
  dataDZf = mxData(observed=dzfData, type="raw")
  dataMZm = mxData(observed=mzmData, type="raw")
  dataDZm = mxData(observed=dzmData, type="raw")
  dataDZo = mxData(observed=dzoData, type="raw")
  
  # create expectation objects for multiple groups -----------------------------
  expMZf = mxExpectationNormal(covariance="covMZf", means="meanMZf", dimnames=selVars)
  expDZf = mxExpectationNormal(covariance="covDZf", means="meanDZf", dimnames=selVars)
  expMZm = mxExpectationNormal(covariance="covMZm", means="meanMZm", dimnames=selVars)
  expDZm = mxExpectationNormal(covariance="covDZm", means="meanDZm", dimnames=selVars)
  expDZo = mxExpectationNormal(covariance="covDZo", means="meanDZo", dimnames=selVars)
  
  if (length(covVars) != 0) {
    expMZf = mxExpectationNormal(covariance="covMZf", means="expMeanMZf", dimnames=selVars)
    expDZf = mxExpectationNormal(covariance="covDZf", means="expMeanDZf", dimnames=selVars)
    expMZm = mxExpectationNormal(covariance="covMZm", means="expMeanMZm", dimnames=selVars)
    expDZm = mxExpectationNormal(covariance="covDZm", means="expMeanDZm", dimnames=selVars)
    expDZo = mxExpectationNormal(covariance="covDZo", means="expMeanDZo", dimnames=selVars)
  }
  
  funML = mxFitFunctionML()
  
  # create model objects for multiple groups -----------------------------------
  modelMZf = mxModel(meanMZf, covMZf, corMZf, dataMZf, expMZf, funML, name="MZf")
  modelDZf = mxModel(meanDZf, covDZf, corDZf, dataDZf, expDZf, funML, name="DZf")
  modelMZm = mxModel(meanMZm, covMZm, corMZm, dataMZm, expMZm, funML, name="MZm")
  modelDZm = mxModel(meanDZm, covDZm, corDZm, dataDZm, expDZm, funML, name="DZm")
  modelDZo = mxModel(meanDZo, covDZo, corDZo, dataDZo, expDZo, funML, name="DZo")
  
  if (length(covVars) != 0) { # if there is any covariates
    pars = list()
    defs = list()
    
    if (!is.na(cov_var_age)) {
      pars = c(pars, pathfAge1, pathfAge2, pathmAge1, pathmAge2)
      defs = c(defs, defAge)
    }
    
    if (!is.na(cov_other)) {
      pars = c(pars, pathBf_cov1, pathBf_cov2, pathBm_cov1, pathBm_cov2)
      defs = c(defs, defCov1, defCov2)
    }
    
    modelMZf = mxModel(pars, defs, meanMZf, expMeanMZf, covMZf, corMZf, dataMZf, expMZf, funML, name="MZf")
    modelDZf = mxModel(pars, defs, meanDZf, expMeanDZf, covDZf, corDZf, dataDZf, expDZf, funML, name="DZf")
    modelMZm = mxModel(pars, defs, meanMZm, expMeanMZm, covMZm, corMZm, dataMZm, expMZm, funML, name="MZm")
    modelDZm = mxModel(pars, defs, meanDZm, expMeanDZm, covDZm, corDZm, dataDZm, expDZm, funML, name="DZm")
    modelDZo = mxModel(pars, defs, meanDZo, expMeanDZo, covDZo, corDZo, dataDZo, expDZo, funML, name="DZo")
  }
  
  multi = mxFitFunctionMultigroup(c("MZf", "DZf", "MZm", "DZm", "DZo"))
  
  # create confidence interval objects -----------------------------------------
  ciMean = mxCI(c('MZf.meanMZf', 'DZf.meanDZf', 'MZm.meanMZm', 'DZm.meanDZm', 'DZo.meanDZo'))
  if (length(covVars) != 0) {
    ciMean = mxCI(c('MZf.expMeanMZf', 'DZf.expMeanDZf', 'MZm.expMeanMZm', 'DZm.expMeanDZm', 'DZo.expMeanDZo'))
  }
  
  ciCov  = mxCI(c("MZf.covMZf", "MZm.covMZm", "DZf.covDZf", "DZm.covDZm", "DZo.covDZo"))
  ciCor  = mxCI(c("MZf.corMZf", "MZm.corMZm", "DZf.corDZf", "DZm.corDZm", "DZo.corDZo"))
  
  # build saturated model with confidence intervals ----------------------------
  modelSAT = mxModel("twoSATc", modelMZf, modelDZf, modelMZm, modelDZm, modelDZo,
                     multi, ciCor, ciMean,  ciCov)
  if (length(covVars) != 0) {
    modelSAT = mxModel("twoSATc", pars, modelMZf, modelDZf, modelMZm, modelDZm, modelDZo,
                       multi, ciCor, ciMean,  ciCov)
  }
  
  # Fit models #################################################################
  # 0. saturated model ---------------------------------------------------------
  if (verbose) {print('Fitting the saturated model...')}
  fitSAT = mxTryHard(modelSAT, intervals=F, extraTries=extraTries)
  
  cor_pars_models = c(fitSAT$MZf.corMZf$result[4,1], fitSAT$DZf.corDZf$result[4,1])
  best_model = fitSAT
  sat_model  = fitSAT
  
  # Test assumptions
  submodels = list()
  
  # 1. significance of covariates ----------------------------------------------
  if (!is.na(cov_var_age)) {
    if (verbose) {print('Checking the significance of age effect...')}
    modelCOV = mxModel(fitSAT, name="oneCOVca")
    modelCOV = omxSetParameters(modelCOV, label=c("bfAge1f", "bfAge2f", "bmAge1m", "bmAge2m"), free=F, values=0)
    fitCOV   = mxRun(modelCOV)
    
    submodels = c(submodels, list(fitCOV=fitCOV))
  }
  
  
  # 1.1 another covariate
  if (!is.na(cov_other)) {
    if (verbose) {cat('Checking the significance of', cov_other, '...\n')}
    modelCOV_other = mxModel(fitSAT, name="oneCOVca_other")
    modelCOV_other = omxSetParameters(modelCOV_other,
                                      label=c(label_bf1, label_bf2, label_bm1, label_bm2), free=F, values=0)
    
    fitCOV_other = mxRun(modelCOV_other)
    submodels = c(submodels, list(fitCOV_other=fitCOV_other))
  }
  
  # 2. Constrain expected Means to be equal across twin order -----------------
  if (verbose) {print('Checking the equaivalence of means across twins...')}
  mMZf = c('mMZf_SAT', 'mMZf_oth')
  mDZf = c('mDZf_SAT', 'mDZf_oth')
  mMZm = c('mMZm_SAT', 'mMZm_oth')
  mDZm = c('mDZm_SAT', 'mDZm_oth')
  
  modelEMO = mxModel(fitSAT, name="eqMeansTwin")
  modelEMO = omxSetParameters(modelEMO, label=labMeMZf, free=T, values=svMe, newlabels=mMZf)
  modelEMO = omxSetParameters(modelEMO, label=labMeDZf, free=T, values=svMe, newlabels=mDZf)
  modelEMO = omxSetParameters(modelEMO, label=labMeMZm, free=T, values=svMe, newlabels=mMZm)
  modelEMO = omxSetParameters(modelEMO, label=labMeDZm, free=T, values=svMe, newlabels=mDZm)
  
  fitEMO = mxRun(modelEMO, intervals=F)
  submodels = c(submodels, list(fitEMO=fitEMO))
  
  if (mxCompare(fitSAT, fitEMO)[2, 'p'] >= 0.01) { # extract twin correlations
    cor_pars_models = c(fitEMO$MZf.corMZf$result[4,1], fitEMO$DZf.corDZf$result[4,1])
    best_model = fitEMO
  } else {if (verbose) {print('Significant difference in means across twins - modelEMO')}}
  
  
  # 3. constrain expected variance to be equal across twin order ---------------
  if (verbose) {print('Checking the equaivalence of variances across twins...')}
  vMZf = c('vMZf_SAT', 'vMZf_oth')
  vDZf = c('vDZf_SAT', 'vDZf_oth')
  vMZm = c('vMZm_SAT', 'vMZm_oth')
  vDZm = c('vDZm_SAT', 'vDZm_oth')
  
  modelEMVO = mxModel(fitEMO, name="eqVarsTwin")
  modelEMVO = omxSetParameters(modelEMVO, label=labVaMZf, free=T, values=svVa, newlabels=vMZf)
  modelEMVO = omxSetParameters(modelEMVO, label=labVaDZf, free=T, values=svVa, newlabels=vDZf)
  modelEMVO = omxSetParameters(modelEMVO, label=labVaMZm, free=T, values=svVa, newlabels=vMZm)
  modelEMVO = omxSetParameters(modelEMVO, label=labVaDZm, free=T, values=svVa, newlabels=vDZm)
  
  fitEMVO = mxRun(modelEMVO, intervals=F)
  # fitEMVO = mxTryHard(modelEMVO, intervals=F, extraTries=extraTries)
  submodels = c(submodels, list(fitEMVO=fitEMVO))
  
  if (mxCompare(fitSAT, fitEMVO)[2, 'p'] >= 0.01) { # extract twin correlations
    cor_pars_models = c(fitEMVO$MZf.corMZf$result[4,1], fitEMVO$DZf.corDZf$result[4,1])
    best_model = fitEMVO
  } else {if (verbose) {print('Significant difference in variance across twins - modelEMVO')}}
  
  # 4. constrain expected means and vars to be equal across MZS-DZS ------------
  if (verbose) {print('Checking the equaivalence of mean/variance between MZS and DZS...')}
  mZf = c('mZf_SAT', 'mZf_oth')
  mZm = c('mZm_SAT', 'mZm_oth')
  vZf = c('vZf_SAT', 'vZf_oth')
  vZm = c('vZm_SAT', 'vZm_oth')
  
  modelEMZ = mxModel(fitEMVO, name="eqMZyg")
  modelEMZ = omxSetParameters(modelEMZ, labels=mMZf, free=T, values=svMe, newlabels=mZf)
  modelEMZ = omxSetParameters(modelEMZ, labels=mDZf, free=T, values=svMe, newlabels=mZf)
  modelEMZ = omxSetParameters(modelEMZ, labels=mMZm, free=T, values=svMe, newlabels=mZm)
  modelEMZ = omxSetParameters(modelEMZ, labels=mDZm, free=T, values=svMe, newlabels=mZm)
  
  modelEMZ = omxSetParameters(modelEMZ, labels=vMZf, free=T, values=svVa, newlabels=vZf)
  modelEMZ = omxSetParameters(modelEMZ, labels=vDZf, free=T, values=svVa, newlabels=vZf)
  modelEMZ = omxSetParameters(modelEMZ, labels=vMZm, free=T, values=svVa, newlabels=vZm)
  modelEMZ = omxSetParameters(modelEMZ, labels=vDZm, free=T, values=svVa, newlabels=vZm)
  
  fitEMZ = mxRun(modelEMZ, intervals=F)
  # fitEMZ = mxTryHard(modelEMZ, intervals=F)
  submodels = c(submodels, list(fitEMZ=fitEMZ))
  
  if (mxCompare(fitSAT, fitEMZ)[2, 'p'] >= 0.01) { # extract twin correlations
    cor_pars_models = c(fitEMZ$MZf.corMZf$result[4,1], fitEMZ$DZf.corDZf$result[4,1])
    best_model = fitEMZ
  } else {if (verbose) {print('Significant difference in means/variance between MZS and DZS - fitEMZ')}}
  
  # 5. constrain expected means and vars to be equal across SS/OS --------------
  if (verbose) {print('Checking the equaivalence of mean/variance between (fe)males in the same-sex-pairs and those in the opposite-sex-pairs...')}
  modelEMVP = mxModel(fitEMZ, name="oneEMVPca")
  
  modelEMVP = omxSetParameters(modelEMVP, label=c("mZf_SAT", labMeDZo[1]), free=T, values=svMe[1], newlabels='mZf_SAT')
  modelEMVP = omxSetParameters(modelEMVP, label=c("mZf_oth", labMeDZo[2]), free=T, values=svMe[2], newlabels='mZf_oth')
  modelEMVP = omxSetParameters(modelEMVP, label=c("vZf_SAT", "covDZo11"),  free=T, values=svVa[1], newlabels='vZf_SAT')
  modelEMVP = omxSetParameters(modelEMVP, label=c("vZf_oth", "covDZo22"),  free=T, values=svVa[2], newlabels='vZf_oth')
  
  modelEMVP = omxSetParameters(modelEMVP, label=c("mZm_SAT", labMeDZo[3]), free=T, values=svMe[1], newlabels='mZm_SAT')
  modelEMVP = omxSetParameters(modelEMVP, label=c("mZm_oth", labMeDZo[4]), free=T, values=svMe[2], newlabels='mZm_oth')
  modelEMVP = omxSetParameters(modelEMVP, label=c("vZm_SAT", "covDZo33"),  free=T, values=svVa[1], newlabels='vZm_SAT')
  modelEMVP = omxSetParameters(modelEMVP, label=c("vZm_oth", "covDZo44"),  free=T, values=svVa[2], newlabels='vZm_oth')
  
  fitEMVP = mxRun(modelEMVP, intervals=F)
  submodels = c(submodels, list(fitEMVP=fitEMVP))
  
  if (mxCompare(fitSAT, fitEMVP)[2, 'p'] >= 0.01) { # extract twin correlations
    cor_pars_models = c(fitEMVP$MZf.corMZf$result[4,1], fitEMVP$DZf.corDZf$result[4,1])
    best_model = fitEMVP
  } else {if (verbose) {print('Significant difference in means/variances between (fe)males from same sex and opposite sex pairs - fitEMVP')}}
  
  # 6. constrain expected Means and vars to be equal across sex ----------------
  if (verbose) {print('Checking the equaivalence of means and variances across sex...')}
  
  modelEMs = mxModel(fitEMVP, name="eqMsex")
  modelEMs = omxSetParameters(modelEMs, labels=c("mZf_SAT", "mZm_SAT"), free=T, values=svMe[1], newlabels='mZ_SAT')
  modelEMs = omxSetParameters(modelEMs, labels=c("vZf_SAT", "vZm_SAT"), free=T, values=svVa[1], newlabels='vZ_SAT')
  modelEMs = omxSetParameters(modelEMs, labels=c("mZf_oth", "mZm_oth"), free=TRUE, values=svMe[2], newlabels='mZ_oth')
  modelEMs = omxSetParameters(modelEMs, labels=c("vZf_oth", "vZm_oth"), free=TRUE, values=svVa[2], newlabels='vZ_oth')
  modelEMs = omxAssignFirstParameters(modelEMs)
  fitEMs   = mxRun(modelEMs, intervals=F)
  # fitEMs   = mxTryHard(modelEMs, intervals=F, extraTries=extraTries)
  submodels = c(submodels, list(fitEMs=fitEMs))
  
  if (mxCompare(fitSAT, fitEMs)[2, 'p'] >= 0.01) { # extract twin correlations
    cor_pars_models = c(fitEMs$MZf.corMZf$result[4,1], fitEMs$DZf.corDZf$result[4,1])
    best_model = fitEMs
  } else {if (verbose) {print('Significant difference in means/variances across sex - fitEMs')}}
  
  # 7. quantitative and qualitative sex differences ----------------------------
  # 7.1 Can the correlations be constrained for males and females?  MZM=MZF and DZM=DZF.(QUANTITATIEVE differences)
  if (verbose) {print('Checking the equaivalence of cross-twin-cross-trait covariance across sex...')}
  modelEqns = mxModel(fitEMVP, name="E_quanti")
  modelEqns = omxSetParameters(modelEqns, labels=c("covMZfCTCT", "covMZmCTCT"), free=T, values=svCTCTMz, newlabels='covMZCTCT')
  modelEqns = omxSetParameters(modelEqns, labels=c("covDZfCTCT", "covDZmCTCT"), free=T, values=svCTCTDz, newlabels='covDZCTCT')
  fitEqns   = mxRun(modelEqns, intervals=F)
  submodels = c(submodels, list(fitEqns=fitEqns))
  
  if (mxCompare(fitSAT, fitEqns)[2, 'p'] >= 0.01) { # extract twin correlations
    cor_pars_models = c(fitEqns$MZf.corMZf$result[4,1], fitEqns$DZf.corDZf$result[4,1])
    best_model = fitEqns
  } else {if (verbose) {print('Significant difference in cross-twin (cross-trait) covariance across sex - fitEqns')}}
  
  # 7.2 Can the correlations DZ twins be constrained? DOS = DZ (QUALITATIVE differences)
  if (verbose) {print('Checking the equaivalence of cross-twin (cross-trait) covariance between DZO and DZS...')}
  
  modelEqls = mxModel(fitEqns, name="E_quali")
  modelEqls = omxSetParameters(modelEqls, labels=c("covDZCTCT", "covDZoCTCT"), free=T, values=svCTCTDzo, newlabels='covDZCTCT')
  
  fitEqls   = mxRun(modelEqls, intervals=F)
  submodels = c(submodels, list(fitEqls=fitEqls))
  
  if (mxCompare(fitSAT, fitEqls)[2, 'p'] >= 0.01) { # extract twin correlations
    cor_pars_models = c(fitEqls$MZf.corMZf$result[4,1], fitEqls$DZf.corDZf$result[4,1])
    best_model = fitEqls
  } else {if (verbose) {print('Significant difference in cross-twin (cross-trait) covariance between DZO and DZS - fitEqls')}}
  
  SAT_comp_table = mxCompare(fitSAT, submodels)
  return(list(comp_table=SAT_comp_table, cor_list=cor_pars_models,
              best_model=best_model, models=c(list(fitSAT=fitSAT), submodels)))
}

twin_model_bi = function(data_wide, col_x, col_y, cor_list, code_mz, code_dzs, code_dzo,
                         cov_var_age=NA, cov_var_sex=NA, cov_other=NA, sep='',
                         force_model=NA, lbound=NA, ubound=NA,
                         start_mean_adjust=-0.1, start_var_adjust=-0.1, freeX_sub=F,
                         svPa=0.2, svPe=0.5, tryHard=F, extraTries=20,
                         intervals=F) {
  
  # adapted from Sophie Perizonius' script
  # variables:
  #           data_wide = your twin data (NOTE: here make sure no na values in your covariate in twin_data)
  #           col_x = your exposure variable, type: string
  #           col_y = your outcome variable, type: string
  #           cor_list = c(twin_correlation_in_MZ, twin_correlation_in_DZ)
  #           code_mz, code_dzs, code_dzo: how MZ, DZS, and DZO twins are coded
  #           code_female, code_male: how females and males are coded
  #           cov_var_age = the colname for age
  #           cov_var_sex = the colname for sex
  #           force_model = 'ACE' or 'ADE', to force which model, rather than using cor_list
  #           cov_other: an extra covariate to be tested; NOT TESTED YET, USE WITH CAUTION
  #           extraTries = the number for extra tries for mxTryHard
  #           start_mean_adjust = the value for adjusting the baseline to get the starting mean value (baseline_mean + start_mean_adjust)
  #           start_var_adjust = the value for adjusting the baseline to get the starting variance value (baseline_var + start_var_adjust)
  
  x = paste(col_x, c(1, 2), sep=sep)
  y = paste(col_y, c(1, 2), sep=sep)
  
  vars = c(col_x, col_y) # list of variables names
  nv   = 2               # number of variables
  ntv  = nv*2            # number of total variables
  
  selVars = paste0(vars, c(rep(1,nv), rep(2,nv)))
  
  # check families with twins having different zyg values
  num_diff_zyg = sum(na.exclude(data_wide)$zyg1 != na.exclude(data_wide)$zyg2)
  if (num_diff_zyg > 0) {
    stop(num_diff_zyg, ' families with twins having different zyg values!.\n')
  }
  
  # select covariates for analysis ---------------------------------------------
  covVars = c()
  
  # change cov_var_age to 'age' (using only the age from one twin, as each pair should have the same age)
  if (!is.na(cov_var_age)) {
    names(data_wide)[names(data_wide) == cov_var_age] = 'age'
    
    covVars = c(covVars, 'age')
  }
  if (!is.na(cov_var_sex)) {
    covVars = c(covVars, 'sex1', 'sex2')
  }
  if (!is.na(cov_other)) {
    covVars = c(covVars, paste(cov_other, c(1, 2), sep=sep))
  }
  
  # subset families of different zygosity values
  mzData = subset(data_wide, zyg1==code_mz , c(selVars, covVars))
  dzData = subset(data_wide, zyg1==code_dzs | zyg2==code_dzo, c(selVars, covVars))
  
  # set starting values --------------------------------------------------------
  start_mean_ref_x = mean(c(data_wide[, x[1]], data_wide[, x[2]]), na.rm=T)
  start_mean_ref_y = mean(c(data_wide[, y[1]], data_wide[, y[2]]), na.rm=T)
  
  svMe = c(start_mean_ref_x, start_mean_ref_y) + start_mean_adjust
  svPa = svPa                                # start value for variance component A, and C
  svPe = svPe                                # start value for variance component E
  
  # remove families with missing variables
  mzData = mzData[complete.cases(mzData[, c(selVars, covVars)]), ]
  dzData = dzData[complete.cases(dzData[, c(selVars, covVars)]), ]
  
  # Construct model ############################################################
  # create matrices for covariates and linear regression coefficients ----------
  defs = list()
  pars = list()
  
  if (length(covVars) != 0) {
    if (!is.na(cov_var_age)) { # age
      defAge    = mxMatrix(type="Full", nrow=1, ncol=1, free=F, labels=c("data.age"), name="defAge")
      pathAge1  = mxMatrix(type="Full", nrow=1, ncol=1, free=T, values=0.01, label="bAge11", name="bAge1")
      pathAge2  = mxMatrix(type="Full", nrow=1, ncol=1, free=T, values=0.01, label="bAge22", name="bAge2")
      defs = c(defs, list(defAge))
      pars = c(pars, list(pathAge1, pathAge2))
    }
    if (!is.na(cov_var_sex)) { # sex
      defSex1  = mxMatrix(type="Full", nrow=1, ncol=1, free=F, labels=c(paste0('data.', cov_var_sex, 1)), name="defSex1")
      defSex2  = mxMatrix(type="Full", nrow=1, ncol=1, free=F, labels=c(paste0('data.', cov_var_sex, 2)), name="defSex2")
      pathSex1 = mxMatrix(type="Full", nrow=1, ncol=1, free=T, values=0.01, label="bSex11", name="bSex1")
      pathSex2 = mxMatrix(type="Full", nrow=1, ncol=1, free=T, values=0.01, label="bSex22", name="bSex2")
      
      defs = c(defs, list(defSex1, defSex2))
      pars = c(pars, list(pathSex1, pathSex2))
    }
    if (!is.na(cov_other)) { # the extra covariate
      ## covariate data in twin 1
      name_cov1  = paste0('def_', cov_other, 1)
      label_cov1 = paste0('data.', cov_other, 1)
      ## covariate data in twin 2
      name_cov2  = paste0('def_', cov_other, 2)
      label_cov2 = paste0('data.', cov_other, 2)
      
      ## effect on variable 1
      nameB_cov1  = paste0('b_', cov_other, 1)
      labelB_cov1 = paste0('b1_', cov_other, 1)
      ## effect on variable 2
      nameB_cov2  = paste0('b_', cov_other, 2)
      labelB_cov2 = paste0('b2_', cov_other, 2)
      
      def_cov1   = mxMatrix(type="Full", nrow=1, ncol=1, free=F, labels=c(label_cov1), name=name_cov1)
      def_cov2   = mxMatrix(type="Full", nrow=1, ncol=1, free=F, labels=c(label_cov2), name=name_cov2)
      pathB_cov1 = mxMatrix(type="Full", nrow=1, ncol=1, free=T, values=0.01, label=labelB_cov1, name=nameB_cov1)
      pathB_cov2 = mxMatrix(type="Full", nrow=1, ncol=1, free=T, values=0.01, label=labelB_cov2, name=nameB_cov2)
      
      defs = c(defs, list(def_cov1, def_cov2))
      pars = c(pars, list(pathB_cov1, pathB_cov2))
    }
  }
  
  # create algebra for expected mean matrices ----------------------------------
  meanG = mxMatrix(type="Full", nrow=1, ncol=ntv, free=T, values=svMe,
                   labels=c("meanSAT", "meanopt", "meanSAT", "meanopt"), name="meanG")
  
  if (length(covVars) != 0) {
    expre_G = 'meanG'
    if (!is.na(cov_var_age)) {
      expre_G = paste0(expre_G, '+ cbind(defAge%*%bAge1, defAge%*%bAge2, defAge%*%bAge1, defAge%*%bAge2)')
    }
    if (!is.na(cov_var_sex)) {
      expre_G = paste0(expre_G, '+ cbind(defSex1%*%bSex1, defSex1%*%bSex2, defSex2%*%bSex1, defSex2%*%bSex2)')
    }
    if (!is.na(cov_other)) {
      expre_G = extend_algebra_expression(expre_G, list(c(name_cov1, nameB_cov1), c(name_cov1, nameB_cov2),
                                                        c(name_cov2, nameB_cov1), c(name_cov2, nameB_cov2)))
    }
    expMeanG = mxAlgebraFromString(expre_G, name="expMeanG")
  }
  
  # Prepare model ##############################################################
  # choose between ACE and ADE
  start_model = 'ACE'
  if (cor_list[1]/cor_list[2] > 2) { # if corMZ > 2*corDZ, choose ADE model
    start_model = 'ADE'
  }
  if (!is.na(force_model)) {
    start_model = force_model
  }
  
  # matrices for variance components
  covA = mxMatrix(type="Symm", nrow=nv, ncol=nv, free=T, values=valDiag(svPa,nv),
                  label=labLower("VA",nv), name="VA", lbound=lbound, ubound=ubound)
  covX = mxMatrix(type="Symm", nrow=nv, ncol=nv, free=T, values=valDiag(svPa,nv),
                  label=labLower("VX",nv), name="VX", lbound=lbound, ubound=ubound)
  covE = mxMatrix(type="Symm", nrow=nv, ncol=nv, free=T, values=valDiag(svPe,nv),
                  label=labLower("VE",nv), name="VE", lbound=lbound, ubound=ubound)
  
  # algebra for expected variance/covariance matrices in MZ & DZ twins
  # total covariance
  covP = mxAlgebra(expression=VA+VX+VE, name="V")
  
  # covariance in MZ and DZ twins
  covMZ = mxAlgebra(expression = VA+VX, name="cMZ")
  covDZ = mxAlgebra(expression = 0.5%x%VA+VX, name="cDZ")
  if (start_model == 'ADE') {
    covDZ = mxAlgebra(expression = 0.5%x%VA+0.25%x%VX, name="cDZ")
  }
  
  # expected covariance matrices
  expCovMZ = mxAlgebra(expression = rbind(cbind(V, cMZ),
                                          cbind(t(cMZ), V)), name="expCovMZ")
  expCovDZ = mxAlgebra(expression = rbind(cbind(V, cDZ),
                                          cbind(t(cDZ), V)), name="expCovDZ")
  
  
  # data objects for multiple groups
  dataMZ = mxData(observed=mzData, type="raw")
  dataDZ = mxData(observed=dzData, type="raw")
  
  ## Create Expectation Objects for Multiple Groups
  # expectation objects for multiple groups
  funML = mxFitFunctionML()
  expMZ = mxExpectationNormal(covariance="expCovMZ", means="meanG", dimnames=selVars) 
  expDZ = mxExpectationNormal(covariance="expCovDZ", means="meanG", dimnames=selVars)
  if (length(covVars) != 0) {
    expMZ = mxExpectationNormal(covariance="expCovMZ", means="expMeanG", dimnames=selVars) 
    expDZ = mxExpectationNormal(covariance="expCovDZ", means="expMeanG", dimnames=selVars)
  }
  
  # model objects for multiple groups
  pars = c(pars, list(meanG, covA, covX, covE, covP))
  if (length(covVars) != 0) {
    modelMZ = mxModel(pars, defs, expMeanG, covMZ, expCovMZ, dataMZ, expMZ, funML, name="MZ") 
    modelDZ = mxModel(pars, defs, expMeanG, covDZ, expCovDZ, dataDZ, expDZ, funML, name="DZ")
  } else {
    modelMZ = mxModel(pars, meanG, covMZ, expCovMZ, dataMZ, expMZ, funML, name="MZ") 
    modelDZ = mxModel(pars, meanG, covDZ, expCovDZ, dataDZ, expDZ, funML, name="DZ")
  }
  
  multi = mxFitFunctionMultigroup( c("MZ","DZ"))
  
  # algebra for standardization  
  matI = mxMatrix(type="Iden", nrow=nv, ncol=nv, name="I")
  
  # calculate genetic, environmental, and phenotypic correlations
  corA = mxAlgebra(expression=solve(sqrt(I*VA))%&%VA, name ="rA") 
  corX = mxAlgebra(expression=solve(sqrt(I*VX))%&%VX, name ="rX")
  corE = mxAlgebra(expression=solve(sqrt(I*VE))%&%VE, name ="rE")
  corP = mxAlgebra(expression=solve(sqrt(I*V))%&%V, name ="rP") 
  
  # create algebra for variance components (formatting output)
  ## pre-standardized variance components
  rowUV = rep('UV',nv)
  colUV = rep(c('VA','VX','VE'),each=nv)
  estUV = mxAlgebra( expression=cbind(VA,VX,VE), name="UV", dimnames=list(rowUV, colUV))
  
  ## standardized variance components
  rowSV = rep('SV',nv)
  colSV = rep(c('SA','SX','SE'), each=nv)
  estSV = mxAlgebra(expression=cbind(VA/V,VX/V,VE/V), name="SV", dimnames=list(rowSV,colSV))
  
  # correlations
  rowcorr = rep('corr',nv)
  colcorr = rep(c('rA','rX','rE','rP'), each=nv)
  estcorr = mxAlgebra(expression=cbind(rA,rX,rE,rP), name="corr", dimnames=list(rowcorr,colcorr))
  
  # create confidence interval objects
  ciUV   = mxCI(c("UV"))
  ciSV   = mxCI(c("SV"))
  cicorr = mxCI(c("corr"))
  
  # build model with confidence intervals
  calc = list(matI, corA, corX, corE, corP, estUV, estSV, estcorr, ciSV, cicorr)
  modelAXE = mxModel("twoACEvc", pars, modelMZ, modelDZ, multi, calc)
  if (start_model == 'ADE') {
    modelAXE = mxModel("twoADEvc", pars, modelMZ, modelDZ, multi, calc)
  }
  
  # Fit models #################################################################
  #1. ACE/ADE model
  if (!tryHard) {
    fitAXE = mxRun(modelAXE, intervals=intervals)
  } else {
    fitAXE = mxTryHard(modelAXE, intervals=intervals, extraTries=extraTries)
  }
  
  sumAXE = summary(fitAXE)
  
  # submodels ---------------
  table_corr_full = data.frame()
  full_model_outcome = data.frame()
  AE_CI_outcome = data.frame()
  
  submodels = list()
  
  # drop A/D/C from only the covariance
  ## drop A from the covariance
  modelAEcov = mxModel(fitAXE, name="twoAEvc_cov")
  modelAEcov = omxSetParameters(modelAEcov, labels=c('VX21'), free=F, values=0)
  if (!tryHard) {
    fitAEcov = mxRun(modelAEcov, intervals=intervals)
  } else {
    fitAEcov = mxTryHard(modelAEcov, intervals=intervals, extraTries=extraTries)
  }
  sumAEcov  = summary(fitAEcov)
  submodels = c(submodels, list(fitAEcov=fitAEcov))
  ## drop X from the covariance
  modelXEcov = mxModel(fitAXE, name="twoXEvc_cov")
  modelXEcov = omxSetParameters(modelXEcov, labels=c('VA21'), free=F, values=0)
  if (!tryHard) {
    fitXEcov = mxRun(modelXEcov, intervals=intervals)
  } else {
    fitXEcov = mxTryHard(modelXEcov, intervals=intervals, extraTries=extraTries)
  }
  sumXEcov  = summary(fitXEcov)
  submodels = c(submodels, list(fitXEcov=fitXEcov))
  ## drop A and E from the covariance
  modelEcov = mxModel(fitAXE, name="twoEvc_cov")
  modelEcov = omxSetParameters(modelEcov, labels=c('VX21', 'VA21'), free=F, values=0)
  if (!tryHard) {
    fitEcov = mxRun(modelEcov, intervals=intervals)
  } else {
    fitEcov = mxTryHard(modelEcov, intervals=intervals, extraTries=extraTries)
  }
  sumEcov  = summary(fitEcov)
  submodels = c(submodels, list(fitEcov=fitEcov))
  
  
  #2. AE model. Drop all X components
  modelAE = mxModel(fitAXE, name="twoAEvc")
  modelAE = omxSetParameters(modelAE, labels=labLower("VX",nv)[!freeX_sub], free=F, values=0)
  if (!tryHard) {
    fitAE = mxRun(modelAE, intervals=intervals)
  } else {
    fitAE = mxTryHard(modelAE, intervals=intervals, extraTries=extraTries)
  }
  sumAE   = summary(fitAE)
  submodels = c(submodels, list(fitAE=fitAE))
  
  #3. CE/DE model. Drop all A components
  if (start_model == 'ACE') {
    modelCE = mxModel(fitAXE, name="twoCEvc")
    modelCE = omxSetParameters(modelCE, labels=labLower("VA",nv), free=F, values=0)
    if (!tryHard) {
      fitCE = mxRun(modelCE, intervals=intervals)
    } else {
      fitCE = mxTryHard(modelCE, intervals=intervals, extraTries=extraTries)
    }
    sumCE   = summary(fitCE)
    submodels = c(submodels, list(fitCE=fitCE))
  } 
  if (start_model == 'ADE') {
    modelDE = mxModel(fitAXE, name="twoDEvc")
    modelDE = omxSetParameters(modelDE, labels=labLower("VA",nv), free=F, values=0)
    if (!tryHard) {
      fitDE = mxRun(modelDE, intervals=intervals)
    } else {
      fitDE = mxTryHard(modelDE, intervals=intervals, extraTries=extraTries)
    }
    sumDE   = summary(fitDE)
    submodels = c(submodels, list(fitDE=fitDE))
  }
  
  #4. E model
  modelE = mxModel(fitAXE, name="twoEvc")
  modelE = omxSetParameters(modelE, labels=labLower("VA",nv), free=F, values=0)
  modelE = omxSetParameters(modelE, labels=labLower("VX",nv), free=F, values=0)
  if (!tryHard) {
    fitE = mxRun(modelE, intervals=intervals)
  } else {
    fitE = mxTryHard(modelE, intervals=intervals, extraTries=extraTries)
  }
  sumE   = summary(fitE)
  submodels = c(submodels, list(fitE=fitE))
  
  # find the best model
  best_model = fitAXE
  # any submodel not significantly different from the full model
  model_compare = data.frame()
  for (i in 1:length(submodels)) {
    model_name = names(submodels)[i]
    model_compare_p = mxCompare(fitAXE, submodels[[model_name]])$p[2]
    model_compare[i, c('model', 'p')] = c(model_name, model_compare_p)
  }
  best_submodel = model_compare[as.numeric(model_compare[, 'p']) > 0.01, 'model']
  # update the best_model
  if (length(best_submodel) == 1) {
    best_model = submodels[[best_submodel]]
  } # keep the best model as the full model, when there is no or more than 1 submodel meeting the criterion
  
  # generate the estimates of covariances and correlations from the best_model
  table_sv  = NULL
  table_cor = NULL
  
  if (intervals) {
    sum_best = summary(best_model)$CI
    
    # separate CIs of standardized (co)variances and correlations
    row_sv = row.names(sum_best)[grepl('SV', row.names(sum_best))]
    table_sv = sum_best[row_sv, ]
    row_cor = row.names(sum_best)[grepl('corr', row.names(sum_best))]
    table_cor = sum_best[row_cor, ]
    
    # generate the names for the tables
    row_name = c(array(covA$labels), array(covX$labels), array(covE$labels))
    if (start_model == 'ADE') {
      row_name = gsub('X', 'D', row_name)
    } else {
      row_name = gsub('X', 'C', row_name)
    }
    table_sv[, 'row'] = gsub('V', 'S', row_name)
    table_cor[, 'row'] = c(gsub('V', 'r', row_name), gsub('VA', 'rP', row_name[1:ntv]))
    
    # drop duplicated rows
    table_sv = table_sv[!duplicated(table_sv['row']), ]
    table_cor = table_cor[!duplicated(table_cor['row']), ]
    
    # for correlation table, drop the self-correlations
    row_self_cor = c()
    for (i in 1:nv) {
      row_self_cor = c(row_self_cor,
                       table_cor[grepl(paste0(i, i), table_cor[, 'row']), 'row'])
    }
    table_cor = table_cor[!table_cor[, 'row'] %in% row_self_cor, ]
    
    # replace row.names with the column row
    row.names(table_sv) = table_sv[, 'row']
    row.names(table_cor) = table_cor[, 'row']
    
    table_sv['row'] = NULL
    table_cor['row'] = NULL
  }
  
  if (start_model == 'ADE') {
    models = c(list(fitADE=fitAXE), submodels)
  } else {
    models = c(list(fitACE=fitAXE), submodels)
  }
  
  table_list = as.data.frame(mxCompare(fitAXE, submodels))
  
  return(list(table_list=table_list, table_sv=table_sv, table_corr=table_cor,
              models=models))
}