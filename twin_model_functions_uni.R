twin_sat_uni = function(data_wide, var, code_mz, code_dzs, code_dzo,
                        code_female, code_male, cov_var_age=NA, cov_other=NA, sep='',
                        start_mean_adjust=-0.1, start_var_adjust=-0.1,
                        extraTries=20, verbose=F) {
  
  # adapted from Sophie Perizonius' script
  # function usage: tests twin assumptions incl. sex differences
  # variables:
  #           data_wide = your twin data (NOTE: here make sure no na values in your covariate in twin_data)
  #           var = your variable, type: string
  #           code_mz, code_dzs, code_dzo: how MZ, DZS, and DZO twins are coded
  #           code_female, code_male: how females and males are coded
  #           cov_var_age = the colname for age (as a covariate)
  #           cov_other: an extra covariate to be tested; NOT TESTED YET, USE WITH CAUTION
  #           extraTries = the number for extra tries for mxTryHard
  #           start_mean_adjust = the value for adjusting the baseline to get the starting mean value (baseline_mean + start_mean_adjust)
  #           start_var_adjust = the value for adjusting the baseline to get the starting variance value (baseline_var + start_var_adjust)
  # make sure sex and zygosity are called "sex" and "zyg"
  
  # Prepare before modeling ####################################################
  # select variables for modeling
  
  vars    = c(var)        # list of variables names
  nv      = length(vars)    # number of variables
  ntv     = nv*2            # number of total variables
  selVars = paste(vars, c(rep(1, nv), rep(2, nv)), sep=sep)
  
  # check families with twins having different zyg values
  num_diff_zyg = sum(na.exclude(data_wide)$zyg1 != na.exclude(data_wide)$zyg2)
  if (num_diff_zyg > 0) {
    stop(num_diff_zyg, ' families with twins having different zyg values!.\n')
  }
  
  # select covariates for analysis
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
  
  # select data for analysis based on the zygosity groups
  dzsData = subset(data_wide, zyg1 == code_dzs | zyg2 == code_dzs, c(selVars, covVars, 'sex1', 'sex2'))
  dzoData = subset(data_wide, zyg1 == code_dzo | zyg2 == code_dzo, c(selVars, covVars, 'sex1', 'sex2'))
  dzData  = rbind(dzsData, dzoData)
  mzData  = subset(data_wide, zyg1 == code_mz | zyg2 == code_mz, c(selVars, covVars, 'sex1', 'sex2'))
  
  mzfData = subset(mzData, sex1 == code_female | sex2 == code_female, c(selVars, covVars))
  mzmData = subset(mzData, sex1 == code_male | sex2 == code_male, c(selVars, covVars))
  dzfData = subset(dzsData, sex1 == code_female | sex2 == code_female, c(selVars, covVars))
  dzmData = subset(dzsData, sex1 == code_male | sex2 == code_male, c(selVars, covVars))
  
  ## drop sex columns
  dzsData = dzsData[, c(selVars, covVars)]
  dzoData = dzoData[, c(selVars, covVars)]
  dzData  = dzData[, c(selVars, covVars)]
  mzData  = mzData[, c(selVars, covVars)]
  
  # set starting values
  start_mean_ref = mean(c(data_wide[, selVars[1]], data_wide[, selVars[2]]), na.rm=T)
  start_var_ref  = var(c(data_wide[, selVars[1]], data_wide[, selVars[2]]), na.rm=T)
  
  svMe = start_mean_ref + start_mean_adjust # start value for means
  svVa = start_var_ref + start_var_adjust   # start value for variances
  
  # drop NAs from data sets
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
  labVaMZf = labDiag("covMZf",ntv)
  labVaDZf = labDiag("covDZf",ntv)
  labVaMZm = labDiag("covMZm",ntv)
  labVaDZm = labDiag("covDZm",ntv)
  labVaDZo = labDiag("covDZo",ntv)
  labVaMZ  = labDiag("covMZ",ntv)
  labVaDZ  = labDiag("covDZ",ntv)
  labVaZ   = labDiag("covZ",ntv)
  
  # lables for covariance
  labCvMZf = labLower("covMZf", ntv)
  labCvDZf = labLower("covDZf", ntv)
  labCvMZm = labLower("covMZm", ntv)
  labCvDZm = labLower("covDZm", ntv)
  labCvDZo = labLower("covDZo",ntv)
  labCvMZ  = labLower("covMZ",ntv)
  labCvDZ  = labLower("covDZ",ntv)
  labCvZ   = labLower("covZ",ntv)
  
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
    defAge   = mxMatrix(type="Full", nrow=1, ncol=1, free=F, labels=c("data.age"), name="defAge")
    pathfAge = mxMatrix(type="Full", nrow=1, ncol=1, free=T, values=.01, label="bfAgef", name="bfAge")
    pathmAge = mxMatrix(type="Full", nrow=1, ncol=1, free=T, values=.01, label="bmAgem", name="bmAge")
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
    
    ## effect size in females
    label_bf = paste0('bf_', cov_other, 'f')
    name_bf  = paste0('bf_', cov_other)
    ## effect size in males
    label_bm = paste0('bm_', cov_other, 'm')
    name_bm  = paste0('bm_', cov_other)
    
    # create matrices
    ## data for twin1 and twin2
    defCov1 = mxMatrix(type="Full", nrow=1, ncol=1, free=F, labels=c(label_def1), name=name_def1)
    defCov2 = mxMatrix(type="Full", nrow=1, ncol=1, free=F, labels=c(label_def2), name=name_def2)
    ## effects in females and males
    pathBf_cov = mxMatrix(type="Full", nrow=1, ncol=1, free=T, values=.01, label=label_bf, name=name_bf)
    pathBm_cov = mxMatrix(type="Full", nrow=1, ncol=1, free=T, values=.01, label=label_bm, name=name_bm)
  }
  
  # algebra for covariates
  if (!is.na(cov_var_age)) {
    expre_MZf = 'meanMZf + cbind(bfAgef%*%defAge, bfAgef%*%defAge)'
    expre_DZf = 'meanDZf + cbind(bfAgef%*%defAge, bfAgef%*%defAge)'
    expre_MZm = 'meanMZm + cbind(bmAgem%*%defAge, bmAgem%*%defAge)'
    expre_DZm = 'meanDZm + cbind(bmAgem%*%defAge, bmAgem%*%defAge)'
    expre_DZo = 'meanDZo + cbind(bfAgef%*%defAge, bmAgem%*%defAge)'
  } else {
    expre_MZf = 'meanMZf'
    expre_DZf = 'meanDZf'
    expre_MZm = 'meanMZm'
    expre_DZm = 'meanDZm'
    expre_DZo = 'meanDZo'
  }
  
  if (!is.na(cov_other)){
    expre_MZf = extend_algebra_expression(expre_MZf,
                                          list(c(name_bf, name_def1), c(name_bf, name_def2)))
    expre_DZf = extend_algebra_expression(expre_DZf,
                                          list(c(name_bf, name_def1), c(name_bf, name_def2)))
    expre_MZm = extend_algebra_expression(expre_MZm,
                                          list(c(name_bm, name_def1), c(name_bm, name_def2)))
    expre_DZm = extend_algebra_expression(expre_DZm,
                                          list(c(name_bm, name_def1), c(name_bm, name_def2)))
    expre_DZo = extend_algebra_expression(expre_DZo,
                                          list(c(name_bf, name_def1), c(name_bm, name_def2)))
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
      pars = c(pars, pathfAge, pathmAge)
      defs = c(defs, defAge)
    }
    
    if (!is.na(cov_other)) {
      pars = c(pars, pathBf_cov, pathBm_cov)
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
  
  cor_pars_models = c(fitSAT$MZf.corMZf$result[2,1], fitSAT$DZf.corDZf$result[2,1])
  best_model = fitSAT
  sat_model  = fitSAT
  
  # Test assumptions
  submodels = list()
  
  # 1. significance of covariates ----------------------------------------------
  # age
  if (!is.na(cov_var_age)) {
    if (verbose) {print('Checking the significance of age effect...')}
    modelCOV = mxModel(fitSAT, name="oneCOVca")
    modelCOV = omxSetParameters(modelCOV, label=c("bfAgef", "bmAgem"), free=F, values=0)
    fitCOV   = mxRun(modelCOV)
    
    submodels = c(submodels, list(fitCOV=fitCOV))
  }
  
  # 1.1 another covariate
  if (!is.na(cov_other)) {
    if (verbose) {cat('Checking the significance of', cov_other, '...\n')}
    modelCOV_other = mxModel(fitSAT, name="oneCOVca_other")
    modelCOV_other = omxSetParameters(modelCOV_other,
                                      label=c(label_bf, label_bm), free=F, values=0)
    
    fitCOV_other = mxRun(modelCOV_other)
    submodels = c(submodels, list(fitCOV_other=fitCOV_other))
  }
  
  # 2. Constrain expected Means to be equal across twin order -----------------
  if (verbose) {print('Checking the equaivalence of means across twins...')}
  mMZf = 'mMZf_SAT'
  mDZf = 'mDZf_SAT'
  mMZm = 'mMZm_SAT'
  mDZm = 'mDZm_SAT'
  
  modelEMO = mxModel(fitSAT, name="eqMeansTwin")
  modelEMO = omxSetParameters(modelEMO, label=labMeMZf, free=T, values=svMe, newlabels=mMZf)
  modelEMO = omxSetParameters(modelEMO, label=labMeDZf, free=T, values=svMe, newlabels=mDZf)
  modelEMO = omxSetParameters(modelEMO, label=labMeMZm, free=T, values=svMe, newlabels=mMZm)
  modelEMO = omxSetParameters(modelEMO, label=labMeDZm, free=T, values=svMe, newlabels=mDZm)
  
  fitEMO = mxRun(modelEMO, intervals=F)
  submodels = c(submodels, list(fitEMO=fitEMO))
  
  if (mxCompare(fitSAT, fitEMO)[2, 'p'] >= 0.01) { # extract twin correlations
    cor_pars_models = c(fitEMO$MZf.corMZf$result[2,1], fitEMO$DZf.corDZf$result[2,1])
    best_model = fitEMO
  } else {if (verbose) {print('Significant difference in means across twins - modelEMO')}}
  
  
  # 3. constrain expected variance to be equal across twin order ---------------
  if (verbose) {print('Checking the equaivalence of variances across twins...')}
  vMZf = 'vMZf_SAT'
  vDZf = 'vDZf_SAT'
  vMZm = 'vMZm_SAT'
  vDZm = 'vDZm_SAT'
  
  modelEMVO = mxModel(fitEMO, name="eqVarsTwin")
  modelEMVO = omxSetParameters(modelEMVO, label=labVaMZf, free=T, values=svVa, newlabels=vMZf)
  modelEMVO = omxSetParameters(modelEMVO, label=labVaDZf, free=T, values=svVa, newlabels=vDZf)
  modelEMVO = omxSetParameters(modelEMVO, label=labVaMZm, free=T, values=svVa, newlabels=vMZm)
  modelEMVO = omxSetParameters(modelEMVO, label=labVaDZm, free=T, values=svVa, newlabels=vDZm)
  
  fitEMVO = mxRun(modelEMVO, intervals=F)
  # fitEMVO = mxTryHard(modelEMVO, intervals=F, extraTries=extraTries)
  submodels = c(submodels, list(fitEMVO=fitEMVO))
  
  if (mxCompare(fitSAT, fitEMVO)[2, 'p'] >= 0.01) { # extract twin correlations
    cor_pars_models = c(fitEMVO$MZf.corMZf$result[2,1], fitEMVO$DZf.corDZf$result[2,1])
    best_model = fitEMVO
  } else {if (verbose) {print('Significant difference in variance across twins - modelEMVO')}}
  
  # 4. constrain expected means and vars to be equal across MZS-DZS ------------
  if (verbose) {print('Checking the equaivalence of mean/variance between MZS and DZS...')}
  
  mZf = 'mZf_SAT'
  mZm = 'mZm_SAT'
  vZf = 'vZf_SAT'
  vZm = 'vZm_SAT'
  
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
    cor_pars_models = c(fitEMZ$MZf.corMZf$result[2,1], fitEMZ$DZf.corDZf$result[2,1])
    best_model = fitEMZ
  } else {if (verbose) {print('Significant difference in means/variance between MZS and DZS - fitEMZ')}}
  
  # 5. constrain expected means and vars to be equal across SS/OS --------------
  if (verbose) {print('Checking the equaivalence of mean/variance between (fe)males in the same-sex-pairs and those in the opposite-sex-pairs...')}
  modelEMVP = mxModel(fitEMZ, name="oneEMVPca")
  
  modelEMVP = omxSetParameters(modelEMVP, label=c("mZf_SAT", labMeDZo[1]), free=T, values=svMe[1], newlabels='mZf_SAT')
  modelEMVP = omxSetParameters(modelEMVP, label=c("vZf_SAT", "covDZo11"), free=T, values=svVa[1], newlabels='vZf_SAT')
  
  modelEMVP = omxSetParameters( modelEMVP, label=c("mZm_SAT", labMeDZo[2]), free=T, values=svMe[1], newlabels='mZm_SAT')
  modelEMVP = omxSetParameters( modelEMVP, label=c("vZm_SAT", "covDZo22"), free=T, values=svVa[1], newlabels='vZm_SAT')
  
  fitEMVP = mxRun(modelEMVP, intervals=F)
  submodels = c(submodels, list(fitEMVP=fitEMVP))
  
  if (mxCompare(fitSAT, fitEMVP)[2, 'p'] >= 0.01) { # extract twin correlations
    cor_pars_models = c(fitEMVP$MZf.corMZf$result[2,1], fitEMVP$DZf.corDZf$result[2,1])
    best_model = fitEMVP
  } else {if (verbose) {print('Significant difference in means/variances between (fe)males from same sex and opposite sex pairs - fitEMVP')}}
  
  # 6. constrain expected Means and vars to be equal across sex ----------------
  if (verbose) {print('Checking the equaivalence of means and variances across sex...')}
  mZ = 'mZ_SAT'
  vZ = 'vZ_SAT'
  
  modelEMs = mxModel(fitEMVP, name="eqMsex")
  modelEMs = omxSetParameters(modelEMs, labels=c("mZf_SAT", "mZm_SAT"), free=T, values=svMe[1], newlabels='mZ_SAT')
  modelEMs = omxSetParameters(modelEMs, labels=c("vZf_SAT", "vZm_SAT"), free=T, values=svVa[1], newlabels='vZ_SAT')
  
  modelEMs = omxAssignFirstParameters(modelEMs)
  fitEMs   = mxRun(modelEMs, intervals=F)
  # fitEMs   = mxTryHard(modelEMs, intervals=F, extraTries=extraTries)
  submodels = c(submodels, list(fitEMs=fitEMs))
  
  if (mxCompare(fitSAT, fitEMs)[2, 'p'] >= 0.01) { # extract twin correlations
    cor_pars_models = c(fitEMs$MZf.corMZf$result[2,1], fitEMs$DZf.corDZf$result[2,1])
    best_model = fitEMs
  } else {if (verbose) {print('Significant difference in means/variances across sex - fitEMs')}}
  
  # 7. quantitative and qualitative sex differences ----------------------------
  # 7.1 Can the correlations be constrained for males and females?  MZM=MZF and DZM=DZF.(QUANTITATIEVE differences)
  if (verbose) {print('Checking the equaivalence of cross-twin covariance across sex...')}
  
  modelEqns = mxModel(fitEMVP, name="E_quanti")
  modelEqns = omxSetParameters(modelEqns, label=c("covMZf21", "covMZm21"), free=T, values=.1, newlabels='covMZ')
  modelEqns = omxSetParameters(modelEqns, label=c("covDZf21", "covDZm21"), free=T, values=.1, newlabels='covDZs')
  
  fitEqns   = mxRun(modelEqns, intervals=F)
  submodels = c(submodels, list(fitEqns=fitEqns))
  
  if (mxCompare(fitSAT, fitEqns)[2, 'p'] >= 0.01) { # extract twin correlations
    cor_pars_models = c(fitEqns$MZf.corMZf$result[2,1], fitEqns$DZf.corDZf$result[2,1])
    best_model = fitEqns
  } else {if (verbose) {print('Significant difference in cross-twin (cross-trait) covariance across sex - fitEqns')}}
  
  # 7.2 Can the correlations DZ twins be constrained? DOS = DZ (QUALITATIVE differences)
  if (verbose) {print('Checking the equaivalence of cross-twin (cross-trait) covariance between DZO and DZS...')}
  
  modelEqls = mxModel(fitEqns, name="E_quali")
  modelEqls = omxSetParameters(modelEqls, label=c("covDZs", "covDZo21"), free=TRUE, values=.1, newlabels='covDZ')
  
  fitEqls   = mxRun(modelEqls, intervals=F)
  submodels = c(submodels, list(fitEqls=fitEqls))
  
  if (mxCompare(fitSAT, fitEqls)[2, 'p'] >= 0.01) { # extract twin correlations
    cor_pars_models = c(fitEqls$MZf.corMZf$result[2,1], fitEqls$DZf.corDZf$result[2,1])
    best_model = fitEqls
  } else {if (verbose) {print('Significant difference in cross-twin (cross-trait) covariance between DZO and DZS - fitEqls')}}
  
  SAT_comp_table = mxCompare(fitSAT, submodels)
  cor_list = c(best_model$MZf.corMZf$result[1, 2], best_model$DZf.corDZf$result[1, 2])
  
  return(list(comp_table=SAT_comp_table, cor_list=cor_pars_models,
              best_model=best_model, models=c(list(fitSAT=fitSAT), submodels)))
}

twin_model_uni = function(data_wide, var, cor_list, code_mz, code_dzs, code_dzo,
                          cov_var_age=NA, cov_var_sex=NA, cov_other=NA, sep='',
                          start_mean_adjust=-0.1, start_var_adjust=-0.1,
                          svPa=0.2, svPe=0.5) {
  
  # arguments:
  #           data_wide = twin data in wide format
  #           var = your outcome variable without twin-identifier, type: string
  #           code_mz, code_dzs, code_dzo = the coding for MZ, DZS, and DZO twins
  #           cov_var_age = the variable name of age. Twins share the same age, so only input the variable name for twin1
  #           cov_var_sex = the variable name of sex without twin-identifier
  #           cov_other   = the variable name of an extra covariate; NOT TESTED YET, USE WITH CAUTION
  #           sep = the string separating variable name and twin-identifier, i.e., for c('x1', 'x2'), sep=''
  #           cor_list = the list of cross-twin (cross-trait) correlations returned by Function "model_saturated"
  #           start_mean_adjust = how to adjust the observed mean to get the starting value for mean
  #           start_var_adjust  = how to adjust the observed variance to get the starting value for variance
  #           svPa, svPe = the starting values for A and E component (standardized variance), respectively.
  # output:  
  #           table_list = the full comparison list
  #           single_fits = the individual fit models
  
  model_start = 'ACE' # start with ACE model by default
  if (cor_list[1]/cor_list[2] > 2) { # if corMZ > 2*corDZ, choose ADE model
    model_start = 'ADE'
  }
  
  # Prepare before modeling ####################################################
  # select variables for modeling
  vars = c(var) # list of variables names
  nv   = 1      # number of variables
  ntv  = nv*2   # number of total variables
  
  var1 = paste(var, 1, sep=sep) # variable name for twin1 in data_wide
  var2 = paste(var, 2, sep=sep) # variable name for twin2 in data_wide
  selVars = c(var1, var2)
  
  # select covariates
  covVars = c()
  ## age
  if (!is.na(cov_var_age)) {
    # change colname to 'age' for cov_var_age
    names(data_wide)[names(data_wide) == cov_var_age] = 'age'
    cov_var_age = 'age'
    covVars     = c(covVars, 'age') # add age to covVars
  }
  ## sex
  if (!is.na(cov_var_sex)) {
    covVars = c(covVars, paste(cov_var_sex, c(rep(1, nv), rep(2, nv)), sep=sep))
  }
  ## another cov
  if (!is.na(cov_other)) {
    covVars = c(covVars, paste(cov_other, c(rep(1, nv), rep(2, nv)), sep=sep))
  }
  
  # remove rows with missing values
  nrows_before = nrow(data_wide)
  data_wide    = data_wide[complete.cases(data_wide[, c(selVars, covVars)]), ]
  nrows_change = nrows_before - nrow(data_wide)
  if (nrows_change > 0) {cat(nrows_change, 'rows missing var or covs have been removed.\n')}
  
  # subset families of different zygosity values
  mzData = subset(data_wide, zyg1==code_mz , c(selVars, covVars))
  dzData = subset(data_wide, zyg1==code_dzs | zyg2==code_dzo, c(selVars, covVars))
  
  # set the starting values
  start_mean_ref = mean(c(data_wide[, selVars[1]], c(data_wide[, selVars[2]])), na.rm=T)
  svMe = start_mean_ref-start_mean_adjust  # start value for means
  svPa = svPa                # start value for variance component A, C and D
  svPe = svPe                # start value for variance component E
  
  # Construct model ############################################################
  # create matrices for covariates and linear regression coefficients ----------
  # age
  if (!is.na(cov_var_age)) {
    defAge   = mxMatrix(type="Full", nrow=1, ncol=1, free=F, labels=c(paste0('data.', cov_var_age)), name="defAge")
    pathAge = mxMatrix(type="Full", nrow=1, ncol=1, free=T, values=0.01, label="bAge1", name="bAge")
  }
  # sex
  if (!is.na(cov_var_sex)) {
    defSex1 = mxMatrix(type="Full", nrow=1, ncol=1, free=F, labels=c(paste0('data.', cov_var_sex, 1)), name="defSex1")
    defSex2 = mxMatrix(type="Full", nrow=1, ncol=1, free=F, labels=c(paste0('data.', cov_var_sex, 2)), name="defSex2")
    pathSex = mxMatrix(type="Full", nrow=1, ncol=1, free=T, values=0.01, label="bSex1", name="bSex")
  }
  # cov_other
  if (!is.na(cov_other)) {
    ## covariate data in twin 1
    name_cov1  = paste0('def_', cov_other, 1)
    label_cov1 = paste0('data.', cov_other, 1)
    ## covariate data in twin 2
    name_cov2  = paste0('def_', cov_other, 2)
    label_cov2 = paste0('data.', cov_other, 2)
    
    ## effect on the phenotype
    nameB_cov  = paste0('b_', cov_other, 1)
    labelB_cov = paste0('b_', cov_other)
    
    def_cov1  = mxMatrix(type="Full", nrow=1, ncol=1, free=F, labels=c(label_cov1), name=name_cov1)
    def_cov2  = mxMatrix(type="Full", nrow=1, ncol=1, free=F, labels=c(label_cov2), name=name_cov2)
    pathB_cov = mxMatrix(type="Full", nrow=1, ncol=1, free=T, values=0.01, label=labelB_cov, name=nameB_cov)
  }
  
  # create algebra for expected mean matrices ----------------------------------
  meanG = mxMatrix(type="Full", nrow=1, ncol=ntv, free=T, values=svMe, labels=c("meanSAT", "meanopt"), name="meanG")
  
  ## expression for covariate algebra
  if (length(covVars) != 0) {
    expre_G     = 'meanG'
    expre_age   = ''
    expre_sex   = ''
    expre_other = ''
    if (!is.na(cov_var_age)) {expre_age = '+ cbind(defAge%*%bAge, defAge%*%bAge)' }
    if (!is.na(cov_var_sex)) {expre_sex = '+ cbind(defSex1%*%bSex, defSex2%*%bSex)'}
    if (!is.na(cov_other)) {
      expre_other = extend_algebra_expression('', list(c(nameB_cov, name_cov1), c(nameB_cov, name_cov2)))
    }
    expre_G  = paste(expre_G, expre_age, expre_sex, expre_other, sep=' ')
    expMeanG = mxAlgebraFromString(expre_G, name='expMeanG')
  }
  
  # Prepare model ##############################################################
  # matrices for variance components
  covA = mxMatrix(type="Symm", nrow=nv, ncol=nv, free=T, values=valDiag(svPa, nv),
                  label=labLower("VA", nv), name="VA")
  covE = mxMatrix(type="Symm", nrow=nv, ncol=nv, free=T, values=valDiag(svPe, nv),
                  label=labLower("VE", nv), name="VE")
  covX = mxMatrix(type="Symm", nrow=nv, ncol=nv, free=T, values=valDiag(svPe, nv),
                  label=labLower("VX", nv), name="VX") # either covC or covD
  
  # algebra for expected variance/covariance matrices in MZ & DZ twins
  # Total covariance
  covP  = mxAlgebra(expression=VA+VX+VE, name="V")
  ## covariance in MZ and DZ twins
  covMZ = mxAlgebra(expression=VA+VX, name="cMZ")
  covDZ = mxAlgebra(expression=0.5%x%VA+VX, name="cDZ") # ACE model by default
  if (model_start == 'ADE') {
    covDZ = mxAlgebra(expression=0.5%x%VA+0.25%x%VX, name="cDZ") # ADE model
  }
  
  # expected covariance matrices
  expCovMZ = mxAlgebra(expression=rbind(cbind(V, cMZ),
                                        cbind(t(cMZ), V)), name="expCovMZ")
  expCovDZ = mxAlgebra(expression=rbind(cbind(V, cDZ),
                                        cbind(t(cDZ), V)), name="expCovDZ")
  
  # data objects for multiple groups
  dataMZ = mxData(observed=mzData, type="raw")
  dataDZ = mxData(observed=dzData, type="raw")
  
  # expectation objects for multiple groups
  funML = mxFitFunctionML()
  expMZ = mxExpectationNormal(covariance="expCovMZ", means="expMeanG", dimnames=selVars)
  expDZ = mxExpectationNormal(covariance="expCovDZ", means="expMeanG", dimnames=selVars)
  
  # model objects for multiple groups
  pars = list(meanG, covA, covX, covE, covP)
  defs = list()
  
  ## add covariate object when necessary
  if (!is.na(cov_var_age)) {
    pars = c(pars, list(pathAge))
    defs = c(defs, list(defAge))
  }
  if (!is.na(cov_var_sex)) {
    pars = c(pars, list(pathSex))
    defs = c(defs, list(defSex1, defSex2))
  }
  if (!is.na(cov_other)) {
    pars = c(pars, list(pathB_cov))
    defs = c(defs, list(def_cov1, def_cov2))
  }
  
  modelMZ = mxModel(pars, defs, expMeanG, covMZ, expCovMZ, dataMZ, expMZ, funML, name="MZ") 
  modelDZ = mxModel(pars, defs, expMeanG, covDZ, expCovDZ, dataDZ, expDZ, funML, name="DZ")
  multi   = mxFitFunctionMultigroup(c("MZ","DZ"))
  
  # algebra for standardization 
  matI = mxMatrix(type="Iden", nrow=nv, ncol=nv, name="I")
  
  # algebra for variance Components (formatting output)
  ## pre-standardized variance components
  rowUV = rep('UV', nv)
  colUV = rep(c('VA', 'VX', 'VE'), each=nv)
  estUV = mxAlgebra(expression=cbind(VA, VX, VE), name="UV", dimnames=list(rowUV, colUV))
  
  # standardized variance components
  rowSV = rep('SV', nv)
  colSV = rep(c('SA', 'SX', 'SE'), each=nv)
  estSV = mxAlgebra(expression=cbind(VA/V, VX/V, VE/V), name="SV", dimnames=list(rowSV, colSV))
  
  # confidence interval objects
  ciUV = mxCI(c("UV"))
  ciSV = mxCI(c("SV"))
  
  # ACE/ADE Model with Confidence Intervals
  calc      = list(matI, estUV, estSV, ciSV)
  modelAXE = mxModel("AXEvc", pars, modelMZ, modelDZ, multi, calc)
  
  # Fit models #################################################################
  #1. ACE/ADE model
  fitAXE = mxRun(modelAXE, intervals=T)
  sumAXE = summary(fitAXE)
  
  #2. AE model (Drop C/D component)
  modelAE = mxModel(fitAXE, name="twoAEvc")
  modelAE = omxSetParameters(modelAE, labels=labLower("VX", nv), free=F, values=0)
  fitAE   = mxTryHard(modelAE, intervals=T)
  submodels = list(fitAE=fitAE)
  
  #3. CE/DE model
  if (model_start == 'ACE') {
    # construction !!!
    modelCE = mxModel(fitAXE, name="twoCEvc")
    modelCE = omxSetParameters(modelCE, labels=labLower("VA", nv), free=F, values=0)
    # modelCE = omxSetParameters(modelCE, labels=labLower("VX", nv), free=T, values=.6)
    fitCE   = mxRun(modelCE, intervals=T)
    submodels = c(submodels, list(fitCE=fitCE))
  } else {
    # construction !!!
    modelDE = mxModel(fitAXE, name="twoDEvc")
    modelDE = omxSetParameters(modelDE, labels=labLower("VA", nv), free=F, values=0)
    fitDE   = mxRun(modelDE, intervals=T)
    submodels = c(submodels, list(fitDE=fitDE))
  }
  
  #4. E model
  modelE = mxModel(fitAXE, name="twoEvc")
  modelE = omxSetParameters(modelE, labels=labLower("VA", nv), free=F, values=0)
  modelE = omxSetParameters(modelE, labels=labLower("VX", nv), free=F, values=0)
  fitE   = mxRun(modelE, intervals=T)
  submodels = c(submodels, list(fitE=fitE))
  
  table_list = mxCompare(fitAXE, submodels)
  if (model_start == 'ACE') {
    single_fits = c(fitACE=fitAXE, submodels)
  } else {
    single_fits = c(fitADE=fitAXE, submodels)
  }
  
  return(list(table_list=table_list, single_fits=single_fits))
}