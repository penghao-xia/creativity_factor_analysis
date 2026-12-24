twin_sat_multi = function(data_wide, cols_var, code_mz, code_dzs, code_dzo,
                          code_female, code_male, control_age=F, cov_other=NA, sep='',
                          start_mean_adjust=-0.1, start_var_adjust=-0.1,
                          extraTries=20, verbose=F) {
  
  # arguments:
  #           data_wide = twin data in wide format
  #           col_x = your exposure variable, type: string
  #           col_y = your outcome variable, type: string
  #           code_mz, code_dzs, code_dzo = the coding for MZ, DZS, and DZO twins
  #           cov_var_age = the variable name of age. Twins share the same age, so only input the variable name for twin1
  #           cov_var_sex = the variable name of sex without twin-identifier
  #           cov_other   = the variable name of an extra covariate; NOT TESTED YET, USE WITH CAUTION
  #           sep = the string separating variable name and twin-identifier, i.e., for c('x1', 'x2'), sep=''
  #           start_mean_adjust = how to adjust the observed mean to get the starting value for mean
  #           start_var_adjust  = how to adjust the observed variance to get the starting value for variance
  
  # lists of variables
  vars1 = paste0(cols_var, 1, sep=sep)
  vars2 = paste0(cols_var, 2, sep=sep)
  covs1 = c()
  covs2 = c()
  
  covs_all = c()
  if (control_age) {
    covs_all = c(covs_all, 'age1')
  }
  if (!is.na(cov_other)) {
    covs1 = c(covs1, paste0(cov_other, 1, sep=sep))
    covs2 = c(covs2, paste0(cov_other, 2, sep=sep))
    covs_all = c(covs_all, covs1, covs2)
  }
  
  # separate twin data
  data_sets = separate_twin_data(data_wide, cols_zyg=c('zyg1', 'zyg2'),
                                 cols_sex=c('sex1', 'sex2'), cols_vars=c(vars1, vars2, covs_all),
                                 mz=code_mz, dzs=code_dzs, dzo=code_dzo, female=code_female, male=code_male)
  
  mzfData = uniform_colname(data_sets$mzfData, vars1, vars2, covs_all)
  mzmData = uniform_colname(data_sets$mzmData, vars1, vars2, covs_all)
  dzfData = uniform_colname(data_sets$dzfData, vars1, vars2, covs_all)
  dzmData = uniform_colname(data_sets$dzmData, vars1, vars2, covs_all)
  dzoData = uniform_colname(data_sets$dzoData, vars1, vars2, covs_all)
  
  # rename vars
  vars  = paste0('v', seq(length(cols_var)))
  vars1 = paste0('t1', vars)
  vars2 = paste0('t2', vars)
  
  # number of variable
  if (length(vars1) != length(vars2)) {stop('Unequal lengths between vars1 & vars2!')}
  nv  = length(vars1)
  ntv = length(vars1) + length(vars2)
  selVars = c(vars1, vars2)
  
  # get the starting values for means and variances
  # get the means and (co)variances for variables
  summary_vars = summerize_vars(list_data=list(mzfData, mzmData, dzfData, dzmData, dzoData),
                                vars, vars1, vars2)
  
  
  # set starting values of mean and (co)variance #################################
  svMean = unname(summary_vars$means - start_mean_adjust)
  svCovs = unname(estimat_svCovs(summary_vars$covs_wide, summary_vars$covs_long,
                                 start_var_adjust=start_var_adjust))
  
  
  # drop rows with missing values
  mzfData = na.exclude(mzfData)
  mzmData = na.exclude(mzmData)
  dzfData = na.exclude(dzfData)
  dzmData = na.exclude(dzmData)
  dzoData = na.exclude(dzoData)
  
  ################################################################################
  ####                            Saturated Model                              ###
  ################################################################################
  mzfSatLabs = label_covs(c(vars1, vars2), prefix='mzfCov')
  mzmSatLabs = label_covs(c(vars1, vars2), prefix='mzmCov')
  dzfSatLabs = label_covs(c(vars1, vars2), prefix='dzfCov')
  dzmSatLabs = label_covs(c(vars1, vars2), prefix='dzmCov')
  dzoSatLabs = label_covs(c(vars1, vars2), prefix='dzoCov')
  
  # -------|---------|---------|---------|---------|---------|---------|
  # Algebra for expected Mean Matrices in MZ & DZ twins
  meanMZf = mxMatrix(type="Full", nrow=1, ncol=ntv, free=T, values=svMean,
                     labels=paste0("mzfMu_", selVars), name="meanMZf")
  meanMZm = mxMatrix(type="Full", nrow=1, ncol=ntv, free=T, values=svMean,
                     labels=paste0("mzmMu_", selVars), name="meanMZm")
  meanDZf = mxMatrix(type="Full", nrow=1, ncol=ntv, free=T, values=svMean,
                     labels=paste0("dzfMu_", selVars), name="meanDZf")
  meanDZm = mxMatrix(type="Full", nrow=1, ncol=ntv, free=T, values=svMean,
                     labels=paste0("dzmMu_", selVars), name="meanDZm")
  meanDZo = mxMatrix(type="Full", nrow=1, ncol=ntv, free=T, values=svMean,
                     labels=paste0("dzoMu_", selVars), name="meanDZo")
  
  # Constructing: covariates --------------------------------------------
  if (control_age) {
    if (!is.na(cov_other)) {
      generate_covars_mxMatrix_and_mxAlgebra_expressions(vars=vars, covars=c('age1', cov_other),
                                                         covars_same_across_twins=c('age1'))
    }
    else {
      generate_covars_mxMatrix_and_mxAlgebra_expressions(vars=vars, covars=c('age1'),
                                                         covars_same_across_twins=c('age1'))
    }
  }
  
  #
  expMeanMZf = mxAlgebraFromString(expre_mzf, name="expMeanMZf")
  expMeanDZf = mxAlgebraFromString(expre_dzf, name="expMeanDZf")
  expMeanMZm = mxAlgebraFromString(expre_mzm, name="expMeanMZm")
  expMeanDZm = mxAlgebraFromString(expre_dzm, name="expMeanDZm")
  expMeanDZo = mxAlgebraFromString(expre_dzo, name="expMeanDZo")
  
  # End -----------------------------------------------------------------
  
  # Algebra for expected Variance/Covariance Matrices in MZ & DZ twins
  covMZf = mxMatrix(type="Symm", nrow=ntv, ncol=ntv, free=T, , labels=mzfSatLabs,
                    values=svCovs, name="expCovMZf")
  covMZm = mxMatrix(type="Symm", nrow=ntv, ncol=ntv, free=T, , labels=mzmSatLabs,
                    values=svCovs, name="expCovMZm")
  covDZf = mxMatrix(type="Symm", nrow=ntv, ncol=ntv, free=T, , labels=dzfSatLabs,
                    values=svCovs, name="expCovDZf")
  covDZm = mxMatrix(type="Symm", nrow=ntv, ncol=ntv, free=T, , labels=dzmSatLabs,
                    values=svCovs, name="expCovDZm")
  covDZo = mxMatrix(type="Symm", nrow=ntv, ncol=ntv, free=T, , labels=dzoSatLabs,
                    values=svCovs, name="expCovDZo")
  
  # # create correlation matrices cov2cor ----------------------------------------
  corMZf = mxAlgebra(cov2cor(expCovMZf), name="corMZf")
  corDZf = mxAlgebra(cov2cor(expCovDZf), name="corDZf")
  corMZm = mxAlgebra(cov2cor(expCovMZm), name="corMZm")
  corDZm = mxAlgebra(cov2cor(expCovDZm), name="corDZm")
  corDZo = mxAlgebra(cov2cor(expCovDZo), name="corDZo")
  
  # Data objects for Multiple Groups
  dataMZf = mxData(observed=mzfData, type="raw")
  dataMZm = mxData(observed=mzmData, type="raw")
  dataDZf = mxData(observed=dzfData, type="raw")
  dataDZm = mxData(observed=dzmData, type="raw")
  dataDZo = mxData(observed=dzoData, type="raw")
  
  # Objective objects for Multiple Groups
  objMZf = mxExpectationNormal(covariance="expCovMZf", means="expMeanMZf", dimnames=selVars)
  objMZm = mxExpectationNormal(covariance="expCovMZm", means="expMeanMZm", dimnames=selVars)
  objDZf = mxExpectationNormal(covariance="expCovDZf", means="expMeanDZf", dimnames=selVars)
  objDZm = mxExpectationNormal(covariance="expCovDZm", means="expMeanDZm", dimnames=selVars)
  objDZo = mxExpectationNormal(covariance="expCovDZo", means="expMeanDZo", dimnames=selVars)
  fun    = mxFitFunctionML()
  
  #Building the MZ and DZ models
  MZf = mxModel("MZf", pars, defs, meanMZf, expMeanMZf, covMZf, corMZf, dataMZf, objMZf, fun)
  MZm = mxModel("MZm", pars, defs, meanMZm, expMeanMZm, covMZm, corMZm, dataMZm, objMZm, fun)
  DZf = mxModel("DZf", pars, defs, meanDZf, expMeanDZf, covDZf, corDZf, dataDZf, objDZf, fun)
  DZm = mxModel("DZm", pars, defs, meanDZm, expMeanDZm, covDZm, corDZm, dataDZm, objDZm, fun)
  DZo = mxModel("DZo", pars, defs, meanDZo, expMeanDZo, covDZo, corDZo, dataDZo, objDZo, fun)
  
  # Combining the MZ and DZ models into a single multiple group model
  SatFun = mxFitFunctionMultigroup(c("MZf", "MZm", "DZf", "DZm", "DZo"))
  Sat    = mxModel("Sat", pars, MZf, MZm, DZf, DZm, DZo, fun, SatFun)
  
  # RUN SATURATED MODEL
  if (verbose) {print('Fitting the saturated model...')}
  satFit = mxTryHard(Sat, extraTries=extraTries)
  
  sat_model = satFit
  best_model = satFit
  cor_ctct = list(mz=best_model$MZf$corMZf$result[(nv+1):(2*nv), 1:nv],
                  dz=best_model$DZf$corDZf$result[(nv+1):(2*nv), 1:nv])
  submodels = c()
  
  ################################################################################
  ####  Significance of covariate Age ############################################
  ################################################################################
  if (control_age) {
    modelAge = mxModel(satFit, name='noAge')
    labels_b_age = c(paste0('bf_age1_v', 1:nv, 1:nv), paste0('bm_age1_v', 1:nv, 1:nv))
    modelAge = omxSetParameters(modelAge, label=labels_b_age, free=F, values=0)
    fitAge = mxTryHard(modelAge, extraTries=extraTries)
    submodels = c(submodels, fitAge=fitAge)
  }
  
  
  ################################################################################
  ####  Significance of another covariate ########################################
  ################################################################################
  if (!is.na(cov_other)) {
    modelOther = mxModel(satFit, name='noOtherCov')
    labels_b_other = c(paste0(sprintf('bf_%s_v', cov_other), 1:nv, 1:nv),
                       paste0(sprintf('bm_%s_v', cov_other), 1:nv, 1:nv))
    modelOther = omxSetParameters(modelOther, label=labels_b_other, free=F, values=0)
    fitOther = mxTryHard(modelOther, extraTries=extraTries)
    submodels = c(submodels, fitOthe=fitOther)
  }
  
  
  ################################################################################
  ####  Equal Means, Variances and within Person Covariances across twin order ###
  ################################################################################
  # Constrain expected Means, Variances, and within-twin Covariance to be equal across twin order
  ## the upper-left block to be the same as the lower-right block
  
  # extract cov labels for twin 1 & 2
  block_twin1 = list(seq(1, length(vars)), seq(1, length(vars)))
  block_twin2 = list(seq(length(vars)+1, length(vars)*2), seq(length(vars)+1, length(vars)*2))
  blocks_to_constrain = list(block_twin1, block_twin2)
  
  mzfCovLab = label_covs(vars, prefix='mzfCov', ctct_across_twin=F)
  mzmCovLab = label_covs(vars, prefix='mzmCov', ctct_across_twin=F)
  dzfCovLab = label_covs(vars, prefix='dzfCov', ctct_across_twin=F)
  dzmCovLab = label_covs(vars, prefix='dzmCov', ctct_across_twin=F)
  
  ## matrices of old labels
  mzf2SatLabs = constrain_matrix(mzfSatLabs, blocks_to_constrain, matrix_aim=mzfCovLab)
  mzm2SatLabs = constrain_matrix(mzmSatLabs, blocks_to_constrain, matrix_aim=mzmCovLab)
  dzf2SatLabs = constrain_matrix(dzfSatLabs, blocks_to_constrain, matrix_aim=dzfCovLab)
  dzm2SatLabs = constrain_matrix(dzmSatLabs, blocks_to_constrain, matrix_aim=dzmCovLab)
  
  # equal means
  eqMeVaTwinModel = mxModel(satFit, name="eqTwin")
  eqMeVaTwinModel = omxSetParameters(eqMeVaTwinModel, label=paste0("mzfMu_", selVars),
                                     free=T, values=svMean, newlabels=paste0("mzfMuV", seq(length(vars))))
  eqMeVaTwinModel = omxSetParameters(eqMeVaTwinModel, label=paste0("mzmMu_", selVars),
                                     free=T, values=svMean, newlabels=paste0("mzmMuV", seq(length(vars))))
  eqMeVaTwinModel = omxSetParameters(eqMeVaTwinModel, label=paste0("dzfMu_", selVars),
                                     free=T, values=svMean, newlabels=paste0("dzfMuV", seq(length(vars))))
  eqMeVaTwinModel = omxSetParameters(eqMeVaTwinModel, label=paste0("dzmMu_", selVars),
                                     free=T, values=svMean, newlabels=paste0("dzmMuV", seq(length(vars))))
  
  # force twin2 cov to be equal to twin1 cov
  eqMeVaTwinModel = omxSetParameters(eqMeVaTwinModel, label=mzfSatLabs, free=T,
                                     values=svCovs, newlabels=mzf2SatLabs)
  eqMeVaTwinModel = omxSetParameters(eqMeVaTwinModel, label=mzmSatLabs, free=T,
                                     values=svCovs, newlabels=mzm2SatLabs)
  eqMeVaTwinModel = omxSetParameters(eqMeVaTwinModel, label=dzfSatLabs, free=T,
                                     values=svCovs, newlabels=dzf2SatLabs)
  eqMeVaTwinModel = omxSetParameters(eqMeVaTwinModel, label=dzmSatLabs, free=T,
                                     values=svCovs, newlabels=dzm2SatLabs)
  
  eqMeVaTwinFit = mxTryHard(eqMeVaTwinModel, extraTries=extraTries)
  submodels = c(submodels, eqMeVaTwinFit=eqMeVaTwinFit)
  
  if (mxCompare(satFit, eqMeVaTwinFit)[2, 'p'] >= 0.01) { # extract twin correlations
    best_model = eqMeVaTwinFit
    cor_ctct = list(mz=best_model$MZf$corMZf$result[(nv+1):(2*nv), 1:nv],
                    dz=best_model$DZf$corDZf$result[(nv+1):(2*nv), 1:nv])
  } else {if (verbose) {print('Significant cross-twin difference in means, variance, or in-person covariance')}}
  
  ################################################################################
  ####   Equal Means, Variances and within Person Covariances across Zygosity  ###
  ################################################################################
  
  # Constrain expected Means and Variances to be equal across twin order and zygosity
  fCov = label_covs(vars, prefix='fCov', ctct_across_twin=F)
  mCov = label_covs(vars, prefix='mCov', ctct_across_twin=F)
  
  mzf3SatLabs = constrain_matrix(mzf2SatLabs, blocks_to_constrain, matrix_aim=fCov)
  mzm3SatLabs = constrain_matrix(mzm2SatLabs, blocks_to_constrain, matrix_aim=mCov)
  dzf3SatLabs = constrain_matrix(dzf2SatLabs, blocks_to_constrain, matrix_aim=fCov)
  dzm3SatLabs = constrain_matrix(dzm2SatLabs, blocks_to_constrain, matrix_aim=mCov)
  
  # equal means
  eqMeVaZygModel = mxModel(eqMeVaTwinFit, name="eqZyg")
  eqMeVaZygModel = omxSetParameters(eqMeVaZygModel, labels=paste0("mzfMuV", 1:length(vars)),
                                    free=T, values=svMean, newlabels=paste0("fMuV", 1:length(vars)))
  eqMeVaZygModel = omxSetParameters(eqMeVaZygModel, labels=paste0("mzmMuV", 1:length(vars)),
                                    free=T, values=svMean, newlabels=paste0("mMuV", 1:length(vars)))
  eqMeVaZygModel = omxSetParameters(eqMeVaZygModel, labels=paste0("dzfMuV", 1:length(vars)),
                                    free=T, values=svMean, newlabels=paste0("fMuV", 1:length(vars)))
  eqMeVaZygModel = omxSetParameters(eqMeVaZygModel, labels=paste0("dzmMuV", 1:length(vars)),
                                    free=T, values=svMean, newlabels=paste0("mMuV", 1:length(vars)))
  
  # equal variances
  eqMeVaZygModel = omxSetParameters(eqMeVaZygModel, labels=mzf2SatLabs, free=T,
                                    values=svCovs, newlabels=mzf3SatLabs)
  eqMeVaZygModel = omxSetParameters(eqMeVaZygModel, labels=mzm2SatLabs, free=T,
                                    values=svCovs, newlabels=mzm3SatLabs)
  eqMeVaZygModel = omxSetParameters(eqMeVaZygModel, labels=dzf2SatLabs, free=T,
                                    values=svCovs, newlabels=dzf3SatLabs)
  eqMeVaZygModel = omxSetParameters(eqMeVaZygModel, labels=dzm2SatLabs, free=T,
                                    values=svCovs, newlabels=dzm3SatLabs)
  
  eqMeVaZygFit = mxTryHard(eqMeVaZygModel, extraTries=extraTries)
  submodels = c(submodels, eqMeVaZygFit=eqMeVaZygFit)
  
  if (mxCompare(satFit, eqMeVaZygFit)[2, 'p'] >= 0.01) { # extract twin correlations
    best_model = eqMeVaZygFit
    cor_ctct = list(mz=best_model$MZf$corMZf$result[(nv+1):(2*nv), 1:nv],
                    dz=best_model$DZf$corDZf$result[(nv+1):(2*nv), 1:nv])
  } else {if (verbose) {print('Significant cross-zygosity (no DZO) difference in means, variance, or in-person covariance')}}
  
  ################################################################################
  ####   Equal Means, Variances and within Person Covariances across Zygosity, and SS/SO
  ################################################################################
  
  dzo3SatLabs = constrain_matrix(dzoSatLabs, list(block_twin1), matrix_aim=fCov)
  dzo3SatLabs = constrain_matrix(dzo3SatLabs, list(block_twin2), matrix_aim=mCov)
  
  # equal means
  eqMeVaSOModel = mxModel(eqMeVaZygModel, name="eqSO")
  eqMeVaSOModel = omxSetParameters(eqMeVaSOModel, label=paste0("dzoMu_", vars1),
                                   free=T, values=svMean, newlabels=paste0("fMuV", 1:length(vars)))
  eqMeVaSOModel = omxSetParameters(eqMeVaSOModel, label=paste0("dzoMu_", vars2),
                                   free=T, values=svMean, newlabels=paste0("mMuV", 1:length(vars)))
  # equal variances
  eqMeVaSOModel = omxSetParameters(eqMeVaSOModel, labels=dzoSatLabs, free=T,
                                   values=svCovs, newlabels=dzo3SatLabs)
  
  eqMeVaSOFit = mxTryHard(eqMeVaSOModel, extraTries=extraTries)
  submodels = c(submodels, eqMeVaSOFit=eqMeVaSOFit)
  
  if (mxCompare(satFit, eqMeVaSOFit)[2, 'p'] >= 0.01) { # extract twin correlations
    best_model = eqMeVaSOFit
    cor_ctct = list(mz=best_model$MZf$corMZf$result[(nv+1):(2*nv), 1:nv],
                    dz=best_model$DZf$corDZf$result[(nv+1):(2*nv), 1:nv])
  } else {if (verbose) {print('Significant DZS-DZO difference in means, variance, or in-person covariance')}}
  
  
  ################################################################################
  ####   Equal Means, Variances and within Person Covariances across Zygosity and Sex
  ################################################################################
  
  # Constrain expected Means and Variances to be equal across twin order, zygosity, and sex
  Cov = label_covs(vars, prefix='Cov', ctct_across_twin=F)
  
  mzf4SatLabs = constrain_matrix(mzf3SatLabs, blocks_to_constrain, matrix_aim=Cov)
  mzm4SatLabs = constrain_matrix(mzm3SatLabs, blocks_to_constrain, matrix_aim=Cov)
  
  # equal means
  eqMeVaSexModel = mxModel(eqMeVaSOFit, name="eqSex")
  eqMeVaSexModel = omxSetParameters(eqMeVaSexModel, labels=paste0("fMuV", 1:length(vars)),
                                    free=T, values=svMean, newlabels=paste0("MuV", 1:length(vars)))
  eqMeVaSexModel = omxSetParameters(eqMeVaSexModel, labels=paste0("mMuV", 1:length(vars)),
                                    free=T, values=svMean, newlabels=paste0("MuV", 1:length(vars)))
  
  # equal covariances
  eqMeVaSexModel = omxSetParameters(eqMeVaSexModel, labels=mzf3SatLabs, free=T,
                                    values=svCovs, newlabels=mzf4SatLabs)
  eqMeVaSexModel = omxSetParameters(eqMeVaSexModel, labels=mzm3SatLabs, free=T,
                                    values=svCovs, newlabels=mzm4SatLabs)
  # I don't know why it only works when setting lables of mzf and mzm matrix, not dzf and dzm, or just dzo
  ## but anyway it successfully changed the covariance lables, which can be verified in
  ##eqMeVaSexModel$DZo$expCovDZo$labels
  
  eqMeVaSexFit = mxTryHard(eqMeVaSexModel, extraTries=extraTries)
  submodels = c(submodels, eqMeVaSexFit=eqMeVaSexFit)
  
  if (mxCompare(satFit, eqMeVaSexFit)[2, 'p'] >= 0.01) { # extract twin correlations
    best_model = eqMeVaSexFit
    cor_ctct = list(mz=best_model$MZf$corMZf$result[1:nv, (nv+1):(2*nv)],
                    dz=best_model$DZf$corDZf$result[1:nv, (nv+1):(2*nv)])
  } else {if (verbose) {print('Significant cross-sex difference in means, variance, or in-person covariance')}}
  
  SAT_comp_table = mxCompare(satFit, submodels)
  
  ################################################################################
  ####  Equal ctct covariances across sex ########################################
  ################################################################################
  # test = mzfSatLabs[(nv+1):nv, 1:nv]
  # block_twin1 = list(seq(1, length(vars)), seq(1, length(vars)))
  # block_twin2 = list(seq(length(vars)+1, length(vars)*2), seq(length(vars)+1, length(vars)*2))
  # Quantitative sex difference
  # assuming CTCT correlations are the same across twins
  ctctLables_mzf = mzf3SatLabs[lower_left_bottom(mzf3SatLabs)]
  ctctLables_dzf = dzf3SatLabs[lower_left_bottom(dzf3SatLabs)]
  ctctLables_mzm = mzm3SatLabs[lower_left_bottom(mzm3SatLabs)]
  ctctLables_dzm = dzm3SatLabs[lower_left_bottom(dzm3SatLabs)]
  
  eQuantiModel = mxModel(eqMeVaSOModel, name="E_quanti")
  eQuantiModel = omxSetParameters(eQuantiModel, label=c(ctctLables_mzf, ctctLables_mzm), free=T,
                                  values=0, newlabels=ctctLables_mzf)
  eQuantiModel = omxSetParameters(eQuantiModel, label=c(ctctLables_dzf, ctctLables_dzm), free=T,
                                  values=0, newlabels=ctctLables_dzf)
  eQuantiFit = mxTryHard(eQuantiModel, extraTries=extraTries)
  submodels = c(submodels, eQuantiFit=eQuantiFit)
  
  if (mxCompare(satFit, eQuantiFit)[2, 'p'] >= 0.01) { # extract twin correlations
    best_model = eQuantiFit
    cor_ctct = list(mz=best_model$MZf$corMZf$result[1:nv, (nv+1):(2*nv)],
                    dz=best_model$DZf$corDZf$result[1:nv, (nv+1):(2*nv)])
  } else {if (verbose) {print('Significant cross-sex difference in cross-twin-cross-trait covariances')}}
  
  # Qualitative sex difference
  ctctLables_dzo = dzo3SatLabs[lower_left_bottom(dzo3SatLabs)]
  eQualiModel = mxModel(eQuantiModel, name="E_quali")
  eQualiModel = omxSetParameters(eQualiModel, label=c(ctctLables_dzf, ctctLables_dzo), free=T,
                                 values=0, newlabels=ctctLables_dzf)
  eQualiFit = mxTryHard(eQualiModel, extraTries=extraTries)
  submodels = c(submodels, eQualiFit=eQualiFit)
  
  if (mxCompare(satFit, eQualiFit)[2, 'p'] >= 0.01) { # extract twin correlations
    best_model = eQualiFit
    cor_ctct = list(mz=best_model$MZf$corMZf$result[1:nv, (nv+1):(2*nv)],
                    dz=best_model$DZf$corDZf$result[1:nv, (nv+1):(2*nv)])
  } else {if (verbose) {print('Significant DZS-DZO difference in cross-twin-cross-trait covariances')}}
  
  SAT_comp_table = mxCompare(satFit, submodels)
  return(list(comp_table=SAT_comp_table, cor_ctct=cor_ctct,
              best_model=best_model, models=c(list(satFit=satFit), submodels)))
}

twin_axe_multi = function(data_wide, cols_vars, code_mz, code_dzs, code_dzo,
                          code_female, code_male, control_age=F, control_sex=F,
                          cov_other=NA, ACE=T, sep='', start_mean_adjust=-0.1,
                          extraTries=20, intervals=F, verbose=F) {
  
  # arguments:
  #           data_wide = twin data in wide format
  #           var = your outcome variable without twin-identifier, type: string
  #           code_mz, code_dzs, code_dzo = the coding for MZ, DZS, and DZO twins
  #           cov_var_age = the variable name of age. Twins share the same age, so only input the variable name for twin1
  #           cov_var_sex = the variable name of sex without twin-identifier
  #           cov_other   = the variable name of an extra covariate; NOT TESTED YET, USE WITH CAUTION
  #           ACE = T or F, run ACE or ADE modeling
  #           sep = the string separating variable name and twin-identifier, i.e., for c('x1', 'x2'), sep=''
  #           start_mean_adjust = how to adjust the observed mean to get the starting value for mean
  #           start_var_adjust  = how to adjust the observed variance to get the starting value for variance
  
  if (ACE) {
    start_model = 'ACE'
  } else {
    start_model = 'ADE'
  }
  
  vars  = cols_vars
  vars1 = paste0(vars, 1, sep=sep)
  vars2 = paste0(vars, 2, sep=sep)
  covs1 = c()
  covs2 = c()
  covars = c()
  
  covs_all = c()
  if (control_age) {
    covs_all = c(covs_all, 'age1')
    covars = c(covars, 'age1')
  }
  if (control_sex) {
    covs_all = c(covs_all, 'sex1', 'sex2')
    covars = c(covars, 'sex')
  }
  if (!is.na(cov_other)) {
    covs1 = c(covs1, paste0(cov_other, 1, sep=sep))
    covs2 = c(covs2, paste0(cov_other, 2, sep=sep))
    covs_all = c(covs_all, covs1, covs2)
    covars = c(covars, cov_other)
  }
  
  
  data_sets = separate_twin_data(data_wide, cols_zyg=c('zyg1', 'zyg2'),
                                 cols_sex=c('sex1', 'sex2'),
                                 cols_vars=c(vars1, vars2, covs_all),
                                 mz=code_mz, dzs=code_dzs, dzo=code_dzo,
                                 female=code_female, male=code_male)
  
  mzfData = uniform_colname(data_sets$mzfData, vars1, vars2, covs_all)
  mzmData = uniform_colname(data_sets$mzmData, vars1, vars2, covs_all)
  dzfData = uniform_colname(data_sets$dzfData, vars1, vars2, covs_all)
  dzmData = uniform_colname(data_sets$dzmData, vars1, vars2, covs_all)
  dzoData = uniform_colname(data_sets$dzoData, vars1, vars2, covs_all)
  
  # rename vars
  vars_old = vars
  vars  = paste0('v', seq(length(vars)))
  vars1 = paste0('t1', vars)
  vars2 = paste0('t2', vars)
  
  # number of variable
  nv  = length(vars1)
  ntv = length(vars1) + length(vars2)
  selVars = c(vars1, vars2)
  
  # set starting values --------------------------------------------------------
  # get the means and (co)variances for variables
  summary_vars = summerize_vars(list_data=list(mzfData, mzmData, dzfData, dzmData, dzoData),
                                vars, vars1, vars2)
  
  # set starting mean and variances
  # svCovs = unname(estimat_svCovs(summary_vars$covs_wide, summary_vars$covs_long,
  #                                start_var_adjust=start_var_adjust))
  
  svMe = unname(summary_vars$means - start_mean_adjust)
  svPa = 0.25 # start value for path coefficient
  svPe = 0.5  # start value for path coefficient for e
  
  # drop rows with missing values
  mzfData = na.exclude(mzfData)
  mzmData = na.exclude(mzmData)
  dzfData = na.exclude(dzfData)
  dzmData = na.exclude(dzmData)
  dzoData = na.exclude(dzoData)
  
  mzData = rbind(mzfData, mzmData)
  dzData = rbind(dzfData, dzmData, dzoData)
  
  # ACE/ADE model ----------------------------------------------------------------
  meanG = mxMatrix(type="Full", nrow=1, ncol=ntv, free=T, values=svMe,
                   labels=rep(paste0('mean_v', 1:nv), 2), name="meanG")
  if (length(covars) != 0) {
    generate_covars_mxMatrix_and_mxAlgebra_expressions_ACDE(vars=vars, covars=covars, expre_mean='meanG',
                                                            covars_same_across_twins=c('age1'))
    expMeanG = mxAlgebraFromString(expre_mean, name="expMeanG")
    pars_covs = c(pars, list(expMeanG))
  } else {
    defs = list()
    pars_covs = list()
  }
  
  
  # Create Matrices for Variance Components
  covA = mxMatrix(type="Symm", nrow=nv, ncol=nv, free=T, values=valDiag(svPa,nv),
                  label=labLower("VA",nv), name="VA") 
  covX = mxMatrix(type="Symm", nrow=nv, ncol=nv, free=T, values=valDiag(svPa,nv),
                  label=labLower("VX",nv), name="VX")
  covE = mxMatrix(type="Symm", nrow=nv, ncol=nv, free=T, values=valDiag(svPe,nv),
                  label=labLower("VE",nv), name="VE")
  
  # Create Algebra for expected Variance/Covariance Matrices in MZ & DZ twins
  covP  = mxAlgebra(expression=VA+VX+VE, name="V")
  covMZ = mxAlgebra(expression=VA+VX, name="cMZ")
  covDZ = mxAlgebra(expression=0.5%x%VA+VX, name="cDZ")
  if (start_model == 'ADE') {
    covDZ = mxAlgebra(expression=0.5%x%VA+0.25%x%VX, name="cDZ")
  }
  
  expCovMZ = mxAlgebra(expression=rbind(cbind(V, cMZ),
                                        cbind(t(cMZ), V)), name="expCovMZ")
  expCovDZ = mxAlgebra(expression=rbind(cbind(V, cDZ),
                                        cbind(t(cDZ), V)), name="expCovDZ")
  
  # algebra for standardization  
  matI = mxMatrix(type="Iden", nrow=nv, ncol=nv, name="I")
  
  # calculate genetic, environmental, and phenotypic correlations
  corA = mxAlgebra(expression=solve(sqrt(I*VA))%&%VA, name ="rA") 
  corX = mxAlgebra(expression=solve(sqrt(I*VX))%&%VX, name ="rX")
  corE = mxAlgebra(expression=solve(sqrt(I*VE))%&%VE, name ="rE")
  corP = mxAlgebra(expression=solve(sqrt(I*V))%&%V, name ="rP") 
  
  # Create Data Objects for Multiple Groups
  dataMZ = mxData(observed=mzData, type="raw")
  dataDZ = mxData(observed=dzData, type="raw")
  
  # Create Expectation Objects for Multiple Groups
  expMZ = mxExpectationNormal(covariance="expCovMZ", means="meanG", dimnames=selVars)
  expDZ = mxExpectationNormal(covariance="expCovDZ", means="meanG", dimnames=selVars)
  if (length(covars) > 0) {
    expMZ  = mxExpectationNormal(covariance="expCovMZ", means="expMeanG", dimnames=selVars)
    expDZ  = mxExpectationNormal(covariance="expCovDZ", means="expMeanG", dimnames=selVars)
  }
  funML = mxFitFunctionML()
  
  # Create confidence interval objects
  lables_ci = c(labLower("VA",nv), labLower("VX",nv), labLower("VE",nv))
  ciVars = mxCI(lables_ci)
  
  # Create Model Objects for Multiple Groups
  pars = c(pars_covs, list(meanG, covA, covX, covE, covP, matI, corA, corX, corE, corP))
  
  modelMZ = mxModel("MZ", pars, defs, expCovMZ, dataMZ, covMZ, funML, expMZ)
  modelDZ = mxModel("DZ", pars, defs, expCovDZ, dataDZ, covDZ, funML, expDZ)
  multi   = mxFitFunctionMultigroup(c("MZ","DZ"))
  
  # Build Model with Confidence Intervals
  modelAXE = mxModel("mulAXEc", modelMZ, modelDZ, multi, ciVars)
  
  # Run AC/DE Model
  fitAXE = mxTryHard(modelAXE, intervals=intervals, extraTries=extraTries)
  
  submodels = list()
  # Submodels --------------------------------------------------------------------
  # AE model
  modelAE = mxModel(fitAXE, name="mulAEc")
  modelAE = omxSetParameters(modelAE, labels=labLower("VX",nv), free=F, values=0)
  fitAE   = mxTryHard(modelAE, intervals=F, extraTries=extraTries)
  
  submodels = c(submodels, list(fitAE=fitAE))
  
  # CE model
  if (start_model == 'ACE') {
    modelCE = mxModel(fitAXE, name="mulCEc")
    modelCE = omxSetParameters(modelCE, labels=labLower("VA",nv), free=F, values=0)
    modelCE = omxSetParameters(modelCE, labels=labLower("VX",nv), free=T, values=0.5)
    fitCE   = mxTryHard(modelCE, intervals=F, extraTries=extraTries)
    
    submodels = c(submodels, list(fitCE=fitCE))
  }
  
  table_list = mxCompare(fitAXE, submodels)
  
  if (start_model == 'ACE') {
    return(list(table_list=table_list,
                models=c(list(fitACE=fitAXE), submodels)))
  } else {
    return(list(table_list=table_list,
                models=c(list(fitADE=fitAXE), submodels)))
  }
}


twin_ipm_multi = function(data_wide, name, vars, clusters_A, clusters_X, clusters_E,
                          code_mz, code_dzs, code_dzo,
                          code_female, code_male, control_age=F, control_sex=F,
                          cov_other=NA, ACE=T, sep='', freeAs=T, freeXs=T, freeEs=T,
                          start_mean_adjust=-0.1, start_var_adjust=-0.1,
                          extraTries=20, intervals=F, verbose=F) {
  # This function allows for some components to be modeled in the saturated way (without common factors)
  # arguments:
  #           data_wide = twin data in wide format
  #           var = your outcome variable without twin-identifier, type: string
  #           code_mz, code_dzs, code_dzo = the coding for MZ, DZS, and DZO twins
  #           control_age, control_sex: add age and sex as covariates or not
  #           cov_other   = the variable name of an extra covariate; NOT TESTED YET, USE WITH CAUTION
  #           ACE = T or F, run ACE or ADE modeling
  #           sep = the string separating variable name and twin-identifier, i.e., for c('x1', 'x2'), sep=''
  #           start_mean_adjust = how to adjust the observed mean to get the starting value for mean
  #           start_var_adjust  = how to adjust the observed variance to get the starting value for variance
  
  if (ACE) {
    start_model = 'ACE'
  } else {
    start_model = 'ADE'
  }
  
  vars  = vars
  vars1 = paste0(vars, 1, sep=sep)
  vars2 = paste0(vars, 2, sep=sep)
  covs1 = c()
  covs2 = c()
  covars = c()
  
  covs_all = c()
  if (control_age) {
    covs_all = c(covs_all, 'age1')
    covars = c(covars, 'age1')
  }
  if (control_sex) {
    covs_all = c(covs_all, 'sex1', 'sex2')
    covars = c(covars, 'sex')
  }
  if (!is.na(cov_other)) {
    covs1 = c(covs1, paste0(cov_other, 1, sep=sep))
    covs2 = c(covs2, paste0(cov_other, 2, sep=sep))
    covs_all = c(covs_all, covs1, covs2)
    covars = c(covars, cov_other)
  }
  
  
  data_sets = separate_twin_data(data_wide, cols_zyg=c('zyg1', 'zyg2'),
                                 cols_sex=c('sex1', 'sex2'),
                                 cols_vars=c(vars1, vars2, covs_all),
                                 mz=code_mz, dzs=code_dzs, dzo=code_dzo,
                                 female=code_female, male=code_male)
  
  mzfData = uniform_colname(data_sets$mzfData, vars1, vars2, covs_all)
  mzmData = uniform_colname(data_sets$mzmData, vars1, vars2, covs_all)
  dzfData = uniform_colname(data_sets$dzfData, vars1, vars2, covs_all)
  dzmData = uniform_colname(data_sets$dzmData, vars1, vars2, covs_all)
  dzoData = uniform_colname(data_sets$dzoData, vars1, vars2, covs_all)
  
  # rename vars
  vars_old = vars
  vars  = paste0('v', seq(length(vars)))
  vars1 = paste0('t1', vars)
  vars2 = paste0('t2', vars)
  
  # rename vars in the clusters
  for (i_var in seq(length(vars_old))) {
    var_old = vars_old[i_var]
    var_new = vars[i_var]
    
    if (!is.null(clusters_A)) {
      for (j in seq(length(clusters_A))) {
        clusters_A[[j]][clusters_A[[j]] == var_old] = var_new
      }
    }
    if (!is.null(clusters_X)) {
      for (j in seq(length(clusters_X))) {
        clusters_X[[j]][clusters_X[[j]] == var_old] = var_new
      }
    }
    if (!is.null(clusters_E)) {
      for (j in seq(length(clusters_E))) {
        clusters_E[[j]][clusters_E[[j]] == var_old] = var_new
      }
    }
  }
  
  # number of variable
  nv  = length(vars1)
  ntv = length(vars1) + length(vars2)
  selVars = c(vars1, vars2)
  
  # set starting values --------------------------------------------------------
  # get the means and (co)variances for variables
  summary_vars = summerize_vars(list_data=list(mzfData, mzmData, dzfData, dzmData, dzoData),
                                vars, vars1, vars2)
  
  # drop rows with missing values
  mzfData = na.exclude(mzfData)
  mzmData = na.exclude(mzmData)
  dzfData = na.exclude(dzfData)
  dzmData = na.exclude(dzmData)
  dzoData = na.exclude(dzoData)
  
  mzData = rbind(mzfData, mzmData)
  dzData = rbind(dzfData, dzmData, dzoData)
  
  # set starting values
  svMe = unname(summary_vars$means - start_mean_adjust)
  svFc = 0.2 # for common components
  svFs = 0.4 # for residual non-E components
  svFe = 0.7 # for redisual E components
  svPa = 0.25 # for saturated non-E components
  svPe = 0.5 # for saturated E components
  
  meanG = mxMatrix(type="Full", nrow=1, ncol=ntv, free=T, values=svMe,
                   labels=rep(paste0('mean_v', 1:nv), 2), name="meanG")
  if (length(covars) != 0) {
    generate_covars_mxMatrix_and_mxAlgebra_expressions_ACDE(vars=vars, covars=covars, expre_mean='meanG',
                                                            covars_same_across_twins=c('age1'))
    expMeanG = mxAlgebraFromString(expre_mean, name="expMeanG")
    pars_covs = c(pars, list(expMeanG))
  } else {
    defs = list()
    pars_covs = list()
  }
  
  # Matrices ac, xc, and ec to store a, x, and e path coefficients for common factors
  paths_common = list()
  paths_residual = list()
  labels_A = c()
  labels_X = c()
  labels_E = c()
  
  # construct A matrix
  if (!is.null(clusters_A)) {
    # common A matrix
    for (i in seq(length(clusters_A))) {
      cluster = clusters_A[[i]]
      
      to_factorA = vars %in% cluster # which variables are under this factor
      pathAc = mxMatrix(type="Full", nrow=nv, ncol=1, free=to_factorA, values=svFc*to_factorA,
                        labels=paste0("ac", 1:nv, i), name=paste0('ac', i))
      assign(paste0('pathAc', i), pathAc)
      paths_common = c(paths_common, list(pathAc))
      labels_A = c(labels_A, paste0("ac", 1:nv, i)[to_factorA])
    }
    
    # residual A matrix
    covAs = mxMatrix(type="Diag", nrow=nv, ncol=nv, free=freeAs, values=svFs*freeAs, labels=labDiag("As",nv), name="As")
    labels_A = c(labels_A, labDiag("As",nv))
    paths_residual = c(paths_residual, list(covAs))
    # sum common and residual A matrices
    expre_covA = 'As'
    for (i in seq(length(clusters_A))) {
      expre_covA_i = paste0('ac', i, '%*%', sprintf('t(ac%s)', i))
      expre_covA = paste0(expre_covA_i, ' + ', expre_covA)
    }
    covAp = mxAlgebraFromString(expre_covA, name="VA")
    
  } else {
    # saturated A
    covAp = mxMatrix(type="Symm", nrow=nv, ncol=nv, free=freeAs, values=valDiag(rep(svPa, nv)*freeAs),
                     label=labLower("VA",nv), name="VA")
    labels_A = c(labels_A, labLower("VA",nv))
  }
  
  # construct X
  if (!is.null(clusters_X)) {
    # common X matrix
    for (i in seq(length(clusters_X))) {
      cluster = clusters_X[[i]]
      
      to_factorX = vars %in% cluster # which variables are under this factor
      pathXc = mxMatrix(type="Full", nrow=nv, ncol=1, free=to_factorX, values=svFc*to_factorX,
                        labels=paste0("xc", 1:nv, i), name=paste0('xc', i))
      assign(paste0('pathXc', i), pathXc)
      paths_common = c(paths_common, list(pathXc))
      labels_X = c(labels_X, paste0("xc", 1:nv, i)[to_factorX])
    }
    
    # residual X matrix
    covXs = mxMatrix(type="Diag", nrow=nv, ncol=nv, free=freeXs, values=svFs*freeXs, labels=labDiag("Xs",nv), name="Xs")
    labels_X = c(labels_X, labDiag("Xs",nv))
    paths_residual = c(paths_residual, list(covXs))
    
    # sum common and residual X matrices
    expre_covX = 'Xs'
    for (i in seq(length(clusters_X))) {
      expre_covX_i = paste0('xc', i, '%*%', sprintf('t(xc%s)', i))
      expre_covX = paste0(expre_covX_i, ' + ', expre_covX)
    }
    covXp = mxAlgebraFromString(expre_covX, name="VX")
    
  } else {
    # saturated X
    covXp = mxMatrix(type="Symm", nrow=nv, ncol=nv, free=freeXs, values=valDiag(rep(svPa, nv)*freeXs),
                     label=labLower("VX",nv), name="VX")
    labels_X = c(labels_X, labLower("VX",nv))
  }
  
  # construct E
  if (!is.null(clusters_E)) {
    # common E matrix
    for (i in seq(length(clusters_E))) {
      cluster = clusters_E[[i]]
      
      to_factorE = vars %in% cluster # which variables are under this factor
      pathEc = mxMatrix(type="Full", nrow=nv, ncol=1, free=to_factorE, values=svFc*to_factorE,
                        labels=paste0("ec", 1:nv, i), name=paste0('ec', i))
      assign(paste0('pathEc', i), pathEc)
      paths_common = c(paths_common, list(pathEc))
      labels_E = c(labels_E, paste0("ec", 1:nv, i)[to_factorE])
    }
    
    # residual E matrix
    covEs = mxMatrix(type="Diag", nrow=nv, ncol=nv, free=freeEs, values=svFe*freeEs, labels=labDiag("Es",nv), name="Es")
    labels_E = c(labels_E, labDiag("Es",nv))
    paths_residual = c(paths_residual, list(covEs))
    
    # sum common and residual E matrices
    expre_covE = 'Es'
    for (i in seq(length(clusters_E))) {
      expre_covE_i = paste0('ec', i, '%*%', sprintf('t(ec%s)', i))
      expre_covE = paste0(expre_covE_i, ' + ', expre_covE)
    }
    covEp = mxAlgebraFromString(expre_covE, name="VE")
    
  } else {
    # saturated X
    covEp = mxMatrix(type="Symm", nrow=nv, ncol=nv, free=freeEs, values=valDiag(rep(svPe, nv)*freeEs),
                     label=labLower("VE",nv), name="VE")
    labels_E = c(labels_E, labLower("VE",nv))
  }
  
  # sum A, X, and E matrices
  covP = mxAlgebra(expression=VA+VX+VE, name="V")
  
  # Create Algebra for Standardization
  matI  = mxMatrix(type="Iden", nrow=nv, ncol=nv, name="I")
  invSD = mxAlgebra(expression=solve(sqrt(I*V)), name="iSD")
  
  # Algebra for expected Mean and Variance/Covariance Matrices in MZ & DZ twins
  covMZ = mxAlgebra(expression=VA+VX, name="cMZ")
  covDZ = mxAlgebra(expression=0.5%x%VA+VX, name="cDZ")
  if (start_model == 'ADE') {
    covDZ = mxAlgebra(expression=0.5%x%VA+0.25%x%VX, name="cDZ")
  }
  expCovMZ = mxAlgebra(expression=rbind(cbind(V, cMZ),
                                        cbind(t(cMZ), V)), name="expCovMZ")
  expCovDZ = mxAlgebra(expression=rbind(cbind(V, cDZ),
                                        cbind(t(cDZ), V)), name="expCovDZ")
  
  # Create Data Objects for Multiple Groups
  dataMZ = mxData(observed=mzData, type="raw")
  dataDZ = mxData(observed=dzData, type="raw")
  
  # Create Expectation Objects for Multiple Groups
  expMZ = mxExpectationNormal(covariance="expCovMZ", means="meanG", dimnames=selVars)
  expDZ = mxExpectationNormal(covariance="expCovDZ", means="meanG", dimnames=selVars)
  if (length(covars) > 0) {
    expMZ  = mxExpectationNormal(covariance="expCovMZ", means="expMeanG", dimnames=selVars)
    expDZ  = mxExpectationNormal(covariance="expCovDZ", means="expMeanG", dimnames=selVars)
  }
  
  funML = mxFitFunctionML()
  
  # Create confidence interval objects
  lables_ci = c(labels_A, labels_X, labels_E)
  ciPaths = mxCI(lables_ci)
  
  # Create Model Objects for Multiple Groups
  pars = c(pars_covs, list(meanG, matI, invSD, paths_common, covAp, covXp, covEp, covP))
  pars = c(pars, paths_residual)
  
  modelMZ = mxModel(name="MZ", pars, defs, covMZ, expCovMZ, dataMZ, expMZ, funML)
  modelDZ = mxModel(name="DZ", pars, defs, covDZ, expCovDZ, dataDZ, expDZ, funML)
  multi   = mxFitFunctionMultigroup(c("MZ","DZ"))
  modelIP = mxModel(name, modelMZ, modelDZ, multi, ciPaths)
  fitIP   = mxTryHard(modelIP, extraTries=extraTries, intervals=intervals)
  
  return(fitIP)
}