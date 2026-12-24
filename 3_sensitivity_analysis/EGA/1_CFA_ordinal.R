################################################################################
# Run CFA with ART and SCI specified as ordinal,
# using the data AFTER winsorization
################################################################################
rm(list=ls())
library(lavaan)

# read and prepare data ########################################################
path_cfa = '/data/study_3_2025_creativity_measures/data_cfa.csv'
data_all = read.csv(path_cfa, header=T)

# select columns to be used
cols_id  = c('twinnr', 'pairnr', 'tvab')
cols_cov = c('age', 'sex')
cols_var = c('Open', 'Open_aes', 'Open_intel', 'Open_imagin', 'occu_cre_ave', 'ART', 'SCI', 'DT',
             'cre_narrow_max', 'cre_non_art_max')
cols_bfi = names(data_all)[grep('^BFI_', names(data_all))]
cols_caq = names(data_all)[grep('^caq_', names(data_all))]

data_all = data_all[, c(cols_id, cols_cov, cols_var, cols_bfi, cols_caq)]

# select and rename columns
cols_cfa = c('Open_aes', 'Open_intel', 'Open_imagin', 'occu_cre_ave', 'ART', 'SCI', 'DT')
data_all = data_all[cols_cfa]

N = nrow(na.exclude(data_all))
# 2461

# Confirmatory Factor Analysis #################################################
model1f = '
  fCre =~ ART+Open_aes+Open_intel+Open_imagin+SCI+occu_cre_ave+DT
'
fit1 = sem(model1f, data=data_all, std.lv=T,
           ordered=c('ART', 'SCI'), estimator = "WLSMV")
sum1 = summary(fit1, fit.measure=T, standardized=T)

model2EGA = "
  fArt =~ ART+Open_aes+Open_intel+Open_imagin
  fSci =~ SCI+occu_cre_ave+DT
  fArt ~~ fSci
"
fit2EGA = sem(model2EGA, data=data_all, std.lv=T,
              ordered=c('ART', 'SCI'), estimator = "WLSMV")
sum2EGA = summary(fit2EGA, fit.measure=T, standardized=T)

# the model found by independent pathway twin modeling
model2twin = '
  fCre =~ ART+Open_aes+Open_intel+Open_imagin+SCI+occu_cre_ave+DT
  fArt =~ ART+Open_aes+Open_intel+Open_imagin
  fCre ~~ 0*fArt
'
fit2twin = sem(model2twin, data=data_all, std.lv=T,
               ordered=c('ART', 'SCI'), estimator = "WLSMV")
sum2twin = summary(fit2twin, fit.measure=T, standardized=T)

# organize the model fit
fit_scores = cbind(data.frame(factor1=sum1$fit),
                   data.frame(factor2EGA=sum2EGA$fit),
                   data.frame(fatcor2twin=sum2twin$fit))
fit_scores = t(fit_scores)
fit_scores = as.data.frame(fit_scores)


# write out the results
dir_out = 'results/sensitivity_analysis/EFA/ordinal/'
write.csv(fit_scores, paste0(dir_out, 'CFA_comparison.csv'))
write.csv(sum2twin$pe, paste0(dir_out, 'CFA_estimates_best.csv'))
