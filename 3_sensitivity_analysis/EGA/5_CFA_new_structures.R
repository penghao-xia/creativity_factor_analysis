################################################################################
#This script is to run CFA on different sets of measures, without winsorization
################################################################################
rm(list=ls())
.libPaths('script/renv/library/macos/R-4.4/aarch64-apple-darwin20')
library(lavaan)

# read and prepare data ########################################################
path_cfa = 'data/study_3_2025_creativity_measures/sensitivity_analysis/data_cfa.csv'
data_all = read.csv(path_cfa, header=T)

# select columns to be used
cols_id  = c('twinnr', 'pairnr', 'tvab')
cols_cov = c('age', 'sex')
cols_var = c('Open', 'Open_aes', 'Open_intel', 'Open_imagin', 'occu_cre_ave', 'ART', 'SCI', 'DT',
             'cre_narrow_max', 'cre_non_art_max')
cols_bfi = names(data_all)[grep('^BFI_', names(data_all))]
cols_caq = names(data_all)[grep('^caq_', names(data_all))]

data_all = data_all[, c(cols_id, cols_cov, cols_var, cols_bfi, cols_caq)]


# CFA Test1, using Openness total score  #######################################
# The one factor model identified in EGA
test11 = '
  fCre =~ Open+ART+SCI+occu_cre_ave+DT
'
fit11 = sem(test11, data=data_all, std.lv=T)
sum11 = summary(fit11, fit.measure=T, standardized=T)

# The original two factor model
test12 = "
  fCre =~ Open+ART+SCI+occu_cre_ave+DT
  fArt =~ a*Open+a*ART
  fCre ~~ 0*fArt
"
fit12 = sem(test12, data=data_all, std.lv=T)
sum12 = summary(fit12, fit.measure=T, standardized=T)

# CFA Test2, using CAQ items ###################################################
# The 3-factor model identified in EGA
test21 = '
  fSci =~ caq_invention+caq_science+occu_cre_ave+DT
  fArt =~ Open_aes+Open_intel+Open_imagin+caq_visual+caq_writing
  fPer =~ caq_music+caq_dance+caq_theater
'
fit21 = sem(test21, data=data_all, std.lv=T)
sum21 = summary(fit21, fit.measure=T, standardized=T)

# The original 2-factor model
test22 = '
  fCre =~ caq_visual+caq_writing+caq_music+caq_dance+caq_theater+Open_aes+Open_intel+Open_imagin+caq_invention+caq_science+occu_cre_ave+DT
  fArt =~ caq_visual+caq_writing+caq_music+caq_dance+caq_theater+Open_aes+Open_intel+Open_imagin
  fCre ~~ 0*fArt
'
fit22 = sem(test22, data=data_all, std.lv=T)
sum22 = summary(fit22, fit.measure=T, standardized=T)

# The 3-factor model
test23 = '
  fCre =~ caq_visual+caq_writing+caq_music+caq_dance+caq_theater+Open_aes+Open_intel+Open_imagin+caq_invention+caq_science+occu_cre_ave+DT
  fPer =~ caq_music+caq_dance+caq_theater
  fArt =~ caq_visual+caq_writing+Open_aes+Open_intel+Open_imagin
  fCre ~~ 0*fArt
  fCre ~~ 0*fPer
  fArt ~~ 0*fPer
'
fit23 = sem(test23, data=data_all, std.lv=T)
sum23 = summary(fit23, fit.measure=T, standardized=T)

# Hierarchical model
test24 = '
  fArt1 =~ Open_aes + Open_intel + Open_imagin + caq_visual + caq_writing
  fArt2 =~ caq_music + caq_dance + caq_theater
  fArt  =~ a*fArt1 + a*fArt2
  fCre  =~ fArt1 + fArt2 + caq_science + occu_cre_ave + DT
  
  fCre ~~ 0*fArt
'
fit24 = sem(test24, data=data_all, std.lv=T)
sum24 = summary(fit24, fit.measure=T, standardized=T)



# organize the model fit
fit_scores = cbind(data.frame(OpenTotalEGA=sum11$fit),
                   data.frame(OpenTotalOri=sum12$fit),
                   data.frame(CAQItemEGA=sum21$fit),
                   data.frame(CAQItemOri=sum22$fit),
                   data.frame(CAQItem3factor=sum23$fit),
                   data.frame(CAQItemHier=sum24$fit))
fit_scores = t(fit_scores)
fit_scores = as.data.frame(fit_scores)


# write out the results
path_out = 'results/sensitivity_analysis/EFA/CFA_comparison.csv'
write.csv(fit_scores, path_out)
