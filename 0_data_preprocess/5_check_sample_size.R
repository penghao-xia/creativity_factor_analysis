#Author: Penghao Xia
#Date: 2025-11-12
#Last time adapted: 2025-11-12

################################################################################
#This script is to check the sample size after removing people missing all required variables
################################################################################

# read and prepare data ########################################################
path_all = 'data/study_3_2025_creativity_measures/study_3_2025_creativity_measures_QCed.csv'
data_all = read.csv(path_all, header=T)

cols_need = c('twinnr', 'pairnr', 'tvab', 'zyg', 'sex', 'age', 'age_raw',
              'Open_aes', 'Open_intel', 'Open_imagin', 'ART', 'SCI', 'DT',
              'occu_cre_ave', 'cre_narrow_max', 'cre_non_art_max')
cols_cre = c('Open_aes', 'Open_intel', 'Open_imagin', 'ART', 'SCI', 'DT',
             'occu_cre_ave', 'cre_narrow_max', 'cre_non_art_max')
data_all = data_all[cols_need]

# find rows missing all variables
row_miss_all = apply(data_all[cols_cre], 1, function(x) all(is.na(x)))
num_miss_all = sum(row_miss_all)
num_miss_all # 68
data_all = data_all[!row_miss_all, ]

# Quality check on zyg and sex #################################################
data_wide = reshape(data_all, timevar='tvab', idvar='pairnr', direction='wide', sep='')
data_wide = data_wide[complete.cases(data_wide[c('twinnr1', 'twinnr2')]), ] # subset complete twin pairs

## any twin pair with different zyg
row_diff_zyg = data_wide['zyg1'] != data_wide['zyg2']
num_diff_zyg = sum(row_diff_zyg)
num_diff_zyg # 0

## any MZ and DZS twin-pairs have different sexes
data_wide_same_sex = data_wide[data_wide['zyg1'] %in% c(1, 2), ]
row_diff_sex = data_wide_same_sex['sex1'] != data_wide_same_sex['sex2']
num_diff_sex = sum(row_diff_sex)
num_diff_sex # 0

# Check sample characteristics #################################################
# sample size
sample_size = nrow(data_all) # 9470
# sex ratio
num_female = sum(data_all['sex'] == 2) # 5362
per_female = round(100*(num_female/sample_size), 2) # 56.62%
# twin pairs
num_mz_pair = sum(data_wide['zyg1'] == 1) # 1091
num_dz_pair = sum(data_wide['zyg1'] == 2 | data_wide['zyg1'] == 4) # 1311
# age distribution
min_age = min(data_all['age_raw']) # 36
max_age = max(data_all['age_raw']) # 63
mean_age = round(mean(data_all$age_raw), 2) # 50.3
sd_age = round(sd(data_all$age_raw), 2) # 7.75

