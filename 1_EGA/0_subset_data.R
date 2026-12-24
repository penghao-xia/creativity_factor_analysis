#Author: Penghao Xia
#Date: 2024-09-11
#Last time adapted: 2024-09-11

################################################################################
#This script is to subset datasets for exploratory and confirmatory factor analysis
# 1. to select independent individuals
# 2. half for EFA, half for CFA
################################################################################

# Prepare workspace ############################################################
rm(list=ls())
dir_out = 'data/study_3_2025_creativity_measures/'

# read and prepare data ########################################################
path_all = 'data/study_3_2025_creativity_measures/study_3_2025_creativity_measures_QCed.csv'
data_all = read.csv(path_all, header=T)

# 0. separate families with and without complete twins
n_twins  = table(data_all[, 'pairnr'])
fam_sing = names(n_twins[n_twins == 1])
fam_twin = names(n_twins[n_twins > 1])

data_sing = data_all[data_all[, 'pairnr'] %in% fam_sing, ]
data_twin = data_all[data_all[, 'pairnr'] %in% fam_twin, ]

# 1. subset independent individuals ############################################
# (for families with twins, keep the one with fewer missing values, otherwise remove the 2nd one)
data_twin['n_na'] = rowSums(is.na(data_twin))

# sort data_twin on pairnr
data_twin  = sort_by(data_twin, data_twin[, 'pairnr'])
data_twin1 = data_twin[seq(1, nrow(data_twin), 2), ] # select the 1st twins
data_twin2 = data_twin[seq(2, nrow(data_twin), 2), ] # select the 2nd twins

# compare n_na between data_twin1 and data_twin2
rows_twin2 = data_twin1[, 'n_na'] > data_twin2[, 'n_na'] # rows in data_twin1 to be replaced with data_twin2
data_twin1[rows_twin2, ] = data_twin2[rows_twin2, ]

# add data_twin1 to data_sing
data_twin1[, 'n_na'] = NULL # drop the column for the number of missing values
data_sing = rbind(data_sing, data_twin1)

# 2. randomly sample half for EFA, half for CFA ################################
n_total = nrow(data_sing)
n_efa = round(n_total/2)

set.seed(114)
rows_efa = sort(sample(seq(n_total), n_efa))
rows_cfa = seq(n_total)[!seq(n_total) %in% rows_efa]

data_efa = data_sing[rows_efa, ]
data_cfa = data_sing[rows_cfa, ]

# write out the data ###########################################################
write.csv(data_efa, paste0(dir_out, 'data_efa.csv'))
write.csv(data_cfa, paste0(dir_out, 'data_cfa.csv'))

# Check sample sizes of the single-twin data ###################################
names(data_sing)
# n of continuous variables
list_n = c()
data_check = data_sing[, c('Open_aes', 'Open_intel', 'Open_imagin', 'ART', 'SCI', 'occu_cre_ave', 'DT')]
for (col in names(data_check)) {
  list_n = c(list_n, length(na.exclude(data_check[, col])))
}
list_n # 6811 6805 6809 6950 6957 6747 5175

# n of smaples with different occupations
table(data_sing$cre_narrow_max)
#    0    1 
#  6636  111

table(data_sing$cre_non_art_max)
# 0    1 
# 5911  836 