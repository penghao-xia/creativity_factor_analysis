#Author: Penghao Xia
#Date: 2024-05-14
#Last time adapted: 2024-11-27

################################################################################
#This script is
#to select variables required for Study_3_2025_creativity_measures
#to:
# in data_merged
#0. remove people missing twinnr, or pairnr_hummus (people not in HUMMUS 2)

#1. select required vars in data_merged
# HUMMUS2:
# openness: individual items -5, 9, -16, 20, -27, 30 (summed openness is in data_linked)
# CAQ raw items
# force age and zyg to be the same within twins

#2. select required vars in data_linked (creativity and openness)
# creativity: CAQ_ARTISTIC, CAQ_SCIENTIFIC, Openness

#3. generate sub-dimensions of Openness
#3.1 reverse-code items 5, 16, and 27
#3.2 BFI2-S in HUMMUS2:
## Aesthetic Sensitivity: 9, -5
## Intellectual Curiosity: -27, 20
## Creative Imagination: 30, -16
#BFI in HUMMUS1 (haven't found subdimensions yet)

#4. to merge selected vars into one data set
#check the coherence among datasets as for columns: pairnr, tavb, sex, zyg, birthday

#5. add DT and OC (occupational creativity)
#! Divergent Thinking was QCed and reversely coded in 0.2_QC_divergent_thinking.R
################################################################################
rm(list=ls())
path_out = 'data/study_3_2025_creativity_measures/study_3_2025_creativity_measures.csv'

# raw variables in HUMMUS1, HUMMUS2
path_data_merged = '/DATA/HUMMUS_merged/Overall_merge_stage2010_HUMMUS_registry_PRSs_imputedMZ.csv'
# variables linked to genome data, including derived variables and also individuals in HUMMUS 1
path_data_linked = '/DATA/HUMMUS_Vars_genetically_linked.csv'

# QCed DT, and OC
path_data_DT  = 'data/study_3_2025_creativity_measures/data_DT_QCed.csv'
path_data_oc2 = '/DATA/Occupational_Creativity/pooled_occu_cre_hummus2.csv'

# define the function for merging ##############################################
merge_with_warning = function(data1, data2, by) {
  data_merge = merge(data1, data2, by=by, all=T)
  if (nrow(data_merge) > max(nrow(data1), nrow(data2))) {
    stop('The merged data frame has more rows than both data frames for merging!')
  }
  return(data_merge)
}

# I. data_merged ###############################################################
# be aware of some missing IDs 
data_merged = read.csv(path_data_merged, header=T)
cols_id_merged = c('twinnr_str', 'pairnr_hummus', 'tvab_hummus', 'sex_hummus',
                   'bestzyg_hummus', 'age_hummus')

# 0. remove people missing twinnr_str or pairnr_hummus #########################
rows_ID_NA  = apply(is.na(data_merged[, c('twinnr_str', 'pairnr_hummus')]), 1, any)

if (sum(rows_ID_NA) > 0) {
  data_merged = data_merged[!rows_ID_NA, ]
  cat('\n', sum(rows_ID_NA), ' rows not part of HUMMUS 2 have been removed.\n',
      nrow(data_merged), ' rows left.\n', sep='')
}

# check any duplicated twinnr_str
dups_twinnr = duplicated(data_merged[, 'twinnr_str'])
if (sum(dups_twinnr) > 0) {
  stop('There are duplicated twinnr!')
}

# 1. select other required raw vars ############################################
cols_open = paste0('BFI_GENERAL_', c(5, 9, 16, 20, 27, 30)) # raw Openness items
cols_caq  = c('CAQ_VISUAL_hummus', 'CAQ_MUSIC_hummus', 'CAQ_DANCE_hummus',
              'CAQ_WRITING_hummus', 'CAQ_THEATER_hummus',
              'CAQ_INTERVENTION_hummus', 'CAQ_SCIENCE_hummus') # raw CAQ items

data_merged = data_merged[, c(cols_id_merged, cols_cov, cols_caq, cols_open)]

# rename the columns
cols_id_new   = gsub('_str|_hummus', '', cols_id_merged) # remove suffix
cols_id_new[cols_id_new == 'bestzyg'] = 'zyg' # change 'bestzyg' to 'zyg'
cols_open_new = gsub('_GENERAL', '', cols_open) # remove '_GENERAL'
cols_cov_new  = c()
cols_caq_new  = tolower(gsub('_hummus', '', cols_caq)) # remove '_hummus' and change to lowercases
cols_caq_new[cols_caq_new == 'caq_intervention'] = 'caq_invention' # correct 'intervention' to 'invention'

## double-check if the orders of the new and old columns names are the same
names(data_merged)
c(cols_id_new, cols_cov_new, cols_caq_new, cols_open_new)

names(data_merged) = c(cols_id_new, cols_cov_new, cols_caq_new, cols_open_new)

#1.2 force age and zyg to be the same within twins #############################
data_id = data_merged[, c('twinnr', 'pairnr', 'tvab', 'zyg', 'age')]

# find families with complete twins
count_twins = table(data_id[, 'pairnr']) # number of twins in each family

fam_twin  = names(count_twins[count_twins == 2])
data_twin = data_id[data_id[, 'pairnr'] %in% fam_twin, ]
data_sing = data_id[!data_id[, 'pairnr'] %in% fam_twin, ]

data_twin_wide = reshape(data_twin, v.names=c('twinnr', 'zyg', 'age'),
                         idvar='pairnr', timevar='tvab', sep='',
                         direction='wide')

# zyg
## find twin-pairs with different zyg
table(data_twin_wide[, c('zyg1', 'zyg2')])
rows_diff_zyg = data_twin_wide[, 'zyg1'] != data_twin_wide[, 'zyg2']
data_twin_wide[rows_diff_zyg, ]

## all those twin-pairs have one twin with unknown zyg, which can be imputed to their co-twins' zyg
zyg1_to_impute = (data_twin_wide[, 'zyg1'] == 3) & rows_diff_zyg
zyg2_to_impute = (data_twin_wide[, 'zyg2'] == 3) & rows_diff_zyg

data_twin_wide[zyg1_to_impute, 'zyg1'] = data_twin_wide[zyg1_to_impute, 'zyg2']
data_twin_wide[zyg2_to_impute, 'zyg2'] = data_twin_wide[zyg2_to_impute, 'zyg1']

data_twin_wide[rows_diff_zyg, ] # check if imputation worked

# age
## find twin-pairs with different age
rows_diff_age = data_twin_wide[, 'age1'] != data_twin_wide[, 'age2']
head(data_twin_wide[rows_diff_age, ])

## force age2 to be the same as age1
data_twin_wide[rows_diff_age, 'age2'] = data_twin_wide[rows_diff_age, 'age1']
head(data_twin_wide[rows_diff_age, ]) # check if imputation worked

# apply the changes to data_merged
## restore data_id
data_twin = reshape(data_twin_wide, direction='long')
data_twin = data_twin[, names(data_sing)]
data_id   = rbind(data_twin, data_sing)

## sort data_id based on the order of twinnr in data_merged
data_id = merge(data_merged['twinnr'], data_id, by='twinnr', all.x=T)

if (all(data_id[, 'twinnr'] == data_merged[, 'twinnr'])) {
  data_merged[, names(data_id)] = data_id
}

# 2. select derived vars #######################################################
## this includes samples from both waves
data_linked = read.csv(path_data_linked, header=T)

# remove individuals missing twinnr or pairnr
rows_ID_NA  = apply(is.na(data_linked[, c('twinnr', 'pairnr')]), 1, any)

if (sum(rows_ID_NA) > 0) {
  data_linked = data_linked[!rows_ID_NA, ]
  cat('\n', sum(rows_ID_NA), ' rows not part of HUMMUS have been removed.\n',
      nrow(data_linked), ' rows left.\n', sep='')
}

# check any duplicated twinnr
dups_twinnr = duplicated(data_linked[, 'twinnr'])
if (sum(dups_twinnr) > 0) {
  stop('There are duplicated twinnr!')
}

# select required vars in data_linked
cols_cre_linked = c('Openness_wave2', 'CAQ_ARTISTIC_wave2',
                    'CAQ_SCIENTIFIC_wave2')

data_linked = data_linked[, c('twinnr', 'pairnr', 'tvab', cols_cre_linked)]

# check the coherence of pairnr and tvab between data_merged and data_linked
id_pairnr = data_merged[, c('twinnr', 'pairnr', 'tvab')]
apply(is.na(id_pairnr), 2, sum) # double check missing values

## select HUMMUS 2 samples in data_linked
data_linked = data_linked[data_linked[, 'twinnr'] %in% id_pairnr[, 'twinnr'], ]
## check if data_linked and data_merged have the number of rows
if (nrow(data_linked) != nrow(data_merged)) {
  stop('data_merged and data_linked have different numbers of rows!')
}
## check coherence
rows_incoherent = apply(id_pairnr != data_linked[, c('twinnr', 'pairnr', 'tvab')], 1, any)
if (sum(rows_incoherent) > 0) {
  stop('There are individuals with incoherent twinnr, pairnr, or tvab between data_merged and data_linked!')
}

# rename the columns
data_linked[, c('pairnr', 'tvab')] = NULL # remove pairnr and tvab from data_linked, which are the same as in data_merged
names(data_linked) = c('twinnr', 'Open', 'ART', 'SCI')

# 3. generate BFI sub-dimensions
#3.1 reverse-code items 5, 16, and 27
## check if they should be reverse-coded
bfi_reverse = c('BFI_5', 'BFI_16', 'BFI_27')
cor(data_merged[, c(bfi_reverse, 'BFI_9', 'BFI_20', 'BFI_30')], use='pairwise')
data_merged[, bfi_reverse] = max(data_merged[, bfi_reverse], na.rm=T) - data_merged[, bfi_reverse]
## Aesthetic Sensitivity: 9, -5
data_merged[, 'Open_aes'] = data_merged[, 'BFI_9'] + data_merged[, 'BFI_5']
## Intellectual Curiosity: 20, -27
data_merged[, 'Open_intel'] = data_merged[, 'BFI_20'] + data_merged[, 'BFI_27']
## Creative Imagination: 30, -16
data_merged[, 'Open_imagin'] = data_merged[, 'BFI_30'] + data_merged[, 'BFI_16']


# 4. merge data_merged and data_linked #########################################
nrow_exp = nrow(data_merged)
data_all = merge_with_warning(data_linked, data_merged, by='twinnr')

names(data_all)

# 5. add occupational creativity 
data_oc2 = read.csv(path_data_oc2, header=T)
## remove extra columns
cols_oc_extra = c('occu_se', 'occu_en', 'occu_cre_max', 'cre_wide_max')
data_oc2[, cols_oc_extra] = NULL

data_all = merge_with_warning(data_all, data_oc2, by='twinnr')


# 6. add QCed DT #######################################################
data_DT  = read.csv(path_data_DT, header=T)
## select only sampels in HUMMUS2
data_DT  = data_DT[data_DT[, 'twinnr'] %in% data_all[, 'twinnr'], ]

names(data_DT) = c('twinnr', 'DT')

print(nrow(data_all))
data_all = merge_with_warning(data_all, data_DT, by='twinnr')

# output selected vars #########################################################
# rearrange columns in data_all
cols_id_cov = c('twinnr', 'pairnr', 'tvab', 'zyg', 'sex', 'age')
cols_cre    = c('DT', 'Open', 'ART', 'SCI', 'occu_cre_ave', 'cre_narrow_max', 'cre_non_art_max',
                paste0('caq_', c('visual', 'music', 'dance', 'writing', 'theater', 'invention', 'science')))
cols_bfi    = c(names(data_all)[grep('BFI', names(data_all))],
                'Open_aes', 'Open_intel', 'Open_imagin')

cols_all    = c(cols_id_cov, cols_cre, cols_bfi)

## check the consistence between cols_all and names(data_all) and rearrange columns
if (length(cols_all) != ncol(data_all)) {
  stop('The number of colnames does not match between cols_all and columns in data_all!')
} else {
  cols_extra = cols_all[!cols_all %in% names(data_all)]
  if (length(cols_extra) > 0) {
    print(cols_extra)
    stop('There are extra colnames in cols_all!')
  } else {data_all = data_all[, cols_all]}
}

# check duplicates
if (any(duplicated(data_all[, 'twinnr']))) {
  warning('There are duplicated individuals in data_all!')
}

# write out the files with selected vars #######################################
write.csv(data_all, path_out, row.names=F)
nrow(data_all)
