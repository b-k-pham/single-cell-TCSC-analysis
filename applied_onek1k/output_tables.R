library(tidyverse)
library(data.table)
interest_sumstats = c('PASS_UC_deLange2017','PASS_Lupus','PASS_Rheumatoid_Arthritis','PASS_OA_Tachmazidou2019','PASS_IBD_deLange2017','PASS_CD_deLange2017','PASS_Celiac')
interest_traits = c('UKB_460K.blood_MEAN_CORPUSCULAR_HEMOGLOBIN','UKB_460K.blood_MEAN_SPHERED_CELL_VOL','UKB_460K.blood_MONOCYTE_COUNT','UKB_460K.blood_PLATELET_COUNT','UKB_460K.blood_PLATELET_DISTRIB_WIDTH','UKB_460K.blood_RED_COUNT','UKB_460K.blood_WHITE_COUNT')
interest = rbind(interest_sumstats,interest_traits)

trait_mat <- fread('sumstats/Description_020324_TWAS.txt') %>% filter(Trait_Identifier %in% interest) %>% dplyr::select(Trait_Identifier,N,`Trait Name`,Reference)
colnames(trait_mat) = c('file','N','Trait_Name','Reference')
trait_mat = trait_mat %>% mutate(Trait_Name = ifelse(Trait_Name == 'Osteoarthritis anywhere (OA)','Osteoarthritis',Trait_Name))


ldsc_h2_res = read.csv('ldsc/ldsc_h2_results.csv')

ldsc_h2_disease = ldsc_h2_res %>% filter(file %in% interest_sumstats) %>% merge(trait_mat)
ldsc_h2_blood_traits = ldsc_h2_res %>% filter(file %in% interest_traits)%>% merge(trait_mat)

dir.create('tables', recursive = TRUE, showWarnings = FALSE)
write.table(ldsc_h2_disease,'tables/ldsc_h2_disease.txt',sep = '\t',row.names = F,quote = F)
write.table(ldsc_h2_blood_traits,'tables/ldsc_h2_blood_traits.txt',sep = '\t',row.names = F,quote = F)