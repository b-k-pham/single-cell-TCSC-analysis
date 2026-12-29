library(tidyverse)
library(data.table)


bulk = fread('bulk_results/bulk_results_long_df.txt') %>% filter(Tissue == 'Whole_Blood')

res_dirs = c('onek1k_TCSC_results/main')
plot_names = c('figures_for_pub/TCSC_heatmap_QC_immune_onek1k_vanilla_r2cv_h2_filtered.pdf','figures_for_pub/TCSC_heatmap_QC_blood_onek1k_vanilla_r2cv_h2_filtered.pdf')

make_long_df <- function(path){
  #trait_name = str_split(str_split(str_split(path,'/')[[1]][[2]],'.txt')[[1]][[1]],'onek1k_')[[1]][[2]]
  trait_name = str_split(str_split(str_split(path,'/')[[1]][3],'.txt')[[1]][1],'onek1k_')[[1]][2]
  df = fread(path) %>% filter(Tissue != 'AllTissues') %>% dplyr::select(Tissue,Proph2,Proph2_se,NomP,FDRP)
  df$Trait = trait_name
  return(df)
}


FDR_thresh_lower = 0.05
FDR_thresh_upper = 0.1

for (i in 1:length(res_dirs)){
  res_files = list.files(res_dirs[i],pattern = 'TCSC_onek1k',full.names = TRUE)

  res_long_df = list()
  for (z in 1:length(res_files)){
    res_long_df[[z]] = make_long_df(res_files[z])
  }
  
  res_long_df = do.call('rbind',res_long_df)
  
  
  
  #res_long_df$FDRP = round(res_long_df$FDRP,2) # no rounding
  
  #res_long_df_QC = res_long_df %>% filter(!abs(Proph2) > 1) %>% mutate(is_sig = ifelse(FDRP < FDR_thresh,1,0))
  #res_long_df_QC = res_long_df %>% filter(!abs(Proph2) > 1) %>% filter(Proph2 >= 0) %>% mutate(is_sig = ifelse(FDRP < FDR_thresh,1,0))
  res_long_df_QC = res_long_df %>%mutate(Proph2 = ifelse(Proph2 > 1,1,Proph2)) %>% mutate (Proph2 = ifelse(Proph2 < 0,0,Proph2)) %>% mutate(is_sig = ifelse(FDRP <= FDR_thresh_lower,1,0)) %>% mutate(FDRP_outside_upper = ifelse(FDRP > FDR_thresh_upper,1,0)) %>% mutate(FDRP_in_between = ifelse(FDRP > FDR_thresh_lower & FDRP <= FDR_thresh_upper,1,0)) %>% mutate(Proph2_adj = ifelse((FDRP <= FDR_thresh_upper),Proph2,NA)) %>% mutate(FDRP_outside_lower = ifelse(FDRP > FDR_thresh_lower,1,0))
  
  res_long_df_QC$is_sig = factor(res_long_df_QC$is_sig,levels = c('0','1'))
  res_long_df_QC$FDRP_outside_upper = factor(res_long_df_QC$FDRP_outside_upper,levels = c('0','1'))
  res_long_df_QC$FDRP_outside_lower = factor(res_long_df_QC$FDRP_outside_lower,levels = c('0','1'))
  res_long_df_QC$FDRP_in_between = factor(res_long_df_QC$FDRP_in_between,levels = c('0','1'))
  
  bulk$FDRP = round(bulk$FDRP,2)
  bulk = bulk %>%mutate(Proph2 = ifelse(Proph2 > 1,1,Proph2)) %>% mutate (Proph2 = ifelse(Proph2 < 0,0,Proph2)) %>% mutate(is_sig = ifelse(FDRP <= FDR_thresh_lower,1,0)) %>% mutate(FDRP_outside_upper = ifelse(FDRP > FDR_thresh_upper,1,0)) %>% mutate(FDRP_in_between = ifelse(FDRP > FDR_thresh_lower & FDRP <= FDR_thresh_upper,1,0)) %>% mutate(Proph2_adj = ifelse((FDRP <= FDR_thresh_upper),Proph2,NA)) %>% mutate(FDRP_outside_lower = ifelse(FDRP > FDR_thresh_lower,1,0))
  bulk$is_sig = factor(bulk$is_sig,levels = c('0','1'))
  bulk$FDRP_outside_upper = factor(bulk$FDRP_outside_upper,levels = c('0','1'))
  bulk$FDRP_outside_lower = factor(bulk$FDRP_outside_lower,levels = c('0','1'))
  bulk$FDRP_in_between = factor(bulk$FDRP_in_between,levels = c('0','1'))

  bulk_long_QC = bulk %>% dplyr::select(Tissue,Proph2,Proph2_se,NomP,FDRP,Trait,is_sig,FDRP_outside_lower,FDRP_outside_upper,FDRP_in_between,Proph2_adj)
  res_long_df_QC$data_type = 'OneK1K'
  bulk_long_QC$data_type = 'GTEx'
  combined_long_df = rbind(res_long_df_QC,bulk_long_QC)
  combined_long_df$is_sig2 = as.character(combined_long_df$is_sig)
  combined_long_df = combined_long_df %>% mutate(is_sig2 = ifelse(data_type == 'GTEx','0',is_sig2))
  combined_long_df$is_sig2 = factor(combined_long_df$is_sig2,levels = c('0','1'))
  combined_long_df$data_type = as.factor(combined_long_df$data_type)
  h2_prop_upper_bound = max(combined_long_df$Proph2) # controls the upper limit for the heatmap.

  #fread(res_files[1])
  
  # immune_disease_traits = c('PASS_Rheumatoid_Arthritis',
  #                           'UKB_460K.disease_DIABETES_ANY_DIAGNOSED',
  #                           'UKB_460K.disease_ENDOCRINE_DIABETES',
  #                           'UKB_460K.disease_RA',
  #                           'UKB_460K.disease_AID_ALL',
  #                           'UKB_460K.disease_AID_SURE',
  #                           'PASS_Lupus',
  #                           'PASS_IBD_deLange2017',
  #                           'UKB_460K.disease_HYPOTHYROIDISM_SELF_REP',
  #                           'UKB_460K.disease_THYROID_ANY_SELF_REP',
  #                           'PASS_Crohns_Disease')
  
  
  
  #interest = c('Ulcerative Colitis','IBD','RA','Celiac Disease',"Crohn's",'Systemic Lupus Erythematosus','Osteoarthritis')
  
  #interest = c('IBD','RA','Monocyte','Lymphocyte','WBC','Basophil','Ulcerative Colitis','Celiac Disease')
  
  #interest_sumstats = c('PASS_UC_deLange2017','PASS_Lupus','PASS_Rheumatoid_Arthritis','PASS_OA_Tachmazidou2019','PASS_IBD_deLange2017','PASS_CD_deLange2017','PASS_Celiac')
  #interest_sumstats = c('PASS_Crohns_Disease','PASS_IBD_deLange2017','PASS_OA_Tachmazidou2019','PASS_Rheumatoid_Arthritis')
  
  interest_sumstats = c('PASS_UC_deLange2017','PASS_Lupus','PASS_Rheumatoid_Arthritis','PASS_OA_Tachmazidou2019','PASS_IBD_deLange2017','PASS_CD_deLange2017','PASS_Celiac')
  interest_traits = c('UKB_460K.blood_MEAN_CORPUSCULAR_HEMOGLOBIN','UKB_460K.blood_MEAN_SPHERED_CELL_VOL','UKB_460K.blood_MONOCYTE_COUNT','UKB_460K.blood_PLATELET_COUNT','UKB_460K.blood_PLATELET_DISTRIB_WIDTH','UKB_460K.blood_RED_COUNT','UKB_460K.blood_WHITE_COUNT')

  for (m in 1:length(plot_names)){
      if (m == 1){interest = interest_sumstats} else if (m == 2){interest = interest_traits}
      trait_mat <- fread('sumstats/Description_020324_TWAS.txt') %>% filter(Trait_Identifier %in% interest) %>% dplyr::select(Trait_Identifier,h2,N,`Trait Name`)
      colnames(trait_mat) = c('Trait_Identifier','h2g','N','Trait_Name')
      colnames(trait_mat)[1] = 'Trait'
      colnames(trait_mat)[4] = 'Trait_Name'
      trait_mat = trait_mat %>% mutate(Trait_Name = ifelse(Trait_Name == 'Osteoarthritis anywhere (OA)','Osteoarthritis',Trait_Name))
      
      
      res_long_df_QC_nicenames = combined_long_df %>% merge(trait_mat)
      
      res_long_df_QC_immune =  res_long_df_QC_nicenames %>% filter(Trait %in% interest) %>% select(Trait,Tissue,Proph2,Proph2_se,NomP,FDRP,data_type,h2g,N,Trait_Name)
      
      if (m == 1){write.table(res_long_df_QC_immune,'TCSC_onek1k_bulk_immune_disease.txt',sep = '\t',row.names = F,quote = F)} else if (m == 2){write.table(res_long_df_QC_immune,'TCSC_onek1k_bulk_blood_trait.txt',sep = '\t',row.names = F,quote = F)}
  
  }
  
}