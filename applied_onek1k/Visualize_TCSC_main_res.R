library(tidyverse)
library(ggnewscale)
library(scales)
library(data.table)
library(ggh4x)
library(latex2exp)


bulk = fread('bulk_results/bulk_results_long_df.txt') %>% filter(Tissue == 'Whole_Blood')
res_dirs = c('onek1k_TCSC_results/main')
dir.create("figures_for_pub/", recursive = TRUE, showWarnings = FALSE)
plot_names = c('figures_for_pub/TCSC_heatmap_QC_immune_onek1k_vanilla_r2cv_h2_filtered.pdf','figures_for_pub/TCSC_heatmap_QC_blood_onek1k_vanilla_r2cv_h2_filtered.pdf')

make_long_df <- function(path){
  #trait_name = str_split(str_split(str_split(path,'/')[[1]][[2]],'.txt')[[1]][[1]],'onek1k_')[[1]][[2]]
  trait_name = str_split(str_split(str_split(path,'/')[[1]][3],'.txt')[[1]][1],'onek1k_')[[1]][2]
  df = fread(path) %>% filter(Tissue != 'AllTissues') %>% dplyr::select(Tissue,Proph2,FDRP)
  df$Trait = trait_name
  return(df)
}


nice_ct_names_map = c(
  'B_intermediate' = 'B Intermediate',
  'B_memory' = 'B Memory',
  'B_naive' = 'B naive',
  'CD14_Mono' = 'CD14+ Mono',
  'CD16_Mono' = 'CD16+ Mono',
  'CD4_CTL' = 'CD4+ CTL',
  'CD4_Naive' = 'CD4+ Naive T',
  'CD4_TCM' = 'CD4+ TCM',
  'CD4_TEM' = 'CD4+ TEM',
  'CD8_Naive' = 'CD8+ Naive',
  'CD8_TCM' = 'CD8+ TCM',
  'CD8_TEM' = 'CD8+ TEM',
  'gdT' = 'gdT',
  'MAIT' = 'MAIT',
  'NK' = 'NK',
  'NK_CD56bright' = 'NK CD56bright',
  'Treg' = 'Treg',
  'Whole_Blood' = 'Whole Blood'
)
round_FDRP = FALSE # round to 2 decimal places?
FDR_thresh_lower = 0.05
FDR_thresh_upper = 0.1
#FDR_thresh = FDR_thresh_upper # old code used this threshold
for (i in 1:length(res_dirs)){
  res_files = list.files(res_dirs[i],pattern = 'TCSC_onek1k',full.names = TRUE)

  res_long_df = list()
  for (z in 1:length(res_files)){
    res_long_df[[z]] = make_long_df(res_files[z])
  }
  
  res_long_df = do.call('rbind',res_long_df)
  
  
  if (round_FDRP){
	res_long_df$FDRP = round(res_long_df$FDRP,2)
  }
  
  #res_long_df_QC = res_long_df %>% filter(!abs(Proph2) > 1) %>% mutate(is_sig = ifelse(FDRP < FDR_thresh,1,0))
  #res_long_df_QC = res_long_df %>% filter(!abs(Proph2) > 1) %>% filter(Proph2 >= 0) %>% mutate(is_sig = ifelse(FDRP < FDR_thresh,1,0))
  res_long_df_QC = res_long_df %>%mutate(Proph2 = ifelse(Proph2 > 1,1,Proph2)) %>% mutate (Proph2 = ifelse(Proph2 < 0,0,Proph2)) %>% mutate(is_sig = ifelse(FDRP <= FDR_thresh_lower,1,0)) %>% mutate(FDRP_outside_upper = ifelse(FDRP > FDR_thresh_upper,1,0)) %>% mutate(FDRP_in_between = ifelse(FDRP > FDR_thresh_lower & FDRP <= FDR_thresh_upper,1,0)) %>% mutate(Proph2_adj = ifelse((FDRP <= FDR_thresh_upper),Proph2,NA)) %>% mutate(FDRP_outside_lower = ifelse(FDRP > FDR_thresh_lower,1,0)) %>% mutate(Proph2 = ifelse(FDRP > FDR_thresh_lower,NA,Proph2)) # NA out those with FDRP > 0.1
  
  res_long_df_QC$is_sig = factor(res_long_df_QC$is_sig,levels = c('0','1'))
  res_long_df_QC$FDRP_outside_upper = factor(res_long_df_QC$FDRP_outside_upper,levels = c('0','1'))
  res_long_df_QC$FDRP_outside_lower = factor(res_long_df_QC$FDRP_outside_lower,levels = c('0','1'))
  res_long_df_QC$FDRP_in_between = factor(res_long_df_QC$FDRP_in_between,levels = c('0','1'))
  
  if (round_FDRP){
	bulk$FDRP = round(bulk$FDRP,2)
  }
  bulk = bulk %>%mutate(Proph2 = ifelse(Proph2 > 1,1,Proph2)) %>% mutate (Proph2 = ifelse(Proph2 < 0,0,Proph2)) %>% mutate(is_sig = ifelse(FDRP <= FDR_thresh_lower,1,0)) %>% mutate(FDRP_outside_upper = ifelse(FDRP > FDR_thresh_upper,1,0)) %>% mutate(FDRP_in_between = ifelse(FDRP > FDR_thresh_lower & FDRP <= FDR_thresh_upper,1,0)) %>% mutate(Proph2_adj = ifelse((FDRP <= FDR_thresh_upper),Proph2,NA)) %>% mutate(FDRP_outside_lower = ifelse(FDRP > FDR_thresh_lower,1,0)) %>% mutate(Proph2 = ifelse(FDRP > FDR_thresh_lower,NA,Proph2)) # NA out those with FDRP > 0.1
  bulk$is_sig = factor(bulk$is_sig,levels = c('0','1'))
  bulk$FDRP_outside_upper = factor(bulk$FDRP_outside_upper,levels = c('0','1'))
  bulk$FDRP_outside_lower = factor(bulk$FDRP_outside_lower,levels = c('0','1'))
  bulk$FDRP_in_between = factor(bulk$FDRP_in_between,levels = c('0','1'))

  bulk_long_QC = bulk %>% dplyr::select(Tissue,Proph2,FDRP,Trait,is_sig,FDRP_outside_lower,FDRP_outside_upper,FDRP_in_between,Proph2_adj)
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
      
      res_long_df_QC_immune =  res_long_df_QC_nicenames %>% filter(Trait %in% interest)
      res_long_df_QC_immune$Tissue = recode(res_long_df_QC_immune$Tissue, !!!nice_ct_names_map)
      
      #res_long_df_QC_immune$nicetraitnames = factor(res_long_df_QC_immune$nicetraitnames,levels = c('Ulcerative Colitis','IBD','RA','Celiac Disease',"Crohn's",'Systemic Lupus Erythematosus','Osteoarthritis'))
      #res_long_df_QC_immune$nicetraitnames = factor(res_long_df_QC_immune$nicetraitnames,levels = c("Crohn's","IBD","Osteoarthritis","RA"))
      
      
      label_size = 14
      
      ### calculate aspect ratios to make tiles square
      num_traits <- length(unique(res_long_df_QC_immune$Trait_Name))
      cols_per_facet <- sapply(split(res_long_df_QC_immune$Tissue, res_long_df_QC_immune$data_type), function(x) length(unique(x)))
      
      force_panelsizes(rows = 1, cols = cols_per_facet, respect = TRUE)
      
      num_traits  <- length(unique(res_long_df_QC_immune$Trait_Name))
      num_tissues <- length(unique(res_long_df_QC_immune$Tissue))
      
      tile_inch <- 0.8
      
      # 3. Calculate total dimensions plus static padding for text, titles, and legends
      calc_height <- (num_traits * tile_inch) + 6   # 2.5 inches for top/bottom margins
      calc_width  <- (num_tissues * tile_inch) + 12  # 4.5 inches for side margins, gap, and legends

	    my_breaks <- pretty(c(0, h2_prop_upper_bound), n = 3)

      print(res_long_df_QC_immune %>% filter(FDRP_outside_lower == 1))
      
      p1 = ggplot(res_long_df_QC_immune,aes(Tissue,Trait_Name,fill = Proph2)) + geom_tile(color = NA, show.legend = FALSE) + theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1,size = label_size),axis.text.y = element_text(size = label_size),axis.title.x = element_text(size = label_size),axis.title.y = element_text(size = label_size)) + scale_fill_gradient(low = "lightblue", high = "darkblue",limits = c(0,h2_prop_upper_bound),na.value = "white")  + new_scale_fill() + facet_grid(. ~ data_type, scales = "free_x", space = "free_x") # first layer shows the heatmap of h2 proportions

      p2 = p1 + geom_tile(data = res_long_df_QC_immune, aes(Tissue,Trait_Name,fill = Proph2,alpha = is_sig),color = NA, show.legend = FALSE) + theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1,size = label_size),axis.text.y = element_text(size = label_size),axis.title.x = element_text(size = label_size),axis.title.y = element_text(size = label_size)) + scale_fill_gradient(low = "lightblue", high = "darkblue",limits = c(0,h2_prop_upper_bound),na.value = "white") + scale_alpha_manual(values = c("0" = 0, "1" = 1.0))  + new_scale_fill() + facet_grid(. ~ data_type, scales = "free_x", space = "free_x") # outline layer colored to match the inner tile for FDR <= 0.05 (previously a fixed orange)

      p_tot = p2 + geom_tile(data = res_long_df_QC_immune, aes(Tissue,Trait_Name,fill = Proph2_adj,group = FDRP_in_between),width = 0.8,height = 0.8,size = 0.5,color = 'NA') + scale_fill_gradient(low = "lightblue", high = "darkblue",limits = c(0,h2_prop_upper_bound),na.value = "white",name = TeX('$\\pi(ct)$')) + geom_tile(data = res_long_df_QC_immune, aes(Tissue,Trait_Name), fill = NA, color = 'black', linewidth = 0.4, show.legend = FALSE) + theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1,size = label_size),axis.text.y = element_text(size = label_size),axis.title.x = element_text(size = label_size),axis.title.y = element_text(size = label_size), panel.background = element_rect(fill = 'white', color = NA), panel.grid = element_blank()) + xlab('Cell Type') + ylab('Complex Traits') + scale_x_discrete(expand = c(0,0)) + scale_y_discrete(expand = c(0,0))  # second layer has white tiles for those with FDRP > 0.1; final layer draws each tile's border exactly once, on top of all fills

      #ggsave(str_replace(plot_names[m],'\\.pdf$','_outlineMatch.pdf'),plot = p_tot, device = cairo_pdf, width = calc_width, height = calc_height, unit = 'cm') # used to be 40 // 20
	    ggsave(str_replace(plot_names[m],'\\.pdf$','_outlineMatch.png'),plot = p_tot, device = png, width = calc_width, height = calc_height, unit = 'cm') # used to be 40 // 20
  
  }
  
}