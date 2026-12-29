library(data.table)
library(Hmisc)
library(tidyverse)
library(dplyr)
library(progress)


source('utils/tcsc_utils.R')

coreg_path <- "analysis/InputCoreg_onek1k_TCSC.RData"
save_dir = 'onek1k_TCSC_results/main/'



# OLD SUMSTATS WITH TCSC ORIGINAL RELEASE
#trait_h2g_N <- fread('sumstats/alltraits.txt') #format: example: UKB_460K.body_BMIz as in first column in sumstats/alltraits.txt
# NEW UPDATED SUMSTATS FROM TIFFANY
#trait_h2g_N <- fread('sumstats/Description_020324_TWAS.txt') #format: example: UKB_460K.body_BMIz as in first column in sumstats/alltraits.txt
#trait_h2g_N = trait_h2g_N %>% select(c('Trait_Identifier','h2','N'))


#trait_h2g_N <- fread('sumstats/Sumstats2021_Update.txt') #format: example: UKB_460K.body_BMIz as in first column in sumstats/alltraits.txt
#trait_h2g_N = trait_h2g_N %>% select(c('Trait_Identifier','h2g','N'))
interest_sumstats = c('PASS_UC_deLange2017','PASS_Lupus','PASS_Rheumatoid_Arthritis','PASS_OA_Tachmazidou2019','PASS_IBD_deLange2017','PASS_CD_deLange2017','PASS_Celiac')
interest_traits = c('UKB_460K.blood_MEAN_CORPUSCULAR_HEMOGLOBIN','UKB_460K.blood_MEAN_SPHERED_CELL_VOL','UKB_460K.blood_MONOCYTE_COUNT','UKB_460K.blood_PLATELET_COUNT','UKB_460K.blood_PLATELET_DISTRIB_WIDTH','UKB_460K.blood_RED_COUNT','UKB_460K.blood_WHITE_COUNT')
interest_sumstats = c(interest_sumstats,interest_traits)
#interest_sumstats = c('PASS_IBD_deLange2017')
trait_h2g_N <- fread('sumstats/Description_020324_TWAS.txt') %>% filter(Trait_Identifier %in% interest_sumstats) %>% select(Trait_Identifier,h2,N)
colnames(trait_h2g_N) = c('Trait_Identifier','h2g','N')



bad_sstats = list()
bad_indices = c()
counter = 0

skip_to_next <- FALSE



pb <- progress_bar$new(total = nrow(trait_h2g_N), show_after = 0)
pb$tick(0)

do_gtex = FALSE

run_TCSC <- function(trait,h2g,N,coreg_path,do_gtex){
  res = run_TCSC_by_idx(trait,h2g,N,coreg_path,do_gtex,constrain_intercept_to_1 = FALSE)
  dir.create(save_dir,showWarnings = F,recursive = T)
  write.table(res, file = paste0(save_dir,"TCSC_onek1k_",trait,".txt"), row.names = F, col.names = T, sep = "\t", quote = F)
  
  return(res)
}

bad_sumstats = list()
bad_errors = list()
counter = 0

for (idx in 1:nrow(trait_h2g_N)){
  pb$tick()
  skip_to_next = FALSE
  trait <- trait_h2g_N[[idx,1]]
  h2g <- as.numeric(trait_h2g_N[[idx,2]])
  N <- as.numeric(trait_h2g_N[[idx,3]])
  tryCatch({
    run_TCSC(trait, h2g, N, coreg_path,do_gtex)
  }, error = function(e) {
    skip_to_next <<- TRUE  # Mark to skip this iteration if an error occurs
    err_msg <<- paste0(conditionMessage(e),' [in: ',substr(deparse(conditionCall(e))[1],1,100),']')
    cat('\nFAILED ',trait,': ',err_msg,'\n',sep = '')
  })
  
  
  if (skip_to_next){
    counter = counter + 1
    bad_sumstats[[counter]] = idx
    bad_errors[[counter]] = err_msg
    next
  }
}


if (counter > 0){
  cat('\n',counter,' of ',nrow(trait_h2g_N),' traits failed. Any files for them in ',save_dir,' are from an earlier run:\n',sep = '')
  for (k in 1:counter){
    cat('  ',trait_h2g_N[[bad_sumstats[[k]],1]],': ',bad_errors[[k]],'\n',sep = '')
  }
}
