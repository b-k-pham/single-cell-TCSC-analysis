library(tidyverse)
library(data.table)
library(Hmisc)
source('utils/acc_utils.R')


doesnt_work = list() # something wrong with the weights

tg_file = fread('analysis/onek1k_and_gtex_meta_tgs.txt')


# DO onek1k only.
tg_file = tg_file %>% filter(Source  == 'onek1k')

cts = tg_file$MetaTissue
sources = tg_file$Source


for (z in 1:length(cts)){
    ct = cts[z]
    source = sources[z]
    print(paste0('Starting: ',ct))
    tryCatch({
	make_acc_df(ct,source = source)},error = function(e){ # V1 = acc, V2 = R2.cv, V3 = h2.gcta, V4 = h2.gcta.pval
	num_error = num_error + 1
	doesnt_work[[num_error]] = ct
	err <- e
	})
}