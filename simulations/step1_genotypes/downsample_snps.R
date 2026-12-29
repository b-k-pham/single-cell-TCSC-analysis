if (basename(getwd()) == 'step1_genotypes') setwd('..') # all paths are relative to simulations/

library(data.table)
set.seed(123)
bim = fread('1KG_P3_hapmap3_by_chr/all_phase3_hapmap3_chr1.bim')
n_snps = 50000 #10,000 was enough for 10 tissues
df = data.frame(sample(bim$V2,n_snps,replace = F))

write.table(df,'1KG_P3_hmp3_snps.txt',sep = '\t',col.names = F,row.names = F,quote = F)