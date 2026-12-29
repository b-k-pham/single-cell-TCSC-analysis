library(tidyverse)
library(data.table)
library(Hmisc)

source('utils/design_mat_utils.R')
source('utils/coreg_mat_utils.R')

### MAKE DESIGN MATRIX

doesnt_work = list() # something wrong with the weights

tg_file = fread('analysis/onek1k_and_gtex_meta_tgs.txt')


# DO onek1k only.
tg_file = tg_file %>% filter(Source  == 'onek1k')

cts = tg_file$MetaTissue
sources = tg_file$Source


num_error = 0
r2cv_thresh = 0
r2pv_thresh = NA
h2_thresh = 0
h2pv_thresh = NA
#ct = 'B_intermediate'
#fread(paste0('acc_dfs/',ct,'_onek1k_accs.txt')) %>% filter(V3 > r2cv_thresh) %>% filter(V4 > h2_thresh) %>% filter(V5 < h2pv_thresh)
#fread(paste0('acc_dfs/',ct,'_onek1k_accs.txt')) %>% filter(V3 >= r2cv_thresh) %>% filter(V5 <= h2pv_thresh)
for (z in 1:length(cts)){
  err <- NULL
  #ct = 'B_intermediate' #cts[z]
  #source = '1k1k' #sources[z]
  ct = cts[z]
  source = sources[z]
  print(paste0('Starting: ',ct))
  
  generate_design_mat(ct,TRUE,r2cv_thresh,r2pv_thresh,h2_thresh,h2pv_thresh,source)

  if (!is.null(err)) {
    next  # Skip to the next iteration
  }
}

### MAKE COREGULATION MATRIX

ciswindow <- 1e6

gene_ref <- fread("analysis/onek1k_annotated_genes.txt") #might not have all genes including genes from small tissues (missing 2) from tissue 10
gtex <- fread("analysis/gene_annotation.txt.gz", header = F, sep = "\t")

calculate_coregulation


gene_ref <- common_generef_gtex(gene_ref,gtex)


y <- fread('analysis/onek1k_and_gtex_meta_tgs.txt', header = T) %>% filter(Source == 'onek1k')
tissues <- y$MetaTissue
sources <- y$Source


ntissues = length(tissues) # should be length(tissues)


test = calculate_coregulation_matrix(ntissues, tissues, sources, gene_ref, ciswindow)
dir.create('coregulation_scores/',recursive = T, showWarnings = F)
write.table(test, file = paste0("coregulation_scores/CoregulationMatrix_onek1k.txt"), row.names = F, col.names = F, sep = "\t", quote = F)

### FORMAT COREGULATION MATRIX

gene_ref <- fread("analysis/onek1k_annotated_genes.txt") #might not have all genes including genes from small tissues (missing 2) from tissue 10
gtex <- fread("analysis/gene_annotation.txt.gz", header = F, sep = "\t")

gene_ref <- common_generef_gtex(gene_ref,gtex)

y <- fread('analysis/onek1k_and_gtex_meta_tgs.txt', header = T) %>% filter(Source =='onek1k')
tissues <- y$MetaTissue
y_sources <- y$Source

# n_eqtl <- sapply(1:length(tissues), function(x) sum(y$N_EUR[which(y$MetaTissue == tissues[x])])) #find total available sample size from GTEx data after accounting for meta-analysis of tissues
# small_tissues <- which(n_eqtl < 320)
# normal_tissues <- c(1:length(tissues))[-small_tissues] #in primary analysis, these tissues are subsampled such that eQTL sample size = 320

#X <- as.matrix(fread("TCSC/coregulation_scores/CoregulationMatrix_320orlessGTEx_062122.txt.gz", header = F))


ntissues = length(tissues) # should be length(tissues) for all
#i = 1


coreg_path = paste0("coregulation_scores/CoregulationMatrix_onek1k.txt")
X <- as.matrix(fread(coreg_path, header = F))

remove_genes1 <- unique(which(is.na(rowSums(X)))) 
remove_genes2 <- unique(which(rowSums(X) == 0))
remove_genes <- unique(c(remove_genes1,remove_genes2))

transcripts <- c()
starts <- c()
chrs <- c()
tissueassign <- c()
tissueassign_labels <- c()
sources <- c()


for (i in 1:ntissues){
  res = process_tissue(i,tissues,y_sources,gene_ref)
  transcripts <- c(transcripts,res$transcripts)
  starts <- c(starts,res$starts)
  chrs <- c(chrs,res$chrs)
  tissueassign <- c(tissueassign, res$tissueassign)
  tissueassign_labels <- c(tissueassign_labels,res$tissueassign_labels)
  sources <- c(sources,res$sources)
}


if(length(remove_genes)>0){
  transcripts <- transcripts[-remove_genes]
  starts <- starts[-remove_genes]
  chrs <- chrs[-remove_genes]
  tissueassign <- tissueassign[-remove_genes]
  tissueassign_labels <- tissueassign_labels[-remove_genes]
  sources <- sources[-remove_genes]
  X <- X[-remove_genes,]
}

chrs = unlist(str_split(chrs,'chr'))
chrs = as.numeric(chrs[chrs!=''])

save(list=c("X","transcripts","starts","chrs","tissueassign","tissueassign_labels","sources"), file = paste0("analysis/InputCoreg_onek1k_TCSC.RData"))