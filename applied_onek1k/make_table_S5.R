# Builds Table S5: donors, cells and gene models for each OneK1K cell type
# Run from applied_onek1k/. Output: tables/onek1k_celltype_metrics.txt
library(tidyverse)

cells_per_ind = read.csv('analysis/onek1k_cells_per_ind.csv', header = F, col.names = c('celltype','cells_per_ind'))
inds_per_ct = read.csv('analysis/onek1k_ind_per_ct.csv', header = F, col.names = c('celltype','inds_per_ct'))
total_cells = read.csv('analysis/onek1k_cell_counts.csv', header = F, col.names = c('celltype','total_number_of_cells'))

# cell types without a folder have no gene models and get 0
weights_dir = 'weights/celltype_weights_v2'
if (!dir.exists(weights_dir)){stop('Gene models not found in ', weights_dir)}
count_models <- function(celltype){
  length(list.files(file.path(weights_dir, str_replace(celltype,' ','_')), pattern = '\\.wgt\\.RDat$'))
}

table_s5 = cells_per_ind %>% merge(inds_per_ct) %>% merge(total_cells) %>% arrange(celltype) %>%
  mutate(num_gene_models = map_int(celltype, count_models)) %>%
  dplyr::select(celltype,num_gene_models,inds_per_ct,total_number_of_cells,cells_per_ind)

total = data.frame(celltype = 'Total', num_gene_models = sum(table_s5$num_gene_models), inds_per_ct = NA,
                   total_number_of_cells = sum(table_s5$total_number_of_cells), cells_per_ind = NA)

dir.create('tables', recursive = TRUE, showWarnings = FALSE)
write.table(rbind(table_s5,total),'tables/onek1k_celltype_metrics.txt',sep = '\t',row.names = F,quote = F,na = '')
