library(data.table)
library(tidyverse)
library(ggnewscale)
library(scales)


res_path = 'gtex_TCSC_results'
res_files = list.files(res_path, pattern = 'TCSC_', full.names = T)
res_files = res_files[!grepl("Trait", res_files)]


res_long_df = list()
for (z in 1:length(res_files)) {
  trait = tools::file_path_sans_ext(str_split(string = basename(res_files[z]), pattern = 'TCSC_')[[1]][2])
  res = fread(res_files[z])
  res$Trait = trait
  res_long_df[[z]] = res
}

res_long_df = rbindlist(res_long_df)

FDR_thresh = 0.1
  
res_long_df_QC = res_long_df %>%mutate(Proph2 = ifelse(Proph2 > 1,1,Proph2)) %>%mutate (Proph2 = ifelse(Proph2 < 0,0,Proph2)) %>% mutate(is_sig = ifelse(FDRP <= FDR_thresh,1,0))

res_long_df_QC$is_sig = factor(res_long_df_QC$is_sig,levels = c('0','1'))

trait_mat <- fread('sumstats/Description_020324_TWAS.txt')%>% select(Trait_Identifier,h2,N,`Trait Name`)
colnames(trait_mat)[1] = 'Trait'
colnames(trait_mat)[4] = 'Trait_Name'
trait_mat = trait_mat %>% mutate(Trait_Name = ifelse(Trait_Name == 'Osteoarthritis anywhere (OA)','Osteoarthritis',Trait_Name))


res_long_df_QC_nicenames = res_long_df_QC %>% merge(trait_mat) %>% filter(Tissue != 'AllTissues')

write.table(res_long_df_QC_nicenames,'bulk_results_long_df.txt',row.names = F,quote = F,sep = '\t')


label_size = 20
max_proph2 = 0.3 
p1 = ggplot(res_long_df_QC_nicenames,aes(Tissue,Trait_Name,fill = Proph2)) + geom_tile(color = 'black', show.legend = FALSE) + theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1,size = label_size),axis.text.y = element_text(size = label_size),axis.title.x = element_text(size = label_size),axis.title.y = element_text(size = label_size)) + scale_fill_gradient(low = "white", high = "darkblue",limits = c(0,max_proph2))  + new_scale_fill()

p_tot = p1 + geom_tile(data = res_long_df_QC_nicenames, aes(Tissue,Trait_Name,fill = is_sig,alpha = is_sig), color = 'black',size = 0.5) + scale_fill_manual(values = c('white','NA'),guide = FALSE) + scale_alpha_discrete(range = c(1,0),guide = FALSE) + theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1,size = label_size),axis.text.y = element_text(size = label_size),axis.title.x = element_text(size = label_size),axis.title.y = element_text(size = label_size)) + new_scale_fill() + geom_tile(data = res_long_df_QC_nicenames, aes(Tissue,Trait_Name,fill = Proph2,width=0.8, height=0.8), color = NA) + scale_fill_gradient(low = "white", high = "darkblue",limits = c(0,max_proph2)) +xlab('Cell Type') + ylab('Trait') + theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank(),
panel.background = element_blank(), axis.line = element_line(colour = "black"),legend.text = element_text(size = 18),legend.title = element_text(size = 18),legend.key.size = unit(2, "cm"))

ggsave('bulk_res.pdf',plot = p_tot, width = 40, height = 20, unit = 'cm')