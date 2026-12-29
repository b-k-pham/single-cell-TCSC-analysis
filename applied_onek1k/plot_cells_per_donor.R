library(tidyverse)

label_size = 20

df = read.csv('onek1k_filtered_cts_summary_stats.csv')
df$celltype = gsub(' ', '_', df$celltype)  # "B intermediate" -> "B_intermediate"

ct_order = df$celltype[order(-df$n_individuals, tolower(df$celltype))]
df$celltype = fct_rev(factor(df$celltype, levels = ct_order))

p = ggplot(df, aes(celltype, mean_cells_per_donor, fill = celltype)) +
  geom_col() +
  coord_flip() +
  theme(axis.text.x = element_text(size = label_size - 5),
        axis.text.y = element_text(size = label_size - 5),
        axis.title.x = element_text(size = label_size),
        axis.title.y = element_text(size = label_size),
        axis.line.x.bottom = element_line(linewidth = 0.5),
        axis.line.y.left = element_line(linewidth = 0.5),
        legend.position = 'none') +
  ylab('# Cells / # of Unique Donor') +
  xlab('Cell Type') +
  scale_y_continuous(expand = c(0, 0, 0, 15))

print(p)
ggsave('onek1k_cells_per_donor.png', plot = p, width = 9.6, height = 5.8, dpi = 150)
