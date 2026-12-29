library(tidyverse)
library(data.table)

dir.create("figures_for_pub/supp", recursive = TRUE, showWarnings = FALSE)
acc_paths = list.files('acc_dfs/', full.names = T)
summary_dfs = list()
for (q in 1:length(acc_paths)){
  ct = str_split(basename(acc_paths[q]), '_onek1k')[[1]][1]
  dat = fread(acc_paths[q])
  # keep gene models with h2 > 0 and R2.cv > 0 (same gene filter as the main TCSC run)
  dat = dat %>% filter(V5 > 0, V3 > 0)
  stopifnot(all(is.finite(dat$V2)))
  summary_dfs[[q]] = dat %>% summarise(ct = ct, mean_acc = mean(V2), sd_acc = sd(V2), n = nrow(dat))
}
summary_dfs = do.call('rbind', summary_dfs)

alpha = 0.05
alpha_adj = alpha   # unadjusted 95% CI
Z_stat = qnorm(1 - alpha_adj / 2)

summary_dfs2 = summary_dfs %>%
  mutate(acc.lower.CI = mean_acc - Z_stat * sd_acc / sqrt(n),
         acc.upper.CI = mean_acc + Z_stat * sd_acc / sqrt(n))
print(summary_dfs2)

# same cell type order as plot_cells_per_donor.R: by sample size (n_individuals), largest at top, ties alphabetical.
# coord-style ordering: y = factor, first level at the bottom, so reverse
ct_info = read.csv('onek1k_filtered_cts_summary_stats.csv')
ct_info$celltype = gsub(' ', '_', ct_info$celltype)
ct_order = ct_info$celltype[order(-ct_info$n_individuals, tolower(ct_info$celltype))]
stopifnot(setequal(ct_order, summary_dfs2$ct))
summary_dfs2$ct = fct_rev(factor(summary_dfs2$ct, levels = ct_order))

p = ggplot(summary_dfs2, aes(y = ct, x = mean_acc)) +
  geom_errorbar(aes(xmin = acc.lower.CI, xmax = acc.upper.CI, color = ct)) +
  geom_point() +   # points drawn last so they sit on top of the bars
  xlab('Accuracy') + ylab('Cell Type') +
  theme(legend.position = 'none')

print(p)
ggsave('figures_for_pub/supp/Supp_accuracy_per_ct.png', plot = p, width = 6.5, height = 5, dpi = 150)
