if (basename(getwd()) == 'figure_S5') setwd('..') # all paths are relative to simulations/

# Makes the panels of Figure S5: gene model R2CV when each cell is log10-transformed and then summed
# (main simulations) vs. when cells are averaged and then log2-transformed (OneK1K data)
# Run after Dec_sim_genemodels_args.py has finished for both settings (see README.md).
# Input:  <setting>/<causal cells>_<non-causal cells>/weights/Dec_0.75_ggcoreg/
# Output: plots/FigureS5_<A-F>.png and tables/FigureS5_correlations.txt
library(tidyverse)
library(latex2exp)

n_sims = 10
n_ct = 10
n_genes = 100
panels = data.frame(panel = LETTERS[1:6], nqtl = rep(c(200,900),each = 3), cta = c(10,20,10), ctb = c(20,10,10))

load_r2cv <- function(setting,cta,ctb){
  expand_grid(sim = 1:n_sims, ct = 1:n_ct) %>% pmap_dfr(function(sim,ct){
    x = read.table(paste0(setting,'/',cta,'_',ctb,'/weights/Dec_0.75_ggcoreg/h2_r2_Dec_Group1_Tissue',ct,'_sim',sim,'.txt.gz'))
    x %>% filter(V2 <= n_genes) %>% transmute(sim = sim, ct = ct, nqtl = V1, gene = V2, r2cv = V5)
  }) %>% mutate(cta = cta, ctb = ctb)
}
load_all <- function(setting) map2_dfr(c(10,20,10),c(20,10,10),function(cta,ctb) load_r2cv(setting,cta,ctb))
models = inner_join(load_all('gene_models/log10_sum_log_then_agg'),load_all('gene_models/log2_mean_agg_then_log'),
                    by = c('sim','ct','nqtl','gene','cta','ctb'),suffix = c('_log10','_log2'))

dir.create('tables',showWarnings = FALSE)
dir.create('plots',showWarnings = FALSE)

panels$r = NA
for (i in 1:nrow(panels)){
  p = panels[i,]
  d = models %>% filter(nqtl == p$nqtl,cta == p$cta,ctb == p$ctb) %>% mutate(type = ifelse(ct == 1,'Causal','Non-causal'))
  if (nrow(d) != n_sims*n_ct*n_genes){stop('Expected ',n_sims*n_ct*n_genes,' gene models, found ',nrow(d))}
  panels$r[i] = cor(d$r2cv_log10,d$r2cv_log2)
  lims = range(c(d$r2cv_log10,d$r2cv_log2))
  g = ggplot(d,aes(x = r2cv_log10,y = r2cv_log2,color = type)) +
    geom_point(data = ~ filter(.x,type != 'Causal'),alpha = 0.25) + geom_point(data = ~ filter(.x,type == 'Causal'),alpha = 0.75) +
    geom_abline(intercept = 0,slope = 1,linewidth = 1,linetype = 'dashed') +
    xlab(TeX('Sum of $log_{10}$ Values $R^{2}_{CV}$')) + ylab(TeX('$log_{2}$ of Mean $R^{2}_{CV}$')) +
    scale_color_manual(name = 'Cell Type',values = c('Causal' = '#E96C0C','Non-causal' = '#1927DD')) + theme_bw() +
    ggtitle(paste0('Gene Model Comparison nQTL = ',p$nqtl,'\n Causal = ',p$cta,', Non-causal = ',p$ctb)) + coord_cartesian(xlim = lims,ylim = lims)
  ggsave(paste0('plots/FigureS5_',p$panel,'.png'),g,dpi = 300,width = 7,height = 6)
}
print(panels)
write.table(panels,'tables/FigureS5_correlations.txt',sep = '\t',row.names = F,quote = F)
