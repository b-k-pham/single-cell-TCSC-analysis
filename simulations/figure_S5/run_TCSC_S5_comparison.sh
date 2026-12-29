cd "$(dirname "$0")" || exit 1 # this step's folder

for cells in "10 20" "20 10" "10 10"; do
  for sim in {1..10}; do
    for ct in {1..10}; do
      python Dec_sim_genemodels_args.py $sim $ct $cells --genes 1-100 --log log10 --pb_mode sum --pb_order log_then_agg --out_root gene_models
      python Dec_sim_genemodels_args.py $sim $ct $cells --genes 1-100 --log log2 --pb_mode mean --pb_order agg_then_log --out_root gene_models
    done
  done
done
Rscript make_figure_S5.R
