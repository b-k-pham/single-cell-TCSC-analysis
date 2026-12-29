# LDSC heritability (Table S8)

- `run_h2_paper_traits.py`: runs LDSC on the 14 traits in the paper
- `ldsc_h2_results.csv`: its results
- `h2_results/`: the LDSC logs
- `../output_tables.R`: builds the two halves of Table S8 from `ldsc_h2_results.csv` (run it from `applied_onek1k/`)

h2 is LDSC's "Total Observed scale h2". For the diseases it is not on the liability scale.

## Rerunning LDSC

This needs the GWAS summary statistics, which are not included. Run everything from inside this folder.

1. `git clone https://github.com/CBIIT/ldsc && git -C ldsc checkout 6c673952cee74bd5c57aef1555a03b1c015399a0`, then install the Python packages LDSC needs.
2. Put the European LD scores in `eur_w_ld_chr/` (`1.l2.ldscore.gz`, `1.l2.M_5_50`, ...).
3. Put each trait's summary statistics in `../sumstats/<trait>.sumstats.gz`. The trait names are listed in the script.
4. `python run_h2_paper_traits.py` (about 1 minute). It replaces `ldsc_h2_results.csv` and the logs.
