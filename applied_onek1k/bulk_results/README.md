# GTEx (bulk) TCSC results

GTEx TCSC results for the 14 traits in the paper. The whole blood rows are the bulk comparison in the OneK1K figures and tables.
Everything here runs from inside `bulk_results/`, so nothing is mixed with `../onek1k_TCSC_results/` or `../twas_statistics/`.

- `gtex_TCSC_results/`: TCSC output, one file per trait
- `process_bulk_res.R`: combines those files into `bulk_results_long_df.txt` and makes a heatmap of the GTEx TCSC results.
- `bulk_results_long_df.txt`: read by `../Visualize_TCSC_main_res.R` and `../get_tcsc_tables.R`

## Full rerun

1. Get the code and LD reference:

```
git clone https://github.com/TiffanyAmariuta/TCSC && git -C TCSC checkout 8cdd0c4701b410af3afd12a5b09dd4b569e6e904
git clone https://github.com/gusevlab/fusion_twas && git -C fusion_twas checkout 9346c1222bffbb34499fa7a8e23c1b701b55cb05
sed -i 's|here("utils","plink_utils.R")|here("fusion_twas/utils","plink_utils.R")|' fusion_twas/FUSION.assoc_test.R
wget https://data.broadinstitute.org/alkesgroup/FUSION/LDREF.tar.bz2 && tar xjvf LDREF.tar.bz2
```

The empty `.here` file makes R's `here()` treat this folder as the project root. The `sed` edit needs it.

2. `bash download_and_unzip_TCSC_ge_weights.sh`
3. Put the GWAS summary statistics in `sumstats/` as `<trait>.sumstats`.
4. For each trait: `bash pipeline.sh <trait>` (TWAS, then TCSC; logs go to `logs/`).
5. Run `process_bulk_res.R`.
