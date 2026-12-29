# Applied analysis with OneK1K Gene Models

Code for Figures 4, 5, S3, S4, and S6 and Tables S5-S8.

These simulations were conducted on a Slurm high performance computing cluster. The job submission scripts are included in each step.

## OneK1K analysis

After extracting the two OneK1K archives (see [Data to download](#data-to-download)), run `Run_TCSC_main_res.R`. Then run `get_tcsc_tables.R` and `Visualize_TCSC_main_res.R`. The others can run in any order.

| Script | Output | In the paper |
|---|---|---|
| `Run_TCSC_main_res.R` | `onek1k_TCSC_results/main/`, one file per trait | |
| `get_tcsc_tables.r` | `TCSC_onek1k_bulk_blood_trait.txt`<br>`TCSC_onek1k_bulk_immune_disease.txt` | Table S6<br>Table S7 |
| `Visualize_TCSC_main_res.R` | `figures_for_pub/TCSC_heatmap_QC_blood_*`<br>`figures_for_pub/TCSC_heatmap_QC_immune_*` | Figure 4<br>Figure 5 |
| `make_table_S5.R` | `tables/onek1k_celltype_metrics.txt` | Table S5 |
| `output_tables.R` | `tables/ldsc_h2_disease.txt`<br>`tables/ldsc_h2_blood_traits.txt` | Table S8 |
| `plot_cells_per_donor.R` | `onek1k_cells_per_donor.png` | Figure S3 |
| `plot_r2cv_per_ct.R` | `figures_for_pub/supp/Supp_r2cv_per_ct.png` | Figure S4 |
| `plot_accuracy_per_ct.R` | `figures_for_pub/supp/Supp_accuracy_per_ct.png` | Figure S6 |


### Steps that need data not included here

These scripts need donor-level data, which we cannot share. Their outputs are included.

| Script | Needs | Makes |
|---|---|---|
| `generate_onek1k_filtered_ct_summary_stats.py` | `cell_meta.csv` (OneK1K cell metadata) | `onek1k_filtered_cts_summary_stats.csv` and the cell and donor counts in `analysis/` |
| `make_acc_dfs.R` | `weights/score_files/` (predicted expression for 500 OneK1K donors) | `acc_dfs/` |
| `generate_design_mat_and_coreg_main_res.R` | `weights/score_files/` | `analysis/InputCoreg_onek1k_TCSC.RData` |