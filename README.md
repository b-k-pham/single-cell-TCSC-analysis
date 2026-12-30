# Investigating effects of heterogeneity in single cell RNA-sequencing data when accounting for co-regulation

**Contributors**:

* Benjamin Pham (bkpham@ucsd.edu)
* Xiaoyu Gui (xgui@ucsd.edu)
* Tiffany Amariuta (tamariutabartell@ucsd.edu)


This repository contains code for simulations and for the OneK1K applied analysis.


| Folder | Contents | Makes |
|---|---|---|
| `applied_onek1k/` | TCSC on OneK1K | Figures 4, 5, S3, S4 and S6; Tables S5-S8 |
| `simulations/` | Simulations | Figures 2, 3, S1, S2 and S5; Tables S1-S4 |

## Setup

Both folders use the same conda environment (Python and R). The OneK1K analysis can be run on both UNIX and Windows but the simulations can only be run on UNIX.

```bash
conda env create -f environment.yml
conda activate sctcsc
```

## Data to download

The code that trains the gene models and runs the OneK1K TWAS is not included. The outputs are in the [Zenodo repository](https://zenodo.org/records/25774246). Put each archive in the folder shown and extract it there with `tar -xvzf <archive>`.

| Archive | Extract in | Contents | Needed for |
|---|---|---|---|
| `twas_statistics_onek1k.tar.gz` | `applied_onek1k/` | `twas_statistics/onek1k/`: TWAS statistics for each cell type and trait | `Run_TCSC_main_res.R` |
| `onek1k_gene_models.tar.gz` | `applied_onek1k/` | `weights/celltype_weights_v2/`: FUSION gene models for the 17 cell types | `make_table_S5.R` |

These inputs for the OneK1K analysis are already in `applied_onek1k/`:

- `acc_dfs/`: R2 and heritability of each gene model
- `analysis/InputCoreg_onek1k_TCSC.RData`: co-regulation scores
- `sumstats/Description_020324_TWAS.txt`: sample size and heritability of each trait
- `bulk_results/`: GTEx whole blood results used for comparison ([how they were made](applied_onek1k/bulk_results/README.md))
- `ldsc/`: LDSC heritability results ([how they were made](applied_onek1k/ldsc/README.md))



## OneK1K analysis

The TCSC results are included in this repository so Figures 4 and 5 and Tables S6 and S7 can be made without running TCSC by running `get_tcsc_tables.R` and `Visualize_TCSC_main_res.R`. To re-run the analysis, Follow the steps in the [applied README](applied_onek1k/README.md).

## Simulations

The TCSC results are included in this repository. Figures 2, 3, S1 and S2 can be made without rerunning the simulations:

```bash
cd simulations/step8_figures_tables
Rscript plot_varying_TCSC_sims.R
```

For Tables S1-S4, run `inspect_TCSC_metrics.Rmd` in the same folder.

To re-run the analysis, follow the steps in the [simulations README](simulations/README.md).

## Data sources

- OneK1K: GEO [GSE196830](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE196830)
- 1000 Genomes phase 3: [PLINK 2 resources](https://www.cog-genomics.org/plink/2.0/resources#phase3_1kg)
- GTEx: dbGaP phs000424.v9.p2
