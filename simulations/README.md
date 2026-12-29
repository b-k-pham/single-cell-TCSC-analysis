# TCSC simulations with pseudobulked single-cell data

Code for Figures 2, 3, S1, S2 and S5 and Tables S1-S4. Each step has its own folder. Go into that folder and run its commands from there, e.g. `cd step8_figures_tables`. All input and output paths below are relative to this folder (`simulations/`).

These simulations were conducted on a Slurm high performance computing cluster. The job submission scripts are included in each step.

## Software

- PLINK 1.9 and PLINK 2 (`plink`, `plink2` on your path)
- GCTA 1.21 from [FUSION](https://github.com/gusevlab/fusion_twas), at `fusion_twas-master/gcta_nr_robust` (Linux only)
- Python and R, with all the packages used: `conda env create -f ../environment.yml`, then `conda activate sctcsc`

Before step 6, check that GCTA runs on your system. If it crashes, the gene models still finish, but every heritability is 0 with p = 1.

## Steps

> [!IMPORTANT]
> Steps 1-5 only need to be run once. The outputs of steps 3 and 4 are included. 
> In this simulation setting, cell type 1 is always causal while cell types 2-10 are not (tagging). 
> For a specific cell type (causal or tagging), cells per donor varies in steps of: 5, 10, 15, 20, 25, 50 or 100.
> The cells per donor for the cell type that does not vary is set to 10.

> [!NOTE]
> The original eQTL effects are stored in `eQTLS_1000sims_Dec.tar.gz`.
> The original TCSC outputs are stored in `sim_TCSC_results.tar.gz`. These files are also put together in a more readable Excel table in `Sim_full_results/`.
> Extract these archives to create `eQTLs_1000sims_Dec/` and `TCSC_varying/` directories.


| Step | Folder | Command | Makes |
|---|---|---|---|
| 1. Genotypes | `step1_genotypes/` | `bash 1KG_P3_preprocessing.sh` | 50,000 chromosome 1 SNPs in `for_cts/`. Needs the 1000 Genomes phase 3 files `all_phase3.{pgen,pvar}.zst`, `all_phase3.psam`, and `deg2_phase3.king.cutoff.out.id` from the PLINK 2 resources page under 2016-05-05 primary release |
| 2. Simulated cohorts | `step2_cohorts/` | `python Dec_sim_get_gwas_geno.py 10000`<br>`python Dec_sim_get_imp_geno.py` | GWAS (10,000 people) and eQTL (1,500 people) genotypes |
| 3. Causal genes | `step3_causal_genes/` | `Rscript Dec_diseasegeneEffectSizes.R` | `Dec_Y{1,2}_alpha_nCausalGenes100.txt.gz` (already included) |
| 4. eQTL effects | `step4_eqtl_effects/` | `Rscript Dec_Sim_eQTL_EffectSizes.R` | `eQTLs_1000sims_Dec/`, `Dec_cish2_pergene_toachievebettercoreg.txt` and `Dec_coreg_genepairs.txt` (already included; rerunning overwrites them) |
| 5. Traits | `step5_traits/` | `for sim in {1..100}; do python Dec_sim_genetraits.py $sim 0.1 10000; done`<br>`bash run_all_complex_traits.sh` | `genetraits/`, `ComplexTraits/` |
| 6. Gene models | `step6_gene_models/` | `sbatch run_gene_models_parallel_CTB_ti.sh <cell type> <causal cells> <non-causal cells>` | `gene_models/<causal cells>_<non-causal cells>/` |
| 7. TWAS, co-regulation, TCSC | `step7_twas_coreg_tcsc/` | `bash TCSC_sim_pipeline_cta_ctb_cluster.sh <simulation> <causal cells> <non-causal cells> <n> <n>` | `TCSC_varying/<n>_<n>/<causal cells>_<non-causal cells>/` |
| 8. Figures and tables | `step8_figures_tables/` | `Rscript plot_varying_TCSC_sims.R`<br>Run `inspect_TCSC_metrics.Rmd` | `plots/T10/` (Figures 2, 3, S1 and S2)<br>`tables/ST{1,2,3,4}_unformatted.xlsx` (Tables S1-S4), `Sim_full_results/` and the trend tests in the text |

Before step 6, replace the placeholders in the Slurm scripts in `step6_gene_models/` and `step7_twas_coreg_tcsc/`: `<account>` and `<user>` (your email). Submit each script from its own folder. Each job runs simulations 1-100.

> [!WARNING]
> In Step 6, rerunning `Dec_sim_genemodels.py` adds to existing output files. Delete a failed job's output before rerunning it, or genes will be duplicated.

To submit all gene models, from `step6_gene_models/`:

```bash
for cells in "10 5" "10 10" "10 15" "10 20" "10 25" "10 50" "10 100" "5 10" "15 10" "20 10" "25 10" "50 10" "100 10"; do
  for ct in {1..10}; do sbatch run_gene_models_parallel_CTB_ti.sh $ct $cells; done
done
```

When they have finished, run step 7 for every simulation (1-100), cell-count setting, and eQTL sample size `<n>` (200 and 900). For example, for one setting, from `step7_twas_coreg_tcsc/`:

```bash
for sim in {1..100}; do bash TCSC_sim_pipeline_cta_ctb_cluster.sh $sim 10 20 200 200; done
```

Step 8 reads the results from `causal_varying/` and `noncausal_varying/`. Copy them there when all of step 7 has finished (`10_10` goes in both). Run the following snippet from `simulations/`. 

> [!WARNING]
> Running the snippet below overwrites the results included in this repository.

```bash
for n in 200 900; do
  dir=TCSC_varying/${n}_${n}
  mkdir -p $dir/causal_varying $dir/noncausal_varying
  for cells in 5 10 15 20 25 50 100; do
    cp -r $dir/${cells}_10 $dir/causal_varying/
    cp -r $dir/10_${cells} $dir/noncausal_varying/
  done
done
```

## Tables and figures

| Table | Figure | eQTL sample size | Cells per donor that vary |
|---|---|---|---|
| S1 | 2 | 200 | non-causal |
| S2 | S1 | 200 | causal |
| S3 | 3 | 900 | non-causal |
| S4 | S2 | 900 | causal |



## Figure S5

Compares gene models from two ways of making pseudobulk: log10 of each cell and then the sum (main simulations), or the mean and then log2 (OneK1K data). We compared 10 simulations, 10 cell types, and 100 genes aross these two approaches.

Steps 1, 2 and 4 must be complete. The scripts are in `figure_S5/`; from there, run `bash run_TCSC_S5_comparison.sh`.





