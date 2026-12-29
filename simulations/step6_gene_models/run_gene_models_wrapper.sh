source ~/miniconda3/etc/profile.d/conda.sh
conda activate sctcsc

cd "$SLURM_SUBMIT_DIR" # the folder you ran sbatch from (step6_gene_models/)

sim=$1
ti=$2
ct_a_n=$3
ct_b_n=$4

python Dec_sim_genemodels.py $sim $ti $ct_a_n $ct_b_n


