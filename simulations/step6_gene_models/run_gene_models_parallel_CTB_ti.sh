#!/bin/bash
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --time=6:00:00
#SBATCH --mem=16G
#SBATCH --partition=shared
#SBATCH --account=<account>
#SBATCH --job-name=make_gene_model_CTB
#SBATCH --array=1-100
#SBATCH --output=/dev/null
#SBATCH --error=/dev/null
#SBATCH --mail-user=<user>
#SBATCH --mail-type=BEGIN,END,FAIL

ti=$1
ct_a_n=$2
ct_b_n=$3

sim=$SLURM_ARRAY_TASK_ID

#logfile="$SLURM_SUBMIT_DIR/run_gene_model_${sim}_${ti}.out"

# Redirect stdout and stderr to logfile with both sim and ti in its name
#exec > >(tee -a "$logfile") 2>&1

bash "$SLURM_SUBMIT_DIR/run_gene_models_wrapper.sh" $sim $ti $ct_a_n $ct_b_n
