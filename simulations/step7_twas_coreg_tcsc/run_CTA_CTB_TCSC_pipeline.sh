#!/bin/bash
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --time=1:00:00
#SBATCH --mem=16G
#SBATCH --partition=shared
#SBATCH --account=<account>
#SBATCH --job-name=run_TCSC_pb_sim
#SBATCH --array=1-100
#SBATCH --output=/dev/null
#SBATCH --error=/dev/null
#SBATCH --mail-user=<user>
#SBATCH --mail-type=BEGIN,END,FAIL

ct_a_n=$1
ct_b_n=$2
n_causal=$3
n_non_causal=$4
sim=$SLURM_ARRAY_TASK_ID

logfile="$SLURM_SUBMIT_DIR/run_TCSC_pb_sim_${sim}_${ct_a_n}_${ct_b_n}.out"

# Redirect stdout and stderr to logfile with both sim and ti in its name
exec > >(tee -a "$logfile") 2>&1

source ~/miniconda3/etc/profile.d/conda.sh
conda activate sctcsc

cd "$SLURM_SUBMIT_DIR" # submit from step7_twas_coreg_tcsc/

bash TCSC_sim_pipeline_cta_ctb_cluster.sh $sim $ct_a_n $ct_b_n $n_causal $n_non_causal
