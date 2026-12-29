cd "$(dirname "$0")" || exit 1 # this step's folder

ve_gene=0.1
ve_snp=0
ngwas=10000
sim=$1
ncta=$2
nctb=$3
n_causal=$4
n_non_causal=$5


Rscript sim_TWASsumstats_gene_model.R ${sim}_${ve_gene}_${ve_snp}_${ngwas}_${ncta}_${nctb}_${n_causal}_${n_non_causal}
Rscript Get_Gene_CoRegMatrices_jumble_gene_model.R ${sim}_${ncta}_${nctb}_${n_causal}_${n_non_causal}
Rscript TCSC_Dec_Sims_Group1_varynQTL_ggcoreg_JumbleeQTLsamp_T_gene_model.R ${sim}_${ve_gene}_${ve_snp}_${ngwas}_${ncta}_${nctb}_${n_causal}_${n_non_causal}
