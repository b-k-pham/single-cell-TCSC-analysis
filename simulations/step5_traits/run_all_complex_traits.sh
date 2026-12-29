cd "$(dirname "$0")" || exit 1 # this step's folder

ve_gene=0.1
ve_snp=0
ngwas=10000

for sim in {1..100};
do
  Rscript Dec_MultiTissueAnalysis_MakeComplexTrait.R ${sim}_${ve_gene}_${ve_snp}_${ngwas} #depends on complex trait and gene models
done