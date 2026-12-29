type=large
trait=$1


mkdir -p TCSC/twas_statistics/320EUR_GTEx/${trait}/
for tissue in `cat TCSC/analysis/TissuesA.txt`
do
Rscript TCSC/analysis/concat_chrs.R ${trait},${tissue},${type}
done


mkdir -p TCSC/twas_statistics/allEUR_GTEx/${trait}/
type=small
for tissue in `cat TCSC/analysis/TissuesB.txt`
do
Rscript TCSC/analysis/concat_chrs.R ${trait},${tissue},${type}
done

type=large
for tissue in `cat TCSC/analysis/TissuesC.txt`
do
Rscript TCSC/analysis/concat_chrs.R ${trait},${tissue},${type}
done