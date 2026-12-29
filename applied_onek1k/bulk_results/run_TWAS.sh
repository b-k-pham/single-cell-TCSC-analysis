
#A. GTEx tissues that we downsampled to N = 320 individuals
trait=$1
your_genomewide_sumstats=sumstats/${trait}.sumstats

mkdir -p results_320/v8_320EUR.${trait}/

for tissue in `cat TCSC/analysis/TissuesA.txt`
do
for chr in {1..22}
do
Rscript ./fusion_twas/FUSION.assoc_test.R --sumstats $your_genomewide_sumstats --weights TCSC/weights/320EUR_metatissues/${tissue}.pos --weights_dir TCSC_weight_files/weights/v8_320EUR --ref_ld_chr LDREF/1000G.EUR. --chr $chr --out results_320/v8_320EUR.${trait}/v8_320EUR.${trait}.${tissue}.${chr}.dat
done
done

mkdir -p results_all/v8_allEUR.${trait}/


#B. GTEx tissues with small sample size that we could not downsample
for tissue in `cat TCSC/analysis/TissuesB.txt`
do
for chr in {1..22}
do
Rscript ./fusion_twas/FUSION.assoc_test.R --sumstats $your_genomewide_sumstats --weights TCSC/weights/allEUR_tissues/v8_allEUR_${tissue}_blup.pos --weights_dir TCSC_weight_files/v8_allEUR/weights --ref_ld_chr LDREF/1000G.EUR. --chr $chr --out results_all/v8_allEUR.${trait}/v8_allEUR.${trait}.${tissue}.${chr}.dat
done
done

mkdir -p results_320/v8_320EUR.${trait}/
#C. Meta-analyzed GTEx tissues which had small sample size and high genetic correlation to another GTEx tissue 
for tissue in `cat TCSC/analysis/TissuesC.txt`
do
for chr in {1..22}
do
Rscript ./TCSC/analysis/FUSION.assoc_test.meta.R --sumstats $your_genomewide_sumstats --weights TCSC/weights/320EUR_metatissues/${tissue}.pos --weights_dir TCSC_weight_files/v8_320EUR/weights/v8_320EUR --ref_ld_chr LDREF/1000G.EUR. --chr $chr --out results_320/v8_320EUR.${trait}/v8_320EUR.${trait}.${tissue}.${chr}.dat
done
done
