cd "$(dirname "$0")/.." || exit 1 # all paths are relative to simulations/

plink2 --zst-decompress all_phase3.pgen.zst all_phase3.pgen # decompress zst before use
plink2 --zst-decompress all_phase3.pvar.zst all_phase3.pvar # decompress zst before use

plink2 --pfile all_phase3 --max-alleles 2 --remove deg2_phase3.king.cutoff.out.id --make-bed --allow-extra-chr --out all_phase3 # remove multiallelic SNPs, remove parent-child, sibships, and second-degree relationship people, make .bim/.bed/.fam files

mkdir -p 1KG_P3_hapmap3_by_chr for_cts
for chr in {1..22};
do
plink --bfile all_phase3 --chr $chr --extract w_hm3.snplist --make-bed --out 1KG_P3_hapmap3_by_chr/all_phase3_hapmap3_chr${chr} --allow-extra-chr
done

# Pick 50,000 chromosome 1 SNPs (writes 1KG_P3_hmp3_snps.txt) and extract them for the simulations
Rscript step1_genotypes/downsample_snps.R
plink --bfile 1KG_P3_hapmap3_by_chr/all_phase3_hapmap3_chr1 --extract 1KG_P3_hmp3_snps.txt --make-bed --out for_cts/1KG_phase3_hapmap3_chr1_50k_SNPs
