trait=$1

read -r N h2g <<< $(awk -F '\t' -v id=${trait} '$2 == id {print $5, $NF}' sumstats/Description_020324_TWAS.txt)

echo "The trait is: ${trait}"
echo "The sample size is: ${N}"
echo "The trait heritability is: ${h2g}"

Rscript TCSC/analysis/Run_TCSC.R ${trait},${h2g},${N}

# keep the GTEx results apart from the ones that ship with the TCSC repo and from ../onek1k_TCSC_results/
mkdir -p gtex_TCSC_results
cp "TCSC/results/TCSC_${trait}.txt" gtex_TCSC_results/
