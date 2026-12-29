#!/usr/bin/env bash
# Download the GTEx gene expression models used by TCSC (Amariuta et al.).
# Run from bulk_results/, after cloning TCSC there (see README.md).
set -e
top=$(pwd)
url=https://storage.googleapis.com/broad-alkesgroup-public/TCSC/GeneExpressionModels

# A. tissues downsampled to N = 320 -> TCSC_weight_files/weights/v8_320EUR/
mkdir -p "$top/TCSC_weight_files"; cd "$top/TCSC_weight_files"
for tissue in $(cat "$top/TCSC/analysis/TissuesA.txt"); do
  wget "$url/eQTL_samplesize_320/${tissue}.tar.gz"
  tar zxvf "${tissue}.tar.gz"
done

# B. small tissues, all samples -> TCSC_weight_files/v8_allEUR/weights/
mkdir -p "$top/TCSC_weight_files/v8_allEUR"; cd "$top/TCSC_weight_files/v8_allEUR"
for tissue in $(cat "$top/TCSC/analysis/TissuesB.txt"); do
  wget "$url/eQTL_samplesize_all/${tissue}.tar.gz"
  tar zxvf "${tissue}.tar.gz"
done

# C. meta-analyzed tissues -> TCSC_weight_files/v8_320EUR/weights/v8_320EUR/
mkdir -p "$top/TCSC_weight_files/v8_320EUR"; cd "$top/TCSC_weight_files/v8_320EUR"
for tissue in $(cat "$top/TCSC/analysis/TissuesC.txt"); do
  wget "$url/eQTL_samplesize_320/${tissue}.post.meta.tar.gz"
  tar zxvf "${tissue}.post.meta.tar.gz"
done
