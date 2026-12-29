#!/usr/bin/env python
import argparse as ap
import sys
import numpy as np
import pandas as pd
from pandas_plink import read_plink
import random
import warnings
#from sklearn.utils.testing import ignore_warnings #not loading 
import time
import subprocess, os
import gzip
import os.path  #new
from os import path  #new

from pathlib import Path

import uuid

from genemodel_sims_funcs import *

os.chdir(Path(__file__).resolve().parent.parent) # all paths are relative to simulations/

# SIMULATE RUNNING AN EQTL STUDY + DERIVE WEIGHTS FOR CIS SNP GENE MODELS 

sim = int(sys.argv[1])
print(sim)
ti = int(sys.argv[2])
print(ti)

from time import perf_counter
time_start = perf_counter() 

nGenesTot = 1000
nvar = 5 
#samplesizes = [100,200,300,500,1000,1500]
#samplesizes = [200,300,500,600,800,900,1000,1500] # keep 200,300,500,1000,1500 for comparison to Tiffany's figures but now add 600,800,900 since those are the binned TCSC cell type sample sizes.
samplesizes = [200,500,900]
# Change to samplesizes that reflect actual onek1k tissue samplesizes!
#per_ct_count = pd.read_csv('onek1k_ind_per_ct.csv',header = None)
#samplesizes = per_ct_count.iloc[:,1].unique().tolist()
#samplesizes = [14] # this is the only tissue missing.


filename = "eQTLs_1000sims_Dec/Dec_sims_eQTLeffectsizes_0.75rg_SNPpolygen5_tissue%s_sim%s.txt.gz" % (ti,sim) 
b_qtls_df = pd.read_csv(filename, sep = "\t", header = None) #flag
b_qtls = np.array(b_qtls_df) #flag
nCausalGenes = 100

filename = "Dec_cish2_pergene_toachievebettercoreg.txt"
gene_cish2 = pd.read_csv(filename, sep = "\t", header = None)
gene_cish2 = np.array(gene_cish2)

genenum = []
for i in range(1,nGenesTot+1):
    a = [i]*nvar
    genenum = np.concatenate((genenum,a))

bim, fam, G_all = read_plink("for_cts/1KG_phase3_hapmap3_chr1_50k_SNPs", verbose=False)
G_all = G_all.T
bim = np.array(bim)

filename = "Simulated_eQTL_Cohort_for_ImputedExpression.txt.gz" # 1500 subjects x 50000 SNPs
z_eqtl = np.array(pd.read_csv(filename, sep = "\t", header = None))

#import code
#code.interact(local=locals()) #remember need to activate python 3 otherwise libraries don't work. 
count_g = 0
count_g_n = np.zeros(len(samplesizes))
#count_g_n100 = 0
#count_g_n200 = 0
#count_g_n300 = 0 
#count_g_n500 = 0 
#count_g_n1000 = 0 
#count_g_n1500 = 0


CTA_num_cells_per_person = int(sys.argv[3])
CTB_num_cells_per_person = int(sys.argv[4])
gene_model_dir = 'gene_models/'+str(CTA_num_cells_per_person)+'_'+str(CTB_num_cells_per_person)+'/' # if CTA = 5 and CTB = 100, then dir should be 5_100/


if ti == 1: # CT_A has 5 cells per person
    num_cells_per_person = CTA_num_cells_per_person
    print('This is causal cell type!')
else:
    num_cells_per_person = CTB_num_cells_per_person # CT_B has 100 cells per person
    print('This is tagging cell type!')
    
    
### pb related params
pb_log_func = np.log10 # np.log10, np.log2, or np.log (nat log) but these dont matter w.r.t gene_model R2s.
pb_mode = 'sum' # sum or mean. This also doesn't matter in sims because y is standardized and scaled.


for gene in range(1,nGenesTot+1):
    np.random.seed(int(sim*gene))    
    x = np.where(genenum == gene)[0]
    min_snp = int(b_qtls[np.min(x),2]) #make 1-indexed values 0-indexed for python. is this the same per sim? 
    max_snp = int(b_qtls[np.max(x),3])
    p_int = int(max_snp-(min_snp-1))
    b_qtls_pass = np.zeros([p_int,1])
    pos = b_qtls[x,0]
    pos = pos.astype(int)
    sequence = np.array(range(min_snp,max_snp+1))
    x_var = []
    for j in pos:
        a = np.where(sequence == j)[0]
        x_var = np.concatenate((x_var,a))
    x_var = x_var.astype(int)
    b_qtls_pass[x_var,0] = b_qtls[x,1] #need new x-var where chunk is the gene.
    for nqtl in samplesizes:
        print(nqtl)
        Z_qtl = z_eqtl[range(nqtl),(min_snp-1):(max_snp)] #do this for each sample size and assign name to use later. 
        h2 = gene_cish2[gene-1,0]
        print('sum of b_qtls_pass is ' + str(np.sum(b_qtls_pass)))
        if np.sum(b_qtls_pass) != 0: 
            #coef, h2g, hsq_p, r2all, r2train, gexpr = sim_eqtl(gene, ti, sim, Z_qtl, nqtl, b_qtls_pass, float(h2))
            coef, h2g, hsq_p, r2all, r2train, gexpr = sim_eqtl_pb(gene, ti, sim, Z_qtl, nqtl, b_qtls_pass, float(h2),num_cells_per_person,log_func = pb_log_func,pb_mode = pb_mode)
        else: #skipping gcta step  
            h2g = 0 
            hsq_p = 1 
            r2all = 0 
            r2train = 0
            #gexpr = sim_trait(np.dot(Z_qtl,b_qtls_pass), 0)[0] #just random normal, why waste time saving this info? just increases file size by 2x. not terrible.
            gexpr = sim_trait_pb(np.dot(Z_qtl,b_qtls_pass), 0,num_cells_per_person,log_func = pb_log_func,pb_mode = pb_mode)[0] #just random normal, why waste time saving this info? just increases file size by 2x. not terrible.  
        print('the h2g is: ' + str(h2g))
        print('the hsq_p is: ' + str(hsq_p))
        totalGE = np.zeros([1,nqtl])
        totalGE[0,:] = gexpr    
        xxx = [nqtl, gene, h2g, hsq_p, r2all, r2train] # r2all is the r2CV that TCSC uses!
        xxx = np.transpose(pd.DataFrame(xxx))
        Path(gene_model_dir+"weights/Dec_0.75_ggcoreg/").mkdir(parents = True,exist_ok = True)
        filename = gene_model_dir+"weights/Dec_0.75_ggcoreg/h2_r2_Dec_Group1_Tissue%s_sim%s.txt.gz" % (ti,sim) #every gene x sample size 
        if ((gene==1) & (nqtl == samplesizes[0])): #only for very first time, not for each sample size 
            pd.DataFrame(xxx).to_csv(filename, sep="\t", index=False, header = False)
        else: 
            pd.DataFrame(xxx).to_csv(filename, sep="\t", index=False, mode="a", header = False)
        Path(gene_model_dir+"totalexpression/Dec_0.75_ggcoreg/%s/" % (nqtl)).mkdir(parents = True,exist_ok = True)
        filename = gene_model_dir+"totalexpression/Dec_0.75_ggcoreg/%s/TotExp_Dec_Group1_Tissue%s_sim%s.txt.gz" % (nqtl,ti,sim) #every gene
        totalGE = pd.DataFrame(totalGE)
        if gene == 1: #because totalexpression file per sample size. 
            totalGE.round(4).to_csv(filename, sep="\t", index=False, header = False)
        else:
            totalGE.round(4).to_csv(filename, sep="\t", index=False, mode = "a", header = False)
        if h2g > 0 and hsq_p < 0.01:  
            count_g = count_g + 1
            count_g_n[samplesizes.index(nqtl)] = count_g_n[samplesizes.index(nqtl)] + 1 
            xxx = np.transpose(pd.DataFrame(np.append(nqtl,coef))) #since each gene has a different number of cis SNPs, this will not be a matrix. different number of columns each time.
            Path(gene_model_dir+"weights/Dec_0.75_ggcoreg_coef/").mkdir(parents = True, exist_ok = True)
            filename = gene_model_dir+"weights/Dec_0.75_ggcoreg_coef/coef_Dec_Group1_Tissue%s_sim%s.txt.gz" % (ti,sim)
            if count_g == 1: #first cis-h2 gene found.
                xxx.round(6).to_csv(filename, sep="\t", index=False, header = False)
            else:
                xxx.round(6).to_csv(filename, sep="\t", index=False, mode = "a", header = False)
            predexp = np.transpose(pd.DataFrame(np.dot(z_eqtl[range(500),(min_snp-1):(max_snp)],coef))) #t(people on rows), want people on columns and genes on rows.
            Path(gene_model_dir+"predExp/Dec_0.75_ggcoreg/%s/" % (nqtl)).mkdir(parents = True, exist_ok = True)
            filename = gene_model_dir+"predExp/Dec_0.75_ggcoreg/%s/predExp_Dec_Group1_sim%s_Tissue%s.txt.gz" % (nqtl,sim,ti)
            if count_g_n[samplesizes.index(nqtl)] == 1: #first cis-h2 gene found per nqtl
                predexp.round(6).to_csv(filename, sep="\t", index=False, header = False)
            else:
                predexp.round(6).to_csv(filename, sep="\t", index=False, mode = "a", header = False)

      
time_end = perf_counter() 

print("Elapsed time during the whole program in seconds:",
                                        time_end-time_start)