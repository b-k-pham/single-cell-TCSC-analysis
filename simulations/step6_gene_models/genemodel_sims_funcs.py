#!/usr/bin/env python
import argparse as ap
import sys
import numpy as np
import pandas as pd
from sklearn import linear_model as lm
import random
import warnings
import scipy
from sklearn.model_selection import KFold
#from sklearn.utils.testing import ignore_warnings #not loading 
import time
import subprocess, os
import shutil
import gzip
import os.path  #new
from os import path  #new
import uuid
from pathlib import Path

# Where temporary GCTA files go. Set TCSC_TEMP to use a fast disk; the default is simulations/.
TEMP_ROOT = os.environ.get('TCSC_TEMP', '')

def sim_geno(L, n): 
    """
    removed first argument with is L (works with regular LD matrix too), added p to indicate number of snps.
    Sample genotypes from an MVN approximation.

    :param L: numpy.ndarray lower cholesky factor of the p x p LD matrix for the population
    :param n: int the number of genotypes to sample

    :return: numpy.ndarray n x p centered/scaled genotype matrix
    """
    p, p = L.shape
    Z = L.dot(np.random.normal(size=(n, p)).T).T
    #Z = np.random.normal(size=(n, p)).T #snps x people
    #Z = Z.T #I added this. people x snps
    Z -= np.mean(Z, axis=0)
    Z /= np.std(Z, axis=0) #173 x 4 in original, ine too after transpose.
    return Z

def sim_gwas(ngwas, Z_gwas, b_qtls, ve1, ve2, alpha1, alpha2):
    """
    Simulate a GWAS using `ngwas` individuals such that genetics explain `var_explained` of phenotype.

    :param L: numpy.ndarray lower cholesky factor of the p x p LD matrix for the population
    :param ngwas: int the number of GWAS genotypes to sample
    :param b_qtls: numpy.ndarray latent eQTL effects for the causal gene
    :param var_explained: float the amount of phenotypic variance explained by genetic component of gene expression

    :return: (pandas.DataFrame, float) estimated GWAS beta and standard error, causal GE effect
    """
    nGenes = b_qtls.shape[1]
    complextrait1 = []
    complextrait2 = []
    for g in range(nGenes):
        ve1_g = ve1[g]
        ve2_g = ve2[g]
        if ve1_g == 0:
            y1 = np.random.normal(0, 1, ngwas)
        if ve2_g == 0:
            y2 = np.random.normal(0, 1, ngwas)
        if ve1_g > 0:
            gwas_expr = np.dot(Z_gwas, b_qtls[:,g])
            xalpha1 = gwas_expr #* alpha1[g]
            y1 = sim_trait(xalpha1, ve1_g)[0]
        if ve2_g > 0:
            gwas_expr = np.dot(Z_gwas, b_qtls[:,g])
            xalpha2 = gwas_expr #* alpha2[g]
            y2 = sim_trait(xalpha2, ve2_g)[0]
        complextrait1.append(y1)
        complextrait2.append(y2)
    complextrait1 = np.array(complextrait1)
    complextrait2 = np.array(complextrait2)
    return (complextrait1, complextrait2) 


def sim_trait(g, h2g): #use this twice, first simulate GE as a trait in the GE cohort, then simulate complex trait based on GE in the GWAS cohort 
    """
    Simulate a complex trait as a function of latent genetic value and env noise.

    :param g: numpy.ndarray of latent genetic values, this is X @ b.
    :param h2g: float the heritability of the trait in the population

    :return: (numpy.ndarray, float) simulated phenotype, sd of Y
    """
    n = len(g)
    if h2g > 0:
        s2g = np.var(g, ddof=1)
        s2e = s2g * ( (1.0 / h2g ) - 1 )
        e = np.random.normal(0, np.sqrt(s2e), n)
        y = g + e #appears to add noise to the genetic values, adding the same about of noise if the seed is the same 
    else:
        e = np.random.normal(0, 1, n).reshape(-1,1)
        y = e
    # standardize
    y -= np.mean(y)
    y_std = np.std(y)
    y /= y_std
    y_std = y_std.item()
    return y, y_std #should we add these together to get a complex trait?

    
def sim_trait_pb(g: np.ndarray,h2g: float,n_dup: int,log_func,n_cluster = 5,dropout = 0.8,log_y = True,pb_mode = 'sum',pb_order = 'log_then_agg'): # 3/4/2026: tried dropout = 0 for 100_100. results in gene_models/no_dropout/
    """
    Simulate a complex trait as a function of latent genetic value and env noise.

    :param g: numpy.ndarray of latent genetic values, this is X @ b.
    :param h2g: float the heritability of the trait in the population
    :param n_dup: number of cells per individual.
    :param n_cluster: number of clusters with each containing n*n_dup/n_cluster cells. If this is set to 1, then all n * n_dup cells will be clones of each other. 
    :param dropout: proportion of cells that dropout #experiment: let's set it to 0 and see if it comes out like the regular TCSC sims.
    :param pb_mode: 'sum' or 'mean' over all of a donor's cells. Dropped cells count as 0.
    :param pb_order: 'log_then_agg' logs each cell, then aggregates (main simulations).
        'agg_then_log' aggregates, then logs, like the OneK1K data (Figure S5). Both use the same random draws.

    :return: (numpy.ndarray, float) simulated phenotype, sd of Y
    """
    if pb_order not in ('log_then_agg', 'agg_then_log'):
        raise ValueError("pb_order must be 'log_then_agg' or 'agg_then_log'")
    n_indiv = len(g)
    n_cell = n_indiv * n_dup # total number of cells
    
    if n_cell % n_cluster ==0:
        n_cell_cluster = [int(n_cell/n_cluster)]*n_cluster
    else:
        n_cell_cluster = [int(n_cell/n_cluster)]*(n_cluster-1) + [int(n_cell/n_cluster)+n_cell % n_cluster]

    if h2g > 0:
        # take g and repeat it n_cluster times. g is a n x 1 vector 
        #and now g_cluster is expanded as a n x n_cluster matrix where each ith row is the ith entry of g.
        g_cluster = np.repeat(g,n_cluster)
        g_cluster = g_cluster.reshape((n_indiv,n_cluster))
        
        # add noise column wise
        e = []
        y = []
        for i in range(g_cluster.shape[1]): # each column of g_cluster, add eps with variance s2e.
            s2g = np.var(g_cluster[:, i], ddof=1)
            s2e = s2g * ( (1.0 / h2g ) - 1 )
            e_i = np.random.normal(0, np.sqrt(s2e), n_indiv)
            e.append(e_i)
            y.append(g_cluster[:, i] + e_i) # n by 1  vector
        y = np.array(y).T # n by n_cluster array | each column is a different "cell" type that is duplicated
        #y_test = y.copy()
        e = np.array(e).T
        y_dup = np.repeat(y, n_cell_cluster, axis=1) #for each individual, clone each entry of y (n * n_dup)/(n_cluster) times
        #y_test = y_dup.copy()
        y_dup = y_dup.reshape((n_indiv, n_cell)) # y_dup is n by n_cell_cluster (n_indiv * n_dup)
        if log_y and pb_order == 'log_then_agg':
          y_exp = log_func(1 + np.exp(y_dup)) #exponential response for sc expression. Then, we log it anyway to put it in the linear domain. We do this in our real data analysis anyway since this is what is done in practice!
        else:
          y_exp = np.exp(y_dup) #no exponentiation!
        
        ###### Select SC gene expression and generate PB and dense Bulk #######
        sc_idx = np.random.choice(n_cell, n_dup, replace=False) # choose n_dup cells from total number of cells. Some may be clones of each other.
        #print("The columns choosed for SC is", sc_idx)
        # sc_G = G_dup[:, sc_idx]
        sc_y = y_exp[:, sc_idx] # rows are individuals and each column is a cell. There are n_dup columns in total.
        # make an indicator matrix showing whether you keep the cell or not per person
        cell_dropout = np.random.binomial(1, 1-dropout, size=(n_indiv,n_dup)) # 1 if keep, 0 if dropout
        sc_y_final = np.multiply(sc_y,cell_dropout)
        ### SUM OR AVG PB
        if pb_mode == 'sum':
            y = sc_y_final.sum(axis = 1) # make pb by summing across remaining cells after dropout.
        elif pb_mode == 'mean':
            y = sc_y_final.mean(axis = 1) # make pb by taking avg across remaining cells after dropout.
        else:
            y = np.nan
        if log_y and pb_order == 'agg_then_log':
            y = log_func(1 + y)
    else:
        e = np.random.normal(0, 1, n_indiv) # this is originally n_indiv+1 from Ziqi but Tiffany's code has n instead.
        y = e
        
    # standardize
    y -= np.mean(y)
    y_std = np.std(y)
    y /= y_std
    y_std = y_std.item()
    return y,y_std


def fit_lasso_katie(Z, y):
    """
    Infer eqtl coefficients using LASSO regression for simeQTL function above. Uses the PLINK-style coordinate descent algorithm
    that is bootstrapped by the current h2g estimate.
    :param Z:  numpy.ndarray n x p genotype matrix
    :param y: numpy.ndarray gene expression for n individuals
    :return: (numpy.ndarray, float, float) tuple of the LASSO coefficients, the r-squared score, and log-likelihood
    """
    n, p = Z.shape
    alphas=np.logspace(-2,1.2,50,base=10)
    kf=KFold(n_splits=5)
    CV_r2_allpenalty = []
    CV_r2_allpenalty_std = []
    CV_r2_allpenalty_sem = []
    for penalty in alphas:
        CV_r2=[]
        for train_index, test_index in kf.split(Z):
            X_train, X_test = Z[train_index], Z[test_index]
            y_train, y_test = y[train_index], y[test_index]
            y_train_std=(y_train-np.mean(y_train))/np.std(y_train)
            #this seems to be not quite standardizing correctly
            y_test_std=(y_test-np.mean(y_test))/np.std(y_test)
            lasso = lm.Lasso(fit_intercept=True)
            lasso.set_params(alpha=penalty,tol=1e-4,max_iter=1000)
            lasso.fit(X_train,y_train_std)
            r2 = lasso.score(X_test, y_test_std)
            CV_r2.append(r2)
        CV_r2_allpenalty.append(np.mean(CV_r2))
        CV_r2_allpenalty_std.append(np.std(CV_r2))
        CV_r2_allpenalty_sem.append(scipy.stats.sem(CV_r2))
    #print(CV_r2_allpenalty)
    besti=np.argmax(CV_r2_allpenalty)
    bestalpha=alphas[besti]
    lasso = lm.Lasso(fit_intercept=True)
    lasso.set_params(alpha=bestalpha,tol=1e-4,max_iter=1000)
    lasso.fit(Z, y)
    r2_train = lasso.score(Z, y)
    coef = lasso.coef_
    return coef, CV_r2_allpenalty[besti], r2_train

def sim_eqtl(g, ti, sim, Z_qtl, nqtl, b_qtls, eqtl_h2):
    """
    removed first arg which was LD.
    Simulate an eQTL study using `nqtl` individuals, can do multiple genes.
    :param LD: LD matrix (from real or fake genotypes? katie doesn't simulate LD matrix here, so supply a real LD matrix of chosen size, how many variants ? MxM)
    :param nqtl: int the number of eQTL-panel genotypes to sample
    :param b_qtls: numpy.ndarray latent eQTL effects for the causal gene: SNPs x genes
    :param eqtl_h2: list of expression variance explained by linear model of SNPs for each gene (not used) rather min(1,b@LD_qtl[np.ix_(nearSNPsi,nearSNPsi)]@b)
    :param geneLocs: a numpy array of the start position of each gene
    :param SNPloc: a list of the location of each SNP in basepair units
    :param eqtlDist: a  integer that's how far away from the start of the gene eQTLs can be ( I use 50,000 for my sims)
    :return:  (numpy.ndarray x 5) Arrays of eqtl effect sizes and heritability and cross validation accuracies
    """
    allqtlshape = b_qtls.shape
    nGenes = b_qtls.shape[1] #should be snps by genes, not just one vector
    fullNSNPs = b_qtls.shape[0] #LD.shape[0]
    n, p = [float(x) for x in Z_qtl.shape] #LD_qtl = np.dot(Z_qtl.T, Z_qtl) / n
    #generate universal unique identifier (uuid) so each call gets its own temp dir
    my_uuid_str = str(uuid.uuid4())
    uuid_dir = "twas_sim/Sims_biascorrec_minhsqthresh/temps_ggcoreg/"+my_uuid_str
    uuid_dir = os.path.join(TEMP_ROOT, uuid_dir)
    tempdir = uuid_dir+"/temp_gene"+str(g)+"/temp_gene"+str(g)+"_tissue"+str(ti)+"_sim"+str(sim)+"_nqtl"+str(nqtl)
    Path(tempdir).mkdir(parents = True,exist_ok = True)
    b = b_qtls[:,0]
    nonzeroindex = np.where(b != 0)[0]
    gexpr = sim_trait(np.dot(Z_qtl,b), eqtl_h2)[0]
    coef, r2, r2_train = fit_lasso_katie(Z_qtl, gexpr)
    if r2_train>0 and r2>0:
        h2g,hsq_se,hsq_p = get_hsq(Z_qtl,gexpr,tempdir,"fusion_twas-master/gcta_nr_robust")
    else:
        h2g=0
        hsq_se=10
        hsq_p=1
    shutil.rmtree(uuid_dir, ignore_errors = True) # when done with everything, delete this call's uuid temp directory.
    return (coef,h2g,hsq_p,r2,r2_train,gexpr)
    
def sim_eqtl_pb(g, ti, sim, Z_qtl, nqtl, b_qtls, eqtl_h2,num_cells_per_person,log_func,pb_mode = 'sum',dropout = 0.8,pb_order = 'log_then_agg'):
    """
    removed first arg which was LD.
    Simulate an eQTL study using `nqtl` individuals, can do multiple genes.
    :param LD: LD matrix (from real or fake genotypes? katie doesn't simulate LD matrix here, so supply a real LD matrix of chosen size, how many variants ? MxM)
    :param nqtl: int the number of eQTL-panel genotypes to sample
    :param b_qtls: numpy.ndarray latent eQTL effects for the causal gene: SNPs x genes
    :param eqtl_h2: list of expression variance explained by linear model of SNPs for each gene (not used) rather min(1,b@LD_qtl[np.ix_(nearSNPsi,nearSNPsi)]@b)
    :param geneLocs: a numpy array of the start position of each gene
    :param SNPloc: a list of the location of each SNP in basepair units
    :param eqtlDist: a  integer that's how far away from the start of the gene eQTLs can be ( I use 50,000 for my sims)
    :param num_cells_per_person: integer of how many cells each person has.
    :return:  (numpy.ndarray x 5) Arrays of eqtl effect sizes and heritability and cross validation accuracies
    """
    allqtlshape = b_qtls.shape
    nGenes = b_qtls.shape[1] #should be snps by genes, not just one vector
    fullNSNPs = b_qtls.shape[0] #LD.shape[0]
    n, p = [float(x) for x in Z_qtl.shape] #LD_qtl = np.dot(Z_qtl.T, Z_qtl) / n
    #generate universal unique identifier (uuid)
    my_uuid = uuid.uuid4()
    my_uuid_str = str(my_uuid)
    uuid_dir = "twas_sim/Sims_biascorrec_minhsqthresh/temps_ggcoreg/"+my_uuid_str
    uuid_dir = os.path.join(TEMP_ROOT, uuid_dir)
    tempdir = uuid_dir+"/temp_gene"+str(g)+"/temp_gene"+str(g)+"_tissue"+str(ti)+"_sim"+str(sim)+"_nqtl"+str(nqtl)
    Path(tempdir).mkdir(parents = True,exist_ok = True)
    b = b_qtls[:,0]
    nonzeroindex = np.where(b != 0)[0]
    gexpr = sim_trait_pb(np.dot(Z_qtl,b), eqtl_h2,log_func = log_func,n_dup = num_cells_per_person,pb_mode = pb_mode,dropout = dropout,pb_order = pb_order)[0]
    coef, r2, r2_train = fit_lasso_katie(Z_qtl, gexpr)
    if r2_train>0 and r2>0:
        h2g,hsq_se,hsq_p = get_hsq(Z_qtl,gexpr,tempdir,"fusion_twas-master/gcta_nr_robust")
    else:
        h2g=0
        hsq_se=10
        hsq_p=1
    shutil.rmtree(uuid_dir, ignore_errors = True) # when done with everything, delete this call's uuid temp directory.

    return (coef,h2g,hsq_p,r2,r2_train,gexpr)

def get_hsq(geno, gene_expr, out, gcta):
    nindv, nsnp = geno.shape
    grm = np.dot(geno, geno.T) / nsnp
    write_pheno(gene_expr, out)
    write_grm(grm, nsnp, out)
    run_gcta(gcta, out)
    clean_up(out)
    hsq_f = '{}.hsq'.format(out)
    if os.path.exists(hsq_f):
        hsq_out = pd.read_table(hsq_f)
        hsq = hsq_out['Variance'][0]
        hsq_se = hsq_out['SE'][0]
        #Should also be able to get p-value like Sasha
        hsq_p = hsq_out['Variance'][8]
        command = 'rm {}'.format(hsq_f)
        subprocess.run(command.split())
        return hsq, hsq_se, hsq_p
    else:
        return 0,10000,1
    return None
    


def run_gcta(gcta, out):
    command = '{} --grm-gz {} --pheno {} --reml --reml-no-constrain --thread-num 8 --out {}'\
        .format(gcta, out, out+'.phen', out)
    subprocess.run(command.split())
    command = 'rm {}.log'.format(out)
    subprocess.run(command.split())
    command = 'rm {}.phen'.format(out)
    subprocess.run(command.split())

def write_pheno(phen, out):
    out_f = open(out+'.phen', 'w')
    nindv = phen.shape[0]
    for i in range(nindv):
        out_f.write('{}\t{}\t{}\n'.format(i, i, phen[i]))
    out_f.close()

def clean_up(out):
    command = 'rm {}.grm.gz'.format(out)
    subprocess.run(command.split())
    command = 'rm {}.grm.id'.format(out)
    subprocess.run(command.split())

def write_grm(grm, nsnp, out):
    out_id_f = open(out+'.grm.id', 'w')
    out_f = gzip.open(out+'.grm.gz', 'w')
    nindv = grm.shape[0]
    for i in range(nindv):
        for j in range(0, i+1):
            out_f.write('{}\t{}\t{}\t{}\n'.format(i+1, j+1, nsnp,
                grm[i,j]).encode('utf-8'))
        out_id_f.write('{}\t{}\n'.format(i, i))
    out_f.close()
    out_id_f.close()
