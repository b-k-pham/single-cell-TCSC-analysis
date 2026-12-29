if (basename(getwd()) == 'step7_twas_coreg_tcsc') setwd('..') # all paths are relative to simulations/

options(warn=1) # there were warnings so I want to see what they are!

sim_vegene_vesnp_ngwas <- commandArgs(trailingOnly=TRUE) #sim_vegene_vesnp_ngwas_ntissue = '1_0.1_0_10000_500_300_300' for debug
# before, I had only three tissues. Now there's going to be 10!
s <- strsplit(sim_vegene_vesnp_ngwas, split = "_")[[1]]

sim <- as.numeric(s[1])
ve_gene <- s[2]
ve_snp <- s[3]
ngwas <- as.numeric(s[4])
ncta <- s[5]
nctb <- s[6]
n_causal = s[7]
n_non_causal = s[8]
path_to_gene_model_dir = paste0('gene_models/',ncta,'_',nctb,'/')


library(data.table)
library(Hmisc) 
tissues <- 0:9
#tissues <- 0:5
#samplesizes <- c(100, 200, 300, 500, 1000, 1500)
samplesizes = c(as.integer(n_causal),as.integer(n_non_causal))
ntiss <- length(tissues)
ntraits <- 2 
nsamp <- length(samplesizes)
ngenes <- 1000
#ngwas <- 10000
rg <- 0.75
#samplesizePerTissue <- c(300,300,200,900,900,1000)
samplesizePerTissue <- c(as.integer(n_causal),rep(as.integer(n_non_causal),length(tissues)-1))

## set up jackknife across ntiss tissues ## 
chunks <- 20
starts <- c(1:ngenes)
a <- cbind(1:length(starts),as.numeric(starts)) #col1 = gene index from 1 to genes *tissues, col2 = gene start position, col3 = group assignment, col4 = tissue
size_groups <- floor(length(starts)/chunks)
size_group5 <- length(starts) - (chunks-1)*size_groups
group_assignment <- c()
for (j in 1:chunks){
    if(j == chunks){
    group_assignment <- c(group_assignment, rep(j,size_group5))
    }else{group_assignment <- c(group_assignment, rep(j,size_groups))}
}
a <- cbind(a, group_assignment)
a <- a[order(a[,1], decreasing = F),]
aa <- do.call("rbind", replicate(ntiss, a, simplify = FALSE))
aa[,1] <- 1:(ntiss * ngenes)
aa <- cbind(aa, sort(rep(1:ntiss,ngenes))) #already the case that all of the same transcript per tissue is in the same block. 
#double check same number of genes in each chunk. table(aa[,3]) confirmed 

## functions 
source("step7_twas_coreg_tcsc/TCSC_fun_modJuly.R")
library(stringr)
## load data 
mastermat_h2 <- matrix(0,nrow = ngenes, ncol = ntiss+1) #2085 originally, all chunks ready for tissues 0-11 
mastermat_h2p <- mastermat_h2
mastermat_R2CV <- mastermat_h2
for (ti in 0:(ntiss-1)){
    print(ti)
    h2 <- as.matrix(fread(paste0(path_to_gene_model_dir,"weights/Dec_",rg,"_ggcoreg/h2_r2_Dec_Group1_Tissue",ti+1,"_sim",sim,".txt.gz"), header = F)) #[nqtl, gene, h2g, hsq_p, r2all, r2train]
    w <- which(h2[,1] == samplesizePerTissue[ti+1])
    h2 <- h2[w,]
    if((ti + 1) == 1){
        h2est <- h2[,c(1,3)]
        h2p <- h2[,c(1,4)]
        R2CV <- h2[,c(1,5)]
        mastermat_h2[,c(1:2)] <- h2est # 1st column is sample size, 2nd column is h2.
        mastermat_h2p[,c(1:2)] <- h2p
        mastermat_R2CV[,c(1:2)] <- R2CV
    }else{
        h2est <- h2[,3]
        h2p <- h2[,4]
        R2CV <- h2[,5]
        mastermat_h2[,ti+2] <- h2est #2nd tissue (ti = 1) goes to 3rd column (ti +2) and so on.
        mastermat_h2p[,ti+2] <- h2p
        mastermat_R2CV[,ti+2] <- R2CV
    }
}

gctah2_samp <- mastermat_h2
gctah2p_samp <- mastermat_h2p
r2cv_samp <- mastermat_R2CV
genenames <- unlist(sapply(1:ncol(gctah2p_samp), function(x) which(gctah2p_samp[,x] < 0.01 & gctah2_samp[,x] > 0))) #added second term 4/12
X_PP_gene <- as.matrix(fread(paste0("TissueCoReg/",ncta,'_',nctb,"/Dec_",rg,"_ggcoreg/Jumbled/GeneCoReg_PredPred_Dec_Group1_sim",sim,".txt.gz"), header= F)) 
allw_h2genes <- c()
N_tissue_specific <- c()
N_tissue_specific_unique <- c()
count <- 0

for (ti in tissues){
  w_h2genes <- which(gctah2p_samp[,ti+2] < 0.01 & gctah2_samp[,ti+2] > 0) #check which genes out of 1000 have h2_pval < 0.01 and h2 > 0.
  allw_h2genes <- c(allw_h2genes, w_h2genes+count)
  N_tissue_specific_unique <- c(N_tissue_specific_unique, length(w_h2genes)) # number of genes out of 1000 have h2_pval < 0.01 and h2 > 0.
  N_tissue_specific <- c(N_tissue_specific, rep(length(w_h2genes),length(w_h2genes))) # number of genes out of 1000 have h2_pval < 0.01 and h2 > 0 but repeating so that it can be used as a covariate or weight.
  count <- count + ngenes
}
tissuelabel <- aa[allw_h2genes,4]
X_PP_gene_bc <- X_PP_gene
for (ti in tissues){
  w <- which(tissuelabel == ti + 1)
  w_h2genes <- which(gctah2p_samp[,ti+2] < 0.01 & gctah2_samp[,ti+2] > 0) #added second term 4/12
  r2 <- r2cv_samp[w_h2genes,ti+2]
  h2 <- gctah2_samp[w_h2genes,ti+2]
  r2[r2 < 0] <- 0
  r2[r2 > 1] <- 1
  h2[h2 > 1] <- 1
  h2[h2 < 0] <- 0
  ww <- which(r2 > h2)
  if(length(ww) > 0){r2[ww] <- h2[ww]}
  acc <- r2/h2
  acc[acc == "Inf" | acc == "-Inf"] <- 0
  X_PP_gene_bc[w,ti+1] <- X_PP_gene[w,ti+1] - 1 + acc
}



twas_sumstat_dir <- c()
if(as.numeric(ve_gene)!=0){twas_sumstat_dir <- c(twas_sumstat_dir, paste0("vgene",ve_gene))}
if(as.numeric(ve_snp)!=0){twas_sumstat_dir <- c(twas_sumstat_dir, paste0("vgene",ve_gene,"_vsnp",ve_snp))} 

ct_tcsc_dir = paste0('TCSC_varying/',n_causal,'_',n_non_causal,'/',ncta,'_',nctb,'/')
dir.create(ct_tcsc_dir,showWarnings = FALSE,recursive = TRUE)

out_dirs = c(paste0(ct_tcsc_dir,"Group1res_Dec_jumble_T10_noadj/"),paste0(ct_tcsc_dir,"Group1res_Dec_jumble_T10_noadj_fixed_intercept/"),paste0(ct_tcsc_dir,"Group1res_Dec_jumble_T10_covar_adj/"),paste0(ct_tcsc_dir,"Group1res_Dec_jumble_T10_weight_adj/"),paste0(ct_tcsc_dir,"Group1res_Dec_jumble_T10_covarweight_adj/"))

for (out_dir in out_dirs){dir.create(out_dir, showWarnings = FALSE)}



#adj_modes = 1:length(out_dirs)
adj_modes = 1:1
#mode1: regular TCSC without any adjustments
#mode2:  #add sample size (adj) as a covariate
#mode3: #add sample size (adj) as an additional weight (w4)
#mode4: #add sample size (adj) as an additional weight (w4) and covariate
for (adj_mode in adj_modes){
print(adj_mode)
for (dir in 1:length(twas_sumstat_dir)){ 
## single trait analysis
    varalphamat <- matrix(0,ntraits,3+ntiss*2+1) 
    varcount <- 1
    for (tr in 1:1){
            X_PP_h2genes <- X_PP_gene_bc
            X_PP_gene_uncorrected <- X_PP_gene
            alpha_z <- c()
            adjs <- c()
            for (ti in tissues){
                alpha_z_dat = fread(paste0("TWASsumstats/",ncta,'_',nctb,'/',"Dec_",twas_sumstat_dir[dir],"_",ngwas,"/",samplesizePerTissue[ti+1],"/TWAS_Group1_T",ti+1,"_Trait",tr,"_sim",sim,".txt.gz"), header = F)$V3
                alpha_z <- c(alpha_z,alpha_z_dat)
                adjs <- c(adjs,rep(samplesizePerTissue[ti+1],length(alpha_z_dat)))
            }
			print(length(alpha_z))
			print(dim(X_PP_h2genes))
            if (adj_mode == 1){
              out <- run_TCSC_2steps(alpha_z, varalphamat, varcount, ngenes, N_tissue_specific, ngwas, tr, ve_gene,samplesizePerTissue[1], X_PP_h2genes, genenames,X_PP_gene_uncorrected,ntiss, allw_h2genes, N_tissue_specific_unique,constrain_intercept_to_1 = FALSE)
              varalphamat <- out[['varalphamat']]
              model_fit <- out[['model_fit']]
              intercept_est <-out[['intercept_est']]
              varalphamat[1,ncol(varalphamat)] = intercept_est
              print(intercept_est)
            }
			      else if (adj_mode == 2){
              out <- run_TCSC_2steps(alpha_z, varalphamat, varcount, ngenes, N_tissue_specific, ngwas, tr, ve_gene,samplesizePerTissue[1], X_PP_h2genes, genenames,X_PP_gene_uncorrected,ntiss, allw_h2genes, N_tissue_specific_unique,constrain_intercept_to_1 = TRUE)
              varalphamat <- out[['varalphamat']]
              model_fit <- out[['model_fit']]
              intercept_est <-out[['intercept_est']]
              varalphamat[1,ncol(varalphamat)] = intercept_est
              #print(intercept_est)
              }
            else if (adj_mode == 3){varalphamat <- run_TCSC_2steps_adj(alpha_z,adjs, varalphamat, varcount, ngenes, N_tissue_specific, ngwas, tr, ve_gene,samplesizePerTissue[1], X_PP_h2genes, genenames,X_PP_gene_uncorrected,ntiss, allw_h2genes, N_tissue_specific_unique)}
            else if (adj_mode == 4){varalphamat <- run_TCSC_2steps_adj_weights(alpha_z,adjs, varalphamat, varcount, ngenes, N_tissue_specific, ngwas, tr, ve_gene,samplesizePerTissue[1], X_PP_h2genes, genenames,X_PP_gene_uncorrected,ntiss, allw_h2genes, N_tissue_specific_unique)}
            else if (adj_mode == 5) {varalphamat <- run_TCSC_2steps_adj_both(alpha_z,adjs, varalphamat, varcount, ngenes, N_tissue_specific, ngwas, tr, ve_gene,samplesizePerTissue[1], X_PP_h2genes, genenames,X_PP_gene_uncorrected,ntiss, allw_h2genes, N_tissue_specific_unique)}
			      else{
			        print(adj_mode)
			        stop("adj_mode needs to be specified")}
            varcount <- varcount + 1
            print(varcount)
    }
	#print(paste0(out_dirs[adj_mode],"TCSC_Jumble","nQTL",paste(samplesizePerTissue,collapse = '_'),"_variance_T10_sim",sim,"_",str_replace_all(Sys.Date(),'-',''),"_",twas_sumstat_dir[dir],"_",ngwas,".txt"))
    write.table(varalphamat, file = paste0(out_dirs[adj_mode],"TCSC_Jumble","nQTL",paste(samplesizePerTissue,collapse = '_'),"_variance_T10_sim",sim,"_",twas_sumstat_dir[dir],"_",ngwas,".txt"), row.names = F, col.names = F, quote = F, sep = "\t")
    

    gencorralphamat <- matrix(0,1,ntiss*2+1)
    gencorrcount <- 1
        X_PP_h2genes <- X_PP_gene_bc
        X_PP_gene_uncorrected <- X_PP_gene
        count <- 0
        alpha_z1 <- c()
        alpha_z2 <- c()
        for (ti in tissues){
            for (tr in 1:2){
                alpha_z <- fread(paste0("TWASsumstats/",ncta,'_',nctb,'/',"Dec_",twas_sumstat_dir[dir],"_",ngwas,"/",samplesizePerTissue[ti+1],"/TWAS_Group1_T",ti+1,"_Trait",tr,"_sim",sim,".txt.gz"), header = F)$V3
                alpha_z_tr <- get(paste0("alpha_z",tr))
                alpha_z_tr <- c(alpha_z_tr,alpha_z)
                assign(paste0("alpha_z",tr),alpha_z_tr)
            }     
            count <- count + ngenes
         }
         gencorralphamat <- run_TCSC_Rg(alpha_z1,alpha_z2,gencorralphamat,gencorrcount,ngenes, ngwas, 1, allw_h2genes, X_PP_h2genes, genenames, aa, X_PP_gene_uncorrected, ntiss, N_tissue_specific_unique)
         gencorrcount <- gencorrcount + 1
         print(gencorrcount)
    #write.table(gencorralphamat, file = paste0(out_dirs[adj_mode],"TCSC_Jumble","nQTL",paste(samplesizePerTissue,collapse = '_'),"_covariance_T10_sim",sim,"_",str_replace_all(Sys.Date(),'-',''),"_",twas_sumstat_dir[dir],"_",ngwas,".txt"), row.names = F, col.names = F, quote = F, sep = "\t")
} #over trait files (ve_gene vs ve_snp)
}