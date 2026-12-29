if (basename(getwd()) == 'step7_twas_coreg_tcsc') setwd('..') # all paths are relative to simulations/

sim_ncta_nctb <- commandArgs(trailingOnly=TRUE)
s <- strsplit(sim_ncta_nctb, split = "_")[[1]]
sim = s[1]
ncta = s[2]
nctb = s[3]
n_causal = s[4]
n_non_causal = s[5]

path_to_gene_model_dir = paste0('gene_models/',ncta,'_',nctb,'/')

library(data.table)
#samplesizes <- c(100,200,300,500,1000,1500)
samplesizes = unique(c(as.integer(n_causal),as.integer(n_non_causal)))
geneannot <- fread("1000genes_Nov.txt", header = T)
ngenes <- 1000
tissues <- c(0:9) # 1 causal tissue + 9 other non-causal tissues
#tissues <- c(0:5) # 1 causal tissue + 5 other non-causal ones
othertissues <- tissues
#samplesizePerTissue <- c(300,300,200,300,500,1000,1500,200,300,500)
samplesizePerTissue <- c(as.integer(n_causal),rep(as.integer(n_non_causal),length(tissues)-1))
#for (samp in 1:length(samplesizes)){

    for (focal in tissues){
        focal_T <- as.matrix(fread(paste0(path_to_gene_model_dir,"predExp/Dec_0.75_ggcoreg/",samplesizePerTissue[focal+1],"/predExp_Dec_Group1_sim",sim,"_Tissue",focal+1,".txt.gz"), header = F)) 
        h2 <- as.matrix(fread(paste0(path_to_gene_model_dir,"weights/Dec_0.75_ggcoreg/h2_r2_Dec_Group1_Tissue",focal+1,"_sim",sim,".txt.gz"), header = F))
        w <- which(h2[,4] < 0.01 & h2[,3] > 0 & h2[,1] == samplesizePerTissue[focal+1]) #[nqtl, gene, h2g, hsq_p, r2all, r2train] 
        h2_focal <- h2[w,] 

        ww <- which(h2[,1] == samplesizePerTissue[focal+1])
        index_for_genes_focal <- which(h2[ww,4] < 0.01 & h2[ww,3] > 0) #need this to be out of 1000 

        PartialCoReg <- matrix(0,nrow(focal_T),length(tissues))
        for (oth in othertissues){
            print(oth)
            if(oth == focal){
            genegenecoreg <- c()
            for (k in 1:nrow(focal_T)){
                start <- as.numeric(geneannot$START[h2_focal[k,2]])
                stop <- as.numeric(geneannot$STOP[h2_focal[k,2]]) #col 2 is the gene index. 
                cis_genes <- which(abs(stop-geneannot$START[index_for_genes_focal]) < 1000000 | abs(start-geneannot$STOP[index_for_genes_focal]) < 1000000)
                if(length(cis_genes) == 0){s_corr <- 0}else{s_corr <- sapply(cis_genes,function(x) cor(as.numeric(focal_T[k,]),as.numeric(focal_T[x,])))}
                coreg_before_sum <- s_corr^2 
                genegenecoreg <- c(genegenecoreg, sum(coreg_before_sum, na.rm = T))
            }
            }else{
            oth_T <- as.matrix(fread(paste0(path_to_gene_model_dir,"predExp/Dec_0.75_ggcoreg/",samplesizePerTissue[oth+1],"/predExp_Dec_Group1_sim",sim,"_Tissue",oth+1,".txt.gz"), header = F)) 
            h2 <- as.matrix(fread(paste0(path_to_gene_model_dir,"weights/Dec_0.75_ggcoreg/h2_r2_Dec_Group1_Tissue",oth+1,"_sim",sim,".txt.gz"), header = F))
            w <- which(h2[,4] < 0.01 & h2[,3] > 0 & h2[,1] == samplesizePerTissue[oth+1])
            h2_oth <- h2[w,]

            ww <- which(h2[,1] == samplesizePerTissue[oth+1])
            index_for_genes <- which(h2[ww,4] < 0.01 & h2[ww,3] > 0)

            genegenecoreg <- c() #vector of length g in focal tissue 
            for (k in 1:nrow(focal_T)){
                start <- as.numeric(geneannot$START[h2_focal[k,2]])
                stop <- as.numeric(geneannot$STOP[h2_focal[k,2]]) #col 2 is the gene index. 
                cis_genes <- which(abs(stop-geneannot$START[index_for_genes]) < 1000000 | abs(start-geneannot$STOP[index_for_genes]) < 1000000) 
                if(length(cis_genes) == 0){s_corr <- 0}else{s_corr <- sapply(cis_genes,function(x) cor(as.numeric(focal_T[k,]),as.numeric(oth_T[x,])))}
                coreg_before_sum <- s_corr^2
                genegenecoreg <- c(genegenecoreg, sum(coreg_before_sum, na.rm = T))
            }
            } #else: oth != focal

           #store genegenecoreg in matrix 
           PartialCoReg[,oth+1] <- genegenecoreg
       } #other tissues loop 
    assign(paste0("CoRegMat_",focal),PartialCoReg)
    } #focal tissues loop 

    FullCoReg <- data.frame()
    for (focal in tissues){
    a <- get(paste0("CoRegMat_",focal))
    FullCoReg <- rbind(FullCoReg,a)
    }
    if(!dir.exists(paste0('TissueCoReg/',ncta,'_',nctb,'/','Dec_0.75_ggcoreg/Jumbled/'))){dir.create(paste0('TissueCoReg/',ncta,'_',nctb,'/','Dec_0.75_ggcoreg/Jumbled/'),recursive=T)} # Create directory if doesn't exist otherwise do nothing
    write.table(FullCoReg, file = paste0("TissueCoReg/",ncta,'_',nctb,'/',"Dec_0.75_ggcoreg/Jumbled/GeneCoReg_PredPred_Dec_Group1_sim",sim,".txt"), row.names = F, col.names = F, sep = "\t", quote = F)
    system(paste0("gzip -f TissueCoReg/",ncta,'_',nctb,'/',"Dec_0.75_ggcoreg/Jumbled/GeneCoReg_PredPred_Dec_Group1_sim",sim,".txt"))
#}