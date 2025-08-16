### Synthetic datasets // splatter
## https://genomebiology.biomedcentral.com/articles/10.1186/s13059-017-1305-0
## https://www.bioconductor.org/packages/devel/bioc/vignettes/splatter/inst/doc/splatter.html

## Cluster setting

setwd("~/Desktop/ComSim_datasets/")


## Import TINA/PINA: same as https://github.com/defleury/Schmidt_et_al_2016_community_similarity/blob/master/functions.community_similarity.R
source("~/Desktop/ComSim_datasets/functions.community_similarity.R") 


## Some functions
linMap <- function(x, from, to) (x - min(x)) / max(x - min(x)) * (to - from) + from
sparsity <- function(df) sum(df == 0)/(nrow(df)*ncol(df))
last <- function(x) { return( x[length(x)] ) }
data_summary <- function(x) {
  m <- mean(x)
  ymin <- m-sd(x)
  ymax <- m+sd(x)
  return(c(y=m,ymin=ymin,ymax=ymax))
}
cssNorm <- function(count_table, samples_as_rows) 
{
  suppressPackageStartupMessages(library(metagenomeSeq))
  ## assume that 
  if (samples_as_rows == TRUE) count_table <- t(count_table)
  data.metagenomeSeq = newMRexperiment(count_table, # sample as rows
                                       featureData=NULL, libSize=NULL, normFactors=NULL) #using filtered data 
  p = cumNormStatFast(data.metagenomeSeq) #default is 0.5
  data.cumnorm = cumNorm(data.metagenomeSeq, p=p)
  #data.cumnorm
  data.CSS = MRcounts(data.cumnorm, norm=TRUE, log=TRUE)
  if (samples_as_rows) data.CSS <- t(data.CSS)
  return(data.CSS)
}

## variables
nsamples_all <- c(100, 200, 400) 
nASVs_all    <- c(400, 2000, 4000) ## need repset of more than 6000 ASVs
runs <- 30
CORES <- 4

suppressMessages({
  library(vegan)
  library(DESeq2)
  library(edgeR)
  library(Wrench)
  library(factoextra) ## for Pearson and Spearman distance matrices, as in Kuczynski et al., 2010 
  library(ggplot2)
  library(ggpubr)
  library(ggpmisc)
  library(patchwork)
  library(ranger)
  library(caret)
  library(doMC)
  registerDoMC(cores = CORES)
  # sim 
  library("splatter")
  # ordinations
  library("Rtsne") 
  library("umap")
  library("phyloseq") ## for unifrac
  library("GUniFrac") ## include GMPR 
  library("randomForest")
  library("multiROC")
})


######################################################################### //
# 0. Initial settings  ####

### the list of methods to test
methods_norm <- c("prop", "rarefy", "CSS", "hellinger", "VST", "TMM", "TMMwsp", "chi.square", "GMPR", "wrench", "clr", "rclr", "kmer")
methods_beta <- c("Bray", "Euc", "Canberra", "Kulczynski", "Horn", "Gower", "altGower", "Pearson", "Spearman", "Chao", "TINA","PINA", "UniFrac","gUniFrac05", "gUniFracVAW", "RF")
methods_ord <- c("PCoA", "NMDS", "UMAP", "tSNE")
### make the combinations
all_methods <- expand.grid(methods_norm, methods_beta, methods_ord, stringsAsFactors = F)
colnames(all_methods) <- c("normalization", "beta_div", "ordination")
## remove the ones that don't make sense (TINA, PINA, UniFrac, Chao are computed from raw counts)
ids <- rownames(subset(all_methods, all_methods$beta_div == "TINA" & !all_methods$normalization %in% c("prop", "rarefy")))
ids <- c(ids, rownames(subset(all_methods, all_methods$beta_div == "PINA" & !all_methods$normalization %in% c("prop", "rarefy"))))
ids <- c(ids, rownames(subset(all_methods, all_methods$beta_div == "Chao" & !all_methods$normalization %in% c("prop", "rarefy"))))
ids <- c(ids, rownames(subset(all_methods, all_methods$beta_div == "UniFrac" & !all_methods$normalization %in% c("prop", "rarefy"))))
ids <- c(ids, rownames(subset(all_methods, all_methods$beta_div == "gUniFrac05" & !all_methods$normalization %in% c("prop", "rarefy"))))
ids <- c(ids, rownames(subset(all_methods, all_methods$beta_div == "gUniFracVAW" & !all_methods$normalization %in% c("prop", "rarefy"))))
## Bray Curtis, Canberra, Gower, altGower, Horn, Kulczynski, or Chao on negative counts is meaningless (clr-like approaches...)
ids <- c(ids, rownames(subset(all_methods, all_methods$beta_div == "Bray" & all_methods$normalization %in% c("clr", "rclr", "VST"))))
ids <- c(ids, rownames(subset(all_methods, all_methods$beta_div == "Canberra" & all_methods$normalization %in% c("clr", "rclr", "VST"))))
ids <- c(ids, rownames(subset(all_methods, all_methods$beta_div == "Gower" & all_methods$normalization %in% c("clr", "rclr", "VST"))))
ids <- c(ids, rownames(subset(all_methods, all_methods$beta_div == "altGower" & all_methods$normalization %in% c("clr", "rclr", "VST"))))
ids <- c(ids, rownames(subset(all_methods, all_methods$beta_div == "Horn" & all_methods$normalization %in% c("clr", "rclr", "VST"))))
ids <- c(ids, rownames(subset(all_methods, all_methods$beta_div == "Kulczynski" & all_methods$normalization %in% c("clr", "rclr", "VST"))))

## Euclidean distances is inappropriate for species composition data (unless transformed with clr-like approaches and with hellinger or chi.square) 
ids <- c(ids, rownames(subset(all_methods, all_methods$beta_div == "Euc" & !all_methods$normalization %in% c("clr", "rclr", "hellinger", "chi.square", "VST"))))
# remove those from the list
all_methods <- all_methods[!rownames(all_methods) %in% ids,]

## and make them with raw counts here
all_methods[all_methods$beta_div == "TINA" & all_methods$normalization == "prop","normalization"] <- "raw"
all_methods[all_methods$beta_div == "PINA" & all_methods$normalization == "prop","normalization"] <- "raw"
all_methods[all_methods$beta_div == "Chao" & all_methods$normalization == "prop","normalization"] <- "raw"
all_methods[all_methods$beta_div == "UniFrac" & all_methods$normalization == "prop","normalization"] <- "raw"
all_methods[all_methods$beta_div == "gUniFrac05" & all_methods$normalization == "prop","normalization"] <- "raw"
all_methods[all_methods$beta_div == "gUniFracVAW" & all_methods$normalization == "prop","normalization"] <- "raw"

## combining into a vector
all_methods$IDs <- paste(all_methods$normalization, all_methods$beta_div, all_methods$ordination, sep = "_")

## collecting over N runs
all_methods <- data.frame(all_methods, array(NA, c(nrow(all_methods), runs)))
colnames(all_methods) <- gsub("X", "run.", colnames(all_methods), fixed = T)
rownames(all_methods) <- all_methods$IDs

cond <- 1
run <- 1


######################################################################### //
# 1. Generate the initial simulations of ASV tables  ####

for (cond in c(1:3)) {
  
  # PERMANOVA F-stat and R2 for comm
  init_comm_Fstat <- init_comm_R2 <- all_methods
  adna_comm_Fstat <- adna_comm_R2 <- all_methods
  # F-stat and R2 for DNA state (only aDNA)
  adna_dna_Fstat <- adna_dna_R2 <- all_methods
  
  ### Betadisper F-stat (difference in beta dispersion) for DNA state (aDNA only)
  # DNA state
  adna_dna_betF <- all_methods
  # DNA state for each comm (dnaXcomm combination)
  adna_dnaXcomm_betF <- all_methods
  
  ## Correlation scores betadisper Comm - aDNA
  corr_bet_commXrich <- all_methods
  corr_bet_DNAXrich <- all_methods
  
  ###### ordination-based classification
  # KNN cross validation scores
  ord_KNN_cv_init <- all_methods  ## for cross validation on ordination based on initial asv tab
  ord_KNN_cv_adna <- all_methods  ## on aDNA based ordination
  # KNN transfer accuracy scores (training on modern, prediction on aDNA)
  ord_KNNpreds <- all_methods    ## for predictions of all aDNA samples
  ord_KNNpreds_a1 <- all_methods ## for predictions of Ancient 1
  ord_KNNpreds_a2 <- all_methods ## for predictions of Ancient 2
  ord_KNNpreds_a3 <- all_methods ## for predictions of Ancient 3
  # RF cross validation scores
  ord_RF_cv_init <- all_methods  ## for cross validation on initial asv tab
  ord_RF_cv_adna <- all_methods  ## for aDNA
  # KNN transfer accuracy scores (training on modern, prediction on aDNA)
  ord_RFpreds <- all_methods    ## for predictions of all aDNA samples
  ord_RFpreds_a1 <- all_methods ## for predictions of Ancient 1
  ord_RFpreds_a2 <- all_methods ## for predictions of Ancient 2
  ord_RFpreds_a3 <- all_methods ## for predictions of Ancient 3
  
  ###### Classification scores based on asv matrices 
  ## RF scores for ASV tables based classification // CV and prediction on all ancient + three aDNA effect sizes
  norms <- unique(all_methods$normalization) 
  score_rf_micro <- score_rf_macro <- accuracy_rf_cv_adna <- accuracy_rf_cv_init <-accuracy_rf_asv <- accuracy_rf_asv_a1 <- accuracy_rf_asv_a2 <- accuracy_rf_asv_a3 <-data.frame(array(NA, c(length(norms), runs)))
  colnames(score_rf_micro) <- colnames(score_rf_macro) <- colnames(accuracy_rf_cv_adna) <- colnames(accuracy_rf_cv_init) <- colnames(accuracy_rf_asv) <- colnames(accuracy_rf_asv_a1) <- colnames(accuracy_rf_asv_a2) <- colnames(accuracy_rf_asv_a3) <- gsub("X", "run.", colnames(score_rf_macro))
  rownames(score_rf_micro) <- rownames(score_rf_macro) <- rownames(accuracy_rf_cv_adna) <- rownames(accuracy_rf_cv_init) <- rownames(accuracy_rf_asv) <- rownames(accuracy_rf_asv_a1) <- rownames(accuracy_rf_asv_a2) <- rownames(accuracy_rf_asv_a3) <- norms
  
  ## KNN 
  score_knn_micro <- score_knn_macro <- accuracy_knn_cv_adna <- accuracy_knn_cv_init <-accuracy_knn_asv <- accuracy_knn_asv_a1 <- accuracy_knn_asv_a2 <- accuracy_knn_asv_a3 <-data.frame(array(NA, c(length(norms), runs)))
  colnames(score_knn_micro) <- colnames(score_knn_macro) <- colnames(accuracy_knn_cv_adna) <- colnames(accuracy_knn_cv_init) <- colnames(accuracy_knn_asv) <- colnames(accuracy_knn_asv_a1) <- colnames(accuracy_knn_asv_a2) <- colnames(accuracy_knn_asv_a3) <- gsub("X", "run.", colnames(score_knn_macro))
  rownames(score_knn_micro) <- rownames(score_knn_macro) <- rownames(accuracy_knn_cv_adna) <- rownames(accuracy_knn_cv_init) <- rownames(accuracy_knn_asv) <- rownames(accuracy_knn_asv_a1) <- rownames(accuracy_knn_asv_a2) <- rownames(accuracy_knn_asv_a3) <- norms
  
  
  ## collect the parameters of simulation, sparsity and all
  params <- c("n.samples", "n.ASVs", "mean.shape", "mean.rate", "lib.loc", "lib.scale", "diff.exp.mean", "diff.exp.sd", "de.fac.loc.mean","de.fac.loc.sd", "de.fac.scale.mean",
              "de.fac.scale.sd", "bcv.common", "nASVs.init", "nASVs.adna", "nReads.init", "nReads.adna", 
              "sparsity.init", "sparsity.adna", "sd.reads.samples.init", "sd.reads.samples.adna",  "seed")
  logs.params <- array(NA, c(length(params), runs))
  rownames(logs.params) <- params
  colnames(logs.params) <- paste0("run.", 1:ncol(logs.params))
  
  ### control seeds and training stuffs for caret
  ## KNN training control
  set.seed(123)
  seeds <- vector(mode = "list", length = 101) ## 10 repeats of 10-fold cv with 5 parameters to test each time 
  for(i in 1:100) seeds[[i]] <- (sample.int(1000, 5))
  seeds[[101]] <- "123"
  ctrl_knn <- trainControl(method="repeatedcv", p = 0.6, repeats = 10, seeds = seeds) # 60%-40% training/testing
  ## RF training control
  set.seed(123)
  seeds <- vector(mode = "list", length = 101) ## 10 repeats of 10-fold cv with 4 parameters to test each time 
  for(i in 1:100) seeds[[i]] <- (sample.int(1000, 4))
  seeds[[101]] <- "123"
  ctrl_rf <- trainControl(method="repeatedcv", p = 0.6, repeats = 10, seeds = seeds) # 60%-40% training/testing
  #grid_rf <- expand.grid(mtry= c(floor(ncls / 12), floor(ncls / 6), floor(ncls / 3), floor(ncls / 2) ))
  
  
  
  # end <- foreach::foreach(run = 1:runs) %dopar% { if want to run multiple run in parralel  } /// but adjustments to make
  for (run in 1:runs) {
    
    ### create directory
    path.exp <- file.path(getwd(), paste0("cluster_cond_", cond, "_run_", run))
    if(!dir.exists(path.exp)) dir.create(path.exp)
    path.exp <- paste0(path.exp, "/")
    
    ### parameters for splatter 
    ## --> https://bioconductor.org/packages/devel/bioc/vignettes/splatter/inst/doc/splat_params.html
    ## --> https://bioconductor.statistik.tu-dortmund.de/packages/3.6/bioc/vignettes/splatter/inst/doc/splatter.html
    nsamples <- nsamples_all[cond] * 3 ## doing this to then keep cond/5 samples exactly per group
    nASVs <- nASVs_all[cond]
    logs.params["n.samples", paste0("run.", run)] <- nsamples
    logs.params["n.ASVs", paste0("run.", run)]    <- nASVs
    
    ## other splatter parameters
    meanShape <- logs.params["mean.shape", paste0("run.", run)] <- runif(1, min = 0.1, max = 0.9)  ## control Gamma distrib for gene mean expression
    meanRate  <- logs.params["mean.rate", paste0("run.", run)]  <- runif(1, min = 0.1, max = 0.9) 
    libLoc    <- logs.params["lib.loc", paste0("run.", run)]    <- runif(1, min = 8, max = 12)      ## higher values = more reads per sample
    libScale  <- logs.params["lib.scale", paste0("run.", run)]  <- runif(1, min = 0.2, max = 0.8)   ## higher values = more variability of reads/sample
    groupProb <- c(0.2, 0.2, 0.2, 0.2, 0.2) ## these probablilities do not ensure even samples number in each group (thus x 3 as done above).  
    ### diff abundances ASVs
    diff.expression.prob <- c(runif(1, min = 0.1, max = 0.9), ## 
                              runif(1, min = 0.1, max = 0.9), 
                              runif(1, min = 0.1, max = 0.9), 
                              runif(1, min = 0.1, max = 0.9), 
                              runif(1, min = 0.1, max = 0.9))
    ## keep mean and sd only
    logs.params["diff.exp.mean", paste0("run.", run)] <- mean(diff.expression.prob) 
    logs.params["diff.exp.sd", paste0("run.", run)]   <- sd(diff.expression.prob)
    ## 
    deFacLoc <- c(runif(1, min = 0.1, max = 0.9), ## 
                  runif(1, min = 0.1, max = 0.9), 
                  runif(1, min = 0.1, max = 0.9), 
                  runif(1, min = 0.1, max = 0.9), 
                  runif(1, min = 0.1, max = 0.9))
    logs.params["de.fac.loc.mean", paste0("run.", run)] <- mean(deFacLoc)
    logs.params["de.fac.loc.sd", paste0("run.", run)] <- sd(deFacLoc)
    #logs.params["de.fac.scale", paste0("run.", run)] <- runif(1, min = 0.3, max = 0.9)
    deFacScale <- c(runif(1, min = 0.1, max = 0.9), ## 
                    runif(1, min = 0.1, max = 0.9), 
                    runif(1, min = 0.1, max = 0.9), 
                    runif(1, min = 0.1, max = 0.9), 
                    runif(1, min = 0.1, max = 0.9))
    logs.params["de.fac.scale.mean", paste0("run.", run)] <- mean(deFacScale)
    logs.params["de.fac.scale.sd", paste0("run.", run)] <- sd(deFacScale)
    #
    bcvCommon <-  logs.params["bcv.common", paste0("run.", run)] <- runif(1, min = 0.05, max = 0.3)
    seed <- logs.params["seed", paste0("run.", run)] <- sample.int(100000, 1)
    
    ## random seed is generated internally within newSplatParams
    params <- newSplatParams(nGenes=nASVs, batchCells = nsamples, 
                             mean.shape = meanShape, mean.rate = meanRate, 
                             lib.loc = libLoc, lib.scale = libScale, 
                             bcv.common = bcvCommon, seed = seed) # 
    ### Now splatter simulation
    sim <- splatter::splatSimulateGroups(params = params, group.prob = groupProb, de.facLoc = deFacLoc, de.facScale = deFacScale,  
                                         de.prob = diff.expression.prob, verbose = F)
    ### extract counts
    count_matrix <- counts(sim) ## sim@assays@data$counts
    ## transpose 
    asv <- as.matrix(t(count_matrix))
    
    ## get nsamples_all[cond] / 5 samples per community, exactly
    if (length(unique(table(sim$Group) <= nsamples_all[cond] / 5)) == 1) {
      com1 <- rownames(asv[sim$Group == "Group1",])[sample.int(length(sim$Group[sim$Group == "Group1"]), nsamples_all[cond] / 5)]
      com2 <- rownames(asv[sim$Group == "Group2",])[sample.int(length(sim$Group[sim$Group == "Group2"]), nsamples_all[cond] / 5)]
      com3 <- rownames(asv[sim$Group == "Group3",])[sample.int(length(sim$Group[sim$Group == "Group3"]), nsamples_all[cond] / 5)]
      com4 <- rownames(asv[sim$Group == "Group4",])[sample.int(length(sim$Group[sim$Group == "Group4"]), nsamples_all[cond] / 5)]
      com5 <- rownames(asv[sim$Group == "Group5",])[sample.int(length(sim$Group[sim$Group == "Group5"]), nsamples_all[cond] / 5)]
      
    }  
    asv <- asv[c(com1, com2, com3, com4, com5),]
    
    #### rename samples 
    rownames(asv) <- paste0('S', 1:nrow(asv))
    
    assign(paste0("asv", cond, "run",run), asv[,order(colSums(asv), decreasing = T)])
    
    # 
    asv <- get(paste0("asv", cond, "run",run))
    asv <- asv[,colSums(asv)>0]
    
    logs.params["nASVs.init", paste0("run.", run)]  <- ncol(asv)
    logs.params["nReads.init", paste0("run.", run)] <- sum(asv)
    logs.params["sparsity.init", paste0("run.", run)] <- sparsity(asv)
    logs.params["sd.reads.samples.init", paste0("run.", run)] <- sd(rowSums(asv))
    
    ######################################################################### //
    # 2. Generate metadata   ####
    
    clusters  <- c(rep('comm A',nsamples_all[cond] / 5),
                   rep('comm B',nsamples_all[cond] / 5),
                   rep('comm C',nsamples_all[cond] / 5),
                   rep('comm D',nsamples_all[cond] / 5),
                   rep('comm E',nsamples_all[cond] / 5)) ## 
    
    DNA <- rep(c('modern', 'ancient 1', 'ancient 2', 'ancient 3'), nrow(asv)*5/100)
    
    fake.var <- c('fake A','fake B', 'fake C', 'fake D', 'fake E')[sample.int(5, size = nrow(asv), replace = T)]
    
    met <- data.frame(sample = rownames(asv), clusters, DNA, fake.var)

    colnames(met)[2] <- "clusters"
    colnames(met)[3] <- "DNA"
    met$DNA <- factor(met$DNA, unique(met$DNA))
    
    ## some initial plotting
    asv_norm <- decostand(asv, method = "total")
    veg_bray <- vegdist(asv_norm, method = "bray")
    ad <- adonis2(veg_bray ~ met$clusters, permutations = 999, parallel = CORES)
    mm <- metaMDS(veg_bray, k = 2, autotransform = F, wascores = F, try = 20, trace = F)
    coords <- cbind(as.data.frame(mm$points), group = as.character(met$clusters))
    
    p1 <- ggplot(coords, aes(x = MDS1, y = MDS2, color = group)) + 
      geom_point() + 
      annotate("text", label = paste0("stress: ", round(mm$stress,3)), x = -Inf + 1, y = Inf - 1, hjust = 0, vjust = 1) + 
      labs(title = paste0("NMDS_Prop_Bray-Curtis\ncomm. F-stat: ", round(ad$F[1], 2))) + 
      theme_light()
    
    asv_norm <- decostand(asv, method = "clr", pseudocount = 1)
    veg_euc <- vegdist(asv_norm, method = "euc")
    ad <- adonis2(veg_euc ~ met$clusters, permutations = 999, parallel = CORES)
    pcoa <- try(ape::pcoa(veg_euc, correction = "lingoes"), silent = T)
    if (class(pcoa) == "try-error") {
      pcoa <- ape::pcoa(sqrt(asv_norm), correction = "lingoes")
      message("had to be corrected with sqrt()")
    } else if (length(grep("Corr", colnames(pcoa$values))) > 0) {
      PCOA_var_axis <- round(pcoa$values$Rel_corr_eig[1:2] * 100, 2)
    } else {PCOA_var_axis <- round(pcoa$values$Relative_eig[1:2] * 100, 2) }
    coords <- cbind(as.data.frame(pcoa$vectors[,1:2]), group = as.character(met$clusters))
    
    p2 <- ggplot(coords, aes(x = Axis.1, y = Axis.2, color = group)) + 
      geom_point() +
      xlab(paste0("Axis.1: ", PCOA_var_axis[1], "%")) +
      ylab(paste0("Axis.2: ", PCOA_var_axis[2], "%")) +
      labs(title = paste0("PCoA_clr_Euclidean\ncomm. F-stat: ", round(ad$F[1], 2))) + 
      theme_light()
    
    
    p1 + p2 + plot_layout(guides = 'collect') + plot_annotation(title = paste0("ASV table specs:\n| sparsity: ", round(sparsity(asv), 3), "\n",
                                                                               "| gamma shape: ",round(meanShape,3),"\n", 
                                                                               "| gamma rate: ", round(meanRate, 3), "\n",
                                                                               "| diff.expression.prob (mean/sd): ", round(mean(diff.expression.prob), 2), "/",round(sd(diff.expression.prob), 2), " /// ", paste0(round(diff.expression.prob, 2), collapse = " - "), "\n",
                                                                               "| deFacLoc (mean/sd): ", round(mean(deFacLoc), 2),"/",round(sd(deFacLoc), 2), " /// ", paste0(round(deFacLoc, 2), collapse = " - "), "\n",
                                                                               "| deFacScale (mean/sd): ", round(mean(deFacScale), 2),"/",round(sd(deFacScale), 2), " /// ",paste0(round(deFacScale, 2), collapse = " - "), "\n",
                                                                               "| Bio variation coef: ", round(bcvCommon, 2)), tag_levels = "A")
    
    
    ggsave(paste0(path.exp, "00_modernDNAsim_cond_", cond, "_run_", run, "_modern_asv_tab.pdf"), width = 10, height = 6.5)
    
    
    ######################################################################### //
    # 3. Add real V9 ASV sequences + make tree + prep metadata + simulating ancient DNA signal ####
    
    ## map ASV to simulated abundance profiles, using real-world ASV profiles (Cordier et al., 2022)
    repset <- ape::read.FASTA("repset_sci_adv_sunk_plankton.fasta", type = "DNA")
    colnames(asv) <- labels(repset[1:ncol(asv)])
    ## export fasta and then make tree (it is an annoying format thing...)
    headers <- colnames(asv)
    seqs <- colnames(asv)
    seqinr::write.fasta(sequences = as.list(seqs), names = headers, "repset_sim.fasta")
    set <- ape::read.FASTA("repset_sim.fasta", type = "DNA")
    ## make tree for this run
    library(kmer)
    distkmer <- kdistance(set, k = 5)
    phykmer <- ape::nj(distkmer)
    distkmer_list <- colMeans(as.matrix(distkmer))
    outgroup <- names(which(distkmer_list == max(distkmer_list)))
    phykmer_root <- ape::root(phykmer, outgroup, resolve.root = TRUE)
    
    ## keep asv table as initial conditions
    asv_init <- asv
    met_init <- met
    
    ## making some drop-out (false negatives) of ASVs while keeping sequencing depth approx. constant, to mimic ancient DNA (theoretical) signal:
    # --> DNA fragmentation leading to no amplification success of some 18S fragments
    # --> low DNA concentration, leading to detection patchiness between PCR replicates (especially mid-to-rare DNA molecules).
    for (i in 1:nrow(met)) {
      if (met[i,"DNA"] == "ancient 1") {
        ## approx 1/4 ASV drop out 
        drop.out <- colnames(asv)[sample.int(ncol(asv), size = ceiling(rnorm(1, floor(ncol(asv)/4), sd = sqrt(ncol(asv)))), replace = F)]
        ## distributing reads randomly among up to 10% most abundant ASVs 
        nreads <- sum(asv[i,drop.out]) ## how many reads dropped? 
        nAbund <-  sample.int(ncol(asv)/10, 1) ## which abundant ASVs to redistribute to? 
        add.in <- ceiling(nreads / nAbund) ## how many read to add per sample?
        vec <- rep(add.in, nAbund) # base vector
        vec <- vec + ceiling(rnorm(length(vec), 0, sd = sqrt(ncol(asv))*3)) ## adding some noise in the reads counts.
        # muting the drop-out
        asv[i,drop.out] <- 0
        # adding to nAbund ASVs
        asv[i,order(asv[i,], decreasing = T)][1:nAbund] <- asv[i,order(asv[i,], decreasing = T)][1:nAbund] + vec
      } else if (met[i,"DNA"] == "ancient 2") {
        ## approx 1/2 ASV drop out 
        drop.out <- colnames(asv)[sample.int(ncol(asv), size = ceiling(rnorm(1, floor(ncol(asv)/2), sd = sqrt(ncol(asv)))), replace = F)]
        ## distributing reads randomly among up to 10% most abundant ASVs 
        nreads <- sum(asv[i,drop.out]) ## how many reads dropped? 
        nAbund <-  sample.int(ncol(asv)/10, 1) ## which abundant ASVs to redistribute to? 
        add.in <- ceiling(nreads / nAbund) ## how many read to add per sample?
        vec <- rep(add.in, nAbund) # base vector
        vec <- vec + ceiling(rnorm(length(vec), 0, sd = sqrt(ncol(asv))*3)) ## adding some noise in the reads counts.
        # muting the drop-out
        asv[i,drop.out] <- 0
        # adding to nAbund ASVs
        asv[i,order(asv[i,], decreasing = T)][1:nAbund] <- asv[i,order(asv[i,], decreasing = T)][1:nAbund] + vec
      } else if (met[i,"DNA"] == "ancient 3") {
        ## approx 3/4 ASV drop out 
        drop.out <- colnames(asv)[sample.int(ncol(asv), size = ceiling(rnorm(1, floor(3*ncol(asv)/4), sd = sqrt(ncol(asv)))), replace = F)]
        ## distributing reads randomly among up to 10% most abundant ASVs 
        nreads <- sum(asv[i,drop.out]) ## how many reads dropped? 
        nAbund <-  sample.int(ncol(asv)/10, 1) ## which abundant ASVs to redistribute to? 
        add.in <- ceiling(nreads / nAbund) ## how many read to add per sample?
        vec <- rep(add.in, nAbund) # base vector
        vec <- vec + ceiling(rnorm(length(vec), 0, sd = sqrt(ncol(asv))*3)) ## adding some noise in the reads counts.
        # muting the drop-out
        asv[i,drop.out] <- 0
        # adding to nAbund ASVs
        asv[i,order(asv[i,], decreasing = T)][1:nAbund] <- asv[i,order(asv[i,], decreasing = T)][1:nAbund] + vec
      } 
    }
    
    ## in case any negative count
    asv_adna <- abs(asv[,colSums(asv)>0])
    met_adna <- met
    
    
    ## collect summary stats
    logs.params["nASVs.adna", paste0("run.", run)]  <- ncol(asv_adna)
    logs.params["nReads.adna", paste0("run.", run)] <- sum(asv_adna)
    logs.params["sparsity.adna", paste0("run.", run)] <- sparsity(asv_adna)
    logs.params["sd.reads.samples.adna", paste0("run.", run)] <- sd(rowSums(asv_adna))
    
    saveRDS(logs.params, paste0("cluster_logs.params_cond",cond,".rds"))
    
    ######################################################################### //
    # 4. Loop over the initial ASV table (asv_init) and aDNA one (asv_adna) ####
    
    for (tab in c("init", "adna")) {
      
      ## get the right asv tab and met
      if (tab == "init") {
        asv <- asv_init
        met <- met_init
      } else if (tab == "adna") {
        asv <- asv_adna
        met <- met_adna
      }
      
      ## alpha metrics
      met$SeqDepth <- rowSums(asv)
      met$nASVs <- specnumber(asv)
      met$Shannon <- diversity(asv)
      met$normRich <- rarefy(asv, min(rowSums(asv)))
      FaithPD <- picante::pd(asv, phykmer_root, include.root=TRUE)
      met$pd <- FaithPD$PD
      
      p1 <- ggplot(met, aes(x=DNA, y= SeqDepth)) + theme_light() + 
        geom_violin() + geom_jitter(size = .5, aes(color = DNA)) + stat_compare_means(method = "anova", label.y = Inf, vjust = 1) + ylab("Sequencing depth")
      p2 <- ggplot(met, aes(x=DNA, y= normRich)) + theme_light() + 
        geom_violin() + geom_jitter(size = .5, aes(color = DNA)) + stat_compare_means(method = "anova", label.y = -Inf, vjust = -.5) + ylab("Norm. ASV richness")
      p3 <- ggplot(met, aes(x=DNA, y= Shannon)) + theme_light() + 
        geom_violin() + geom_jitter(size = .5, aes(color = DNA)) + stat_compare_means(method = "anova", label.y = -Inf, vjust = -.5) + ylab("Shannon index")
      pPD1 <- ggplot(met, aes(x=DNA, y= pd)) + theme_light() + 
        geom_violin() + geom_jitter(size = .5, aes(color = DNA)) + stat_compare_means(method = "anova", label.y = -Inf, vjust = -.5) + ylab("Faith PD")
      
      p4 <- ggplot(met, aes(x=clusters, y= SeqDepth)) + theme_light() + 
        geom_violin() + geom_jitter(size = .5, aes(color = DNA)) + stat_compare_means(method = "anova", label.y = Inf, vjust = 1) + ylab("Sequencing depth")
      p5 <- ggplot(met, aes(x=clusters, y= normRich)) + theme_light() + 
        geom_violin() + geom_jitter(size = .5, aes(color = DNA)) + stat_compare_means(method = "anova", label.y = -Inf, vjust = -.5) + ylab("Norm. ASV richness")
      p6 <- ggplot(met, aes(x=clusters, y= Shannon)) + theme_light() + 
        geom_violin() + geom_jitter(size = .5, aes(color = DNA)) + stat_compare_means(method = "anova", label.y = -Inf, vjust = -.5) + ylab("Shannon index")
      pPD2 <- ggplot(met, aes(x=clusters, y= pd)) + theme_light() + 
        geom_violin() + geom_jitter(size = .5, aes(color = DNA)) + stat_compare_means(method = "anova", label.y = -Inf, vjust = -.5) + ylab("Faith PD")
      
      p1 + p2 + p3 + pPD1 + p4 + p5 + p6 + pPD2 + plot_layout(ncol = 4, guides = 'collect') + plot_annotation(tag_levels = "A")
      ggsave(paste0(path.exp, "01_alpha_metrics_",tab,"_cond", cond, "_run", run, ".pdf"), width = 14, height = 5)
      
      ######################################################################### //
      # 5. Normalization + beta diversity metrics ####
      
      for (norm in unique(all_methods$normalization)) {
        if (norm == "prop") assign(paste0("asv_", tab, "_", cond, "run",run, "prop"), decostand(asv, method = "total"))
        if (norm == "rarefy") assign(paste0("asv_", tab, "_", cond, "run",run, "rarefy"), rrarefy(asv, min(rowSums(asv))))
        if (norm == "CSS") assign(paste0("asv_", tab, "_", cond, "run",run, "CSS"), cssNorm(asv, samples_as_rows = T))
        if (norm == "hellinger") assign(paste0("asv_", tab, "_", cond, "run",run, "hellinger"), decostand(asv, method = "hellinger"))
        if (norm == "chi.square") assign(paste0("asv_", tab, "_", cond, "run",run, "chi.square"), decostand(asv, method = "chi.square"))
        if (norm == "clr") assign(paste0("asv_", tab, "_", cond, "run",run, "clr"), decostand(asv, method = "clr", pseudocount = 1))
        if (norm == "rclr") assign(paste0("asv_", tab, "_", cond, "run",run, "rclr"), decostand(asv, method = "rclr"))
        if (norm == "VST") {
          # dds <- DESeqDataSetFromMatrix(countData = t(asv+1), colData = met, design = ~ 1) 
          # dds <- estimateSizeFactors(dds) 
          # normalized_counts <- t(counts(dds, normalized=TRUE))
          # below gives the same faster. 
          DESeqVST_counts <- t(varianceStabilizingTransformation(t(asv + 1), blind=TRUE)) ## adding a pseudo-count is necessary https://www.biostars.org/p/440379/ // blind for not accounting for experimental design
          assign(paste0("asv_", tab, "_", cond, "run",run, "VST"), DESeqVST_counts)
        }
        if (norm == "TMM") {
          TMM <- edgeR::DGEList(t(asv))
          TMM <- edgeR::calcNormFactors(TMM, method = c("TMM"))
          TMM <- t(edgeR::cpm(TMM))
          assign(paste0("asv_", tab, "_", cond, "run",run, "TMM"), TMM)
        }
        if (norm == "TMMwsp") {
          TMMwsp <- edgeR::DGEList(t(asv))
          TMMwsp <- edgeR::calcNormFactors(TMMwsp, method = c("TMMwsp"))
          TMMwsp <- t(edgeR::cpm(TMMwsp))
          assign(paste0("asv_", tab, "_", cond, "run",run, "TMMwsp"), TMMwsp)
        }
        # if (norm == "edgeR.RLE") { ### it does not calculates the norm.factors for some reason... 
        #   RLE <- edgeR::DGEList(t(asv))
        #   RLE <- edgeR::calcNormFactors(RLE, method = c("RLE"))
        #   RLE <- t(edgeR::cpm(RLE))
        #   assign(paste0("asv_", tab, "_", cond, "run",run, "edgeR.RLE"), RLE)
        # }
        if (norm == "GMPR") {
          asv_GMPRNorm <- GUniFrac::GMPR(t(asv), min_ct = 2, intersect_no = 4) ## default
          out <- names(asv_GMPRNorm[is.na(asv_GMPRNorm)])
          asv_GMPRNorm <- asv_GMPRNorm[!names(asv_GMPRNorm) %in% out]
          asv_GMPR <- asv[!rownames(asv) %in% out,]
          asv_GMPRNorm <- t(t(asv_GMPR) / asv_GMPRNorm)
          assign(paste0("asv_", tab, "_", cond, "run",run, "GMPR"), asv_GMPRNorm)
        } 
        if (norm == "wrench") { ## see here: https://www.nicholas-ollberding.com/post/wrench-normalization-for-sparse-microbiome-data/
          wrench_norm <- Wrench::wrench(t(asv), met$DNA)
          asv_WRENCHnorm <- t(sweep(t(asv), 2, wrench_norm$nf, FUN = '/'))
          assign(paste0("asv_", tab, "_", cond, "run",run, "wrench"), asv_WRENCHnorm)
        }
        if (norm == "kmer") {
          #### based on: https://stackoverflow.com/questions/26600735/matching-and-counting-strings-k-mer-of-dna-in-r
          library(stringi)
          kmer_size <- 5
          asvs <- colnames(asv)
          DNA <- c("A", "T", "C", "G")
          k.mer <- expand.grid(replicate(kmer_size, DNA, simplify=FALSE))
          k.mer <- do.call(paste0, k.mer)
          ### counting kmers occurrence in the ASVs
          result <- sapply(asvs, stri_count_fixed, pattern = k.mer, overlap=TRUE)
          rownames(result) <- k.mer
          
          ## now counting in the ASV table
          ktu <- c()
          for (sam in 1:nrow(asv)) {
            seqs <- names(asv[sam,][asv[sam,] !=0])
            for (i in seqs) {
              tmp <- result[,seqs]
              tmp[,i] <- tmp[,i] * asv[sam,i]
            }
            ktu <- cbind(ktu, rowSums(tmp))
          }
          colnames(ktu) <- rownames(asv)
          kmer_tab <- decostand(t(ktu), method = "total")
          kmer_tab <- kmer_tab[,colSums(kmer_tab)>0] * 100 ### if 0-1, altGower betadisper distances are zero (??)
          assign(paste0("asv_", tab, "_", cond, "run",run, "kmer"), kmer_tab)
          
        }
        
      }
      
      ####### Beta-div 
      
      norms <- unique(all_methods$normalization)[!unique(all_methods$normalization) %in% c("raw")] ## apply beta-diversity metrics on all normalized (but for raw counts)
      betas <- unique(all_methods$beta_div)[!unique(all_methods$beta_div) %in% c("TINA", "PINA", "UniFrac", "gUniFrac05", "gUniFracVAW", "Chao")] ## <- these are beta-diversity using raw counts or rarefied 
      
      for (norm in norms) {
        for (beta in betas) {
          if (beta == "Bray" & !norm %in% c("clr","rclr","VST")) assign(paste0("asv_", tab, "_", cond, "run",run, norm, beta), as.matrix(vegdist(get(paste0("asv_", tab, "_", cond, "run",run, norm)), method = "bray")))
          if (beta == "Canberra" & !norm %in% c("clr","rclr","VST")) assign(paste0("asv_", tab, "_", cond, "run",run, norm, beta), as.matrix(vegdist(get(paste0("asv_", tab, "_", cond, "run",run, norm)), method = "canb")))
          if (beta == "Kulczynski" & !norm %in% c("clr","rclr","VST")) assign(paste0("asv_", tab, "_", cond, "run",run, norm, beta), as.matrix(vegdist(get(paste0("asv_", tab, "_", cond, "run",run, norm)), method = "kulczynski")))
          if (beta == "Horn" & !norm %in% c("clr","rclr","VST")) assign(paste0("asv_", tab, "_", cond, "run",run, norm, beta), as.matrix(vegdist(get(paste0("asv_", tab, "_", cond, "run",run, norm)), method = "horn")))
          if (beta == "Gower" & !norm %in% c("clr","rclr","VST")) assign(paste0("asv_", tab, "_", cond, "run",run, norm, beta), as.matrix(vegdist(get(paste0("asv_", tab, "_", cond, "run",run, norm)), method = "gow")))
          if (beta == "altGower" & !norm %in% c("clr","rclr","VST")) assign(paste0("asv_", tab, "_", cond, "run",run, norm, beta), as.matrix(vegdist(get(paste0("asv_", tab, "_", cond, "run",run, norm)), method = "altGower")))
          if (beta == "Pearson") assign(paste0("asv_", tab, "_", cond, "run",run, norm, beta), as.matrix(get_dist(get(paste0("asv_", tab, "_", cond, "run",run, norm)), method = "pearson")))
          if (beta == "Spearman") assign(paste0("asv_", tab, "_", cond, "run",run, norm, beta), as.matrix(get_dist(get(paste0("asv_", tab, "_", cond, "run",run, norm)), method = "spearman")))
          if (beta == "Euc" & norm %in% c("hellinger","chi.square","clr","rclr","VST")) assign(paste0("asv_", tab, "_", cond, "run",run, norm, beta), as.matrix(vegdist(get(paste0("asv_", tab, "_", cond, "run",run, norm)), method = "euc")))
          if (beta == "RF") {
            ## RF distance matrix
            rf_uns <- randomForest::randomForest(x = get(paste0("asv_", tab, "_", cond, "run",run, norm)), 
                                                 mtry = floor(ncol(get(paste0("asv_", tab, "_", cond, "run",run, norm)))/3), ntree = 200, proximity = TRUE, oob.prox = FALSE)
            asv_rf_dist <- 1- rf_uns$proximity
            assign(paste0("asv_", tab, "_", cond, "run",run, norm, beta), as.matrix(asv_rf_dist))
          }
        }
      }
      
      ### TINA / PINA / UniFrac // with raw counts
      beta <- "TINA"
      ## sparcc
      sss <- sparcc(t(asv), size.thresh = 1, pseudocount=10^-6, nblocks=5, use.cores = CORES)
      ## https://github.com/defleury/Schmidt_et_al_2016_community_similarity/blob/master/prepare.community_similarity_data.R
      tmp.S <- cor.par(sss, method="pearson", use.cores= CORES) ### // in the paper: "Therefore, it is important to transform the interaction matrix IC to a common scale; we do this by
      # correlating taxa by their pairwise associations to all other taxa in the system..." 
      s.sparcc <- 0.5 * (tmp.S + 1) ## // so we do a Pearson correlation of the taxa association to all other taxa...
      ## and give it to TINA/PINA function
      assign(paste0("asv_", tab, "_", cond, "run",run, "raw", beta), as.matrix(community.similarity.corr.par(t(asv), S=s.sparcc, distance="jaccard.corr.w.norm", use.cores = CORES)))
      
      # PINA 
      beta <- "PINA"
      curr.cophenetic_tree <- cophenetic(phykmer_root)
      curr.cophenetic_tree <- curr.cophenetic_tree[colnames(asv), colnames(asv)]
      tmp.S <- cor.par(curr.cophenetic_tree, method="pearson", use.cores=CORES)
      s.phylo <- 0.5 * (tmp.S + 1)
      ## and give it to TINA/PINA function
      assign(paste0("asv_", tab, "_", cond, "run",run, "raw", beta), as.matrix(community.similarity.corr.par(t(asv), S=s.phylo, distance="jaccard.corr.w.norm", use.cores = CORES)))
      
      # UniFrac
      beta <- "UniFrac"
      OTU <- phyloseq::otu_table(asv, taxa_are_rows = F)
      OTU <- phyloseq::phyloseq(OTU, phykmer_root)
      uni <-    phyloseq::UniFrac(OTU, weighted=T, normalized=TRUE, parallel=T, fast=TRUE)
      # uni_un <- phyloseq::UniFrac(OTU, weighted=F, normalized=TRUE, parallel=T, fast=TRUE) we don't do unweighted.
      assign(paste0("asv_", tab, "_", cond, "run",run, "raw", beta), as.matrix(uni))
      
      ## gUniFrac
      guni     <- GUniFrac(asv, phykmer_root, alpha = c(0.5, 1))
      beta <- "gUniFrac05"
      guni_05  <- guni$unifracs[, , "d_0.5"]
      assign(paste0("asv_", tab, "_", cond, "run",run, "raw", beta), as.matrix(guni_05))
      beta <- "gUniFracVAW"
      guni_VAW <- guni$unifracs[, , "d_VAW"]
      assign(paste0("asv_", tab, "_", cond, "run",run, "raw", beta), as.matrix(guni_VAW))
      
      ## Chao distances
      beta <- "Chao"
      veg_chao <- vegdist(asv, method = "chao")
      assign(paste0("asv_", tab, "_", cond, "run",run, "raw", beta), as.matrix(veg_chao))
      
      ############################################# TINA / PINA / UniFrac / Chao // with rarefied counts
      asv_raref <- get(paste0("asv_", tab, "_", cond, "run",run, "rarefy"))
      
      beta <- "TINA"
      #source("https://raw.githubusercontent.com/defleury/Schmidt_et_al_2016_community_similarity/master/functions.community_similarity.R")
      ## sparcc
      sss <- sparcc(t(asv_raref), size.thresh = 1, pseudocount=10^-6, nblocks=5, use.cores = CORES)
      ## https://github.com/defleury/Schmidt_et_al_2016_community_similarity/blob/master/prepare.community_similarity_data.R
      tmp.S <- cor.par(sss, method="pearson", use.cores= CORES) ### // "Therefore, it is important to transform the interaction matrix IC to a common scale; we do this by
      # correlating taxa by their pairwise associations to all other taxa in the system..." in the paper
      s.sparcc <- 0.5 * (tmp.S + 1) ## // so we do a Pearson correlation of the taxa association to all other taxa...
      ## and give it to TINA/PINA function
      assign(paste0("asv_", tab, "_", cond, "run",run, "rarefy", beta), as.matrix(community.similarity.corr.par(t(asv_raref), S=s.sparcc, distance="jaccard.corr.w.norm", use.cores = CORES)))
      
      # PINA 
      beta <- "PINA"
      curr.cophenetic_tree <- cophenetic(phykmer_root)
      curr.cophenetic_tree <- curr.cophenetic_tree[colnames(asv_raref), colnames(asv_raref)]
      tmp.S <- cor.par(curr.cophenetic_tree, method="pearson", use.cores=CORES)
      s.phylo <- 0.5 * (tmp.S + 1)
      ## and give it to TINA/PINA function
      assign(paste0("asv_", tab, "_", cond, "run",run, "rarefy", beta), as.matrix(community.similarity.corr.par(t(asv_raref), S=s.phylo, distance="jaccard.corr.w.norm", use.cores = CORES)))
      
      # UniFrac
      beta <- "UniFrac"
      OTU <- phyloseq::otu_table(asv_raref, taxa_are_rows = F)
      OTU <- phyloseq::phyloseq(OTU, phykmer_root)
      uni <-    phyloseq::UniFrac(OTU, weighted=T, normalized=TRUE, parallel=T, fast=TRUE)
      # uni_un <- phyloseq::UniFrac(OTU, weighted=F, normalized=TRUE, parallel=T, fast=TRUE) we don't do unweighted.
      assign(paste0("asv_", tab, "_", cond, "run",run, "rarefy", beta), as.matrix(uni))
      
      ## gUniFrac
      guni     <- GUniFrac(asv_raref, phykmer_root, alpha = c(0.5, 1))
      beta <- "gUniFrac05"
      guni_05  <- guni$unifracs[, , "d_0.5"]
      assign(paste0("asv_", tab, "_", cond, "run",run, "rarefy", beta), as.matrix(guni_05))
      beta <- "gUniFracVAW"
      guni_VAW <- guni$unifracs[, , "d_VAW"]
      assign(paste0("asv_", tab, "_", cond, "run",run, "rarefy", beta), as.matrix(guni_VAW))
      
      ## Chao distances
      beta <- "Chao"
      veg_chao <- vegdist(asv_raref, method = "chao")
      assign(paste0("asv_", tab, "_", cond, "run",run, "rarefy", beta), as.matrix(veg_chao))
      
      ######################################################################### //
      # 6. Ordinations + betadisper  ####
      ###### Now ordinations! + betadisper on beta-diversity matrices (ie not yet on ordinations, see below)
      ## make list of all unique beta-div matrices and map betadispersion measures
      ## betadisper DNA level
      beta_matrices_DNA <- data.frame(IDs = unique(paste0(all_methods$normalization, "_", all_methods$beta_div)),
                                      PCoA_correction = NA, PCoA_one_vec_correction = NA, NMDS_neg_in_dist = NA, DONE = NA, BetaDisp_modern = NA, BetaDisp_ancient_1 = NA,BetaDisp_ancient_2 = NA,
                                      BetaDisp_ancient_3 = NA, BetaDisp_F = NA, BetaDisp_p = NA, 
                                      Adonis_R = NA, Adonis_F = NA, Adonis_p = NA, 
                                      Corr.betadisp.comm.rich = NA, Corr.betadisp.DNA.rich = NA, 
                                      R2.Betadisp.Rich = NA, Slope.Betadisp.Rich = NA, Pval.Betadisp.Rich = NA,
                                      R2.Betadisp.Shan = NA, Slope.Betadisp.Shan = NA, Pval.Betadisp.Shan = NA)
      rownames(beta_matrices_DNA) <- beta_matrices_DNA$IDs
      
      ## betadisper DNA x Comm 
      beta_matrices_DNAComm <- beta_matrices_DNA
      
      ## collect betadisper results 
      met_betadisp <- met 
      
      cpt <- 1 ## dummy counter
      
      for (fetch in beta_matrices_DNA$IDs) {
        ## make even more unambiguous vector to get the methods (e.g. problem with clr and rclr)
        fetchplus <- paste0("^", "asv_",tab,"_",cond, "run", run, gsub("_", "", fetch),"$")
        tmp_met <- ls()[grep(fetchplus, ls())] ## if one of the methods for which we have a beta-div matrix
        #tmp <- tmp[grep("asv", tmp)]
        if (length(tmp_met) == 1) {
          tmp <- get(tmp_met)
          
          ## now ordinate NMDS
          fetch_ord <- paste0(fetch, "_NMDS")
          set.seed(123) # reproducibility
          ## in rare case in which we have negative values in distance matrix, metaMDS throw an error about bray curtis and negative values, although it does not compute bray curtis.
          ## log it
          mds <- tryCatch(metaMDS(tmp, k = 2, autotransform = F, wascores = F, try = 20, trace = F), warning=function(w) return(list(metaMDS(tmp, k = 2, autotransform = F, wascores = F, try = 20, trace = F),w)))
          if (length(grep("Warning", as.character(mds[[2]]))) == 1) {beta_matrices_DNA$NMDS_neg_in_dist[cpt] <- as.character(mds[[2]]); mds <- mds[[1]]}
          
          assign(paste0("MDS_Stress_", tab, "_", fetch), round(mds$stress, 3))
          coords <- as.data.frame(mds$points)
          colnames(coords) <- c(paste0(fetch_ord,1), paste0(fetch_ord,2))
          met <- cbind(met, coords)
          
          ## now ordinate PCoA
          fetch_ord <- paste0(fetch, "_PCoA")
          #pcoa <- ape::pcoa(tmp, correction = "lingoes")
          ## in rare case, we need to make sqrt of dissimilarities before lingoes correction # https://forum.qiime2.org/t/transforms-for-correcting-negative-eigenvalues-for-pcoa-on-semi-metric-distances/17863
          ## (sometimes, we also have only one vector in the pcoa, sqrt too fixes it) ---> log it
          pcoa <- try(ape::pcoa(tmp, correction = "lingoes"), silent = T)
          
          if (class(pcoa) == "try-error") {
            pcoa <- ape::pcoa(sqrt(tmp), correction = "lingoes")
            beta_matrices_DNA$PCoA_correction[cpt] <- TRUE
            coords <- as.data.frame(pcoa$vectors[,1:2])
            message(fetch_ord, " had to be corrected with sqrt(dist)")
          } else if (ncol(pcoa$vectors) == 1) {
            coords <- as.data.frame(pcoa$vectors.cor[,1:2])
            beta_matrices_DNA$PCoA_correction[cpt] <- TRUE
            message(fetch_ord, " only one vec, took vectors.cor")
          } else { coords <- as.data.frame(pcoa$vectors[,1:2]) }
          if (length(grep("Corr", colnames(pcoa$values))) > 0) {
            assign(paste0("PCOA_var_axis_",tab,"_", fetch), round(pcoa$values$Rel_corr_eig[1:2] * 100, 2))
          } else { 
            assign(paste0("PCOA_var_axis_",tab,"_", fetch), round(pcoa$values$Relative_eig[1:2] * 100, 2)) 
          }
          
          colnames(coords) <- c(paste0(fetch_ord,1), paste0(fetch_ord,2))
          met <- cbind(met, coords)
          
          ## now ordinate UMAP
          fetch_ord <- paste0(fetch, "_UMAP")
          umap_ord <- umap(tmp, input="dist")
          coords <- as.data.frame(umap_ord$layout[,1:2])
          colnames(coords) <- c(paste0(fetch_ord,1), paste0(fetch_ord,2))
          met <- cbind(met, coords)
          
          ## now ordinate tSNE
          fetch_ord <- paste0(fetch, "_tSNE")
          tsne <- Rtsne(tmp, is_distance = T, normalize = F, num_threads = CORES)
          coords <- as.data.frame(tsne$Y[,1:2])
          colnames(coords) <- c(paste0(fetch_ord,1), paste0(fetch_ord,2))
          met <- cbind(met, coords)
          
          ## betadisper ## see https://github.com/vegandevs/vegan/discussions/595
          bet <- betadisper(as.dist(tmp), met$DNA, type = "centroid", add = T)
          beta_matrices_DNA[fetch,grep("BetaDisp_modern", colnames(beta_matrices_DNA)):(grep("BetaDisp_modern", colnames(beta_matrices_DNA))+3)] <- bet$group.distances # mean distance of samples to each group centroid.
          beta_matrices_DNA[fetch,"BetaDisp_F"] <- anova(bet)$`F value`[1] # how does betadispersion vary (higher/lower) between DNA states (F-value)? 
          beta_matrices_DNA[fetch,"BetaDisp_p"] <- anova(bet)$`Pr(>F)`[1]  # are differences significant?
          # collect distances to centroid. 
          met_betadisp[,paste0(fetch, "_betadisp_DNA")] <- bet$distances
          ## lm(distances to centroid ~ normRich) // Does normalized richness variation explain distances to centroid ? 
          df <- data.frame(met[,1:9], Distances = bet$distances) # tmp object
          lmod <- lm(df$Distances ~ df$normRich)
          beta_matrices_DNA[fetch,"R2.Betadisp.Rich"] <- summary(lmod)$adj.r.squared
          beta_matrices_DNA[fetch,"Slope.Betadisp.Rich"] <- coef(lmod)[2]
          beta_matrices_DNA[fetch,"Pval.Betadisp.Rich"] <- anova(lmod)$`Pr(>F)`[1]
          lmod <- lm(df$Distances ~ df$Shannon)
          beta_matrices_DNA[fetch,"R2.Betadisp.Shan"] <- summary(lmod)$adj.r.squared
          beta_matrices_DNA[fetch,"Slope.Betadisp.Shan"] <- coef(lmod)[2]
          beta_matrices_DNA[fetch,"Pval.Betadisp.Shan"] <- anova(lmod)$`Pr(>F)`[1]
          ## correlation value (pearson)
          beta_matrices_DNA[fetch,"Corr.betadisp.DNA.rich"] <- cor(df$Distances, df$normRich)
          
          ## Comm x DNA
          bet <- betadisper(as.dist(tmp), paste0(met$DNA,"_",met$clusters), type = "centroid", add = T)
          bet_df <- data.frame(Distances = bet$distances, DNA = met$DNA) ## we will average per DNA state (but for each Comm. and not overall)
          bet_df <- aggregate(bet_df$Distances, by = list(bet_df$DNA), FUN = mean)
          beta_matrices_DNAComm[fetch,grep("BetaDisp_modern", colnames(beta_matrices_DNA)):(grep("BetaDisp_modern", colnames(beta_matrices_DNA))+3)] <- bet_df$x
          beta_matrices_DNAComm[fetch,"BetaDisp_F"] <- anova(bet)$`F value`[1] # how does betadispersion vary (higher/lower) between DNAxComm (F-value)? 
          beta_matrices_DNAComm[fetch,"BetaDisp_p"] <- anova(bet)$`Pr(>F)`[1]  # are differences significant?
          # collect distances to centroid. 
          met_betadisp[,paste0(fetch, "_betadisp_DNAxComm")] <- bet$distances
          ## R2 lm(distances to centroid ~ normRich) // How normalized richness variations explain betadisp? 
          df <- data.frame(met[,1:9], Distances = bet$distances) # tmp object
          lmod <- lm(df$Distances ~ df$normRich)
          beta_matrices_DNAComm[fetch,"R2.Betadisp.Rich"] <- summary(lmod)$adj.r.squared
          beta_matrices_DNAComm[fetch,"Slope.Betadisp.Rich"] <- coef(lmod)[2]
          beta_matrices_DNAComm[fetch,"Pval.Betadisp.Rich"] <- anova(lmod)$`Pr(>F)`[1]
          lmod <- lm(df$Distances ~ df$Shannon)
          beta_matrices_DNAComm[fetch,"R2.Betadisp.Shan"] <- summary(lmod)$adj.r.squared
          beta_matrices_DNAComm[fetch,"Slope.Betadisp.Shan"] <- coef(lmod)[2]
          beta_matrices_DNAComm[fetch,"Pval.Betadisp.Shan"] <- anova(lmod)$`Pr(>F)`[1]
          ## correlation value (pearson)
          beta_matrices_DNAComm[fetch,"Corr.betadisp.comm.rich"] <- cor(df$Distances, df$normRich)
          
          ## adonis2 for F-stat
          ad <- adonis2(as.dist(tmp) ~ met$DNA, permutations = 999, parallel = CORES)
          beta_matrices_DNA[fetch,"Adonis_R"] <- ad$R2[1]
          beta_matrices_DNA[fetch,"Adonis_F"] <- ad$F[1]
          beta_matrices_DNA[fetch,"Adonis_p"] <- ad$`Pr(>F)`[1]
          
          ad <- adonis2(as.dist(tmp) ~ met$clusters, permutations = 999, parallel = CORES)
          beta_matrices_DNAComm[fetch,"Adonis_R"] <- ad$R2[1]
          beta_matrices_DNAComm[fetch,"Adonis_F"] <- ad$F[1]
          beta_matrices_DNAComm[fetch,"Adonis_p"] <- ad$`Pr(>F)`[1]
          
        }
        message(paste0(cpt, "/", length(beta_matrices_DNA$IDs),": ", fetch, " ", length(tmp)>0))
        beta_matrices_DNA$DONE[cpt] <- length(tmp_met) == 1
        cpt <- cpt +1
      }
      
      table(beta_matrices_DNA$DONE) ## All true?
      beta_matrices_DNA_failed <- beta_matrices_DNA$IDs[beta_matrices_DNA$DONE == F]
      
      ## export the scores of distances matrices from each norm_beta_div combination and run
      ### create directory
      path.exp.mat <- file.path(path.exp, paste0("cluster_distMat_scores"))
      if(!dir.exists(path.exp.mat)) dir.create(path.exp.mat)
      path.exp.mat <- paste0(path.exp.mat, "/")
      
      saveRDS(beta_matrices_DNA,     paste0(path.exp.mat, "cluster_", tab, "_distMat_DNA_scores_cond",cond, "_run", run, ".rds"))
      saveRDS(beta_matrices_DNAComm, paste0(path.exp.mat, "cluster_", tab, "_distMat_comm_scores_cond",cond, "_run", run, ".rds"))
      
      ######################################################################### //
      # 7. Plotting beta-diversity scores for each norm_beta-div combination ####
      
      # plot these scores
      # between-group variance/within-group variance (F-ratio)
      beta_scores <- cbind(as.data.frame(beta_matrices_DNA[,c(1,2)]),
                           `Comm. separation (F-stat)` = beta_matrices_DNAComm[,"Adonis_F"],
                           `DNA states separation (F-stat)` = abs(beta_matrices_DNA[,"Adonis_F"]), ## some negative values? 
                           `Diff. Comm. betadisp (F-stat)` = beta_matrices_DNAComm[,"BetaDisp_F"],
                           `Diff. DNA states betadisp (F-stat)` = beta_matrices_DNA[,"BetaDisp_F"],
                           `Comm. signal to DNA noise ratio` = sqrt(beta_matrices_DNAComm[,"Adonis_F"] / abs(1 + beta_matrices_DNA[,"Adonis_F"])),
                           `Cumulated diff. betadispersion` = beta_matrices_DNAComm[,"BetaDisp_F"] + beta_matrices_DNA[,"BetaDisp_F"],
                           `Correlation betadisp comm-aDNA` = beta_matrices_DNAComm[,"Corr.betadisp.comm.rich"],
                           `Correlation betadisp DNA-aDNA` = beta_matrices_DNAComm[,"Corr.betadisp.DNA.rich"])
      #`Slope betadisp comm-richness` = abs(beta_matrices_DNAComm[,"Slope.Betadisp.Rich"]),
      #`Slope betadisp DNA-richness` = abs(beta_matrices_DNA[,"Slope.Betadisp.Rich"]))
      # High separation of communities (within DNA states) and low separation due to DNA states only (Comm to signal) and low betadispersion
      beta_scores$`Ranking score` <- sqrt(beta_scores$`Comm. signal to DNA noise ratio` / beta_scores$`Cumulated diff. betadispersion`)
      
      ## export and then plot
      saveRDS(beta_scores, paste0(path.exp, "02_rds_ranking_norm_beta_", tab, "_cond",cond,"_run", run, ".rds"))
      
      if (tab == "init") {
        
        beta_scores_p <- beta_scores[,c(1,3)] ## for init we are only interested in the F-stat.
        
        ## sort by Comm F-stat
        beta_scores_p <- beta_scores_p[order(beta_scores_p$`Comm. separation (F-stat)`, decreasing = T),] ## 
        df_dna <- reshape2::melt(beta_scores_p)
        
        ggplot(df_dna, aes(y = IDs, x = value, group = variable, fill = variable)) +
          geom_col(show.legend = FALSE) +
          scale_y_discrete(limits = df_dna$IDs[order(df_dna[df_dna$variable == "Comm. separation (F-stat)","value"], decreasing = F)]) +
          facet_wrap(~ variable, scale = "free_x", ncol = 7) +
          scale_x_log10() + 
          scale_fill_brewer(palette="Set2") +
          xlab(element_blank()) + ylab(element_blank()) +
          theme_light()
        
        ggsave(paste0(path.exp, "02_ranking_norm_beta_", tab, "_cond", cond, "_run", run, ".pdf"), width = 8, height = 14)
        
      }
      
      if (tab == "adna") {
        
        beta_scores_p <- beta_scores[,-c(2,5,6)] ##export but no plotting Diff in betadisp + remove column on PCoA correction.
        
        ## sort by ranking score
        beta_scores_p <- beta_scores_p[order(beta_scores_p$`Ranking score`, decreasing = T),] ## 
        df_dna <- reshape2::melt(beta_scores_p)
        
        ggplot(df_dna, aes(y = IDs, x = value, group = variable, fill = variable)) +
          geom_col(show.legend = FALSE) +
          scale_y_discrete(limits = df_dna$IDs[order(df_dna[df_dna$variable == "Ranking score","value"], decreasing = F)]) +
          facet_wrap(~ variable, scale = "free_x", ncol = 7) +
          scale_fill_brewer(palette="Set2") +
          xlab(element_blank()) + ylab(element_blank()) +
          theme_light()
        
        ggsave(paste0(path.exp, "02_ranking_norm_beta_", tab, "_cond", cond, "_run", run, ".pdf"), width = 17, height = 14)
      }
      
      # on the issue of negative F-values --> https://stat.ethz.ch/pipermail/r-sig-ecology/2010-August/001434.html
      
      ######################################################################### //
      # 8. Plotting beta-diversity and classification scores for each norm_beta-div_ordination combination ####
      
      ################# go through each methods ID and compute adonis F-stat, knn accuracy, etc. 
      cpt <- 1 ## dummy counter
      
      for (ID in all_methods$IDs[!all_methods$IDs %in% beta_matrices_DNA_failed]) {  
        IDplus1 <- paste0("^",ID,1,"$")
        IDplus2 <- paste0("^",ID,2,"$")
        tmp <- cbind(met[,1:9], met[,c(grep(IDplus1, colnames(met)),grep(IDplus2, colnames(met)))])
        #tmp <- cbind(met[,1:9], met[,grep(ID, colnames(met))])
        ID_euc <- as.matrix(vegdist(tmp[,grep(ID, colnames(tmp))], method = "euc"))
        ############################################ //  ADONIS
        ## How well do we separate communities, regardless of DNA state (and betadispersion) ? --> We want it high
        ad <- adonis2(ID_euc ~ tmp$clusters, permutations = 999, parallel = CORES)
        if (tab == "init") init_comm_Fstat[ID,paste0("run.", run)] <- ad$F[1]; init_comm_R2[ID,paste0("run.", run)] <- ad$R2[1]
        if (tab == "adna") adna_comm_Fstat[ID,paste0("run.", run)] <- ad$F[1]; adna_comm_R2[ID,paste0("run.", run)] <- ad$R2[1]
        ## How well do we separate DNA states (only aDNA), regardless of communities (and betadispersion) ? --> We want it low (but betadispersion is expected to increase)
        ad <- adonis2(ID_euc ~ tmp$DNA, permutations = 999, parallel = CORES)
        if (tab == "adna") adna_dna_Fstat[ID,paste0("run.", run)] <- ad$F[1]; adna_dna_R2[ID,paste0("run.", run)] <- ad$R2[1]
        
        if (tab == "adna") {
          ############################################ //  BETADISP
          ## How betadispersion vary between DNA "degradation" states? --> we want it low, i.e. betadiversity metrics that are less affected by variation in alpha diversity
          bet <- betadisper(as.dist(ID_euc), tmp$DNA, type = "centroid", add = T)
          adna_dna_betF[ID,paste0("run.", run)] <- anova(bet)$F[1]
          met_betadisp[,paste0(ID, "_betadisp_DNA")] <- bet$distances
          ## correlation values between betadisp and aDNA signal (normalized richness)
          df <- data.frame(met[,1:9], Distances = bet$distances) # tmp object
          corr_bet_DNAXrich[ID,paste0("run.", run)] <- cor(df$Distances, df$normRich)
          
          ## How betadispersion vary within communities as a function of increasing DNA "degradation" signal? --> we want it low, but is expected to increase with noise.
          bet <- betadisper(as.dist(ID_euc), paste0(tmp$DNA, "_", tmp$clusters), type = "centroid", add = T)
          adna_dnaXcomm_betF[ID,paste0("run.", run)] <- anova(bet)$F[1]
          met_betadisp[,paste0(ID, "_betadisp_DNAxComm")] <- bet$distances
          ## correlation values between betadisp and aDNA signal (normalized richness)
          df <- data.frame(met[,1:9], Distances = bet$distances) # tmp object
          corr_bet_commXrich[ID,paste0("run.", run)] <- cor(df$Distances, df$normRich)
        }
        
        
        ############################################ //  KNN + RF classification  
        ### Overall consistency (communities classification regardless of DNA states) --> We want it high
        # KNN
        dat_ml <- data.frame(cbind(label = tmp$clusters, tmp[,grep(ID, colnames(tmp))]), stringsAsFactors = F)
        knnFit <- train(label ~ ., data = data.frame(dat_ml), method = "knn", trControl = ctrl_knn, tuneLength = 3)
        # RF 
        rfFit <- train(label ~ ., data = data.frame(dat_ml), method = "rf", trControl = ctrl_rf, tuneLength = 1)
        
        
        ## if init
        if (tab == "init") {
          ## CV
          ord_KNN_cv_init[ID,paste0("run.", run)] <- knnFit$results[rownames(knnFit$bestTune),"Accuracy"]
          ord_RF_cv_init[ID,paste0("run.", run)]  <- rfFit$results[rownames(rfFit$bestTune),"Accuracy"]
        }
        ## then only if adna :
        if (tab == "adna") {
          ## CV
          ord_KNN_cv_adna[ID,paste0("run.", run)] <- knnFit$results[rownames(knnFit$bestTune),"Accuracy"]
          ord_RF_cv_adna[ID,paste0("run.", run)]  <- rfFit$results[rownames(rfFit$bestTune),"Accuracy"]
          
          ### KNN classification of ancient DNA samples based on modern samples --> We want it high
          dat_knn_train <- data.frame(cbind(label = tmp[tmp$DNA == "modern", "clusters"], tmp[tmp$DNA == "modern",grep(ID, colnames(tmp))]), stringsAsFactors = F)
          dat_knn_test  <- data.frame(cbind(label = tmp[tmp$DNA != "modern", "clusters"], tmp[tmp$DNA != "modern",grep(ID, colnames(tmp))], DNA = tmp[tmp$DNA != "modern", "DNA"]), stringsAsFactors = F)
          dat_knn_test$label <- factor(dat_knn_test$label)
          knnFit <- train(label ~ ., data = data.frame(dat_knn_train), method = "knn", trControl = ctrl_knn, tuneLength = 3)
          dat_knn_test$Predicted <- predict(knnFit, dat_knn_test)
          mat <- caret::confusionMatrix(data = dat_knn_test$Predicted, reference = dat_knn_test$label, mode = "everything")
          ord_KNNpreds[ID,paste0("run.", run)] <- mat$overall[1]
          ### on Ancient 1 only
          mat <- caret::confusionMatrix(data = dat_knn_test[dat_knn_test$DNA == "ancient 1", "Predicted"], reference = dat_knn_test[dat_knn_test$DNA == "ancient 1", "label"], mode = "everything")
          ord_KNNpreds_a1[ID,paste0("run.", run)] <- mat$overall[1]
          ### on Ancient 2 only
          mat <- caret::confusionMatrix(data = dat_knn_test[dat_knn_test$DNA == "ancient 2", "Predicted"], reference = dat_knn_test[dat_knn_test$DNA == "ancient 2", "label"], mode = "everything")
          ord_KNNpreds_a2[ID,paste0("run.", run)] <- mat$overall[1]
          ### on Ancient 3 only
          mat <- caret::confusionMatrix(data = dat_knn_test[dat_knn_test$DNA == "ancient 3", "Predicted"], reference = dat_knn_test[dat_knn_test$DNA == "ancient 3", "label"], mode = "everything")
          ord_KNNpreds_a3[ID,paste0("run.", run)] <- mat$overall[1]
          #################### 
          ### RF classification of ancient DNA samples based on modern samples --> We want it high
          dat_rf_train <- data.frame(cbind(label = tmp[tmp$DNA == "modern", "clusters"], tmp[tmp$DNA == "modern",grep(ID, colnames(tmp))]), stringsAsFactors = F)
          dat_rf_test  <- data.frame(cbind(label = tmp[tmp$DNA != "modern", "clusters"], tmp[tmp$DNA != "modern",grep(ID, colnames(tmp))], DNA = tmp[tmp$DNA != "modern", "DNA"]), stringsAsFactors = F)
          dat_rf_test$label <- factor(dat_rf_test$label)
          rfFit <- train(label ~ ., data = dat_rf_train, method = "rf", trControl = ctrl_rf, tuneLength = 1)
          dat_rf_test$Predicted <- predict(rfFit, dat_rf_test)
          mat <- caret::confusionMatrix(data = dat_rf_test$Predicted, reference = dat_rf_test$label, mode = "everything")
          ord_RFpreds[ID,paste0("run.", run)] <- mat$overall[1]
          ### on Ancient 1 only
          mat <- caret::confusionMatrix(data = dat_rf_test[dat_rf_test$DNA == "ancient 1", "Predicted"], reference = dat_rf_test[dat_rf_test$DNA == "ancient 1", "label"], mode = "everything")
          ord_RFpreds_a1[ID,paste0("run.", run)] <- mat$overall[1]
          ### on Ancient 2 only
          mat <- caret::confusionMatrix(data = dat_rf_test[dat_rf_test$DNA == "ancient 2", "Predicted"], reference = dat_rf_test[dat_rf_test$DNA == "ancient 2", "label"], mode = "everything")
          ord_RFpreds_a2[ID,paste0("run.", run)] <- mat$overall[1]
          ### on Ancient 3 only
          mat <- caret::confusionMatrix(data = dat_rf_test[dat_rf_test$DNA == "ancient 3", "Predicted"], reference = dat_rf_test[dat_rf_test$DNA == "ancient 3", "label"], mode = "everything")
          ord_RFpreds_a3[ID,paste0("run.", run)] <- mat$overall[1]
        }
        
        ##
        message(paste0(cpt, "/", length(all_methods$IDs), ": ", ID))
        cpt <- cpt + 1
      }
      
      ## save the incremented metrics after each run
      # permanova
      saveRDS(init_comm_Fstat, paste0("cluster_init_comm_Fstat_cond",cond,".rds"))
      saveRDS(adna_comm_Fstat, paste0("cluster_adna_comm_Fstat_cond",cond,".rds"))
      saveRDS(init_comm_R2, paste0("cluster_init_comm_R2_cond",cond,".rds"))
      saveRDS(adna_comm_R2, paste0("cluster_adna_comm_R2_cond",cond,".rds"))
      #
      saveRDS(adna_dna_Fstat, paste0("cluster_adna_dna_Fstat_cond",cond,".rds"))
      saveRDS(adna_dna_R2,    paste0("cluster_adna_dna_R2_cond",cond,".rds"))
      
      # betadisper (aDNA only)
      saveRDS(adna_dna_betF, paste0("cluster_adna_dna_betF_cond",cond,".rds"))
      saveRDS(corr_bet_commXrich, paste0("cluster_adna_corr_bet_commXrich_cond",cond,".rds"))
      saveRDS(adna_dnaXcomm_betF, paste0("cluster_adna_dnaXcomm_betF_cond",cond,".rds"))
      
      # KNN crosss validation scores
      saveRDS(ord_KNN_cv_init, paste0("cluster_ord_KNN_cv_init_cond",cond,".rds"))
      saveRDS(ord_KNN_cv_adna, paste0("cluster_ord_KNN_cv_adna_cond",cond,".rds"))
      ## KNN transfer accuracy
      saveRDS(ord_KNNpreds, paste0("cluster_ord_KNNpreds_cond",cond,".rds"))
      saveRDS(ord_KNNpreds_a1, paste0("cluster_ord_KNNpreds_a1_cond",cond,".rds"))
      saveRDS(ord_KNNpreds_a2, paste0("cluster_ord_KNNpreds_a2_cond",cond,".rds"))
      saveRDS(ord_KNNpreds_a3, paste0("cluster_ord_KNNpreds_a3_cond",cond,".rds"))
      
      # RF crosss validation scores
      saveRDS(ord_RF_cv_init, paste0("cluster_ord_RF_cv_init_cond",cond,".rds"))
      saveRDS(ord_RF_cv_adna, paste0("cluster_ord_RF_cv_adna_cond",cond,".rds"))
      ## RF transfer accuracy
      saveRDS(ord_RFpreds, paste0("cluster_ord_RFpreds_cond",cond,".rds"))
      saveRDS(ord_RFpreds_a1, paste0("cluster_ord_RFpreds_a1_cond",cond,".rds"))
      saveRDS(ord_RFpreds_a2, paste0("cluster_ord_RFpreds_a2_cond",cond,".rds"))
      saveRDS(ord_RFpreds_a3, paste0("cluster_ord_RFpreds_a3_cond",cond,".rds"))
      
      
      # limited plot for init
      if (tab == "init") {
        all_scores <- cbind(all_methods[,1:4], 
                            `Comm. separation (F-stat)` = init_comm_Fstat[,paste0("run.",run)],
                            `KNN cv accuracy` = ord_KNN_cv_init[,paste0("run.",run)],
                            `RF cv accuracy` = ord_RF_cv_init[,paste0("run.",run)])
        
        all_scores <- all_scores[order(all_scores$`KNN cv accuracy`, decreasing = T),]
        ## 100 best 
        df <- all_scores[c(1:100),]
        df <- reshape2::melt(df)
        
        ggplot(df, aes(y = IDs, x = value, group = variable, fill = variable)) + 
          geom_col(show.legend = FALSE) + 
          scale_y_discrete(limits = df$IDs[order(df[df$variable == "KNN cv accuracy","value"], decreasing = F)]) + 
          facet_wrap(~ variable, scale = "free_x", ncol = 3) + 
          scale_fill_brewer(palette="Set2") + 
          xlab(element_blank()) + ylab(element_blank()) +
          theme_light()
        
        ggsave(paste0(path.exp, "03_ranking_norm_beta_ord_", tab, "_cond", cond, "_run", run, ".pdf"), width = 9, height = 12)
        
      }
      
      # more for aDNA
      if (tab == "adna") {
        all_scores <- cbind(all_methods[,1:4], 
                            `Comm. separation (F-stat)` = adna_comm_Fstat[,paste0("run.",run)],
                            `DNA states separation (F-stat)` = adna_dna_Fstat[,paste0("run.",run)],
                            `Diff. DNA states betadisp (F-stat)` = adna_dna_betF[,paste0("run.",run)],
                            `Diff. Comm. betadisp (F-stat)` = adna_dnaXcomm_betF[,paste0("run.",run)],
                            `Comm. signal to DNA noise ratio` = sqrt(adna_comm_Fstat[,paste0("run.",run)] / (1 + adna_dna_Fstat[,paste0("run.",run)])),
                            `Cumulated diff. betadispersion` = adna_dnaXcomm_betF[,paste0("run.",run)] + adna_dna_betF[,paste0("run.",run)],
                            `Correlation betadisp comm-aDNA` = corr_bet_commXrich[,paste0("run.",run)],
                            `KNN cv accuracy` = ord_KNN_cv_adna[,paste0("run.",run)],
                            `KNN transfer accuracy` = ord_KNNpreds[,paste0("run.",run)],
                            `RF cv accuracy` = ord_RF_cv_adna[,paste0("run.",run)],
                            `RF transfer accuracy` = ord_RFpreds[,paste0("run.",run)])
        
        all_scores <- all_scores[,-c(6, 7,8)] ##export but no plotting Diff in betadisp
        
        all_scores <- all_scores[order(all_scores$`KNN transfer accuracy`, decreasing = T),]
        
        df <- all_scores[c(1:100),]
        df <- reshape2::melt(df)
        
        ggplot(df, aes(y = IDs, x = value, group = variable, fill = variable)) + 
          geom_col(show.legend = FALSE) + 
          scale_y_discrete(limits = df$IDs[order(df[df$variable == "KNN transfer accuracy","value"], decreasing = F)]) + 
          facet_wrap(~ variable, scale = "free_x", ncol = 10) + 
          scale_fill_brewer(palette="Set2") + 
          xlab(element_blank()) + ylab(element_blank()) +
          theme_light()
        
        ggsave(paste0(path.exp, "03_ranking_norm_beta_ord_", tab, "_cond", cond, "_run", run, ".pdf"), width = 18, height = 12)
      }
      
      ## save the metadata and asv objects
      saveRDS(met, paste0(path.exp, "met_", tab, "_cond", cond, "_run", run, ".rds"))
      saveRDS(asv, paste0(path.exp, "asv_", tab, "_cond", cond, "_run", run, ".rds"))
      
      ######################################################################### //
      # 9. Closer look at 10 best + 10 worst norm_beta_ord combinations ####
      
      if (tab == "adna") {
        # get the right objects
        met <- readRDS(paste0(path.exp, "met_", tab, "_cond", cond, "_run", run, ".rds"))
        met_init <- readRDS(paste0(path.exp, "met_init_cond", cond, "_run", run, ".rds"))
        
        df <- all_scores[c(1:10,(nrow(all_scores)-9):nrow(all_scores)),]
        df$best_worst <- c(rep("Best", 10), rep("Worst",10))
        
        focus <- df$IDs
        
        ## if popular combinations not picked (i.e. prop_Bray_NMDS, or clr_Euc_PCoA), add them !
        if (!"prop_Bray_NMDS" %in% focus) focus <- c("prop_Bray_NMDS", focus)
        if (!"clr_Euc_PCoA" %in% focus)   focus <- c("clr_Euc_PCoA", focus)
        
        cpt <- 1
        for (ID in focus) {
          ## ordination
          tmp <- cbind(met[,1:9], met[,grep(ID, colnames(met))])
          tmp_init <- cbind(met_init[,1:9], met_init[,grep(ID, colnames(met_init))]) ## ordination from initial condition
          ax1 <- colnames(met)[grep(ID, colnames(met))][1]
          ax2 <- colnames(met)[grep(ID, colnames(met))][2]
          ## betadisper
          tmp_bet <- cbind(met_betadisp[,1:9], met_betadisp[,grep(ID, colnames(met_betadisp))])
          ax1dna <- colnames(tmp_bet)[grep(ID, colnames(tmp_bet))][1]
          ax2com <- colnames(tmp_bet)[grep(ID, colnames(tmp_bet))][2]
          p_bet <- ggplot(tmp_bet, aes(x = normRich, y = get(ax2com))) + 
            geom_point(aes(color = DNA)) + stat_smooth(method = "lm") + labs(y = "Distance to centroid\n(comm. x DNA)", x = "Normalized ASV richness") + 
            scale_x_reverse() + stat_correlation(mapping = use_label(c("R", "R2","P"))) + 
            theme_light() + theme(legend.position = "none")
          
          ## Ordinate both initial conditions and after aDNA simulations
          
          ## ordination NMDS
          if (length(grep("NMDS", ID))>0) {
            p_ord <- ggplot(tmp, aes(x = get(ax1), y = get(ax2), fill = DNA, shape = clusters)) + 
              geom_point(color = "black", stroke = 0.1, size = 2) + scale_shape_manual(values = c(`comm A` = 21, `comm B` = 22, `comm C` = 23, `comm D` = 24, `comm E` = 25)) +  
              annotate("text", label = paste0("stress: ", get(paste0("MDS_Stress_adna_", gsub("_NMDS", "", ID)))), x = -Inf + 1, y = Inf - 1, hjust = 0, vjust = 1) + 
              theme_light() + 
              labs(fill="DNA", shape="Comm.", title = "ancient DNA") +
              xlab(print(ax1)) + ylab(print(ax2)) + 
              guides(fill = guide_legend(override.aes=list(shape=21, size=3)), shape = guide_legend(override.aes=list(fill = "black", size=3)))
            ## 
            p_ord_init <- ggplot(tmp_init, aes(x = get(ax1), y = get(ax2), shape = clusters)) + 
              geom_point(color = "black", fill = scales::hue_pal()(1), stroke = 0.1, size = 2) + scale_shape_manual(values = c(`comm A` = 21, `comm B` = 22, `comm C` = 23, `comm D` = 24, `comm E` = 25)) +  
              annotate("text", label = paste0("stress: ", get(paste0("MDS_Stress_init_", gsub("_NMDS", "", ID)))), x = -Inf + 1, y = Inf - 1, hjust = 0, vjust = 1) + 
              theme_light() + 
              labs(fill="DNA", shape="Comm.", title = "Modern communities") +
              xlab(print(ax1)) + ylab(print(ax2)) + 
              guides(fill = guide_legend(override.aes=list(shape=21, size=3)), shape = guide_legend(override.aes=list(fill = "black", size=3)))
          } else if (length(grep("PCoA", ID))>0) {
            ## PCoA 
            p_ord <- ggplot(tmp, aes(x = get(ax1), y = get(ax2), fill = DNA, shape = clusters)) + 
              geom_point(color = "black", stroke = 0.1, size = 2) + scale_shape_manual(values = c(`comm A` = 21, `comm B` = 22, `comm C` = 23, `comm D` = 24, `comm E` = 25)) +  
              #scale_fill_brewer(palette = "Paired2") +
              xlab(paste0(ID, "1: ", get(paste0("PCOA_var_axis_adna_", gsub("_PCoA", "", ID)))[1], "%")) +
              ylab(paste0(ID, "2: ", get(paste0("PCOA_var_axis_adna_", gsub("_PCoA", "", ID)))[2], "%")) +
              theme_light() + 
              labs(fill="DNA", shape="Comm.", title = "ancient DNA") +
              guides(fill = guide_legend(override.aes=list(shape=21, size=3)), shape = guide_legend(override.aes=list(fill = "black", size=3)))
            ##
            p_ord_init <- ggplot(tmp_init, aes(x = get(ax1), y = get(ax2), shape = clusters)) + 
              geom_point(color = "black", fill = scales::hue_pal()(1), stroke = 0.1, size = 2) + scale_shape_manual(values = c(`comm A` = 21, `comm B` = 22, `comm C` = 23, `comm D` = 24, `comm E` = 25)) +  
              #scale_fill_brewer(palette = "Paired2") +
              xlab(paste0(ID, "1: ", get(paste0("PCOA_var_axis_init_", gsub("_PCoA", "", ID)))[1], "%")) +
              ylab(paste0(ID, "2: ", get(paste0("PCOA_var_axis_init_", gsub("_PCoA", "", ID)))[2], "%")) +
              theme_light() + 
              labs(fill="DNA", shape="Comm.", title = "Modern communities") +
              guides(fill = guide_legend(override.aes=list(shape=21, size=3)), shape = guide_legend(override.aes=list(fill = "black", size=3)))
          } else {
            p_ord <- ggplot(tmp, aes(x = get(ax1), y = get(ax2), fill = DNA, shape = clusters)) + 
              geom_point(color = "black", stroke = 0.1, size = 2) + scale_shape_manual(values = c(`comm A` = 21, `comm B` = 22, `comm C` = 23, `comm D` = 24, `comm E` = 25)) +  
              #scale_fill_brewer(palette = "Paired2") +
              xlab(print(ax1)) + ylab(print(ax2)) +
              theme_light() + 
              labs(fill="DNA", shape="Comm.", title = "ancient DNA") +
              guides(fill = guide_legend(override.aes=list(shape=21, size=3)), shape = guide_legend(override.aes=list(fill = "black", size=3)))
            p_ord_init <- ggplot(tmp_init, aes(x = get(ax1), y = get(ax2), shape = clusters)) + 
              geom_point(color = "black", fill = scales::hue_pal()(1), stroke = 0.1, size = 2) + scale_shape_manual(values = c(`comm A` = 21, `comm B` = 22, `comm C` = 23, `comm D` = 24, `comm E` = 25)) +  
              #scale_fill_brewer(palette = "Paired2") +
              xlab(print(ax1)) + ylab(print(ax2)) +
              theme_light() + 
              labs(fill="DNA", shape="Comm.", title = "Modern communities") +
              guides(fill = guide_legend(override.aes=list(shape=21, size=3)), shape = guide_legend(override.aes=list(fill = "black", size=3)))
          }
          
          ## distances within/between clusters
          met_dist_dist <- vegdist(tmp[,c(ax1, ax1)], method = "euc")
          #alld <- harrietr::melt_dist(as.matrix(met_dist_dist))
          alld <- data.frame(broom::tidy(met_dist_dist))
          p_dist_list <- list()
          vars <- c("clusters", "DNA", "fake.var")
          for (i in 1:length(vars)) {
            var <- vars[i]
            pairs <- data.frame(s1 = tmp[as.character(alld[,1]),var], 
                                s2 = tmp[as.character(alld[,2]),var], stringsAsFactors = F)
            intra <- which(pairs$s1 == pairs$s2)
            inter <- which(pairs$s1 != pairs$s2)
            titl <- c(paste0("Communities F-stat: ", round(adna_comm_Fstat[ID,paste0("run.",run)], 2)),
                      paste0("DNA states F-stat: ", round(adna_dna_Fstat[ID,paste0("run.",run)], 2)), "Fake variable")[i]
            alld$s1 <- pairs$s1
            alld$s2 <- pairs$s2
            alld$inter_intra <- NA
            alld$inter_intra[intra] <- 'Intra group'
            alld$inter_intra[inter] <- 'Inter group'
            p_dist_list[[i]] <- ggplot(alld, aes(x=distance, fill=inter_intra)) + 
              geom_density(alpha=0.6) + #xlim(c(0,1)) + 
              scale_fill_brewer(palette = "Set2") + 
              annotate("text", label = titl, x = Inf, y = Inf, hjust = 1.03, vjust = 1.2) + 
              annotate("text", label = "Intra group", colour = brewer.pal(5, "Set2")[2], x = Inf, y = Inf, hjust = 1.1, vjust = 3) + 
              annotate("text", label = "Inter group", colour = brewer.pal(5, "Set2")[1], x = Inf, y = Inf, hjust = 1.1, vjust = 5) + 
              theme_light() + theme(legend.position = "none") + 
              labs(fill = "Distances") + xlab("Euc. distances") + ylab("Density")
            #labs(fill = "Distances") + xlab(element_blank()) + ylab("Density")
          }
          
          ## KNN Classification scores
          ## df // scores for multi-class problems
          ## check here: https://medium.com/data-science-in-your-pocket/calculating-precision-recall-for-multi-class-classification-9055931ee229
          ## and here: https://www.evidentlyai.com/classification-metrics/multi-class-metrics
          ## Micro-metrics (averaged over samples)
          ## Macro-metrics (averaged over classes)
          
          ### KNN classification scores from ordination // Training on modern to predict on ancient.
          dat_knn <- data.frame(cbind(label = tmp$clusters, DNA = tmp$DNA, tmp[,grep(ID, colnames(tmp))]), stringsAsFactors = F)
          dat_knn_train <- dat_knn[dat_knn$DNA == "modern",c(1,3,4)]
          dat_knn_test <- dat_knn[dat_knn$DNA != "modern",c(1,3,4)]
          knnFit <- train(label ~ ., data = dat_knn_train, method = "knn", trControl = ctrl_knn, tuneLength = 3)
          dat_knn[dat_knn$DNA != "modern", "Predictions"] <- dat_knn_test$Predictions <- predict(knnFit, dat_knn_test)
          dat_knn[dat_knn$DNA == "modern", "Predictions"] <- dat_knn[dat_knn$DNA == "modern", "label"]
          dat_knn$Classification <- ifelse(dat_knn$Predictions == dat_knn$label, "Correct", "Wrong")
          dat_knn$Classification[dat_knn$DNA == "modern"] <- "Train"
          dat_knn$Classification <- factor(dat_knn$Classification, c("Train", "Correct", "Wrong"))
          
          # barplot proportion of correctly classified sample per DNA state
          p_class <- ggplot(dat_knn[dat_knn$DNA != "modern",c("DNA", "Classification")], aes(x = DNA, fill = Classification)) + 
            geom_bar(position = "fill") + scale_y_continuous(labels = scales::percent) + 
            labs(fill = "KNN transfer", y = element_blank()) + scale_fill_brewer(palette = "Dark2") + 
            xlab("DNA state") + ylab("Proportion")  + 
            theme_light()
          
          # predict probs 
          true_labs <- model.matrix(~ 0 + label, data= dat_knn_test) ## is there a better way?? 
          colnames(true_labs) <- paste0(levels(factor(dat_knn_test$label)), "_true") ## see test_data in multiROC package
          probs <- predict(knnFit, dat_knn_test, type = "prob")
          colnames(probs) <- paste0(colnames(probs), "_pred_knn")
          probs <- cbind(true_labs, probs)
          roc_test <- multi_roc(probs, force_diag=F)
          #roc_test$AUC 
          plot_roc_df <- plot_roc_data(roc_test)
          colnames(plot_roc_df)[grep("Group", colnames(plot_roc_df))] <- "ROC curves"
          plot_roc_df$size <- ifelse (plot_roc_df$`ROC curves` %in% c("Macro", "Micro"), 1, .3)
          p_roc <- ggplot(plot_roc_df, aes(x = 1-Specificity, y=Sensitivity)) +
            geom_path(aes(color = `ROC curves`), size=plot_roc_df$size) + scale_color_brewer(palette = "Paired") + 
            geom_segment(aes(x = 0, y = 0, xend = 1, yend = 1), colour='grey', linetype = 'dashed') + 
            #guides(color = guide_legend(override.aes=list(size=c(rep(.3,5), 1,1)))) + 
            annotate("text", label = "AUC values", x = 0.65, y = seq(0, .5, length.out=8)[8], hjust = 0, vjust = 0, size = 3) + 
            annotate("text", label = paste0("Comm A: ", round(roc_test$AUC$knn$`comm A`,3)), x = 0.65, y = seq(0, .5, length.out=8)[7], hjust = 0, vjust = 0, size = 2.5) + 
            annotate("text", label = paste0("Comm B: ", round(roc_test$AUC$knn$`comm B`,3)), x = 0.65, y = seq(0, .5, length.out=8)[6], hjust = 0, vjust = 0, size = 2.5) + 
            annotate("text", label = paste0("Comm C: ", round(roc_test$AUC$knn$`comm C`,3)), x = 0.65, y = seq(0, .5, length.out=8)[5], hjust = 0, vjust = 0, size = 2.5) + 
            annotate("text", label = paste0("Comm D: ", round(roc_test$AUC$knn$`comm D`,3)), x = 0.65, y = seq(0, .5, length.out=8)[4], hjust = 0, vjust = 0, size = 2.5) + 
            annotate("text", label = paste0("Comm E: ", round(roc_test$AUC$knn$`comm E`,3)), x = 0.65, y = seq(0, .5, length.out=8)[3], hjust = 0, vjust = 0, size = 2.5) + 
            annotate("text", label = paste0("Macro-avg: ", round(roc_test$AUC$knn$macro,3)), x = 0.65, y = seq(0, .5, length.out=8)[2], hjust = 0, vjust = 0, size = 2.5) + 
            annotate("text", label = paste0("Micro-avg: ", round(roc_test$AUC$knn$micro,3)), x = 0.65, y = seq(0, .5, length.out=8)[1], hjust = 0, vjust = 0, size = 2.5) + 
            xlab("False positive rate") + ylab("True positive rate") + 
            theme_light()
          
          
          #(p_ord | p_bet / p_dist_list[[1]] / p_dist_list[[2]] | p_roc) + plot_layout(guides = "collect", widths = c(1,.3, 1)) + plot_annotation(tag_levels = "A")
          
          # (p_ord / p_roc | p_bet / p_dist_list[[1]] / p_dist_list[[2]] / p_class) + plot_layout(guides = "collect", widths = c(1,.6)) + plot_annotation(title = ID, tag_levels = "A")
          # ggsave(paste0("04_summary_plot_", tab, "_cond", cond, "_run", run, "_",cpt,"_",ID, ".pdf"), width = 10, height = 10)
          # cpt <- cpt + 1
          # 
          (p_ord_init / p_ord | p_bet / p_dist_list[[1]] / p_dist_list[[2]] / p_class / p_roc) + plot_layout(guides = "collect", widths = c(1,.6)) + plot_annotation(tag_levels = "A")
          ggsave(paste0(path.exp, "04_summary_plot_", tab, "_cond", cond, "_run", run, "_",cpt,"_",ID, ".pdf"), width = 10, height = 10)
          cpt <- cpt + 1
          
        }
      }
      
      ######################################################################### //
      # 10. CV for initial conditions + aDNA // then transfer accuracy (aDNA only) based on normalized asv tables, RF ####
      
      cpt <- 1
      for (norm in norms) {
        if (tab == "init") {
          ## CV on ASV matrices for initial conditions scores
          if (norm != "raw") dat_cv <- data.frame(get(paste0("asv_init_", cond, "run",run, norm)))
          if (norm == "raw") dat_cv <- data.frame(asv_init)
          ncls <- ncol(dat_cv)
          dat_cv$label <- met$clusters
          ## RF
          grid_rf <- expand.grid(mtry= c(floor(ncls / 12), floor(ncls / 6), floor(ncls / 3), floor(ncls / 2) ))
          rfFit <- train(label ~ ., data = dat_cv, method = "rf", trControl = ctrl_rf, tuneGrid = grid_rf)
          ## collecting CV accuracy
          accuracy_rf_cv_init[norm,paste0("run.", run)] <- rfFit$results[rownames(rfFit$bestTune),"Accuracy"]
          ## KNN
          knnFit <- train(label ~ ., data = dat_cv, method = "knn", trControl = ctrl_knn, tuneLength = 3)
          ## collecting CV accuracy
          accuracy_knn_cv_init[norm,paste0("run.", run)] <- rfFit$results[rownames(knnFit$bestTune),"Accuracy"]
          
          message(paste0(tab, ": ", cpt, "/", length(norms), " - ", norm))
          cpt <- cpt + 1
        } else { ## tab == "adna
          if (norm != "raw") dat_ml <- data.frame(get(paste0("asv_adna_", cond, "run",run, norm)))
          if (norm == "raw") dat_ml <- data.frame(asv_adna)
          dat_counts <- dat_ml ## just counts
          dat_ml$label <- met$clusters ## adding the labels
          dat_ml$DNA <- met$DNA
          dat_cv <- dat_ml[,1:(ncol(dat_ml)-1)]
          ### RF Cross validation first
          grid_rf <- expand.grid(mtry= c(floor(ncol(dat_counts) / 12), floor(ncol(dat_counts) / 6), floor(ncol(dat_counts) / 3), floor(ncol(dat_counts) / 2) ))
          rfFit <- train(label ~ ., data = dat_cv, method = "rf", trControl = ctrl_rf, tuneGrid = grid_rf)
          ## collecting CV accuracy
          accuracy_rf_cv_adna[norm,paste0("run.", run)] <- rfFit$results[rownames(rfFit$bestTune),"Accuracy"]
          ## KNN cross validation
          knnFit <- train(label ~ ., data = dat_cv, method = "knn", trControl = ctrl_knn, tuneLength = 3)
          ## collecting CV accuracy
          accuracy_knn_cv_adna[norm,paste0("run.", run)] <- rfFit$results[rownames(knnFit$bestTune),"Accuracy"]
          
          ## RF transfer (classification) scores using asv tables // Training on modern to predict on ancient.
          dat_train <- dat_ml[dat_ml$DNA == "modern",c(1:(ncol(dat_ml)-1))]
          dat_test  <- dat_ml[dat_ml$DNA != "modern",c(1:(ncol(dat_ml)-1))]
          rfFit <- train(label ~ ., data = dat_train, method = "rf", trControl = ctrl_rf, tuneGrid = grid_rf)
          dat_ml[dat_ml$DNA != "modern", "Predictions"] <- dat_test$Predictions <- predict(rfFit, dat_test)
          dat_ml[dat_ml$DNA == "modern", "Predictions"] <- dat_ml[dat_ml$DNA == "modern", "label"]
          dat_ml$Classification <- ifelse(dat_ml$Predictions == dat_ml$label, "Correct", "Wrong")
          dat_ml$Classification[dat_ml$DNA == "modern"] <- "Train"
          dat_ml$Classification <- factor(dat_ml$Classification, c("Train", "Correct", "Wrong"))
          
          ## Confusion matrix to compare with ordinations
          dat_acc <- dat_ml[dat_ml$DNA != "modern",c("label", "DNA", "Predictions", "Classification")]
          dat_acc$label <- factor(dat_acc$label, unique(met$clusters))
          dat_acc$Predictions <- factor(dat_acc$Predictions, unique(met$clusters))
          ## accuracy on all aDNA samples
          mat <- caret::confusionMatrix(data = dat_acc$Predictions, reference = dat_acc$label, mode = "everything")
          accuracy_rf_asv[norm,paste0("run.", run)] <- mat$overall[1]
          ## accuracy on Ancient 1 samples
          mat <- caret::confusionMatrix(data = dat_acc[dat_acc$DNA == "ancient 1", "Predictions"], reference = dat_acc[dat_acc$DNA == "ancient 1", "label"], mode = "everything")
          accuracy_rf_asv_a1[norm,paste0("run.", run)] <- mat$overall[1]
          ## accuracy on Ancient 2 samples
          mat <- caret::confusionMatrix(data = dat_acc[dat_acc$DNA == "ancient 2", "Predictions"], reference = dat_acc[dat_acc$DNA == "ancient 2", "label"], mode = "everything")
          accuracy_rf_asv_a2[norm,paste0("run.", run)] <- mat$overall[1]
          ## accuracy on Ancient 3 samples
          mat <- caret::confusionMatrix(data = dat_acc[dat_acc$DNA == "ancient 3", "Predictions"], reference = dat_acc[dat_acc$DNA == "ancient 3", "label"], mode = "everything")
          accuracy_rf_asv_a3[norm,paste0("run.", run)] <- mat$overall[1]
          
          # barplot proportion of correctly classified sample per DNA state
          p_class_rf <- ggplot(dat_ml[dat_ml$DNA != "modern",c("DNA", "Classification")], aes(x = DNA, fill = Classification)) + 
            geom_bar(position = "fill") + scale_y_continuous(labels = scales::percent) + 
            labs(fill = "Transfer", y = "RF transfer accuracy") + scale_fill_brewer(palette = "Dark2") + 
            theme_light()
          
          # predict probs 
          true_labs <- model.matrix(~ 0 + label, data= dat_test) ## is there a better way?? 
          colnames(true_labs) <- paste0(levels(factor(dat_test$label)), "_true") ## see test_data in multiROC package
          probs <- predict(rfFit, dat_test, type = "prob")
          colnames(probs) <- paste0(colnames(probs), "_pred_rf")
          probs <- cbind(true_labs, probs)
          roc_test <- multi_roc(probs, force_diag=F)
          #roc_test$AUC 
          plot_roc_df <- plot_roc_data(roc_test)
          colnames(plot_roc_df)[grep("Group", colnames(plot_roc_df))] <- "ROC curves"
          plot_roc_df$size <- ifelse (plot_roc_df$`ROC curves` %in% c("Macro", "Micro"), 1, .3)
          p_roc_rf <- ggplot(plot_roc_df, aes(x = 1-Specificity, y=Sensitivity)) +
            geom_path(aes(color = `ROC curves`), size=plot_roc_df$size) + scale_color_brewer(palette = "Paired") + 
            geom_segment(aes(x = 0, y = 0, xend = 1, yend = 1), colour='grey', linetype = 'dashed') + 
            #guides(color = guide_legend(override.aes=list(size=c(rep(.3,5), 1,1)))) + 
            annotate("text", label = "AUC values", x = 0.60, y = seq(0, .5, length.out=8)[8], hjust = 0, vjust = 0, size = 3.5) + 
            annotate("text", label = paste0("Comm A: ", round(roc_test$AUC$rf$`comm A`,3)), x = 0.60, y = seq(0, .5, length.out=8)[7], hjust = 0, vjust = 0, size = 3) + 
            annotate("text", label = paste0("Comm B: ", round(roc_test$AUC$rf$`comm B`,3)), x = 0.60, y = seq(0, .5, length.out=8)[6], hjust = 0, vjust = 0, size = 3) + 
            annotate("text", label = paste0("Comm C: ", round(roc_test$AUC$rf$`comm C`,3)), x = 0.60, y = seq(0, .5, length.out=8)[5], hjust = 0, vjust = 0, size = 3) + 
            annotate("text", label = paste0("Comm D: ", round(roc_test$AUC$rf$`comm D`,3)), x = 0.60, y = seq(0, .5, length.out=8)[4], hjust = 0, vjust = 0, size = 3) + 
            annotate("text", label = paste0("Comm E: ", round(roc_test$AUC$rf$`comm E`,3)), x = 0.60, y = seq(0, .5, length.out=8)[3], hjust = 0, vjust = 0, size = 3) + 
            annotate("text", label = paste0("Macro-avg: ", round(roc_test$AUC$rf$macro,3)), x = 0.60, y = seq(0, .5, length.out=8)[2], hjust = 0, vjust = 0, size = 3) + 
            annotate("text", label = paste0("Micro-avg: ", round(roc_test$AUC$rf$micro,3)), x = 0.60, y = seq(0, .5, length.out=8)[1], hjust = 0, vjust = 0, size = 3) + 
            xlab("False positive rate") + ylab("True positive rate") + 
            theme_light()
          
          ## and keeping scores 
          score_rf_micro[norm, paste0("run.", run)] <- roc_test$AUC$rf$micro
          score_rf_macro[norm, paste0("run.", run)] <- roc_test$AUC$rf$macro
          
          
          ## KNN transfer
          if (norm != "raw") dat_ml <- data.frame(get(paste0("asv_adna_", cond, "run",run, norm)))
          if (norm == "raw") dat_ml <- data.frame(asv_adna)
          dat_ml$label <- met$clusters ## adding the labels
          dat_ml$DNA <- met$DNA
          dat_train <- dat_ml[dat_ml$DNA == "modern",c(1:(ncol(dat_ml)-1))]
          dat_test  <- dat_ml[dat_ml$DNA != "modern",c(1:(ncol(dat_ml)-1))]
          knnFit <- train(label ~ ., data = dat_train, method = "knn", trControl = ctrl_knn, tuneLength = 3)
          
          dat_ml[dat_ml$DNA != "modern", "Predictions"] <- dat_test$Predictions <- predict(knnFit, dat_test)
          dat_ml[dat_ml$DNA == "modern", "Predictions"] <- dat_ml[dat_ml$DNA == "modern", "label"]
          dat_ml$Classification <- ifelse(dat_ml$Predictions == dat_ml$label, "Correct", "Wrong")
          dat_ml$Classification[dat_ml$DNA == "modern"] <- "Train"
          dat_ml$Classification <- factor(dat_ml$Classification, c("Train", "Correct", "Wrong"))
          
          ## Confusion matrix to compare with ordinations
          dat_acc <- dat_ml[dat_ml$DNA != "modern",c("label", "DNA", "Predictions", "Classification")]
          dat_acc$label <- factor(dat_acc$label, unique(met$clusters))
          dat_acc$Predictions <- factor(dat_acc$Predictions, unique(met$clusters))
          ## accuracy on all aDNA samples
          mat <- caret::confusionMatrix(data = dat_acc$Predictions, reference = dat_acc$label, mode = "everything")
          accuracy_knn_asv[norm,paste0("run.", run)] <- mat$overall[1]
          ## accuracy on Ancient 1 samples
          mat <- caret::confusionMatrix(data = dat_acc[dat_acc$DNA == "ancient 1", "Predictions"], reference = dat_acc[dat_acc$DNA == "ancient 1", "label"], mode = "everything")
          accuracy_knn_asv_a1[norm,paste0("run.", run)] <- mat$overall[1]
          ## accuracy on Ancient 2 samples
          mat <- caret::confusionMatrix(data = dat_acc[dat_acc$DNA == "ancient 2", "Predictions"], reference = dat_acc[dat_acc$DNA == "ancient 2", "label"], mode = "everything")
          accuracy_knn_asv_a2[norm,paste0("run.", run)] <- mat$overall[1]
          ## accuracy on Ancient 3 samples
          mat <- caret::confusionMatrix(data = dat_acc[dat_acc$DNA == "ancient 3", "Predictions"], reference = dat_acc[dat_acc$DNA == "ancient 3", "label"], mode = "everything")
          accuracy_knn_asv_a3[norm,paste0("run.", run)] <- mat$overall[1]
          
          # barplot proportion of correctly classified sample per DNA state
          p_class_knn <- ggplot(dat_ml[dat_ml$DNA != "modern",c("DNA", "Classification")], aes(x = DNA, fill = Classification)) + 
            geom_bar(position = "fill") + scale_y_continuous(labels = scales::percent) + 
            labs(fill = "Transfer", y = "KNN transfer accuracy") + scale_fill_brewer(palette = "Dark2") + 
            theme_light()
          
          # predict probs 
          true_labs <- model.matrix(~ 0 + label, data= dat_test) ## is there a better way?? 
          colnames(true_labs) <- paste0(levels(factor(dat_test$label)), "_true") ## see test_data in multiROC package
          probs <- predict(knnFit, dat_test, type = "prob")
          colnames(probs) <- paste0(colnames(probs), "_pred_rf")
          probs <- cbind(true_labs, probs)
          roc_test <- multi_roc(probs, force_diag=F)
          #roc_test$AUC 
          plot_roc_df <- plot_roc_data(roc_test)
          colnames(plot_roc_df)[grep("Group", colnames(plot_roc_df))] <- "ROC curves"
          plot_roc_df$size <- ifelse (plot_roc_df$`ROC curves` %in% c("Macro", "Micro"), 1, .3)
          p_roc_knn <- ggplot(plot_roc_df, aes(x = 1-Specificity, y=Sensitivity)) +
            geom_path(aes(color = `ROC curves`), size=plot_roc_df$size) + scale_color_brewer(palette = "Paired") + 
            geom_segment(aes(x = 0, y = 0, xend = 1, yend = 1), colour='grey', linetype = 'dashed') + 
            #guides(color = guide_legend(override.aes=list(size=c(rep(.3,5), 1,1)))) + 
            annotate("text", label = "AUC values", x = 0.60, y = seq(0, .5, length.out=8)[8], hjust = 0, vjust = 0, size = 3.5) + 
            annotate("text", label = paste0("Comm A: ", round(roc_test$AUC$rf$`comm A`,3)), x = 0.60, y = seq(0, .5, length.out=8)[7], hjust = 0, vjust = 0, size = 3) + 
            annotate("text", label = paste0("Comm B: ", round(roc_test$AUC$rf$`comm B`,3)), x = 0.60, y = seq(0, .5, length.out=8)[6], hjust = 0, vjust = 0, size = 3) + 
            annotate("text", label = paste0("Comm C: ", round(roc_test$AUC$rf$`comm C`,3)), x = 0.60, y = seq(0, .5, length.out=8)[5], hjust = 0, vjust = 0, size = 3) + 
            annotate("text", label = paste0("Comm D: ", round(roc_test$AUC$rf$`comm D`,3)), x = 0.60, y = seq(0, .5, length.out=8)[4], hjust = 0, vjust = 0, size = 3) + 
            annotate("text", label = paste0("Comm E: ", round(roc_test$AUC$rf$`comm E`,3)), x = 0.60, y = seq(0, .5, length.out=8)[3], hjust = 0, vjust = 0, size = 3) + 
            annotate("text", label = paste0("Macro-avg: ", round(roc_test$AUC$rf$macro,3)), x = 0.60, y = seq(0, .5, length.out=8)[2], hjust = 0, vjust = 0, size = 3) + 
            annotate("text", label = paste0("Micro-avg: ", round(roc_test$AUC$rf$micro,3)), x = 0.60, y = seq(0, .5, length.out=8)[1], hjust = 0, vjust = 0, size = 3) + 
            xlab("False positive rate") + ylab("True positive rate") + 
            theme_light()
          
          ## and keeping scores 
          score_knn_micro[norm, paste0("run.", run)] <- roc_test$AUC$rf$micro
          score_knn_macro[norm, paste0("run.", run)] <- roc_test$AUC$rf$macro
          
          ## plotting both RF and KNN
          ((p_class_rf + p_roc_rf) / (p_class_knn + p_roc_knn)) + plot_layout(guides = 'collect') +
            plot_annotation(title = paste0("Transfer based on ASV matrices (", norm,")"), tag_levels = "A")
          
          ggsave(paste0(path.exp, "05_RF_KNN_based_classif_", norm, "_cond", cond, "_run", run, ".pdf"), width = 8, height = 6)
          
          message(paste0(tab, ": ", cpt, "/", length(norms), " - ", norm))
          cpt <- cpt + 1
        }
      }
      ## export 
      saveRDS(score_rf_micro, paste0("cluster_score_rf_micro_", tab, "_cond",cond,".rds"))
      saveRDS(score_rf_macro, paste0("cluster_score_rf_macro_", tab, "_cond",cond,".rds"))
      saveRDS(accuracy_rf_cv_adna, paste0("cluster_accuracy_rf_cv_adna_cond",cond,".rds"))
      saveRDS(accuracy_rf_cv_init, paste0("cluster_accuracy_rf_cv_init_cond",cond,".rds"))
      saveRDS(accuracy_rf_asv, paste0("cluster_accuracy_rf_asv_", tab, "_cond",cond,".rds"))
      saveRDS(accuracy_rf_asv_a1, paste0("cluster_accuracy_rf_asv_a1_", tab, "_cond",cond,".rds"))
      saveRDS(accuracy_rf_asv_a2, paste0("cluster_accuracy_rf_asv_a2_", tab, "_cond",cond,".rds"))
      saveRDS(accuracy_rf_asv_a3, paste0("cluster_accuracy_rf_asv_a3_", tab, "_cond",cond,".rds")) 
      ## knn
      saveRDS(score_knn_micro, paste0("cluster_score_knn_micro_", tab, "_cond",cond,".rds"))
      saveRDS(score_knn_macro, paste0("cluster_score_knn_macro_", tab, "_cond",cond,".rds"))
      saveRDS(accuracy_knn_cv_adna, paste0("cluster_accuracy_knn_cv_adna_cond",cond,".rds"))
      saveRDS(accuracy_knn_cv_init, paste0("cluster_accuracy_knn_cv_init_cond",cond,".rds"))
      saveRDS(accuracy_knn_asv, paste0("cluster_accuracy_knn_asv_", tab, "_cond",cond,".rds"))
      saveRDS(accuracy_knn_asv_a1, paste0("cluster_accuracy_knn_asv_a1_", tab, "_cond",cond,".rds"))
      saveRDS(accuracy_knn_asv_a2, paste0("cluster_accuracy_knn_asv_a2_", tab, "_cond",cond,".rds"))
      saveRDS(accuracy_knn_asv_a3, paste0("cluster_accuracy_knn_asv_a3_", tab, "_cond",cond,".rds")) 
      
      
    } ## end of loop init or adna
  }
}

## see other script, plotting scores.




