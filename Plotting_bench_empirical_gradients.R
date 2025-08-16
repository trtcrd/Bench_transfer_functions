######################################################################### //
# Collecting scores on empirical datasets is done. Now plotting  ####

## Gradient 

setwd("~/Desktop/ComSim_datasets/")
path <- paste0(getwd(), "/real_data_gradient/")

## variables
CORES <- 4

suppressMessages({
  library(ggplot2)
  library(ggpubr)
  library(ggpmisc)
  library(ggbump)
  library(dplyr) ## needed for ggbump
  library(patchwork)
  library(ranger)
  library(caret)
  library(doMC)
  registerDoMC(cores = CORES)
})



### Datasets and their variables
datasets  <- c("TREN", "TARA", "FISH", "DIAT","PYR", "Mandala", "Lauber", "Flegontova", "Neilson", "Rousk")
variables <- c("depth", "Latitude", "AMBI", "DI.CH", "AltNumeric", "AMBI", "ph", "depth", "averagesoiltemperature","ph") ## 

### create directory for plots
path.exp <- file.path(path, paste0("_plots_real_gradients"))
if(!dir.exists(path.exp)) dir.create(path.exp)
path.exp <- paste0(path.exp, "/")

######################################################################### //
## 1. modern DNA scores  ####

# --> ASV tables (norm x betadiv)
## permanova
# get the first one:
tmp <- readRDS(paste0(path, "realData_", datasets[1], "/gradient_distMat_scores/gradient_init_distMat_gradient_scores_cond", datasets[1], "_run1.rds"))
## prep the df
init.grad.norm_bet_Fstat <- data.frame(array(NA, c(nrow(tmp), length(datasets)+1)))
rownames(init.grad.norm_bet_Fstat) <- rownames(tmp)
colnames(init.grad.norm_bet_Fstat) <- c("IDs", datasets)
init.grad.norm_bet_Fstat[,"IDs"] <- rownames(tmp)
init.grad.norm_bet_Fstat[,datasets[1]] <- tmp$Adonis_F
# collect F stat for the other run
for (i in 2:length(datasets)) {
  tmp <- readRDS(paste0(path, "realData_", datasets[i], "/gradient_distMat_scores/gradient_init_distMat_gradient_scores_cond", datasets[i], "_run1.rds"))
  init.grad.norm_bet_Fstat[rownames(tmp),datasets[i]] <- tmp$Adonis_F
}

## RF cross validation
init.grad.asv.RFcv <- readRDS(paste0(path, "gradient_rmse_rf_asv_cv_init.rds"))
## KNN cross validation
init.grad.asv.KNNcv <- readRDS(paste0(path, "gradient_rmse_knn_asv_cv_init.rds"))


# --> ordinations  (norm x betadiv x ordinations)
## permanova on euclidean distances on the ordination
init.grad.ord.Fstat <- readRDS(paste0(path, "gradient_init_grad_Fstat.rds"))
init.grad.ord.R2    <- readRDS(paste0(path, "gradient_init_grad_R2.rds"))


## knn cross validation 
init.grad.ord.KNNcv <- readRDS(paste0(path, "gradient_grad_KNNinitRMSE.rds"))
## RF cross validation 
init.grad.ord.RFcv <- readRDS(paste0(path, "gradient_grad_RFinitRMSE.rds"))


######################################################################### //
## 2. ancient DNA scores  ####

# --> ASV tables (norm x betadiv) /// comm and DNA state (see below)
# get the first one:
tmp <- readRDS(paste0(path, "realData_", datasets[i], "/gradient_distMat_scores/gradient_adna_distMat_gradient_scores_cond", datasets[i], "_run1.rds"))
## prep the df
adna.grad.norm_bet_Fstat <- data.frame(array(NA, c(nrow(tmp), length(datasets)+1)))
rownames(adna.grad.norm_bet_Fstat) <- rownames(tmp)
colnames(adna.grad.norm_bet_Fstat) <- c("IDs", datasets)
adna.grad.norm_bet_Fstat[,"IDs"] <- rownames(tmp)
adna.grad.norm_bet_Fstat[,datasets[1]] <- tmp$Adonis_F
# collect F stat fpr the other run
for (i in 2:length(datasets)) {
  tmp <- readRDS(paste0(path, "realData_", datasets[i], "/gradient_distMat_scores/gradient_adna_distMat_gradient_scores_cond", datasets[i], "_run1.rds"))
  adna.grad.norm_bet_Fstat[rownames(tmp),datasets[i]] <- tmp$Adonis_F
}
# --> ASV tables (norm x betadiv) /// DNA
# get the first one:
tmp <- readRDS(paste0(path, "realData_", datasets[i], "/gradient_distMat_scores/gradient_adna_distMat_DNA_scores_cond", datasets[i], "_run1.rds"))
## prep the df for Betdisp F stat (difference in betadisp as function of DNA state)
adna.dna.norm_bet_betadisp.Fstat <- data.frame(array(NA, c(nrow(tmp), length(datasets)+1)))
rownames(adna.dna.norm_bet_betadisp.Fstat) <- rownames(tmp)
colnames(adna.dna.norm_bet_betadisp.Fstat) <- c("IDs", datasets)
adna.dna.norm_bet_betadisp.Fstat[,"IDs"] <- rownames(tmp)
adna.dna.norm_bet_betadisp.Fstat[,datasets[1]] <- tmp$BetaDisp_F
## and Adonis F on comm separation
adna.dna.norm_bet_Fstat <- data.frame(array(NA, c(nrow(tmp), length(datasets)+1)))
rownames(adna.dna.norm_bet_Fstat) <- rownames(tmp)
colnames(adna.dna.norm_bet_Fstat) <- c("IDs", datasets)
adna.dna.norm_bet_Fstat[,"IDs"] <- rownames(tmp)
adna.dna.norm_bet_Fstat[,datasets[1]] <- tmp$Adonis_F
# collect F stat fpr the other run
for (i in 2:length(datasets)) {
  tmp <- readRDS(paste0(path, "realData_", datasets[i], "/gradient_distMat_scores/gradient_adna_distMat_DNA_scores_cond", datasets[i], "_run1.rds"))
  adna.dna.norm_bet_Fstat[rownames(tmp),datasets[i]] <- tmp$Adonis_F
  adna.dna.norm_bet_betadisp.Fstat[rownames(tmp),datasets[i]] <- tmp$BetaDisp_F
}
### compute the loss of cluster separation due to ancient DNA signal (what % of F-stat do we loose? or how sensitive is the combination of methods?)
diff.grad.norm_bet_Fstat <- adna.grad.norm_bet_Fstat
diff.grad.norm_bet_Fstat[,2:length(datasets)+1] <- ((init.grad.norm_bet_Fstat[,2:length(datasets)+1] - diff.grad.norm_bet_Fstat[,2:length(datasets)+1]) / init.grad.norm_bet_Fstat[,2:length(datasets)+1]) * 100

### signal to noise ratio comF$value / (1 + dnaF$value)
signal.noise.norm_bet_Fstat <- adna.grad.norm_bet_Fstat
signal.noise.norm_bet_Fstat[,2:length(datasets)+1] <- signal.noise.norm_bet_Fstat[,2:length(datasets)+1] / (adna.dna.norm_bet_Fstat[,2:length(datasets)+1])

#################################################################  //
# --> ordinations  (norm x betadiv x ordinations)
## permanova comm + DNA
adna.grad.ord.Fstat <- readRDS(paste0(path, "gradient_adna_grad_Fstat.rds"))
adna.grad.ord.R2    <- readRDS(paste0(path, "gradient_adna_grad_R2.rds"))
adna.dna.ord.Fstat <- readRDS(paste0(path, "gradient_adna_dna_Fstat.rds"))
adna.dna.ord.R2    <- readRDS(paste0(path, "gradient_adna_dna_R2.rds"))
## betadipersion 
adna.dna.ord.betF      <- readRDS(paste0(path, "gradient_adna_dna_betF.rds"))
#adna.dnaXcomm.ord.betF <- readRDS(paste0(path, "gradient_adna_dnaXgrad_betF_cond",cond,".rds"))
# correlation betadisp ~ normRich 
cor.bet.ord.rich <- readRDS(paste0(path, "gradient_adna_corr_bet_gradXrich.rds"))


#################################################################  //
# KNN + RF // aDNA cv scores 

# --> ASV tables (norm)
adna.grad.asv.knn.cv <- readRDS(paste0(path, "gradient_rmse_knn_asv_cv_adna.rds"))
adna.grad.asv.rf.cv  <- readRDS(paste0(path, "gradient_rmse_rf_asv_cv_adna.rds"))

## knn + rf transfer scores
adna.knn.asv.preds    <- readRDS(paste0(path, "gradient_rmse_knn_asv_adna.rds"))
adna.knn.asv.preds.a1 <- readRDS(paste0(path, "gradient_rmse_knn_asv_a1_adna.rds"))
adna.knn.asv.preds.a2 <- readRDS(paste0(path, "gradient_rmse_knn_asv_a2_adna.rds"))
adna.knn.asv.preds.a3 <- readRDS(paste0(path, "gradient_rmse_knn_asv_a3_adna.rds"))
#
adna.rf.asv.preds    <- readRDS(paste0(path, "gradient_rmse_rf_asv_adna.rds"))
adna.rf.asv.preds.a1 <- readRDS(paste0(path, "gradient_rmse_rf_asv_a1_adna.rds"))
adna.rf.asv.preds.a2 <- readRDS(paste0(path, "gradient_rmse_rf_asv_a2_adna.rds"))
adna.rf.asv.preds.a3 <- readRDS(paste0(path, "gradient_rmse_rf_asv_a3_adna.rds"))

# # KNN + RF micro-average // did only the ASV based transfer, not for ordinations
# adna.knn.micro.avg <- readRDS(paste0(path, "gradient_score_rf_micro_adna_cond",cond,".rds"))
# adna.rf.micro.avg  <- readRDS(paste0(path, "gradient_score_knn_micro_adna_cond",cond,".rds"))
# # KNN + RF macro-average
# adna.knn.macro.avg <- readRDS(paste0(path, "gradient_score_rf_macro_adna_cond",cond,".rds"))
# adna.rf.macro.avg  <- readRDS(paste0(path, "gradient_score_knn_macro_adna_cond",cond,".rds"))


# --> ordinations  (norm x betadiv x ordinations)
# knn + rf cv scores 
adna.grad.ord.knn.cv <- readRDS(paste0(path, "gradient_grad_KNNadnaRMSE.rds"))
adna.grad.ord.rf.cv  <- readRDS(paste0(path, "gradient_grad_RFadnaRMSE.rds"))

# knn predictions (all and then for each aDNA effect size)
adna.knn.ord.preds <- readRDS(paste0(path, "gradient_grad_KNNpreds_RMSE.rds"))
adna.knn.ord.preds.a1    <- readRDS(paste0(path, "gradient_grad_KNNpreds_RMSE_a1.rds"))
adna.knn.ord.preds.a2    <- readRDS(paste0(path, "gradient_grad_KNNpreds_RMSE_a2.rds"))
adna.knn.ord.preds.a3    <- readRDS(paste0(path, "gradient_grad_KNNpreds_RMSE_a3.rds"))

# RF predictions (all and then for each aDNA effect size)
adna.rf.ord.preds <- readRDS(paste0(path, "gradient_grad_RFpreds_RMSE.rds"))
adna.rf.ord.preds.a1    <- readRDS(paste0(path, "gradient_grad_RFpreds_RMSE_a1.rds"))
adna.rf.ord.preds.a2    <- readRDS(paste0(path, "gradient_grad_RFpreds_RMSE_a2.rds"))
adna.rf.ord.preds.a3    <- readRDS(paste0(path, "gradient_grad_RFpreds_RMSE_a3.rds"))



######################################################################### //
## 3. logs params  ####

gradient.params <- readRDS(paste0(path, "dataset_specs_PYR.rds"))


######################################################################### //
## 4. Data wrangling  ####

# --> ASV tables (norm x betadiv)
# Init
comF.norm_bet.init <- reshape::melt(init.grad.norm_bet_Fstat)
comF.norm_bet.init <- subset(comF.norm_bet.init, !is.na(comF.norm_bet.init$value))
comF.norm_bet.init$Metric <- "Comm. separation (F-stat)\nfor modern DNA"
comF.norm_bet.init$DNA <- "modern"
comF.norm_bet.init$What <- "Betadiversity"

### Init // asv tables (norm) KNN and RF-based supervised classification (CV) 

## RF cross validation
init.grad.asv.RFcv_melt <- reshape::melt(data.frame(init.grad.asv.RFcv, IDs = rownames(init.grad.asv.RFcv)))
init.grad.asv.RFcv_melt <- subset(init.grad.asv.RFcv_melt, !is.na(init.grad.asv.RFcv_melt$value))
init.grad.asv.RFcv_melt$Metric <- "ASV-based RF CV score\nfor modern DNA"
init.grad.asv.RFcv_melt$DNA <- "modern"
init.grad.asv.RFcv_melt$What <- "CV score"

## KNN cross validation
init.grad.asv.KNNcv_melt <- reshape::melt(data.frame(init.grad.asv.KNNcv, IDs = rownames(init.grad.asv.KNNcv)))
init.grad.asv.KNNcv_melt <- subset(init.grad.asv.KNNcv_melt, !is.na(init.grad.asv.KNNcv_melt$value))
init.grad.asv.KNNcv_melt$Metric <- "ASV-based KNN CV score\nfor modern DNA"
init.grad.asv.KNNcv_melt$DNA <- "modern"
init.grad.asv.KNNcv_melt$What <- "CV score"

#### aDNA
comF.norm_bet.adna <- reshape::melt(adna.grad.norm_bet_Fstat)
comF.norm_bet.adna <- subset(comF.norm_bet.adna, !is.na(comF.norm_bet.adna$value))
comF.norm_bet.adna$Metric <- "Comm. separation (F-stat)\nfor ancient DNA"
comF.norm_bet.adna$DNA <- "ancient"
comF.norm_bet.adna$What <- "Betadiversity"

dnaF.norm_bet.adna <- reshape::melt(adna.dna.norm_bet_Fstat)
dnaF.norm_bet.adna <- subset(dnaF.norm_bet.adna, !is.na(dnaF.norm_bet.adna$value))
dnaF.norm_bet.adna$Metric <- "DNA states separation (F-stat)\nfor ancient DNA"
dnaF.norm_bet.adna$DNA <- "ancient"
dnaF.norm_bet.adna$What <- "Betadiversity"

betF.norm_bet.adna <- reshape::melt(adna.dna.norm_bet_betadisp.Fstat)
betF.norm_bet.adna <- subset(betF.norm_bet.adna, !is.na(betF.norm_bet.adna$value))
betF.norm_bet.adna$Metric <- "Diff. DNA Betadispersion (F-stat)\nfor ancient DNA"
betF.norm_bet.adna$DNA <- "ancient"
betF.norm_bet.adna$What <- "Betadiversity"

loss.grad.norm_bet_Fstat <- reshape::melt(diff.grad.norm_bet_Fstat)
loss.grad.norm_bet_Fstat <- subset(loss.grad.norm_bet_Fstat, !is.na(loss.grad.norm_bet_Fstat$value))
loss.grad.norm_bet_Fstat$Metric <- "Loss in comm. separation\n(% of F-stat)"
loss.grad.norm_bet_Fstat$DNA <- NA
loss.grad.norm_bet_Fstat$What <- "Betadiversity"

signal.noise.norm_bet <- reshape::melt(signal.noise.norm_bet_Fstat)
signal.noise.norm_bet <- subset(signal.noise.norm_bet, !is.na(signal.noise.norm_bet$value))
signal.noise.norm_bet$Metric <- "Comm. signal to DNA noise ratio"
signal.noise.norm_bet$DNA <- NA
signal.noise.norm_bet$What <- "Betadiversity"

### aDNA // asv tables (norm) KNN and RF-based supervised classification (CV) and transfer accuracy based on ASV matrices
## CV knn
adna.grad.asv.knn.cv_melt <- reshape::melt(data.frame(adna.grad.asv.knn.cv, IDs = rownames(adna.grad.asv.knn.cv)))
adna.grad.asv.knn.cv_melt <- subset(adna.grad.asv.knn.cv_melt, !is.na(adna.grad.asv.knn.cv_melt$value))
adna.grad.asv.knn.cv_melt$Metric <- "ASV-based KNN CV score\nfor ancient DNA"
adna.grad.asv.knn.cv_melt$DNA    <- "ancient"
adna.grad.asv.knn.cv_melt$What   <- "CV score"

## CV rf
adna.grad.asv.rf.cv_melt <- reshape::melt(data.frame(adna.grad.asv.rf.cv, IDs = rownames(adna.grad.asv.rf.cv)))
adna.grad.asv.rf.cv_melt <- subset(adna.grad.asv.rf.cv_melt, !is.na(adna.grad.asv.rf.cv_melt$value))
adna.grad.asv.rf.cv_melt$Metric <- "ASV-based RF CV score\nfor ancient DNA"
adna.grad.asv.rf.cv_melt$DNA    <- "ancient"
adna.grad.asv.rf.cv_melt$What   <- "CV score"

## loss of accuracy
## KNN cv accuracy aDNA / modern (what % of accuracy do we loose? or how sensitive is the combination of methods?)
loss.grad.asv.KNNcv <- data.frame(adna.grad.asv.knn.cv, IDs = rownames(adna.grad.asv.knn.cv))
#loss.grad.asv.KNNcv[,grep("run", colnames(loss.grad.asv.KNNcv))] <- (init.grad.asv.KNNcv[,grep("run", colnames(init.grad.asv.KNNcv))] - adna.grad.asv.knn.cv[,grep("run", colnames(adna.grad.asv.knn.cv))]) / init.grad.asv.KNNcv[,grep("run", colnames(init.grad.asv.KNNcv))]
# not % anymore, just plain difference (+ or -, - being unlikely...)
loss.grad.asv.KNNcv[,grep("run", colnames(loss.grad.asv.KNNcv))] <- (init.grad.asv.KNNcv[,grep("run", colnames(init.grad.asv.KNNcv))] - adna.grad.asv.knn.cv[,grep("run", colnames(adna.grad.asv.knn.cv))]) * -1 

loss.grad.asv.KNNcv <- reshape::melt(loss.grad.asv.KNNcv)
loss.grad.asv.KNNcv <- subset(loss.grad.asv.KNNcv, !is.na(loss.grad.asv.KNNcv$value))
loss.grad.asv.KNNcv$Metric <- "Loss in KNN cv accuracy"
loss.grad.asv.KNNcv$DNA <- "ancient"
loss.grad.asv.KNNcv$What   <- "Loss in CV accuracy"
## RF cv accuracy aDNA / modern (what % of accuracy do we loose? or how sensitive is the combination of methods?)
loss.grad.asv.RFcv <- data.frame(adna.grad.asv.rf.cv, IDs = rownames(adna.grad.asv.rf.cv))
#loss.grad.asv.RFcv[,grep("run", colnames(loss.grad.asv.RFcv))] <- (init.grad.asv.RFcv[,grep("run", colnames(init.grad.asv.RFcv))] - adna.grad.asv.rf.cv[,grep("run", colnames(adna.grad.asv.rf.cv))]) / init.grad.asv.RFcv[,grep("run", colnames(init.grad.asv.RFcv))]
# not % anymore, just (difference * - 1) (more CV performance with aDNA being unlikely...)
loss.grad.asv.RFcv[,grep("run", colnames(loss.grad.asv.RFcv))] <- (init.grad.asv.RFcv[,grep("run", colnames(init.grad.asv.RFcv))] - adna.grad.asv.rf.cv[,grep("run", colnames(adna.grad.asv.rf.cv))]) * -1 

loss.grad.asv.RFcv <- reshape::melt(loss.grad.asv.RFcv)
loss.grad.asv.RFcv <- subset(loss.grad.asv.RFcv, !is.na(loss.grad.asv.RFcv$value))
loss.grad.asv.RFcv$Metric <- "Loss in RF cv accuracy"
loss.grad.asv.RFcv$DNA <- "ancient"
loss.grad.asv.RFcv$What   <- "Loss in CV accuracy"


## transfer accuracy knn
# all
adna.knn.asv.preds_melt <- reshape::melt(data.frame(adna.knn.asv.preds, IDs = rownames(adna.knn.asv.preds)))
adna.knn.asv.preds_melt <- subset(adna.knn.asv.preds_melt, !is.na(adna.knn.asv.preds_melt$value))
adna.knn.asv.preds_melt$Metric <- "ASV-based KNN transfer accuracy"
adna.knn.asv.preds_melt$DNA    <- "ancient"
adna.knn.asv.preds_melt$What   <- "Transfer"
# ancient 1
adna.knn.asv.preds.a1_melt <- reshape::melt(data.frame(adna.knn.asv.preds.a1, IDs = rownames(adna.knn.asv.preds.a1)))
adna.knn.asv.preds.a1_melt <- subset(adna.knn.asv.preds.a1_melt, !is.na(adna.knn.asv.preds.a1_melt$value))
adna.knn.asv.preds.a1_melt$Metric <- "ASV-based KNN transfer accuracy (ancient 1)"
adna.knn.asv.preds.a1_melt$DNA <- "ancient"
adna.knn.asv.preds.a1_melt$What <- "Transfer"
# ancient 2
adna.knn.asv.preds.a2_melt <- reshape::melt(data.frame(adna.knn.asv.preds.a2, IDs = rownames(adna.knn.asv.preds.a2)))
adna.knn.asv.preds.a2_melt <- subset(adna.knn.asv.preds.a2_melt, !is.na(adna.knn.asv.preds.a2_melt$value))
adna.knn.asv.preds.a2_melt$Metric <- "ASV-based KNN transfer accuracy (ancient 2)"
adna.knn.asv.preds.a2_melt$DNA <- "ancient"
adna.knn.asv.preds.a2_melt$What <- "Transfer"
# ancient 3
adna.knn.asv.preds.a3_melt <- reshape::melt(data.frame(adna.knn.asv.preds.a3, IDs = rownames(adna.knn.asv.preds.a3)))
adna.knn.asv.preds.a3_melt <- subset(adna.knn.asv.preds.a3_melt, !is.na(adna.knn.asv.preds.a3_melt$value))
adna.knn.asv.preds.a3_melt$Metric <- "ASV-based KNN transfer accuracy (ancient 3)"
adna.knn.asv.preds.a3_melt$DNA <- "ancient"
adna.knn.asv.preds.a3_melt$What <- "Transfer"

## transfer accuracy RF
# all
adna.rf.asv.preds_melt <- reshape::melt(data.frame(adna.rf.asv.preds, IDs = rownames(adna.rf.asv.preds)))
adna.rf.asv.preds_melt <- subset(adna.rf.asv.preds_melt, !is.na(adna.rf.asv.preds_melt$value))
adna.rf.asv.preds_melt$Metric <- "ASV-based RF transfer accuracy"
adna.rf.asv.preds_melt$DNA    <- "ancient"
adna.rf.asv.preds_melt$What   <- "Transfer"
# ancient 1
adna.rf.asv.preds.a1_melt <- reshape::melt(data.frame(adna.rf.asv.preds.a1, IDs = rownames(adna.rf.asv.preds.a1)))
adna.rf.asv.preds.a1_melt <- subset(adna.rf.asv.preds.a1_melt, !is.na(adna.rf.asv.preds.a1_melt$value))
adna.rf.asv.preds.a1_melt$Metric <- "ASV-based RF transfer accuracy (ancient 1)"
adna.rf.asv.preds.a1_melt$DNA <- "ancient"
adna.rf.asv.preds.a1_melt$What <- "Transfer"
# ancient 2
adna.rf.asv.preds.a2_melt <- reshape::melt(data.frame(adna.rf.asv.preds.a2, IDs = rownames(adna.rf.asv.preds.a2)))
adna.rf.asv.preds.a2_melt <- subset(adna.rf.asv.preds.a2_melt, !is.na(adna.rf.asv.preds.a2_melt$value))
adna.rf.asv.preds.a2_melt$Metric <- "ASV-based RF transfer accuracy (ancient 2)"
adna.rf.asv.preds.a2_melt$DNA <- "ancient"
adna.rf.asv.preds.a2_melt$What <- "Transfer"
# ancient 3
adna.rf.asv.preds.a3_melt <- reshape::melt(data.frame(adna.rf.asv.preds.a3, IDs = rownames(adna.rf.asv.preds.a3)))
adna.rf.asv.preds.a3_melt <- subset(adna.rf.asv.preds.a3_melt, !is.na(adna.rf.asv.preds.a3_melt$value))
adna.rf.asv.preds.a3_melt$Metric <- "ASV-based RF transfer accuracy (ancient 3)"
adna.rf.asv.preds.a3_melt$DNA <- "ancient"
adna.rf.asv.preds.a3_melt$What <- "Transfer"

# combine cv and transfer scores
score.asv.cv.transfer <- rbind(init.grad.asv.KNNcv_melt, 
                               init.grad.asv.RFcv_melt, 
                               adna.grad.asv.knn.cv_melt,
                               adna.grad.asv.rf.cv_melt,
                               adna.knn.asv.preds_melt,
                               adna.rf.asv.preds_melt,
                               adna.knn.asv.preds.a1_melt,
                               adna.knn.asv.preds.a2_melt,
                               adna.knn.asv.preds.a3_melt,
                               adna.rf.asv.preds.a1_melt,
                               adna.rf.asv.preds.a2_melt,
                               adna.rf.asv.preds.a3_melt,
                               loss.grad.asv.KNNcv,
                               loss.grad.asv.RFcv)
score.asv.cv.transfer$Metric <- factor(score.asv.cv.transfer$Metric, unique(score.asv.cv.transfer$Metric))

# combine betadiv metrics
df.asv <- rbind(comF.norm_bet.init, comF.norm_bet.adna, betF.norm_bet.adna, dnaF.norm_bet.adna, loss.grad.norm_bet_Fstat, signal.noise.norm_bet) # com.noise
df.asv$Metric <- factor(df.asv$Metric, unique(df.asv$Metric))

# aggregate betadiv metrics and export as Supplementary table
beta.agg_median <- aggregate(df.asv$value, by = list(df.asv$IDs, df.asv$Metric), FUN = median)
beta.agg_median$Group.2 <- gsub("\n"," ", beta.agg_median$Group.2)
beta.agg_median <- tidyr::pivot_wider(beta.agg_median, names_from = "Group.2", values_from = "x")
beta.agg_medianSort <- beta.agg_median[order(beta.agg_median$`Comm. separation (F-stat) for ancient DNA`, decreasing = T),]
colnames(beta.agg_medianSort) <- gsub("ASV-based ", "", colnames(beta.agg_medianSort))
colnames(beta.agg_medianSort) <- gsub("\n", " ", colnames(beta.agg_medianSort))
colnames(beta.agg_medianSort)[1] <- "Methods"
# sorting columns 
beta.agg_medianSort <- beta.agg_medianSort[,c("Methods", "Comm. separation (F-stat) for modern DNA",
                                              "Comm. separation (F-stat) for ancient DNA",
                                              "DNA states separation (F-stat) for ancient DNA",
                                              "Diff. DNA Betadispersion (F-stat) for ancient DNA")]
# export supp table
write.table(beta.agg_medianSort, paste0(path.exp, "Table_S1_gradient_norm.beta_on_betadiv_cond", cond, ".tsv"), row.names = F, quote = F, sep = "\t", dec = ",")

# aggregate score and export as Supplementary table
score.asv.agg_median <- aggregate(score.asv.cv.transfer$value, by = list(score.asv.cv.transfer$IDs, score.asv.cv.transfer$Metric), FUN = median)
score.asv.agg_median <- tidyr::pivot_wider(score.asv.agg_median, names_from = "Group.2", values_from = "x")
score.asv.agg_medianSort <- score.asv.agg_median[order(score.asv.agg_median$`ASV-based RF transfer accuracy`, decreasing = T),]
colnames(score.asv.agg_medianSort) <- gsub("ASV-based ", "", colnames(score.asv.agg_medianSort))
colnames(score.asv.agg_medianSort) <- gsub("\n", " ", colnames(score.asv.agg_medianSort))
colnames(score.asv.agg_medianSort)[1] <- "Methods"
# export supp table
write.table(score.asv.agg_medianSort, paste0(path.exp, "Table_S2_gradient_asv.based.transfer_scores_cond", cond, ".tsv"), row.names = F, quote = F, sep = "\t", dec = ",")



######################################################################## ///
# --> ordinations  (norm x betadiv x ordinations)

## Init // F-stat comm  
comF.init <- reshape::melt(init.grad.ord.Fstat)
comF.init <- subset(comF.init, !is.na(comF.init$value))
comF.init$Metric <- "Comm. separation (F-stat)"
comF.init$DNA <- "modern"
## R2 comm init 
comR.init <- reshape::melt(init.grad.ord.R2)
comR.init <- subset(comR.init, !is.na(comR.init$value))
comR.init$Metric <- "Comm. separation (R2)"
comR.init$DNA <- "modern"

### Init // ordinations (norm x betadiv x ordinations) KNN and RF-based supervised classification (CV) 

## RF cross validation
init.grad.ord.RFcv_melt <- reshape::melt(init.grad.ord.RFcv)
init.grad.ord.RFcv_melt <- subset(init.grad.ord.RFcv_melt, !is.na(init.grad.ord.RFcv_melt$value))
init.grad.ord.RFcv_melt$Metric <- "Ordination-based RF CV score\nfor modern DNA"
init.grad.ord.RFcv_melt$DNA <- "modern"
init.grad.ord.RFcv_melt$What <- "CV score"

## KNN cross validation
init.grad.ord.KNNcv_melt <- reshape::melt(init.grad.ord.KNNcv)
init.grad.ord.KNNcv_melt <- subset(init.grad.ord.KNNcv_melt, !is.na(init.grad.ord.KNNcv_melt$value))
init.grad.ord.KNNcv_melt$Metric <- "Ordination-based KNN CV score\nfor modern DNA"
init.grad.ord.KNNcv_melt$DNA <- "modern"
init.grad.ord.KNNcv_melt$What <- "CV score"


### aDNA // 

## F-stat comm aDNA. 
comF <- reshape::melt(adna.grad.ord.Fstat)
comF <- subset(comF, !is.na(comF$value))
comF$Metric <- "Comm. separation (F-stat)"
comF$DNA <- "ancient"

## F-stat DNA aDNA. 
dnaF <- reshape::melt(adna.dna.ord.Fstat)
dnaF <- subset(dnaF, !is.na(dnaF$value))
dnaF$Metric <- "DNA states separation (F-stat)"
dnaF$DNA <- "ancient"

# ## com to noise ratio 
com.noise <- dnaF ## just to get the same structure
com.noise$value <- comF$value / (1 + dnaF$value)
com.noise$Metric <- "Comm. signal to DNA noise ratio"
com.noise$DNA <- "ancient"

## Betadipsersion (comm X dna, because betadisp different PCoA and NMDS in the same way)
## --> NMDS samples still kind of cluster by comm, but betadisp increases as function of DNA damages)
## --> PCoA samples cluster mostly by DNA state and not much by comm, and betadisp moderately increases as function of DNA damage)
#betF <- reshape::melt(adna.dnaXcomm.ord.betF)
#betF <- subset(betF, !is.na(betF$value))
#betF$Metric <- "Diff. DNA betadispersion (F-stat)"
#betF$DNA <- "ancient"
## for gradient
betF <- reshape::melt(adna.dna.ord.betF)
betF <- subset(betF, !is.na(betF$value))
betF$Metric <- "Diff. DNA betadispersion (F-stat)"
betF$DNA <- "ancient"

### aDNA // ordinations (norm x betadiv x ordinations) KNN and RF-based supervised classification (CV) and transfer
## CV knn
adna.grad.ord.knn.cv_melt <- reshape::melt(adna.grad.ord.knn.cv)
adna.grad.ord.knn.cv_melt <- subset(adna.grad.ord.knn.cv_melt, !is.na(adna.grad.ord.knn.cv_melt$value))
adna.grad.ord.knn.cv_melt$Metric <- "Ordination-based KNN CV score\nfor ancient DNA"
adna.grad.ord.knn.cv_melt$DNA    <- "ancient"
adna.grad.ord.knn.cv_melt$What   <- "CV score"

## CV rf
adna.grad.ord.rf.cv_melt <- reshape::melt(adna.grad.ord.rf.cv)
adna.grad.ord.rf.cv_melt <- subset(adna.grad.ord.rf.cv_melt, !is.na(adna.grad.ord.rf.cv_melt$value))
adna.grad.ord.rf.cv_melt$Metric <- "Ordination-based RF CV score\nfor ancient DNA"
adna.grad.ord.rf.cv_melt$DNA    <- "ancient"
adna.grad.ord.rf.cv_melt$What   <- "CV score"

## loss of accuracy
## KNN cv accuracy aDNA / modern (what % of accuracy do we loose? or how sensitive is the combination of methods?)
#loss.grad.ord.KNNcv <- data.frame(adna.grad.ord.knn.cv, IDs = rownames(adna.grad.ord.knn.cv))
loss.grad.ord.KNNcv <- data.frame(adna.grad.ord.knn.cv)
#loss.grad.ord.KNNcv[,grep("run", colnames(loss.grad.ord.KNNcv))] <- (init.grad.ord.KNNcv[,grep("run", colnames(init.grad.ord.KNNcv))] - adna.grad.ord.knn.cv[,grep("run", colnames(adna.grad.ord.knn.cv))]) / init.grad.ord.KNNcv[,grep("run", colnames(init.grad.ord.KNNcv))]
loss.grad.ord.KNNcv[,grep("run", colnames(loss.grad.ord.KNNcv))] <- (init.grad.ord.KNNcv[,grep("run", colnames(init.grad.ord.KNNcv))] - adna.grad.ord.knn.cv[,grep("run", colnames(adna.grad.ord.knn.cv))])  * -1 

loss.grad.ord.KNNcv <- reshape::melt(loss.grad.ord.KNNcv)
loss.grad.ord.KNNcv <- subset(loss.grad.ord.KNNcv, !is.na(loss.grad.ord.KNNcv$value))
loss.grad.ord.KNNcv$Metric <- "Loss in KNN cv accuracy"
loss.grad.ord.KNNcv$DNA <- "ancient"
loss.grad.ord.KNNcv$What   <- "Loss in CV accuracy"
## RF cv accuracy aDNA / modern (what % of accuracy do we loose? or how sensitive is the combination of methods?)
#loss.grad.asv.RFcv <- data.frame(adna.grad.asv.rf.cv, IDs = rownames(adna.grad.asv.rf.cv))
loss.grad.ord.RFcv <- data.frame(adna.grad.ord.rf.cv)
#loss.grad.ord.RFcv[,grep("run", colnames(loss.grad.ord.RFcv))] <- (init.grad.ord.RFcv[,grep("run", colnames(init.grad.ord.RFcv))] - adna.grad.ord.rf.cv[,grep("run", colnames(adna.grad.ord.rf.cv))]) / init.grad.ord.RFcv[,grep("run", colnames(init.grad.ord.RFcv))]
loss.grad.ord.RFcv[,grep("run", colnames(loss.grad.ord.RFcv))] <- (init.grad.ord.RFcv[,grep("run", colnames(init.grad.ord.RFcv))] - adna.grad.ord.rf.cv[,grep("run", colnames(adna.grad.ord.rf.cv))])  * -1 


loss.grad.ord.RFcv <- reshape::melt(loss.grad.ord.RFcv)
loss.grad.ord.RFcv <- subset(loss.grad.ord.RFcv, !is.na(loss.grad.ord.RFcv$value))
loss.grad.ord.RFcv$Metric <- "Loss in RF cv accuracy"
loss.grad.ord.RFcv$DNA <- "ancient"
loss.grad.ord.RFcv$What   <- "Loss in CV accuracy"

## transfer accuracy knn
# all
#adna.knn.ord.preds_melt <- reshape::melt(data.frame(adna.knn.ord.preds, IDs = rownames(adna.knn.ord.preds)))
adna.knn.ord.preds_melt <- reshape::melt(data.frame(adna.knn.ord.preds))
adna.knn.ord.preds_melt <- subset(adna.knn.ord.preds_melt, !is.na(adna.knn.ord.preds_melt$value))
adna.knn.ord.preds_melt$Metric <- "Ordination-based KNN transfer accuracy"
adna.knn.ord.preds_melt$DNA    <- "ancient"
adna.knn.ord.preds_melt$What   <- "Transfer"
# ancient 1
#adna.knn.ord.preds.a1_melt <- reshape::melt(data.frame(adna.knn.ord.preds.a1, IDs = rownames(adna.knn.ord.preds.a1)))
adna.knn.ord.preds.a1_melt <- reshape::melt(data.frame(adna.knn.ord.preds.a1))
adna.knn.ord.preds.a1_melt <- subset(adna.knn.ord.preds.a1_melt, !is.na(adna.knn.ord.preds.a1_melt$value))
adna.knn.ord.preds.a1_melt$Metric <- "Ordination-based KNN transfer accuracy (ancient 1)"
adna.knn.ord.preds.a1_melt$DNA <- "ancient"
adna.knn.ord.preds.a1_melt$What <- "Transfer"
# ancient 2
#adna.knn.ord.preds.a2_melt <- reshape::melt(data.frame(adna.knn.ord.preds.a2, IDs = rownames(adna.knn.ord.preds.a2)))
adna.knn.ord.preds.a2_melt <- reshape::melt(data.frame(adna.knn.ord.preds.a2))
adna.knn.ord.preds.a2_melt <- subset(adna.knn.ord.preds.a2_melt, !is.na(adna.knn.ord.preds.a2_melt$value))
adna.knn.ord.preds.a2_melt$Metric <- "Ordination-based KNN transfer accuracy (ancient 2)"
adna.knn.ord.preds.a2_melt$DNA <- "ancient"
adna.knn.ord.preds.a2_melt$What <- "Transfer"
# ancient 3
#adna.knn.ord.preds.a3_melt <- reshape::melt(data.frame(adna.knn.ord.preds.a3, IDs = rownames(adna.knn.ord.preds.a3)))
adna.knn.ord.preds.a3_melt <- reshape::melt(data.frame(adna.knn.ord.preds.a3))
adna.knn.ord.preds.a3_melt <- subset(adna.knn.ord.preds.a3_melt, !is.na(adna.knn.ord.preds.a3_melt$value))
adna.knn.ord.preds.a3_melt$Metric <- "Ordination-based KNN transfer accuracy (ancient 3)"
adna.knn.ord.preds.a3_melt$DNA <- "ancient"
adna.knn.ord.preds.a3_melt$What <- "Transfer"

## transfer accuracy RF
# all
#adna.rf.ord.preds_melt <- reshape::melt(data.frame(adna.rf.ord.preds, IDs = rownames(adna.rf.ord.preds)))
adna.rf.ord.preds_melt <- reshape::melt(data.frame(adna.rf.ord.preds))
adna.rf.ord.preds_melt <- subset(adna.rf.ord.preds_melt, !is.na(adna.rf.ord.preds_melt$value))
adna.rf.ord.preds_melt$Metric <- "Ordination-based RF transfer accuracy"
adna.rf.ord.preds_melt$DNA    <- "ancient"
adna.rf.ord.preds_melt$What   <- "Transfer"
# ancient 1
#adna.rf.ord.preds.a1_melt <- reshape::melt(data.frame(adna.rf.ord.preds.a1, IDs = rownames(adna.rf.ord.preds.a1)))
adna.rf.ord.preds.a1_melt <- reshape::melt(data.frame(adna.rf.ord.preds.a1))
adna.rf.ord.preds.a1_melt <- subset(adna.rf.ord.preds.a1_melt, !is.na(adna.rf.ord.preds.a1_melt$value))
adna.rf.ord.preds.a1_melt$Metric <- "Ordination-based RF transfer accuracy (ancient 1)"
adna.rf.ord.preds.a1_melt$DNA <- "ancient"
adna.rf.ord.preds.a1_melt$What <- "Transfer"
# ancient 2
#adna.rf.ord.preds.a2_melt <- reshape::melt(data.frame(adna.rf.ord.preds.a2, IDs = rownames(adna.rf.ord.preds.a2)))
adna.rf.ord.preds.a2_melt <- reshape::melt(data.frame(adna.rf.ord.preds.a2))
adna.rf.ord.preds.a2_melt <- subset(adna.rf.ord.preds.a2_melt, !is.na(adna.rf.ord.preds.a2_melt$value))
adna.rf.ord.preds.a2_melt$Metric <- "Ordination-based RF transfer accuracy (ancient 2)"
adna.rf.ord.preds.a2_melt$DNA <- "ancient"
adna.rf.ord.preds.a2_melt$What <- "Transfer"
# ancient 3
#adna.rf.ord.preds.a3_melt <- reshape::melt(data.frame(adna.rf.ord.preds.a3, IDs = rownames(adna.rf.ord.preds.a3)))
adna.rf.ord.preds.a3_melt <- reshape::melt(data.frame(adna.rf.ord.preds.a3))
adna.rf.ord.preds.a3_melt <- subset(adna.rf.ord.preds.a3_melt, !is.na(adna.rf.ord.preds.a3_melt$value))
adna.rf.ord.preds.a3_melt$Metric <- "Ordination-based RF transfer accuracy (ancient 3)"
adna.rf.ord.preds.a3_melt$DNA <- "ancient"
adna.rf.ord.preds.a3_melt$What <- "Transfer"

# combine cv and transfer scores
score.ord.cv.transfer <- rbind(init.grad.ord.KNNcv_melt,
                               init.grad.ord.RFcv_melt,
                               adna.grad.ord.knn.cv_melt,
                               adna.grad.ord.rf.cv_melt,
                               adna.knn.ord.preds_melt,
                               adna.rf.ord.preds_melt,
                               adna.knn.ord.preds.a1_melt,
                               adna.knn.ord.preds.a2_melt,
                               adna.knn.ord.preds.a3_melt,
                               adna.rf.ord.preds.a1_melt,
                               adna.rf.ord.preds.a2_melt,
                               adna.rf.ord.preds.a3_melt,
                               loss.grad.ord.KNNcv,
                               loss.grad.ord.RFcv)
score.ord.cv.transfer$Metric <- factor(score.ord.cv.transfer$Metric, unique(score.ord.cv.transfer$Metric))

# combine betadiv metrics
df.ord <- rbind(comF.init, comF, dnaF, com.noise, betF) # com.noise
df.ord$Metric <- factor(df.ord$Metric, unique(df.ord$Metric))

# aggregate betadiv metrics and export as Supplementary table
beta.agg_median <- df.ord
beta.agg_median$Metric <- paste0(beta.agg_median$Metric, " for ", beta.agg_median$DNA, " DNA")
beta.agg_median <- aggregate(beta.agg_median$value, by = list(beta.agg_median$IDs, beta.agg_median$Metric), FUN = median)
beta.agg_median <- tidyr::pivot_wider(beta.agg_median, names_from = "Group.2", values_from = "x")
beta.agg_medianSort <- beta.agg_median[order(beta.agg_median$`Comm. separation (F-stat) for ancient DNA`, decreasing = T),]
colnames(beta.agg_medianSort)[1] <- "Methods"
# sorting columns 
beta.agg_medianSort <- beta.agg_medianSort[,c("Methods", "Comm. separation (F-stat) for modern DNA",
                                              "Comm. separation (F-stat) for ancient DNA",
                                              "DNA states separation (F-stat) for ancient DNA")]#,
#"Diff. DNA betadispersion (F-stat) for ancient DNA")]
# export supp table
write.table(beta.agg_medianSort, paste0(path.exp, "Table_S3_gradient_norm.beta.ord_on_betadiv_cond", cond, ".tsv"), row.names = F, quote = F, sep = "\t", dec = ",")


# aggregate score and export as Supplementary table
score.ord.agg_median <- aggregate(score.ord.cv.transfer$value, by = list(score.ord.cv.transfer$IDs, score.ord.cv.transfer$Metric), FUN = median)
score.ord.agg_median <- tidyr::pivot_wider(score.ord.agg_median, names_from = "Group.2", values_from = "x")
score.ord.agg_medianSort <- score.ord.agg_median[order(score.ord.agg_median$`Ordination-based RF transfer accuracy`, decreasing = T),]
colnames(score.ord.agg_medianSort) <- gsub("Ordination-based ", "", colnames(score.ord.agg_medianSort))
colnames(score.ord.agg_medianSort) <- gsub("\n", " ", colnames(score.ord.agg_medianSort))
colnames(score.ord.agg_medianSort)[1] <- "Methods"
# export supp table
write.table(score.ord.agg_medianSort, paste0(path.exp, "Table_S4_gradient_ord.based.transfer_scores_cond", cond, ".tsv"), row.names = F, quote = F, sep = "\t", dec = ",")


######################################################################### //
## 5. Plot best norm-betadiv for cluster separation ####

df.asv.bet <- subset(df.asv, df.asv$What == "Betadiversity")

## keeping only 15 best methods for bump, and pick the amount to display
keep_bump <- 10

## for modern DNA first
df.asv.bet.modern <- subset(df.asv.bet, df.asv.bet$Metric == "Comm. separation (F-stat)\nfor modern DNA")
## in case there are negative F-stat values in adonis, we turn these to 0 and report it. 
runs_with_negativeFstat <- c() ## simulation runs with at least one negative F-stat values
IDS_with_negativeFstat <- c()  ## which IDs gave negative F-stat values
for (i in 1:30) {
  tmp <- subset(df.asv.bet.modern, df.asv.bet.modern$variable == paste0("run.", i))
  tmp <- subset(tmp, tmp$value < 0)
  IDS_with_negativeFstat <- c(IDS_with_negativeFstat, tmp$IDs)
  if (nrow(tmp) != 0) runs_with_negativeFstat <- c(runs_with_negativeFstat, paste0("run.", i))
}
table(IDS_with_negativeFstat)
table(runs_with_negativeFstat)

# we turn negative F-stat values to 1 (in case any, and 1 because we log scale most likely)
df.asv.bet.modern$value[df.asv.bet.modern$value < 0] <- 1

### then get some stats
df.asv.bet.modern.sort.median <- aggregate(df.asv.bet.modern$value, by = list(df.asv.bet.modern$IDs), FUN = median)
df.asv.bet.modern.sort.mean <- aggregate(df.asv.bet.modern$value, by = list(df.asv.bet.modern$IDs), FUN = mean)
## order by median and then by mean (because there are many ties, so we break ties with the mean)
df.asv.bet.modern.sort <- df.asv.bet.modern.sort.median[order(df.asv.bet.modern.sort.median$x, df.asv.bet.modern.sort.mean$x, decreasing = c(T,T)),]


# get ranking of each methods for both modern and ancient
IDs_rank <- data.frame(modern  = rep(NA, length(unique(df.asv.bet.modern.sort$Group.1))),
                       ancient = rep(NA, length(unique(df.asv.bet.modern.sort$Group.1))))
rownames(IDs_rank) <- IDs_rank$IDs <- df.asv.bet.modern.sort$Group.1

IDs_rank[,"modern"] <- as.numeric(factor(df.asv.bet.modern.sort$Group.1, df.asv.bet.modern.sort$Group.1))

## keep best for the bump, and best methods for modern and ancient
bump_ids <- df.asv.bet.modern.sort$Group.1[1:keep_bump]
#best_ids <- df.asv.bet.sort$Group.1[1:keep_show]

## for ancient DNA 
df.asv.bet.ancient <- subset(df.asv.bet, df.asv.bet$Metric == "Comm. separation (F-stat)\nfor ancient DNA")
## in case there are negative F-stat values in adonis, we turn these to 0 and report it. 
runs_with_negativeFstat <- c() ## simulation runs with at least one negative F-stat values
IDS_with_negativeFstat <- c()  ## which IDs gave negative F-stat values
for (i in 1:30) {
  tmp <- subset(df.asv.bet.ancient, df.asv.bet.ancient$variable == paste0("run.", i))
  tmp <- subset(tmp, tmp$value < 0)
  IDS_with_negativeFstat <- c(IDS_with_negativeFstat, tmp$IDs)
  if (nrow(tmp) != 0) runs_with_negativeFstat <- c(runs_with_negativeFstat, paste0("run.", i))
}
table(IDS_with_negativeFstat)
table(runs_with_negativeFstat)
# we turn negative F-stat values to 1 (in case any, and 1 because we log scale most likely)
df.asv.bet.ancient$value[df.asv.bet.ancient$value < 0] <- 1

### then get some stats
df.asv.bet.ancient.sort.median <- aggregate(df.asv.bet.ancient$value, by = list(df.asv.bet.ancient$IDs), FUN = median)
df.asv.bet.ancient.sort.mean <- aggregate(df.asv.bet.ancient$value, by = list(df.asv.bet.ancient$IDs), FUN = mean)
## order by median and then by mean (because there are many ties, so we break ties with the mean)
df.asv.bet.ancient.sort <- df.asv.bet.ancient.sort.median[order(df.asv.bet.ancient.sort.median$x, df.asv.bet.ancient.sort.mean$x, decreasing = c(T,T)),]

## Get the ranking of best ancient methods
IDs_rank[df.asv.bet.ancient.sort$Group.1,"ancient"] <- as.numeric(factor(df.asv.bet.ancient.sort$Group.1, df.asv.bet.ancient.sort$Group.1))

## add a column with rank 
IDs_rank$Rank_modern  <- paste0(IDs_rank$IDs, " (", IDs_rank$modern, ")")
IDs_rank$Rank_ancient <- paste0(IDs_rank$IDs, " (", IDs_rank$ancient, ")")

### bump for the ancient
bump_ids <- unique(c(bump_ids, df.asv.bet.ancient.sort$Group.1[1:keep_bump]))

### get the max position of the IDs in each modern and ancient
ancient_rank <- max(IDs_rank[IDs_rank$modern <= keep_bump,"ancient"])
modern_rank <- max(IDs_rank[IDs_rank$ancient <=  keep_bump,"modern"])
## keep highest value
keep_show <- max(c(modern_rank, ancient_rank))
if (keep_show > 25) keep_show <- 25

## list of keep_show IDs 
keep_modern  <- IDs_rank[df.asv.bet.modern.sort$Group.1[1:keep_show],"IDs"]
keep_ancient <- IDs_rank[df.asv.bet.ancient.sort$Group.1[1:keep_show],"IDs"]

## how many bump_ids in the keep vectors? 
keep_modern_diff  <- length(bump_ids) - length(bump_ids[bump_ids %in% keep_modern])
keep_ancient_diff <- length(bump_ids) - length(bump_ids[bump_ids %in% keep_ancient])

## if we have prop_Bray and clr_Euc in the vectors, we add 1 and remove it (we have as a facet..), see below
if ("prop_Bray" %in% keep_modern) keep_modern_diff <- keep_modern_diff - 1
if ("clr_Euc" %in% keep_modern) keep_modern_diff <- keep_modern_diff - 1
if ("prop_Bray" %in% keep_ancient) keep_ancient_diff <- keep_ancient_diff - 1
if ("clr_Euc" %in% keep_ancient) keep_ancient_diff <- keep_ancient_diff - 1

## adding the IDs of bump in case they are gone (and make sure the bump IDs are present in both)
bump_ids <- bump_ids[!bump_ids %in% c("prop_Bray", "clr_Euc")]
keep_modern <- unique(c(df.asv.bet.modern.sort$Group.1[1:(keep_show - keep_modern_diff)], bump_ids))
keep_ancient <- unique(c(df.asv.bet.ancient.sort$Group.1[1:(keep_show - keep_ancient_diff)], bump_ids))
## and remove it here
keep_modern <- keep_modern[!keep_modern %in% c("prop_Bray", "clr_Euc")]
keep_ancient <- keep_ancient[!keep_ancient %in% c("prop_Bray", "clr_Euc")]

## subset best and plot 
df.asv.bet.modern.n <- subset(df.asv.bet.modern, df.asv.bet.modern$IDs %in% keep_modern)
df.asv.bet.modern.n$IDs <- factor(df.asv.bet.modern.n$IDs, rev(keep_modern))
df.asv.bet.modern.n$Methods <- "N" ## non standard methods

## add the standard approach (double if already in the upper part)
df.asv.bet.modern.s <- subset(df.asv.bet.modern, df.asv.bet.modern$IDs %in% c("prop_Bray", "clr_Euc"))
df.asv.bet.modern.s$IDs <- factor(df.asv.bet.modern.s$IDs, df.asv.bet.ancient.sort$Group.1[df.asv.bet.ancient.sort$Group.1 %in% unique(df.asv.bet.modern.s$IDs)])
df.asv.bet.modern.s$Methods <- "S" ## standard methods

df.asv.bet.modern <- rbind(df.asv.bet.modern.n, df.asv.bet.modern.s)
df.asv.bet.modern$IDs <- factor(df.asv.bet.modern$IDs, rev(df.asv.bet.modern.sort$Group.1[df.asv.bet.modern.sort$Group.1 %in% unique(df.asv.bet.modern$IDs)]))

## subset best and plot 
df.asv.bet.ancient.n <- subset(df.asv.bet.ancient, df.asv.bet.ancient$IDs %in% keep_ancient)
df.asv.bet.ancient.n$IDs <- factor(df.asv.bet.ancient.n$IDs, rev(keep_ancient))
df.asv.bet.ancient.n$Methods <- "N" ## non standard methods

## add the standard approach (double if already in the upper part)
df.asv.bet.ancient.s <- subset(df.asv.bet.ancient, df.asv.bet.ancient$IDs %in% c("prop_Bray", "clr_Euc"))
df.asv.bet.ancient.s$IDs <- factor(df.asv.bet.ancient.s$IDs, df.asv.bet.ancient.sort$Group.1[df.asv.bet.ancient.sort$Group.1 %in% unique(df.asv.bet.ancient.s$IDs)])
df.asv.bet.ancient.s$Methods <- "S" ## standard methods

df.asv.bet.ancient.tmp <- rbind(df.asv.bet.ancient.n, df.asv.bet.ancient.s)
#df.asv.bet.ancient.tmp$IDs <- factor(df.asv.bet.ancient.tmp$IDs, rev(df.asv.bet.ancient$Group.1[df.asv.bet.ancient.sort$Group.1 %in% unique(df.asv.bet.ancient$IDs)]))
#df.asv.bet.ancient.tmp <- subset(df.asv.bet.ancient.tmp, df.asv.bet.ancient.tmp$IDs %in% keep_ancient)
#df.asv.bet.ancient.tmp$IDs <- factor(df.asv.bet.ancient.tmp$IDs, rev(keep_ancient))
df.asv.bet.ancient.tmp$IDs <- factor(df.asv.bet.ancient.tmp$IDs, rev(df.asv.bet.ancient.sort$Group.1[df.asv.bet.ancient.sort$Group.1 %in% unique(df.asv.bet.ancient.tmp$IDs)]))



### IDs and ranks labels - replace
for (i in IDs_rank$IDs) {
  df.asv.bet.modern[grep(i, df.asv.bet.modern$IDs),"IDs_ranks"] <- IDs_rank[IDs_rank$IDs == i, "Rank_modern"]
  df.asv.bet.ancient.tmp[grep(i, df.asv.bet.ancient.tmp$IDs),"IDs_ranks"] <- IDs_rank[IDs_rank$IDs == i, "Rank_ancient"]
}

# reoder the factor ID_ranks plot it
df.asv.bet.modern.trick <- df.asv.bet.modern[order(as.numeric(df.asv.bet.modern$IDs)),]
df.asv.bet.modern.trick$IDs_ranks <- factor(df.asv.bet.modern.trick$IDs_ranks, unique(df.asv.bet.modern.trick$IDs_ranks))

# reoder the factor ID_ranks plot it
df.asv.bet.ancient.trick <- df.asv.bet.ancient.tmp[order(as.numeric(df.asv.bet.ancient.tmp$IDs)),]
df.asv.bet.ancient.trick$IDs_ranks <- factor(df.asv.bet.ancient.trick$IDs_ranks, unique(df.asv.bet.ancient.trick$IDs_ranks))

p1 <- ggplot(df.asv.bet.modern.trick, aes(x = value, y = IDs_ranks, fill = Metric)) +
  geom_boxplot(show.legend = FALSE) + 
  scale_fill_brewer(palette="Set3") + 
  scale_x_log10(name = element_blank()) + 
  ylab(element_blank()) + 
  ggtitle("Gradient association (F-stat)\nfor modern DNA (log scale)") + 
  theme_light() + 
  facet_grid(Methods ~ Metric, scales = "free_y", space='free_y') +
  theme(strip.text.y = element_blank(), strip.text.y.left = element_blank(), strip.background = element_blank(), strip.text.x = element_blank()) #, axis.text.x = element_text(size=6))


p3 <- ggplot(df.asv.bet.ancient.trick, aes(x = value, y = IDs_ranks, fill = Metric)) +
  geom_boxplot(show.legend = FALSE) + 
  scale_fill_brewer(palette="Set3") + 
  ylab(element_blank()) + 
  xlab(element_blank()) +
  scale_x_log10(name = element_blank()) + 
  #facet_wrap(~ Metric, scale = "free_x", ncol = 7) + ylab(element_blank()) + 
  ggtitle("Gradient association (F-stat)\nfor ancient DNA (log scale)") + 
  theme_light() + 
  facet_grid(Methods ~ Metric, scales = "free_y", space='free_y') +
  theme(strip.text.y = element_blank(), strip.text.y.left = element_blank(), strip.background = element_blank(), strip.text.x = element_blank()) #, axis.text.x = element_text(size=6))

##

## prepare the bump 
IDs_rank_bump <- subset(IDs_rank, IDs_rank$IDs %in% unique(c(keep_modern, keep_ancient)))
IDs_df <- reshape2::melt(IDs_rank_bump) 
IDs_df$IDs[!IDs_df$IDs %in% bump_ids] <- NA

## fake another facet 
IDs_df$facet <- "bump"
IDs_df.fake <- data.frame(IDs = c("no.plot1", "no.plot2"), Rank_modern = c(NA, NA), Rank_ancient = c(NA,NA), 
                          variable = c("modern", "modern"), value = c(keep_show + 100, keep_show + 101)) ## // large number
IDs_df.fake$facet <- "fake"
IDs_df <- rbind(IDs_df, IDs_df.fake)

## remove additional rows above max
IDs_df$facet <- factor(IDs_df$facet, c("bump", "fake"))
IDs_df_keep <- IDs_df

## because we have the "fake" one with bray_nmds and clr_euc ;) + one other index
remov_modern  <-  abs(keep_show - length(IDs_df_keep$variable[IDs_df_keep$variable == "modern"])) - 3 
remov_ancient <- abs(keep_show - length(IDs_df_keep$variable[IDs_df_keep$variable == "ancient"]))

## remove some after the first 10 (that we keep)
IDs_df_keep$Subset <- F
vec <- length(IDs_df_keep[IDs_df_keep$variable == "modern" & is.na(IDs_df_keep$IDs),"Subset"])
IDs_df_keep[IDs_df_keep$variable == "modern" & is.na(IDs_df_keep$IDs),"Subset"][vec:(vec - remov_modern)] <- T
#vec <- length(IDs_df_keep[IDs_df_keep$variable == "ancient" & is.na(IDs_df_keep$IDs),"Subset"])
#IDs_df_keep[IDs_df_keep$variable == "ancient" & is.na(IDs_df_keep$IDs),"Subset"][1:remov_ancient] <- T
IDs_df_keep <- IDs_df_keep[order(IDs_df_keep$variable, IDs_df_keep$value, decreasing = c(T,F)),]
IDs_df_keep[IDs_df_keep$variable == "ancient" & is.na(IDs_df_keep$IDs),"Subset"][vec:(vec - remov_modern)] <- T
#IDs_df_keep[IDs_df_keep$variable == "ancient" & is.na(IDs_df_keep$IDs),"Subset"][1:remov_ancient] <- T

IDs_df_keep <- subset(IDs_df_keep, IDs_df_keep$Subset == F)
## tweaking the value 
# if one NA has higher value than 

IDs_df_keep[IDs_df_keep$variable == "modern","value"]  <- rank(IDs_df_keep[IDs_df_keep$variable == "modern","value"])
IDs_df_keep[IDs_df_keep$variable == "ancient","value"] <- rank(IDs_df_keep[IDs_df_keep$variable == "ancient","value"])

IDs_df_keep$value <- factor(IDs_df_keep$value, sort(unique(IDs_df_keep$value), decreasing = T))
IDs_df_keep$facet <- factor(IDs_df_keep$facet, unique(IDs_df_keep$facet))
IDs_df_keep$IDs <- factor(IDs_df_keep$IDs, unique(keep_ancient, keep_modern))

## get colors 
mycol <- scales::viridis_pal()(nrow(subset(IDs_df_keep, !is.na(IDs_df_keep$IDs)))/2)
mylev <- levels(IDs_df_keep$IDs)[levels(IDs_df_keep$IDs) %in% bump_ids]

p2 <- ggplot() + 
  geom_point(data= IDs_df_keep, aes(x = variable, y = value), color = "black", alpha = 0, show.legend = F) + 
  geom_point(data= IDs_df_keep[!is.na(IDs_df_keep$IDs),], aes(x = variable, y = value, color = IDs), show.legend = F) + 
  geom_bump(data= IDs_df_keep[!is.na(IDs_df_keep$IDs),], aes(x = variable, y = value, color = IDs), show.legend = F) + 
  scale_color_manual(values = c(rev(mycol))) + 
  scale_x_discrete(expand = c(.015, .015)) +
  facet_grid(facet ~ ., scales = "free_y", space = "free_y") +
  theme_void() + 
  theme(strip.text.y = element_blank(), strip.text.y.left = element_blank(), strip.background = element_blank(), strip.text.x = element_blank()) #, axis.text.x = element_text(size=6))

p1 + p2 + p3 + plot_layout(widths = c(1,0.5,1), nrow = 1)

ggsave(paste0(path.exp, "Fig2B_gradient_01_best_norm.betadiv_bump_cond", cond, ".pdf"), width = 9, height = 5)


######################################################################### //
## 6. Plot best norm-betadiv-ordination combinations for comme separation on ordination (Euc distance on ordination) ####

## keep prop_bray and clr_euc here too, as above..

## for modern DNA first
df.ord.bet.modern <- subset(df.ord, df.ord$Metric == "Comm. separation (F-stat)" & df.ord$DNA == "modern")
df.ord.bet.modern.sort.median <- aggregate(df.ord.bet.modern$value, by = list(df.ord.bet.modern$IDs), FUN = median)
df.ord.bet.modern.sort.mean <- aggregate(df.ord.bet.modern$value, by = list(df.ord.bet.modern$IDs), FUN = mean)
## order by median and then by mean (because there are many ties, so we break ties with the mean)
df.ord.bet.modern.sort <- df.ord.bet.modern.sort.median[order(df.ord.bet.modern.sort.median$x, df.ord.bet.modern.sort.mean$x, decreasing = c(T,T)),]
# get ranking of each methods for both modern and ancient
IDs_rank <- data.frame(modern  = rep(NA, length(unique(df.ord.bet.modern.sort$Group.1))),
                       ancient = rep(NA, length(unique(df.ord.bet.modern.sort$Group.1))))
rownames(IDs_rank) <- IDs_rank$IDs <- df.ord.bet.modern.sort$Group.1

IDs_rank[,"modern"] <- as.numeric(factor(df.ord.bet.modern.sort$Group.1, df.ord.bet.modern.sort$Group.1))

## keep best for the bump, and best methods for modern and ancient
bump_ids <- df.ord.bet.modern.sort$Group.1[1:keep_bump]

## for ancient DNA 
df.ord.bet.ancient <- subset(df.ord, df.ord$Metric == "Comm. separation (F-stat)" & df.ord$DNA == "ancient")
df.ord.bet.ancient.sort.median <- aggregate(df.ord.bet.ancient$value, by = list(df.ord.bet.ancient$IDs), FUN = median)
df.ord.bet.ancient.sort.mean <- aggregate(df.ord.bet.ancient$value, by = list(df.ord.bet.ancient$IDs), FUN = mean)
## order by median and then by mean (because there are many ties, so we break ties with the mean)
df.ord.bet.ancient.sort <- df.ord.bet.ancient.sort.median[order(df.ord.bet.ancient.sort.median$x, df.ord.bet.ancient.sort.mean$x, decreasing = c(T,T)),]
## Get the ranking of best ancient methods
IDs_rank[df.ord.bet.ancient.sort$Group.1,"ancient"] <- as.numeric(factor(df.ord.bet.ancient.sort$Group.1, df.ord.bet.ancient.sort$Group.1))

## add a column with rank 
IDs_rank$Rank_modern  <- paste0(IDs_rank$IDs, " (", IDs_rank$modern, ")")
IDs_rank$Rank_ancient <- paste0(IDs_rank$IDs, " (", IDs_rank$ancient, ")")

### bump for the ancient (concatenate with previous ones)
bump_ids <- unique(c(bump_ids, df.ord.bet.ancient.sort$Group.1[1:keep_bump]))

### get the max position of the IDs in each modern and ancient
ancient_rank <- max(IDs_rank[IDs_rank$modern <= keep_bump,"ancient"])
modern_rank <- max(IDs_rank[IDs_rank$ancient <=  keep_bump,"modern"])
## keep highest value
keep_show <- max(c(modern_rank, ancient_rank))
if (keep_show > 25) keep_show <- 25

## list of keep_show IDs 
keep_modern  <- IDs_rank[df.ord.bet.modern.sort$Group.1[1:keep_show],"IDs"]
keep_ancient <- IDs_rank[df.ord.bet.ancient.sort$Group.1[1:keep_show],"IDs"]

## how many bump_ids in the keep vectors? 
keep_modern_diff  <- length(bump_ids) - length(bump_ids[bump_ids %in% keep_modern])
keep_ancient_diff <- length(bump_ids) - length(bump_ids[bump_ids %in% keep_ancient])

## adding the IDs of bump in case they are gone (and make sure the bump IDs are present in both)
keep_modern <- unique(c(keep_modern[1:(keep_show - keep_modern_diff)], bump_ids))
keep_ancient <- unique(c(keep_ancient[1:(keep_show - keep_ancient_diff)], bump_ids))

## subset best and plot 
df.ord.bet.modern.n <- subset(df.ord.bet.modern, df.ord.bet.modern$IDs %in% keep_modern)
df.ord.bet.modern.n$IDs <- factor(df.ord.bet.modern.n$IDs, rev(keep_modern))
df.ord.bet.modern.n$Methods <- "N" ## non standard methods

## add the standard approach (double if already in the upper part)
df.ord.bet.modern.s <- subset(df.ord.bet.modern, df.ord.bet.modern$IDs %in% c("prop_Bray_NMDS", "clr_Euc_PCoA"))
df.ord.bet.modern.s$IDs <- factor(df.ord.bet.modern.s$IDs, df.ord.bet.modern.sort$Group.1[df.ord.bet.modern.sort$Group.1 %in% unique(df.ord.bet.modern.s$IDs)])
df.ord.bet.modern.s$Methods <- "S" ## standard methods

df.ord.bet.modern.tmp <- rbind(df.ord.bet.modern.n, df.ord.bet.modern.s)
df.ord.bet.modern.tmp$IDs <- factor(df.ord.bet.modern.tmp$IDs, rev(df.ord.bet.modern.sort$Group.1[df.ord.bet.modern.sort$Group.1 %in% unique(df.ord.bet.modern.tmp$IDs)]))

## subset best and plot 
df.ord.bet.ancient.n <- subset(df.ord.bet.ancient, df.ord.bet.ancient$IDs %in% keep_ancient)
df.ord.bet.ancient.n$IDs <- factor(df.ord.bet.ancient.n$IDs, rev(keep_ancient))
df.ord.bet.ancient.n$Methods <- "N" ## non standard methods

## add the standard approach (double if already in the upper part)
df.ord.bet.ancient.s <- subset(df.ord.bet.ancient, df.ord.bet.ancient$IDs %in% c("prop_Bray_NMDS", "clr_Euc_PCoA"))
df.ord.bet.ancient.s$IDs <- factor(df.ord.bet.ancient.s$IDs, df.ord.bet.ancient.sort$Group.1[df.ord.bet.ancient.sort$Group.1 %in% unique(df.ord.bet.ancient.s$IDs)])
df.ord.bet.ancient.s$Methods <- "S" ## standard methods

df.ord.bet.ancient.tmp <- rbind(df.ord.bet.ancient.n, df.ord.bet.ancient.s)
df.ord.bet.ancient.tmp$IDs <- factor(df.ord.bet.ancient.tmp$IDs, rev(df.ord.bet.ancient.sort$Group.1[df.ord.bet.ancient.sort$Group.1 %in% unique(df.ord.bet.ancient.tmp$IDs)]))


### IDs and ranks labels - replace
for (i in IDs_rank$IDs) {
  df.ord.bet.modern.tmp[df.ord.bet.modern.tmp$IDs == i,"IDs_ranks"] <- IDs_rank[IDs_rank$IDs == i, "Rank_modern"]
  df.ord.bet.ancient.tmp[df.ord.bet.ancient.tmp$IDs == i,"IDs_ranks"] <- IDs_rank[IDs_rank$IDs == i, "Rank_ancient"]
}

# reoder the factor ID_ranks plot it
df.ord.bet.modern.trick <- df.ord.bet.modern.tmp[order(as.numeric(df.ord.bet.modern.tmp$IDs)),]
df.ord.bet.modern.trick$IDs_ranks <- factor(df.ord.bet.modern.trick$IDs_ranks, unique(df.ord.bet.modern.trick$IDs_ranks))

# reoder the factor ID_ranks plot it
df.ord.bet.ancient.trick <- df.ord.bet.ancient.tmp[order(as.numeric(df.ord.bet.ancient.tmp$IDs)),]
df.ord.bet.ancient.trick$IDs_ranks <- factor(df.ord.bet.ancient.trick$IDs_ranks, unique(df.ord.bet.ancient.trick$IDs_ranks))


p1 <- ggplot(df.ord.bet.modern.trick, aes(x = value, y = IDs_ranks, fill = Metric)) +
  geom_boxplot(show.legend = FALSE) + 
  scale_fill_brewer(palette="Set3") + 
  scale_x_log10(name = element_blank()) + 
  facet_grid(Methods ~ Metric, scales = "free_y", space='free_y') +
  ylab(element_blank()) + 
  ggtitle("Gradient association (F-stat)\nfor modern DNA (log scale)") + 
  theme_light() + 
  theme(strip.text.y = element_blank(), strip.text.y.left = element_blank(), strip.background = element_blank(), strip.text.x = element_blank()) 


df.ord.bet.ancient.trick <- subset(df.ord.bet.ancient.trick, !df.ord.bet.ancient.trick$IDs_ranks %in% c("wrench_Spearman_UMAP (11)", "CSS_Canberra_UMAP (12)", "prop_Canberra_UMAP (13)")) ## ugly trick, as it seems not to work as expected above, we more rows than of 25 :( 

p3 <- ggplot(df.ord.bet.ancient.trick, aes(x = value, y = IDs_ranks, fill = Metric)) +
  geom_boxplot(show.legend = FALSE) + 
  scale_fill_brewer(palette="Set3") + 
  scale_x_log10(name = element_blank()) + 
  facet_grid(Methods ~ Metric, scales = "free_y", space='free_y') +
  ylab(element_blank()) + 
  ggtitle("Gradient association (F-stat)\nfor ancient DNA (log scale)") + 
  theme_light() + 
  theme(strip.text.y = element_blank(), strip.text.y.left = element_blank(), strip.background = element_blank(), strip.text.x = element_blank()) 


## prepare the bump 
IDs_rank_bump <- subset(IDs_rank, IDs_rank$IDs %in% unique(c(keep_modern, keep_ancient)))
IDs_df <- reshape2::melt(IDs_rank_bump) 
IDs_df$IDs[!IDs_df$IDs %in% bump_ids] <- NA

## fake another facet 
IDs_df$facet <- "bump"
IDs_df.fake <- data.frame(IDs = c("no.plot1", "no.plot2"), Rank_modern = c(NA, NA), Rank_ancient = c(NA,NA), 
                          variable = c("modern", "modern"), value = c(keep_show + 1000, keep_show + 1001)) ## // large number
IDs_df.fake$facet <- "fake"
IDs_df <- rbind(IDs_df, IDs_df.fake)

## remove additional rows above max
IDs_df$facet <- factor(IDs_df$facet, c("bump", "fake"))
IDs_df_keep <- IDs_df

## because we have the "fake" one with bray_nmds and clr_euc ;) + one other index
remov_modern  <-  abs(keep_show - length(IDs_df_keep$variable[IDs_df_keep$variable == "modern"])) - 3 
remov_ancient <- abs(keep_show - length(IDs_df_keep$variable[IDs_df_keep$variable == "ancient"])) 

## remove some after the first 10 (that we keep)
IDs_df_keep$Subset <- F
vec <- length(IDs_df_keep[IDs_df_keep$variable == "modern" & is.na(IDs_df_keep$IDs),"Subset"])
IDs_df_keep[IDs_df_keep$variable == "modern" & is.na(IDs_df_keep$IDs),"Subset"][vec:(vec - remov_modern)] <- T
##vec <- length(IDs_df_keep[IDs_df_keep$variable == "ancient" & is.na(IDs_df_keep$IDs),"Subset"])
IDs_df_keep <- IDs_df_keep[order(IDs_df_keep$variable, IDs_df_keep$value, decreasing = c(T,F)),]
IDs_df_keep[IDs_df_keep$variable == "ancient" & is.na(IDs_df_keep$IDs),"Subset"][vec:(vec - remov_modern)] <- T
#IDs_df_keep[IDs_df_keep$variable == "ancient" & is.na(IDs_df_keep$IDs),"Subset"][1:remov_ancient] <- T

IDs_df_keep <- subset(IDs_df_keep, IDs_df_keep$Subset == F)
## tweaking the value 
# if one NA has higher value than 

IDs_df_keep[IDs_df_keep$variable == "modern","value"]  <- rank(IDs_df_keep[IDs_df_keep$variable == "modern","value"])
IDs_df_keep[IDs_df_keep$variable == "ancient","value"] <- rank(IDs_df_keep[IDs_df_keep$variable == "ancient","value"])

IDs_df_keep$value <- factor(IDs_df_keep$value, sort(unique(IDs_df_keep$value), decreasing = T))
IDs_df_keep$facet <- factor(IDs_df_keep$facet, unique(IDs_df_keep$facet))
IDs_df_keep$IDs <- factor(IDs_df_keep$IDs, unique(keep_ancient, keep_modern))

## get colors 
mycol <- scales::viridis_pal()(nrow(subset(IDs_df_keep, !is.na(IDs_df_keep$IDs)))/2)
mylev <- levels(IDs_df_keep$IDs)[levels(IDs_df_keep$IDs) %in% bump_ids]

# mycol <- paletteer::paletteer_c("nationalparkcolors::Acadia")(nrow(subset(IDs_df_keep, !is.na(IDs_df_keep$IDs)))/2)
# mylev <- levels(IDs_df_keep$IDs)[levels(IDs_df_keep$IDs) %in% bump_ids]
# 
# n_colors <- nrow(subset(IDs_df_keep, !is.na(IDs_df_keep$IDs))) / 2
# base_palette <- RColorBrewer::brewer.pal(9, "RdYlBu")  # use max allowed explicitly
# mycol <- colorRampPalette(base_palette)(n_colors)


p2 <- ggplot() + 
  geom_point(data= IDs_df_keep, aes(x = variable, y = value), color = "black", alpha = 0, show.legend = F) + 
  geom_point(data= IDs_df_keep[!is.na(IDs_df_keep$IDs),], aes(x = variable, y = value, color = IDs), show.legend = F) + 
  geom_bump(data= IDs_df_keep[!is.na(IDs_df_keep$IDs),], aes(x = variable, y = value, color = IDs), show.legend = F) + 
  scale_color_manual(values = c(rev(mycol), "white", "white", "white")) + 
  scale_x_discrete(expand = c(.015, .015)) +
  facet_grid(facet ~ ., scales = "free_y", space = "free_y") +
  theme_void() + 
  theme(strip.text.y = element_blank(), strip.text.y.left = element_blank(), strip.background = element_blank(), strip.text.x = element_blank()) #, axis.text.x = element_text(size=6))

p1 + p2 + p3 + plot_layout(widths = c(1,0.5,1), nrow = 1)

ggsave(paste0(path.exp, "Fig3A_gradient_02_best_norm.betadiv.ord_bump_cond", cond, ".pdf"), width = 10, height = 5)


######################################################################### //
## 7. Plot best norm for ASV based supervised classification (CV) and transfer accuracy (KNN + RF) ####

#### normalization (ASV counts)
df_plot <- score.asv.cv.transfer
df_plot$ML <- as.character(df_plot$Metric)
df_plot$ML[grep("KNN", df_plot$ML)] <- "KNN"
df_plot$ML[grep("RF", df_plot$ML)] <- "RF"
df_plot$Task <- "All"
df_plot$Task[c(grep("ancient 1", df_plot$Metric), grep("ancient 2", df_plot$Metric), grep("ancient 3", df_plot$Metric))] <- "DNA states"

df_plot <- subset(df_plot, df_plot$Task %in% c("All"))
df_plot$Metric <- gsub(' RF ', ' ', df_plot$Metric)
df_plot$Metric <- gsub(' KNN ', ' ', df_plot$Metric)

df_plot$Metric <- gsub('ASV-based CV score\nfor', 'CV rmse\n', df_plot$Metric)
df_plot$Metric <- gsub('ASV-based transfer accuracy', 'Transfer\nrmse', df_plot$Metric)
df_plot$Metric <- gsub('Loss in cv accuracy', 'Change in\nCV rmse', df_plot$Metric)

## storing for later
df.best.norm <- df_plot

ggplot(df_plot, aes(x=value, y=IDs, fill = Metric)) + 
  geom_boxplot(show.legend = FALSE) + 
  scale_fill_brewer(palette="Set3") + 
  facet_grid(ML ~ Metric)

# reorder metric factor 
df_plot$Metric <- factor(df_plot$Metric, c("CV rmse\n modern DNA", 
                                           "CV rmse\n ancient DNA",
                                           "Change in\nCV rmse",
                                           "Transfer\nrmse"))
#"Transfer rmse (ancient 1)",
#"Transfer rmse (ancient 2)",
#"Transfer rmse (ancient 3)"))

## we split for each ML method to sort by decreasing "transfer rmse" 
df_plot_knn <- subset(df_plot, df_plot$ML == "KNN")
df_plot_knn.sort <- subset(df_plot_knn, df_plot_knn$Metric == "Transfer\nrmse")
df_plot_knn.sort.median <- aggregate(df_plot_knn.sort$value, by = list(df_plot_knn.sort$IDs), FUN = median)
df_plot_knn.sort.mean <- aggregate(df_plot_knn.sort$value, by = list(df_plot_knn.sort$IDs), FUN = mean)
df_plot_knn.sort <- df_plot_knn.sort.median[order(df_plot_knn.sort.median$x, df_plot_knn.sort.mean$x, decreasing = c(F,F)),]

## and order them
df_plot_knn$IDs <- factor(df_plot_knn$IDs, df_plot_knn.sort$Group.1)
## 
df_plot_knn <- df_plot_knn[order(df_plot_knn$IDs, decreasing = F),]
df_plot_knn$ID_ranks <- NA
cpt <- 1
for (i in unique(df_plot_knn$IDs)) {
  df_plot_knn[df_plot_knn$IDs == i,"ID_ranks"] <- paste0(i, " (",cpt,")")
  cpt <- cpt + 1
}
df_plot_knn$ID_ranks <- factor(df_plot_knn$ID_ranks, rev(unique(df_plot_knn$ID_ranks)))


## RF
df_plot_rf <- subset(df_plot, df_plot$ML == "RF")
df_plot_rf.sort <- subset(df_plot_rf, df_plot_rf$Metric == "Transfer\nrmse")
df_plot_rf.sort.median <- aggregate(df_plot_rf.sort$value, by = list(df_plot_rf.sort$IDs), FUN = median)
df_plot_rf.sort.mean <- aggregate(df_plot_rf.sort$value, by = list(df_plot_rf.sort$IDs), FUN = mean)
df_plot_rf.sort <- df_plot_rf.sort.median[order(df_plot_rf.sort.median$x, df_plot_rf.sort.mean$x, decreasing = c(F,F)),]
## and order them
df_plot_rf$IDs <- factor(df_plot_rf$IDs, df_plot_rf.sort$Group.1)

## 
df_plot_rf <- df_plot_rf[order(df_plot_rf$IDs, decreasing = F),]
df_plot_rf$ID_ranks <- NA
cpt <- 1
for (i in unique(df_plot_rf$IDs)) {
  df_plot_rf[df_plot_rf$IDs == i,"ID_ranks"] <- paste0(i, " (",cpt,")")
  cpt <- cpt + 1
}
df_plot_rf$ID_ranks <- factor(df_plot_rf$ID_ranks, rev(unique(df_plot_rf$ID_ranks)))


p_knn <- ggplot(df_plot_knn, aes(x=value, y=ID_ranks, fill = Metric)) + 
  geom_boxplot(show.legend = FALSE) + 
  scale_fill_brewer(palette="Set3") + 
  scale_x_continuous(limits = range(c(df_plot_knn$value, df_plot_rf$value))) +  
  #                   breaks = c(0,0.25,0.5,0.75,1),
  #                   labels = c(0,0.25,0.5,0.75,1)) + 
  facet_grid(~ Metric) + xlab("KNN rmse") + 
  theme_light() + 
  theme(axis.title.y = element_blank()) #, axis.text.x = element_text(size=6))


p_rf <- ggplot(df_plot_rf, aes(x=value, y=ID_ranks, fill = Metric)) + 
  geom_boxplot(show.legend = FALSE) + 
  scale_fill_brewer(palette="Set3") + 
  scale_x_continuous(limits = range(c(df_plot_knn$value, df_plot_rf$value))) +  
  #                   breaks = c(0,0.25,0.5,0.75,1),
  #                   labels = c(0,0.25,0.5,0.75,1)) + 
  facet_grid(~ Metric) + xlab("RF rmse") + 
  theme_light() + 
  theme(axis.title.y = element_blank()) 

p_rf + p_knn + plot_annotation(tag_levels = "A") 

ggsave(paste0(path.exp, "Fig4_gradient_03_asv.CV.transfer_cond", cond, ".pdf"), width = 13, height = 3)

######################################################################### //
## 8. Plot norm-betadiv-ordination combinations for ordination based supervised classification (CV) and transfer accuracy (KNN + RF) ####


#### normalization (ASV counts)
df_plot <- score.ord.cv.transfer
df_plot$ML <- as.character(df_plot$Metric)
df_plot$ML[grep("KNN", df_plot$ML)] <- "KNN"
df_plot$ML[grep("RF", df_plot$ML)] <- "RF"
df_plot$Task <- "All"
df_plot$Task[c(grep("ancient 1", df_plot$Metric), grep("ancient 2", df_plot$Metric), grep("ancient 3", df_plot$Metric))] <- "DNA states"

df_plot <- subset(df_plot, df_plot$Task %in% c("All"))
df_plot$Metric <- gsub(' RF ', ' ', df_plot$Metric)
df_plot$Metric <- gsub(' KNN ', ' ', df_plot$Metric)

df_plot$Metric <- gsub('Ordination-based CV score\nfor', 'CV rmse\n', df_plot$Metric)
df_plot$Metric <- gsub('Ordination-based transfer accuracy', 'Transfer\nrmse', df_plot$Metric)
df_plot$Metric <- gsub('Loss in cv accuracy', 'Change in\nCV rmse', df_plot$Metric)

#ggplot(df_plot[df_plot$ML == "KNN",], aes(x=value, y=IDs, fill = Metric)) + 
#  geom_boxplot(show.legend = FALSE) + 
#  scale_fill_brewer(palette="Set3") + 
#  facet_grid(ML ~ Metric)

# reorder metric factor 
df_plot$Metric <- factor(df_plot$Metric, c("CV rmse\n modern DNA", 
                                           "CV rmse\n ancient DNA",
                                           "Change in\nCV rmse",
                                           "Transfer\nrmse"))
#"Transfer accuracy (ancient 1)",
#"Transfer accuracy (ancient 2)",
#"Transfer accuracy (ancient 3)"))

## we split for each ML method to sort by decreasing "transfer accuracy" 
df_plot_knn <- subset(df_plot, df_plot$ML == "KNN")
df_plot_knn.sort <- subset(df_plot_knn, df_plot_knn$Metric == "Transfer\nrmse")
df_plot_knn.sort.median <- aggregate(df_plot_knn.sort$value, by = list(df_plot_knn.sort$IDs), FUN = median)
df_plot_knn.sort.mean <- aggregate(df_plot_knn.sort$value, by = list(df_plot_knn.sort$IDs), FUN = mean)
df_plot_knn.sort <- df_plot_knn.sort.median[order(df_plot_knn.sort.median$x, df_plot_knn.sort.mean$x, decreasing = c(F,F)),]

## and order them
df_plot_knn$IDs <- factor(df_plot_knn$IDs, rev(df_plot_knn.sort$Group.1))
df_plot_knn$Standard <- "NS"
df_plot_knn$Standard[df_plot_knn$IDs %in% c("prop_Bray_NMDS", "clr_Euc_PCoA")] <- "S"

## and order them
df_plot_knn <- df_plot_knn[order(df_plot_knn$IDs, decreasing = T),]
df_plot_knn$ID_ranks <- NA
cpt <- 1
for (i in unique(df_plot_knn$IDs)) {
  df_plot_knn[df_plot_knn$IDs == i,"ID_ranks"] <- paste0(i, " (",cpt,")")
  cpt <- cpt + 1
}
df_plot_knn$ID_ranks <- factor(df_plot_knn$ID_ranks, rev(unique(df_plot_knn$ID_ranks)))

## keep top 20 (and add Bray Curtis_NMDS and clr_PCoA)
IDs_top <- c(df_plot_knn.sort$Group.1[1:15], "prop_Bray_NMDS", "clr_Euc_PCoA")
df_plot_knn.top <- subset(df_plot_knn, df_plot_knn$IDs %in% IDs_top)


## RF
df_plot_rf <- subset(df_plot, df_plot$ML == "RF")
df_plot_rf.sort <- subset(df_plot_rf, df_plot_rf$Metric == "Transfer\nrmse")
df_plot_rf.sort.median <- aggregate(df_plot_rf.sort$value, by = list(df_plot_rf.sort$IDs), FUN = median)
df_plot_rf.sort.mean <- aggregate(df_plot_rf.sort$value, by = list(df_plot_rf.sort$IDs), FUN = mean)
df_plot_rf.sort <- df_plot_rf.sort.median[order(df_plot_rf.sort.median$x, df_plot_rf.sort.mean$x, decreasing = c(F,F)),]

## and order them
df_plot_rf$IDs <- factor(df_plot_rf$IDs, rev(df_plot_rf.sort$Group.1))
df_plot_rf$Standard <- "NS"
df_plot_rf$Standard[df_plot_rf$IDs %in% c("prop_Bray_NMDS", "clr_Euc_PCoA")] <- "S"

## and order them
df_plot_rf <- df_plot_rf[order(df_plot_rf$IDs, decreasing = T),]
df_plot_rf$ID_ranks <- NA
cpt <- 1
for (i in unique(df_plot_rf$IDs)) {
  df_plot_rf[df_plot_rf$IDs == i,"ID_ranks"] <- paste0(i, " (",cpt,")")
  cpt <- cpt + 1
}
df_plot_rf$ID_ranks <- factor(df_plot_rf$ID_ranks, rev(unique(df_plot_rf$ID_ranks)))

## keep top 20 (and add Bray Curtis_NMDS and clr_PCoA)
IDs_top <- c(df_plot_rf.sort$Group.1[1:15], "prop_Bray_NMDS", "clr_Euc_PCoA")
df_plot_rf.top <- subset(df_plot_rf, df_plot_rf$IDs %in% IDs_top)




p_knn <- ggplot(df_plot_knn.top, aes(x=value, y=ID_ranks, fill = Metric)) + 
  geom_boxplot(show.legend = FALSE) + 
  scale_fill_brewer(palette="Set3") + 
  scale_x_continuous(limits = range(c(df_plot_knn$value, df_plot_rf$value))) + 
  facet_grid(Standard ~ Metric, scales = "free", space='free_y') + 
  theme_light() + xlab("KNN algorithm") +
  theme(axis.title.y = element_blank(), strip.text.y = element_blank(), strip.text.y.left = element_blank()) #, axis.text.x = element_text(size=6))


p_rf <- ggplot(df_plot_rf.top, aes(x=value, y=ID_ranks, fill = Metric)) + 
  geom_boxplot(show.legend = FALSE) + 
  scale_fill_brewer(palette="Set3") + 
  scale_x_continuous(limits = range(c(df_plot_knn$value, df_plot_rf$value))) + 
  facet_grid(Standard ~ Metric, scales = "free_y", space='free_y') + xlab("Accuracy") + 
  theme_light() + xlab("RF algorithm") + 
  theme(axis.title.y = element_blank(), 
        strip.text.y = element_blank(), strip.text.y.left = element_blank()) 

p_rf + p_knn + plot_annotation(tag_levels = "A") 

ggsave(paste0(path.exp, "Fig5_cluster_04_ord.CV.transfer_cond", cond, ".pdf"), width = 13, height = 4)



######################################################################### //
## 9. Get best 5 methods for both ASV and ORD and compare as function of aDNA effect size ####

#### normalization (ASV)
df.best.norm <- score.asv.cv.transfer
df.best.norm$ML <- as.character(df.best.norm$Metric)
df.best.norm$ML[grep("KNN", df.best.norm$ML)] <- "KNN"
df.best.norm$ML[grep("RF", df.best.norm$ML)] <- "RF"
df.best.norm$Task <- "All"
df.best.norm$Task[c(grep("ancient 1", df.best.norm$Metric), grep("ancient 2", df.best.norm$Metric), grep("ancient 3", df.best.norm$Metric))] <- "Ancient DNA\neffect size"
## subset to all prediction pooled together (sorting after)
df.best.norm.all <- subset(df.best.norm, df.best.norm$Task %in% c("All"))
## now focus on aDNA effect sizes  
df.best.norm.size <- subset(df.best.norm, df.best.norm$Task %in% c("Ancient DNA\neffect size"))
df.best.norm.size$Metric <- gsub(' RF ', ' ', df.best.norm.size$Metric)
df.best.norm.size$Metric <- gsub(' KNN ', ' ', df.best.norm.size$Metric)
df.best.norm.size$Metric <- gsub('ASV-based CV score\nfor', 'CV rmse\n', df.best.norm.size$Metric)
df.best.norm.size$Metric <- gsub('ASV-based transfer accuracy', 'Transfer rmse', df.best.norm.size$Metric)
df.best.norm.size$Metric <- gsub('Loss in cv accuracy', 'Change in CV rmse', df.best.norm.size$Metric)
## for each ML method
df.best.norm.all.knn <- subset(df.best.norm.all, df.best.norm.all$ML == "KNN")
df.best.norm.all.rf  <- subset(df.best.norm.all, df.best.norm.all$ML == "RF")
df.best.norm.size.knn <- subset(df.best.norm.size, df.best.norm.size$ML == "KNN")
df.best.norm.size.rf  <- subset(df.best.norm.size, df.best.norm.size$ML == "RF")

### sort 5 best norm for transfer rmse
df.best.norm.all.knn.agg <- aggregate(df.best.norm.all.knn$value, by=list(df.best.norm.all.knn$IDs), FUN = median) 
df.best.norm.knn.5 <- head(df.best.norm.all.knn.agg$Group.1[order(df.best.norm.all.knn.agg$x,decreasing = F)], 5)
df.best.norm.all.rf.agg <- aggregate(df.best.norm.all.rf$value, by=list(df.best.norm.all.rf$IDs), FUN = median) 
df.best.norm.rf.5 <- head(df.best.norm.all.rf.agg$Group.1[order(df.best.norm.all.rf.agg$x,decreasing = F)], 5)

### Fetch the aDNA effect size data for these 
df.best.norm.size.knn.5 <- df.best.norm.size.knn[df.best.norm.size.knn$IDs %in% df.best.norm.knn.5,]
df.best.norm.size.knn.5$Metric <- gsub("Transfer rmse (ancient 1)", "25%", df.best.norm.size.knn.5$Metric, fixed = TRUE)
df.best.norm.size.knn.5$Metric <- gsub("Transfer rmse (ancient 2)", "50%", df.best.norm.size.knn.5$Metric, fixed = TRUE)
df.best.norm.size.knn.5$Metric <- gsub("Transfer rmse (ancient 3)", "75%", df.best.norm.size.knn.5$Metric, fixed = TRUE)
# some cosmetic for plotting
df.best.norm.size.knn.5$IDs <- factor(df.best.norm.size.knn.5$IDs, df.best.norm.knn.5)
df.best.norm.size.knn.5$Metric <- factor(df.best.norm.size.knn.5$Metric, c("75%", "50%", "25%"))

### boxplot of transfer rmse 
p.best.norm.size.knn.5 <- ggplot(df.best.norm.size.knn.5, aes(x = value, y = IDs, fill = Metric)) +
  geom_boxplot() + # show.legend = F
  scale_x_continuous(breaks = c(0,0.1,0.2,0.3,0.4,0.5),
                     labels = c(0,0.1,0.2,0.3,0.4,0.5), limits = c(0,0.5)) + 
  scale_y_discrete(limits = rev) + 
  #geom_jitter(show.legend = FALSE, aes(fill = Metric), shape = 21, size = .6, stroke = .1, height = 0) +
  scale_fill_brewer(palette="OrRd", direction = -1) +
  labs(x = "KNN transfer rmse", fill = "ancient DNA\neffect size") +
  theme_light() + theme(axis.title.y = element_blank()) +
  guides(fill = guide_legend(reverse = TRUE))


# RF
df.best.norm.size.rf.5 <- df.best.norm.size.rf[df.best.norm.size.rf$IDs %in% df.best.norm.rf.5,]
df.best.norm.size.rf.5$Metric <- gsub("Transfer rmse (ancient 1)", "25%", df.best.norm.size.rf.5$Metric, fixed = TRUE)
df.best.norm.size.rf.5$Metric <- gsub("Transfer rmse (ancient 2)", "50%", df.best.norm.size.rf.5$Metric, fixed = TRUE)
df.best.norm.size.rf.5$Metric <- gsub("Transfer rmse (ancient 3)", "75%", df.best.norm.size.rf.5$Metric, fixed = TRUE)
# some cosmetic for plotting
df.best.norm.size.rf.5$IDs <- factor(df.best.norm.size.rf.5$IDs, df.best.norm.rf.5)
df.best.norm.size.rf.5$Metric <- factor(df.best.norm.size.rf.5$Metric, c("75%", "50%", "25%"))

### boxplot of transfer rmse 
p.best.norm.size.rf.5 <- ggplot(df.best.norm.size.rf.5, aes(x = value, y = IDs, fill = Metric)) +
  geom_boxplot() + # show.legend = F
  scale_x_continuous(breaks = c(0,0.1,0.2,0.3,0.4,0.5),
                     labels = c(0,0.1,0.2,0.3,0.4,0.5), limits = c(0,0.5)) + 
  scale_y_discrete(limits = rev) + 
  #geom_jitter(show.legend = FALSE, aes(fill = Metric), shape = 21, size = .6, stroke = .1, height = 0) +
  scale_fill_brewer(palette="OrRd", direction = -1) +
  labs(x = "RF transfer rmse", y="Composition-based transfer", fill = "ancient DNA\neffect size") +
  theme_light() + 
  guides(fill = guide_legend(reverse = TRUE))

p1 <- p.best.norm.size.knn.5 / p.best.norm.size.rf.5 + plot_layout(guides = "collect") + 
  plot_annotation(title = "ASV-based transfer",  theme = theme(plot.title = element_text(hjust = 0.5))) 


#### ordination based transfer (ord)
df.best.ord <- score.ord.cv.transfer
df.best.ord$ML <- as.character(df.best.ord$Metric)
df.best.ord$ML[grep("KNN", df.best.ord$ML)] <- "KNN"
df.best.ord$ML[grep("RF", df.best.ord$ML)] <- "RF"
df.best.ord$Task <- "All"
df.best.ord$Task[c(grep("ancient 1", df.best.ord$Metric), grep("ancient 2", df.best.ord$Metric), grep("ancient 3", df.best.ord$Metric))] <- "Ancient DNA\neffect size"
## subset to all prediction pooled together (sorting after)
df.best.ord.all <- subset(df.best.ord, df.best.ord$Task %in% c("All"))
## now focus on aDNA effect sizes  
df.best.ord.size <- subset(df.best.ord, df.best.ord$Task %in% c("Ancient DNA\neffect size"))
df.best.ord.size$Metric <- gsub(' RF ', ' ', df.best.ord.size$Metric)
df.best.ord.size$Metric <- gsub(' KNN ', ' ', df.best.ord.size$Metric)
df.best.ord.size$Metric <- gsub('Ordination-based CV score\nfor', 'CV rmse\n', df.best.ord.size$Metric)
df.best.ord.size$Metric <- gsub('Ordination-based transfer accuracy', 'Transfer rmse', df.best.ord.size$Metric)
df.best.ord.size$Metric <- gsub('Loss in cv accuracy', 'Change in CV rmse', df.best.ord.size$Metric)
## for each ML method
df.best.ord.all.knn <- subset(df.best.ord.all, df.best.ord.all$ML == "KNN" & df.best.ord.all$Metric == "Ordination-based KNN transfer accuracy")
df.best.ord.all.rf  <- subset(df.best.ord.all, df.best.ord.all$ML == "RF" & df.best.ord.all$Metric == "Ordination-based RF transfer accuracy")
df.best.ord.size.knn <- subset(df.best.ord.size, df.best.ord.size$ML == "KNN")
df.best.ord.size.rf  <- subset(df.best.ord.size, df.best.ord.size$ML == "RF")

### sort 5 best ord for transfer accuracy
df.best.ord.all.knn.agg <- aggregate(df.best.ord.all.knn$value, by=list(df.best.ord.all.knn$IDs), FUN = median) 
df.best.ord.knn.5 <- head(df.best.ord.all.knn.agg$Group.1[order(df.best.ord.all.knn.agg$x,decreasing = F)], 5)
df.best.ord.all.rf.agg <- aggregate(df.best.ord.all.rf$value, by=list(df.best.ord.all.rf$IDs), FUN = median) 
df.best.ord.rf.5 <- head(df.best.ord.all.rf.agg$Group.1[order(df.best.ord.all.rf.agg$x,decreasing = F)], 5)

### Fetch the aDNA effect size data for these 
df.best.ord.size.knn.5 <- df.best.ord.size.knn[df.best.ord.size.knn$IDs %in% df.best.ord.knn.5,]
df.best.ord.size.knn.5$Metric <- gsub("Transfer rmse (ancient 1)", "25%", df.best.ord.size.knn.5$Metric, fixed = TRUE)
df.best.ord.size.knn.5$Metric <- gsub("Transfer rmse (ancient 2)", "50%", df.best.ord.size.knn.5$Metric, fixed = TRUE)
df.best.ord.size.knn.5$Metric <- gsub("Transfer rmse (ancient 3)", "75%", df.best.ord.size.knn.5$Metric, fixed = TRUE)
# some cosmetic for plotting
df.best.ord.size.knn.5$IDs <- factor(df.best.ord.size.knn.5$IDs, df.best.ord.knn.5)
levels(df.best.ord.size.knn.5$IDs) <- gsub("_", "\n", levels(df.best.ord.size.knn.5$IDs))
df.best.ord.size.knn.5$Metric <- factor(df.best.ord.size.knn.5$Metric, c("75%", "50%", "25%"))

### boxplot of transfer accuracy 
p.best.ord.size.knn.5 <- ggplot(df.best.ord.size.knn.5, aes(x = value, y = IDs, fill = Metric)) +
  geom_boxplot() + # show.legend = F
  scale_x_continuous(breaks = c(0,0.1,0.2,0.3,0.4,0.5),
                     labels = c(0,0.1,0.2,0.3,0.4,0.5), limits = c(0,0.5)) + 
  scale_y_discrete(limits = rev) + 
  #geom_jitter(show.legend = FALSE, aes(fill = Metric), shape = 21, size = .6, stroke = .1, height = 0) +
  scale_fill_brewer(palette="OrRd", direction = -1) + 
  labs(x = "KNN transfer rmse", fill = "ancient DNA\neffect size") +
  theme_light() + theme(axis.title.y = element_blank()) +
  guides(fill = guide_legend(reverse = TRUE))


# RF
df.best.ord.size.rf.5 <- df.best.ord.size.rf[df.best.ord.size.rf$IDs %in% df.best.ord.rf.5,]
df.best.ord.size.rf.5$Metric <- gsub("Transfer rmse (ancient 1)", "25%", df.best.ord.size.rf.5$Metric, fixed = TRUE)
df.best.ord.size.rf.5$Metric <- gsub("Transfer rmse (ancient 2)", "50%", df.best.ord.size.rf.5$Metric, fixed = TRUE)
df.best.ord.size.rf.5$Metric <- gsub("Transfer rmse (ancient 3)", "75%", df.best.ord.size.rf.5$Metric, fixed = TRUE)
# some cosmetic for plotting
df.best.ord.size.rf.5$IDs <- factor(df.best.ord.size.rf.5$IDs, df.best.ord.rf.5)
levels(df.best.ord.size.rf.5$IDs) <- gsub("_", "\n", levels(df.best.ord.size.rf.5$IDs))
df.best.ord.size.rf.5$Metric <- factor(df.best.ord.size.rf.5$Metric, c("75%", "50%", "25%"))
#df.best.ord.size.rf.5$Metric <- factor(df.best.ord.size.rf.5$Metric, c("25%", "50%", "75%"))

### boxplot of transfer rmse 
p.best.ord.size.rf.5 <- ggplot(df.best.ord.size.rf.5, aes(x = value, y = IDs, fill = Metric)) +
  geom_boxplot() + # show.legend = F
  scale_x_continuous(breaks = c(0,0.1,0.2,0.3,0.4,0.5),
                     labels = c(0,0.1,0.2,0.3,0.4,0.5), limits = c(0,0.5)) + 
  scale_y_discrete(limits = rev) + 
  #geom_jitter(show.legend = FALSE, aes(fill = Metric), shape = 21, size = .6, stroke = .1, height = 0) +
  scale_fill_brewer(palette="OrRd", direction = -1) +
  labs(x = "RF transfer rmse", y="Ordination-based transfer", fill = "ancient DNA\neffect size") +
  theme_light() + 
  guides(fill = guide_legend(reverse = TRUE))

p2 <- p.best.ord.size.knn.5 / p.best.ord.size.rf.5 + plot_layout(guides = "collect") + 
  plot_annotation(title = "Ordination-based transfer",  theme = theme(plot.title = element_text(hjust = 0.5))) 


p.best.norm.size.rf.5 + p.best.norm.size.knn.5 + p.best.ord.size.rf.5 + p.best.ord.size.knn.5 + 
  plot_layout(ncol = 4, nrow = 1, guides = "collect") + plot_annotation(tag_levels = c("A"))

ggsave(paste0(path.exp, "Fig6_gradient_05_transfer.ancient.effect.size_cond", cond, ".pdf"), width = 13, height = 3)


#### Combine the score of the top 5 for each ASV/ORD-RF/KNN combinations
df.best.ord.size.rf.5$Combined <- "Ordination-based transfer (RF)"
df.best.ord.size.knn.5$Combined <- "Ordination-based transfer (KNN)"
df.best.norm.size.rf.5$Combined <- "ASV-based transfer (RF)"
df.best.norm.size.knn.5$Combined <- "ASV-based transfer (KNN)"
columns <- colnames(df.best.ord.size.knn.5)[colnames(df.best.ord.size.knn.5) %in% colnames(df.best.norm.size.knn.5)]

df.best.combined <- rbind(df.best.ord.size.rf.5[,columns], df.best.ord.size.knn.5[,columns], df.best.norm.size.rf.5[,columns], df.best.norm.size.knn.5[,columns])
my_comparisons <- list( c("Ordination-based transfer (RF)","Ordination-based transfer (KNN)"),
                        c("Ordination-based transfer (RF)","ASV-based transfer (RF)"),
                        c("Ordination-based transfer (RF)","ASV-based transfer (KNN)"),
                        c("Ordination-based transfer (KNN)","ASV-based transfer (RF)"),
                        c("Ordination-based transfer (KNN)","ASV-based transfer (KNN)"),
                        c("ASV-based transfer (KNN)","ASV-based transfer (RF)"))

df.best.combined$Metric <- factor(df.best.combined$Metric, c("25%", "50%", "75%"))
df.best.combined$Combined <- factor(df.best.combined$Combined, unique(rev(df.best.combined$Combined)))

p <- ggplot(df.best.combined, aes(y = value, x=Combined, fill = Combined)) +
  geom_boxplot() + # show.legend = F
  #ylim(c(0,1)) + 
  #scale_x_discrete(limits = rev) + 
  stat_summary(fun.y=mean, geom="point", shape=20, size=2, color="red", fill="red") +
  scale_fill_brewer(palette="Set3") + 
  labs(x = element_blank(), y = "Transfer rmse", fill = "Transfer function approach") +
  theme_light() + theme(axis.text.x = element_blank()) + 
  facet_wrap(.~Metric, scales = "free_x") 

p + stat_compare_means(comparisons = my_comparisons, label = "p.signif")

## a bit too messy, trying with letters
df.best.combined$Combined <- gsub("-", "_", df.best.combined$Combined)
df <- df.best.combined[df.best.combined$Metric == "25%",]
mod <- aov(value ~ Combined,  data = df.best.combined[df.best.combined$Metric == "25%",])
tuk <- TukeyHSD(mod, conf.level=.95)
letter.code25 <-multcompView::multcompLetters4(mod, tuk)
letter.code25 <- letter.code25$Combined$Letters
names(letter.code25) <- gsub("_", "-", names(letter.code25) )
#
mod <- aov(value ~ Combined,  data = df.best.combined[df.best.combined$Metric == "50%",])
tuk <- TukeyHSD(mod, conf.level=.95)
letter.code50 <-multcompView::multcompLetters4(mod, tuk)
letter.code50 <- letter.code50$Combined$Letters
names(letter.code50) <- gsub("_", "-", names(letter.code50) )
#
mod <- aov(value ~ Combined,  data = df.best.combined[df.best.combined$Metric == "75%",])
tuk <- TukeyHSD(mod, conf.level=.95)
letter.code75 <-multcompView::multcompLetters4(mod, tuk)
letter.code75 <- letter.code75$Combined$Letters
names(letter.code75) <- gsub("_", "-", names(letter.code75) )

letter.code25 <- letter.code25[c("ASV-based transfer (KNN)", "ASV-based transfer (RF)", "Ordination-based transfer (KNN)", "Ordination-based transfer (RF)")]
letter.code50 <- letter.code50[c("ASV-based transfer (KNN)", "ASV-based transfer (RF)", "Ordination-based transfer (KNN)", "Ordination-based transfer (RF)")]
letter.code75 <- letter.code75[c("ASV-based transfer (KNN)", "ASV-based transfer (RF)", "Ordination-based transfer (KNN)", "Ordination-based transfer (RF)")]

### 
dat_text <- data.frame(
  label = c(letter.code25, letter.code50, letter.code75),
  Metric   = c(rep("25%", 4), rep("50%",4), rep("75%",4)),
  x     = c(names(letter.code25), names(letter.code25), names(letter.code25)),
  y     = c(.52)
)

p + geom_text(data = dat_text, mapping = aes(x = x, y = y, label = label), inherit.aes = F)


ggsave(paste0(path.exp, "Fig7_gradient_06_combined.transfer.ancient.effect.size_cond", cond, ".pdf"), width = 7, height = 3)


######################################################################### //
## 10. Supp figure . top 20 per ordination . and betadispersion differences ####


df.ord.tmp <- rbind(score.ord.cv.transfer[,colnames(df.ord)], df.ord)
df.ord.tmp$subset <- paste0(df.ord.tmp$Metric, "_", df.ord.tmp$DNA) 
df.ord.tmp <- subset(df.ord.tmp, df.ord.tmp$subset != "Comm. separation (F-stat)_modern")

df.ord.tmp$ML <- "Other" 
df.ord.tmp$ML[grep("KNN", df.ord.tmp$Metric)] <- "KNN"
df.ord.tmp$ML[grep("RF", df.ord.tmp$Metric)] <- "RF"
## for KNN only (by exclusion to keep other metrics that do not have the ML model in their names)
df_knn <- subset(df.ord.tmp, df.ord.tmp$ML != "RF")
df_knn <- subset(df_knn, df_knn$Metric %in% c("Comm. separation (F-stat)",
                                              "DNA states separation (F-stat)",
                                              "Diff. DNA betadispersion (F-stat)",
                                              "Ordination-based KNN CV score\nfor modern DNA",
                                              "Ordination-based KNN CV score\nfor ancient DNA",
                                              "Ordination-based KNN transfer accuracy"))

df_knn$Metric <- gsub("Ordination-based ", "", df_knn$Metric)
df_knn$Metric <- factor(df_knn$Metric, c("Comm. separation (F-stat)",
                                         "DNA states separation (F-stat)",
                                         "Diff. DNA betadispersion (F-stat)",
                                         "KNN CV score\nfor modern DNA",
                                         "KNN CV score\nfor ancient DNA",
                                         "KNN transfer accuracy"))

### top 20 per ordination methods
top <- 20

## NMDS
df_nmds <- df_knn[df_knn$ordination == "NMDS",]
df_sort <- subset(df_nmds, df_nmds$Metric == "KNN transfer accuracy")
df_sort <- aggregate(df_sort$value, by = list(df_sort$IDs), FUN = median)
df_sort <- df_sort[order(df_sort$x, decreasing = F),"Group.1"][1:top]
df_nmds <- df_nmds[df_nmds$IDs %in% df_sort,]
df_nmds$IDs <- factor(df_nmds$IDs, rev(df_sort))
## PCoA
df_pcoa <- df_knn[df_knn$ordination == "PCoA",]
df_sort <- subset(df_pcoa, df_pcoa$Metric == "KNN transfer accuracy")
df_sort <- aggregate(df_sort$value, by = list(df_sort$IDs), FUN = median)
df_sort <- df_sort[order(df_sort$x, decreasing = F),"Group.1"][1:top]
df_pcoa <- df_pcoa[df_pcoa$IDs %in% df_sort,]
df_pcoa$IDs <- factor(df_pcoa$IDs, rev(df_sort))
## tSNE
df_tsne <- df_knn[df_knn$ordination == "tSNE",]
df_sort <- subset(df_tsne, df_tsne$Metric == "KNN transfer accuracy")
df_sort <- aggregate(df_sort$value, by = list(df_sort$IDs), FUN = median)
df_sort <- df_sort[order(df_sort$x, decreasing = F),"Group.1"][1:top]
df_tsne <- df_tsne[df_tsne$IDs %in% df_sort,]
df_tsne$IDs <- factor(df_tsne$IDs, rev(df_sort))
## UMAP
df_umap <- df_knn[df_knn$ordination == "UMAP",]
df_sort <- subset(df_umap, df_umap$Metric == "KNN transfer accuracy")
df_sort <- aggregate(df_sort$value, by = list(df_sort$IDs), FUN = median)
df_sort <- df_sort[order(df_sort$x, decreasing = F),"Group.1"][1:top]
df_umap <- df_umap[df_umap$IDs %in% df_sort,]
df_umap$IDs <- factor(df_umap$IDs, rev(df_sort))

df_top <- rbind(df_nmds, df_pcoa, df_tsne, df_umap)
df_top$ordination <- factor(df_top$ordination, rev(unique(df_top$ordination)))

### boxplot of 20 best / ordination 
ggplot(df_top, aes(x = value, y = IDs, fill = Metric)) +
  geom_boxplot(show.legend = FALSE) + 
  scale_fill_brewer(palette="Set3") + 
  scale_x_sqrt(name = "") + 
  facet_grid(ordination ~ Metric, scale = "free") + ylab(element_blank()) + 
  theme_light() + theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust=1))

ggsave(paste0(path.exp, "FigureSX_gradient_08_aDNA.betadiv.top20.per.ord_cond", cond, ".pdf"), width = 14.7, height = 10)



