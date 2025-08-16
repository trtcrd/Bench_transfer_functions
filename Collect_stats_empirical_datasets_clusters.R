### Now real datasets - Clusters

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
#nsamples_all <- c(100, 200, 400) 
#nASVs_all    <- c(400, 2000, 4000) ## need repset of more than 6000 ASVs
#runs <- 30
CORES <- 6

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

### loading datasets

### From Nearing et al., 2022 - https://doi.org/10.1038/s41467-022-28034-z
datasets_bench <- c("ArctFire", "ArctFresh", "ArctTrans", "Ji_WTP", "sw_plastic_frere", "sed_plastic_hoellein", "wood_plastic_kesy", "glass_plastic", "sed_plastic_rosato", "sw_sed_detender", "seston_plastic", "Blueberry")
variables_bench <- c("V2", "V2", "V2", "comparison", "comparison", "comparison", "comparison", "comparison", "comparison","comparison","comparison","comparison") ## always the second column in the metadata file

## From Tristan
datasets_t <- c("TREN", "HMP", "TARA", "FISH")
variables_t <- c("Station", "Body.Site", "SizeFraction", "Locality")

## From François 
datasets_f <- c("EcoImpact")
variables_f <- c("Sites") # upstream or downstream WWTP

## From Anders
datasets_a <- c("Bourhane", "Garate22", "Garate25", "Mandala")
variables_a <- c("Sites", "Station", "Sites", "Estuary") 

## concatenate 
datasets <- c(datasets_bench, datasets_t, datasets_f, datasets_a)
variables<- c(variables_bench, variables_t, variables_f, variables_a)

######################################################################### //
# 1. datasets from From Nearing et al., 2022 - https://doi.org/10.1038/s41467-022-28034-z  ####

# ArcticFireSoils // variables: Fire vs Control
met_tmp <- read.table("Benchmark_diff_abund_38datasets/Hackathon/Studies/ArcticFireSoils/ArcticFireSoils_meta.tsv", header = F, sep = "\t")
#otu_ArctFire <- read.table("Benchmark_diff_abund_38datasets/Hackathon/Studies/ArcticFireSoils/ArcticFireSoils_ASVs_table_rare.tsv", header = T, sep = "\t")
lines <- readLines("Benchmark_diff_abund_38datasets/Hackathon/Studies/ArcticFireSoils/ArcticFireSoils_ASVs_table_rare.tsv")
lines <- sub("^#", "", lines)
if (grep("Constructed from biom file", lines[1]) == 1)  {
  otu_tmp <- read.table(text = lines, header = TRUE, sep = "\t", skip = 1, row.names = 1)
} else {otu_tmp <- read.table(text = lines, header = TRUE, sep = "\t", row.names = 1)}
otu_tmp <- t(otu_tmp)
rownames(otu_tmp) <- gsub("X", "", rownames(otu_tmp))
identical(rownames(otu_tmp), met_tmp$V1)
table(rownames(otu_tmp) %in% met_tmp$V1)
rownames(met_tmp) <- met_tmp$V1
met_tmp <- met_tmp[rownames(otu_tmp),]
identical(rownames(otu_tmp), rownames(met_tmp)) # TRUE
### remove reads everywhere to decrease diversity while keeping structure, aiming to keep ~1000 most abundant taxa
otu_tmp <- otu_tmp - 100 
otu_tmp[otu_tmp<0] <- 0
otu_tmp <- otu_tmp[,colSums(otu_tmp)>0]
## remove samples with less than 20 taxa
otu_tmp <- subset(otu_tmp, specnumber(otu_tmp) >= 40)
met_tmp <- met_tmp[rownames(otu_tmp),]
## sample XX samples of each conditions
min_s <- min(table(met_tmp$V2))
min_s <- ifelse(min_s > 50, 50, min_s)
samples_v1 <- rownames(subset(met_tmp, met_tmp$V2 == "Control")[sample.int(nrow(subset(met_tmp, met_tmp$V2 == "Control")), min_s),])
samples_v2 <- rownames(subset(met_tmp, met_tmp$V2 == "Fire")[sample.int(nrow(subset(met_tmp, met_tmp$V2 == "Fire")), min_s),])
met_tmp <- met_tmp[c(samples_v1, samples_v2),]
otu_tmp <- otu_tmp[c(samples_v1, samples_v2),]
otu_tmp <- otu_tmp[,colSums(otu_tmp)>0]
# 
otu_ArctFire <- otu_tmp
met_ArctFire <- met_tmp

#### ArcticFreshwaters // variables: Watershed vs Lake
met_tmp <- read.table("Benchmark_diff_abund_38datasets/Hackathon/Studies/ArcticFreshwaters/ArcticFreshwaters_meta.tsv", header = F, sep = "\t")
lines <- readLines("Benchmark_diff_abund_38datasets/Hackathon/Studies/ArcticFreshwaters/ArcticFreshwaters_ASVs_table_rare.tsv")
lines <- sub("^#", "", lines)
if (grep("Constructed from biom file", lines[1]) == 1)  {
  otu_tmp <- read.table(text = lines, header = TRUE, sep = "\t", skip = 1, row.names = 1)
} else {otu_tmp <- read.table(text = lines, header = TRUE, sep = "\t", row.names = 1)}
otu_tmp <- t(otu_tmp)
rownames(otu_tmp) <- gsub("X", "", rownames(otu_tmp))
identical(rownames(otu_tmp), met_tmp$V1)
table(rownames(otu_tmp) %in% met_tmp$V1)
rownames(met_tmp) <- met_tmp$V1
met_tmp <- met_tmp[rownames(otu_tmp),]
identical(rownames(otu_tmp), rownames(met_tmp)) # TRUE
### remove reads everywhere to decrease diversity while keeping structure, aiming to keep ~1000 most abundant taxa
otu_tmp <- otu_tmp - 10 
otu_tmp[otu_tmp<0] <- 0
otu_tmp <- otu_tmp[,colSums(otu_tmp)>0]
## remove samples with less than 20 taxa
otu_tmp <- subset(otu_tmp, specnumber(otu_tmp) >= 40)
met_tmp <- met_tmp[rownames(otu_tmp),]
## ## ## ## ## sample XX samples of each conditions
min_s <- min(table(met_tmp$V2))
min_s <- ifelse(min_s > 50, 50, min_s)
samples_v1 <- rownames(subset(met_tmp, met_tmp$V2 == "Watershed")[sample.int(nrow(subset(met_tmp, met_tmp$V2 == "Watershed")), min_s),])
samples_v2 <- rownames(subset(met_tmp, met_tmp$V2 == "Lake")[sample.int(nrow(subset(met_tmp, met_tmp$V2 == "Lake")), min_s),])
met_tmp <- met_tmp[c(samples_v1, samples_v2),]
otu_tmp <- otu_tmp[c(samples_v1, samples_v2),]
otu_tmp <- otu_tmp[,colSums(otu_tmp)>0]
# 
otu_ArctFresh <- otu_tmp
met_ArctFresh <- met_tmp


#### ArcticTransects // variables: NorthAmerica vs Russia
met_tmp <- read.table("Benchmark_diff_abund_38datasets/Hackathon/Studies/ArcticTransects/ArcticTransects_meta.tsv", header = F, sep = "\t")
lines <- readLines("Benchmark_diff_abund_38datasets/Hackathon/Studies/ArcticTransects/ArcticTransects_ASVs_table_rare.tsv")
lines <- sub("^#", "", lines)
if (grep("Constructed from biom file", lines[1]) == 1)  {
  otu_tmp <- read.table(text = lines, header = TRUE, sep = "\t", skip = 1, row.names = 1)
} else {otu_tmp <- read.table(text = lines, header = TRUE, sep = "\t", row.names = 1)}
otu_tmp <- t(otu_tmp)
rownames(otu_tmp) <- gsub("X", "", rownames(otu_tmp))
identical(rownames(otu_tmp), met_tmp$V1)
table(rownames(otu_tmp) %in% met_tmp$V1)
rownames(met_tmp) <- met_tmp$V1
met_tmp <- met_tmp[rownames(otu_tmp),]
identical(rownames(otu_tmp), rownames(met_tmp)) # TRUE
### remove reads everywhere to decrease diversity while keeping structure, aiming to keep ~1000 most abundant taxa
otu_tmp <- otu_tmp - 5 
otu_tmp[otu_tmp<0] <- 0
otu_tmp <- otu_tmp[,colSums(otu_tmp)>0]
## remove samples with less than 20 taxa
otu_tmp <- subset(otu_tmp, specnumber(otu_tmp) >= 40)
met_tmp <- met_tmp[rownames(otu_tmp),]
## ## ## ## ## sample XX samples of each condition
min_s <- min(table(met_tmp$V2))
min_s <- ifelse(min_s > 50, 50, min_s)
samples_v1 <- rownames(subset(met_tmp, met_tmp$V2 == "NorthAmerica")[sample.int(nrow(subset(met_tmp, met_tmp$V2 == "NorthAmerica")), min_s),])
samples_v2 <- rownames(subset(met_tmp, met_tmp$V2 == "Russia")[sample.int(nrow(subset(met_tmp, met_tmp$V2 == "Russia")), min_s),])
met_tmp <- met_tmp[c(samples_v1, samples_v2),]
otu_tmp <- otu_tmp[c(samples_v1, samples_v2),]
otu_tmp <- otu_tmp[,colSums(otu_tmp)>0]
# 
otu_ArctTrans <- otu_tmp
met_ArctTrans <- met_tmp


# 
#### Ji_WTP // variables: DS vs WTP
met_tmp <- read.table("Benchmark_diff_abund_38datasets/Hackathon/Studies/Ji_WTP_DS/Ji_WTP_DS_metadata.csv", header = T, sep = "\t")
lines <- readLines("Benchmark_diff_abund_38datasets/Hackathon/Studies/Ji_WTP_DS/Ji_WTP_DS_ASVs_table_rare.tsv")
lines <- sub("^#", "", lines)
if (length(grep("Constructed from biom file", lines[1])) == 1)  {
  otu_tmp <- read.table(text = lines, header = TRUE, sep = "\t", skip = 1, row.names = 1)
} else {otu_tmp <- read.table(text = lines, header = TRUE, sep = "\t", row.names = 1)}
otu_tmp <- t(otu_tmp)
rownames(otu_tmp) <- gsub("X", "", rownames(otu_tmp))
identical(rownames(otu_tmp), met_tmp$sampleid)
table(rownames(otu_tmp) %in% met_tmp$sampleid)
rownames(met_tmp) <- met_tmp$sampleid
met_tmp <- met_tmp[rownames(otu_tmp),]
identical(rownames(otu_tmp), rownames(met_tmp)) # TRUE
### remove reads everywhere to decrease diversity while keeping structure, aiming to keep ~1000 most abundant taxa
otu_tmp <- otu_tmp - 1 
otu_tmp[otu_tmp<0] <- 0
otu_tmp <- otu_tmp[,colSums(otu_tmp)>0]
## remove samples with less than 20 taxa
otu_tmp <- subset(otu_tmp, specnumber(otu_tmp) >= 40)
met_tmp <- met_tmp[rownames(otu_tmp),]
## ## ## ## ## sample XX samples of each condition
min_s <- min(table(met_tmp$comparison))
min_s <- ifelse(min_s > 50, 50, min_s)
samples_v1 <- rownames(subset(met_tmp, met_tmp$comparison == "DS")[sample.int(nrow(subset(met_tmp, met_tmp$comparison == "DS")), min_s),])
samples_v2 <- rownames(subset(met_tmp, met_tmp$comparison == "WTP")[sample.int(nrow(subset(met_tmp, met_tmp$comparison == "WTP")), min_s),])
met_tmp <- met_tmp[c(samples_v1, samples_v2),]
otu_tmp <- otu_tmp[c(samples_v1, samples_v2),]
otu_tmp <- otu_tmp[,colSums(otu_tmp)>0]
# 
otu_Ji_WTP <- otu_tmp
met_Ji_WTP <- met_tmp
# 

# 
#### sw_plastic_frere // variables: plastic vs seawater
met_tmp <- read.table("Benchmark_diff_abund_38datasets/Hackathon/Studies/sw_plastic_frere/sw_plastic_frere_metadata.tsv", header = T, sep = "\t")
lines <- readLines("Benchmark_diff_abund_38datasets/Hackathon/Studies/sw_plastic_frere/sw_plastic_frere_ASVs_table_rare.tsv")
lines <- sub("^#", "", lines)
if (length(grep("Constructed from biom file", lines[1])) == 1)  {
  otu_tmp <- read.table(text = lines, header = TRUE, sep = "\t", skip = 1, row.names = 1)
} else {otu_tmp <- read.table(text = lines, header = TRUE, sep = "\t", row.names = 1)}
otu_tmp <- t(otu_tmp)
rownames(otu_tmp) <- gsub("X", "", rownames(otu_tmp))
met_tmp$sampleid <- gsub("-", ".", met_tmp$sampleid)
identical(rownames(otu_tmp), met_tmp$sampleid)
table(rownames(otu_tmp) %in% met_tmp$sampleid)
rownames(otu_tmp)[!rownames(otu_tmp) %in% met_tmp$sampleid] ## the last row is taxonomy
otu_tmp <- subset(otu_tmp, rownames(otu_tmp) != "taxonomy")
rownames(met_tmp) <- met_tmp$sampleid
met_tmp <- met_tmp[rownames(otu_tmp),]
identical(rownames(otu_tmp), rownames(met_tmp)) # TRUE
otu_tmp <- data.frame(otu_tmp)
## we need to convert back to numeric every cell 
for (i in 1:ncol(otu_tmp)) otu_tmp[,i] <- as.numeric(otu_tmp[,i])
### remove reads everywhere to decrease diversity while keeping structure, aiming to keep ~1000 most abundant taxa
otu_tmp <- otu_tmp - 1
otu_tmp[otu_tmp<0] <- 0
otu_tmp <- otu_tmp[,colSums(otu_tmp)>0]
## remove samples with less than 40 taxa
otu_tmp <- subset(otu_tmp, specnumber(otu_tmp) >= 20)
met_tmp <- met_tmp[rownames(otu_tmp),]
## ## ## ## ## sample XX samples of each condition
min_s <- min(table(met_tmp$comparison))
min_s <- ifelse(min_s > 50, 50, min_s)
samples_v1 <- rownames(subset(met_tmp, met_tmp$comparison == "plastic")[sample.int(nrow(subset(met_tmp, met_tmp$comparison == "plastic")), min_s),])
samples_v2 <- rownames(subset(met_tmp, met_tmp$comparison == "seawater")[sample.int(nrow(subset(met_tmp, met_tmp$comparison == "seawater")), min_s),])
met_tmp <- met_tmp[c(samples_v1, samples_v2),]
otu_tmp <- otu_tmp[c(samples_v1, samples_v2),]
otu_tmp <- otu_tmp[,colSums(otu_tmp)>0]
# 
otu_sw_plastic_frere <- otu_tmp
met_sw_plastic_frere <- met_tmp
# 


#### sed_plastic_hoellein // variables: plastic vs sediment
met_tmp <- read.table("Benchmark_diff_abund_38datasets/Hackathon/Studies/sed_plastic_hoellein/sed_plastic_hoellein_metadata.tsv", header = T, sep = "\t")
lines <- readLines("Benchmark_diff_abund_38datasets/Hackathon/Studies/sed_plastic_hoellein/sed_plastic_hoellein_ASVs_table_rare.tsv")
lines <- sub("^#", "", lines)
if (length(grep("Constructed from biom file", lines[1])) == 1)  {
  otu_tmp <- read.table(text = lines, header = TRUE, sep = "\t", skip = 1, row.names = 1)
} else {otu_tmp <- read.table(text = lines, header = TRUE, sep = "\t", row.names = 1)}
otu_tmp <- t(otu_tmp)
rownames(otu_tmp) <- gsub("X", "", rownames(otu_tmp))
met_tmp$sampleid <- gsub("-", ".", met_tmp$sampleid)
identical(rownames(otu_tmp), met_tmp$sampleid)
table(rownames(otu_tmp) %in% met_tmp$sampleid)
rownames(otu_tmp)[!rownames(otu_tmp) %in% met_tmp$sampleid] ## the last row is taxonomy
otu_tmp <- subset(otu_tmp, rownames(otu_tmp) != "taxonomy")
rownames(met_tmp) <- met_tmp$sampleid
met_tmp <- met_tmp[rownames(otu_tmp),]
identical(rownames(otu_tmp), rownames(met_tmp)) # TRUE
otu_tmp <- data.frame(otu_tmp)
## we need to convert back to numeric every cell 
for (i in 1:ncol(otu_tmp)) otu_tmp[,i] <- as.numeric(otu_tmp[,i])
### remove reads everywhere to decrease diversity while keeping structure, aiming to keep ~1000 most abundant taxa
otu_tmp <- otu_tmp - 2 
otu_tmp[otu_tmp<0] <- 0
otu_tmp <- otu_tmp[,colSums(otu_tmp)>0]
## remove samples with less than 40 taxa
otu_tmp <- subset(otu_tmp, specnumber(otu_tmp) >= 20)
met_tmp <- met_tmp[rownames(otu_tmp),]
## ## ## ## ## sample XX samples of each condition
min_s <- min(table(met_tmp$comparison))
min_s <- ifelse(min_s > 50, 50, min_s)
samples_v1 <- rownames(subset(met_tmp, met_tmp$comparison == "plastic")[sample.int(nrow(subset(met_tmp, met_tmp$comparison == "plastic")), min_s),])
samples_v2 <- rownames(subset(met_tmp, met_tmp$comparison == "sediment")[sample.int(nrow(subset(met_tmp, met_tmp$comparison == "sediment")), min_s),])
met_tmp <- met_tmp[c(samples_v1, samples_v2),]
otu_tmp <- otu_tmp[c(samples_v1, samples_v2),]
otu_tmp <- otu_tmp[,colSums(otu_tmp)>0]
# 
otu_sed_plastic_hoellein <- otu_tmp
met_sed_plastic_hoellein <- met_tmp
# 


#### sed_plastic_hoellein // variables: plastic vs sediment
met_tmp <- read.table("Benchmark_diff_abund_38datasets/Hackathon/Studies/sed_plastic_hoellein/sed_plastic_hoellein_metadata.tsv", header = T, sep = "\t")
lines <- readLines("Benchmark_diff_abund_38datasets/Hackathon/Studies/sed_plastic_hoellein/sed_plastic_hoellein_ASVs_table_rare.tsv")
lines <- sub("^#", "", lines)
if (length(grep("Constructed from biom file", lines[1])) == 1)  {
  otu_tmp <- read.table(text = lines, header = TRUE, sep = "\t", skip = 1, row.names = 1)
} else {otu_tmp <- read.table(text = lines, header = TRUE, sep = "\t", row.names = 1)}
otu_tmp <- t(otu_tmp)
rownames(otu_tmp) <- gsub("X", "", rownames(otu_tmp))
met_tmp$sampleid <- gsub("-", ".", met_tmp$sampleid)
identical(rownames(otu_tmp), met_tmp$sampleid)
table(rownames(otu_tmp) %in% met_tmp$sampleid)
rownames(otu_tmp)[!rownames(otu_tmp) %in% met_tmp$sampleid] ## the last row is taxonomy
otu_tmp <- subset(otu_tmp, rownames(otu_tmp) != "taxonomy")
rownames(met_tmp) <- met_tmp$sampleid
met_tmp <- met_tmp[rownames(otu_tmp),]
identical(rownames(otu_tmp), rownames(met_tmp)) # TRUE
otu_tmp <- data.frame(otu_tmp)
## we need to convert back to numeric every cell 
for (i in 1:ncol(otu_tmp)) otu_tmp[,i] <- as.numeric(otu_tmp[,i])
### remove reads everywhere to decrease diversity while keeping structure, aiming to keep ~1000 most abundant taxa
otu_tmp <- otu_tmp - 2 
otu_tmp[otu_tmp<0] <- 0
otu_tmp <- otu_tmp[,colSums(otu_tmp)>0]
## remove samples with less than 40 taxa
otu_tmp <- subset(otu_tmp, specnumber(otu_tmp) >= 20)
met_tmp <- met_tmp[rownames(otu_tmp),]
## ## ## ## ## sample XX samples of each condition
min_s <- min(table(met_tmp$comparison))
min_s <- ifelse(min_s > 50, 50, min_s)
samples_v1 <- rownames(subset(met_tmp, met_tmp$comparison == "plastic")[sample.int(nrow(subset(met_tmp, met_tmp$comparison == "plastic")), min_s),])
samples_v2 <- rownames(subset(met_tmp, met_tmp$comparison == "sediment")[sample.int(nrow(subset(met_tmp, met_tmp$comparison == "sediment")), min_s),])
met_tmp <- met_tmp[c(samples_v1, samples_v2),]
otu_tmp <- otu_tmp[c(samples_v1, samples_v2),]
otu_tmp <- otu_tmp[,colSums(otu_tmp)>0]
# 
otu_sed_plastic_hoellein <- otu_tmp
met_sed_plastic_hoellein <- met_tmp
# 



#### wood_plastic_kesy // variables: plastic vs wood
met_tmp <- read.table("Benchmark_diff_abund_38datasets/Hackathon/Studies/wood_plastic_kesy/wood_plastic_kesy_metadata.tsv", header = T, sep = "\t")
lines <- readLines("Benchmark_diff_abund_38datasets/Hackathon/Studies/wood_plastic_kesy/wood_plastic_kesy_ASVs_table_rare.tsv")
lines <- sub("^#", "", lines)
if (length(grep("Constructed from biom file", lines[1])) == 1)  {
  otu_tmp <- read.table(text = lines, header = TRUE, sep = "\t", skip = 1, row.names = 1)
} else {otu_tmp <- read.table(text = lines, header = TRUE, sep = "\t", row.names = 1)}
otu_tmp <- t(otu_tmp)
rownames(otu_tmp) <- gsub("X", "", rownames(otu_tmp))
met_tmp$sampleid <- gsub("-", ".", met_tmp$sampleid)
identical(rownames(otu_tmp), met_tmp$sampleid)
table(rownames(otu_tmp) %in% met_tmp$sampleid)
rownames(otu_tmp)[!rownames(otu_tmp) %in% met_tmp$sampleid] ## the last row is taxonomy
otu_tmp <- subset(otu_tmp, rownames(otu_tmp) != "taxonomy")
rownames(met_tmp) <- met_tmp$sampleid
met_tmp <- met_tmp[rownames(otu_tmp),]
identical(rownames(otu_tmp), rownames(met_tmp)) # TRUE
otu_tmp <- data.frame(otu_tmp)
## we need to convert back to numeric every cell 
for (i in 1:ncol(otu_tmp)) otu_tmp[,i] <- as.numeric(otu_tmp[,i])
### remove reads everywhere to decrease diversity while keeping structure, aiming to keep ~1000 most abundant taxa
#otu_tmp <- otu_tmp - 1 
#otu_tmp[otu_tmp<0] <- 0
otu_tmp <- otu_tmp[,colSums(otu_tmp)>0]
## remove samples with less than 40 taxa
otu_tmp <- subset(otu_tmp, specnumber(otu_tmp) >= 20)
met_tmp <- met_tmp[rownames(otu_tmp),]
## ## ## ## ## sample XX samples of each condition
min_s <- min(table(met_tmp$comparison))
min_s <- ifelse(min_s > 50, 50, min_s)
samples_v1 <- rownames(subset(met_tmp, met_tmp$comparison == "plastic")[sample.int(nrow(subset(met_tmp, met_tmp$comparison == "plastic")), min_s),])
samples_v2 <- rownames(subset(met_tmp, met_tmp$comparison == "wood")[sample.int(nrow(subset(met_tmp, met_tmp$comparison == "wood")), min_s),])
met_tmp <- met_tmp[c(samples_v1, samples_v2),]
otu_tmp <- otu_tmp[c(samples_v1, samples_v2),]
otu_tmp <- otu_tmp[,colSums(otu_tmp)>0]
# 
otu_wood_plastic_kesy <- otu_tmp
met_wood_plastic_kesy <- met_tmp
# 



#### glass_plastic // variables: plastic vs glass
met_tmp <- read.table("Benchmark_diff_abund_38datasets/Hackathon/Studies/glass_plastic_oberbeckmann/glass_plastic_oberbeckmann_metadata.tsv", header = T, sep = "\t")
lines <- readLines("Benchmark_diff_abund_38datasets/Hackathon/Studies/glass_plastic_oberbeckmann/glass_plastic_oberbeckmann_ASVs_table_rare.tsv")
lines <- sub("^#", "", lines)
if (length(grep("Constructed from biom file", lines[1])) == 1)  {
  otu_tmp <- read.table(text = lines, header = TRUE, sep = "\t", skip = 1, row.names = 1)
} else {otu_tmp <- read.table(text = lines, header = TRUE, sep = "\t", row.names = 1)}
otu_tmp <- t(otu_tmp)
rownames(otu_tmp) <- gsub("X", "", rownames(otu_tmp))
met_tmp$sampleid <- gsub("-", ".", met_tmp$sampleid)
identical(rownames(otu_tmp), met_tmp$sampleid)
table(rownames(otu_tmp) %in% met_tmp$sampleid)
rownames(otu_tmp)[!rownames(otu_tmp) %in% met_tmp$sampleid] ## the last row is taxonomy
otu_tmp <- subset(otu_tmp, rownames(otu_tmp) != "taxonomy")
rownames(met_tmp) <- met_tmp$sampleid
met_tmp <- met_tmp[rownames(otu_tmp),]
identical(rownames(otu_tmp), rownames(met_tmp)) # TRUE
otu_tmp <- data.frame(otu_tmp)
## we need to convert back to numeric every cell 
for (i in 1:ncol(otu_tmp)) otu_tmp[,i] <- as.numeric(otu_tmp[,i])
### remove reads everywhere to decrease diversity while keeping structure, aiming to keep ~1000 most abundant taxa
#otu_tmp <- otu_tmp - 1 
#otu_tmp[otu_tmp<0] <- 0
otu_tmp <- otu_tmp[,colSums(otu_tmp)>0]
## remove samples with less than 40 taxa
otu_tmp <- subset(otu_tmp, specnumber(otu_tmp) >= 20)
met_tmp <- met_tmp[rownames(otu_tmp),]
## ## ## ## ## sample XX samples of each condition
min_s <- min(table(met_tmp$comparison))
min_s <- ifelse(min_s > 50, 50, min_s)
samples_v1 <- rownames(subset(met_tmp, met_tmp$comparison == "plastic")[sample.int(nrow(subset(met_tmp, met_tmp$comparison == "plastic")), min_s),])
samples_v2 <- rownames(subset(met_tmp, met_tmp$comparison == "glass")[sample.int(nrow(subset(met_tmp, met_tmp$comparison == "glass")), min_s),])
met_tmp <- met_tmp[c(samples_v1, samples_v2),]
otu_tmp <- otu_tmp[c(samples_v1, samples_v2),]
otu_tmp <- otu_tmp[,colSums(otu_tmp)>0]
# 
otu_glass_plastic <- otu_tmp
met_glass_plastic <- met_tmp
# 




#### sed_plastic_rosato // variables: plastic vs sediment
met_tmp <- read.table("Benchmark_diff_abund_38datasets/Hackathon/Studies/sed_plastic_rosato/sed_plastic_rosato_metadata.tsv", header = T, sep = "\t")
lines <- readLines("Benchmark_diff_abund_38datasets/Hackathon/Studies/sed_plastic_rosato/sed_plastic_rosato_ASVs_table_rare.tsv")
lines <- sub("^#", "", lines)
if (length(grep("Constructed from biom file", lines[1])) == 1)  {
  otu_tmp <- read.table(text = lines, header = TRUE, sep = "\t", skip = 1, row.names = 1)
} else {otu_tmp <- read.table(text = lines, header = TRUE, sep = "\t", row.names = 1)}
otu_tmp <- t(otu_tmp)
rownames(otu_tmp) <- gsub("X", "", rownames(otu_tmp))
met_tmp$sampleid <- gsub("-", ".", met_tmp$sampleid)
identical(rownames(otu_tmp), met_tmp$sampleid)
table(rownames(otu_tmp) %in% met_tmp$sampleid)
rownames(otu_tmp)[!rownames(otu_tmp) %in% met_tmp$sampleid] ## the last row is taxonomy
otu_tmp <- subset(otu_tmp, rownames(otu_tmp) != "taxonomy")
rownames(met_tmp) <- met_tmp$sampleid
met_tmp <- met_tmp[rownames(otu_tmp),]
identical(rownames(otu_tmp), rownames(met_tmp)) # TRUE
otu_tmp <- data.frame(otu_tmp)
## we need to convert back to numeric every cell 
for (i in 1:ncol(otu_tmp)) otu_tmp[,i] <- as.numeric(otu_tmp[,i])
### remove reads everywhere to decrease diversity while keeping structure, aiming to keep ~1000 most abundant taxa
#otu_tmp <- otu_tmp - 1 
#otu_tmp[otu_tmp<0] <- 0
otu_tmp <- otu_tmp[,colSums(otu_tmp)>0]
## remove samples with less than 40 taxa
otu_tmp <- subset(otu_tmp, specnumber(otu_tmp) >= 20)
met_tmp <- met_tmp[rownames(otu_tmp),]
## ## ## ## ## sample XX samples of each condition
min_s <- min(table(met_tmp$comparison))
min_s <- ifelse(min_s > 50, 50, min_s)
samples_v1 <- rownames(subset(met_tmp, met_tmp$comparison == "plastic")[sample.int(nrow(subset(met_tmp, met_tmp$comparison == "plastic")), min_s),])
samples_v2 <- rownames(subset(met_tmp, met_tmp$comparison == "sediment")[sample.int(nrow(subset(met_tmp, met_tmp$comparison == "sediment")), min_s),])
met_tmp <- met_tmp[c(samples_v1, samples_v2),]
otu_tmp <- otu_tmp[c(samples_v1, samples_v2),]
otu_tmp <- otu_tmp[,colSums(otu_tmp)>0]
# 
otu_sed_plastic_rosato <- otu_tmp
met_sed_plastic_rosato <- met_tmp
# 


#### sw_sed_detender // variables: seawater vs sediment
met_tmp <- read.table("Benchmark_diff_abund_38datasets/Hackathon/Studies/sw_sed_detender/sw_sed_detender_metadata.tsv", header = T, sep = "\t")
lines <- readLines("Benchmark_diff_abund_38datasets/Hackathon/Studies/sw_sed_detender/sw_sed_detender_ASVs_table_rare.tsv")
lines <- sub("^#", "", lines)
if (length(grep("Constructed from biom file", lines[1])) == 1)  {
  otu_tmp <- read.table(text = lines, header = TRUE, sep = "\t", skip = 1, row.names = 1)
} else {otu_tmp <- read.table(text = lines, header = TRUE, sep = "\t", row.names = 1)}
otu_tmp <- t(otu_tmp)
rownames(otu_tmp) <- gsub("X", "", rownames(otu_tmp))
met_tmp$sampleid <- gsub("-", ".", met_tmp$sampleid)
identical(rownames(otu_tmp), met_tmp$sampleid)
table(rownames(otu_tmp) %in% met_tmp$sampleid)
#rownames(otu_tmp)[!rownames(otu_tmp) %in% met_tmp$sampleid] ## the last row is taxonomy
#otu_tmp <- subset(otu_tmp, rownames(otu_tmp) != "taxonomy")
rownames(met_tmp) <- met_tmp$sampleid
met_tmp <- met_tmp[rownames(otu_tmp),]
identical(rownames(otu_tmp), rownames(met_tmp)) # TRUE
#otu_tmp <- data.frame(otu_tmp)
## we need to convert back to numeric every cell 
#for (i in 1:ncol(otu_tmp)) otu_tmp[,i] <- as.numeric(otu_tmp[,i])
### remove reads everywhere to decrease diversity while keeping structure, aiming to keep ~1000 most abundant taxa
otu_tmp <- otu_tmp - 2 
otu_tmp[otu_tmp<0] <- 0
otu_tmp <- otu_tmp[,colSums(otu_tmp)>0]
## remove samples with less than 40 taxa
otu_tmp <- subset(otu_tmp, specnumber(otu_tmp) >= 20)
met_tmp <- met_tmp[rownames(otu_tmp),]
## ## ## ## ## sample XX samples of each condition
min_s <- min(table(met_tmp$comparison))
min_s <- ifelse(min_s > 50, 50, min_s)
samples_v1 <- rownames(subset(met_tmp, met_tmp$comparison == "seawater")[sample.int(nrow(subset(met_tmp, met_tmp$comparison == "seawater")), min_s),])
samples_v2 <- rownames(subset(met_tmp, met_tmp$comparison == "sediment")[sample.int(nrow(subset(met_tmp, met_tmp$comparison == "sediment")), min_s),])
met_tmp <- met_tmp[c(samples_v1, samples_v2),]
otu_tmp <- otu_tmp[c(samples_v1, samples_v2),]
otu_tmp <- otu_tmp[,colSums(otu_tmp)>0]
# 
otu_sw_sed_detender <- otu_tmp
met_sw_sed_detender <- met_tmp
# 


#### seston_plastic // variables: organic vs plastic
met_tmp <- read.table("Benchmark_diff_abund_38datasets/Hackathon/Studies/seston_plastic_mccormick/seston_plastic_mccormick_metadata.tsv", header = T, sep = "\t")
lines <- readLines("Benchmark_diff_abund_38datasets/Hackathon/Studies/seston_plastic_mccormick/seston_plastic_mccormick_ASVs_table_rare.tsv")
lines <- sub("^#", "", lines)
if (length(grep("Constructed from biom file", lines[1])) == 1)  {
  otu_tmp <- read.table(text = lines, header = TRUE, sep = "\t", skip = 1, row.names = 1)
} else {otu_tmp <- read.table(text = lines, header = TRUE, sep = "\t", row.names = 1)}
otu_tmp <- t(otu_tmp)
rownames(otu_tmp) <- gsub("X", "", rownames(otu_tmp))
met_tmp$sampleid <- gsub("-", ".", met_tmp$sampleid)
identical(rownames(otu_tmp), met_tmp$sampleid)
table(rownames(otu_tmp) %in% met_tmp$sampleid)
rownames(otu_tmp)[!rownames(otu_tmp) %in% met_tmp$sampleid] ## the last row is taxonomy
otu_tmp <- subset(otu_tmp, rownames(otu_tmp) != "taxonomy")
rownames(met_tmp) <- met_tmp$sampleid
met_tmp <- met_tmp[rownames(otu_tmp),]
identical(rownames(otu_tmp), rownames(met_tmp)) # TRUE
otu_tmp <- data.frame(otu_tmp)
## we need to convert back to numeric every cell 
for (i in 1:ncol(otu_tmp)) otu_tmp[,i] <- as.numeric(otu_tmp[,i])
### remove reads everywhere to decrease diversity while keeping structure, aiming to keep ~1000 most abundant taxa
otu_tmp <- otu_tmp - 3 
otu_tmp[otu_tmp<0] <- 0
otu_tmp <- otu_tmp[,colSums(otu_tmp)>0]
## remove samples with less than 40 taxa
otu_tmp <- subset(otu_tmp, specnumber(otu_tmp) >= 20)
met_tmp <- met_tmp[rownames(otu_tmp),]
## ## ## ## ## sample XX samples of each condition
min_s <- min(table(met_tmp$comparison))
min_s <- ifelse(min_s > 50, 50, min_s)
samples_v1 <- rownames(subset(met_tmp, met_tmp$comparison == "organic")[sample.int(nrow(subset(met_tmp, met_tmp$comparison == "organic")), min_s),])
samples_v2 <- rownames(subset(met_tmp, met_tmp$comparison == "plastic")[sample.int(nrow(subset(met_tmp, met_tmp$comparison == "plastic")), min_s),])
met_tmp <- met_tmp[c(samples_v1, samples_v2),]
otu_tmp <- otu_tmp[c(samples_v1, samples_v2),]
otu_tmp <- otu_tmp[,colSums(otu_tmp)>0]
# 
otu_seston_plastic <- otu_tmp
met_seston_plastic <- met_tmp
# 


#### Blueberry // variables: Rhizosphere vs Soil
met_tmp <- read.table("Benchmark_diff_abund_38datasets/Hackathon/Studies/Blueberry/Blueberry_metadata.tsv", header = T, sep = "\t")
lines <- readLines("Benchmark_diff_abund_38datasets/Hackathon/Studies/Blueberry/Blueberry_ASVs_table_rare.tsv")
lines <- sub("^#", "", lines)
if (length(grep("Constructed from biom file", lines[1])) == 1)  {
  otu_tmp <- read.table(text = lines, header = TRUE, sep = "\t", skip = 1, row.names = 1)
} else {otu_tmp <- read.table(text = lines, header = TRUE, sep = "\t", row.names = 1)}
otu_tmp <- t(otu_tmp)
rownames(otu_tmp) <- gsub("X", "", rownames(otu_tmp))
met_tmp$sampleid <- gsub("-", ".", met_tmp$sampleid)
identical(rownames(otu_tmp), met_tmp$sampleid)
table(rownames(otu_tmp) %in% met_tmp$sampleid)
rownames(otu_tmp)[!rownames(otu_tmp) %in% met_tmp$sampleid] ## the last row is taxonomy
#otu_tmp <- subset(otu_tmp, rownames(otu_tmp) != "taxonomy")
rownames(met_tmp) <- met_tmp$sampleid
met_tmp <- met_tmp[rownames(otu_tmp),]
identical(rownames(otu_tmp), rownames(met_tmp)) # TRUE
#otu_tmp <- data.frame(otu_tmp)
## we need to convert back to numeric every cell 
#for (i in 1:ncol(otu_tmp)) otu_tmp[,i] <- as.numeric(otu_tmp[,i])
### remove reads everywhere to decrease diversity while keeping structure, aiming to keep ~1000 most abundant taxa
otu_tmp <- otu_tmp - 8 
otu_tmp[otu_tmp<0] <- 0
otu_tmp <- otu_tmp[,colSums(otu_tmp)>0]
## remove samples with less than 40 taxa
otu_tmp <- subset(otu_tmp, specnumber(otu_tmp) >= 20)
met_tmp <- met_tmp[rownames(otu_tmp),]
## ## ## ## ## sample XX samples of each condition
min_s <- min(table(met_tmp$comparison))
min_s <- ifelse(min_s > 50, 50, min_s)
samples_v1 <- rownames(subset(met_tmp, met_tmp$comparison == "Rhizosphere")[sample.int(nrow(subset(met_tmp, met_tmp$comparison == "Rhizosphere")), min_s),])
samples_v2 <- rownames(subset(met_tmp, met_tmp$comparison == "Soil")[sample.int(nrow(subset(met_tmp, met_tmp$comparison == "Soil")), min_s),])
met_tmp <- met_tmp[c(samples_v1, samples_v2),]
otu_tmp <- otu_tmp[c(samples_v1, samples_v2),]
otu_tmp <- otu_tmp[,colSums(otu_tmp)>0]
# 
otu_Blueberry <- otu_tmp
met_Blueberry <- met_tmp
# 

######################################################################### //
# 2. datasets from Tristan  ####

## Tara Ocean 
TARA <- read.table("~/Desktop/Archive/Tristan/Tara/Tara_Database_W5_OTU_occurences.tsv", sep = "\t", header = T, quote = "")
otu_TARA <- t(TARA[,grep("TARA_", colnames(TARA))])
# paste the seq as colnames
colnames(otu_TARA) <- TARA$sequence
# and export sequences for UniFrac + PINA
seqs <- TARA$sequence
seqinr::write.fasta(sequences = as.list(seqs), names = seqs, file.out = "tara.fasta")

met_TARA <- data.frame(readxl::read_xls("~/Desktop/Archive/Tristan/Tara/Tara_Database_W1_Sample_parameters.xls"))
identical(met_TARA$PANGAEA.ACCESSION.NUMBER, rownames(otu_TARA)) # FALSE
table(met_TARA$PANGAEA.ACCESSION.NUMBER %in% rownames(otu_TARA)) ## all in there
table(rownames(otu_TARA) %in% met_TARA$PANGAEA.ACCESSION.NUMBER) ## all in there
rownames(met_TARA) <- met_TARA$PANGAEA.ACCESSION.NUMBER
otu_TARA <- otu_TARA[rownames(met_TARA),]
identical(rownames(otu_TARA), rownames(met_TARA)) # TRUE

v9db <- readRDS("~/Desktop/Archive/Tristan/Tara/meta_tab_allV9_noChim_euks_POCmodels_numericOK_final.rds")
table(met_TARA$INSDC.RUN.ACCESSION.NUMBER %in% v9db[v9db$dataset == "Tara_Oceans","bioSampleID"])
table(met_TARA$INSDC.RUN.ACCESSION.NUMBER %in% rownames(v9db))
v9db_id <- v9db[v9db$bioSampleID %in% met_TARA$INSDC.RUN.ACCESSION.NUMBER &!is.na(v9db$bioSampleID),]
v9db_id <- v9db_id[!duplicated(v9db_id$bioSampleID),]
rownames(v9db_id) <- v9db_id$bioSampleID
met_TARA$Basin <- NA
met_TARA[met_TARA$INSDC.RUN.ACCESSION.NUMBER %in% rownames(v9db_id),"Basin"] <- v9db_id[met_TARA$INSDC.RUN.ACCESSION.NUMBER[met_TARA$INSDC.RUN.ACCESSION.NUMBER %in% rownames(v9db_id)],"basin"]
met_TARA$SizeFraction <- met_TARA$FILTER.SIZE.RANGE


# 
ggplot() +
  theme_bw() +
  geom_polygon(data = map_data("world"), aes(x=long, y = lat, group = group), fill="gray70") +
  geom_point(data = met_TARA, aes(x = LONGITUDE..Decimal.Degrees., y = LATITUDE..Decimal.Degrees., col = Basin, size = .3)) +
  geom_point(data = met_TARA[is.na(met_TARA$Basin),], aes(x = LONGITUDE..Decimal.Degrees., y = LATITUDE..Decimal.Degrees., col = Basin)) 

#View(met_TARA[,c("INSDC.SAMPLE.ACCESSION.NUMBER","LATITUDE..Decimal.Degrees.","LONGITUDE..Decimal.Degrees.", "Basin")])

## fix tara basin 
met_TARA[met_TARA$LATITUDE..Decimal.Degrees. == 36.5533 & met_TARA$LONGITUDE..Decimal.Degrees. == -6.5669,"Basin"] <- "Mediterranean Sea"
met_TARA[c("TARA_A100001640", "TARA_X000001056"), "Basin"] <- "Mediterranean Sea"
met_TARA[c("TARA_A100001141","TARA_N000000320"), "Basin"] <- "Red Sea"
met_TARA[c("TARA_N000000312","TARA_N000000014", "TARA_N000000011", "TARA_N000000013", "TARA_N000000532", "TARA_N000000008"), "Basin"] <- "Indian Ocean"
met_TARA[c("TARA_N000000807"), "Basin"] <- "Atlantic Ocean"
##
ggplot() +
  theme_bw() +
  geom_polygon(data = map_data("world"), aes(x=long, y = lat, group = group), fill="gray70") +
  geom_point(data = met_TARA, aes(x = LONGITUDE..Decimal.Degrees., y = LATITUDE..Decimal.Degrees., col = Basin, size = .3)) +
  geom_point(data = met_TARA[is.na(met_TARA$Basin),], aes(x = LONGITUDE..Decimal.Degrees., y = LATITUDE..Decimal.Degrees., col = Basin)) 


############### TARA

## remove southern ocean too few samples 
#met_TARA <- subset(met_TARA, met_TARA$Basin != "Southern Ocean")
#met_TARA <- subset(met_TARA, met_TARA$SAMPLING.DEPTH == "SUR")
## focus on size fractionation, which separate best samples?

met_TARA <- subset(met_TARA, met_TARA$FILTER.SIZE.RANGE %in% c("0.8->", "0.8-5", "180-2000", "20-180", "5-20"))
otu_TARA <- otu_TARA[rownames(met_TARA),]

# remove 500 reads everywhere to decrease diversity while keeping structure
otu_TARA <- otu_TARA - 500 
otu_TARA[otu_TARA<0] <- 0
otu_TARA <- otu_TARA[,colSums(otu_TARA)>0]
met_TARA <- met_TARA[rownames(otu_TARA),]
dim(otu_TARA)
sparsity(otu_TARA)

## remove samples with not enought reads and too few taxa
otu_TARA <- otu_TARA[rowSums(otu_TARA)>1000,]
otu_TARA <- otu_TARA[specnumber(otu_TARA) > 40,]
met_TARA <- met_TARA[rownames(otu_TARA),]

## sample equal number of samples from each classes 
unique_fraction <- table(met_TARA$FILTER.SIZE.RANGE)
min_n <- unique_fraction[which.min(unique_fraction)]
## 20 samples for each class (6 x 20 = 120)
samp_n <- length(unique_fraction) * 25
TARA_samples <- c()
for (i in names(unique_fraction)) {
  tmp <- subset(met_TARA, met_TARA$FILTER.SIZE.RANGE == i)
  TARA_samples <- c(TARA_samples, rownames(tmp[sample.int(nrow(tmp), 25),]))
}

otu_TARA <- otu_TARA[TARA_samples,]
met_TARA <- met_TARA[rownames(otu_TARA),]


## Human Microbiome Project HMP
library(HMP16SData)
HMP <- V13()
HMP2 <- as_phyloseq(HMP)
otu_HMP <- t(otu_table(HMP2))
met_HMP <- sample_data(HMP2)
identical(rownames(otu_HMP), rownames(met_HMP)) # TRUE
met_HMP[,"Body.Site"] <- met_HMP$HMP_BODY_SITE
## for UniFrac + PINA: there is a tree in the object

## remove samples with not enought reads and too few taxa
otu_HMP <- otu_HMP[rowSums(otu_HMP)>1000 & rowSums(otu_HMP) <= 20000,]

## only samples with more than 1000 reads
otu_HMP <- otu_HMP - 20
otu_HMP[otu_HMP<0] <- 0
otu_HMP <- otu_HMP[specnumber(otu_HMP)>30,]
met_HMP <- met_HMP[rownames(otu_HMP),]

## sample equal number of samples from each classes 
unique_sites <- table(met_HMP$Body.Site)
min_n <- unique_sites[which.min(unique_sites)]
## 25 samples for each class
samp_n <- length(unique_sites) * 25
HMP_samples <- c()
for (i in names(unique_sites)) {
  tmp <- subset(met_HMP, met_HMP$Body.Site == i)
  HMP_samples <- c(HMP_samples, rownames(tmp[sample.int(nrow(tmp), 25),]))
}

otu_HMP <- otu_HMP[HMP_samples,]
otu_HMP <- otu_HMP[,colSums(otu_HMP)>0]
met_HMP <- met_HMP[rownames(otu_HMP),]
dim(otu_HMP)
sparsity(otu_HMP)

## Foram trench
otu_TREN <- read.table("~/Desktop/Archive/Tristan/Cordier2019/otus-swarm_filtered_10_assigned-vsearch.tsv", header = T, sep = "\t", row.names = 1)
taxo_TREN <- otu_TREN[,(ncol(otu_TREN)-2):ncol(otu_TREN)]
otu_TREN <- t(otu_TREN[,1:(ncol(otu_TREN)-3)])
met_TREN <- data.frame(readxl::read_excel("~/Desktop/Archive/Tristan/Cordier2019/COMPO.xlsx", sheet = "compo"))
rownames(met_TREN) <- gsub("-", ".", met_TREN$sample_id)
identical(rownames(met_TREN), rownames(otu_TREN)) # T
dim(otu_TREN)
table(met_TREN$Station)
# two samples with no reads
otu_TREN <- otu_TREN[rowSums(otu_TREN)>0,]
otu_TREN <- otu_TREN - 50
otu_TREN[otu_TREN<0] <- 0
otu_TREN <- otu_TREN[,colSums(otu_TREN)>0]
met_TREN <- met_TREN[rownames(otu_TREN),]

## Foram fish farms
otu_FISH <- data.frame(readxl::read_excel("~/Desktop/Archive/Tristan/Cordier2017/Table_S6.xlsx", sheet = "Feuil1", skip = 1))
tax <- otu_FISH[,1:3]
otu_FISH <- t(otu_FISH[,4:(ncol(otu_FISH))])
colnames(otu_FISH) <- tax$OTU_ID
met_FISH <- data.frame(readxl::read_excel("~/Desktop/Archive/Tristan/Cordier2017/Metadata_ES&T2017.xlsx", sheet = "Feuil1"))
rownames(met_FISH) <- gsub("_", ".", met_FISH$Samples_label)
identical(rownames(met_FISH), rownames(otu_FISH)) # F
table(rownames(met_FISH) %in% rownames(otu_FISH))
rownames(met_FISH)[!rownames(met_FISH) %in% rownames(otu_FISH)]
rownames(otu_FISH)[!rownames(otu_FISH) %in% rownames(met_FISH)] ## all samples of OTU table are in metadata
met_FISH <- met_FISH[rownames(otu_FISH),]
identical(rownames(met_FISH), rownames(otu_FISH)) # T
dim(otu_FISH)
table(met_FISH$Locality)
# two samples with no reads
otu_FISH <- otu_FISH[rowSums(otu_FISH)>0,]
otu_FISH <- otu_FISH - 30
otu_FISH[otu_FISH<0] <- 0
otu_FISH <- otu_FISH[,colSums(otu_FISH)>0]
met_TREN <- met_TREN[rownames(otu_FISH),]




######################################################################### //
# 4. datasets from François  ####

otu_tmp <- t(read.table("~/Desktop/Archive/Francois/EcoImpact/leese_sequence_table_nochim.csv", header = T, sep = ",", row.names = 1))
met_tmp <- data.frame(sampleID = rownames(otu_tmp), Sites = NA)
met_tmp$Sites[grep("DS", met_tmp$sampleID)] <- "DS"
met_tmp$Sites[grep("US1", met_tmp$sampleID)] <- "US1"
met_tmp$Sites[grep("US2", met_tmp$sampleID)] <- "US2"
## remove other samples (technical)
met_tmp <- subset(met_tmp, !is.na(met_tmp$Sites))
rownames(met_tmp) <- met_tmp$sampleID
otu_tmp <- otu_tmp[rownames(met_tmp),]
identical(rownames(otu_tmp), rownames(met_tmp)) # TRUE
### remove reads everywhere to decrease diversity while keeping structure, aiming to keep ~1000 most abundant taxa
otu_tmp <- otu_tmp - 10
otu_tmp[otu_tmp<0] <- 0
otu_tmp <- otu_tmp[,colSums(otu_tmp)>0]
## remove samples with less than 40 taxa
otu_tmp <- subset(otu_tmp, specnumber(otu_tmp) >= 30)
met_tmp <- met_tmp[rownames(otu_tmp),]
## ## ## ## ## sample XX samples of each condition
min_s <- min(table(met_tmp$Sites))
min_s <- ifelse(min_s > 50, 50, min_s)
samples_v1 <- rownames(subset(met_tmp, met_tmp$Sites == "DS")[sample.int(nrow(subset(met_tmp, met_tmp$Sites == "DS")), min_s),])
samples_v2 <- rownames(subset(met_tmp, met_tmp$Sites == "US1")[sample.int(nrow(subset(met_tmp, met_tmp$Sites == "US1")), min_s),])
samples_v3 <- rownames(subset(met_tmp, met_tmp$Sites == "US2")[sample.int(nrow(subset(met_tmp, met_tmp$Sites == "US2")), min_s),])
met_tmp <- met_tmp[c(samples_v1, samples_v2, samples_v3),]
otu_tmp <- otu_tmp[c(samples_v1, samples_v2, samples_v3),]
otu_tmp <- otu_tmp[,colSums(otu_tmp)>0]
# 
otu_EcoImpact <- otu_tmp
met_EcoImpact <- met_tmp


######################################################################### //
# 3. datasets from Anders  ####

# Bourhane_et_al_2021 // Sites - Lake, River, Soil
met_tmp <- data.frame(readxl::read_excel("~/Desktop/Archive/Anders/Bourhane_et_al_2021/Metadata_fixed.xlsx", sheet = "Metadata_fixed"))
rownames(met_tmp) <- gsub("_", ".", met_tmp$Newname)
otu_tmp <- t(read.table("~/Desktop/Archive/Anders/Bourhane_et_al_2021/SWARM_table_curated.tsv", header = T, sep = "\t", row.names = 1))
rownames(otu_tmp) <- gsub("Lac", "L", rownames(otu_tmp))
rownames(otu_tmp) <- gsub("Riv", "R", rownames(otu_tmp))
rownames(otu_tmp) <- gsub("Sol", "S", rownames(otu_tmp))
identical(rownames(met_tmp), rownames(otu_tmp))
table(rownames(met_tmp) %in% rownames(otu_tmp))
rownames(met_tmp)[!rownames(met_tmp) %in%  rownames(otu_tmp)] ## two samples with .1
rownames(otu_tmp)[!rownames(otu_tmp) %in%  rownames(met_tmp)] ## these were sequenced twice, but these have many reads... we pick the .1 and remove the other
otu_tmp <- subset(otu_tmp, !rownames(otu_tmp) %in% c("S.S2LR3.2", "S.S6LR3.2"))
rownames(otu_tmp) <- gsub("S.S2LR3.1", "S.S2LR3", rownames(otu_tmp))
rownames(otu_tmp) <- gsub("S.S6LR3.1", "S.S6LR3", rownames(otu_tmp))
identical(rownames(met_tmp), rownames(otu_tmp))
table(rownames(met_tmp) %in% rownames(otu_tmp)) ## TRUE
met_tmp <- met_tmp[rownames(otu_tmp),]
identical(rownames(met_tmp), rownames(otu_tmp)) # TRUE
### remove reads everywhere to decrease diversity while keeping structure, aiming to keep ~1000 most abundant taxa
otu_tmp <- otu_tmp - 20 
otu_tmp[otu_tmp<0] <- 0
otu_tmp <- otu_tmp[,colSums(otu_tmp)>0]
## remove samples with less than 40 taxa
otu_tmp <- subset(otu_tmp, specnumber(otu_tmp) >= 20)
met_tmp <- met_tmp[rownames(otu_tmp),]
## ## ## ## ## sample XX samples of each condition
min_s <- min(table(met_tmp$Sites))
min_s <- ifelse(min_s > 50, 50, min_s)
samples_v1 <- rownames(subset(met_tmp, met_tmp$Sites == "Lake")[sample.int(nrow(subset(met_tmp, met_tmp$Sites == "Lake")), min_s),])
samples_v2 <- rownames(subset(met_tmp, met_tmp$Sites == "River")[sample.int(nrow(subset(met_tmp, met_tmp$Sites == "River")), min_s),])
samples_v3 <- rownames(subset(met_tmp, met_tmp$Sites == "Soil")[sample.int(nrow(subset(met_tmp, met_tmp$Sites == "Soil")), min_s),])
met_tmp <- met_tmp[c(samples_v1, samples_v2, samples_v3),]
otu_tmp <- otu_tmp[c(samples_v1, samples_v2, samples_v3),]
otu_tmp <- otu_tmp[,colSums(otu_tmp)>0]
# 
otu_Bourhane <- otu_tmp
met_Bourhane <- met_tmp


# Garate22 // Station - D2, LUR20
met_tmp <- data.frame(readxl::read_excel("~/Desktop/Archive/Anders/Garate_et_al_2022/metadata_for_sra.xlsx", sheet = "metadata_for_sra"))
rownames(met_tmp) <- gsub("-", ".", met_tmp$Sample)
otu_tmp <- t(read.table("~/Desktop/Archive/Anders/Garate_et_al_2022/Both_OTUs_18S_nano.tsv", header = T, sep = "\t", row.names = 1))
## taxo in the last row
otu_tmp <- subset(otu_tmp, rownames(otu_tmp) != "classification")
identical(rownames(met_tmp), rownames(otu_tmp))
table(rownames(met_tmp) %in% rownames(otu_tmp))
rownames(otu_tmp)[!rownames(otu_tmp) %in% rownames(met_tmp)] ## all samples are in the metadata
rownames(met_tmp)[!rownames(met_tmp) %in% rownames(otu_tmp)] ## two samples are in metadata and not in the OTU table
## subset
met_tmp <- met_tmp[rownames(otu_tmp),]
identical(rownames(met_tmp), rownames(otu_tmp)) # TRUE
table(met_tmp$Station)
otu_tmp <- data.frame(otu_tmp)
## we need to convert back to numeric every cell 
for (i in 1:ncol(otu_tmp)) otu_tmp[,i] <- as.numeric(otu_tmp[,i])
### remove reads everywhere to decrease diversity while keeping structure, aiming to keep ~1000 most abundant taxa
#otu_tmp <- otu_tmp - 20 
#otu_tmp[otu_tmp<0] <- 0
otu_tmp <- otu_tmp[,colSums(otu_tmp)>0]
## remove samples with less than 40 taxa
otu_tmp <- subset(otu_tmp, specnumber(otu_tmp) >= 20)
met_tmp <- met_tmp[rownames(otu_tmp),]
## ## ## ## ## sample XX samples of each condition
min_s <- min(table(met_tmp$Station))
min_s <- ifelse(min_s > 50, 50, min_s)
samples_v1 <- rownames(subset(met_tmp, met_tmp$Station == "D2")[sample.int(nrow(subset(met_tmp, met_tmp$Station == "D2")), min_s),])
samples_v2 <- rownames(subset(met_tmp, met_tmp$Station == "LUR20")[sample.int(nrow(subset(met_tmp, met_tmp$Station == "LUR20")), min_s),])
met_tmp <- met_tmp[c(samples_v1, samples_v2),]
otu_tmp <- otu_tmp[c(samples_v1, samples_v2),]
otu_tmp <- otu_tmp[,colSums(otu_tmp)>0]
# 
otu_Garate22 <- otu_tmp
met_Garate22 <- met_tmp


# Garate25 // Sites - EBI20  ED10  EO10 EOI15 EOK05  EU08
met_tmp <- data.frame(readxl::read_excel("~/Desktop/Archive/Anders/Garate_et_al_2025/Metadata.final.EQ.xlsx", sheet = "Metadata.final.EQ"))
rownames(met_tmp) <- met_tmp$SampleID
otu_tmp <- t(read.table("~/Desktop/Archive/Anders/Garate_et_al_2025/SWARM_table_6sites_final_S.csv", header = T, sep = "\t", row.names = 1))
rownames(otu_tmp) <- gsub("\\.","_", rownames(otu_tmp))
rownames(met_tmp) <- gsub("-","_", rownames(met_tmp))
#otu_tmp <- subset(otu_tmp, rownames(otu_tmp) != "classification")
identical(rownames(met_tmp), rownames(otu_tmp))
table(rownames(met_tmp) %in% rownames(otu_tmp)) # all metadata samples are there
table(rownames(otu_tmp) %in% rownames(met_tmp)) # 43 samples in OTU table are not in metadata
## subset
otu_tmp <- otu_tmp[rownames(met_tmp),]
identical(rownames(met_tmp), rownames(otu_tmp)) # TRUE
table(met_tmp$Sites) 
otu_tmp <- data.frame(otu_tmp)
## we need to convert back to numeric every cell 
for (i in 1:ncol(otu_tmp)) otu_tmp[,i] <- as.numeric(otu_tmp[,i])
### remove reads everywhere to decrease diversity while keeping structure, aiming to keep ~1000 most abundant taxa
otu_tmp <- otu_tmp - 100 
otu_tmp[otu_tmp<0] <- 0
otu_tmp <- otu_tmp[,colSums(otu_tmp)>0]
## remove samples with less than 40 taxa
otu_tmp <- subset(otu_tmp, specnumber(otu_tmp) >= 20)
met_tmp <- met_tmp[rownames(otu_tmp),]
## ## ## ## ## sample XX samples of each condition
min_s <- min(table(met_tmp$Sites))
min_s <- ifelse(min_s > 50, 50, min_s)
samples_v1 <- rownames(subset(met_tmp, met_tmp$Sites == "EBI20")[sample.int(nrow(subset(met_tmp, met_tmp$Sites == "EBI20")), min_s),])
samples_v2 <- rownames(subset(met_tmp, met_tmp$Sites == "ED10")[sample.int(nrow(subset(met_tmp, met_tmp$Sites == "ED10")), min_s),])
samples_v3 <- rownames(subset(met_tmp, met_tmp$Sites == "EO10")[sample.int(nrow(subset(met_tmp, met_tmp$Sites == "EO10")), min_s),])
samples_v4 <- rownames(subset(met_tmp, met_tmp$Sites == "EOI15")[sample.int(nrow(subset(met_tmp, met_tmp$Sites == "EOI15")), min_s),])
samples_v5 <- rownames(subset(met_tmp, met_tmp$Sites == "EOK05")[sample.int(nrow(subset(met_tmp, met_tmp$Sites == "EOK05")), min_s),])
samples_v6 <- rownames(subset(met_tmp, met_tmp$Sites == "EU08")[sample.int(nrow(subset(met_tmp, met_tmp$Sites == "EU08")), min_s),])
met_tmp <- met_tmp[c(samples_v1, samples_v2, samples_v3, samples_v4, samples_v5, samples_v6),]
otu_tmp <- otu_tmp[c(samples_v1, samples_v2, samples_v3, samples_v4, samples_v5, samples_v6),]
otu_tmp <- otu_tmp[,colSums(otu_tmp)>0]
# 
otu_Garate25 <- otu_tmp
met_Garate25 <- met_tmp




# Mandala // Estuary - EA  EB EBI  ED  EL  EM  EN  EO EOI EOK  EU EUR 
met_tmp <- data.frame(readxl::read_excel("~/Desktop/Archive/Anders/Lanzen_et_al_2021_Mandala/metadata.xlsx", sheet = "Feuil1"))
rownames(met_tmp) <- met_tmp$Sample
# we focus on Estuaries
met_tmp <- subset(met_tmp, met_tmp$Environment == "Estuarine")
# we remove Estuaries with too few samples 
met_tmp <- subset(met_tmp, !met_tmp$Estuary %in% c(names(table(met_tmp$Estuary)[table(met_tmp$Estuary) < 10])))
## OTU table
otu_tmp <- t(read.table("~/Desktop/Archive/Anders/Lanzen_et_al_2021_Mandala/SWARM_table_final.tsv", header = T, sep = "\t", row.names = 1)[,1:567]) ## do not import the last column with taxo annotations
#otu_tmp <- subset(otu_tmp, rownames(otu_tmp) != "classification")
#otu_tmp <- sapply(otu_tmp, as.numeric)
table(rownames(otu_tmp) %in% rownames(met_tmp))
## no match.
rownames(otu_tmp) <- gsub("\\.","_", rownames(otu_tmp))
rownames(met_tmp) <- gsub("\\.","_", rownames(met_tmp))
## remove the _S_ etc
rownames(otu_tmp) <- gsub("_S_", "_", rownames(otu_tmp))
rownames(otu_tmp) <- gsub("_WPM_", "_", rownames(otu_tmp))
rownames(otu_tmp) <- gsub("_WBM_", "_", rownames(otu_tmp))
table(rownames(otu_tmp) %in% rownames(met_tmp))
table(rownames(met_tmp) %in% rownames(otu_tmp)) ## most are there now...
rownames(met_tmp)[!rownames(met_tmp) %in% rownames(otu_tmp)] 
rownames(otu_tmp)[grep("EL05", rownames(otu_tmp))] ## got "EL05_Wi2017A", "EL05_Wi2017B" /// we keep only A
rownames(otu_tmp) <- gsub("EL05_Wi2017A", "EL05_Wi2017", rownames(otu_tmp))
rownames(otu_tmp)[grep("EN10", rownames(otu_tmp))] ## got "EN10_Wi2013_PS" /// we remove the _PS
rownames(otu_tmp) <- gsub("_PS", "", rownames(otu_tmp))
rownames(otu_tmp)[grep("EO10", rownames(otu_tmp))] ## got "EO10_Wi2017A", "EO10_Wi2017B" /// we keep only A
rownames(otu_tmp) <- gsub("EO10_Wi2017A", "EO10_Wi2017", rownames(otu_tmp))
rownames(otu_tmp)[grep("EOI20_Wi2017", rownames(otu_tmp))] ## got "EOI20_Wi2017A" /// we remove the "A"
rownames(otu_tmp) <- gsub("EOI20_Wi2017A", "EOI20_Wi2017", rownames(otu_tmp))
table(rownames(met_tmp) %in% rownames(otu_tmp)) ## TRUE
otu_tmp <- otu_tmp[rownames(met_tmp),]
identical(rownames(met_tmp), rownames(otu_tmp)) # TRUE
## 
table(met_tmp$Estuary)
otu_tmp <- data.frame(otu_tmp)
### remove reads everywhere to decrease diversity while keeping structure, aiming to keep ~1000 most abundant taxa
otu_tmp <- otu_tmp[,colSums(otu_tmp)>80]
otu_tmp <- otu_tmp - 70 
otu_tmp[otu_tmp<0] <- 0
otu_tmp <- otu_tmp[,colSums(otu_tmp)>0]
## remove samples with less than 40 taxa
otu_tmp <- subset(otu_tmp, specnumber(otu_tmp) >= 20)
met_tmp <- met_tmp[rownames(otu_tmp),]
## ## ## ## ## sample XX samples of each condition
min_s <- min(table(met_tmp$Estuary))
min_s <- ifelse(min_s > 50, 50, min_s)
samples_v1 <- rownames(subset(met_tmp, met_tmp$Estuary == "EA")[sample.int(nrow(subset(met_tmp, met_tmp$Estuary == "EA")), min_s),])
samples_v2 <- rownames(subset(met_tmp, met_tmp$Estuary == "EB")[sample.int(nrow(subset(met_tmp, met_tmp$Estuary == "EB")), min_s),])
samples_v3 <- rownames(subset(met_tmp, met_tmp$Estuary == "EBI")[sample.int(nrow(subset(met_tmp, met_tmp$Estuary == "EBI")), min_s),])
samples_v4 <- rownames(subset(met_tmp, met_tmp$Estuary == "ED")[sample.int(nrow(subset(met_tmp, met_tmp$Estuary == "ED")), min_s),])
samples_v5 <- rownames(subset(met_tmp, met_tmp$Estuary == "EL")[sample.int(nrow(subset(met_tmp, met_tmp$Estuary == "EL")), min_s),])
samples_v6 <- rownames(subset(met_tmp, met_tmp$Estuary == "EM")[sample.int(nrow(subset(met_tmp, met_tmp$Estuary == "EM")), min_s),])
samples_v7 <- rownames(subset(met_tmp, met_tmp$Estuary == "EN")[sample.int(nrow(subset(met_tmp, met_tmp$Estuary == "EN")), min_s),])
samples_v8 <- rownames(subset(met_tmp, met_tmp$Estuary == "EO")[sample.int(nrow(subset(met_tmp, met_tmp$Estuary == "EO")), min_s),])
samples_v9 <- rownames(subset(met_tmp, met_tmp$Estuary == "EOI")[sample.int(nrow(subset(met_tmp, met_tmp$Estuary == "EOI")), min_s),])
samples_v10 <- rownames(subset(met_tmp, met_tmp$Estuary == "EOK")[sample.int(nrow(subset(met_tmp, met_tmp$Estuary == "EOK")), min_s),])
samples_v11 <- rownames(subset(met_tmp, met_tmp$Estuary == "EU")[sample.int(nrow(subset(met_tmp, met_tmp$Estuary == "EU")), min_s),])
samples_v12 <- rownames(subset(met_tmp, met_tmp$Estuary == "EUR")[sample.int(nrow(subset(met_tmp, met_tmp$Estuary == "EUR")), min_s),])

met_tmp <- met_tmp[c(samples_v1, samples_v2, samples_v3, samples_v4, samples_v5, samples_v6,samples_v7,samples_v8,samples_v9,samples_v10,samples_v11,samples_v12),]
otu_tmp <- otu_tmp[c(samples_v1, samples_v2, samples_v3, samples_v4, samples_v5, samples_v6,samples_v7,samples_v8,samples_v9,samples_v10,samples_v11,samples_v12),]
otu_tmp <- otu_tmp[,colSums(otu_tmp)>0]
# 
otu_Mandala <- otu_tmp
met_Mandala <- met_tmp




### the list of methods to test
#methods_norm <- c("prop", "rarefy", "CSS", "hellinger", "VST", "TMM", "TMMwsp", "chi.square", "GMPR", "wrench", "clr", "rclr", "kmer")
#methods_beta <- c("Bray", "Euc", "Canberra", "Kulczynski", "Horn", "Gower", "altGower", "Pearson", "Spearman", "Chao", "TINA","PINA", "UniFrac","gUniFrac05", "gUniFracVAW", "RF")
#methods_ord <- c("PCoA", "NMDS", "UMAP", "tSNE")

### remove kmer, UniFrac, PINA, as long as we do not have a tree
methods_norm <- c("prop", "rarefy", "CSS", "hellinger", "VST", "TMM", "TMMwsp", "chi.square", "GMPR", "wrench", "clr", "rclr")
methods_beta <- c("Bray", "Euc", "Canberra", "Kulczynski", "Horn", "Gower", "altGower", "Pearson", "Spearman", "Chao", "TINA", "RF")
methods_ord <- c("PCoA", "NMDS", "UMAP", "tSNE")

# ### simler for debug
# methods_norm <- c("prop", "rarefy", "CSS", "clr")
# methods_beta <- c("Bray", "Euc", "Canberra")
# methods_ord <- c("PCoA", "NMDS")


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

## collecting over N datasets
for (i in datasets) all_methods[,i] <- NA
rownames(all_methods) <- all_methods$IDs


######################################################################### //
# 1. Generate the initial simulations of ASV tables  ####


# PERMANOVA F-stat and R2 for comm
init_comm_Fstat <- init_comm_R2 <- all_methods
adna_comm_Fstat <- adna_comm_R2 <- all_methods
# F-stat and R2 for DNA state (only aDNA)
adna_dna_Fstat <- adna_dna_R2 <- all_methods

### Betadisper F-stat (difference in beta dispersion) for DNA state (aDNA only)
# DNA state
adna_dna_betF <- all_methods
# DNA state along gradient is not possible
adna_dnaXcomm_betF <- all_methods

## Correlation scores betadisper Comm - aDNA
corr_bet_commXrich <- all_methods
corr_bet_DNAXrich <- all_methods

###### Regression scores based on ordinations
# Overall (cv) KNN RMSE scores + Pearson correlation
comm_KNNinitACC <- comm_KNNinitR2 <- all_methods  ## for cross validation on initial asv tab
comm_KNNadnaACC <- comm_KNNadnaR2 <- all_methods  ## for aDNA
# KNN transfer RMSE scores (training on modern, prediction on aDNA)
comm_KNNpreds <- all_methods    ## for predictions of all aDNA samples
comm_KNNpreds_a1 <- all_methods ## for predictions of Ancient 1
comm_KNNpreds_a2 <- all_methods ## for predictions of Ancient 2
comm_KNNpreds_a3 <- all_methods ## for predictions of Ancient 3
# Pearson correlation modern - adna
comm_KNNpearson <- all_methods
comm_KNNpearson_a1 <- all_methods
comm_KNNpearson_a2 <- all_methods
comm_KNNpearson_a3 <- all_methods

# Overall (cv) RF RMSE scores + Pearson correlation
comm_RFinitACC <- comm_RFinitR2 <- all_methods  ## for cross validation on initial asv tab
comm_RFadnaACC <- comm_RFadnaR2 <- all_methods  ## for aDNA
# RF transfer RMSE scores (training on modern, prediction on aDNA)
comm_RFpreds <- all_methods    ## for predictions of all aDNA samples
comm_RFpreds_a1 <- all_methods ## for predictions of Ancient 1
comm_RFpreds_a2 <- all_methods ## for predictions of Ancient 2
comm_RFpreds_a3 <- all_methods ## for predictions of Ancient 3
# Pearson correlation modern - adna
comm_RFpearson <- all_methods
comm_RFpearson_a1 <- all_methods
comm_RFpearson_a2 <- all_methods
comm_RFpearson_a3 <- all_methods

###### Classification scores based on asv matrices 
## RF scores for ASV tables based classif // CV and prediction on all ancient + three aDNA effect sizes
norms <- unique(all_methods$normalization) 
# RF
score_rf_micro <- score_rf_macro <- score_rf_accuracy <- accuracy_rf_cv_init <- accuracy_rf_cv_adna <- accuracy_rf_asv <- accuracy_rf_asv_a1 <- accuracy_rf_asv_a2 <- accuracy_rf_asv_a3 <- data.frame(array(NA, c(length(norms), length(datasets))))
colnames(score_rf_micro) <- colnames(score_rf_accuracy) <- colnames(accuracy_rf_cv_init) <- colnames(accuracy_rf_cv_adna) <- colnames(accuracy_rf_asv) <- colnames(accuracy_rf_asv_a1) <- colnames(accuracy_rf_asv_a2) <- colnames(accuracy_rf_asv_a3) <- datasets
rownames(score_rf_micro) <- rownames(score_rf_accuracy) <- rownames(accuracy_rf_cv_init) <- rownames(accuracy_rf_cv_adna) <- rownames(accuracy_rf_asv) <- rownames(accuracy_rf_asv_a1) <- rownames(accuracy_rf_asv_a2) <- rownames(accuracy_rf_asv_a3) <- norms
corr_rf_asv <- corr_rf_asv_a1 <- corr_rf_asv_a2 <- corr_rf_asv_a3 <- score_rf_accuracy

# KNN 
score_knn_micro <- score_knn_macro <- score_knn_accuracy <- accuracy_knn_cv_init <- accuracy_knn_cv_adna <- accuracy_knn_asv <- accuracy_knn_asv_a1 <- accuracy_knn_asv_a2 <- accuracy_knn_asv_a3 <-data.frame(array(NA, c(length(norms),  length(datasets))))
colnames(score_knn_micro) <- colnames(score_knn_accuracy) <- colnames(accuracy_knn_cv_init) <- colnames(accuracy_knn_cv_adna) <- colnames(accuracy_knn_asv) <- colnames(accuracy_knn_asv_a1) <- colnames(accuracy_knn_asv_a2) <- colnames(accuracy_knn_asv_a3) <- datasets
rownames(score_knn_micro) <- rownames(score_knn_accuracy) <- rownames(accuracy_knn_cv_init) <- rownames(accuracy_knn_cv_adna) <- rownames(accuracy_knn_asv) <- rownames(accuracy_knn_asv_a1) <- rownames(accuracy_knn_asv_a2) <- rownames(accuracy_knn_asv_a3) <- norms
corr_knn_asv <- corr_knn_asv_a1 <- corr_knn_asv_a2 <- corr_knn_asv_a3 <- score_knn_accuracy

# 
# ## collect the parameters of simulation, sparsity and all
# params <- c("n.samples", "n.ASVs", "mean.shape", "mean.rate", "lib.loc", "lib.scale", "diff.exp", "de.fac.loc", "de.fac.scale", "bcv.common", 
#             "nASVs.init", "nASVs.adna", "nReads.init", "nReads.adna", 
#             "path.length", "path.skew", "path.nonlinearProb", "path.sigmaFac",
#             "sparsity.init", "sparsity.adna", "sd.reads.samples.init", "sd.reads.samples.adna",  "seed")
# logs.params <- array(NA, c(length(params), runs))
# rownames(logs.params) <- params
# colnames(logs.params) <- paste0("run.", 1:ncol(logs.params))
# 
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
## this is done below for each training set (ASV only)
#grid_rf <- expand.grid(mtry= c(floor(ncol(dat_cv) / 12), floor(ncol(dat_cv) / 6), floor(ncol(dat_cv) / 3), floor(ncol(dat_cv) / 2) ))

### collect statistics on the real datasets 
datasets_specs <- data.frame(
  nLevels = rep(NA, length(datasets)),
  nSamples  = rep(NA, length(datasets)),
  nASVs.init  = rep(NA, length(datasets)),
  nReads.init = rep(NA, length(datasets)),
  nASVs.adna  = rep(NA, length(datasets)),
  nReads.adna = rep(NA, length(datasets)),
  sd.reads.samples.init = rep(NA, length(datasets)),
  sd.reads.samples.adna = rep(NA, length(datasets)),
  sparsity.init = rep(NA, length(datasets)),
  sparsity.adna = rep(NA, length(datasets)))
                             
rownames(datasets_specs) <- datasets
                             

currentDataset <- 4

# end <- foreach::foreach(run = 1:runs) %dopar% { if want to run multiple run in parralel  }
for (currentDataset in 17:length(datasets)) {
  
  dataset <- datasets[currentDataset]
  variable<- variables[currentDataset]
  
  ### create directory
  path.exp <- file.path(getwd(), paste0("realData_", dataset))
  if(!dir.exists(path.exp)) dir.create(path.exp)
  path.exp <- paste0(path.exp, "/")
  
  asv <- data.frame(get(paste0("otu_", dataset)))
  met <- data.frame(get(paste0("met_", dataset)))
  
  ## collect specs
  nsamples <- nrow(asv)
  nASVs <-  ncol(asv)
  nReads <- sum(asv)
  datasets_specs[dataset, "nSamples"] <- nsamples
  datasets_specs[dataset, "nASVs.init"] <- nASVs
  datasets_specs[dataset, "nReads.init"] <- nReads
  datasets_specs[dataset, "sd.reads.samples.init"] <- sd(rowSums(asv))
  datasets_specs[dataset, "sparsity.init"] <- sparsity(asv)
  ## levels of variable
  datasets_specs[dataset, "nLevels"] <- length(unique(met[,variable]))
  
  met[,variable] <- as.character(met[,variable])
  
  ## some initial plotting
  asv_norm <- decostand(asv, method = "total")
  veg_bray <- vegdist(asv_norm, method = "bray")
  ad <- adonis2(veg_bray ~ met[,variable], permutations = 999, parallel = CORES)
  mm <- metaMDS(veg_bray, k = 2, autotransform = F, wascores = F, try = 20, trace = F)
  coords <- cbind(as.data.frame(mm$points), variable = met[,variable])
  
  p1 <- ggplot(coords, aes(x = MDS1, y = MDS2, color = variable)) + 
    geom_point() + 
    scale_color_brewer(palette = "Set1") + 
    annotate("text", label = paste0("stress: ", round(mm$stress,3)), x = -Inf + 1, y = Inf - 1, hjust = 0, vjust = 1) + 
    labs(title = paste0("NMDS_Prop_Bray-Curtis\n",variable," F-stat: ", round(ad$F[1], 2)), color = paste0(variable)) + 
    theme_light()
  
  asv_norm <- decostand(asv, method = "clr", pseudocount = 1)
  veg_euc <- vegdist(asv_norm, method = "euc")
  ad <- adonis2(veg_euc ~ met[,variable], permutations = 999, parallel = CORES)
  pcoa <- try(ape::pcoa(veg_euc, correction = "lingoes"), silent = T)
  if (class(pcoa) == "try-error") {
    pcoa <- ape::pcoa(sqrt(asv_norm), correction = "lingoes")
    message("had to be corrected with sqrt()")
  } else if (length(grep("Corr", colnames(pcoa$values))) > 0) {
    PCOA_var_axis <- round(pcoa$values$Rel_corr_eig[1:2] * 100, 2)
  } else {PCOA_var_axis <- round(pcoa$values$Relative_eig[1:2] * 100, 2) }
  coords <- cbind(as.data.frame(pcoa$vectors[,1:2]), variable = met[,variable])
  
  p2 <- ggplot(coords, aes(x = Axis.1, y = Axis.2, color = variable)) + 
    geom_point() +
    xlab(paste0("Axis.1: ", PCOA_var_axis[1], "%")) +
    ylab(paste0("Axis.2: ", PCOA_var_axis[2], "%")) +
    scale_color_brewer(palette = "Set1") + 
    labs(title = paste0("PCoA_clr_Euclidean\n",variable," F-stat: ", round(ad$F[1], 2)), color = paste0(variable)) + 
    theme_light()
  
  p1 + p2 + plot_layout(guides = 'collect') 
  
  ggsave(paste0(path.exp, "00_modernDNAsim_cond_", dataset, "_run_modern_asv_tab.pdf"), width = 8, height = 3.5)
  
  
  ######################################################################### //
  # 3. Add real V9 ASV sequences + make tree + prep metadata + simulating ancient DNA signal ####
  
  if (dataset == "TARA") {
    ## impossible to run it locally even with mem.maxVSize(vsize = 52768) // takes 160 Go ram on ORION node.
    # ## to execute on ORION: 
    # ## get sequences
    # setwd("~/com_sim_kmer_tree/")
    # repset <- ape::read.FASTA("tara.fasta", type = "DNA")
    # ## make tree for this dataset on ORION
    # library(kmer)
    # distkmer <- kdistance(repset, k = 5)
    # phykmer <- ape::nj(distkmer)
    # distkmer_list <- colMeans(as.matrix(distkmer))
    # outgroup <- names(which(distkmer_list == max(distkmer_list)))
    # phykmer_root <- ape::root(phykmer, outgroup, resolve.root = TRUE)
    # saveRDS(phykmer_root, "phykmer_root.rds")
  }
  
  
  ## add a vector with ancient DNA to simulate
  met$DNA <- "modern"
  ## we do by 1/4 for each levels of variable
  for (i in unique(met[,variable])) {
    tmp_names <- rownames(met[met[,variable] == i,])
    n <- nrow(met[met[,variable] == i,])
    vec <- c(1:n)
    ancient_1 <- vec[sample.int(length(vec), floor(n/4))]
    vec <- vec[!vec %in% ancient_1]
    ancient_2 <- vec[sample.int(length(vec), floor(n/4))]
    vec <- vec[!vec %in% ancient_2]
    ancient_3 <- vec[sample.int(length(vec), floor(n/4))]
    # paste it in the 
    met[tmp_names[ancient_1],"DNA"] <- "ancient 1"
    met[tmp_names[ancient_2],"DNA"] <- "ancient 2"
    met[tmp_names[ancient_3],"DNA"] <- "ancient 3"
    
  }
  
  ## keep asv table as initial conditions
  asv_init <- asv
  met_init <- met
  
  
  ## making some drop-out (false negatives) of ASVs while keeping sequencing depth approx. constant, to mimic ancient DNA (theoretical) signal:
  # --> DNA fragmentation leading to no amplification success of some 18S fragments
  # --> low DNA concentration, leading to detection patchiness between PCR replicates (especially mid-to-rare DNA molecules).
  for (i in 1:nrow(met)) {
    if (met[i,"DNA"] == "ancient 1") {
      ## approx 1/4 ASV drop out 
      drop.out <- tryCatch({ colnames(asv[i,asv[i,]>0])[sample.int(ncol(asv[i,asv[i,]>0]), size = ceiling(rnorm(1, floor(ncol(asv[i,asv[i,]>0])/4), sd = sqrt(ncol(asv[i,asv[i,]>0])))), replace = F)]}, error = function(e) {
        # Handle the specific sampling error here
        message("Sampling failed: ", e$message)
        # Do something else instead (fallback)
        colnames(asv[i,asv[i,]>0])[sample.int(ncol(asv[i,asv[i,]>0]), size = ceiling(rnorm(1, floor(ncol(asv[i,asv[i,]>0])/4), sd = sqrt(ncol(asv[i,asv[i,]>0]))/2)), replace = F)]
      })
      #drop.out <- colnames(asv[i,asv[i,]>0])[sample.int(ncol(asv[i,asv[i,]>0]), size = ceiling(rnorm(1, floor(ncol(asv[i,asv[i,]>0])/4), sd = sqrt(ncol(asv[i,asv[i,]>0])))), replace = F)]
      ## distributing reads randomly among up to 10% most abundant ASVs 
      nreads <- sum(asv[i,drop.out]) ## how many reads dropped? 
      nAbund <-  sample.int(ceiling(ncol(asv[i,asv[i,]>0])/10), 1) ## which abundant ASVs to redistribute to? 
      add.in <- ceiling(nreads / nAbund) ## how many read to add per sample?
      vec <- rep(add.in, nAbund) # base vector
      vec <- vec + ceiling(rnorm(length(vec), 0, sd = sqrt(ncol(asv[i,asv[i,]>0]))*3)) ## adding some noise in the reads counts.
      # muting the drop-out
      asv[i,drop.out] <- 0
      # adding to nAbund ASVs
      asv[i,order(as.numeric(asv[i,]), decreasing = T)][1:nAbund] <- asv[i,order(as.numeric(asv[i,]), decreasing = T)][1:nAbund] + vec
    } else if (met[i,"DNA"] == "ancient 2") {
      ## approx 1/2 ASV drop out 
      drop.out <- tryCatch({ colnames(asv[i,asv[i,]>0])[sample.int(ncol(asv[i,asv[i,]>0]), size = ceiling(rnorm(1, floor(ncol(asv[i,asv[i,]>0])/2), sd = sqrt(ncol(asv[i,asv[i,]>0])))), replace = F)]}, error = function(e) {
        # Handle the specific sampling error here
        message("Sampling failed: ", e$message)
        # Do something else instead (fallback)
        colnames(asv[i,asv[i,]>0])[sample.int(ncol(asv[i,asv[i,]>0]), size = ceiling(rnorm(1, floor(ncol(asv[i,asv[i,]>0])/2), sd = sqrt(ncol(asv[i,asv[i,]>0]))/2)), replace = F)]
      })
      #drop.out <- colnames(asv[i,asv[i,]>0])[sample.int(ncol(asv[i,asv[i,]>0]), size = ceiling(rnorm(1, floor(ncol(asv[i,asv[i,]>0])/2), sd = sqrt(ncol(asv[i,asv[i,]>0])))), replace = F)]
      ## distributing reads randomly among up to 10% most abundant ASVs 
      nreads <- sum(asv[i,drop.out]) ## how many reads dropped? 
      nAbund <-  sample.int(ceiling(ncol(asv[i,asv[i,]>0])/10), 1) ## which abundant ASVs to redistribute to? 
      add.in <- ceiling(nreads / nAbund) ## how many read to add per sample?
      vec <- rep(add.in, nAbund) # base vector
      vec <- vec + ceiling(rnorm(length(vec), 0, sd = sqrt(ncol(asv))*3)) ## adding some noise in the reads counts.
      # muting the drop-out
      asv[i,drop.out] <- 0
      # adding to nAbund ASVs
      asv[i,order(as.numeric(asv[i,]), decreasing = T)][1:nAbund] <- asv[i,order(as.numeric(asv[i,]), decreasing = T)][1:nAbund] + vec
    } else if (met[i,"DNA"] == "ancient 3") {
      ## approx 3/4 ASV drop out 
      drop.out <- tryCatch({ colnames(asv[i,asv[i,]>0])[sample.int(ncol(asv[i,asv[i,]>0]), size = ceiling(rnorm(1, floor(3*ncol(asv[i,asv[i,]>0])/4), sd = sqrt(ncol(asv[i,asv[i,]>0])))), replace = F)]}, error = function(e) {
        # Handle the specific sampling error here
        message("Sampling failed: ", e$message)
        # Do something else instead (fallback)
        colnames(asv[i,asv[i,]>0])[sample.int(ncol(asv[i,asv[i,]>0]), size = ceiling(rnorm(1, floor(3*ncol(asv[i,asv[i,]>0])/4), sd = sqrt(ncol(asv[i,asv[i,]>0]))/2)), replace = F)]
      })
      ## distributing reads randomly among up to 10% most abundant ASVs 
      nreads <- sum(asv[i,drop.out]) ## how many reads dropped? 
      nAbund <-  sample.int(ceiling(ncol(asv[i,asv[i,]>0])/10), 1) ## which abundant ASVs to redistribute to? 
      add.in <- ceiling(nreads / nAbund) ## how many read to add per sample?
      vec <- rep(add.in, nAbund) # base vector
      vec <- vec + ceiling(rnorm(length(vec), 0, sd = sqrt(ncol(asv))*3)) ## adding some noise in the reads counts.
      # muting the drop-out
      asv[i,drop.out] <- 0
      # adding to nAbund ASVs
      asv[i,order(as.numeric(asv[i,]), decreasing = T)][1:nAbund] <- asv[i,order(as.numeric(asv[i,]), decreasing = T)][1:nAbund] + vec
    } 
  }
  
  ## in case any negative count
  asv_adna <- abs(asv[,colSums(asv)>0])
  met_adna <- met
  
  ## collect summary stats
  datasets_specs[dataset,"nASVs.adna"] <- ncol(asv_adna)
  datasets_specs[dataset,"nReads.adna"] <- sum(asv_adna)
  datasets_specs[dataset,"sparsity.adna"] <- sparsity(asv_adna)
  datasets_specs[dataset,"sd.reads.samples.adna"] <- sd(rowSums(asv_adna))
  
  saveRDS(datasets_specs, paste0("dataset_specs_",dataset,".rds"))
  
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
    
    met$DNA <- factor(met$DNA, c("modern", "ancient 1", "ancient 2", "ancient 3"))
    
    ## alpha metrics
    met$SeqDepth <- rowSums(asv)
    met$nASVs <- specnumber(asv)
    met$Shannon <- vegan::diversity(asv)
    met$normRich <- rarefy(asv, min(rowSums(asv)))
    #FaithPD <- picante::pd(asv, phykmer_root, include.root=TRUE)
    #met$pd <- FaithPD$PD
    
    p1 <- ggplot(met, aes(x=DNA, y= SeqDepth)) + theme_light() + 
      geom_violin() + geom_jitter(size = .5, aes(color = DNA)) + stat_compare_means(method = "anova", label.y = Inf, vjust = 1) + ylab("Sequencing depth")
    p2 <- ggplot(met, aes(x=DNA, y= normRich)) + theme_light() + 
      geom_violin() + geom_jitter(size = .5, aes(color = DNA)) + stat_compare_means(method = "anova", label.y = -Inf, vjust = -.5) + ylab("Norm. ASV richness")
    p3 <- ggplot(met, aes(x=DNA, y= Shannon)) + theme_light() + 
      geom_violin() + geom_jitter(size = .5, aes(color = DNA)) + stat_compare_means(method = "anova", label.y = -Inf, vjust = -.5) + ylab("Shannon index")
    pPD1 <- ggplot(met, aes(x=DNA, y= pd)) + theme_light() + 
      geom_violin() + geom_jitter(size = .5, aes(color = DNA)) + stat_compare_means(method = "anova", label.y = -Inf, vjust = -.5) + ylab("Faith PD")
    
    p4 <- ggplot(met, aes(x=get(variable), y= SeqDepth)) + theme_light() + 
      geom_violin() + geom_jitter(size = .5, aes(color = DNA)) + stat_compare_means(method = "anova", label.y = -Inf, vjust = -.5) + ylab("Sequencing depth") +
      xlab(paste0(variable))
      #geom_point(aes(color = DNA)) + stat_cor(method = "pearson") + ylab("Sequencing depth")
    p5 <- ggplot(met, aes(x=get(variable), y= normRich)) + theme_light() + 
      geom_violin() + geom_jitter(size = .5, aes(color = DNA)) + stat_compare_means(method = "anova", label.y = -Inf, vjust = -.5) + ylab("Norm. ASV richness") +
      xlab(paste0(variable))
      #geom_point(aes(color = DNA)) + stat_cor(method = "pearson") + ylab("Norm. ASV richness")
    p6 <- ggplot(met, aes(x=get(variable), y= Shannon)) + theme_light() + 
      geom_violin() + geom_jitter(size = .5, aes(color = DNA)) + stat_compare_means(method = "anova", label.y = -Inf, vjust = -.5) + ylab("Shannon index") +
      xlab(paste0(variable))
      #geom_point(aes(color = DNA)) + stat_cor(method = "pearson") + ylab("Shannon index")
    pPD2 <- ggplot(met, aes(x=get(variable), y= pd)) + theme_light() + 
      geom_point(aes(color = DNA)) + stat_cor(method = "pearson") + ylab("Faith PD")
    
    #p1 + p2 + p3 + pPD1 + p4 + p5 + p6 + pPD2 + plot_layout(ncol = 4, guides = 'collect') + plot_annotation(tag_levels = "A")
    p1 + p2 + p3 + p4 + p5 + p6 + plot_layout(ncol = 3, guides = 'collect') + plot_annotation(tag_levels = "A")
    
    ggsave(paste0(path.exp, "01_alpha_metrics_",tab,"_", dataset, "_.pdf"), width = 14, height = 5)
    
    ######################################################################### //
    # 5. Normalization + beta diversity metrics ####
    
    # fix run as 1
    run <- 1
    
    for (norm in unique(all_methods$normalization)) {
      if (norm == "prop") assign(paste0("asv_", tab, "_", dataset, "run",run, "prop"), decostand(asv, method = "total"))
      if (norm == "rarefy") assign(paste0("asv_", tab, "_", dataset, "run",run, "rarefy"), rrarefy(asv, min(rowSums(asv))))
      if (norm == "CSS") assign(paste0("asv_", tab, "_", dataset, "run",run, "CSS"), cssNorm(asv, samples_as_rows = T))
      if (norm == "hellinger") assign(paste0("asv_", tab, "_", dataset, "run",run, "hellinger"), decostand(asv, method = "hellinger"))
      if (norm == "chi.square") assign(paste0("asv_", tab, "_", dataset, "run",run, "chi.square"), decostand(asv, method = "chi.square"))
      if (norm == "clr") assign(paste0("asv_", tab, "_", dataset, "run",run, "clr"), decostand(asv, method = "clr", pseudocount = 1))
      if (norm == "rclr") assign(paste0("asv_", tab, "_", dataset, "run",run, "rclr"), decostand(asv, method = "rclr"))
      if (norm == "VST") {
        # dds <- DESeqDataSetFromMatrix(countData = t(asv+1), colData = met, design = ~ 1) 
        # dds <- estimateSizeFactors(dds) 
        # normalized_counts <- t(counts(dds, normalized=TRUE))
        # below gives the same faster. 
        DESeqVST_counts <- t(varianceStabilizingTransformation(t(asv + 1), blind=TRUE)) ## adding a pseudo-count is necessary https://www.biostars.org/p/440379/ // blind for not accounting for experimental design
        assign(paste0("asv_", tab, "_", dataset, "run",run, "VST"), DESeqVST_counts)
      }
      if (norm == "TMM") {
        TMM <- edgeR::DGEList(t(asv))
        TMM <- edgeR::calcNormFactors(TMM, method = c("TMM"))
        TMM <- t(edgeR::cpm(TMM))
        assign(paste0("asv_", tab, "_", dataset, "run",run, "TMM"), TMM)
      }
      if (norm == "TMMwsp") {
        TMMwsp <- edgeR::DGEList(t(asv))
        TMMwsp <- edgeR::calcNormFactors(TMMwsp, method = c("TMMwsp"))
        TMMwsp <- t(edgeR::cpm(TMMwsp))
        assign(paste0("asv_", tab, "_", dataset, "run",run, "TMMwsp"), TMMwsp)
      }
      # if (norm == "edgeR.RLE") { ### it does not calculates the norm.factors for some reason... 
      #   RLE <- edgeR::DGEList(t(asv))
      #   RLE <- edgeR::calcNormFactors(RLE, method = c("RLE"))
      #   RLE <- t(edgeR::cpm(RLE))
      #   assign(paste0("asv_", tab, "_", dataset, "run",run, "edgeR.RLE"), RLE)
      # }
      if (norm == "GMPR") {
        asv_GMPRNorm <- GUniFrac::GMPR(t(asv), min_ct = 2, intersect_no = 1) 
        out <- names(asv_GMPRNorm[is.na(asv_GMPRNorm)])
        asv_GMPRNorm <- asv_GMPRNorm[!names(asv_GMPRNorm) %in% out]
        asv_GMPR <- asv[!rownames(asv) %in% out,]
        asv_GMPRNorm <- t(t(asv_GMPR) / asv_GMPRNorm)
        assign(paste0("asv_", tab, "_", dataset, "run",run, "GMPR"), asv_GMPRNorm)
      } 
      if (norm == "wrench") { ## see here: https://www.nicholas-ollberding.com/post/wrench-normalization-for-sparse-microbiome-data/
        wrench_norm <- Wrench::wrench(t(asv), met$DNA)
        asv_WRENCHnorm <- t(sweep(t(asv), 2, wrench_norm$nf, FUN = '/'))
        assign(paste0("asv_", tab, "_", dataset, "run",run, "wrench"), asv_WRENCHnorm)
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
        assign(paste0("asv_", tab, "_", dataset, "run",run, "kmer"), kmer_tab)
        
      }
    }
    
    ####### Beta-div 
    
    norms <- unique(all_methods$normalization)[!unique(all_methods$normalization) %in% c("raw")] ## apply beta-diversity metrics on all normalized (but for raw counts)
    betas <- unique(all_methods$beta_div)[!unique(all_methods$beta_div) %in% c("TINA", "PINA", "UniFrac", "gUniFrac05", "gUniFracVAW", "Chao")] ## <- these are beta-diversity using raw counts or rarefied 

    for (norm in norms) {
      for (beta in betas) {
        if (beta == "Bray" & !norm %in% c("clr","rclr","VST")) assign(paste0("asv_", tab, "_", dataset, "run",run, norm, beta), as.matrix(vegdist(get(paste0("asv_", tab, "_", dataset, "run",run, norm)), method = "bray")))
        if (beta == "Canberra" & !norm %in% c("clr","rclr","VST")) assign(paste0("asv_", tab, "_", dataset, "run",run, norm, beta), as.matrix(vegdist(get(paste0("asv_", tab, "_", dataset, "run",run, norm)), method = "canb")))
        if (beta == "Kulczynski" & !norm %in% c("clr","rclr","VST")) assign(paste0("asv_", tab, "_", dataset, "run",run, norm, beta), as.matrix(vegdist(get(paste0("asv_", tab, "_", dataset, "run",run, norm)), method = "kulczynski")))
        if (beta == "Horn" & !norm %in% c("clr","rclr","VST")) assign(paste0("asv_", tab, "_", dataset, "run",run, norm, beta), as.matrix(vegdist(get(paste0("asv_", tab, "_", dataset, "run",run, norm)), method = "horn")))
        if (beta == "Gower" & !norm %in% c("clr","rclr","VST")) assign(paste0("asv_", tab, "_", dataset, "run",run, norm, beta), as.matrix(vegdist(get(paste0("asv_", tab, "_", dataset, "run",run, norm)), method = "gow")))
        if (beta == "altGower" & !norm %in% c("clr","rclr","VST")) assign(paste0("asv_", tab, "_", dataset, "run",run, norm, beta), as.matrix(vegdist(get(paste0("asv_", tab, "_", dataset, "run",run, norm)), method = "altGower")))
        if (beta == "Pearson") assign(paste0("asv_", tab, "_", dataset, "run",run, norm, beta), as.matrix(get_dist(get(paste0("asv_", tab, "_", dataset, "run",run, norm)), method = "pearson")))
        if (beta == "Spearman") assign(paste0("asv_", tab, "_", dataset, "run",run, norm, beta), as.matrix(get_dist(get(paste0("asv_", tab, "_", dataset, "run",run, norm)), method = "spearman")))
        if (beta == "Euc" & norm %in% c("hellinger","chi.square","clr","rclr","VST")) assign(paste0("asv_", tab, "_", dataset, "run",run, norm, beta), as.matrix(vegdist(get(paste0("asv_", tab, "_", dataset, "run",run, norm)), method = "euc")))
        if (beta == "RF") {
          ## RF distance matrix
          rf_uns <- randomForest::randomForest(x = get(paste0("asv_", tab, "_", dataset, "run",run, norm)), 
                                               mtry = floor(ncol(get(paste0("asv_", tab, "_", dataset, "run",run, norm)))/3), ntree = 200, proximity = TRUE, oob.prox = FALSE)
          asv_rf_dist <- 1- rf_uns$proximity
          assign(paste0("asv_", tab, "_", dataset, "run",run, norm, beta), as.matrix(asv_rf_dist))
        }
      }
    }
    
    ### TINA / PINA / UniFrac // with raw counts
    beta <- "TINA"
    ## sparcc
    sss <- sparcc(t(asv), size.thresh = 1, pseudocount=10^-6, nblocks=5, use.cores = CORES)
    ## https://github.com/defleury/Schmidt_et_al_2016_community_similarity/blob/master/prepare.community_similarity_data.R
    tmp.S <- cor.par(sss, method="pearson", use.cores= CORES) ### // "Therefore, it is important to transform the interaction matrix IC to a common scale; we do this by
    # correlating taxa by their pairwise associations to all other taxa in the system..." in the paper
    s.sparcc <- 0.5 * (tmp.S + 1) ## // so we do a Pearson correlation of the taxa association to all other taxa...
    ## and give it to TINA/PINA function
    assign(paste0("asv_", tab, "_", dataset, "run",run, "raw", beta), as.matrix(community.similarity.corr.par(t(asv), S=s.sparcc, distance="jaccard.corr.w.norm", use.cores = CORES)))
    
    # # PINA 
    # beta <- "PINA"
    # curr.cophenetic_tree <- cophenetic(phykmer_root)
    # curr.cophenetic_tree <- curr.cophenetic_tree[colnames(asv), colnames(asv)]
    # tmp.S <- cor.par(curr.cophenetic_tree, method="pearson", use.cores=CORES)
    # s.phylo <- 0.5 * (tmp.S + 1)
    # ## and give it to TINA/PINA function
    # assign(paste0("asv_", tab, "_", dataset, "run",run, "raw", beta), as.matrix(community.similarity.corr.par(t(asv), S=s.phylo, distance="jaccard.corr.w.norm", use.cores = CORES)))
    # 
    # # UniFrac
    # beta <- "UniFrac"
    # OTU <- phyloseq::otu_table(asv, taxa_are_rows = F)
    # OTU <- phyloseq::phyloseq(OTU, phykmer_root)
    # uni <-    phyloseq::UniFrac(OTU, weighted=T, normalized=TRUE, parallel=T, fast=TRUE)
    # # uni_un <- phyloseq::UniFrac(OTU, weighted=F, normalized=TRUE, parallel=T, fast=TRUE) we don't do unweighted.
    # assign(paste0("asv_", tab, "_", dataset, "run",run, "raw", beta), as.matrix(uni))
    # 
    # ## gUniFrac
    # guni     <- GUniFrac(asv, phykmer_root, alpha = c(0.5, 1))
    # beta <- "gUniFrac05"
    # guni_05  <- guni$unifracs[, , "d_0.5"]
    # assign(paste0("asv_", tab, "_", dataset, "run",run, "raw", beta), as.matrix(guni_05))
    # beta <- "gUniFracVAW"
    # guni_VAW <- guni$unifracs[, , "d_VAW"]
    # assign(paste0("asv_", tab, "_", cond, "run",run, "raw", beta), as.matrix(guni_VAW))
    # 
    ## Chao distances
    beta <- "Chao"
    veg_chao <- vegdist(asv, method = "chao")
    assign(paste0("asv_", tab, "_", dataset, "run",run, "raw", beta), as.matrix(veg_chao))
    
    ############################################# TINA / PINA / UniFrac / Chao // with rarefied counts
    asv_raref <- get(paste0("asv_", tab, "_", dataset, "run",run, "rarefy"))
    
    beta <- "TINA"
    #source("https://raw.githubusercontent.com/defleury/Schmidt_et_al_2016_community_similarity/master/functions.community_similarity.R")
    ## sparcc
    sss <- sparcc(t(asv_raref), size.thresh = 1, pseudocount=10^-6, nblocks=5, use.cores = CORES)
    ## https://github.com/defleury/Schmidt_et_al_2016_community_similarity/blob/master/prepare.community_similarity_data.R
    tmp.S <- cor.par(sss, method="pearson", use.cores= CORES) ### // "Therefore, it is important to transform the interaction matrix IC to a common scale; we do this by
    # correlating taxa by their pairwise associations to all other taxa in the system..." in the paper
    s.sparcc <- 0.5 * (tmp.S + 1) ## // so we do a Pearson correlation of the taxa association to all other taxa...
    ## and give it to TINA/PINA function
    assign(paste0("asv_", tab, "_", dataset, "run",run, "rarefy", beta), as.matrix(community.similarity.corr.par(t(asv_raref), S=s.sparcc, distance="jaccard.corr.w.norm", use.cores = CORES)))
    
    # # PINA 
    # beta <- "PINA"
    # curr.cophenetic_tree <- cophenetic(phykmer_root)
    # curr.cophenetic_tree <- curr.cophenetic_tree[colnames(asv_raref), colnames(asv_raref)]
    # tmp.S <- cor.par(curr.cophenetic_tree, method="pearson", use.cores=CORES)
    # s.phylo <- 0.5 * (tmp.S + 1)
    # ## and give it to TINA/PINA function
    # assign(paste0("asv_", tab, "_", dataset, "run",run, "rarefy", beta), as.matrix(community.similarity.corr.par(t(asv_raref), S=s.phylo, distance="jaccard.corr.w.norm", use.cores = CORES)))
    # 
    # # UniFrac
    # beta <- "UniFrac"
    # OTU <- phyloseq::otu_table(asv_raref, taxa_are_rows = F)
    # OTU <- phyloseq::phyloseq(OTU, phykmer_root)
    # uni <-    phyloseq::UniFrac(OTU, weighted=T, normalized=TRUE, parallel=T, fast=TRUE)
    # # uni_un <- phyloseq::UniFrac(OTU, weighted=F, normalized=TRUE, parallel=T, fast=TRUE) we don't do unweighted.
    # assign(paste0("asv_", tab, "_", dataset, "run",run, "rarefy", beta), as.matrix(uni))
    # 
    # ## gUniFrac /// d_VAW only in GUniFrac v1.3
    # guni     <- GUniFrac(asv_raref, phykmer_root, alpha = c(0.5, 1))
    # beta <- "gUniFrac05"
    # guni_05  <- guni$unifracs[, , "d_0.5"]
    # assign(paste0("asv_", tab, "_", dataset, "run",run, "rarefy", beta), as.matrix(guni_05))
    # beta <- "gUniFracVAW"
    # guni_VAW <- guni$unifracs[, , "d_VAW"]
    # assign(paste0("asv_", tab, "_", dataset, "run",run, "rarefy", beta), as.matrix(guni_VAW))
    # 
    ## Chao distances
    beta <- "Chao"
    veg_chao <- vegdist(asv_raref, method = "chao")
    assign(paste0("asv_", tab, "_", dataset, "run",run, "rarefy", beta), as.matrix(veg_chao))
    
    ######################################################################### //
    # 6. Ordinations + betadisper  ####
    ###### Now ordinations! + betadisper on beta-diversity matrices (ie not yet on ordinations, see below)
    ## make list of all unique beta-div matrices and map betadispersion measures
    ## betadisper DNA level
    beta_matrices_DNA <- data.frame(IDs = unique(paste0(all_methods$normalization, "_", all_methods$beta_div)),
                                    PCoA_correction = NA, PCoA_one_vec_correction = NA, NMDS_neg_in_dist = NA, DONE = NA, BetaDisp_modern = NA, BetaDisp_ancient_1 = NA,BetaDisp_ancient_2 = NA,
                                    BetaDisp_ancient_3 = NA, BetaDisp_F = NA, BetaDisp_p = NA, 
                                    Adonis_R = NA, Adonis_F = NA, Adonis_p = NA, 
                                    Corr.betadisp.grad.rich = NA, Corr.betadisp.DNA.rich = NA, 
                                    R2.Betadisp.Rich = NA, Slope.Betadisp.Rich = NA, Pval.Betadisp.Rich = NA,
                                    R2.Betadisp.Shan = NA, Slope.Betadisp.Shan = NA, Pval.Betadisp.Shan = NA)
    rownames(beta_matrices_DNA) <- beta_matrices_DNA$IDs
    
    ## betadisper DNA x Comm 
    beta_matrices_DNAComm <- beta_matrices_DNA
    
    ## collect betadisper results 
    met_betadisp <- met 
    
    cpt <- 1 ## dummy counter
    
    ## tmp: remove unifrac and kmer until we have tree
    #fetch_all <- beta_matrices_DNA[-grep("kmer", beta_matrices_DNA$IDs),]
    #fetch_all <- fetch_all[-grep("UniFrac", fetch_all$IDs),]
    
    for (fetch in beta_matrices_DNA$IDs) {
    #for (fetch in fetch_all$IDs) {
      ## make even more unambiguous vector to get the methods (e.g. problem with clr and rclr)
      fetchplus <- paste0("^", "asv_",tab,"_",dataset, "run", run, gsub("_", "", fetch),"$")
      tmp_met <- ls()[grep(fetchplus, ls())] ## if one of the methods for which we have a beta-div matrix
      #tmp <- tmp[grep("asv", tmp)]
      if (length(tmp_met) == 1) {
        tmp <- get(tmp_met)
        # make sure to have zeros in diag (TINA tends to produce this...)
        diag(tmp) <- 0
        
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
          pcoa_try <- try(ape::pcoa(tmp, correction = "lingoes"), silent = T)
          beta_matrices_DNA$PCoA_correction[cpt] <- TRUE
          if (class(pcoa) == "try-error") { 
            #pcoa <- ape::pcoa(sqrt(tmp), correction = "lingoes")
            pcoa <- ape::pcoa(sqrt(tmp))
            beta_matrices_DNA$PCoA_correction[cpt] <- "none, only sqrt(tmp)"
          }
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
        ## with too few samples, getting this error: Error in .check_tsne_params(nrow(X), dims = dims, perplexity = perplexity,  :    perplexity is too large for the number of samples 
        tsne <- Rtsne(tmp, is_distance = T, perplexity = floor((nrow(tmp) - 1) / 3), normalize = F, num_threads = CORES)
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
        df <- data.frame(met[,1:grep("normRich", colnames(met))], Distances = bet$distances) # tmp object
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
        
        ## Gradient x DNA (remove DNAxGrad classes with single sample, ie distance == 0 ), if not a value for each aDNA class, we don't paste.
        bet <- betadisper(as.dist(tmp), paste0(met$DNA,"_",met[,variable]), type = "centroid", add = T)
        bet_df <- data.frame(Distances = bet$distances, DNA = met$DNA) ## we will average per DNA state (but based only on DNAxGrad classes with multiple samples)
        bet_df <- subset(bet_df, bet_df$Distances != 0)
        bet_df <- aggregate(bet_df$Distances, by = list(bet_df$DNA), FUN = mean)
        if (length(bet_df$x) == 4) beta_matrices_DNAComm[fetch,grep("BetaDisp_modern", colnames(beta_matrices_DNA)):(grep("BetaDisp_modern", colnames(beta_matrices_DNA))+3)] <- bet_df$x
        beta_matrices_DNAComm[fetch,"BetaDisp_F"] <- anova(bet)$`F value`[1] # how does betadispersion vary (higher/lower) between DNAxComm (F-value)? 
        beta_matrices_DNAComm[fetch,"BetaDisp_p"] <- anova(bet)$`Pr(>F)`[1]  # are differences significant?
        # collect distances to centroid. 
        met_betadisp[,paste0(fetch, "_betadisp_DNAxGrad")] <- bet$distances
        ## R2 lm(distances to centroid ~ normRich) // How normalized richness variations explain betadisp? 
        df <- data.frame(met[,1:grep("normRich", colnames(met))], Distances = bet$distances) # tmp object
        df <- subset(df, df$Distances != 0) ## same again, we remove unique samples within DNAxGrad classes
        lmod <- lm(df$Distances ~ df$normRich)
        beta_matrices_DNAComm[fetch,"R2.Betadisp.Rich"] <- summary(lmod)$adj.r.squared
        beta_matrices_DNAComm[fetch,"Slope.Betadisp.Rich"] <- coef(lmod)[2]
        beta_matrices_DNAComm[fetch,"Pval.Betadisp.Rich"] <- anova(lmod)$`Pr(>F)`[1]
        lmod <- lm(df$Distances ~ df$Shannon)
        beta_matrices_DNAComm[fetch,"R2.Betadisp.Shan"] <- summary(lmod)$adj.r.squared
        beta_matrices_DNAComm[fetch,"Slope.Betadisp.Shan"] <- coef(lmod)[2]
        beta_matrices_DNAComm[fetch,"Pval.Betadisp.Shan"] <- anova(lmod)$`Pr(>F)`[1]
        ## correlation value (pearson)
        beta_matrices_DNAComm[fetch,"Corr.betadisp.grad.rich"] <- cor(df$Distances, df$normRich)
        
        ## adonis2 for F-stat
        ad <- adonis2(as.dist(tmp) ~ met$DNA, permutations = 999, parallel = CORES)
        beta_matrices_DNA[fetch,"Adonis_R"] <- ad$R2[1]
        beta_matrices_DNA[fetch,"Adonis_F"] <- ad$F[1]
        beta_matrices_DNA[fetch,"Adonis_p"] <- ad$`Pr(>F)`[1]
        
        ad <- adonis2(as.dist(tmp) ~ met[,variable], permutations = 999, parallel = CORES)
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
    path.exp.mat <- file.path(path.exp, paste0("community_distMat_scores"))
    if(!dir.exists(path.exp.mat)) dir.create(path.exp.mat)
    path.exp.mat <- paste0(path.exp.mat, "/")
    
    saveRDS(beta_matrices_DNA,     paste0(path.exp.mat, "community_", tab, "_distMat_DNA_scores_cond",dataset, "_run", run, ".rds"))
    saveRDS(beta_matrices_DNAComm, paste0(path.exp.mat, "community_", tab, "_distMat_commient_scores_cond",dataset, "_run", run, ".rds"))
    
    ######################################################################### //
    # 7. Plotting beta-diversity scores for each norm_beta-div combination ####

    # plot these scores
    # between-group variance/within-group variance (F-ratio)
    beta_scores <- cbind(as.data.frame(beta_matrices_DNA[,c(1,2)]),
                         `Variable separation (F-stat)` = beta_matrices_DNAComm[,"Adonis_F"],
                         `DNA states separation (F-stat)` = abs(beta_matrices_DNA[,"Adonis_F"]), ## some negative values? 
                         `Diff. Variable betadisp (F-stat)` = beta_matrices_DNAComm[,"BetaDisp_F"],
                         `Diff. DNA states betadisp (F-stat)` = beta_matrices_DNA[,"BetaDisp_F"],
                         `Variable signal to DNA noise ratio` = sqrt(beta_matrices_DNAComm[,"Adonis_F"] / abs(1 + beta_matrices_DNA[,"Adonis_F"])),
                         `Cumulated diff. betadispersion` = beta_matrices_DNAComm[,"BetaDisp_F"] + beta_matrices_DNA[,"BetaDisp_F"],
                         `Correlation betadisp grad-aDNA` = beta_matrices_DNAComm[,"Corr.betadisp.grad.rich"],
                         `Correlation betadisp DNA-aDNA` = beta_matrices_DNAComm[,"Corr.betadisp.DNA.rich"])
    #`Slope betadisp comm-richness` = abs(beta_matrices_DNAComm[,"Slope.Betadisp.Rich"]),
    #`Slope betadisp DNA-richness` = abs(beta_matrices_DNA[,"Slope.Betadisp.Rich"]))
    # High separation of gradient (within DNA states) and low separation due to DNA states only.
    beta_scores$`Ranking score` <- sqrt(beta_scores$`Variable signal to DNA noise ratio`)
    
    ## export and then plot
    saveRDS(beta_scores, paste0(path.exp, "02_rds_ranking_norm_beta_", tab, "_",dataset,"_run", run, ".rds"))
    
    if (tab == "init") {
      
      beta_scores_p <- beta_scores[,c(1,3)] ## for init we are only interested in the F-score.
      
      ## sort by ranking score
      beta_scores_p <- beta_scores_p[order(beta_scores_p$`Variable separation (F-stat)`, decreasing = T),] ## 
      df_dna <- reshape2::melt(beta_scores_p)
      
      ggplot(df_dna, aes(y = IDs, x = value, group = variable, fill = variable)) +
        geom_col(show.legend = FALSE) +
        scale_y_discrete(limits = df_dna$IDs[order(df_dna[df_dna$variable == "Variable separation (F-stat)","value"], decreasing = F)]) +
        facet_wrap(~ variable, scale = "free_x", ncol = 7) +
        scale_x_log10() + 
        scale_fill_brewer(palette="Set2") +
        xlab(element_blank()) + ylab(element_blank()) +
        theme_light()
      
      ggsave(paste0(path.exp, "02_ranking_norm_beta_", tab, "_", dataset, "_run", run, ".pdf"), width = 8, height = 14)
      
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
      
      ggsave(paste0(path.exp, "02_ranking_norm_beta_", tab, "_", dataset, "_run", run, ".pdf"), width = 17, height = 14)
      saveRDS(beta_scores, paste0(path.exp, "02_rds_ranking_norm_beta_", tab, "_",dataset,"_run", run, ".rds"))
    }
    
    # on the issue of negative F-values --> https://stat.ethz.ch/pipermail/r-sig-ecology/2010-August/001434.html
    
    ######################################################################### //
    # 8. Plotting beta-diversity and regression scores for each norm_beta-div_ordination combination ####
    
    ################# go through each methods ID and compute knn rmse and Pearson correlation, adonis F-stat, etc. 
    cpt <- 1 ## dummy counter
    
    for (ID in all_methods$IDs[!all_methods$IDs %in% beta_matrices_DNA_failed]) {  
      IDplus1 <- paste0("^",ID,1,"$")
      IDplus2 <- paste0("^",ID,2,"$")
      # we fecth until "normRich", i.e last column added to met dataframe
      tmp <- cbind(met[,1:grep("normRich", colnames(met))], met[,c(grep(IDplus1, colnames(met)),grep(IDplus2, colnames(met)))])
      ID_euc <- as.matrix(vegdist(tmp[,grep(ID, colnames(tmp))], method = "euc"))
      ############################################ //  ADONIS
      ## How well do we separate the gradient, regardless of DNA state (and betadispersion) ? --> We want it high
      ad <- adonis2(ID_euc ~ tmp[,variable], permutations = 999, parallel = CORES)
      if (tab == "init") init_comm_Fstat[ID,dataset] <- ad$F[1]; init_comm_R2[ID,dataset] <- ad$R2[1]
      if (tab == "adna") adna_comm_Fstat[ID,dataset] <- ad$F[1]; adna_comm_R2[ID,dataset] <- ad$R2[1]
      ## How well do we separate DNA states, regardless of gradient (and betadispersion) ? --> We want it low (but betadispersion is expected to increase)
      ad <- adonis2(ID_euc ~ tmp$DNA, permutations = 999, parallel = CORES)
      if (tab == "adna") adna_dna_Fstat[ID,dataset] <- ad$F[1]; adna_dna_R2[ID,dataset] <- ad$R2[1]
      
      if (tab == "adna") {
        ############################################ //  BETADISP
        ## How betadispersion vary between DNA "degradation" signal? --> we want it low, i.e. metrics that are less affected by variation in alpha diversity
        bet <- betadisper(as.dist(ID_euc), tmp$DNA, type = "centroid", add = T)
        adna_dna_betF[ID,dataset] <- anova(bet)$F[1]
        met_betadisp[,paste0(ID, "_betadisp_DNA")] <- bet$distances
        ## correlation values between betadisp and aDNA signal (normalized richness)
        df <- data.frame(met[,1:grep("normRich", colnames(met))], Distances = bet$distances) # tmp object
        corr_bet_DNAXrich[ID,dataset] <- cor(df$Distances, df$normRich)
        
        ## How betadispersion vary within the gradient as a function of increasing DNA "degradation" signal? --> we want it low, but is expected to increase with noise.
        # here again we discard dnaXgrad classes with single samples 
        tmp$DNAxGrad <- paste0(tmp$DNA, "_", tmp[,variable])
        so.single <- names(table(tmp$DNAxGrad)[table(tmp$DNAxGrad) > 1])
        tmp_bet <- subset(tmp, tmp$DNAxGrad %in% so.single) 
        ID_euc.tmp <- ID_euc[rownames(tmp_bet),rownames(tmp_bet)]
        ## For no apparent reason, got once: "Error in matrix(cent, nrow = 1, dimnames = list(as.character(levels(group)),: 
        ##   length of 'dimnames' [1] not equal to array extent"
        ## --> if happening, we skip
        bet <- try(betadisper(as.dist(ID_euc.tmp), tmp_bet$DNAxGrad, type = "centroid", add = T), silent = T)
        if (class(bet) != "try-error") {
          adna_dna_betF[ID,dataset] <- anova(bet)$F[1]
          tmp_bet[,paste0(ID, "_betadisp_DNAxGrad")] <- bet$distances
          ## correlation values between betadisp and aDNA signal (normalized richness)
          df <- data.frame(tmp_bet[,1:grep("normRich", colnames(tmp_bet))], Distances = bet$distances) # tmp object
          corr_bet_commXrich[ID,dataset] <- cor(df$Distances, df$normRich)
        }
      }
      ############################################ //  KNN + RF regressions  
      ### Overall consistency (gradient position inference regardless of DNA states) --> We want it high
      # KNN
      dat_ml <- data.frame(cbind(label = tmp[,variable], tmp[,grep(ID, colnames(tmp))]), stringsAsFactors = F)
      knnFit <- train(label ~ ., data = data.frame(dat_ml), method = "knn", trControl = ctrl_knn, tuneLength = 3)
      # RF 
      rfFit <- train(label ~ ., data = data.frame(dat_ml), method = "rf", trControl = ctrl_rf, tuneLength = 1)
      # KNN lm 
      cv.knn.lm <- data.frame(Reference = dat_ml$label, Prediction = predict(knnFit, dat_ml[,2:3]))
      # RF lm
      cv.rf.lm <- data.frame(Reference = dat_ml$label, Prediction = predict(rfFit, dat_ml[,2:3]))
      
      ## CV rmse + correlation
      if (tab == "init") {
        ## CV
        comm_KNNinitACC[ID,dataset] <- knnFit$results[rownames(knnFit$bestTune),"Accuracy"]
        comm_RFinitACC[ID,dataset] <- rfFit$results[rownames(rfFit$bestTune),"Accuracy"]
        ## linear model passing through the origin, and collecting adj.R2
        # knn
        lm.mod <- summary(lm(cv.knn.lm$Prediction ~ 0 + cv.knn.lm$Reference))
        comm_KNNinitR2[ID,dataset] <- lm.mod$adj.r.squared
        # rf
        lm.mod <- summary(lm(cv.rf.lm$Prediction ~ 0 + cv.rf.lm$Reference))
        comm_RFinitR2[ID,dataset] <- lm.mod$adj.r.squared
      }
      if (tab == "adna") {
        comm_KNNadnaACC[ID,dataset] <- knnFit$results[rownames(knnFit$bestTune),"Accuracy"]
        comm_RFadnaACC[ID,dataset] <- rfFit$results[rownames(rfFit$bestTune),"Accuracy"]
        # ## linear model passing through the origin, and collecting adj.R2
        # # knn
        # lm.mod <- summary(lm(cv.knn.lm$Prediction ~ 0 + cv.knn.lm$Reference))
        # comm_KNNadnaR2[ID,dataset] <- lm.mod$adj.r.squared
        # # rf
        # lm.mod <- summary(lm(cv.rf.lm$Prediction ~ 0 + cv.rf.lm$Reference))
        # comm_RFadnaR2[ID,dataset] <- lm.mod$adj.r.squared

        ## then predictions on adna based on modern:
        # ### KNN based Accuracy of ancient DNA samples based on modern samples --> We want it low
        # dat_knn_train <- data.frame(cbind(label = tmp[tmp$DNA == "modern", get(variable)], tmp[tmp$DNA == "modern",grep(ID, colnames(tmp))]), stringsAsFactors = F)
        # dat_knn_test  <- data.frame(cbind(label = tmp[tmp$DNA != "modern", get(variable)], tmp[tmp$DNA != "modern",grep(ID, colnames(tmp))], DNA = tmp[tmp$DNA != "modern", "DNA"]), stringsAsFactors = F)
        # ### dat_knn_test$label <- factor(dat_knn_test$label) // we don't want it as factor here.
        # knnFit <- train(label ~ ., data = data.frame(dat_knn_train), method = "knn", trControl = ctrl_knn, tuneLength = 3)
        # dat_knn_test$Predicted <- predict(knnFit, dat_knn_test)
        # ## RMSE on all ancient DNA effect sizes
        # RMSE <- sqrt(mean((dat_knn_test$Predicted - dat_knn_test$label)^2))
        # comm_KNNpreds[ID,dataset] <- RMSE
        # ### on Ancient 1 only
        # RMSE <- sqrt(mean((dat_knn_test[dat_knn_test$DNA == "ancient 1", "Predicted"] - dat_knn_test[dat_knn_test$DNA == "ancient 1", "label"])^2))
        # comm_KNNpreds_a1[ID,dataset] <- RMSE
        # ### on Ancient 2 only
        # RMSE <- sqrt(mean((dat_knn_test[dat_knn_test$DNA == "ancient 2", "Predicted"] - dat_knn_test[dat_knn_test$DNA == "ancient 2", "label"])^2))
        # comm_KNNpreds_a2[ID,dataset] <- RMSE
        # ### on Ancient 3 only
        # RMSE <- sqrt(mean((dat_knn_test[dat_knn_test$DNA == "ancient 3", "Predicted"] - dat_knn_test[dat_knn_test$DNA == "ancient 3", "label"])^2))
        # comm_KNNpreds_a3[ID,dataset] <- RMSE
        # #################### //
        # ## Correlation between reference and predictions --> We want it high
        # COR <- cor(dat_knn_test$Predicted, dat_knn_test$label, method = "pearson")
        # #lm.mod <- summary(lm(dat_knn_test$Predicted ~ dat_knn_test$label - 1))
        # comm_KNNpearson[ID,dataset] <- COR
        # ### on Ancient 1 only
        # COR <- cor(dat_knn_test[dat_knn_test$DNA == "ancient 1", "Predicted"], dat_knn_test[dat_knn_test$DNA == "ancient 1", "label"], method = "pearson")
        # #lm.mod <- summary(lm(dat_knn_test[dat_knn_test$DNA == "ancient 1", "Predicted"] ~ 0 + dat_knn_test[dat_knn_test$DNA == "ancient 1", "label"]))
        # comm_KNNpearson_a1[ID,dataset] <- COR
        # ### on Ancient 2 only
        # COR <- cor(dat_knn_test[dat_knn_test$DNA == "ancient 2", "Predicted"], dat_knn_test[dat_knn_test$DNA == "ancient 2", "label"], method = "pearson")
        # #lm.mod <- summary(lm(dat_knn_test[dat_knn_test$DNA == "ancient 2", "Predicted"] ~ 0 + dat_knn_test[dat_knn_test$DNA == "ancient 2", "label"]))
        # comm_KNNpearson_a2[ID,dataset] <- COR
        # ### on Ancient 3 only
        # COR <- cor(dat_knn_test[dat_knn_test$DNA == "ancient 3", "Predicted"], dat_knn_test[dat_knn_test$DNA == "ancient 3", "label"], method = "pearson")
        # #lm.mod <- summary(lm(dat_knn_test[dat_knn_test$DNA == "ancient 3", "Predicted"] ~ 0 + dat_knn_test[dat_knn_test$DNA == "ancient 3", "label"]))
        # comm_KNNpearson_a3[ID,dataset] <- COR
        # #################### //
        # 
        # ### RF based RMSE of ancient DNA samples based on modern samples --> We want it low
        # dat_rf_train <- data.frame(cbind(label = tmp[tmp$DNA == "modern", get(variable)], tmp[tmp$DNA == "modern",grep(ID, colnames(tmp))]), stringsAsFactors = F)
        # dat_rf_test  <- data.frame(cbind(label = tmp[tmp$DNA != "modern", get(variable)], tmp[tmp$DNA != "modern",grep(ID, colnames(tmp))], DNA = tmp[tmp$DNA != "modern", "DNA"]), stringsAsFactors = F)
        # ### dat_rf_test$label <- factor(dat_rf_test$label) // we don't want it as factor here.
        # rfFit <- train(label ~ ., data = data.frame(dat_rf_train), method = "rf", trControl = ctrl_rf, tuneLength = 1)
        # dat_rf_test$Predicted <- predict(rfFit, dat_rf_test)
        # ## RMSE on all ancient DNA effect sizes
        # RMSE <- sqrt(mean((dat_rf_test$Predicted - dat_rf_test$label)^2))
        # comm_RFpreds[ID,dataset] <- RMSE
        # ### on Ancient 1 only
        # RMSE <- sqrt(mean((dat_rf_test[dat_rf_test$DNA == "ancient 1", "Predicted"] - dat_rf_test[dat_rf_test$DNA == "ancient 1", "label"])^2))
        # comm_RFpreds_a1[ID,dataset] <- RMSE
        # ### on Ancient 2 only
        # RMSE <- sqrt(mean((dat_rf_test[dat_rf_test$DNA == "ancient 2", "Predicted"] - dat_rf_test[dat_rf_test$DNA == "ancient 2", "label"])^2))
        # comm_RFpreds_a2[ID,dataset] <- RMSE
        # ### on Ancient 3 only
        # RMSE <- sqrt(mean((dat_rf_test[dat_rf_test$DNA == "ancient 3", "Predicted"] - dat_rf_test[dat_rf_test$DNA == "ancient 3", "label"])^2))
        # comm_RFpreds_a3[ID,dataset] <- RMSE
        # #################### //
        # ## Correlation between reference and predictions --> We want it high
        # COR <- cor(dat_rf_test$Predicted, dat_rf_test$label, method = "pearson")
        # #lm.mod <- summary(lm(dat_rf_test$Predicted ~ dat_rf_test$label - 1))
        # comm_RFpearson[ID,dataset] <- COR
        # ### on Ancient 1 only
        # COR <- cor(dat_rf_test[dat_rf_test$DNA == "ancient 1", "Predicted"], dat_rf_test[dat_rf_test$DNA == "ancient 1", "label"], method = "pearson")
        # #lm.mod <- summary(lm(dat_rf_test[dat_rf_test$DNA == "ancient 1", "Predicted"] ~ 0 + dat_rf_test[dat_rf_test$DNA == "ancient 1", "label"]))
        # comm_RFpearson_a1[ID,dataset] <- COR
        # ### on Ancient 2 only
        # COR <- cor(dat_rf_test[dat_rf_test$DNA == "ancient 2", "Predicted"], dat_rf_test[dat_rf_test$DNA == "ancient 2", "label"], method = "pearson")
        # #lm.mod <- summary(lm(dat_rf_test[dat_rf_test$DNA == "ancient 2", "Predicted"] ~ 0 + dat_rf_test[dat_rf_test$DNA == "ancient 2", "label"]))
        # comm_RFpearson_a2[ID,dataset] <- COR
        # ### on Ancient 3 only
        # COR <- cor(dat_rf_test[dat_rf_test$DNA == "ancient 3", "Predicted"], dat_rf_test[dat_rf_test$DNA == "ancient 3", "label"], method = "pearson")
        # #lm.mod <- summary(lm(dat_rf_test[dat_rf_test$DNA == "ancient 3", "Predicted"] ~ 0 + dat_rf_test[dat_rf_test$DNA == "ancient 3", "label"]))
        # comm_RFpearson_a3[ID,dataset] <- COR
        # #################### //
        
        ### KNN classification of ancient DNA samples based on modern samples --> We want it high
        dat_knn_train <- data.frame(cbind(label = tmp[tmp$DNA == "modern", variable], tmp[tmp$DNA == "modern",grep(ID, colnames(tmp))]), stringsAsFactors = F)
        dat_knn_test  <- data.frame(cbind(label = tmp[tmp$DNA != "modern", variable], tmp[tmp$DNA != "modern",grep(ID, colnames(tmp))], DNA = tmp[tmp$DNA != "modern", "DNA"]), stringsAsFactors = F)
        dat_knn_test$label <- factor(dat_knn_test$label)
        knnFit <- train(label ~ ., data = data.frame(dat_knn_train), method = "knn", trControl = ctrl_knn, tuneLength = 3)
        dat_knn_test$Predicted <- predict(knnFit, dat_knn_test)
        mat <- caret::confusionMatrix(data = dat_knn_test$Predicted, reference = dat_knn_test$label, mode = "everything")
        comm_KNNpreds[ID,dataset] <- mat$overall[1]
        ### on Ancient 1 only
        mat <- caret::confusionMatrix(data = dat_knn_test[dat_knn_test$DNA == "ancient 1", "Predicted"], reference = dat_knn_test[dat_knn_test$DNA == "ancient 1", "label"], mode = "everything")
        comm_KNNpreds_a1[ID,dataset] <- mat$overall[1]
        ### on Ancient 2 only
        mat <- caret::confusionMatrix(data = dat_knn_test[dat_knn_test$DNA == "ancient 2", "Predicted"], reference = dat_knn_test[dat_knn_test$DNA == "ancient 2", "label"], mode = "everything")
        comm_KNNpreds_a2[ID,dataset] <- mat$overall[1]
        ### on Ancient 3 only
        mat <- caret::confusionMatrix(data = dat_knn_test[dat_knn_test$DNA == "ancient 3", "Predicted"], reference = dat_knn_test[dat_knn_test$DNA == "ancient 3", "label"], mode = "everything")
        comm_KNNpreds_a3[ID,dataset] <- mat$overall[1]
        #################### 
        ### RF classification of ancient DNA samples based on modern samples --> We want it high
        dat_rf_train <- data.frame(cbind(label = tmp[tmp$DNA == "modern", variable], tmp[tmp$DNA == "modern",grep(ID, colnames(tmp))]), stringsAsFactors = F)
        dat_rf_test  <- data.frame(cbind(label = tmp[tmp$DNA != "modern", variable], tmp[tmp$DNA != "modern",grep(ID, colnames(tmp))], DNA = tmp[tmp$DNA != "modern", "DNA"]), stringsAsFactors = F)
        dat_rf_test$label <- factor(dat_rf_test$label)
        rfFit <- train(label ~ ., data = dat_rf_train, method = "rf", trControl = ctrl_rf, tuneLength = 1)
        dat_rf_test$Predicted <- predict(rfFit, dat_rf_test)
        mat <- caret::confusionMatrix(data = dat_rf_test$Predicted, reference = dat_rf_test$label, mode = "everything")
        comm_RFpreds[ID,dataset] <- mat$overall[1]
        ### on Ancient 1 only
        mat <- caret::confusionMatrix(data = dat_rf_test[dat_rf_test$DNA == "ancient 1", "Predicted"], reference = dat_rf_test[dat_rf_test$DNA == "ancient 1", "label"], mode = "everything")
        comm_RFpreds_a1[ID,dataset] <- mat$overall[1]
        ### on Ancient 2 only
        mat <- caret::confusionMatrix(data = dat_rf_test[dat_rf_test$DNA == "ancient 2", "Predicted"], reference = dat_rf_test[dat_rf_test$DNA == "ancient 2", "label"], mode = "everything")
        comm_RFpreds_a2[ID,dataset] <- mat$overall[1]
        ### on Ancient 3 only
        mat <- caret::confusionMatrix(data = dat_rf_test[dat_rf_test$DNA == "ancient 3", "Predicted"], reference = dat_rf_test[dat_rf_test$DNA == "ancient 3", "label"], mode = "everything")
        comm_RFpreds_a3[ID,dataset] <- mat$overall[1]
        
      }
      
      ##
      message(paste0(cpt, "/", length(all_methods$IDs), ": ", ID))
      cpt <- cpt + 1
    }
    ## save the incremented metrics after each run
    # permanova
    saveRDS(init_comm_Fstat, paste0("community_init_comm_Fstat.rds"))
    saveRDS(adna_comm_Fstat, paste0("community_adna_comm_Fstat.rds"))
    saveRDS(init_comm_R2, paste0("community_init_comm_R2.rds"))
    saveRDS(adna_comm_R2, paste0("community_adna_comm_R2.rds"))
    #
    saveRDS(adna_dna_Fstat, paste0("community_adna_dna_Fstat.rds"))
    saveRDS(adna_dna_R2,    paste0("community_adna_dna_R2.rds"))
    
    # betadisper (aDNA only)
    saveRDS(adna_dna_betF, paste0("community_adna_dna_betF.rds"))
    saveRDS(corr_bet_commXrich, paste0("community_adna_corr_bet_commXrich.rds"))
    saveRDS(adna_dnaXcomm_betF, paste0("community_adna_dnaXcomm_betF.rds"))
    
    # KNN crosss validation scores
    saveRDS(comm_KNNinitACC, paste0("community_comm_KNNinitACC.rds"))
    saveRDS(comm_KNNadnaACC, paste0("community_comm_KNNadnaACC.rds"))
    saveRDS(comm_KNNinitR2, paste0("community_comm_KNNinitR2.rds"))
    saveRDS(comm_KNNadnaR2, paste0("community_comm_KNNadnaR2.rds"))
    ## KNN transfer rmse
    saveRDS(comm_KNNpreds, paste0("community_comm_KNNpreds.rds"))
    saveRDS(comm_KNNpreds_a1, paste0("community_comm_KNNpreds_a1.rds"))
    saveRDS(comm_KNNpreds_a2, paste0("community_comm_KNNpreds_a2.rds"))
    saveRDS(comm_KNNpreds_a3, paste0("community_comm_KNNpreds_a3.rds"))
    ## KNN transfer R2
    saveRDS(comm_KNNpearson, paste0("community_comm_KNNpreds.rds"))
    saveRDS(comm_KNNpearson_a1, paste0("community_comm_KNNpreds_a1.rds"))
    saveRDS(comm_KNNpearson_a2, paste0("community_comm_KNNpreds_a2.rds"))
    saveRDS(comm_KNNpearson_a3, paste0("community_comm_KNNpreds_a3.rds"))
    
    # RF crosss validation scores
    saveRDS(comm_RFinitACC, paste0("community_comm_RFinitACC.rds"))
    saveRDS(comm_RFadnaACC, paste0("community_comm_RFadnaACC.rds"))
    saveRDS(comm_RFinitR2, paste0("community_comm_RFinitR2.rds"))
    saveRDS(comm_RFadnaR2, paste0("community_comm_RFadnaR2.rds"))
    ## RF transfer rmse
    saveRDS(comm_RFpreds, paste0("community_comm_RFpreds.rds"))
    saveRDS(comm_RFpreds_a1, paste0("community_comm_RFpreds_a1.rds"))
    saveRDS(comm_RFpreds_a2, paste0("community_comm_RFpreds_a2.rds"))
    saveRDS(comm_RFpreds_a3, paste0("community_comm_RFpreds_a3.rds"))
    ## RF transfer R2
    saveRDS(comm_RFpearson, paste0("community_comm_RFpreds.rds"))
    saveRDS(comm_RFpearson_a1, paste0("community_comm_RFpreds_a1.rds"))
    saveRDS(comm_RFpearson_a2, paste0("community_comm_RFpreds_a2.rds"))
    saveRDS(comm_RFpearson_a3, paste0("community_comm_RFpreds_a3.rds"))
    
    
    # limited plot for init
    if (tab == "init") {
      all_scores <- cbind(all_methods[,1:4], 
                          `Variable separation (F-stat)` = init_comm_Fstat[,dataset],
                          `KNN cv accuracy`        = comm_KNNinitACC[,dataset],
                          #`KNN cv pearson cor` = comm_KNNinitR2[,dataset],
                          `RF cv accuracy`        = comm_RFinitACC[,dataset])
                          #`RF cv pearson cor` = comm_RFinitR2[,dataset])
      
      all_scores <- all_scores[order(all_scores$`KNN cv accuracy`, decreasing = T),]
      ## 100 best 
      df <- all_scores[c(1:100),]
      df <- reshape2::melt(df)
      
      ggplot(df, aes(y = IDs, x = value, group = variable, fill = variable)) + 
        geom_col(show.legend = FALSE) + 
        scale_y_discrete(limits = df$IDs[order(df[df$variable == "KNN cv accuracy","value"], decreasing = F)]) + 
        facet_wrap(~ variable, scale = "free_x", ncol = 5) + 
        scale_fill_brewer(palette="Set2") + 
        xlab(element_blank()) + ylab(element_blank()) +
        theme_light()
      
      ggsave(paste0(path.exp, "03_ranking_norm_beta_ord_", tab, "_", dataset, "_run", run, ".pdf"), width = 11, height = 12)
    }
    # more for aDNA
    if (tab == "adna") {
      all_scores <- cbind(all_methods[,1:4], 
                          `Variable separation (F-stat)` = adna_comm_Fstat[,dataset],
                          `DNA states separation (F-stat)` = adna_dna_Fstat[,dataset],
                          `Diff. DNA states betadisp (F-stat)` = adna_dna_betF[,dataset],
                          `Diff. variable betadisp (F-stat)` = adna_dnaXcomm_betF[,dataset],
                          `Variable signal to DNA noise ratio` = sqrt(adna_comm_Fstat[,dataset] / (1 + adna_dna_Fstat[,dataset])),
                          `Cumulated diff. betadispersion` = adna_dnaXcomm_betF[,dataset] + adna_dna_betF[,dataset],
                          `Correlation betadisp grad-aDNA` = corr_bet_commXrich[,dataset],
                          `KNN cv accuracy` = comm_KNNadnaACC[,dataset],
                          #`KNN cv pearson cor` = comm_KNNadnaR2[,dataset],
                          `KNN transfer accuracy` = comm_KNNpreds[,dataset],
                          `RF cv accuracy` = comm_RFadnaACC[,dataset],
                          #`RF cv pearson cor` = comm_RFadnaR2[,dataset],
                          `RF transfer accuracy` = comm_RFpreds[,dataset])
      
      all_scores <- all_scores[,!colnames(all_scores) %in% c("Diff. DNA states betadisp (F-stat)", "Diff. variable betadisp (F-stat)")] ##export but no plotting Diff in betadisp
      
      all_scores <- all_scores[order(all_scores$`KNN transfer accuracy`, decreasing = F),]
      
      df <- all_scores[c(1:100),]
      df <- reshape2::melt(df)
      
      ggplot(df, aes(y = IDs, x = value, group = variable, fill = variable)) + 
        geom_col(show.legend = FALSE) + 
        scale_y_discrete(limits = df$IDs[order(df[df$variable == "KNN transfer accuracy","value"], decreasing = F)]) + 
        facet_wrap(~ variable, scale = "free_x", ncol = 11) + 
        scale_fill_brewer(palette="Paired") + 
        xlab(element_blank()) + ylab(element_blank()) +
        theme_light()
      
      ggsave(paste0(path.exp, "03_ranking_norm_beta_ord_", tab, "_", dataset, "_run", run, ".pdf"), width = 22.5, height = 12)
    }
    
    ## save the metadata and asv objects
    saveRDS(met, paste0(path.exp, "met_", tab, "_", dataset, "_run", run, ".rds"))
    saveRDS(asv, paste0(path.exp, "asv_", tab, "_", dataset, "_run", run, ".rds"))
    
    ######################################################################### //
    # 9. Closer look at 10 best + 10 worst method combination ####
    
    if (tab == "adna") {
      # get the right objects
      met <- readRDS(paste0(path.exp, "met_", tab, "_", dataset, "_run", run, ".rds"))
      met_init <- readRDS(paste0(path.exp, "met_init_", dataset, "_run", run, ".rds"))
      
      df <- all_scores[c(1:10,(nrow(all_scores)-9):nrow(all_scores)),]
      df <- df[order(df$`KNN transfer accuracy`, decreasing = F),]
      df$best_worst <- c(rep("Best", 10), rep("Worst",10))
      
      focus <- df$IDs
      
      ## if popular combinations not picked (i.e. prop_Bray_NMDS, or clr_Euc_PCoA), add them !
      if (!"prop_Bray_NMDS" %in% focus) focus <- c("prop_Bray_NMDS", focus)
      if (!"clr_Euc_PCoA" %in% focus)   focus <- c("clr_Euc_PCoA", focus)
      
      cpt <- 1
      for (ID in focus) {
        ## ordination
        IDplus1 <- paste0("^",ID,1,"$")
        IDplus2 <- paste0("^",ID,2,"$")
        tmp <- cbind(met[,1:grep("normRich", colnames(met))], met[,c(grep(IDplus1, colnames(met)),grep(IDplus2, colnames(met)))])
        tmp_init <- cbind(met_init[,1:grep("normRich", colnames(met))], met_init[,c(grep(IDplus1, colnames(met)),grep(IDplus2, colnames(met)))]) ## ordination from initial condition
        ax1 <- paste0(ID,1)
        ax2 <- paste0(ID,2)
        ## betadisper
        tmp_bet <- cbind(met_betadisp[,1:grep("normRich", colnames(met))], met_betadisp[,c(grep(ID, colnames(met_betadisp)), grep(ID, colnames(met_betadisp)))])
        ax1dna <- colnames(tmp_bet)[grep(ID, colnames(tmp_bet))][1]
        ax2com <- colnames(tmp_bet)[grep(ID, colnames(tmp_bet))][2]
        # # get only the position on the variable where multiple samples are there
        # xx <- as.numeric(names(table(tmp_bet[,variable])[table(tmp_bet[,variable]) >1]))
        # tmp_bet <- tmp_bet[tmp_bet[,variable] %in% xx,]
        # p_bet <- ggplot(tmp_bet, aes(x = normRich, y = get(ax1dna))) +
        #   stat_smooth(method = "lm") + geom_point(aes(color = DNA)) +
        #   labs(y = "Distance to centroid (DNA)", x = "Normalized ASV richness") +
        #   scale_x_reverse() + stat_correlation(mapping = use_label(c("R", "R2","P"))) +
        #   theme_light() + theme(legend.position = "none")
        p_bet <- ggplot(tmp_bet, aes(x = normRich, y = get(ax2com))) + 
          geom_point(aes(color = DNA)) + stat_smooth(method = "lm") + labs(y = "Distance to centroid\n(comm. x DNA)", x = "Normalized ASV richness") + 
          scale_x_reverse() + stat_correlation(mapping = use_label(c("R2","P"))) + # "R" for some reason sometimes: ! Problem while converting geom to grob.
          theme_light() + theme(legend.position = "none")
        
        ## Ordinate both initial conditions and after aDNA simulations

        ## ordination NMDS
        if (length(grep("NMDS", ID))>0) {
          p_ord <- ggplot(tmp, aes(x = get(ax1), y = get(ax2), color = DNA, shape = get(variable))) + 
            geom_point(size = 2) + 
            #scale_shape_manual(values = c(`comm A` = 21, `comm B` = 22, `comm C` = 23, `comm D` = 24, `comm E` = 25)) +  
            annotate("text", label = paste0("stress: ", get(paste0("MDS_Stress_adna_", gsub("_NMDS", "", ID)))), x = -Inf + 1, y = Inf - 1, hjust = 0, vjust = 1) + 
            theme_light() + 
            labs(fill="DNA", shape="Comm.", title = "ancient DNA") +
            xlab(print(ax1)) + ylab(print(ax2)) + 
            guides(shape = guide_legend(override.aes=list(color = "black", size=3)))
          ## 
          p_ord_init <- ggplot(tmp_init, aes(x = get(ax1), y = get(ax2), shape = get(variable))) + 
            geom_point(color = scales::hue_pal()(1), size = 2) + 
            #scale_shape_manual(values = c(`comm A` = 21, `comm B` = 22, `comm C` = 23, `comm D` = 24, `comm E` = 25)) +  
            annotate("text", label = paste0("stress: ", get(paste0("MDS_Stress_init_", gsub("_NMDS", "", ID)))), x = -Inf + 1, y = Inf - 1, hjust = 0, vjust = 1) + 
            theme_light() + 
            labs(fill="DNA", shape="Comm.", title = "modern communities") +
            xlab(print(ax1)) + ylab(print(ax2)) + 
            guides(shape = guide_legend(override.aes=list(color = "black", size=3)))
          ## 
        } else if (length(grep("PCoA", ID))>0) {
          ## PCoA 
          p_ord <- ggplot(tmp, aes(x = get(ax1), y = get(ax2), color = DNA, shape = get(variable))) + 
            geom_point(size = 2) + 
            #scale_shape_manual(values = c(`comm A` = 21, `comm B` = 22, `comm C` = 23, `comm D` = 24, `comm E` = 25)) +  
            #scale_fill_brewer(palette = "Paired2") +
            xlab(paste0(ID, "1: ", get(paste0("PCOA_var_axis_adna_", gsub("_PCoA", "", ID)))[1], "%")) +
            ylab(paste0(ID, "2: ", get(paste0("PCOA_var_axis_adna_", gsub("_PCoA", "", ID)))[2], "%")) +
            theme_light() + 
            labs(fill="DNA", shape="Comm.", title = "ancient DNA")+ 
            guides(shape = guide_legend(override.aes=list(color = "black", size=3)))
          ## 
          
          ##
          p_ord_init <- ggplot(tmp_init, aes(x = get(ax1), y = get(ax2), shape = get(variable))) + 
            geom_point(color = scales::hue_pal()(1), size = 2) + 
            #scale_shape_manual(values = c(`comm A` = 21, `comm B` = 22, `comm C` = 23, `comm D` = 24, `comm E` = 25)) +  
            #scale_fill_brewer(palette = "Paired2") +
            xlab(paste0(ID, "1: ", get(paste0("PCOA_var_axis_init_", gsub("_PCoA", "", ID)))[1], "%")) +
            ylab(paste0(ID, "2: ", get(paste0("PCOA_var_axis_init_", gsub("_PCoA", "", ID)))[2], "%")) +
            theme_light() + 
            labs(fill="DNA", shape="Comm.", title = "modern communities") + 
            guides(shape = guide_legend(override.aes=list(color = "black", size=3)))
          ## 
        } else {
          p_ord <- ggplot(tmp, aes(x = get(ax1), y = get(ax2), color = DNA, shape = get(variable))) + 
            geom_point(size = 2) + 
            #scale_shape_manual(values = c(`comm A` = 21, `comm B` = 22, `comm C` = 23, `comm D` = 24, `comm E` = 25)) +  
            #scale_fill_brewer(palette = "Paired2") +
            xlab(print(ax1)) + ylab(print(ax2)) +
            theme_light() + 
            labs(fill="DNA", shape="Comm.", title = "ancient DNA") + 
            guides(shape = guide_legend(override.aes=list(color = "black", size=3)))
          ## 
          p_ord_init <- ggplot(tmp_init, aes(x = get(ax1), y = get(ax2), shape = get(variable))) + 
            geom_point(size = 2) + 
            #scale_shape_manual(values = c(`comm A` = 21, `comm B` = 22, `comm C` = 23, `comm D` = 24, `comm E` = 25)) +  
            #scale_fill_brewer(palette = "Paired2") +
            xlab(print(ax1)) + ylab(print(ax2)) +
            theme_light() + 
            labs(fill="DNA", shape="Comm.", title = "modern communities") + 
            guides(shape = guide_legend(override.aes=list(color = "black", size=3)))
          ## 
        }
        
        
        ## distances within/between clusters
        met_dist_dist <- vegdist(tmp[,c(ax1, ax1)], method = "euc")
        #alld <- harrietr::melt_dist(as.matrix(met_dist_dist))
        alld <- data.frame(broom::tidy(met_dist_dist))
        p_dist_list <- list()
        vars <- c(print(variable), "DNA") ## "gradient" does not work here ;) but keep the loop as is.
        for (i in 1:length(vars)) {
          var <- vars[i]
          pairs <- data.frame(s1 = tmp[as.character(alld[,1]),var], 
                              s2 = tmp[as.character(alld[,2]),var], stringsAsFactors = F)
          intra <- which(pairs$s1 == pairs$s2)
          inter <- which(pairs$s1 != pairs$s2)
          titl <- c(paste0("Communities F-stat: ", round(adna_comm_Fstat[ID,dataset], 2)),
                    paste0("DNA states F-stat: ", round(adna_dna_Fstat[ID,dataset], 2)))[i]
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
        
        
        ### KNN classification scores from ordination // Training on modern to predict on ancient.
        dat_knn <- data.frame(cbind(label = tmp[,variable], DNA = tmp$DNA, tmp[,grep(ID, colnames(tmp))]), stringsAsFactors = F)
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
        
        plot_roc_df$`ROC curves` <- factor(plot_roc_df$`ROC curves`, unique(plot_roc_df$`ROC curves`))
        
        p_roc <- ggplot(plot_roc_df, aes(x = 1-Specificity, y=Sensitivity)) +
          geom_path(aes(color = `ROC curves`), size=plot_roc_df$size) + scale_color_brewer(palette = "Paired") + 
          geom_segment(aes(x = 0, y = 0, xend = 1, yend = 1), colour='grey', linetype = 'dashed') + 
          #guides(color = guide_legend(override.aes=list(size=c(rep(.3,5), 1,1)))) + 
          annotate("text", label = "AUC values", x = 0.65, y = seq(0, .5, length.out=8)[3], hjust = 0, vjust = 0, size = 3) + 
          #annotate("text", label = paste0("Comm A: ", round(roc_test$AUC$knn$`comm A`,3)), x = 0.65, y = seq(0, .5, length.out=8)[7], hjust = 0, vjust = 0, size = 2.5) + 
          #annotate("text", label = paste0("Comm B: ", round(roc_test$AUC$knn$`comm B`,3)), x = 0.65, y = seq(0, .5, length.out=8)[6], hjust = 0, vjust = 0, size = 2.5) + 
          #annotate("text", label = paste0("Comm C: ", round(roc_test$AUC$knn$`comm C`,3)), x = 0.65, y = seq(0, .5, length.out=8)[5], hjust = 0, vjust = 0, size = 2.5) + 
          #annotate("text", label = paste0("Comm D: ", round(roc_test$AUC$knn$`comm D`,3)), x = 0.65, y = seq(0, .5, length.out=8)[4], hjust = 0, vjust = 0, size = 2.5) + 
          #annotate("text", label = paste0("Comm E: ", round(roc_test$AUC$knn$`comm E`,3)), x = 0.65, y = seq(0, .5, length.out=8)[3], hjust = 0, vjust = 0, size = 2.5) + 
          annotate("text", label = paste0("Macro-avg: ", round(roc_test$AUC$knn$macro,3)), x = 0.65, y = seq(0, .5, length.out=8)[2], hjust = 0, vjust = 0, size = 2.5) + 
          annotate("text", label = paste0("Micro-avg: ", round(roc_test$AUC$knn$micro,3)), x = 0.65, y = seq(0, .5, length.out=8)[1], hjust = 0, vjust = 0, size = 2.5) + 
          xlab("False positive rate") + ylab("True positive rate") + 
          theme_light()
        
        
        (p_ord_init / p_ord | p_bet / p_dist_list[[1]] / p_dist_list[[2]] / p_class / p_roc) + plot_layout(guides = "collect", widths = c(1,.6)) + plot_annotation(tag_levels = "A")
        ggsave(paste0(path.exp, "04_summary_plot_", tab, "_", dataset, "_run", run, "_",cpt,"_",ID, ".pdf"), width = 10, height = 10)
        cpt <- cpt + 1
        
      }
    }  
    ######################################################################### //
    # 10. CV for initial conditions + aDNA // then transfer accuracy (aDNA only) based on normalized asv tables, RF ####
    
    cpt <- 1
    for (norm in norms) {
      if (tab == "init") {
        ## CV on ASV matrices for initial conditions scores
        if (norm != "raw") dat_cv <- data.frame(get(paste0("asv_init_", dataset, "run",run, norm)))
        if (norm == "raw") dat_cv <- data.frame(asv_init)
        ncls <- ncol(dat_cv)
        dat_cv$label <- met[,variable]
        ## RF
        grid_rf <- expand.grid(mtry= c(floor(ncls / 12), floor(ncls / 6), floor(ncls / 3), floor(ncls / 2) ))
        rfFit <- train(label ~ ., data = dat_cv, method = "rf", trControl = ctrl_rf, tuneGrid = grid_rf)
        ## collecting CV accuracy
        accuracy_rf_cv_init[norm,dataset] <- rfFit$results[rownames(rfFit$bestTune),"Accuracy"]
        ## KNN
        knnFit <- train(label ~ ., data = dat_cv, method = "knn", trControl = ctrl_knn, tuneLength = 3)
        ## collecting CV accuracy
        accuracy_knn_cv_init[norm,dataset] <- rfFit$results[rownames(knnFit$bestTune),"Accuracy"]
        
        message(paste0(tab, ": ", cpt, "/", length(norms), " - ", norm))
        cpt <- cpt + 1
      } else { ## tab == "adna
        if (norm != "raw") dat_ml <- data.frame(get(paste0("asv_adna_", dataset, "run",run, norm)))
        if (norm == "raw") dat_ml <- data.frame(asv_adna)
        dat_counts <- dat_ml ## just counts
        dat_ml$label <- met[,variable] ## adding the labels
        dat_ml$DNA <- met$DNA
        dat_cv <- dat_ml[,1:(ncol(dat_ml)-1)]
        ### RF Cross validation first
        grid_rf <- expand.grid(mtry= c(floor(ncol(dat_counts) / 12), floor(ncol(dat_counts) / 6), floor(ncol(dat_counts) / 3), floor(ncol(dat_counts) / 2) ))
        rfFit <- train(label ~ ., data = dat_cv, method = "rf", trControl = ctrl_rf, tuneGrid = grid_rf)
        ## collecting CV accuracy
        accuracy_rf_cv_adna[norm,dataset] <- rfFit$results[rownames(rfFit$bestTune),"Accuracy"]
        ## KNN cross validation
        knnFit <- train(label ~ ., data = dat_cv, method = "knn", trControl = ctrl_knn, tuneLength = 3)
        ## collecting CV accuracy
        accuracy_knn_cv_adna[norm,dataset] <- rfFit$results[rownames(knnFit$bestTune),"Accuracy"]
        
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
        dat_acc$label <- factor(dat_acc$label, unique(met[,variable]))
        dat_acc$Predictions <- factor(dat_acc$Predictions, unique(met[,variable]))
        ## accuracy on all aDNA samples
        mat <- caret::confusionMatrix(data = dat_acc$Predictions, reference = dat_acc$label, mode = "everything")
        accuracy_rf_asv[norm,dataset] <- mat$overall[1]
        ## accuracy on Ancient 1 samples
        mat <- caret::confusionMatrix(data = dat_acc[dat_acc$DNA == "ancient 1", "Predictions"], reference = dat_acc[dat_acc$DNA == "ancient 1", "label"], mode = "everything")
        accuracy_rf_asv_a1[norm,dataset] <- mat$overall[1]
        ## accuracy on Ancient 2 samples
        mat <- caret::confusionMatrix(data = dat_acc[dat_acc$DNA == "ancient 2", "Predictions"], reference = dat_acc[dat_acc$DNA == "ancient 2", "label"], mode = "everything")
        accuracy_rf_asv_a2[norm,dataset] <- mat$overall[1]
        ## accuracy on Ancient 3 samples
        mat <- caret::confusionMatrix(data = dat_acc[dat_acc$DNA == "ancient 3", "Predictions"], reference = dat_acc[dat_acc$DNA == "ancient 3", "label"], mode = "everything")
        accuracy_rf_asv_a3[norm,dataset] <- mat$overall[1]
        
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
        
        plot_roc_df$`ROC curves` <- factor(plot_roc_df$`ROC curves`, unique(plot_roc_df$`ROC curves`))
        
        p_roc_rf <- ggplot(plot_roc_df, aes(x = 1-Specificity, y=Sensitivity)) +
          geom_path(aes(color = `ROC curves`), size=plot_roc_df$size) + scale_color_brewer(palette = "Paired") + 
          geom_segment(aes(x = 0, y = 0, xend = 1, yend = 1), colour='grey', linetype = 'dashed') + 
          #guides(color = guide_legend(override.aes=list(size=c(rep(.3,5), 1,1)))) + 
          annotate("text", label = "AUC values", x = 0.55, y = seq(0, .5, length.out=8)[3], hjust = 0, vjust = 0, size = 3.5) + 
          # annotate("text", label = paste0("Comm A: ", round(roc_test$AUC$rf$`comm A`,3)), x = 0.60, y = seq(0, .5, length.out=8)[7], hjust = 0, vjust = 0, size = 3) + 
          # annotate("text", label = paste0("Comm B: ", round(roc_test$AUC$rf$`comm B`,3)), x = 0.60, y = seq(0, .5, length.out=8)[6], hjust = 0, vjust = 0, size = 3) + 
          # annotate("text", label = paste0("Comm C: ", round(roc_test$AUC$rf$`comm C`,3)), x = 0.60, y = seq(0, .5, length.out=8)[5], hjust = 0, vjust = 0, size = 3) + 
          # annotate("text", label = paste0("Comm D: ", round(roc_test$AUC$rf$`comm D`,3)), x = 0.60, y = seq(0, .5, length.out=8)[4], hjust = 0, vjust = 0, size = 3) + 
          # annotate("text", label = paste0("Comm E: ", round(roc_test$AUC$rf$`comm E`,3)), x = 0.60, y = seq(0, .5, length.out=8)[3], hjust = 0, vjust = 0, size = 3) + 
          annotate("text", label = paste0("Macro-avg: ", round(roc_test$AUC$rf$macro,3)), x = 0.55, y = seq(0, .5, length.out=8)[2], hjust = 0, vjust = 0, size = 3) + 
          annotate("text", label = paste0("Micro-avg: ", round(roc_test$AUC$rf$micro,3)), x = 0.55, y = seq(0, .5, length.out=8)[1], hjust = 0, vjust = 0, size = 3) + 
          xlab("False positive rate") + ylab("True positive rate") + 
          theme_light()
        
        ## and keeping scores 
        score_rf_micro[norm, dataset] <- roc_test$AUC$rf$micro
        score_rf_macro[norm, dataset] <- roc_test$AUC$rf$macro
        
        
        ## KNN transfer
        if (norm != "raw") dat_ml <- data.frame(get(paste0("asv_adna_", dataset, "run",run, norm)))
        if (norm == "raw") dat_ml <- data.frame(asv_adna)
        dat_ml$label <- met[,variable] ## adding the labels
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
        dat_acc$label <- factor(dat_acc$label, unique(met[,variable]))
        dat_acc$Predictions <- factor(dat_acc$Predictions, unique(met[,variable]))
        ## accuracy on all aDNA samples
        mat <- caret::confusionMatrix(data = dat_acc$Predictions, reference = dat_acc$label, mode = "everything")
        accuracy_knn_asv[norm,dataset] <- mat$overall[1]
        ## accuracy on Ancient 1 samples
        mat <- caret::confusionMatrix(data = dat_acc[dat_acc$DNA == "ancient 1", "Predictions"], reference = dat_acc[dat_acc$DNA == "ancient 1", "label"], mode = "everything")
        accuracy_knn_asv_a1[norm,dataset] <- mat$overall[1]
        ## accuracy on Ancient 2 samples
        mat <- caret::confusionMatrix(data = dat_acc[dat_acc$DNA == "ancient 2", "Predictions"], reference = dat_acc[dat_acc$DNA == "ancient 2", "label"], mode = "everything")
        accuracy_knn_asv_a2[norm,dataset] <- mat$overall[1]
        ## accuracy on Ancient 3 samples
        mat <- caret::confusionMatrix(data = dat_acc[dat_acc$DNA == "ancient 3", "Predictions"], reference = dat_acc[dat_acc$DNA == "ancient 3", "label"], mode = "everything")
        accuracy_knn_asv_a3[norm,dataset] <- mat$overall[1]
        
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
        
        plot_roc_df$`ROC curves` <- factor(plot_roc_df$`ROC curves`, unique(plot_roc_df$`ROC curves`))
        
        p_roc_knn <- ggplot(plot_roc_df, aes(x = 1-Specificity, y=Sensitivity)) +
          geom_path(aes(color = `ROC curves`), size=plot_roc_df$size) + scale_color_brewer(palette = "Paired") + 
          geom_segment(aes(x = 0, y = 0, xend = 1, yend = 1), colour='grey', linetype = 'dashed') + 
          #guides(color = guide_legend(override.aes=list(size=c(rep(.3,5), 1,1)))) + 
          annotate("text", label = "AUC values", x = 0.55, y = seq(0, .5, length.out=8)[3], hjust = 0, vjust = 0, size = 3.5) + 
          # annotate("text", label = paste0("Comm A: ", round(roc_test$AUC$rf$`comm A`,3)), x = 0.60, y = seq(0, .5, length.out=8)[7], hjust = 0, vjust = 0, size = 3) + 
          # annotate("text", label = paste0("Comm B: ", round(roc_test$AUC$rf$`comm B`,3)), x = 0.60, y = seq(0, .5, length.out=8)[6], hjust = 0, vjust = 0, size = 3) + 
          # annotate("text", label = paste0("Comm C: ", round(roc_test$AUC$rf$`comm C`,3)), x = 0.60, y = seq(0, .5, length.out=8)[5], hjust = 0, vjust = 0, size = 3) + 
          # annotate("text", label = paste0("Comm D: ", round(roc_test$AUC$rf$`comm D`,3)), x = 0.60, y = seq(0, .5, length.out=8)[4], hjust = 0, vjust = 0, size = 3) + 
          # annotate("text", label = paste0("Comm E: ", round(roc_test$AUC$rf$`comm E`,3)), x = 0.60, y = seq(0, .5, length.out=8)[3], hjust = 0, vjust = 0, size = 3) + 
          annotate("text", label = paste0("Macro-avg: ", round(roc_test$AUC$rf$macro,3)), x = 0.55, y = seq(0, .5, length.out=8)[2], hjust = 0, vjust = 0, size = 3) + 
          annotate("text", label = paste0("Micro-avg: ", round(roc_test$AUC$rf$micro,3)), x = 0.55, y = seq(0, .5, length.out=8)[1], hjust = 0, vjust = 0, size = 3) + 
          xlab("False positive rate") + ylab("True positive rate") + 
          theme_light()
        
        ## and keeping scores 
        score_knn_micro[norm, dataset] <- roc_test$AUC$rf$micro
        score_knn_macro[norm, dataset] <- roc_test$AUC$rf$macro
        
        ## plotting both RF and KNN
        ((p_class_rf + p_roc_rf) / (p_class_knn + p_roc_knn)) + plot_layout(guides = 'collect') +
          plot_annotation(title = paste0("Transfer based on ASV matrices (", norm,")"), tag_levels = "A")
        
        ggsave(paste0(path.exp, "05_RF_KNN_based_classif_", norm, "_", dataset, "_run", run, ".pdf"), width = 8, height = 6)
        
        message(paste0(tab, ": ", cpt, "/", length(norms), " - ", norm))
        cpt <- cpt + 1
      }
    }
    ## RF 
    saveRDS(accuracy_rf_cv_init, paste0("community_accuracy_rf_asv_cv_init.rds"))
    saveRDS(accuracy_rf_cv_adna, paste0("community_accuracy_rf_asv_cv_adna.rds"))
    #
    saveRDS(accuracy_rf_asv, paste0("community_accuracy_rf_asv_", tab,".rds"))
    saveRDS(accuracy_rf_asv_a1, paste0("community_accuracy_rf_asv_a1_", tab,".rds"))
    saveRDS(accuracy_rf_asv_a2, paste0("community_accuracy_rf_asv_a2_", tab,".rds"))
    saveRDS(accuracy_rf_asv_a3, paste0("community_accuracy_rf_asv_a3_", tab,".rds"))
    #
    # saveRDS(corr_rf_asv, paste0("community_cor_rf_asv_", tab,".rds"))
    # saveRDS(corr_rf_asv_a1, paste0("community_cor_rf_asv_a1_", tab,".rds"))
    # saveRDS(corr_rf_asv_a2, paste0("community_cor_rf_asv_a2_", tab,".rds"))
    # saveRDS(corr_rf_asv_a3, paste0("community_cor_rf_asv_a3_", tab,".rds"))
    
    ## KNN
    saveRDS(accuracy_knn_cv_init, paste0("community_accuracy_knn_asv_cv_init_.rds"))
    saveRDS(accuracy_knn_cv_adna, paste0("community_accuracy_knn_asv_cv_adna.rds"))
    #
    saveRDS(accuracy_knn_asv, paste0("community_accuracy_knn_asv_", tab,".rds"))
    saveRDS(accuracy_knn_asv_a1, paste0("community_accuracy_knn_asv_a1_", tab,".rds"))
    saveRDS(accuracy_knn_asv_a2, paste0("community_accuracy_knn_asv_a2_", tab,".rds"))
    saveRDS(accuracy_knn_asv_a3, paste0("community_accuracy_knn_asv_a3_", tab,".rds"))
    #
    # saveRDS(corr_knn_asv, paste0("community_cor_knn_asv_", tab,".rds"))
    # saveRDS(corr_knn_asv_a1, paste0("community_cor_knn_asv_a1_", tab,".rds"))
    # saveRDS(corr_knn_asv_a2, paste0("community_cor_knn_asv_a2_", tab,".rds"))
    # saveRDS(corr_knn_asv_a3, paste0("community_cor_knn_asv_a3_", tab,".rds"))
  }
  ## export metadata with ordinations scores
  saveRDS(met, paste0(path.exp, "met_", tab, "_",dataset,"_run", run,".rds"))
} ## end of loop init or adna


## see other script, plotting scores.






