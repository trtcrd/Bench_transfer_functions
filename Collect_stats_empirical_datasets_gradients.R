### Now real datasets - Gradients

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
  #library(snm)
  #library(adespatial)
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


### Datasets and their variables
datasets  <- c("Mandala", "Lauber", "Flegontova", "Neilson", "Rousk", "TREN", "TARA", "FISH", "DIAT","PYR")
variables <- c("AMBI", "ph", "depth", "averagesoiltemperature","ph", "depth", "Latitude", "AMBI", "DI.CH", "AltNumeric") ## always the second column in the metadata file

######################################################################### //
# 1. datasets from Tristan  ####

## Foram trench
otu_TREN <- read.table("~/Desktop/ComSim_datasets/gradients/Cordier2019/otus-swarm_filtered_10_assigned-vsearch.tsv", header = T, sep = "\t", row.names = 1)
taxo_TREN <- otu_TREN[,(ncol(otu_TREN)-2):ncol(otu_TREN)]
otu_TREN <- t(otu_TREN[,1:(ncol(otu_TREN)-3)])
met_TREN <- data.frame(readxl::read_excel("~/Desktop/ComSim_datasets/gradients/Cordier2019/COMPO.xlsx", sheet = "compo"))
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


## Tara Ocean 
TARA <- read.table("~/Desktop/ComSim_datasets/gradients/Tara/Tara_Database_W5_OTU_occurences.tsv", sep = "\t", header = T, quote = "")
otu_TARA <- t(TARA[,grep("TARA_", colnames(TARA))])
# paste the seq as colnames
colnames(otu_TARA) <- TARA$sequence
# and export sequences for UniFrac + PINA
seqs <- TARA$sequence
seqinr::write.fasta(sequences = as.list(seqs), names = seqs, file.out = "tara.fasta")

met_TARA <- data.frame(readxl::read_xls("~/Desktop/ComSim_datasets/gradients/Tara/Tara_Database_W1_Sample_parameters.xls"))
identical(met_TARA$PANGAEA.ACCESSION.NUMBER, rownames(otu_TARA)) # FALSE
table(met_TARA$PANGAEA.ACCESSION.NUMBER %in% rownames(otu_TARA)) ## all in there
table(rownames(otu_TARA) %in% met_TARA$PANGAEA.ACCESSION.NUMBER) ## all in there
rownames(met_TARA) <- met_TARA$PANGAEA.ACCESSION.NUMBER
otu_TARA <- otu_TARA[rownames(met_TARA),]
identical(rownames(otu_TARA), rownames(met_TARA)) # TRUE

v9db <- readRDS("~/Desktop/ComSim_datasets/gradients/Tara/meta_tab_allV9_noChim_euks_POCmodels_numericOK_final.rds")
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

#met_TARA <- subset(met_TARA, met_TARA$FILTER.SIZE.RANGE %in% c("0.8->", "0.8-5", "180-2000", "20-180", "5-20"))
#otu_TARA <- otu_TARA[rownames(met_TARA),]

met_TARA$Latitude <- met_TARA$LATITUDE..Decimal.Degrees.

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

## sample 100 samples randomly
TARA_samples <- rownames(met_TARA[sample.int(nrow(met_TARA), 100),])
otu_TARA <- otu_TARA[TARA_samples,]
met_TARA <- met_TARA[rownames(otu_TARA),]


## Foram fish farms
otu_FISH <- data.frame(readxl::read_excel("~/Desktop/ComSim_datasets/gradients/Cordier2017/Table_S6.xlsx", sheet = "Feuil1", skip = 1))
tax <- otu_FISH[,1:3]
otu_FISH <- t(otu_FISH[,4:(ncol(otu_FISH))])
colnames(otu_FISH) <- tax$OTU_ID
met_FISH <- data.frame(readxl::read_excel("~/Desktop/ComSim_datasets/gradients/Cordier2017/Metadata_ES&T2017.xlsx", sheet = "Feuil1"))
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
met_FISH <- met_FISH[rownames(otu_FISH),]

met_FISH <- subset(met_FISH, !is.na(met_FISH$AMBI))
otu_FISH <- otu_FISH[rownames(met_FISH),]
otu_FISH <- otu_FISH[,colSums(otu_FISH)>0]

## Benthic diatoms
otu_DIAT <- data.frame(readxl::read_excel("~/Desktop/ComSim_datasets/gradients/DIAT/mec15646-sup-0002-tables1-s9.xlsx", sheet = "S8", skip = 1))
rownames(otu_DIAT) <- otu_DIAT$ASV_ID
tax <- otu_DIAT[,(ncol(otu_DIAT)-2):ncol(otu_DIAT)]
otu_DIAT <- t(otu_DIAT[,2:(ncol(otu_DIAT)-3)])
met_DIAT <- data.frame(readxl::read_excel("~/Desktop/ComSim_datasets/gradients/DIAT/Metadata.xlsx", sheet = "Feuil1"))
rownames(met_DIAT) <- met_DIAT$Site #gsub("_", ".", met_DIAT$Site)
identical(rownames(met_DIAT), rownames(otu_DIAT)) # F
table(rownames(met_DIAT) %in% rownames(otu_DIAT)) ## all there
#rownames(met_DIAT)[!rownames(met_DIAT) %in% rownames(otu_DIAT)]
#rownames(otu_DIAT)[!rownames(otu_DIAT) %in% rownames(met_DIAT)] ## all samples of OTU table are in metadata
met_DIAT <- met_DIAT[rownames(otu_DIAT),]
identical(rownames(met_DIAT), rownames(otu_DIAT)) # T
dim(otu_DIAT)
# All with more than 20 ASVs
otu_DIAT <- otu_DIAT[specnumber(otu_DIAT)>20,]
met_DIAT <- met_DIAT[rownames(otu_DIAT),]


## Phyllosphere in Pyrenees - France
otu_PYR <- t(read.table("~/Desktop/ComSim_datasets/gradients/PYR/MOTUtable.csv", header = T, sep = ",", row.names = 1))
met_PYR <- read.table("~/Desktop/ComSim_datasets/gradients/PYR/compo_meteo.csv", header = T, sep = ",", row.names = 6)
identical(rownames(met_PYR), rownames(otu_PYR)) # T
dim(otu_PYR)
# All with more than 20 ASVs
otu_PYR <- otu_PYR[specnumber(otu_PYR)>20,] ## all more than 20 ASVs
met_PYR <- met_PYR[rownames(otu_PYR),]


## Flegontova - Weddell Sea
otu_tmp <- readRDS("~/Desktop/ComSim_datasets/gradients/Flegontova/asv_tab_flegontova_noChim.rds")
met_tmp <- data.frame(readxl::read_excel("~/Desktop/ComSim_datasets/gradients/Flegontova/Metadata.xlsx", sheet = "Feuil1"))
rownames(met_tmp) <- met_tmp$sampleID
identical(rownames(met_tmp), rownames(otu_tmp)) # F
table(rownames(met_tmp) %in% rownames(otu_tmp)) ## all there
met_tmp <- met_tmp[rownames(otu_tmp),]
identical(rownames(met_tmp), rownames(otu_tmp)) # T
# All with more than 20 ASVs
otu_tmp <- otu_tmp[specnumber(otu_tmp)>20,] ## all more than 20 ASVs
met_tmp <- met_tmp[rownames(otu_tmp),]
## remove reads
otu_tmp <- otu_tmp - 200
otu_tmp[otu_tmp<0] <- 0
otu_tmp <- otu_tmp[,colSums(otu_tmp)>0]
met_tmp <- met_tmp[rownames(otu_tmp),]
# 
otu_Flegontova <- otu_tmp
met_Flegontova <- met_tmp




######################################################################### //
# 2. datasets from Anders  ####

# Mandala // Estuary - EA  EB EBI  ED  EL  EM  EN  EO EOI EOK  EU EUR 
met_tmp <- data.frame(readxl::read_excel("~/Desktop/ComSim_datasets/gradients/Lanzen_et_al_2021_Mandala/metadata.xlsx", sheet = "Feuil1"))
rownames(met_tmp) <- met_tmp$Sample
# we focus on Estuaries
met_tmp <- subset(met_tmp, met_tmp$Environment == "Estuarine")
# we remove Estuaries with too few samples 
met_tmp <- subset(met_tmp, !met_tmp$Estuary %in% c(names(table(met_tmp$Estuary)[table(met_tmp$Estuary) < 10])))
## OTU table
otu_tmp <- t(read.table("~/Desktop/ComSim_datasets/gradients/Lanzen_et_al_2021_Mandala/SWARM_table_final.tsv", header = T, sep = "\t", row.names = 1)[,1:567]) ## do not import the last column with taxo annotations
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
otu_tmp <- otu_tmp - 20 
otu_tmp[otu_tmp<0] <- 0
otu_tmp <- otu_tmp[,colSums(otu_tmp)>0]
## remove samples with less than 40 taxa
otu_tmp <- subset(otu_tmp, specnumber(otu_tmp) >= 20)
met_tmp <- met_tmp[rownames(otu_tmp),]
## ## ## ## ## sample XX samples of each condition
## sample 100 samples randomly from samples with AMBI
met_tmp$AMBI <- as.numeric(met_tmp$AMBI)
met_tmp <- subset(met_tmp, !is.na(met_tmp$AMBI))

tmp_samples <- rownames(met_tmp[sample.int(nrow(met_tmp), 100),])
otu_tmp <- otu_tmp[tmp_samples,]
met_tmp <- met_tmp[rownames(otu_tmp),]
otu_tmp <- otu_tmp[,colSums(otu_tmp)>0]
# 
otu_Mandala <- otu_tmp
met_Mandala <- met_tmp


######################################################################### //
# 3. datasets from QIITA  ####

# Lauber // pH
met_tmp <- read.table("~/Desktop/ComSim_datasets/gradients/Lauber/sample_information_from_prep_568.tsv", header = T, sep = "\t", row.names = 1)
lines <- readLines("~/Desktop/ComSim_datasets/gradients/Lauber/table.from_biom.txt")
lines <- sub("^#", "", lines)
if (grep("Constructed from biom file", lines[1]) == 1)  {
  otu_tmp <- read.table(text = lines, header = TRUE, sep = "\t", skip = 1, row.names = 1)
} else {otu_tmp <- read.table(text = lines, header = TRUE, sep = "\t", row.names = 1)}
colnames(otu_tmp) <- gsub("X", "", colnames(otu_tmp))
otu_tmp <- t(otu_tmp)
table(rownames(met_tmp) %in% rownames(otu_tmp)) ## All there
otu_tmp <- otu_tmp[rownames(met_tmp),]
identical(rownames(met_tmp), rownames(otu_tmp)) # TRUE
### remove reads everywhere to decrease diversity while keeping structure, aiming to keep ~1000 most abundant taxa
otu_tmp <- otu_tmp - 3 
otu_tmp[otu_tmp<0] <- 0
otu_tmp <- otu_tmp[,colSums(otu_tmp)>0]
## remove samples with less than 20 taxa
otu_tmp <- subset(otu_tmp, specnumber(otu_tmp) >= 20)
met_tmp <- met_tmp[rownames(otu_tmp),]
# 
otu_Lauber <- otu_tmp
met_Lauber <- met_tmp


# Neilson // average soil temperature
met_tmp <- read.table("~/Desktop/ComSim_datasets/gradients/Neilson/sample_information_from_prep_1648.tsv", header = T, sep = "\t", row.names = 1)
lines <- readLines("~/Desktop/ComSim_datasets/gradients/Neilson/table.from_biom.txt")
lines <- sub("^#", "", lines)
if (grep("Constructed from biom file", lines[1]) == 1)  {
  otu_tmp <- read.table(text = lines, header = TRUE, sep = "\t", skip = 1, row.names = 1)
} else {otu_tmp <- read.table(text = lines, header = TRUE, sep = "\t", row.names = 1)}
colnames(otu_tmp) <- gsub("X", "", colnames(otu_tmp))
otu_tmp <- t(otu_tmp)
table(rownames(otu_tmp) %in% rownames(met_tmp)) ## All there
met_tmp <- met_tmp[rownames(otu_tmp),]
identical(rownames(met_tmp), rownames(otu_tmp)) # TRUE
## average soil temp
met_tmp$averagesoiltemperature <- as.numeric(met_tmp$averagesoiltemperature)
met_tmp <- met_tmp[!is.na(met_tmp$averagesoiltemperature),]
otu_tmp <- otu_tmp[rownames(met_tmp),]
## remove samples with less than 20 taxa
otu_tmp <- subset(otu_tmp, rowSums(otu_tmp) >= 1000)
otu_tmp <- subset(otu_tmp, specnumber(otu_tmp) >= 20)
met_tmp <- met_tmp[rownames(otu_tmp),]
### remove reads everywhere to decrease diversity while keeping structure, aiming to keep ~1000 most abundant taxa
otu_tmp <- otu_tmp - 50 
otu_tmp[otu_tmp<0] <- 0
otu_tmp <- otu_tmp[,colSums(otu_tmp)>0]
# 
otu_Neilson <- otu_tmp
met_Neilson <- met_tmp



# Rousk // pH
met_tmp <- read.table("~/Desktop/ComSim_datasets/gradients/Rousk/sample_information_from_prep_558.tsv", header = T, sep = "\t", row.names = 1)
lines <- readLines("~/Desktop/ComSim_datasets/gradients/Rousk/table.from_biom.txt")
lines <- sub("^#", "", lines)
if (grep("Constructed from biom file", lines[1]) == 1)  {
  otu_tmp <- read.table(text = lines, header = TRUE, sep = "\t", skip = 1, row.names = 1)
} else {otu_tmp <- read.table(text = lines, header = TRUE, sep = "\t", row.names = 1)}
colnames(otu_tmp) <- gsub("X", "", colnames(otu_tmp))
otu_tmp <- t(otu_tmp)
table(rownames(otu_tmp) %in% rownames(met_tmp)) ## All there
met_tmp <- met_tmp[rownames(otu_tmp),]
identical(rownames(met_tmp), rownames(otu_tmp)) # TRUE
# 
otu_Rousk <- otu_tmp
met_Rousk <- met_tmp



######################################################################### //
# 4. Start the workflow  ####

# ### the list of methods to test // we have no sequences 
# methods_norm <- c("prop", "rarefy", "CSS", "hellinger", "VST", "TMM", "TMMwsp", "chi.square", "GMPR", "wrench", "clr", "rclr", "kmer")
# methods_beta <- c("Bray", "Euc", "Canberra", "Kulczynski", "Horn", "Gower", "altGower", "Pearson", "Spearman", "Chao", "TINA","PINA", "UniFrac","gUniFrac05", "gUniFracVAW", "RF")
# methods_ord <- c("PCoA", "NMDS", "UMAP", "tSNE")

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
init_grad_Fstat <- init_grad_R2 <- all_methods
adna_grad_Fstat <- adna_grad_R2 <- all_methods
# F-stat and R2 for DNA state (only aDNA)
adna_dna_Fstat <- adna_dna_R2 <- all_methods

### Betadisper F-stat (difference in beta dispersion) for DNA state (aDNA only)
# DNA state
adna_dna_betF <- all_methods
# DNA state along gradient is not possible
adna_dnaXgrad_betF <- all_methods

## Correlation scores betadisper Comm - aDNA
corr_bet_gradXrich <- all_methods
corr_bet_DNAXrich <- all_methods

###### Regression scores based on ordinations
# Overall (cv) KNN RMSE scores + Pearson correlation
grad_KNNinitRMSE <- grad_KNNinitR2 <- all_methods  ## for cross validation on initial asv tab
grad_KNNadnaRMSE <- grad_KNNadnaR2 <- all_methods  ## for aDNA
# KNN transfer RMSE scores (training on modern, prediction on aDNA)
grad_KNNpreds <- all_methods    ## for predictions of all aDNA samples
grad_KNNpreds_a1 <- all_methods ## for predictions of Ancient 1
grad_KNNpreds_a2 <- all_methods ## for predictions of Ancient 2
grad_KNNpreds_a3 <- all_methods ## for predictions of Ancient 3
# Pearson correlation modern - adna
grad_KNNpearson <- all_methods
grad_KNNpearson_a1 <- all_methods
grad_KNNpearson_a2 <- all_methods
grad_KNNpearson_a3 <- all_methods

# Overall (cv) RF RMSE scores + Pearson correlation
grad_RFinitRMSE <- grad_RFinitR2 <- all_methods  ## for cross validation on initial asv tab
grad_RFadnaRMSE <- grad_RFadnaR2 <- all_methods  ## for aDNA
# RF transfer RMSE scores (training on modern, prediction on aDNA)
grad_RFpreds <- all_methods    ## for predictions of all aDNA samples
grad_RFpreds_a1 <- all_methods ## for predictions of Ancient 1
grad_RFpreds_a2 <- all_methods ## for predictions of Ancient 2
grad_RFpreds_a3 <- all_methods ## for predictions of Ancient 3
# Pearson correlation modern - adna
grad_RFpearson <- all_methods
grad_RFpearson_a1 <- all_methods
grad_RFpearson_a2 <- all_methods
grad_RFpearson_a3 <- all_methods

###### Regression scores based on asv matrices 
## RF scores for ASV tables based regression // CV and prediction on all ancient + three aDNA effect sizes
norms <- unique(all_methods$normalization) 
# RF
score_rf_rmse <- rmse_rf_cv_init <- rmse_rf_cv_adna <- rmse_rf_asv <- rmse_rf_asv_a1 <- rmse_rf_asv_a2 <- rmse_rf_asv_a3 <-data.frame(array(NA, c(length(norms), length(datasets))))
colnames(score_rf_rmse) <- colnames(rmse_rf_cv_init) <- colnames(rmse_rf_cv_adna) <- colnames(rmse_rf_asv) <- colnames(rmse_rf_asv_a1) <- colnames(rmse_rf_asv_a2) <- colnames(rmse_rf_asv_a3) <- datasets
rownames(score_rf_rmse) <- rownames(rmse_rf_cv_init) <- rownames(rmse_rf_cv_adna) <- rownames(rmse_rf_asv) <- rownames(rmse_rf_asv_a1) <- rownames(rmse_rf_asv_a2) <- rownames(rmse_rf_asv_a3) <- norms
corr_rf_asv <- corr_rf_asv_a1 <- corr_rf_asv_a2 <- corr_rf_asv_a3 <- score_rf_rmse

# KNN 
score_knn_rmse <- rmse_knn_cv_init <- rmse_knn_cv_adna <- rmse_knn_asv <- rmse_knn_asv_a1 <- rmse_knn_asv_a2 <- rmse_knn_asv_a3 <-data.frame(array(NA, c(length(norms), length(datasets))))
colnames(score_knn_rmse) <- colnames(rmse_knn_cv_init) <- colnames(rmse_knn_cv_adna) <- colnames(rmse_knn_asv) <- colnames(rmse_knn_asv_a1) <- colnames(rmse_knn_asv_a2) <- colnames(rmse_knn_asv_a3) <- datasets
rownames(score_knn_rmse) <- rownames(rmse_knn_cv_init) <- rownames(rmse_knn_cv_adna) <- rownames(rmse_knn_asv) <- rownames(rmse_knn_asv_a1) <- rownames(rmse_knn_asv_a2) <- rownames(rmse_knn_asv_a3) <- norms
corr_knn_asv <- corr_knn_asv_a1 <- corr_knn_asv_a2 <- corr_knn_asv_a3 <- score_knn_rmse


# ## collect the parameters of simulation, sparsity and all
# params <- c("n.samples", "n.ASVs", "mean.shape", "mean.rate", "lib.loc", "lib.scale", "diff.exp", "de.fac.loc", "de.fac.scale", "bcv.common", 
#             "nASVs.init", "nASVs.adna", "nReads.init", "nReads.adna", 
#             "path.length", "path.skew", "path.nonlinearProb", "path.sigmaFac",
#             "sparsity.init", "sparsity.adna", "sd.reads.samples.init", "sd.reads.samples.adna",  "seed")
# logs.params <- array(NA, c(length(params), runs))
# rownames(logs.params) <- params
# colnames(logs.params) <- paste0("run.", 1:ncol(logs.params))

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

#currentDataset <- 4
run <- 1

for (currentDataset in 2:length(datasets)) {
  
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
  
  met[,variable] <- as.numeric(met[,variable])
  
  # normalize the gradient to 0 -> 1 ####
  met$gradient  <- linMap(met[,variable], 0, 1) 
  
  ## add a vector with ancient DNA to simulate
  met$DNA <-c('modern', 'ancient 1', 'ancient 2', 'ancient 3')[sample.int(4, nrow(met), replace = T)]
  met$DNA <- factor(met$DNA, c('modern', 'ancient 1', 'ancient 2', 'ancient 3'))
  
  ## some initial plotting
  asv_norm <- decostand(asv, method = "total")
  veg_bray <- vegdist(asv_norm, method = "bray")
  ad <- adonis2(veg_bray ~ met$gradient, permutations = 999, parallel = CORES)
  mm <- metaMDS(veg_bray, k = 2, autotransform = F, wascores = F, try = 20, trace = F)
  coords <- cbind(as.data.frame(mm$points), gradient = met$gradient)
  
  p1 <- ggplot(coords, aes(x = MDS1, y = MDS2, color = gradient)) + 
    geom_point() + 
    scale_color_viridis_c(option = "D") + 
    annotate("text", label = paste0("stress: ", round(mm$stress,3)), x = -Inf + 1, y = Inf - 1, hjust = 0, vjust = 1) + 
    labs(title = paste0("NMDS_Prop_Bray-Curtis\ngradient F-stat: ", round(ad$F[1], 2)), color = paste0("Gradient\n(", length(unique(met$gradient)), " steps)")) + 
    theme_light()
  
  asv_norm <- decostand(asv, method = "clr", pseudocount = 1)
  veg_euc <- vegdist(asv_norm, method = "euc")
  ad <- adonis2(veg_euc ~ met$gradient, permutations = 999, parallel = CORES)
  pcoa <- try(ape::pcoa(veg_euc, correction = "lingoes"), silent = T)
  if (class(pcoa) == "try-error") {
    pcoa <- ape::pcoa(sqrt(asv_norm), correction = "lingoes")
    message("had to be corrected with sqrt()")
  } else if (length(grep("Corr", colnames(pcoa$values))) > 0) {
    PCOA_var_axis <- round(pcoa$values$Rel_corr_eig[1:2] * 100, 2)
  } else {PCOA_var_axis <- round(pcoa$values$Relative_eig[1:2] * 100, 2) }
  coords <- cbind(as.data.frame(pcoa$vectors[,1:2]), gradient = met$gradient)
  
  p2 <- ggplot(coords, aes(x = Axis.1, y = Axis.2, color = gradient)) + 
    geom_point() +
    xlab(paste0("Axis.1: ", PCOA_var_axis[1], "%")) +
    ylab(paste0("Axis.2: ", PCOA_var_axis[2], "%")) +
    scale_color_viridis_c(option = "D") + 
    labs(title = paste0("PCoA_clr_Euclidean\ngradient F-stat: ", round(ad$F[1], 2)), color = paste0("Gradient\n(", length(unique(met$gradient)), " steps)")) + 
    theme_light()
  
  
  p1 + p2 + plot_layout(guides = 'collect')
  
  ggsave(paste0(path.exp, "00_modernDNAsim_cond_", dataset, "_run_", run, "_modern_asv_tab.pdf"), width = 10, height = 7.5)
  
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
    
    ## alpha metrics
    met$SeqDepth <- rowSums(asv)
    met$nASVs <- specnumber(asv)
    met$Shannon <- diversity(asv)
    met$normRich <- rarefy(asv, min(rowSums(asv)))
    #FaithPD <- picante::pd(asv, phykmer_root, include.root=TRUE)
    #met$pd <- FaithPD$PD
    
    p1 <- ggplot(met, aes(x=DNA, y= SeqDepth)) + theme_light() + 
      geom_violin() + geom_jitter(size = .5, aes(color = DNA)) + stat_compare_means(method = "anova", label.y = Inf, vjust = 1) + ylab("Sequencing depth")
    p2 <- ggplot(met, aes(x=DNA, y= normRich)) + theme_light() + 
      geom_violin() + geom_jitter(size = .5, aes(color = DNA)) + stat_compare_means(method = "anova", label.y = -Inf, vjust = -.5) + ylab("Norm. ASV richness")
    p3 <- ggplot(met, aes(x=DNA, y= Shannon)) + theme_light() + 
      geom_violin() + geom_jitter(size = .5, aes(color = DNA)) + stat_compare_means(method = "anova", label.y = -Inf, vjust = -.5) + ylab("Shannon index")
      
    p4 <- ggplot(met, aes(x=gradient, y= SeqDepth)) + theme_light() + 
      geom_point(aes(color = DNA)) + stat_cor(method = "pearson") + ylab("Sequencing depth")
    p5 <- ggplot(met, aes(x=gradient, y= normRich)) + theme_light() + 
      geom_point(aes(color = DNA)) + stat_cor(method = "pearson") + ylab("Norm. ASV richness")
    p6 <- ggplot(met, aes(x=gradient, y= Shannon)) + theme_light() + 
      geom_point(aes(color = DNA)) + stat_cor(method = "pearson") + ylab("Shannon index")
    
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
    
    for (fetch in beta_matrices_DNA$IDs) {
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
          pcoa <- try(ape::pcoa(sqrt(tmp), correction = "lingoes"), silent = T)
          if (class(pcoa) == "try-error") {
            pcoa <- ape::pcoa(tmp)
          }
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
        tmp_bet <- paste0(met$DNA,"_",met$gradient)
        if (is.na((as.vector(table(tmp_bet)["FALSE"]))) == "FALSE") {
          bet <- betadisper(as.dist(tmp), paste0(met$DNA,"_",met$gradient), type = "centroid", add = T)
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
        }
          
        ## adonis2 for F-stat
        ad <- adonis2(as.dist(tmp) ~ met$DNA, permutations = 999, parallel = CORES)
        beta_matrices_DNA[fetch,"Adonis_R"] <- ad$R2[1]
        beta_matrices_DNA[fetch,"Adonis_F"] <- ad$F[1]
        beta_matrices_DNA[fetch,"Adonis_p"] <- ad$`Pr(>F)`[1]
        
        ad <- adonis2(as.dist(tmp) ~ met$gradient, permutations = 999, parallel = CORES)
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
    path.exp.mat <- file.path(path.exp, paste0("gradient_distMat_scores"))
    if(!dir.exists(path.exp.mat)) dir.create(path.exp.mat)
    path.exp.mat <- paste0(path.exp.mat, "/")
    
    saveRDS(beta_matrices_DNA,     paste0(path.exp.mat, "gradient_", tab, "_distMat_DNA_scores_cond",dataset, "_run", run, ".rds"))
    saveRDS(beta_matrices_DNAComm, paste0(path.exp.mat, "gradient_", tab, "_distMat_gradient_scores_cond",dataset, "_run", run, ".rds"))
    
    ######################################################################### //
    # 7. Plotting beta-diversity scores for each norm_beta-div combination ####
    
    # plot these scores
    # between-group variance/within-group variance (F-ratio)
    beta_scores <- cbind(as.data.frame(beta_matrices_DNA[,c(1,2)]),
                         `Gradient separation (F-stat)` = beta_matrices_DNAComm[,"Adonis_F"],
                         `DNA states separation (F-stat)` = abs(beta_matrices_DNA[,"Adonis_F"]), ## some negative values? 
                         `Diff. Gradient betadisp (F-stat)` = beta_matrices_DNAComm[,"BetaDisp_F"],
                         `Diff. DNA states betadisp (F-stat)` = beta_matrices_DNA[,"BetaDisp_F"],
                         `Gradient signal to DNA noise ratio` = sqrt(beta_matrices_DNAComm[,"Adonis_F"] / abs(1 + beta_matrices_DNA[,"Adonis_F"])),
                         `Cumulated diff. betadispersion` = beta_matrices_DNAComm[,"BetaDisp_F"] + beta_matrices_DNA[,"BetaDisp_F"],
                         `Correlation betadisp grad-aDNA` = beta_matrices_DNAComm[,"Corr.betadisp.grad.rich"],
                         `Correlation betadisp DNA-aDNA` = beta_matrices_DNAComm[,"Corr.betadisp.DNA.rich"])
    #`Slope betadisp comm-richness` = abs(beta_matrices_DNAComm[,"Slope.Betadisp.Rich"]),
    #`Slope betadisp DNA-richness` = abs(beta_matrices_DNA[,"Slope.Betadisp.Rich"]))
    # High separation of gradient (within DNA states) and low separation due to DNA states only.
    beta_scores$`Ranking score` <- sqrt(beta_scores$`Gradient signal to DNA noise ratio`)
    
    ## export and then plot
    saveRDS(beta_scores, paste0(path.exp, "02_rds_ranking_norm_beta_", tab, "_cond",dataset,"_run", run, ".rds"))
    
    if (tab == "init") {
      
      beta_scores_p <- beta_scores[,c(1,3)] ## for init we are only interested in the F-score.
      
      ## sort by ranking score
      beta_scores_p <- beta_scores_p[order(beta_scores_p$`Gradient separation (F-stat)`, decreasing = T),] ## 
      df_dna <- reshape2::melt(beta_scores_p)
      
      ggplot(df_dna, aes(y = IDs, x = value, group = variable, fill = variable)) +
        geom_col(show.legend = FALSE) +
        scale_y_discrete(limits = df_dna$IDs[order(df_dna[df_dna$variable == "Gradient separation (F-stat)","value"], decreasing = F)]) +
        facet_wrap(~ variable, scale = "free_x", ncol = 7) +
        scale_x_log10() + 
        scale_fill_brewer(palette="Set2") +
        xlab(element_blank()) + ylab(element_blank()) +
        theme_light()
      
      ggsave(paste0(path.exp, "02_ranking_norm_beta_", tab, "_cond", dataset, "_run", run, ".pdf"), width = 8, height = 14)
      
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
      
      ggsave(paste0(path.exp, "02_ranking_norm_beta_", tab, "_cond", dataset, "_run", run, ".pdf"), width = 17, height = 14)
      saveRDS(beta_scores, paste0(path.exp, "02_rds_ranking_norm_beta_", tab, "_cond", dataset,"_run", run, ".rds"))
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
      ad <- adonis2(ID_euc ~ tmp$gradient, permutations = 999, parallel = CORES)
      if (tab == "init") init_grad_Fstat[ID,dataset] <- ad$F[1]; init_grad_R2[ID,dataset] <- ad$R2[1]
      if (tab == "adna") adna_grad_Fstat[ID,dataset] <- ad$F[1]; adna_grad_R2[ID,dataset] <- ad$R2[1]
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
        # tmp$DNAxGrad <- paste0(tmp$DNA, "_", tmp$gradient)
        # so.single <- names(table(tmp$DNAxGrad)[table(tmp$DNAxGrad) > 1])
        # tmp_bet <- subset(tmp, tmp$DNAxGrad %in% so.single) 
        # ID_euc.tmp <- ID_euc[rownames(tmp_bet),rownames(tmp_bet)]
        # ## For no apparent reason, got once: "Error in matrix(cent, nrow = 1, dimnames = list(as.character(levels(group)),: 
        # ##   length of 'dimnames' [1] not equal to array extent"
        # ## --> if happening, we skip
        # bet <- try(betadisper(as.dist(ID_euc.tmp), tmp_bet$DNAxGrad, type = "centroid", add = T), silent = T)
        # if (class(bet) != "try-error") {
        #   adna_dna_betF[ID,dataset] <- anova(bet)$F[1]
        #   tmp_bet[,paste0(ID, "_betadisp_DNAxGrad")] <- bet$distances
        #   ## correlation values between betadisp and aDNA signal (normalized richness)
        #   df <- data.frame(tmp_bet[,1:grep("normRich", colnames(tmp_bet))], Distances = bet$distances) # tmp object
        #   corr_bet_gradXrich[ID,dataset] <- cor(df$Distances, df$normRich)
        #   # ##
        #   # adna_dna_betF[ID, "_betadisp_DNAxGrad"] <- anova(bet)$F[1]
        #   # tmp_bet[,paste0(ID, "_betadisp_DNAxGrad")] <- bet$distances
        #   # ## correlation values between betadisp and aDNA signal (normalized richness)
        #   # df <- data.frame(met[,1:grep("normRich", colnames(met))], Distances = bet$distances) # tmp object
        #   # corr_bet_gradXrich[ID,dataset] <- cor(df$Distances, df$normRich)
        # }
      }
      ############################################ //  KNN + RF regressions  
      ### Overall consistency (gradient position inference regardless of DNA states) --> We want it high
      # KNN
      dat_ml <- data.frame(cbind(label = tmp$gradient, tmp[,grep(ID, colnames(tmp))]), stringsAsFactors = F)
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
        grad_KNNinitRMSE[ID,dataset] <- knnFit$results[rownames(knnFit$bestTune),"RMSE"]
        grad_RFinitRMSE[ID,dataset] <- rfFit$results[rownames(rfFit$bestTune),"RMSE"]
        ## linear model passing through the origin, and collecting adj.R2
        # knn
        lm.mod <- summary(lm(cv.knn.lm$Prediction ~ 0 + cv.knn.lm$Reference))
        grad_KNNinitR2[ID,dataset] <- lm.mod$adj.r.squared
        # rf
        lm.mod <- summary(lm(cv.rf.lm$Prediction ~ 0 + cv.rf.lm$Reference))
        grad_RFinitR2[ID,dataset] <- lm.mod$adj.r.squared
      }
      if (tab == "adna") {
        grad_KNNadnaRMSE[ID,dataset] <- knnFit$results[rownames(knnFit$bestTune),"RMSE"]
        grad_RFadnaRMSE[ID,dataset] <- rfFit$results[rownames(rfFit$bestTune),"RMSE"]
        ## linear model passing through the origin, and collecting adj.R2
        # knn
        lm.mod <- summary(lm(cv.knn.lm$Prediction ~ 0 + cv.knn.lm$Reference))
        grad_KNNadnaR2[ID,dataset] <- lm.mod$adj.r.squared
        # rf
        lm.mod <- summary(lm(cv.rf.lm$Prediction ~ 0 + cv.rf.lm$Reference))
        grad_RFadnaR2[ID,dataset] <- lm.mod$adj.r.squared
      }
      ## then predictions on adna based on modern:
      if (tab == "adna") {
        ### KNN based RMSE of ancient DNA samples based on modern samples --> We want it low
        dat_knn_train <- data.frame(cbind(label = tmp[tmp$DNA == "modern", "gradient"], tmp[tmp$DNA == "modern",grep(ID, colnames(tmp))]), stringsAsFactors = F)
        dat_knn_test  <- data.frame(cbind(label = tmp[tmp$DNA != "modern", "gradient"], tmp[tmp$DNA != "modern",grep(ID, colnames(tmp))], DNA = tmp[tmp$DNA != "modern", "DNA"]), stringsAsFactors = F)
        ### dat_knn_test$label <- factor(dat_knn_test$label) // we don't want it as factor here.
        knnFit <- train(label ~ ., data = data.frame(dat_knn_train), method = "knn", trControl = ctrl_knn, tuneLength = 3)
        dat_knn_test$Predicted <- predict(knnFit, dat_knn_test)
        ## RMSE on all ancient DNA effect sizes
        RMSE <- sqrt(mean((dat_knn_test$Predicted - dat_knn_test$label)^2))
        grad_KNNpreds[ID,dataset] <- RMSE
        ### on Ancient 1 only
        RMSE <- sqrt(mean((dat_knn_test[dat_knn_test$DNA == "ancient 1", "Predicted"] - dat_knn_test[dat_knn_test$DNA == "ancient 1", "label"])^2))
        grad_KNNpreds_a1[ID,dataset] <- RMSE
        ### on Ancient 2 only
        RMSE <- sqrt(mean((dat_knn_test[dat_knn_test$DNA == "ancient 2", "Predicted"] - dat_knn_test[dat_knn_test$DNA == "ancient 2", "label"])^2))
        grad_KNNpreds_a2[ID,dataset] <- RMSE
        ### on Ancient 3 only
        RMSE <- sqrt(mean((dat_knn_test[dat_knn_test$DNA == "ancient 3", "Predicted"] - dat_knn_test[dat_knn_test$DNA == "ancient 3", "label"])^2))
        grad_KNNpreds_a3[ID,dataset] <- RMSE
        #################### //
        ## Correlation between reference and predictions --> We want it high
        COR <- cor(dat_knn_test$Predicted, dat_knn_test$label, method = "pearson")
        #lm.mod <- summary(lm(dat_knn_test$Predicted ~ dat_knn_test$label - 1))
        grad_KNNpearson[ID,dataset] <- COR
        ### on Ancient 1 only
        COR <- cor(dat_knn_test[dat_knn_test$DNA == "ancient 1", "Predicted"], dat_knn_test[dat_knn_test$DNA == "ancient 1", "label"], method = "pearson")
        #lm.mod <- summary(lm(dat_knn_test[dat_knn_test$DNA == "ancient 1", "Predicted"] ~ 0 + dat_knn_test[dat_knn_test$DNA == "ancient 1", "label"]))
        grad_KNNpearson_a1[ID,dataset] <- COR
        ### on Ancient 2 only
        COR <- cor(dat_knn_test[dat_knn_test$DNA == "ancient 2", "Predicted"], dat_knn_test[dat_knn_test$DNA == "ancient 2", "label"], method = "pearson")
        #lm.mod <- summary(lm(dat_knn_test[dat_knn_test$DNA == "ancient 2", "Predicted"] ~ 0 + dat_knn_test[dat_knn_test$DNA == "ancient 2", "label"]))
        grad_KNNpearson_a2[ID,dataset] <- COR
        ### on Ancient 3 only
        COR <- cor(dat_knn_test[dat_knn_test$DNA == "ancient 3", "Predicted"], dat_knn_test[dat_knn_test$DNA == "ancient 3", "label"], method = "pearson")
        #lm.mod <- summary(lm(dat_knn_test[dat_knn_test$DNA == "ancient 3", "Predicted"] ~ 0 + dat_knn_test[dat_knn_test$DNA == "ancient 3", "label"]))
        grad_KNNpearson_a3[ID,dataset] <- COR
        #################### //
        
        ### RF based RMSE of ancient DNA samples based on modern samples --> We want it low
        dat_rf_train <- data.frame(cbind(label = tmp[tmp$DNA == "modern", "gradient"], tmp[tmp$DNA == "modern",grep(ID, colnames(tmp))]), stringsAsFactors = F)
        dat_rf_test  <- data.frame(cbind(label = tmp[tmp$DNA != "modern", "gradient"], tmp[tmp$DNA != "modern",grep(ID, colnames(tmp))], DNA = tmp[tmp$DNA != "modern", "DNA"]), stringsAsFactors = F)
        ### dat_rf_test$label <- factor(dat_rf_test$label) // we don't want it as factor here.
        rfFit <- train(label ~ ., data = data.frame(dat_rf_train), method = "rf", trControl = ctrl_rf, tuneLength = 1)
        dat_rf_test$Predicted <- predict(rfFit, dat_rf_test)
        ## RMSE on all ancient DNA effect sizes
        RMSE <- sqrt(mean((dat_rf_test$Predicted - dat_rf_test$label)^2))
        grad_RFpreds[ID,dataset] <- RMSE
        ### on Ancient 1 only
        RMSE <- sqrt(mean((dat_rf_test[dat_rf_test$DNA == "ancient 1", "Predicted"] - dat_rf_test[dat_rf_test$DNA == "ancient 1", "label"])^2))
        grad_RFpreds_a1[ID,dataset] <- RMSE
        ### on Ancient 2 only
        RMSE <- sqrt(mean((dat_rf_test[dat_rf_test$DNA == "ancient 2", "Predicted"] - dat_rf_test[dat_rf_test$DNA == "ancient 2", "label"])^2))
        grad_RFpreds_a2[ID,dataset] <- RMSE
        ### on Ancient 3 only
        RMSE <- sqrt(mean((dat_rf_test[dat_rf_test$DNA == "ancient 3", "Predicted"] - dat_rf_test[dat_rf_test$DNA == "ancient 3", "label"])^2))
        grad_RFpreds_a3[ID,dataset] <- RMSE
        #################### //
        ## Correlation between reference and predictions --> We want it high
        COR <- cor(dat_rf_test$Predicted, dat_rf_test$label, method = "pearson")
        #lm.mod <- summary(lm(dat_rf_test$Predicted ~ dat_rf_test$label - 1))
        grad_RFpearson[ID,dataset] <- COR
        ### on Ancient 1 only
        COR <- cor(dat_rf_test[dat_rf_test$DNA == "ancient 1", "Predicted"], dat_rf_test[dat_rf_test$DNA == "ancient 1", "label"], method = "pearson")
        #lm.mod <- summary(lm(dat_rf_test[dat_rf_test$DNA == "ancient 1", "Predicted"] ~ 0 + dat_rf_test[dat_rf_test$DNA == "ancient 1", "label"]))
        grad_RFpearson_a1[ID,dataset] <- COR
        ### on Ancient 2 only
        COR <- cor(dat_rf_test[dat_rf_test$DNA == "ancient 2", "Predicted"], dat_rf_test[dat_rf_test$DNA == "ancient 2", "label"], method = "pearson")
        #lm.mod <- summary(lm(dat_rf_test[dat_rf_test$DNA == "ancient 2", "Predicted"] ~ 0 + dat_rf_test[dat_rf_test$DNA == "ancient 2", "label"]))
        grad_RFpearson_a2[ID,dataset] <- COR
        ### on Ancient 3 only
        COR <- cor(dat_rf_test[dat_rf_test$DNA == "ancient 3", "Predicted"], dat_rf_test[dat_rf_test$DNA == "ancient 3", "label"], method = "pearson")
        #lm.mod <- summary(lm(dat_rf_test[dat_rf_test$DNA == "ancient 3", "Predicted"] ~ 0 + dat_rf_test[dat_rf_test$DNA == "ancient 3", "label"]))
        grad_RFpearson_a3[ID,dataset] <- COR
        #################### //
      }
      
      ##
      message(paste0(cpt, "/", length(all_methods$IDs), ": ", ID))
      cpt <- cpt + 1
    }
    ## save the incremented metrics after each run
    # permanova
    saveRDS(init_grad_Fstat, paste0("gradient_init_grad_Fstat.rds"))
    saveRDS(adna_grad_Fstat, paste0("gradient_adna_grad_Fstat.rds"))
    saveRDS(init_grad_R2, paste0("gradient_init_grad_R2.rds"))
    saveRDS(adna_grad_R2, paste0("gradient_adna_grad_R2.rds"))
    #
    saveRDS(adna_dna_Fstat, paste0("gradient_adna_dna_Fstat.rds"))
    saveRDS(adna_dna_R2,    paste0("gradient_adna_dna_R2.rds"))
    
    # betadisper (aDNA only)
    saveRDS(adna_dna_betF, paste0("gradient_adna_dna_betF.rds"))
    saveRDS(corr_bet_gradXrich, paste0("gradient_adna_corr_bet_gradXrich.rds"))
    saveRDS(adna_dnaXgrad_betF, paste0("gradient_adna_dnaXgrad_betF.rds"))
    
    # KNN crosss validation scores
    saveRDS(grad_KNNinitRMSE, paste0("gradient_grad_KNNinitRMSE.rds"))
    saveRDS(grad_KNNadnaRMSE, paste0("gradient_grad_KNNadnaRMSE.rds"))
    saveRDS(grad_KNNinitR2, paste0("gradient_grad_KNNinitR2.rds"))
    saveRDS(grad_KNNadnaR2, paste0("gradient_grad_KNNadnaR2.rds"))
    ## KNN transfer rmse
    saveRDS(grad_KNNpreds, paste0("gradient_grad_KNNpreds_RMSE.rds"))
    saveRDS(grad_KNNpreds_a1, paste0("gradient_grad_KNNpreds_RMSE_a1.rds"))
    saveRDS(grad_KNNpreds_a2, paste0("gradient_grad_KNNpreds_RMSE_a2.rds"))
    saveRDS(grad_KNNpreds_a3, paste0("gradient_grad_KNNpreds_RMSE_a3.rds"))
    ## KNN transfer R2
    saveRDS(grad_KNNpearson, paste0("gradient_grad_KNNpreds_R2.rds"))
    saveRDS(grad_KNNpearson_a1, paste0("gradient_grad_KNNpreds_R2_a1.rds"))
    saveRDS(grad_KNNpearson_a2, paste0("gradient_grad_KNNpreds_R2_a2.rds"))
    saveRDS(grad_KNNpearson_a3, paste0("gradient_grad_KNNpreds_R2_a3.rds"))
    
    # RF crosss validation scores
    saveRDS(grad_RFinitRMSE, paste0("gradient_grad_RFinitRMSE.rds"))
    saveRDS(grad_RFadnaRMSE, paste0("gradient_grad_RFadnaRMSE.rds"))
    saveRDS(grad_RFinitR2, paste0("gradient_grad_RFinitR2.rds"))
    saveRDS(grad_RFadnaR2, paste0("gradient_grad_RFadnaR2.rds"))
    ## RF transfer rmse
    saveRDS(grad_RFpreds, paste0("gradient_grad_RFpreds_RMSE.rds"))
    saveRDS(grad_RFpreds_a1, paste0("gradient_grad_RFpreds_RMSE_a1.rds"))
    saveRDS(grad_RFpreds_a2, paste0("gradient_grad_RFpreds_RMSE_a2.rds"))
    saveRDS(grad_RFpreds_a3, paste0("gradient_grad_RFpreds_RMSE_a3.rds"))
    ## RF transfer R2
    saveRDS(grad_RFpearson, paste0("gradient_grad_RFpreds_R2.rds"))
    saveRDS(grad_RFpearson_a1, paste0("gradient_grad_RFpreds_R2_a1.rds"))
    saveRDS(grad_RFpearson_a2, paste0("gradient_grad_RFpreds_R2_a2.rds"))
    saveRDS(grad_RFpearson_a3, paste0("gradient_grad_RFpreds_R2_a3.rds"))
    
    
    # limited plot for init
    if (tab == "init") {
      all_scores <- cbind(all_methods[,1:4], 
                          `Gradient separation (F-stat)` = init_grad_Fstat[,dataset],
                          `KNN cv rmse`        = grad_KNNinitRMSE[,dataset],
                          `KNN cv pearson cor` = grad_KNNinitR2[,dataset],
                          `RF cv rmse`        = grad_RFinitRMSE[,dataset],
                          `RF cv pearson cor` = grad_RFinitR2[,dataset])
      
      all_scores <- all_scores[order(all_scores$`KNN cv rmse`, decreasing = T),]
      ## 100 best 
      df <- all_scores[c(1:100),]
      df <- reshape2::melt(df)
      
      ggplot(df, aes(y = IDs, x = value, group = variable, fill = variable)) + 
        geom_col(show.legend = FALSE) + 
        scale_y_discrete(limits = df$IDs[order(df[df$variable == "KNN cv rmse","value"], decreasing = T)]) + 
        facet_wrap(~ variable, scale = "free_x", ncol = 5) + 
        scale_fill_brewer(palette="Set2") + 
        xlab(element_blank()) + ylab(element_blank()) +
        theme_light()
      
      ggsave(paste0(path.exp, "03_ranking_norm_beta_ord_", tab, "_cond", dataset, "_run", run, ".pdf"), width = 11, height = 12)
    }
    # more for aDNA
    if (tab == "adna") {
      all_scores <- cbind(all_methods[,1:4], 
                          `Gradient separation (F-stat)` = adna_grad_Fstat[,dataset],
                          `DNA states separation (F-stat)` = adna_dna_Fstat[,dataset],
                          `Diff. DNA states betadisp (F-stat)` = adna_dna_betF[,dataset],
                          `Diff. Gradient betadisp (F-stat)` = adna_dnaXgrad_betF[,dataset],
                          `Gradient signal to DNA noise ratio` = sqrt(adna_grad_Fstat[,dataset] / (1 + adna_dna_Fstat[,dataset])),
                          `Cumulated diff. betadispersion` = adna_dnaXgrad_betF[,dataset] + adna_dna_betF[,dataset],
                          `Correlation betadisp grad-aDNA` = corr_bet_gradXrich[,dataset],
                          `KNN cv rmse` = grad_KNNadnaRMSE[,dataset],
                          `KNN cv pearson cor` = grad_KNNadnaR2[,dataset],
                          `KNN transfer rmse` = grad_KNNpreds[,dataset],
                          `RF cv rmse` = grad_RFadnaRMSE[,dataset],
                          `RF cv pearson cor` = grad_RFadnaR2[,dataset],
                          `RF transfer rmse` = grad_RFpreds[,dataset])
      
      all_scores <- all_scores[,!colnames(all_scores) %in% c("Diff. DNA states betadisp (F-stat)", "Diff. Gradient betadisp (F-stat)")] ##export but no plotting Diff in betadisp
      
      all_scores <- all_scores[order(all_scores$`KNN transfer rmse`, decreasing = T),]
      
      df <- all_scores[c(1:100),]
      df <- reshape2::melt(df)
      
      ggplot(df, aes(y = IDs, x = value, group = variable, fill = variable)) + 
        geom_col(show.legend = FALSE) + 
        scale_y_discrete(limits = df$IDs[order(df[df$variable == "KNN transfer rmse","value"], decreasing = T)]) + 
        facet_wrap(~ variable, scale = "free_x", ncol = 11) + 
        scale_fill_brewer(palette="Paired") + 
        xlab(element_blank()) + ylab(element_blank()) +
        theme_light()
      
      ggsave(paste0(path.exp, "03_ranking_norm_beta_ord_", tab, "_cond", dataset, "_run", run, ".pdf"), width = 22.5, height = 12)
    }
    
    ## save the metadata and asv objects
    saveRDS(met, paste0(path.exp, "met_", tab, "_cond", dataset, "_run", run, ".rds"))
    saveRDS(asv, paste0(path.exp, "asv_", tab, "_cond", dataset, "_run", run, ".rds"))
    
    ######################################################################### //
    # 9. Closer look at 10 best + 10 worst method combination ####
    
    if (tab == "adna") {
      # get the right objects
      met <- readRDS(paste0(path.exp, "met_", tab, "_cond", dataset, "_run", run, ".rds"))
      met_init <- readRDS(paste0(path.exp, "met_init_cond", dataset, "_run", run, ".rds"))
      
      df <- all_scores[c(1:10,(nrow(all_scores)-9):nrow(all_scores)),]
      df <- df[order(df$`KNN transfer rmse`, decreasing = F),]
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
        #ax2com <- colnames(tmp_bet)[grep(ID, colnames(tmp_bet))][2]
        # get only the position on the gradient where multiple samples are there
        xx <- as.numeric(names(table(tmp_bet$gradient)[table(tmp_bet$gradient) >1]))
        tmp_bet <- tmp_bet[tmp_bet$gradient %in% xx,]
        p_bet <- ggplot(tmp_bet, aes(x = normRich, y = get(ax1dna))) +
          stat_smooth(method = "lm") + geom_point(aes(color = DNA)) +
          labs(y = "Distance to centroid (DNA)", x = "Normalized ASV richness") +
          scale_x_reverse() + stat_correlation(mapping = use_label(c("R", "R2","P"))) +
          theme_light() + theme(legend.position = "none")
        
        ## Ordinate both initial conditions and after aDNA simulations

        ## ordination NMDS
        if (length(grep("NMDS", ID))>0) {
          p_ord <- ggplot(tmp, aes(x = get(ax1), y = get(ax2), fill = gradient, shape = DNA)) + 
            geom_point(color = "black", stroke = 0.1, size = 2) + scale_fill_viridis_c() +  
            scale_shape_manual(values = c(`modern` = 21, `ancient 1` = 22, `ancient 2` = 23, `ancient 3` = 24)) + 
            annotate("text", label = paste0("stress: ", get(paste0("MDS_Stress_adna_", gsub("_NMDS", "", ID)))), x = -Inf + 1, y = Inf - 1, hjust = 0, vjust = 1) + 
            theme_light() + 
            labs(fill=paste0("Gradient\n(", length(unique(tmp$gradient)), " steps)"), shape="DNA (ordinations)", title = "ancient DNA") +
            xlab(print(ax1)) + ylab(print(ax2)) + 
            guides(shape = guide_legend(override.aes=list(fill = "black", size=3)))
          ## 
          p_ord_init <- ggplot(tmp_init, aes(x = get(ax1), y = get(ax2), fill = gradient)) + 
            geom_point(color = "black", stroke = 0.1, size = 2, shape = 21) + scale_fill_viridis_c() +  
            annotate("text", label = paste0("stress: ", get(paste0("MDS_Stress_init_", gsub("_NMDS", "", ID)))), x = -Inf + 1, y = Inf - 1, hjust = 0, vjust = 1) + 
            theme_light() + 
            labs(fill=paste0("Gradient\n(", length(unique(tmp$gradient)), " steps)"), title = "Modern communities") +
            xlab(print(ax1)) + ylab(print(ax2))
        } else if (length(grep("PCoA", ID))>0) {
          ## PCoA 
          p_ord <- ggplot(tmp, aes(x = get(ax1), y = get(ax2), fill = gradient, shape = DNA)) + 
            geom_point(color = "black", stroke = 0.1, size = 2) + scale_fill_viridis_c() + 
            scale_shape_manual(values = c(`modern` = 21, `ancient 1` = 22, `ancient 2` = 23, `ancient 3` = 24)) + 
            #scale_fill_brewer(palette = "Paired2") +
            xlab(paste0(ID, "1: ", get(paste0("PCOA_var_axis_adna_", gsub("_PCoA", "", ID)))[1], "%")) +
            ylab(paste0(ID, "2: ", get(paste0("PCOA_var_axis_adna_", gsub("_PCoA", "", ID)))[2], "%")) +
            theme_light() + 
            labs(fill=paste0("Gradient\n(", length(unique(tmp$gradient)), " steps)"), shape="DNA (ordinations)", title = "ancient DNA") +
            guides(shape = guide_legend(override.aes=list(fill = "black", size=3)))
          ##
          p_ord_init <- ggplot(tmp_init, aes(x = get(ax1), y = get(ax2), fill = gradient)) + 
            geom_point(color = "black", stroke = 0.1, size = 2, shape = 21) + scale_fill_viridis_c() + 
            scale_shape_manual(values = c(`modern` = 21, `ancient 1` = 22, `ancient 2` = 23, `ancient 3` = 24)) + 
            #scale_fill_brewer(palette = "Paired2") +
            xlab(paste0(ID, "1: ", get(paste0("PCOA_var_axis_init_", gsub("_PCoA", "", ID)))[1], "%")) +
            ylab(paste0(ID, "2: ", get(paste0("PCOA_var_axis_init_", gsub("_PCoA", "", ID)))[2], "%")) +
            theme_light() + 
            labs(fill=paste0("Gradient\n(", length(unique(tmp$gradient)), " steps)"), title = "Modern communities") 
        } else {
          p_ord <- ggplot(tmp, aes(x = get(ax1), y = get(ax2), fill = gradient, shape = DNA)) + 
            geom_point(color = "black", stroke = 0.1, size = 2) + scale_fill_viridis_c() + 
            scale_shape_manual(values = c(`modern` = 21, `ancient 1` = 22, `ancient 2` = 23, `ancient 3` = 24)) + 
            #scale_fill_brewer(palette = "Paired2") +
            xlab(print(ax1)) + ylab(print(ax2)) +
            theme_light() + 
            labs(fill=paste0("Gradient\n(", length(unique(tmp$gradient)), " steps)"), shape="DNA (ordinations)", title = "ancient DNA") +
            guides(shape = guide_legend(override.aes=list(fill = "black", size=3)))
          p_ord_init <- ggplot(tmp_init, aes(x = get(ax1), y = get(ax2), fill = gradient)) + 
            geom_point(color = "black", stroke = 0.1, size = 2, shape = 21) + scale_fill_viridis_c() + 
            #scale_fill_brewer(palette = "Paired2") +
            xlab(print(ax1)) + ylab(print(ax2)) +
            theme_light() + 
            labs(fill=paste0("Gradient\n(", length(unique(tmp$gradient)), " steps)"), title = "Modern communities")
        }
        
        ## distances within/between clusters
        met_dist_dist <- vegdist(tmp[,c(ax1, ax1)], method = "euc")
        #alld <- harrietr::melt_dist(as.matrix(met_dist_dist))
        alld <- data.frame(broom::tidy(met_dist_dist))
        p_dist_list <- list()
        vars <- c("DNA") ## "gradient" does not work here ;) but keep the loop as is.
        for (i in 1:length(vars)) {
          var <- vars[i]
          pairs <- data.frame(s1 = tmp[as.character(alld[,1]),var], 
                              s2 = tmp[as.character(alld[,2]),var], stringsAsFactors = F)
          intra <- which(pairs$s1 == pairs$s2)
          inter <- which(pairs$s1 != pairs$s2)
          titl <- c(paste0("DNA states F-stat: ", round(adna_dna_Fstat[ID,dataset], 2)))[i]
          alld$s1 <- pairs$s1
          alld$s2 <- pairs$s2
          alld$inter_intra <- NA
          alld$inter_intra[intra] <- 'Intra group'
          alld$inter_intra[inter] <- 'Inter group'
          p_dist_list[[i]] <- ggplot(alld, aes(x=distance, fill=inter_intra)) + 
            geom_density(alpha=0.6) + #xlim(c(0,1)) + 
            scale_fill_brewer(palette = "Set2") + 
            annotate("text", label = paste0("Gradient F-stat: ", round(adna_grad_Fstat[ID,dataset], 2), ' (not shown)'), x = Inf, y = Inf, hjust = 1.03, vjust = 1.2) +
            annotate("text", label = titl, x = Inf, y = Inf, hjust = 1.03, vjust = 3) + 
            annotate("text", label = "Intra group", colour = brewer.pal(5, "Set2")[2], x = Inf, y = Inf, hjust = 1.1, vjust = 5) + 
            annotate("text", label = "Inter group", colour = brewer.pal(5, "Set2")[1], x = Inf, y = Inf, hjust = 1.1, vjust = 7) + 
            theme_light() + theme(legend.position = "none") + 
            labs(fill = "Distances") + xlab("Euc. distances") + ylab("Density")
        }
        
        ## KNN predictions // have to redo it.
        ### KNN classification scores from ordination // Training on modern to predict on ancient.
        dat_knn <- data.frame(cbind(label = tmp$gradient, DNA = tmp$DNA, tmp[,grep(ID, colnames(tmp))]), stringsAsFactors = F)
        dat_knn_train <- dat_knn[dat_knn$DNA == "modern",c(1,3,4)]
        dat_knn_test <- dat_knn[dat_knn$DNA != "modern",c(1,3,4)]
        knnFit <- train(label ~ ., data = dat_knn_train, method = "knn", trControl = ctrl_knn, tuneLength = 3)
        dat_knn[dat_knn$DNA != "modern", "Predictions"] <- dat_knn_test$Predictions <- predict(knnFit, dat_knn_test)
        dat_knn[dat_knn$DNA == "modern", "Predictions"] <- dat_knn[dat_knn$DNA == "modern", "label"]
        
        dat_knn$Error <- dat_knn$Predictions - dat_knn$label
        
        ### RMSE as a function of DNA state
        RMSE.knn.1 <- sqrt(mean((dat_knn[dat_knn$DNA == "ancient 1", "Predictions"] - dat_knn[dat_knn$DNA == "ancient 1", "label"])^2))
        RMSE.knn.2 <- sqrt(mean((dat_knn[dat_knn$DNA == "ancient 2", "Predictions"] - dat_knn[dat_knn$DNA == "ancient 2", "label"])^2))
        RMSE.knn.3 <- sqrt(mean((dat_knn[dat_knn$DNA == "ancient 3", "Predictions"] - dat_knn[dat_knn$DNA == "ancient 3", "label"])^2))
        
        df.rmse <- data.frame(DNA = c("ancient 1", "ancient 2", "ancient 3"),
                              RMSE = c(RMSE.knn.1, RMSE.knn.2, RMSE.knn.3))
        # barplot RMSE as function of DNA state
        p_rmse_knn <- ggplot(df.rmse, aes(x = DNA, y = RMSE, fill = DNA)) + 
          geom_col() + 
          scale_fill_manual(values = c(`ancient 1` = scales::hue_pal()(4)[2], `ancient 2` = scales::hue_pal()(4)[3], `ancient 3` = scales::hue_pal()(4)[4])) + 
          labs(fill = "RF transfer") + 
          theme_light() + xlab("DNA") +
          theme(legend.position = "none", axis.text.x = element_blank())
        
        ### Pearson correlation as a function of DNA state
        COR.knn.1 <- cor(dat_knn[dat_knn$DNA == "ancient 1", "Predictions"], dat_knn[dat_knn$DNA == "ancient 1", "label"], method = "pearson")
        COR.knn.2 <- cor(dat_knn[dat_knn$DNA == "ancient 2", "Predictions"], dat_knn[dat_knn$DNA == "ancient 2", "label"], method = "pearson")
        COR.knn.3 <- cor(dat_knn[dat_knn$DNA == "ancient 3", "Predictions"], dat_knn[dat_knn$DNA == "ancient 3", "label"], method = "pearson")
        
        df.cor <- data.frame(DNA = c("ancient 1", "ancient 2", "ancient 3"),
                             Correlation = c(COR.knn.1, COR.knn.2, COR.knn.3))
        # barplot RMSE as function of DNA state
        p_corr_knn <- ggplot(df.cor, aes(x = DNA, y = Correlation, fill = DNA)) + 
          geom_col() + 
          scale_fill_manual(values = c(`ancient 1` = scales::hue_pal()(4)[2], `ancient 2` = scales::hue_pal()(4)[3], `ancient 3` = scales::hue_pal()(4)[4])) + 
          labs(fill = "RF transfer") + 
          theme_light() + xlab("DNA") + ylab("Pearson correlation") + 
          theme(legend.position = "none", axis.text.x = element_blank())
        
        
        # Violin plot of Error distribution as a function of DNA state
        my_comparisons <- list( c("ancient 1", "ancient 2"), c("ancient 1", "ancient 3"), c("ancient 2", "ancient 3") )
        symnum.args <- list(cutpoints = c(0, 0.001, 0.01, 0.05, Inf), symbols = c("***", "**", "*", "ns"))
        df_class <- dat_knn[dat_knn$DNA != "modern", c("DNA", "Error")]
        p_class <- ggplot(df_class, aes(x = DNA, y = Error, fill = DNA)) + 
          geom_hline(yintercept=0, linetype = "dashed", color="black") + 
          geom_violin(alpha=.5) + geom_jitter(size = .3, width = .3) + scale_fill_manual(values = c(`ancient 1` = scales::hue_pal()(4)[2], `ancient 2` = scales::hue_pal()(4)[3], `ancient 3` = scales::hue_pal()(4)[4])) + 
          labs(fill = "KNN transfer", y = "Error (pred. - ref.)") + 
          stat_summary(fun.data=data_summary, geom="pointrange", color="red", size = .2) +
          stat_compare_means(comparisons = my_comparisons, label = "p.signif", symnum.args = symnum.args, vjust = 1.1) + 
          theme_light() + xlab("DNA") + 
          theme(legend.position = "none", axis.text.x = element_blank())
        
        # Linear model  
        dat_knn_lm <- subset(dat_knn, dat_knn$DNA != "modern")
        p_lm <- ggplot(dat_knn_lm, aes(x = label, y = Predictions, color = DNA)) + 
          geom_abline(slope=1, linetype = "dashed", color="black") + 
          stat_smooth(method = "lm", se = F) + geom_point() + 
          scale_color_manual(values = c(`ancient 1` = scales::hue_pal()(4)[2], `ancient 2` = scales::hue_pal()(4)[3], `ancient 3` = scales::hue_pal()(4)[4])) + 
          stat_correlation(mapping = use_label(c("R2", "P")), vstep = .1, size = 2.5) + 
          ### when with correlation coeficient, ie "R" in use_label, it sometimes throw an error
          xlab("Reference") + ylab("Prediction") + 
          theme_light() + 
          xlim(c(min(c(dat_knn$label, dat_knn$Predictions)), max(c(dat_knn$label, dat_knn$Predictions)))) + 
          ylim(c(min(c(dat_knn$label, dat_knn$Predictions)), max(c(dat_knn$label, dat_knn$Predictions)))) + 
          labs(color = "DNA (other plots)") + guides(color = guide_legend(override.aes=list(size=3)))
        
        
        (p_ord_init / p_ord | p_bet / p_dist_list[[1]] / p_lm / (p_rmse_knn + p_corr_knn + p_class + plot_layout(widths = c(1,1,2))) ) + plot_layout(guides = "collect", widths = c(1,.8)) + plot_annotation(tag_levels = "A")
        ggsave(paste0(path.exp, "04_summary_plot_", tab, "_cond", dataset, "_run", run, "_",cpt,"_",ID, ".pdf"), width = 10, height = 10)
        cpt <- cpt + 1
        
      }
    }  
    ######################################################################### //
    # 10. CV for initial conditions + aDNA // then transfer accuracy (aDNA only) based on normalized asv tables, RF ####
    
    cpt <- 1
    if (tab == "init") {
      for (norm in norms) {
        message("ASV-based RF and KNN cv and predictions for init")
        ## CV on ASV matrices for initial conditions scores
        if (norm != "raw") dat_cv <- data.frame(get(paste0("asv_init_", dataset, "run",run, norm)))
        if (norm == "raw") dat_cv <- data.frame(asv_init)
        dat_cv$label <- met_init$gradient
        # RF 
        #ctrl <- trainControl(method="repeatedcv", p = 0.6, repeats = 10, seeds = seeds) # 60%-40% training/testing
        grid_rf <- expand.grid(mtry= c(floor(ncol(dat_cv) / 12), floor(ncol(dat_cv) / 6), floor(ncol(dat_cv) / 3), floor(ncol(dat_cv) / 2) ))
        rfFit <- train(label ~ ., data = dat_cv, method = "rf", trControl = ctrl_rf, tuneGrid = grid_rf)
        ## collecting CV rmse
        rmse_rf_cv_init[norm,dataset] <- rfFit$results[rownames(rfFit$bestTune),"RMSE"]
        
        # KNN
        knnFit <- train(label ~ ., data = dat_cv, method = "knn", trControl = ctrl_knn, tuneLength = 3)
        ## collecting CV accuracy
        rmse_knn_cv_init[norm,dataset] <- knnFit$results[rownames(knnFit$bestTune),"RMSE"]
        
        message(paste0(tab, ": ", cpt, "/", length(norms), " - ", norm))
        cpt <- cpt + 1
      }
    }
    if (tab == "adna") { 
      for (norm in norms) {
        message("ASV-based RF and KNN cv and predictions for aDNA")
        if (norm != "raw") dat_ml <- data.frame(get(paste0("asv_adna_", dataset, "run",run, norm)))
        if (norm == "raw") dat_ml <- data.frame(asv_adna)
        #dat_counts <- dat_ml ## just counts
        dat_ml$label <- met_adna$gradient ## adding the gradient values
        dat_ml$DNA <- met_adna$DNA
        dat_cv <- dat_ml[,1:(ncol(dat_ml)-1)] ## to remove the DNA column for cross validation
        
        ### RF cross-validation first
        grid_rf <- expand.grid(mtry= c(floor(ncol(dat_cv) / 12), floor(ncol(dat_cv) / 6), floor(ncol(dat_cv) / 3), floor(ncol(dat_cv) / 2) ))
        rfFit <- train(label ~ ., data = dat_cv, method = "rf", trControl = ctrl_rf, tuneGrid = grid_rf)
        ## collecting CV rmse
        rmse_rf_cv_adna[norm,dataset] <- rfFit$results[rownames(rfFit$bestTune),"RMSE"]
        ### KNN cross-validation first
        knnFit <- train(label ~ ., data = dat_cv, method = "knn", trControl = ctrl_knn, tuneLength = 3)
        ## collecting CV rmse
        rmse_knn_cv_adna[norm,dataset] <- knnFit$results[rownames(knnFit$bestTune),"RMSE"]
        
        ## RF transfer (regressions) scores from asv tables // Training on modern to predict on ancient.
        dat_train <- dat_ml[dat_ml$DNA == "modern",c(1:(ncol(dat_ml)-1))]
        dat_test  <- dat_ml[dat_ml$DNA != "modern",c(1:(ncol(dat_ml)-1))]
        grid_rf <- expand.grid(mtry= c(floor(ncol(dat_train) / 12), floor(ncol(dat_train) / 6), floor(ncol(dat_train) / 3), floor(ncol(dat_train) / 2) ))
        rfFit <- train(label ~ ., data = dat_train, method = "rf", trControl = ctrl_rf, tuneGrid = grid_rf)
        dat_ml[dat_ml$DNA != "modern", "Predictions"] <- dat_test$Predictions <- predict(rfFit, dat_test)
        dat_ml[dat_ml$DNA == "modern", "Predictions"] <- dat_ml[dat_ml$DNA == "modern", "label"]
        dat_ml$Error <- dat_ml$label - dat_ml$Predictions
        ### overall RMSE
        RMSE.rf <- sqrt(mean((dat_ml[dat_ml$DNA != "modern", "Predictions"] - dat_ml[dat_ml$DNA != "modern", "label"])^2))
        ### RMSE as a function of DNA state
        RMSE.rf.1 <- sqrt(mean((dat_ml[dat_ml$DNA == "ancient 1", "Predictions"] - dat_ml[dat_ml$DNA == "ancient 1", "label"])^2))
        RMSE.rf.2 <- sqrt(mean((dat_ml[dat_ml$DNA == "ancient 2", "Predictions"] - dat_ml[dat_ml$DNA == "ancient 2", "label"])^2))
        RMSE.rf.3 <- sqrt(mean((dat_ml[dat_ml$DNA == "ancient 3", "Predictions"] - dat_ml[dat_ml$DNA == "ancient 3", "label"])^2))
        
        df.rmse <- data.frame(DNA = c("ancient 1", "ancient 2", "ancient 3"),
                              RMSE = c(RMSE.rf.1, RMSE.rf.2, RMSE.rf.3))
        
        # barplot RMSE as function of DNA state
        p_rmse_rf <- ggplot(df.rmse, aes(x = DNA, y = RMSE, fill = DNA)) + 
          geom_col() + 
          scale_fill_manual(values = c(`ancient 1` = scales::hue_pal()(4)[2], `ancient 2` = scales::hue_pal()(4)[3], `ancient 3` = scales::hue_pal()(4)[4])) + 
          labs(fill = "DNA state") + 
          theme_light() + xlab("DNA state") +
          guides(color = guide_legend(override.aes=list(size=3, shape = 16))) + 
          theme(axis.text.x = element_blank())
        
        ### overall Pearson correlation
        COR.rf <- cor(dat_ml[dat_ml$DNA != "modern", "Predictions"], dat_ml[dat_ml$DNA != "modern", "label"])
        ### Pearson correlation as a function of DNA state
        COR.rf.1 <- cor(dat_ml[dat_ml$DNA == "ancient 1", "Predictions"], dat_ml[dat_ml$DNA == "ancient 1", "label"], method = "pearson")
        COR.rf.2 <- cor(dat_ml[dat_ml$DNA == "ancient 2", "Predictions"], dat_ml[dat_ml$DNA == "ancient 2", "label"], method = "pearson")
        COR.rf.3 <- cor(dat_ml[dat_ml$DNA == "ancient 3", "Predictions"], dat_ml[dat_ml$DNA == "ancient 3", "label"], method = "pearson")
        
        df.cor <- data.frame(DNA = c("ancient 1", "ancient 2", "ancient 3"),
                             Correlation = c(COR.rf.1, COR.rf.2, COR.rf.3))
        
        # barplot RMSE as function of DNA state
        p_cor_rf <- ggplot(df.cor, aes(x = DNA, y = Correlation, fill = DNA)) + 
          geom_col() + 
          scale_fill_manual(values = c(`ancient 1` = scales::hue_pal()(4)[2], `ancient 2` = scales::hue_pal()(4)[3], `ancient 3` = scales::hue_pal()(4)[4])) + 
          labs(fill = "RF transfer") + 
          theme_light() + xlab("DNA state") +
          theme(legend.position = "none", axis.text.x = element_blank())
        
        
        # Linear model  
        dat_ml_lm <- subset(dat_ml, dat_ml$DNA != "modern")
        p_lm <- ggplot(dat_ml_lm, aes(x = label, y = Predictions, color = DNA)) + 
          geom_abline(slope=1, linetype = "dashed", color="black") + 
          stat_smooth(method = "lm", se = F) + geom_point() + 
          scale_color_manual(values = c(`ancient 1` = scales::hue_pal()(4)[2], `ancient 2` = scales::hue_pal()(4)[3], `ancient 3` = scales::hue_pal()(4)[4])) + 
          stat_correlation(mapping = use_label(c("R2", "P"))) + # removing "R"
          xlab("Reference") + ylab("Prediction") + 
          theme_light() + 
          xlim(c(min(c(dat_ml_lm$label, dat_ml_lm$Predictions)), max(c(dat_ml_lm$label, dat_ml_lm$Predictions)))) + 
          ylim(c(min(c(dat_ml_lm$label, dat_ml_lm$Predictions)), max(c(dat_ml_lm$label, dat_ml_lm$Predictions)))) + 
          theme(legend.position = "none")
        
        # violin plot Error distribution as a function of DNA state
        my_comparisons <- list( c("ancient 1", "ancient 2"), c("ancient 1", "ancient 3"), c("ancient 2", "ancient 3") )
        symnum.args <- list(cutpoints = c(0, 0.001, 0.01, 0.05, Inf), symbols = c("***", "**", "*", "ns"))
        df_class <- dat_ml[dat_ml$DNA != "modern", c("DNA", "Error")]
        p_class <- ggplot(df_class, aes(x = DNA, y = Error, fill = DNA)) + 
          geom_hline(yintercept=0, linetype = "dashed", color="black") + 
          geom_violin(alpha=.5) + geom_jitter(size = .3, width = .3) + scale_fill_manual(values = c(`ancient 1` = scales::hue_pal()(4)[2], `ancient 2` = scales::hue_pal()(4)[3], `ancient 3` = scales::hue_pal()(4)[4])) + 
          labs(fill = "KNN transfer", y = "Error\n(prediction - reference)") + 
          stat_summary(fun.data=data_summary, geom="pointrange", color="red") +
          stat_compare_means(comparisons = my_comparisons, label = "p.signif", symnum.args = symnum.args, vjust = 1.2) + 
          theme_light() + xlab("DNA state") + 
          theme(legend.position = "none")
        
        ## plotting 
        p_lm + (p_rmse_rf + p_cor_rf) + p_class + plot_layout(guides = 'collect') + plot_annotation(title = paste0("RF regression based on ASV table (", norm,")"), tag_levels = "A")
        ggsave(paste0(path.exp, "05_RF_based_classif_", norm, "_cond", dataset, "_run", run, ".pdf"), width = 13.5, height = 4)
        
        ## and keeping scores for all adna samples
        rmse_rf_asv[norm, dataset] <- RMSE.rf
        # and per DNA states
        rmse_rf_asv_a1[norm, dataset] <- RMSE.rf.1
        rmse_rf_asv_a2[norm, dataset] <- RMSE.rf.2
        rmse_rf_asv_a3[norm, dataset] <- RMSE.rf.3
        
        #### pearson correlation
        corr_rf_asv[norm, dataset] <- COR.rf
        # and per DNA states
        corr_rf_asv_a1[norm, dataset] <- COR.rf.1
        corr_rf_asv_a2[norm, dataset] <- COR.rf.2
        corr_rf_asv_a3[norm, dataset] <- COR.rf.3
        
        
        ## KNN transfer (regressions) scores from asv tables // Training on modern to predict on ancient.
        dat_train <- dat_ml[dat_ml$DNA == "modern",c(1:(ncol(dat_ml)-1))]
        dat_test  <- dat_ml[dat_ml$DNA != "modern",c(1:(ncol(dat_ml)-1))]
        knnFit <- train(label ~ ., data = dat_train, method = "knn", trControl = ctrl_knn, , tuneLength = 3)
        dat_ml[dat_ml$DNA != "modern", "Predictions"] <- dat_test$Predictions <- predict(knnFit, dat_test)
        dat_ml[dat_ml$DNA == "modern", "Predictions"] <- dat_ml[dat_ml$DNA == "modern", "label"]
        dat_ml$Error <- dat_ml$label - dat_ml$Predictions
        ### overall RMSE
        RMSE.knn <- sqrt(mean((dat_ml[dat_ml$DNA != "modern", "Predictions"] - dat_ml[dat_ml$DNA != "modern", "label"])^2))
        ### RMSE as a function of DNA state
        RMSE.knn.1 <- sqrt(mean((dat_ml[dat_ml$DNA == "ancient 1", "Predictions"] - dat_ml[dat_ml$DNA == "ancient 1", "label"])^2))
        RMSE.knn.2 <- sqrt(mean((dat_ml[dat_ml$DNA == "ancient 2", "Predictions"] - dat_ml[dat_ml$DNA == "ancient 2", "label"])^2))
        RMSE.knn.3 <- sqrt(mean((dat_ml[dat_ml$DNA == "ancient 3", "Predictions"] - dat_ml[dat_ml$DNA == "ancient 3", "label"])^2))
        
        df.rmse <- data.frame(DNA = c("ancient 1", "ancient 2", "ancient 3"),
                              RMSE = c(RMSE.knn.1, RMSE.knn.2, RMSE.knn.3))
        
        # barplot RMSE as function of DNA state
        p_rmse_knn <- ggplot(df.rmse, aes(x = DNA, y = RMSE, fill = DNA)) + 
          geom_col() + 
          scale_fill_manual(values = c(`ancient 1` = scales::hue_pal()(4)[2], `ancient 2` = scales::hue_pal()(4)[3], `ancient 3` = scales::hue_pal()(4)[4])) + 
          labs(fill = "DNA state") + 
          theme_light() + xlab("DNA state") +
          guides(color = guide_legend(override.aes=list(size=3, shape = 16))) + 
          theme(axis.text.x = element_blank())
        
        ### overall Pearson correlation
        COR.knn <- cor(dat_ml[dat_ml$DNA != "modern", "Predictions"], dat_ml[dat_ml$DNA != "modern", "label"])
        ### Pearson correlation as a function of DNA state
        COR.knn.1 <- cor(dat_ml[dat_ml$DNA == "ancient 1", "Predictions"], dat_ml[dat_ml$DNA == "ancient 1", "label"], method = "pearson")
        COR.knn.2 <- cor(dat_ml[dat_ml$DNA == "ancient 2", "Predictions"], dat_ml[dat_ml$DNA == "ancient 2", "label"], method = "pearson")
        COR.knn.3 <- cor(dat_ml[dat_ml$DNA == "ancient 3", "Predictions"], dat_ml[dat_ml$DNA == "ancient 3", "label"], method = "pearson")
        
        df.cor <- data.frame(DNA = c("ancient 1", "ancient 2", "ancient 3"),
                             Correlation = c(COR.knn.1, COR.knn.2, COR.knn.3))
        
        # barplot RMSE as function of DNA state
        p_cor_knn <- ggplot(df.cor, aes(x = DNA, y = Correlation, fill = DNA)) + 
          geom_col() + 
          scale_fill_manual(values = c(`ancient 1` = scales::hue_pal()(4)[2], `ancient 2` = scales::hue_pal()(4)[3], `ancient 3` = scales::hue_pal()(4)[4])) + 
          labs(fill = "KNN transfer") + 
          theme_light() + xlab("DNA state") + ylab("Pearson correlation") + 
          theme(legend.position = "none", axis.text.x = element_blank())
        
        
        # Linear model  
        dat_ml_lm <- subset(dat_ml, dat_ml$DNA != "modern")
        p_lm <- ggplot(dat_ml_lm, aes(x = label, y = Predictions, color = DNA)) + 
          geom_abline(slope=1, linetype = "dashed", color="black") + 
          stat_smooth(method = "lm", se = F) + geom_point() + 
          scale_color_manual(values = c(`ancient 1` = scales::hue_pal()(4)[2], `ancient 2` = scales::hue_pal()(4)[3], `ancient 3` = scales::hue_pal()(4)[4])) + 
          stat_correlation(mapping = use_label(c("R2", "P"))) + ## removing "R"
          xlab("Reference") + ylab("Prediction") + 
          theme_light() + 
          xlim(c(min(c(dat_ml_lm$label, dat_ml_lm$Predictions)), max(c(dat_ml_lm$label, dat_ml_lm$Predictions)))) + 
          ylim(c(min(c(dat_ml_lm$label, dat_ml_lm$Predictions)), max(c(dat_ml_lm$label, dat_ml_lm$Predictions)))) + 
          theme(legend.position = "none")
        
        # violin plot Error distribution as a function of DNA state
        df_class <- dat_ml[dat_ml$DNA != "modern", c("DNA", "Error")]
        p_class <- ggplot(df_class, aes(x = DNA, y = Error, fill = DNA)) + 
          geom_hline(yintercept=0, linetype = "dashed", color="black") + 
          geom_violin(alpha=.5) + geom_jitter(size = .3, width = .3) + scale_fill_manual(values = c(`ancient 1` = scales::hue_pal()(4)[2], `ancient 2` = scales::hue_pal()(4)[3], `ancient 3` = scales::hue_pal()(4)[4])) + 
          labs(fill = "KNN transfer", y = "Error\n(prediction - reference)") + 
          stat_summary(fun.data=data_summary, geom="pointrange", color="red") +
          stat_compare_means(comparisons = my_comparisons, label = "p.signif", symnum.args = symnum.args, vjust = 1.2) + 
          theme_light() + xlab("DNA state") + 
          theme(legend.position = "none")
        
        ## plotting 
        p_lm + (p_rmse_knn + p_cor_knn) + p_class + plot_layout(guides = 'collect') + plot_annotation(title = paste0("KNN regression based on ASV table (", norm,")"), tag_levels = "A")
        ggsave(paste0(path.exp, "05_KNN_based_classif_", norm, "_cond", dataset, "_run", run, ".pdf"), width = 13.5, height = 4)
        
        ## and keeping scores for all adna samples
        rmse_knn_asv[norm, dataset] <- RMSE.knn
        # and per DNA states
        rmse_knn_asv_a1[norm, dataset] <- RMSE.knn.1
        rmse_knn_asv_a2[norm, dataset] <- RMSE.knn.2
        rmse_knn_asv_a3[norm, dataset] <- RMSE.knn.3
        
        #### pearson correlation
        corr_knn_asv[norm, dataset] <- COR.knn
        # and per DNA states
        corr_knn_asv_a1[norm, dataset] <- COR.knn.1
        corr_knn_asv_a2[norm, dataset] <- COR.knn.2
        corr_knn_asv_a3[norm, dataset] <- COR.knn.3
        
        message(paste0(tab, ": ", cpt, "/", length(norms), " - ", norm))
        cpt <- cpt + 1
      }
    }
    ## RF 
    saveRDS(rmse_rf_cv_init, paste0("gradient_rmse_rf_asv_cv_init.rds"))
    saveRDS(rmse_rf_cv_adna, paste0("gradient_rmse_rf_asv_cv_adna.rds"))
    #
    saveRDS(rmse_rf_asv, paste0("gradient_rmse_rf_asv_", tab,".rds"))
    saveRDS(rmse_rf_asv_a1, paste0("gradient_rmse_rf_asv_a1_", tab,".rds"))
    saveRDS(rmse_rf_asv_a2, paste0("gradient_rmse_rf_asv_a2_", tab,".rds"))
    saveRDS(rmse_rf_asv_a3, paste0("gradient_rmse_rf_asv_a3_", tab,".rds"))
    #
    saveRDS(corr_rf_asv, paste0("gradient_cor_rf_asv_", tab,".rds"))
    saveRDS(corr_rf_asv_a1, paste0("gradient_cor_rf_asv_a1_", tab,".rds"))
    saveRDS(corr_rf_asv_a2, paste0("gradient_cor_rf_asv_a2_", tab,".rds"))
    saveRDS(corr_rf_asv_a3, paste0("gradient_cor_rf_asv_a3_", tab,".rds"))
    
    ## KNN
    saveRDS(rmse_knn_cv_init, paste0("gradient_rmse_knn_asv_cv_init.rds"))
    saveRDS(rmse_knn_cv_adna, paste0("gradient_rmse_knn_asv_cv_adna.rds"))
    #
    saveRDS(rmse_knn_asv, paste0("gradient_rmse_knn_asv_", tab,".rds"))
    saveRDS(rmse_knn_asv_a1, paste0("gradient_rmse_knn_asv_a1_", tab,".rds"))
    saveRDS(rmse_knn_asv_a2, paste0("gradient_rmse_knn_asv_a2_", tab,".rds"))
    saveRDS(rmse_knn_asv_a3, paste0("gradient_rmse_knn_asv_a3_", tab,".rds"))
    #
    saveRDS(corr_knn_asv, paste0("gradient_cor_knn_asv_", tab,".rds"))
    saveRDS(corr_knn_asv_a1, paste0("gradient_cor_knn_asv_a1_", tab,".rds"))
    saveRDS(corr_knn_asv_a2, paste0("gradient_cor_knn_asv_a2_", tab,".rds"))
    saveRDS(corr_knn_asv_a3, paste0("gradient_cor_knn_asv_a3_", tab,".rds"))
  }
  ## export metadata with ordinations scores
  saveRDS(met, paste0(path.exp, "met_", tab, "_",dataset,"_run", run,".rds"))
} ## end of loop init or adna

## see other script, plotting scores.






