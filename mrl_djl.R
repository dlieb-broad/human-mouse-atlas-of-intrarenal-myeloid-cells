# mrl_djl.R

#Process mrl_05 (young kidney) and mrl_06 (old kidney) samples

# INITIALIZE TERRA/GOOGLE CLOUD - RELATED VARIABLES --------------------------------------
terra_project <- Sys.getenv('WORKSPACE_NAMESPACE')
terra_workspace <- Sys.getenv('WORKSPACE_NAME')
terra_bucket <- Sys.getenv('WORKSPACE_BUCKET')
terra_R_folder <- glue("{terra_bucket}/R")

#Copy this script from my persistent disk to the workspace bucket
system(glue("gsutil cp R_scripts/mrl_djl.R {terra_R_folder}/R_scripts"),intern=TRUE)

if (FALSE){
  #Sync analysis files from my persistent disk to the workspace bucket
  system(glue("gsutil -m rsync -r analysis/ {terra_bucket}/analysis"), intern=TRUE)
  
  #Sync R data objects from my persistent disk to the workspace bucket
  system(glue("gsutil -m rsync -r R_data  {terra_R_folder}/R_data"), intern=TRUE)
  
  #Sync core R scripts from my persistent disk to the workspace bucket 
  system(glue("gsutil -m rsync -r R_scripts/core  {terra_R_folder}/R_scripts/core"), intern=TRUE)
}

#sync FROM bucket TO persistent disk
#R_data
system(glue("gsutil -m rsync -r {terra_R_folder}/R_data R_data/"), intern=TRUE)

#R_scripts
system(glue("gsutil -m rsync -r {terra_R_folder}/R_scripts R_scripts/"), intern=TRUE)

# INITIALIZE--------------------------------------
library(DoubletFinder)
library(dplyr)
library(ggplot2)
library(homologene)
library(org.Mm.eg.db)
library(parallel)
library(patchwork)
library(Seurat) 
library(tidyverse)
library(venn)
library(VennDiagram)

core_folder <- "R_scripts/core"
rnaseqFolder <- core_folder # so code will work in Terra and on hacohenlab server
source(file.path(core_folder, "scRNAseq.R"))
project <- "lupus_mouse"

getwd()

# LOAD 10X DATA & CREATE SOs --------------------------------------

lra_10x_folder <- "data/LRA"

sampleNames <- c("mrl_05", "mrl_06", "bsxb_02", "bsxb_03", "bsxb_04")
sampleFolderNames <- c("MRL_05", "MRL_06", "XSB_02", "XSB_03", "XSB_04")
names(sampleFolderNames) <- sampleNames

sos_raw <- list() #we'll keep a list of seurat objects

for(sampleName in sampleNames){
  message(glue("Loading {sampleName}..."))
  data10x <- Read10X(file.path(lra_10x_folder, sampleFolderNames[sampleName], "outs/filtered_feature_bc_matrix"), strip.suffix = T)
  sos_raw[[sampleName]] <- CreateSeuratObject(counts = data10x, project = sampleName, min.cells = 0, min.features = 0)
}
rm(data10x)

# ADD METADATA --------------------------------------

metadata_lra <- data.frame(fread("data/LRA/metadata_LRA.txt"))
rownames(metadata_lra) <- metadata_lra$sample

for(sampleName in sampleNames){
  sos_raw[[sampleName]] <- PercentageFeatureSet(sos_raw[[sampleName]], pattern = "^mt-", col.name = "percent.mt")
  sos_raw[[sampleName]]@meta.data <- cbind(sos_raw[[sampleName]]@meta.data, metadata_lra[sampleName,])
  sos_raw[[sampleName]]$orig.ident <- NULL #we don't need this
}

# SET BASIC VARIABLES --------------------------------------

analysisFolder <- "analysis/LRA"
colors_two = c('#00BFC4', '#F8766D')

group.bys <- c("seurat_clusters", "DF.class")
features_qc <- c("nCount_RNA", "nFeature_RNA", "percent.mt", "DF.score")

features_genes <- list()
features_genes$Immune <- c("Ptprc")
features_genes$TNK <- c("Cd3d", "Cd8a", "Nkg7")
features_genes$BPlasma <- c("Cd79a")
features_genes$Myeloid <- c("Cd68") #, "Cd14")

seurat_clust_algName <- "leiden" # "louvain" # 
seurat_clust_algNum <- ifelse(seurat_clust_algName == "leiden", 4, 1)
seurat_clust_res <- 0.5

#Define function for printing QC plots
sc_seurat_printPlots <- function(so, folder, sampleName){
  pdf(file.path(folder, glue("{sampleName}_DimPlots.pdf")), height = 6, width = 8)
  for (group.by in group.bys){
    if (group.by %in% colnames(so@meta.data)){
      colors_use <- if(nlevels(so@meta.data[,group.by]) == 2) colors_two else NULL
      print(DimPlot(so, group.by = group.by, label = T, shuffle = T, cols = colors_use) + 
              ggtitle(label = sampleName, subtitle = group.by))
    }
  }
  dev.off()
  
  pdf(file.path(folder, glue("{sampleName}_featurePlots_QC.pdf")), height = 6, width = 8)
  for(feature in features_qc) {
    if(feature %in% colnames(so@meta.data)){
      print(FeaturePlot(so, features = feature) + ggtitle(label = sampleName, subtitle = feature))
    }
  }
  dev.off()
  
  pdf(file.path(folder, glue("{sampleName}_featurePlots_genes.pdf")), height = 6, width = 8)
  for(features in features_genes) {
    print(FeaturePlot(so, features = features, order = T) + plot_annotation(sampleName))
  }
  dev.off()
  
  pdf(file.path(folder, glue("{sampleName}_violins_QC.pdf")), height = 6, width = 8)
  print(VlnPlot(so, features_qc, group.by = "seurat_clusters", pt.size = 0, ncol = 2) + plot_annotation(sampleName))
  dev.off()
  
  pdf(file.path(folder, glue("{sampleName}_nFeature_vs_nCount.pdf")), height = 6, width = 8)
  for(group.by in group.bys) {
    if(group.by %in% colnames(so@meta.data)){
      colors_use <- if(nlevels(so@meta.data[,group.by]) == 2) colors_two else NULL
      print(FeatureScatter(so, "nCount_RNA", "nFeature_RNA", group.by = group.by, shuffle = T, cols = colors_use) + 
              plot_annotation(sampleName))
    }
  }
  dev.off()
  
  rm(group.by, colors_use, features)
}

# RUN SEURAT PIPELINE ON RAW DATA --------------------------------------

STAGE <- "raw"
analysisStageFolder <- file.path(analysisFolder, STAGE)

for (sampleName in sampleNames){
  message(glue("Running Seurat pipeline for {sampleName}..."))
  sos_raw[[sampleName]] <- sc_seurat_runPipeline(sos_raw[[sampleName]], clust_res = seurat_clust_res, clust_algNum = seurat_clust_algNum)
}

# CREATE PLOTS FOR RAW DATA --------------------------------------

for (sampleName in sampleNames){
  sc_seurat_printPlots(sos_raw[[sampleName]], folder = analysisFolder, sampleName = sampleName)  
}
rm(sampleName)

# RUN SOUPX & RECREATE SOs --------------------------------------

library(SoupX)

soupX_objects <- list() #we'll keep a list of SoupX objects
sos_desouped <- list() #we'll keep a list of desouped Seurat objects

for (sampleName in sampleNames){
  message(glue("Running SoupX for {sampleName}..."))

  so <- sos_raw[[sampleName]]
  
  tod <- Read10X(file.path(lra_10x_folder, sampleFolderNames[sampleName], "outs/raw_feature_bc_matrix"), strip.suffix = T) #table of droplets
  soupX_obj <- SoupChannel(tod, so@assays$RNA@counts)
  rm(tod)
  
  soupX_obj <- setClusters(soupX_obj, so$seurat_clusters) #add clustering info to soupX
  soupX_obj <- autoEstCont(soupX_obj) #estimate contamination per cell
  counts_desouped <- adjustCounts(soupX_obj) #calc corrected expression
  
  mdata <- so@meta.data #save metadata so we can add it back when we recreate the seurat object
  colnames(mdata)[1:3] <- paste0(colnames(mdata)[1:3], "_preSoupX")
  so_desouped <- CreateSeuratObject(counts = counts_desouped, project = sampleName, min.cells = 0, min.features = 0)
  rm(counts_desouped)
  so_desouped$orig.ident <- NULL # we don't need this
  so_desouped<- PercentageFeatureSet(so_desouped, pattern = "^mt-", col.name = "percent.mt")
  so_desouped@meta.data <- cbind(so_desouped@meta.data, mdata)
  
  summary(so_desouped$nCount_RNA - so_desouped$nCount_RNA_preSoupX)
  summary(so_desouped$nFeature_RNA - so_desouped$nFeature_RNA_preSoupX)
  summary(so_desouped$percent.mt - so_desouped$percent.mt_preSoupX)
  
  soupX_objects[[sampleName]] <- soupX_obj
  sos_desouped[[sampleName]] <- so_desouped
}
rm(so, so_desouped, soupX_obj, mdata)

#compare before and after removing soup
sapply(sos_desouped, function(x) summary(x$nCount_RNA_preSoupX - x$nCount_RNA))
sapply(sos_desouped, function(x) summary(x$nFeature_RNA_preSoupX - x$nFeature_RNA))
sapply(sos_desouped, function(x) summary(x$percent.mt_preSoupX - x$percent.mt))

# RERUN SEURAT PIPELINE AFTER SOUPX --------------------------------------

STAGE <- "desouped"
analysisStageFolder <- file.path(analysisFolder, STAGE)

for (sampleName in sampleNames){
  message(glue("Running Seurat pipeline for {sampleName}..."))
  sos_desouped[[sampleName]] <- sc_seurat_runPipeline(sos_desouped[[sampleName]], clust_res = seurat_clust_res, clust_algNum = seurat_clust_algNum)
}

# CREATE PLOTS FOR DESOUPED DATA --------------------------------------

for (sampleName in sampleNames){
  sc_seurat_printPlots(sos_desouped[[sampleName]], folder = analysisStageFolder, sampleName = sampleName)  
}
rm(sampleName)

# BASIC QC FILTERING --------------------------------------

# sapply(sos_desouped, function(x) table(x$nCount_RNA>1000))
# sapply(sos_desouped, function(x) tableRates(x$nCount_RNA>1000, MARGIN = 2, digits = 3))

sapply(sos_desouped, function(x) table(x$nFeature_RNA>500))
sapply(sos_desouped, function(x) tableRates(x$nFeature_RNA>500, MARGIN = 2, digits = 3))

sapply(sos_desouped, function(x) table(x$nFeature_RNA<=5000))
sapply(sos_desouped, function(x) tableRates(x$nFeature_RNA<=5000, MARGIN = 2, digits = 3))

sapply(sos_desouped, function(x) table(x$percent.mt<=5))
sapply(sos_desouped, function(x) tableRates(x$percent.mt<=5, MARGIN = 2, digits = 3))

#see what percent of cells we'll retain after basic qc filtering
sapply(sos_desouped, function(x) mean(x$nFeature_RNA>500 & x$nFeature_RNA<=5000 & x$percent.mt<=5))

#do the filtering
sos_qcFiltered <- list()
for (sampleName in sampleNames){
  message(glue("BASIC QC FILTERING for {sampleName}..."))
  sos_qcFiltered[[sampleName]] <- subset(sos_desouped[[sampleName]], nFeature_RNA > 500 & nFeature_RNA <= 5000 & percent.mt <= 5)
}

# RERUN SEURAT PIPELINE AFTER QC FILTERING --------------------------------------

STAGE <- "qcFiltered"
analysisStageFolder <- file.path(analysisFolder, STAGE)

for (sampleName in sampleNames){
  message(glue("Running Seurat pipeline for {sampleName}..."))
  sos_qcFiltered[[sampleName]] <- sc_seurat_runPipeline(sos_qcFiltered[[sampleName]], clust_res = seurat_clust_res, clust_algNum = seurat_clust_algNum)
}

# CREATE PLOTS FOR QC FILTERED DATA --------------------------------------

for (sampleName in sampleNames){
  sc_seurat_printPlots(sos_qcFiltered[[sampleName]], folder = analysisStageFolder, sampleName = sampleName)  
}
rm(sampleName)

# RUN DOUBLETFINDER ---------------------------------------
# code adapted from Mike Peters

STAGE <- "DFrun"
analysisStageFolder <- file.path(analysisFolder, STAGE)

DF.classifications <- c("Singlet", "Doublet")

#get ready to find doublets
DF.numberCells <- c(100, 500, 1000, 3000, 5000, 10000) 
DF.percent <- c(0.08, .4, .8, 2.3, 3.9, 7.6)
DF.dbltFormationData <- data.frame(DF.numberCells, DF.percent)
# Run simple linear regression
DF.linreg <- lm(DF.percent ~ DF.numberCells, DF.dbltFormationData)
DF.linreg$coefficients

DF.dims <- 1:20

sos_DFrun <- list()

for (sampleName in sampleNames){
  message(glue("Running Doublet Finder for {sampleName}..."))
  
  so <- sos_qcFiltered[[sampleName]]
  
  ## pK Identification
  DF.sweep.res.list <- paramSweep_v3(so, PCs = DF.dims, sct = FALSE, num.cores = 4)
  DF.sweep.stats <- summarizeSweep(DF.sweep.res.list, GT = FALSE)
  pdf(file.path(analysisStageFolder, glue("{sampleName}_DF_bcmvn.pdf")), height = 6, width = 8)
  DF.bcmvn <- find.pK(DF.sweep.stats)
  dev.off()
  
  ## Homotypic Doublet Proportion Estimate (not using homotypic adjustment at the moment)
  DF.annotations <- as.character(so@meta.data$seurat_clusters)
  DF.homotypic.prop <- modelHomotypic(DF.annotations)
  
  ## Caluclate doublet formation rate for sample
  DF.dbltFormationRate <- (DF.linreg$coefficients[1] + DF.linreg$coefficients[2]*dim(so)[2])/100
  
  # I think Mike used # of genes instead of # of cells, which causes # of doublets to be overestimated
  # DF.nExp_poi <- round(DF.dbltFormationRate*length(so@assays[["RNA"]]@data@Dimnames[[1]]))
  DF.nExp_poi <- round(DF.dbltFormationRate*ncol(so))
  
  DF.nExp_poi.adj <- round(DF.nExp_poi*(1-DF.homotypic.prop))
  
  ## Run DoubletFinder
  so <- doubletFinder_v3(so, PCs = DF.dims, pN = 0.25, 
                         pK = as.numeric(as.character(DF.bcmvn[which.max(DF.bcmvn$BCmetric),]$pK)), 
                         nExp = DF.nExp_poi, reuse.pANN = FALSE, sct = FALSE)
  
  DF.pANN.colname <- grep("^pANN", colnames(so@meta.data), value = T)
  so@meta.data <- df_rename_column(so@meta.data, DF.pANN.colname, "DF.score")
  DF.class.colname <- grep("DF.classifications_*", colnames(so@meta.data), value = T)
  so@meta.data <- df_rename_column(so@meta.data, DF.class.colname, "DF.class")
  so$DF.class <- factor(so$DF.class, DF.classifications)
  so$DF.isDoublet <- so$DF.class== "Doublet"
  
  sos_DFrun[[sampleName]] <- so
}
vars_remove("^DF\\.") #clear all the DoubletFinder variables we created
rm(so)

# CREATE PLOTS AND SUMMARY DATA AFTER RUNNING DOUBLET FINDER --------------------------------------

clusterQC_DFrun <- list()
for (sampleName in sampleNames){
  sc_seurat_printPlots(sos_DFrun[[sampleName]], folder = analysisStageFolder, sampleName = sampleName)  
  
  clusterQC_DFrun[[sampleName]] <- sc_seurat_aggregate_vars(sos_DFrun[[sampleName]], c("DF.isDoublet", "DF.score", c(features_qc, unlist(features_genes))), group.by = "seurat_clusters", FUN = mean)
}
rm(sampleName)

# CALC SEURAT CLUSTER DEGS--------------------------------------

clusterDEGs_DFrun <- list()
for (sampleName in sampleNames){
  message(glue("Calculating DEGs for {sampleName}..."))
  clusterDEGs_DFrun[[sampleName]] <- sc_seurat_deg_clean(FindAllMarkers(sos_DFrun[[sampleName]], logfc.threshold = 0.5, min.diff.pct = 0.1))
  writeDataFrameToText(clusterDEGs_DFrun[[sampleName]], file.path(analysisStageFolder, paste0(sampleName,"_degs.txt")))
  }
rm(sampleName)


rm(sampleName)
# LOOK AT SEX GENES --------------------------------------
#mrl appears to be female; bxsb male
for (sampleName in sampleNames){
  message(glue("Calculating sex genes for {sampleName}..."))
  print(sc_seurat_aggregate_vars(sos_DFrun[[sampleName]], c("Xist", "Ddx3y"), "DF.class", FUN = mean))
  }
rm(sampleName)

# SAVE SEURAT OBJECS AS SEPARATE OBJECTS --------------------------------------
for (sampleName in sampleNames){
  message(glue("Saving Seurat object for {sampleName}..."))
  saveRDS(sos_DFrun[[sampleName]], glue("R_data/sos_DFrun/so_{sampleName}.rds"))
}
rm(sampleName)
# PICK CLUSTERS TO KEEP  ---------------------------------------
#Pick clusters that appear to be myeloid singlet 

