# bxsb_djl.R

#Process these samples:
#NZW_XSB_02 - sick kidney CD45 = bxsb_sick_kid_cd45
#NZW_XSB_02_22.01.18 - young_kidney_meyloid = bxsb_y_kid_myel
#NZW_XSB_03_22.01.18 - super_young_kidney_myeloid = bxsb_sy_kid_myel
#NZW_XSB_04_22.01.18 - sick_kidney_myeloid = bxsb_sick_kid_myel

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

rootDir <- "/Volumes/seq_hacohenlab1/phoover/rnaseq/analysis/sc_RNAseq/mouse/MP/Mouse_Seurat_Analysis/PJH_scripts"
setwd(rootDir)

LOCATION <- "/Volumes/seq_hacohenlab1/david"
rnaseqFolder <- file.path(LOCATION, "rna-seq")
source(file.path(rnaseqFolder, "R_scripts/scRNAseq.R"))
project <- "LN_human_mouse"

getwd()

# LOAD 10X DATA & CREATE SOs --------------------------------------

lupusMouse_folder <- "/Volumes/seq_hacohenlab1/phoover/rnaseq/Sequencing/lupusMouse"

#bxsb_sick_kid_cd45
filtered_10x_path <- file.path(lupusMouse_folder, "lupus_ms_05/NZW_XSB_02/outs/filtered_feature_bc_matrix")
bxsb_sick_kid_cd45_data10x <- Read10X(filtered_10x_path)
#Don't filter cells or genes now. We'll wait until after running SoupX
so_bxsb_sick_kid_cd45 <- CreateSeuratObject(counts = bxsb_sick_kid_cd45_data10x, project = "bxsb_sick_kid_cd45", min.cells = 0, min.features = 0)
rm(bxsb_sick_kid_cd45_data10x)

#bxsb_y_kid_myel
filtered_10x_path <- file.path(lupusMouse_folder, "lupus_ms_08/NZW_XSB_02/outs/filtered_feature_bc_matrix")
bxsb_y_kid_myel_data10x <- Read10X(file.path(mrl_10x_folder, "bxsb_y_kid_myel/outs/filtered_feature_bc_matrix"))
#Don't filter cells or genes now. We'll wait until after running SoupX
so_bxsb_y_kid_myel <- CreateSeuratObject(counts = bxsb_y_kid_myel_data10x, project = "bxsb_y_kid_myel", min.cells = 0, min.features = 0)
rm(bxsb_y_kid_myel_data10x)


# RUN SOUPX & RECREATE SOs --------------------------------------

library(SoupX)

seurat_clust_algName <- "leiden" # "louvain" # 
seurat_clust_algNum <- ifelse(seurat_clust_algName == "leiden", 4, 1)
seurat_clust_res <- 0.8

##bxsb_sick_kid_cd45
outs_10x_path <- file.path(lupusMouse_folder, "lupus_ms_05/NZW_XSB_02/outs")
soupX_bxsb_sick_kid_cd45 <- load10X(outs_10x_path) #creates a soupX channel object
#we need clustering info for soupX
so_bxsb_sick_kid_cd45 <- NormalizeData(object = so_bxsb_sick_kid_cd45)
so_bxsb_sick_kid_cd45 <- FindVariableFeatures(object = so_bxsb_sick_kid_cd45) 
so_bxsb_sick_kid_cd45 <- ScaleData(object = so_bxsb_sick_kid_cd45) 
so_bxsb_sick_kid_cd45 <- RunPCA(object = so_bxsb_sick_kid_cd45)
so_bxsb_sick_kid_cd45 <- RunUMAP(object = so_bxsb_sick_kid_cd45, reduction = 'pca', dims = 1:20) 
so_bxsb_sick_kid_cd45 <- FindNeighbors(so_bxsb_sick_kid_cd45, dims = 1:20) 
so_bxsb_sick_kid_cd45 <- FindClusters(object = so_bxsb_sick_kid_cd45, resolution = seurat_clust_res, algorithm = seurat_clust_algNum) 

DimPlot(so_bxsb_sick_kid_cd45, group.by = "RNA_snn_res.0.8", label = T)
FeaturePlot(so_bxsb_sick_kid_cd45, features_genes)

so_bxsb_sick_kid_cd45_raw <- so_bxsb_sick_kid_cd45 #save this before desouping

soupX_bxsb_sick_kid_cd45 <- setClusters(soupX_bxsb_sick_kid_cd45, so_bxsb_sick_kid_cd45$RNA_snn_res.0.8) #add clustering info to soupX
soupX_bxsb_sick_kid_cd45 <- autoEstCont(soupX_bxsb_sick_kid_cd45) #estimate contamination per cell
bxsb_sick_kid_cd45_counts_desouped <- adjustCounts(soupX_bxsb_sick_kid_cd45) #calc corrected expression
so_bxsb_sick_kid_cd45 <- CreateSeuratObject(counts = bxsb_sick_kid_cd45_counts_desouped, project = "bxsb_sick_kid_cd45", min.cells = 0, min.features = 0)
rm(bxsb_sick_kid_cd45_counts_desouped)

summary(so_bxsb_sick_kid_cd45$nCount_RNA)
summary(so_bxsb_sick_kid_cd45$nFeature_RNA)
summary(so_bxsb_sick_kid_cd45$percent.mt)

so_bxsb_sick_kid_cd45$nCount_RNA_raw <- so_bxsb_sick_kid_cd45_raw$nCount_RNA
so_bxsb_sick_kid_cd45$nFeature_RNA_raw <- so_bxsb_sick_kid_cd45_raw$nFeature_RNA
so_bxsb_sick_kid_cd45$nFeature_RNA_1 <- colSums(so_bxsb_sick_kid_cd45@assays$RNA@counts>=1)

ggplot(so_bxsb_sick_kid_cd45@meta.data, aes(x = nCount_RNA_raw, y = nCount_RNA)) +
  geom_point() +
  geom_abline(slope = 1, intercept = 0)

ggplot(so_bxsb_sick_kid_cd45@meta.data, aes(x = nFeature_RNA_raw, y = nFeature_RNA)) +
  geom_point() +
  geom_abline(slope = 1, intercept = 0)

ggplot(so_bxsb_sick_kid_cd45@meta.data, aes(x = nFeature_RNA, y = nFeature_RNA_1)) +
  geom_point() +
  geom_abline(slope = 1, intercept = 0) +
  xlim(c(0,NA)) + ylim(c(0,3000))


##mrl_06
soupX_mrl_06 <- load10X(file.path(mrl_10x_folder, "MRL_06/outs")) #creates a soupX channel object
#we need clustering info for soupX
so_mrl_06 <- NormalizeData(object = so_mrl_06)
so_mrl_06 <- FindVariableFeatures(object = so_mrl_06) 
so_mrl_06 <- ScaleData(object = so_mrl_06) 
so_mrl_06 <- RunPCA(object = so_mrl_06)
so_mrl_06 <- RunUMAP(object = so_mrl_06, reduction = 'pca', dims = 1:20) 
so_mrl_06 <- FindNeighbors(so_mrl_06, dims = 1:20) 
so_mrl_06 <- FindClusters(object = so_mrl_06, resolution = seurat_clust_res, algorithm = seurat_clust_algNum ) 

DimPlot(so_mrl_06, group.by = "RNA_snn_res.0.8", label = T)
FeaturePlot(so_mrl_06, features_genes)

soupX_mrl_06 <- setClusters(soupX_mrl_06, so_mrl_06$RNA_snn_res.0.8) #add clustering info to soupX
soupX_mrl_06 <- autoEstCont(soupX_mrl_06) #estimate contamination per cell
mrl_06_counts_desouped <- adjustCounts(soupX_mrl_06) #calc corrected expression
so_mrl_06 <- CreateSeuratObject(counts = mrl_06_counts_desouped, project = "mrl_06", min.cells = 0, min.features = 0)
rm(mrl_06_counts_desouped)

summary(so_mrl_06$nCount_RNA)
summary(so_mrl_06$nFeature_RNA)
summary(so_mrl_06$percent.mt)

# RERUN SEURAT PIPELINE AFTER SOUPX --------------------------------------
## bxsb_sick_kid_cd45
so_bxsb_sick_kid_cd45 <- NormalizeData(object = so_bxsb_sick_kid_cd45)
so_bxsb_sick_kid_cd45 <- FindVariableFeatures(object = so_bxsb_sick_kid_cd45) 
so_bxsb_sick_kid_cd45 <- ScaleData(object = so_bxsb_sick_kid_cd45) 
so_bxsb_sick_kid_cd45 <- RunPCA(object = so_bxsb_sick_kid_cd45)
so_bxsb_sick_kid_cd45 <- RunUMAP(object = so_bxsb_sick_kid_cd45, reduction = 'pca', dims = 1:20) 
so_bxsb_sick_kid_cd45 <- FindNeighbors(so_bxsb_sick_kid_cd45, dims = 1:20) 
so_bxsb_sick_kid_cd45 <- FindClusters(object = so_bxsb_sick_kid_cd45, resolution = seurat_clust_res, algorithm = seurat_clust_algNum)

FeaturePlot(so_bxsb_sick_kid_cd45_raw, features_genes) + ggtitle("bxsb_sick_kid_cd45 raw")
FeaturePlot(so_bxsb_sick_kid_cd45, features_genes) + ggtitle("bxsb_sick_kid_cd45 desouped")

## mrl_06
so_mrl_06 <- NormalizeData(object = so_mrl_06)
so_mrl_06 <- FindVariableFeatures(object = so_mrl_06) 
so_mrl_06 <- ScaleData(object = so_mrl_06) 
so_mrl_06 <- RunPCA(object = so_mrl_06)
so_mrl_06 <- RunUMAP(object = so_mrl_06, reduction = 'pca', dims = 1:20) 
so_mrl_06 <- FindNeighbors(so_mrl_06, dims = 1:20) 
so_mrl_06 <- FindClusters(object = so_mrl_06, resolution = seurat_clust_res, algorithm = seurat_clust_algNum)

# ADD METADATA --------------------------------------

ages <- c("superyoung", "young", "sick")

## bxsb_sick_kid_cd45
so_bxsb_sick_kid_cd45$strain <- "bxsb"
so_bxsb_sick_kid_cd45$compartment <- "kidney"
so_bxsb_sick_kid_cd45$age <- "sick"
so_bxsb_sick_kid_cd45$sample <- "bxsb_sick_kid_cd45"
so_bxsb_sick_kid_cd45$technology <- "5prime_v1"
so_bxsb_sick_kid_cd45 <- PercentageFeatureSet(so_bxsb_sick_kid_cd45, pattern = "^mt-", col.name = "percent.mt")

## mrl_06
so_mrl_06$strain <- "mrl"
so_mrl_06$compartment <- "kidney"
so_mrl_06$age <- "sick"
so_mrl_06$sample <- "mrl_06"
so_mrl_06$technology <- "5prime_v1"
so_mrl_06 <- PercentageFeatureSet(so_mrl_06, pattern = "^mt-", col.name = "percent.mt")


# RUN DOUBLETFINDER ---------------------------------------
# code adapted from Mike Peters

#get ready to find doublets
dbltFndr_numberCells <- c(100, 500, 1000, 3000, 5000, 10000) 
dbltFndr_percent <- c(0.08, .4, .8, 2.3, 3.9, 7.6)

dbltFndr_doubletFormationData <- data.frame(dbltFndr_numberCells, dbltFndr_percent)

# Run simple linear regression
dbltFndr_linreg <- lm(dbltFndr_percent ~ dbltFndr_numberCells, dbltFndr_doubletFormationData)
dbltFndr_linreg$coefficients

dbltFndr_classifications <- c("Singlet", "Doublet")

## bxsb_sick_kid_cd45 ------
dbltFndr_dims <- 1:20

## pK Identification
dbltFndr_sweep.res.list <- paramSweep_v3(so_bxsb_sick_kid_cd45, PCs = dbltFndr_dims, sct = FALSE, num.cores = 2)
dbltFndr_sweep.stats <- summarizeSweep(dbltFndr_sweep.res.list, GT = FALSE)
dbltFndr_bcmvn <- find.pK(dbltFndr_sweep.stats)

## Homotypic Doublet Proportion Estimate (not using homotypic adjustment at the moment)
dbltFndr_annotations <- so_bxsb_sick_kid_cd45@meta.data$seurat_clusters
dbltFndr_homotypic.prop <- modelHomotypic(dbltFndr_annotations)

## Caluclate doublet formation rate for sample
dbltFndr_DoubletFormationRate <- (dbltFndr_linreg$coefficients[1] + dbltFndr_linreg$coefficients[2]*dim(so_bxsb_sick_kid_cd45)[2])/100

dbltFndr_nExp_poi <- round(dbltFndr_DoubletFormationRate*length(so_bxsb_sick_kid_cd45@assays[["RNA"]]@data@Dimnames[[1]]))
dbltFndr_nExp_poi.adj <- round(dbltFndr_nExp_poi*(1-dbltFndr_homotypic.prop))

## Run DoubletFinder
so_bxsb_sick_kid_cd45 <- doubletFinder_v3(so_bxsb_sick_kid_cd45, PCs = dbltFndr_dims, pN = 0.25, 
                              pK = as.numeric(as.character(dbltFndr_bcmvn[which.max(dbltFndr_bcmvn$BCmetric),]$pK)), 
                              nExp = dbltFndr_nExp_poi, reuse.pANN = FALSE, sct = FALSE)

dbltFndr_colname <- grep("DF.classifications_*", colnames(so_bxsb_sick_kid_cd45@meta.data), value = T)
so_bxsb_sick_kid_cd45@meta.data[, dbltFndr_colname] <- factor(so_bxsb_sick_kid_cd45@meta.data[, dbltFndr_colname], dbltFndr_classifications)
so_bxsb_sick_kid_cd45$DF.classification <- so_bxsb_sick_kid_cd45@meta.data[, dbltFndr_colname]
so_bxsb_sick_kid_cd45$DF.isDoublet <- so_bxsb_sick_kid_cd45$DF.classification == "Doublet"

p1 <- DimPlot(so_bxsb_sick_kid_cd45, group.by = "DF.isDoublet", reduction="umap", cols = colors_two) 
p2 <- DimPlot(so_bxsb_sick_kid_cd45, group.by = "seurat_clusters", label = T) 
p3 <- FeaturePlot(so_bxsb_sick_kid_cd45, features_genes)
plot_grid(p1, p2, p3)
rm(p1,p2,p3)
tableRates(so_bxsb_sick_kid_cd45$DF.classification)
tableRates(so_bxsb_sick_kid_cd45$DF.classification, so_bxsb_sick_kid_cd45$seurat_clusters, MARGIN = 2)

sc_seurat_aggregate_vars(so_bxsb_sick_kid_cd45, c("nCount_RNA"), group.by = "DF.classification", FUN = summary)
sc_seurat_aggregate_vars(so_bxsb_sick_kid_cd45, c("nFeature_RNA"), group.by = "DF.classification", FUN = summary)
sc_seurat_aggregate_vars(so_bxsb_sick_kid_cd45, features_genes, group.by = "DF.classification", FUN = median)
sc_seurat_aggregate_vars(so_bxsb_sick_kid_cd45, features_genes, group.by = "DF.classification", FUN = mean)
a <- sc_seurat_aggregate_vars(so_bxsb_sick_kid_cd45, c("DF.isDoublet", features_genes), group.by = "seurat_clusters", FUN = mean)

FeatureScatter(so_bxsb_sick_kid_cd45, "nCount_RNA", "nFeature_RNA", group.by = dbltFndr_colname, shuffle =T, cols = c('#00BFC4', '#F8766D'))

summary(so_bxsb_sick_kid_cd45$nCount_RNA)
summary(so_bxsb_sick_kid_cd45$nFeature_RNA)
summary(so_bxsb_sick_kid_cd45$percent.mt)

so_bxsb_sick_kid_cd45_inclDblts <- so_bxsb_sick_kid_cd45 #save a copy

## mrl_06 ------
dbltFndr_dims <- 1:20

## pK Identification
dbltFndr_sweep.res.list <- paramSweep_v3(so_mrl_06, PCs = dbltFndr_dims, sct = FALSE, num.cores = 2)
dbltFndr_sweep.stats <- summarizeSweep(dbltFndr_sweep.res.list, GT = FALSE)
dbltFndr_bcmvn <- find.pK(dbltFndr_sweep.stats)
beep()

## Homotypic Doublet Proportion Estimate (not using homotypic adjustment at the moment)
dbltFndr_annotations <- so_mrl_06@meta.data$seurat_clusters
dbltFndr_homotypic.prop <- modelHomotypic(dbltFndr_annotations)

## Caluclate doublet formation rate for sample
dbltFndr_DoubletFormationRate <- (dbltFndr_linreg$coefficients[1] + dbltFndr_linreg$coefficients[2]*dim(so_mrl_06)[2])/100

dbltFndr_nExp_poi <- round(dbltFndr_DoubletFormationRate*length(so_mrl_06@assays[["RNA"]]@data@Dimnames[[1]]))
dbltFndr_nExp_poi.adj <- round(dbltFndr_nExp_poi*(1-dbltFndr_homotypic.prop))

## Run DoubletFinder
so_mrl_06 <- doubletFinder_v3(so_mrl_06, PCs = dbltFndr_dims, pN = 0.25, 
                              pK = as.numeric(as.character(dbltFndr_bcmvn[which.max(dbltFndr_bcmvn$BCmetric),]$pK)), 
                              nExp = dbltFndr_nExp_poi, reuse.pANN = FALSE, sct = FALSE)

dbltFndr_colname <- grep("DF.classifications_*", names(so_mrl_06@meta.data), value = T)
so_mrl_06@meta.data[, dbltFndr_colname] <- factor(so_mrl_06@meta.data[, dbltFndr_colname], dbltFndr_classifications)
so_mrl_06$DF.classification <- so_mrl_06@meta.data[, dbltFndr_colname]
so_mrl_06$DF.isDoublet <- so_mrl_06$DF.classification == "Doublet"

DimPlot(so_mrl_06, group.by = dbltFndr_colname, reduction="umap", cols = c('#00BFC4', '#F8766D')) 
DimPlot(so_mrl_06, group.by = "seurat_clusters", label = T) 

tableRates(so_mrl_06$DF.classification)
tableRates(so_mrl_06$DF.classification, so_mrl_06$seurat_clusters, MARGIN = 2)

sc_seurat_aggregate_vars(so_mrl_06, c("nCount_RNA"), group.by = "DF.classification", FUN = summary)
sc_seurat_aggregate_vars(so_mrl_06, c("nFeature_RNA"), group.by = "DF.classification", FUN = summary)

FeatureScatter(so_mrl_06, "nCount_RNA", "nFeature_RNA", group.by = dbltFndr_colname, shuffle =T, cols = c('#00BFC4', '#F8766D'))

summary(so_mrl_06$nCount_RNA)
summary(so_mrl_06$nFeature_RNA)
summary(so_mrl_06$percent.mt)

so_mrl_06_inclDblts <- so_mrl_06

# BASIC QC --------------------------------------

analysisFolder <- "~/Downloads/lupus_mouse_human/analysis"
features_qc <- c("nCount_RNA", "nFeature_RNA", "percent.mt")
features_genes <- c("Cd68", "Cd3d", "Ms4a1")
colors_two = c('#00BFC4', '#F8766D')

## bxsb_sick_kid_cd45------
so <- so_bxsb_sick_kid_cd45

table(so$nCount_RNA>1000)
table(so$nFeature_RNA>500)
table(so$nFeature_RNA<5000)
table(so$percent.mt<5)

pdf(file.path(analysisFolder, paste0("bxsb_sick_kid_cd45_umaps.pdf")), height = 6, width = 8)
DimPlot(so, group.by = "seurat_clusters", label = T)
if(nlevels(so$DF.classification)>1) { #only print singlet/doublet if relevant
  DimPlot(so, group.by = "DF.classification", cols = colors_two, label = T)
}
FeaturePlot(so, features_qc, pt.size = 0.05, order = T)
FeaturePlot(so, features_genes, pt.size = 0.05, order = T)
dev.off()

pdf(file.path(analysisFolder, paste0("bxsb_sick_kid_cd45_vlns.pdf")), height = 6, width = 8)
VlnPlot(so, features_qc, group.by = "seurat_clusters", pt.size = 0, ncol = 2) 
if(nlevels(so$DF.classification)>1) { #only print singlet/doublet if relevant
  VlnPlot(so, features_qc, group.by = "DF.classification", pt.size = 0, cols = colors_two, ncol = 2) 
}
dev.off()

pdf(file.path(analysisFolder, paste0("bxsb_sick_kid_cd45_nFeature_vs_nCount.pdf")), height = 6, width = 8)
FeatureScatter(so, "nCount_RNA", "nFeature_RNA", group.by = "seurat_clusters", shuffle =T)
if(nlevels(so$DF.classification)>1) { #only print singlet/doublet if relevant
  FeatureScatter(so, "nCount_RNA", "nFeature_RNA", group.by = "DF.classification", cols = colors_two, shuffle =T)
}
dev.off()

## mrl_06------
table(so_mrl_06$nCount_RNA>1000)
table(so_mrl_06$nFeature_RNA>500)
table(so_mrl_06$nFeature_RNA<5000)
table(so_mrl_06$percent.mt<5)

pdf(file.path(analysisFolder, paste0("bxsb_sick_kid_cd45_nFeature_vs_nCount.pdf")), height = 6, width = 8)
FeatureScatter(so_bxsb_sick_kid_cd45, "nCount_RNA", "nFeature_RNA", group.by = "seurat_clusters", shuffle =T)
if(nlevels(so_bxsb_sick_kid_cd45$DF.classification)>1) { #only print singlet/doublet if relevant
  FeatureScatter(so_bxsb_sick_kid_cd45, "nCount_RNA", "nFeature_RNA", group.by = "DF.classification", cols = colors_two, shuffle =T)
}
dev.off()

pdf(file.path(analysisFolder, paste0("mrl_06_umaps.pdf")), height = 6, width = 8)
DimPlot(so_mrl_06, group.by = "seurat_clusters", label = T)
if(nlevels(so_mrl_06$DF.classification)>1) { #only print singlet/doublet if relevant
  DimPlot(so_mrl_06, group.by = "DF.classification", cols = colors_two, label = T)
}
FeaturePlot(so_mrl_06, features_qc, order = T)
FeaturePlot(so_mrl_06, features_genes, order = T)
dev.off()

pdf(file.path(analysisFolder, paste0("mrl_06_vlns.pdf")), height = 6, width = 8)
VlnPlot(so_mrl_06, features_qc, group.by = "seurat_clusters", pt.size = 0, ncol = 2) 
if(nlevels(so_mrl_06$DF.classification)>1) { #only print singlet/doublet if relevant
  VlnPlot(so_mrl_06, features_qc, group.by = "DF.classification", ncol = 2) 
}
dev.off()

pdf(file.path(analysisFolder, paste0("mrl_06_nFeature_vs_nCount.pdf")), height = 6, width = 8)
FeatureScatter(so_mrl_06, "nCount_RNA", "nFeature_RNA", group.by = "seurat_clusters", shuffle =T)
if(nlevels(so_mrl_06$DF.classification)>1) { #only print singlet/doublet if relevant
  FeatureScatter(so_mrl_06, "nCount_RNA", "nFeature_RNA", group.by = "DF.classification", cols = colors_two, shuffle =T)
}
dev.off()

# REMOVE DOUBLETS AND RERUN SEURAT PIPELINE ---------------------------------------

## bxsb_sick_kid_cd45 ------
so_bxsb_sick_kid_cd45 <- subset(so_bxsb_sick_kid_cd45, DF.classification == 'Singlet')
so_bxsb_sick_kid_cd45@meta.data <- droplevels(so_bxsb_sick_kid_cd45@meta.data)

so_bxsb_sick_kid_cd45 <- NormalizeData(so_bxsb_sick_kid_cd45,)
so_bxsb_sick_kid_cd45 <- FindVariableFeatures(so_bxsb_sick_kid_cd45)
so_bxsb_sick_kid_cd45 <- ScaleData(so_bxsb_sick_kid_cd45)
so_bxsb_sick_kid_cd45 <- RunPCA(so_bxsb_sick_kid_cd45)
ElbowPlot(so_bxsb_sick_kid_cd45, ndims = 50)
so_bxsb_sick_kid_cd45 <- RunUMAP(so_bxsb_sick_kid_cd45, dims = 1:20)
so_bxsb_sick_kid_cd45 <- FindNeighbors(so_bxsb_sick_kid_cd45, dims = 1:20)

seurat_clust_algName <- "leiden" # "louvain" # 
seurat_clust_algNum <- ifelse(seurat_clust_algName == "leiden", 4, 1)
seurat_clust_res <- 0.5
so_bxsb_sick_kid_cd45 <- FindClusters(so_bxsb_sick_kid_cd45, resolution = seurat_clust_res, algorithm = seurat_clust_algNum)
#rename the clustering column to include the algorithm name
clustColName_old <- paste0("RNA_snn_res.", seurat_clust_res)
clustColName_new <- paste0("RNA_snn_res.", sprintf(seurat_clust_res, fmt = '%#.1f'), "_",seurat_clust_algName) 
so_bxsb_sick_kid_cd45@meta.data <- df_rename_column(so_bxsb_sick_kid_cd45@meta.data, clustColName_old, clustColName_new)

summary(so_bxsb_sick_kid_cd45$nCount_RNA)
summary(so_bxsb_sick_kid_cd45$nFeature_RNA)
summary(so_bxsb_sick_kid_cd45$percent.mt)

## mrl_06 ------
so_mrl_06 <- subset(so_mrl_06, DF.classification == 'Singlet')
so_mrl_06@meta.data <- droplevels(so_mrl_06@meta.data)

so_mrl_06 <- NormalizeData(so_mrl_06,)
so_mrl_06 <- FindVariableFeatures(so_mrl_06)
so_mrl_06 <- ScaleData(so_mrl_06)
so_mrl_06 <- RunPCA(so_mrl_06)
ElbowPlot(so_mrl_06, ndims = 50)
so_mrl_06 <- RunUMAP(so_mrl_06, dims = 1:20)
so_mrl_06 <- FindNeighbors(so_mrl_06, dims = 1:20)

seurat_clust_algName <- "leiden" # "louvain" # 
seurat_clust_algNum <- ifelse(seurat_clust_algName == "leiden", 4, 1)
seurat_clust_res <- 0.5
so_mrl_06 <- FindClusters(so_mrl_06, resolution = seurat_clust_res, algorithm = seurat_clust_algNum)
#rename the clustering column to include the algorithm name
clustColName_old <- paste0("RNA_snn_res.", seurat_clust_res)
clustColName_new <- paste0("RNA_snn_res.", sprintf(seurat_clust_res, fmt = '%#.1f'), "_",seurat_clust_algName) 
so_mrl_06@meta.data <- df_rename_column(so_mrl_06@meta.data, clustColName_old, clustColName_new)

summary(so_mrl_06$nCount_RNA)
summary(so_mrl_06$nFeature_RNA)
summary(so_mrl_06$percent.mt)


# FILTER ON NFEATURES AND PERCENT.MT AND RERUN SEURAT PIPELINE--------------------------------------

## bxsb_sick_kid_cd45 ------
so_bxsb_sick_kid_cd45_unfilt <- so_bxsb_sick_kid_cd45
so_bxsb_sick_kid_cd45 <- subset(so_bxsb_sick_kid_cd45, nFeature_RNA > 500 & nFeature_RNA <= 5000 & percent.mt <= 5)

so_bxsb_sick_kid_cd45 <- subset(so_bxsb_sick_kid_cd45, DF.classification == 'Singlet')
so_bxsb_sick_kid_cd45@meta.data <- droplevels(so_bxsb_sick_kid_cd45@meta.data)

so_bxsb_sick_kid_cd45 <- NormalizeData(so_bxsb_sick_kid_cd45,)
so_bxsb_sick_kid_cd45 <- FindVariableFeatures(so_bxsb_sick_kid_cd45)
so_bxsb_sick_kid_cd45 <- ScaleData(so_bxsb_sick_kid_cd45)
so_bxsb_sick_kid_cd45 <- RunPCA(so_bxsb_sick_kid_cd45)
ElbowPlot(so_bxsb_sick_kid_cd45, ndims = 50)
so_bxsb_sick_kid_cd45 <- RunUMAP(so_bxsb_sick_kid_cd45, dims = 1:20)
so_bxsb_sick_kid_cd45 <- FindNeighbors(so_bxsb_sick_kid_cd45, dims = 1:20)

seurat_clust_algName <- "leiden" # "louvain" # 
seurat_clust_algNum <- ifelse(seurat_clust_algName == "leiden", 4, 1)
seurat_clust_res <- 0.5
so_bxsb_sick_kid_cd45 <- FindClusters(so_bxsb_sick_kid_cd45, resolution = seurat_clust_res, algorithm = seurat_clust_algNum)
#rename the clustering column to include the algorithm name
clustColName_old <- paste0("RNA_snn_res.", seurat_clust_res)
clustColName_new <- paste0("RNA_snn_res.", sprintf(seurat_clust_res, fmt = '%#.1f'), "_",seurat_clust_algName) 
so_bxsb_sick_kid_cd45@meta.data <- df_rename_column(so_bxsb_sick_kid_cd45@meta.data, clustColName_old, clustColName_new)

summary(so_bxsb_sick_kid_cd45$nCount_RNA)
summary(so_bxsb_sick_kid_cd45$nFeature_RNA)
summary(so_bxsb_sick_kid_cd45$percent.mt)

## mrl_06 ------
so_mrl_06_unfilt <- so_mrl_06
so_mrl_06 <- subset(so_mrl_06, nFeature_RNA > 500 & nFeature_RNA <= 5000 & percent.mt <= 5)

so_mrl_06 <- subset(so_mrl_06, DF.classification == 'Singlet')
so_mrl_06@meta.data <- droplevels(so_mrl_06@meta.data)

so_mrl_06 <- NormalizeData(so_mrl_06,)
so_mrl_06 <- FindVariableFeatures(so_mrl_06)
so_mrl_06 <- ScaleData(so_mrl_06)
so_mrl_06 <- RunPCA(so_mrl_06)
ElbowPlot(so_mrl_06, ndims = 50)
so_mrl_06 <- RunUMAP(so_mrl_06, dims = 1:20)
so_mrl_06 <- FindNeighbors(so_mrl_06, dims = 1:20)

seurat_clust_algName <- "leiden" # "louvain" # 
seurat_clust_algNum <- ifelse(seurat_clust_algName == "leiden", 4, 1)
seurat_clust_res <- 0.5
so_mrl_06 <- FindClusters(so_mrl_06, resolution = seurat_clust_res, algorithm = seurat_clust_algNum)
#rename the clustering column to include the algorithm name
clustColName_old <- paste0("RNA_snn_res.", seurat_clust_res)
clustColName_new <- paste0("RNA_snn_res.", sprintf(seurat_clust_res, fmt = '%#.1f'), "_",seurat_clust_algName) 
so_mrl_06@meta.data <- df_rename_column(so_mrl_06@meta.data, clustColName_old, clustColName_new)

summary(so_mrl_06$nCount_RNA)
summary(so_mrl_06$nFeature_RNA)
summary(so_mrl_06$percent.mt)

# CALC SEURAT CLUSTER DEGS--------------------------------------

## bxsb_sick_kid_cd45 ------
bxsb_sick_kid_cd45_degs_clust <- FindAllMarkers(so_bxsb_sick_kid_cd45, logfc.threshold = 0.5, min.diff.pct = 0.1)
bxsb_sick_kid_cd45_degs_clust <- sc_seurat_deg_clean(bxsb_sick_kid_cd45_degs_clust)
writeDataFrameToText(bxsb_sick_kid_cd45_degs_clust, file.path(analysisFolder, "bxsb_sick_kid_cd45_degs_clust.txt"))

## mrl_06 ------
mrl_06_degs_clust <- FindAllMarkers(so_mrl_06, logfc.threshold = 0.5, min.diff.pct = 0.1)
mrl_06_degs_clust <- sc_seurat_deg_clean(mrl_06_degs_clust)
writeDataFrameToText(mrl_06_degs_clust, file.path(analysisFolder, "mrl_06_degs_clust.txt"))


# LOOK AT SEX GENES --------------------------------------

## bxsb_sick_kid_cd45 ------
#all yaa mice are male:
bxsb_sick_kid_cd45_sex.genes_means <- sc_seurat_aggregate_vars(so_bxsb_sick_kid_cd45, c("Xist", "Rps4x"))

# NZBW
nygc_nzbw_sex.genes_means <- sc_seurat_aggregate_vars(so_nygc_nzbw, c("Xist", "Rps4x"), group.by = "HTO_classification")

FeatureScatter(so_nygc_nzbw, "Xist", "Rps4x", jitter = T) 

lapply(nygc_nzbw_htos, function(x) {
  m <- so_nygc_nzbw@assays$RNA@data[, so_nygc_nzbw$HTO_classification == x]
  tableRates(m["Xist", ] > 0, m["Rps4x", ] > 0,  MARGIN = 0)
})





pdf(file.path(analysisFolder, paste0("mrl_06_umaps.pdf")), height = 6, width = 8)
DimPlot(so, group.by = "seurat_clusters", label = T)
if(nlevels(so$DF.classification)>1) { #only print singlet/doublet if relevant
  DimPlot(so, group.by = "DF.classification", cols = colors_two, label = T)
}
FeaturePlot(so, features_qc, order = T)
FeaturePlot(so, features_genes, order = T)
dev.off()

pdf(file.path(analysisFolder, paste0("mrl_06_vlns.pdf")), height = 6, width = 8)
VlnPlot(so, features_qc, group.by = "seurat_clusters", pt.size = 0, ncol = 2) 
if(nlevels(so$DF.classification)>1) { #only print singlet/doublet if relevant
  VlnPlot(so, features_qc, group.by = "DF.classification", ncol = 2) 
}
dev.off()

pdf(file.path(analysisFolder, paste0("mrl_06_nFeature_vs_nCount.pdf")), height = 6, width = 8)
FeatureScatter(so, "nCount_RNA", "nFeature_RNA", group.by = "seurat_clusters", shuffle =T)
if(nlevels(so$DF.classification)>1) { #only print singlet/doublet if relevant
  FeatureScatter(so, "nCount_RNA", "nFeature_RNA", group.by = "DF.classification", cols = colors_two, shuffle =T)
}
dev.off()