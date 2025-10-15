# mouse_integrated.R

# INITIALIZE TERRA/GOOGLE CLOUD - RELATED VARIABLES --------------------------------------
terra_project <- Sys.getenv('WORKSPACE_NAMESPACE')
terra_workspace <- Sys.getenv('WORKSPACE_NAME')
terra_bucket <- Sys.getenv('WORKSPACE_BUCKET')
terra_R_folder <- glue("{terra_bucket}/R")

#Copy this script from my persistent disk to the workspace bucket
system(glue("gsutil cp R_scripts/mouse_integrated.R {terra_R_folder}/R_scripts"),intern=TRUE)

if (FALSE){
  #Sync analysis files from my persistent disk to the workspace bucket
  system(glue("gsutil -m rsync -r analysis/ {terra_bucket}/analysis"), intern=TRUE)
  
  #Sync R data objects from my persistent disk to the workspace bucket
  system(glue("gsutil -m rsync -r R_data  {terra_R_folder}/R_data"), intern=TRUE)
  
  #Sync core R scripts from my persistent disk to the workspace bucket 
  system(glue("gsutil -m rsync -r R_scripts/core  {terra_R_folder}/R_scripts/core"), intern=TRUE)


  #sync FROM bucket TO persistent disk
  #R_data
  system(glue("gsutil -m rsync -r {terra_R_folder}/R_data R_data/"), intern=TRUE)
  
  #R_scripts
  system(glue("gsutil -m rsync -r {terra_R_folder}/R_scripts R_scripts/"), intern=TRUE)
}

# INITIALIZE--------------------------------------
library(DoubletFinder)
library(homologene)
library(org.Mm.eg.db)
library(parallel)
library(harmony)
library(VennDiagram)

core_folder <- "R_scripts/core"
rnaseqFolder <- core_folder # so code will work in Terra and on hacohenlab server
source(file.path(core_folder, "scRNAseq.R"))
project <- "lupus_mouse"

getwd()

# SET BASIC VARIABLES --------------------------------------

analysisFolder <- "analysis/integrated"
colors_two = c('#00BFC4', '#F8766D')

group.bys <- c("strain", "sample", "technology", "age", "cellIdent_old", "cellIdent")
features_qc <- c("nCount_RNA", "nFeature_RNA", "percent.mt","S.Score", "G2M.Score", "ccDiff.Score", "DF.score", "ISG.score")

features_genes <- list()
features_genes$Immune <- c("Ptprc")
features_genes$TNK <- c("Cd3d", "Cd8a", "Nkg7")
features_genes$BPlasma <- c("Cd79a")
features_genes$Myeloid <- c("Cd68") #, "Cd14")

seurat_raster.nCells <- 5000 #tell seurat to raster plots if they have more than this many cells, to reduce size
seurat_pt.size <- 0.1

seurat_clust_algName <- "leiden" # "louvain" #
seurat_clust_algNum <- ifelse(seurat_clust_algName == "leiden", 4, 1)
seurat_clust_method <- "igraph" #"matrix" # 

seurat_clust_res <- 0.8 #1.0

# CLEAN UP SEURAT OBJECTS BEFORE MERGING--------------------------------------

sos_toIntegrate_nygc <- readRDS("R_data/nyGenomeCenter/sos_toIntegrate_nygc.rds")
sos_toIntegrate_LRA <- readRDS("R_data/LRA/sos_toIntegrate_LRA.rds")

sample_idents <- c("nzbw", "yaa", "mrl_05", "mrl_06", "bxsb_02", "bxsb_03", "bxsb_04") 
strains <- c("nzbw", "yaa", "mrl", "bxsb")
sampleNames <- c("nzbw_Y1.Y2.Y3", "nzbw_S1.S2", "nzbw_S3",
                 "yaa_A.SLYRU", "yaa_B.young", "yaa_D.SLYRL+LU",
                 "mrl_05", "mrl_06",
                 "bxsb_02", "bxsb_03", "bxsb_04")
ages <- c("super young", "young", "sick")

# for(so_ident in sample_idents[c(1:2)]){
#   sos_toIntegrate_nygc[[so_ident]]@meta.data <- df_rename_column(sos_toIntegrate_nygc[[so_ident]]@meta.data, "seurat_clusters", "seurat_clusters_preMerge")
#   # sos_toIntegrate_nygc[[so_ident]]$technology <- "3'v2"
#   # sos_toIntegrate_nygc[[so_ident]]$sample <- paste0(so_ident, "_", sos_toIntegrate_nygc[[so_ident]]$sample)
# 
# }
# rm(so_ident)
# vars_saveByName(sos_toIntegrate_LRA, "R_data/LRA")
# vars_saveByName(sos_toIntegrate_nygc, "R_data/nyGenomeCenter/")

# MERGE ALL SEURAT OBJECTS INTO ONE--------------------------------------

so_mouse <- merge(sos_toIntegrate_nygc$nzbw, y = c(sos_toIntegrate_nygc$yaa,
                                                  sos_toIntegrate_LRA$mrl_05,
                                                  sos_toIntegrate_LRA$mrl_06,
                                                  sos_toIntegrate_LRA$bxsb_02,
                                                  sos_toIntegrate_LRA$bxsb_03,
                                                  sos_toIntegrate_LRA$bxsb_04),
                  add.cell.ids = sample_idents, project = "mouse")

so_mouse$strain <- factor(so_mouse$strain, strains)
so_mouse$sample <- factor(so_mouse$sample, sampleNames)
so_mouse$age <- factor(so_mouse$age, ages)

table(so_mouse$strain, so_mouse$technology, useNA = "ifany")
table(so_mouse$strain, so_mouse$sample, useNA = "ifany")
table(so_mouse$age, so_mouse$sample, useNA = "ifany")

so_mouse <- so_mouse[rowSums(so_mouse@assays$RNA@counts)>0, ] #reduce to genes with at least one count
# so_mouse <- so_mouse[sort(rownames(so_mouse)),] #put genes in alpha order

# GET RID OF SOME METADATA CLUTTER FROM THE MERGED OBJECT--------------------------------------
colnames(so_mouse@meta.data)

cols_to_remove <- c("HTO_maxID", "HTO_secondID", "HTO_margin", "HTO_classification.global", "hash.ID", "hashtag",
                    "HTO_snn_res.0.2", "prop.mito_nygc", "max.HTO.exp_nygc", "HTO_max_nygc", "HTO_maxID_nygc", "HTO_second_nygc",
                    "HTO_secondID_nygc", "HTO_margin_nygc", "HTO_classification_nygc", "HTO_classification.global_nygc", "HTO_shortID_nygc", "Y1_Y2_Y3_neg_nygc",
                    "S1_S2_neg_nygc", "S3_neg_nygc", "blood_neg_nygc", "Y1_Y2_Y3_pos_nygc", "S1_S2_pos_nygc", "S3_pos_nygc",
                    "blood_pos_nygc", "confidence_nygc", "singlet_nygc", "exp.in.HTO.classified_nygc", "res.0.6_nygc", "to.remove_nygc",
                    "nCount_RNA_nygc", "nFeature_RNA_nygc", "nCount_HTO_nygc", "nFeature_HTO_nygc", "RNA_snn_res.0.5", "DF.class",
                    "DF.isDoublet", "percent.mito_nygc", "HTO.ID_nygc", "RNA_snn_res.0.6_nygc", "seurat_clusters_nygc", "RNA_snn_res.0.3")

so_mouse@meta.data[,cols_to_remove] <- NULL

# RUN SEURAT PIPELINE ON MERGED OBJECT--------------------------------------
STAGE <- "initial"
analysisStageFolder <- file.path(analysisFolder, STAGE)

so_mouse_old <- so_mouse

so_mouse <- NormalizeData(so_mouse)
so_mouse <- FindVariableFeatures(so_mouse)#Let's start with the default hvg's and then try more elaborate sets
so_mouse <- ScaleData(so_mouse) 
so_mouse <- RunPCA(so_mouse)
so_mouse <- FindNeighbors(so_mouse, dims = 1:20) 
so_mouse <- RunUMAP(so_mouse, reduction = 'pca', dims = 1:20)  #, graph = "RNA_nn"
startTime <- Sys.time()
so_mouse <- FindClusters(so_mouse, resolution = seurat_clust_res, algorithm = seurat_clust_algNum, method = seurat_clust_method) #resolution = 0.8, algorithm = leiden (4) and method = igraph
Sys.time() - startTime
so_mouse@meta.data <- df_rename_column(so_mouse@meta.data, "RNA_snn_res.1", "RNA_snn_res.1.0")
gc()

# CALCULATE CELL CYCLE SCORES --------------------------------------
# see https://satijalab.org/seurat/articles/cell_cycle_vignette.html

cc.genes_s_human <- cc.genes.updated.2019$s.genes
cc.genes_s_mouse <- human2mouse(cc.genes_s_human)$mouseGene
cc.genes_g2m_human <- cc.genes.updated.2019$g2m.genes
cc.genes_g2m_mouse <- human2mouse(cc.genes_g2m_human)$mouseGene

so_mouse <- CellCycleScoring(so_mouse, s.features = cc.genes_s_mouse, g2m.features = cc.genes_g2m_mouse)
so_mouse$ccDiff.Score <- so_mouse$G2M.Score - so_mouse$S.Score

# PRINT QC PLOTS OF INITIAL DATA--------------------------------------

sc_seurat_printQCPlots(so_mouse, folder = file.path(analysisStageFolder,  "plots"))

# RUN HARMONY --------------------------------------
STAGE <- "harmonized"
analysisStageFolder <- file.path(analysisFolder, STAGE)

so_mouse_preHarm <- so_mouse

so_mouse <- RunHarmony(so_mouse, "strain", theta = 2, plot_convergence = TRUE)

# RUN SEURAT PIPELINE ON HARMONIZED OBJECT--------------------------------------
STAGE <- "harm"
analysisStageFolder <- file.path(analysisFolder, STAGE)

so_mouse@meta.data <- df_rename_column(so_mouse@meta.data, "seurat_clusters", "seurat_clusters_preHarm")
# so_mouse <- NormalizeData(so_mouse)
# so_mouse <- FindVariableFeatures(so_mouse)#Let's start with the default hvg's and then try more elaborate sets
# so_mouse <- ScaleData(so_mouse) 
# so_mouse <- RunPCA(so_mouse)
so_mouse <- FindNeighbors(so_mouse, reduction = "harmony", dims = 1:20) 
so_mouse <- RunUMAP(so_mouse, reduction = 'harmony', dims = 1:20)  #, graph = "RNA_nn"
so_mouse <- FindClusters(so_mouse, resolution = seurat_clust_res, algorithm = seurat_clust_algNum, method = seurat_clust_method) 
gc()

# PRINT QC PLOTS AND CLUSTER SUMMARY DATA FOR HARMONIZED DATA--------------------------------------

sc_seurat_printQCPlots(so_mouse, folder = file.path(analysisStageFolder,  "plots"))

clusterQC_harm <- sc_seurat_aggregate_vars(so_mouse, c(features_qc, unlist(features_genes)), group.by = "seurat_clusters", FUN = mean, include_n_and_r = T)
writeDataFrameToText(clusterQC_harm, file.path(analysisStageFolder, glue("clusterQC_{STAGE}.txt")))

# CALC CLUSTER DEGS OF HARMONIZED DATA--------------------------------------

message(glue("Calculating DEGs for {STAGE}..."))
degs_clust_harm <- sc_seurat_deg_clean(FindAllMarkers(so_mouse, logfc.threshold = 0.5, min.diff.pct = 0.1))
writeDataFrameToText(degs_clust_harm, file.path(analysisStageFolder, glue("degs_{STAGE}.txt")))

# SUBSET CLUSTERS TO KEEP  ---------------------------------------
#Paul selected clusters to keep -- not low quality, ILC, proliferating, non-myeloid

so_mouse_harm_preClean <- so_mouse

#load cluster QC info with Paul's annotations added.
clusterQC <- data.frame(fread(file.path(analysisStageFolder, "clusterQC_harm.txt")))

clusts <- clusterQC$cluster[clusterQC$keep == "Y"]
so_mouse <- subset(so_mouse_harm_preClean, subset = seurat_clusters %in% clusts)
rm(clusts)

so_mouse@meta.data <- droplevels(so_mouse@meta.data)
so_mouse <- so_mouse[rowSums(so_mouse@assays$RNA@counts)>0, ] #get rid of genes that now have no counts



# RUN SEURAT PIPELINE AND HARMONY ON CLEAN HARMONIZED OBJECT WITH DEFAULT HVGS--------------------------------------
STAGE <- "harm-clean"
analysisStageFolder <- file.path(analysisFolder, STAGE)

so_mouse@meta.data <- df_rename_column(so_mouse@meta.data, "seurat_clusters", "seurat_clusters_harm_preClean")

# so_mouse <- NormalizeData(so_mouse)
so_mouse <- FindVariableFeatures(so_mouse) #Let's start with the default hvg's and then try more elaborate sets
so_mouse <- ScaleData(so_mouse)
so_mouse <- RunPCA(so_mouse)
so_mouse <- RunHarmony(so_mouse, "strain", theta = 2, plot_convergence = TRUE)
so_mouse <- FindNeighbors(so_mouse, reduction = "harmony", dims = 1:20) 
so_mouse <- RunUMAP(so_mouse, reduction = 'harmony', dims = 1:20)  #, graph = "RNA_nn"

startTime <- Sys.time()
so_mouse <- FindClusters(so_mouse, resolution = seurat_clust_res, algorithm = seurat_clust_algNum, method = seurat_clust_method)
Sys.time() - startTime
rm(startTime)

gc()

# PRINT QC PLOTS AND CLUSTSER SUMMARY DATA FOR HARMONIZED DATA WITH DEFAULT HVGS--------------------------------------

sc_seurat_printQCPlots(so_mouse, folder = file.path(analysisStageFolder,  "plots"))

clusterQC_harm_clean <- sc_seurat_aggregate_vars(so_mouse, c(features_qc, unlist(features_genes)), group.by = "seurat_clusters", FUN = mean, include_n_and_r = T)
writeDataFrameToText(clusterQC_harm_clean, file.path(analysisStageFolder, glue("clusterQC_{STAGE}.txt")))

vars_saveByName(so_mouse, "R_data/integrated/")

# CALC CLUSTER DEGS OF CLEANED HARMONIZED DATA WITH DEFAULT HVGS--------------------------------------

message(glue("Calculating DEGs for {STAGE}..."))
degs_clust_harm_clean <- sc_seurat_deg_clean(FindAllMarkers(so_mouse, logfc.threshold = 0.5, min.diff.pct = 0.1))
writeDataFrameToText(degs_clust_harm_clean, file.path(analysisStageFolder, glue("degs_{STAGE}.txt")))

aggregate(degs_clust_harm_clean$pct.dif>0.4 & degs_clust_harm_clean$p_val_adj<0.05, by = list(degs_clust_harm_clean$cluster), FUN = sum)

# RUN SEURAT PIPELINE AND HARMONY ON CLEAN HARMONIZED OBJECT USING SPECIAL HVG WITHOUT RE-HARMONIZING--------------------------------------
STAGE <- "harm-clean-hvg.special_no.harm"
analysisStageFolder <- file.path(analysisFolder, STAGE)

so_mouse@meta.data <- df_rename_column(so_mouse@meta.data, "seurat_clusters_harm_louvain", "seurat_clusters_harm_louvain_hvg.default")

hvg.default <- VariableFeatures(so_mouse)

# so_mouse <- NormalizeData(so_mouse)
source("R_scripts/getTopVarGenesByRankAcrossStrains.R")
hvg.special2 <- getTopVarGenesByRankAcrossStrains(so_mouse)

venn::venn(list(hvg.default, hvg.special), snames = c("hvg.default", "hvg.special"), main = "so_mouse_harmonized HVGs")
# so_mouse <- FindVariableFeatures(so_mouse)
VariableFeatures(so_mouse) <- hvg.special
so_mouse <- ScaleData(so_mouse)
so_mouse <- RunPCA(so_mouse)
#don't run harmony, so we can see what effect the special hvg's have
#so_mouse <- RunHarmony(so_mouse, "strain", theta = 2, plot_convergence = TRUE)
so_mouse <- FindNeighbors(so_mouse, reduction = "pca", dims = 1:20) 
so_mouse <- RunUMAP(so_mouse, reduction = 'pca', dims = 1:20)  #, graph = "RNA_nn"

startTime <- Sys.time()
so_mouse <- FindClusters(so_mouse, resolution = seurat_clust_res, algorithm = seurat_clust_algNum, method = seurat_clust_method)
Sys.time() - startTime
rm(startTime)

gc()

# PRINT QC PLOTS AND CLUSTER SUMMARY DATA FOR HARMONIZED DATA USING SPECIAL HVG WITHOUT REHARMONIZING--------------------------------------

sc_seurat_printQCPlots(so_mouse, folder = file.path(analysisStageFolder,  "plots"))

clusterQC_harm_clean <- sc_seurat_aggregate_vars(so_mouse, c(features_qc, unlist(features_genes)), group.by = "seurat_clusters", FUN = mean, include_n_and_r = T)
writeDataFrameToText(clusterQC_harm_clean, file.path(analysisStageFolder, glue("clusterQC_{STAGE}.txt")))

vars_saveByName(so_mouse, "R_data/integrated/")

# RUN SEURAT PIPELINE AND HARMONY ON CLEAN HARMONIZED OBJECT USING SPECIAL HVG--------------------------------------
STAGE <- "harm-clean-hvg.special"
analysisStageFolder <- file.path(analysisFolder, STAGE)

so_mouse@meta.data <- df_rename_column(so_mouse@meta.data, "seurat_clusters", "seurat_clusters_harm.clean_hvg.special_noHarm")


# so_mouse <- FindVariableFeatures(so_mouse)
# VariableFeatures(so_mouse) <- hvg.special
#so_mouse <- ScaleData(so_mouse)
#so_mouse <- RunPCA(so_mouse)
#this time, run Harmony
so_mouse <- RunHarmony(so_mouse, "strain", theta = 2, plot_convergence = TRUE)
so_mouse <- FindNeighbors(so_mouse, reduction = "harmony", dims = 1:20) 
so_mouse <- RunUMAP(so_mouse, reduction = 'harmony', dims = 1:20)  #, graph = "RNA_nn"

startTime <- Sys.time()
so_mouse <- FindClusters(so_mouse, resolution = seurat_clust_res, algorithm = seurat_clust_algNum, method = seurat_clust_method)
Sys.time() - startTime
rm(startTime)

gc()

# PRINT QC PLOTS AND CLUSTER SUMMARY DATA FOR HARMONIZED DATA USING SPECIAL HVG--------------------------------------

sc_seurat_printQCPlots(so_mouse, folder = file.path(analysisStageFolder,  "plots"))

clusterQC_harm_clean_hvg.special <- sc_seurat_aggregate_vars(so_mouse, c(features_qc, unlist(features_genes)), group.by = "seurat_clusters", FUN = mean, include_n_and_r = T)
writeDataFrameToText(clusterQC_harm_clean_hvg.special, file.path(analysisStageFolder, glue("clusterQC_{STAGE}.txt")))

# CALC CLUSTER DEGS OF CLEANED HARMONIZED DATA WITH SPECIAL HVGS--------------------------------------

message(glue("Calculating DEGs for {STAGE}..."))
degs_clust_harm_clean_hvg.special <- sc_seurat_deg_clean(FindAllMarkers(so_mouse, logfc.threshold = 0.5, min.diff.pct = 0.1))
writeDataFrameToText(degs_clust_harm_clean_hvg.special, file.path(analysisStageFolder, glue("degs_{STAGE}.txt")))

aggregate(degs_clust_harm_clean_hvg.special$pct.dif>0.4 & degs_clust_harm_clean_hvg.special$p_val_adj<0.05, by = list(degs_clust_harm_clean_hvg.special$cluster), FUN = sum)

vars_saveByName(so_mouse, "R_data/integrated/")

# REMOVE CLUSTER 13 FROM HVG.DEFAULT SEURAT OBJECT  ---------------------------------------
#Throw out cluster 13 from previous iteration. Paul did not see recognizable
#DEGs and it has no DEG with PCT.diff > 0,5. It is diffuse and in two parts
#on the UMAP. 

so_mouse <- subset(so_mouse, subset = seurat_clusters_harm_louvain != 13)

so_mouse@meta.data <- droplevels(so_mouse@meta.data)
so_mouse <- so_mouse[rowSums(so_mouse@assays$RNA@counts)>0, ] #get rid of genes that now have no counts

# RUN SEURAT PIPELINE AND HARMONY ON CLEAN HARMONIZED OBJECT WITH DEFAULT HVGS WIHTOUT CLUSTER 13--------------------------------------
STAGE <- "harm-clean2"
analysisStageFolder <- file.path(analysisFolder, STAGE)

#so_mouse@meta.data <- df_rename_column(so_mouse@meta.data, "seurat_clusters", "seurat_clusters_harm_preClean")

# so_mouse <- NormalizeData(so_mouse)
so_mouse <- FindVariableFeatures(so_mouse) #Let's start with the default hvg's and then try more elaborate sets
so_mouse <- ScaleData(so_mouse)
so_mouse <- RunPCA(so_mouse)
so_mouse <- RunHarmony(so_mouse, "strain", theta = 2, plot_convergence = TRUE)
so_mouse <- FindNeighbors(so_mouse, reduction = "harmony", dims = 1:20) 
so_mouse <- RunUMAP(so_mouse, reduction = 'harmony', dims = 1:20)  #, graph = "RNA_nn"

startTime <- Sys.time()
so_mouse <- FindClusters(so_mouse, resolution = seurat_clust_res, algorithm = seurat_clust_algNum, method = seurat_clust_method)
Sys.time() - startTime
rm(startTime)

gc()

vars_saveByName(so_mouse, "R_data/integrated/")

# PRINT QC PLOTS AND CLUSTER SUMMARY DATA FOR HARMONIZED DATA WITH DEFAULT HVGS--------------------------------------
#c("dimPlots", "dimPlots_split", "violins_QC"))
sc_seurat_printQCPlots(so_mouse, folder = file.path(analysisStageFolder,  "plots"), whichPlots = c("dimPlots_split", "violins_QC"))

clusterQC_harm_clean2_res1.6 <- sc_seurat_aggregate_vars(so_mouse, c(features_qc, unlist(features_genes)), group.by = "seurat_clusters", FUN = mean, include_n_and_r = T)
writeDataFrameToText(clusterQC_harm_clean2_res1.6, file.path(analysisStageFolder, glue("clusterQC_{STAGE}.txt")))


# CALC CLUSTER DEGS OF CLEANED HARMONIZED DATA WITH DEFAULT HVGS--------------------------------------

message(glue("Calculating DEGs for {STAGE}..."))
degs_clust_harm_clean2 <- sc_seurat_deg_clean(FindAllMarkers(so_mouse, logfc.threshold = 0.5, min.diff.pct = 0.1))
writeDataFrameToText(degs_clust_harm_clean2_res1.6, file.path(analysisStageFolder, glue("degs_{STAGE}.txt")))

aggregate(degs_clust_harm_clean2$pct.dif>0.4 & degs_clust_harm_clean2$p_val_adj<0.05, by = list(degs_clust_harm_clean2$cluster), FUN = sum)

# SUBSET TO JUST CLUSTER 11 TO SEE IF WE CAN SPLIT IT UP--------------------------------------
so_mouse_hvg.default_no13 <- so_mouse

so_mouse <- subset(so_mouse, subset = RNA_snn_res.0.8==11)
so_mouse@meta.data <- droplevels(so_mouse@meta.data)
so_mouse <- so_mouse[rowSums(so_mouse@assays$RNA@counts)>0, ] #get rid of genes that now have no counts

# RUN SEURAT PIPELINE ON CLUSTER 11--------------------------------------
STAGE <- "harm-clean2-clust11"
analysisStageFolder <- file.path(analysisFolder, STAGE)

#so_mouse@meta.data <- df_rename_column(so_mouse@meta.data, "seurat_clusters", "seurat_clusters_harm_preClean")

# so_mouse <- NormalizeData(so_mouse)
so_mouse <- FindVariableFeatures(so_mouse) #Let's start with the default hvg's and then try more elaborate sets
so_mouse <- ScaleData(so_mouse)
so_mouse <- RunPCA(so_mouse)
# so_mouse <- RunHarmony(so_mouse, "strain", theta = 2, plot_convergence = TRUE)
so_mouse <- FindNeighbors(so_mouse, reduction = "harmony", dims = 1:8) 
so_mouse <- RunUMAP(so_mouse, reduction = 'harmony', dims = 1:8)  #, graph = "RNA_nn"

seurat_clust_res <- 0.25
so_mouse <- FindClusters(so_mouse, resolution = seurat_clust_res, algorithm = seurat_clust_algNum, method = seurat_clust_method)

# PRINT QC PLOTS AND CLUSTSER SUMMARY DATA FOR HARMONIZED DATA WITH DEFAULT HVGS--------------------------------------
sc_seurat_printQCPlots(so_mouse, folder = file.path(analysisStageFolder,  "plots"))

clusterQC_harm_clean2_clust11 <- sc_seurat_aggregate_vars(so_mouse, c(features_qc, unlist(features_genes)), group.by = "seurat_clusters", FUN = mean, include_n_and_r = T)
writeDataFrameToText(clusterQC_harm_clean2_clust11, file.path(analysisStageFolder, glue("clusterQC_{STAGE}.txt")))

# CALC CLUSTER DEGS OF CLEANED HARMONIZED DATA WITH DEFAULT HVGS--------------------------------------
message(glue("Calculating DEGs for {STAGE}..."))
degs_clust_harm_clean2_clust11 <- sc_seurat_deg_clean(FindAllMarkers(so_mouse, logfc.threshold = 0.5, min.diff.pct = 0.1))
writeDataFrameToText(degs_clust_harm_clean2_clust11, file.path(analysisStageFolder, glue("degs_{STAGE}.txt")))

aggregate(degs_clust_harm_clean2$pct.dif>0.4 & degs_clust_harm_clean2$p_val_adj<0.05, by = list(degs_clust_harm_clean2$cluster), FUN = sum)


# LOAD PAUL'S FINAL S.O. WITH ANNOTATED CLUSTER IDENTS --------------------------------------
so_mouse <- readRDS("R_data/integrated/so_mouse_default.hvg_pjh.annotations.rds")

# clean up some meta-data
so_mouse@meta.data <- df_rename_column(so_mouse@meta.data, "cell_idents", "cellIdent") #rename this column

table(so_mouse$cellIdent)
table(so_mouse$cellIdent, so_mouse$seurat_clusters)

#sort cellIdent
cellIdents <- sort(levels(so_mouse$cellIdent))
so_mouse$cellIdent <- factor(so_mouse$cellIdent, cellIdent)

cols_to_remove <- grep("seurat_clusters_", colnames(so_mouse@meta.data), value = T) #old seurat clusters (note underscore)
so_mouse@meta.data <- df_remove_columns(so_mouse@meta.data, cols_to_remove)
cols_to_remove <- grep("RNA_snn_res", colnames(so_mouse@meta.data), value = T) 
so_mouse@meta.data <- df_remove_columns(so_mouse@meta.data, cols_to_remove)
rm(cols_to_remove)

DimPlot(so_mouse, group.by = "cellIdent", label = T, shuffle = T)
FeaturePlot(so_mouse, "Xcr1", order = T)


# RUN SEURAT PIPELINE AND HARMONY ON CLEAN HARMONIZED OBJECT USING SPECIAL HVG TAKE 2--------------------------------------
#I'm not sure I had the right special hvg, so we'll recalculate them
STAGE <- "harm-clean-hvg.special2"
analysisStageFolder <- file.path(analysisFolder, STAGE)

so_mouse@meta.data <- df_rename_column(so_mouse@meta.data, "seurat_clusters", "seurat_clusters_old")
so_mouse@meta.data <- df_rename_column(so_mouse@meta.data, "cellIdent", "cellIdent_old")
so_mouse$cellIdent_old <- factor(so_mouse$cellIdent_old, cellIdents)

# so_mouse <- FindVariableFeatures(so_mouse)
VariableFeatures(so_mouse) <- getTopVarGenesByRankAcrossStrains(so_mouse)
so_mouse <- ScaleData(so_mouse)
so_mouse <- RunPCA(so_mouse)
so_mouse <- RunHarmony(so_mouse, "strain", theta = 2, plot_convergence = TRUE)
so_mouse <- FindNeighbors(so_mouse, reduction = "harmony", dims = 1:20) 
so_mouse <- RunUMAP(so_mouse, reduction = 'harmony', dims = 1:20)  #, graph = "RNA_nn"

#calc ISG score
genes_ISG_hs <- readVector("gene_lists/ISGs_hs_sherry.txt")
genes_ISG_ms <- sort(unique(human2mouse(genes_ISG_hs)$mouseGene))
so_mouse <- AddModuleScore(so_mouse, list(genes_ISG_ms))
so_mouse@meta.data <- df_rename_column(so_mouse@meta.data, "Cluster1", "ISG.score")
rm(genes_ISG_hs)


seurat_clust_reses <- c(1.0, 1.2, 1.4, 1.6, 1.8, 2.0)
for(res in seurat_clust_reses){
  message(res)
  so_mouse <- FindClusters(so_mouse, resolution = res, algorithm = seurat_clust_algNum, method = seurat_clust_method)
  clustColName_old <- glue("RNA_snn_res.{res}")
  clustColName_new <- glue("RNA_snn_res.{sprintf(res, fmt = '%#.1f')}") #want 1 to appear as 1.0
  so_mouse@meta.data <- df_rename_column(so_mouse@meta.data, clustColName_old, clustColName_new)
  so_mouse@meta.data[,clustColName_new] <- as.factor(sprintf(so_mouse@meta.data[,clustColName_new], fmt = '%02d')) #to fix alphabetical ordering of clusters ("1", "10", "2", etc.)
  so_mouse$seurat_clusters <- so_mouse@meta.data[,clustColName_new]
}

gc()

# PRINT QC PLOTS AND CLUSTER SUMMARY DATA FOR HARMONIZED DATA USING SPECIAL HVG TAKE 2--------------------------------------

sc_seurat_printQCPlots(so_mouse, folder = file.path(analysisStageFolder,  "plots"), whichPlots = c("dimPlots_split")) #, whichPlots = c("dimPlots_split") "dimPlots_split", "violins_QC"

clusterQC_harm_clean_hvg.special2 <- lapply(seurat_clust_reses, function(x){
  sc_seurat_aggregate_vars(so_mouse, c(features_qc, unlist(features_genes), genes_pjh), group.by = paste0("RNA_snn_res.",sprintf("%.1f", x)), FUN = mean, include_n_and_r = T)
})
names(clusterQC_harm_clean_hvg.special2) <- paste0("res.",sprintf("%.1f", seurat_clust_reses))

for(i in 1:length(seurat_clust_reses)){
  res <- seurat_clust_reses[i]
  writeDataFrameToText(clusterQC_harm_clean_hvg.special2[[i]], file.path(analysisStageFolder, "clusterQC", glue("clusterQC_{STAGE}_res.{sprintf(\"%.1f\", res)}.txt")))
}
rm(i, res)


#Tables of seurat clusters vs cellIdents for each resolution
mouse_clusts_vs_cellIdents <- lapply(seurat_clust_reses, function(x){
  tableDF(so_mouse@meta.data[, paste0("RNA_snn_res.",sprintf("%.1f", x))], so_mouse$cellIdent_old)
})
names(mouse_clusts_vs_cellIdents) <- paste0("res.",sprintf("%.1f", seurat_clust_reses))

for(i in 1:length(seurat_clust_reses)){
  res <- seurat_clust_reses[i]
  writeDataFrameToText(mouse_clusts_vs_cellIdents[[i]], file.path(analysisStageFolder, "clusts.vs.cellIdents", glue("clusts.vs.cellIdents_{STAGE}_res.{sprintf(\"%.1f\", res)}.txt")))
}
rm(i, res)

# CALC CLUSTER DEGS OF CLEANED HARMONIZED DATA WITH SPECIAL HVGS TAKE 2--------------------------------------

message(glue("Calculating DEGs for {STAGE}..."))
degs_clust_harm_clean2_hvg.special2 <- list()
for(i in 1:length(seurat_clust_reses)){
  res <- seurat_clust_reses[i]
  message(glue("...res={res}"))
  
  Idents(so_mouse) <- so_mouse@meta.data[,paste0("RNA_snn_res.",sprintf("%.1f", res))]
  degs <- sc_seurat_deg_clean(FindAllMarkers(so_mouse, logfc.threshold = 0.5, min.diff.pct = 0.1))
  writeDataFrameToText(degs, file.path(analysisStageFolder, "degs", glue("degs_{STAGE}_res.{sprintf(\"%.1f\", res)}.txt")))
  degs_clust_harm_clean2_hvg.special2[[paste0("res.",sprintf("%.1f", res))]] <- degs
  
}
rm(i, res, degs)

#Count up and down DEGs
degs_summary_clust_harm_clean2_hvg.special2 <- list()
for(resName in names(degs_clust_harm_clean2_hvg.special2)){
  degs <- degs_clust_harm_clean2_hvg.special2[[resName]]
  degs <- degs[degs$p_val_adj<0.05,]
  degs_summary_clust_harm_clean2_hvg.special2[[resName]] <- tableDF(degs$cluster, degs$avg_log2FC>0, colNames = c("Up", "Down"))
  writeDataFrameToText(degs_summary_clust_harm_clean2_hvg.special2[[resName]], file.path(analysisStageFolder, "degs_summary", glue("degs_summary_{STAGE}_{resName}.txt")))
}
rm(resName, degs)
lapply(degs_clust_harm_clean2_hvg.special2, function(x) aggregate(x$pct.dif>0.3 & x$p_val_adj<0.05, by = list(x$cluster), FUN = sum))

vars_saveByName(so_mouse, "R_data/integrated/")

# SET CELLIDENTS FOR CLEANED HARMONIZED DATA WITH SPECIAL HVGS TAKE 2--------------------------------------
# Load from Paul's assignments based on res.1.6 cluster data

clust_cellIdents <- readVector("analysis/integrated/harm-clean-hvg.special2/cluster_cellIdents_pjh.txt")
#clusters 1, 2, 3. etc.
so_mouse$cellIdent <- as.factor(clust_cellIdents[as.integer(so_mouse$RNA_snn_res.1.6)])

#--------------------------------------
# BEGIN INTEGRATED ANALYSIS --------------------------------------
#--------------------------------------

# CALC cellIdent DEGS --------------------------------------
STAGE <- "cellIdent2"
analysisStageFolder <- file.path(analysisFolder, STAGE)

Idents(so_mouse) <- so_mouse$cellIdent

message(glue("Calculating DEGs for cellIdent..."))
degs_cellIdent <- sc_seurat_deg_clean(FindAllMarkers(so_mouse, logfc.threshold = 0.5, min.diff.pct = 0.1), clusterColName = "cellIdent")
writeDataFrameToText(degs_cellIdent, file.path(analysisStageFolder, glue("degs_{STAGE}.txt")))


# REMOVE ISG CLUSTER AND RERUN PIPELINE --------------------------------------
analysisFolder <- "analysis/integrated"
STAGE <- "harm-clean2-noISG"
analysisStageFolder <- file.path(analysisFolder, STAGE)

so_mouse_inclISG <- so_mouse
mouse_hvg_default_inclISG <- VariableFeatures(so_mouse_inclISG)

so_mouse <- subset(so_mouse, cellIdent != "ISG")
so_mouse$cellIdent.inclISG <- so_mouse$cellIdent #to help set cellIdents after reclustering

#Let's calc hvg's that tend to be variable within each strain
#rather than distinguishing strains from eachother
mouse_hvg_special <- getTopVarGenesByRankAcrossStrains(so_mouse)

# so_mouse <- NormalizeData(so_mouse)
so_mouse <- FindVariableFeatures(so_mouse) #Let's calc the default hvg's and then try more elaborate sets

#compare default hvgs with and without ISGs
n.venn(VariableFeatures(so_mouse_inclISG), VariableFeatures(so_mouse))
# 36 1964   36 not much difference

#compare default and special hvgs (without ISGs)
n.venn(VariableFeatures(so_mouse), mouse_hvg_special)
#855 1145  856 big difference

#Let's go with the special hvgs
VariableFeatures(so_mouse) <- mouse_hvg_special
so_mouse <- ScaleData(so_mouse)
so_mouse <- RunPCA(so_mouse)
so_mouse <- RunHarmony(so_mouse, "strain", theta = 2, max.iter.harmony = 50, plot_convergence = TRUE)
so_mouse <- FindNeighbors(so_mouse, reduction = "harmony", dims = 1:20) #"pca"
so_mouse <- RunUMAP(so_mouse, reduction = "harmony", dims = 1:20)  #, graph = "RNA_nn"; "pca"

seurat_clust_reses <- c(1.0, 1.2, 1.4, 1.6, 1.8, 2.0)
for(res in seurat_clust_reses){
  message(res)
  so_mouse <- FindClusters(so_mouse, resolution = res, algorithm = seurat_clust_algNum, method = seurat_clust_method)
  clustColName_old <- glue("RNA_snn_res.{res}")
  clustColName_new <- glue("RNA_snn_res.{sprintf(res, fmt = '%#.1f')}") #want 1 to appear as 1.0
  so_mouse@meta.data <- df_rename_column(so_mouse@meta.data, clustColName_old, clustColName_new)
  so_mouse@meta.data[,clustColName_new] <- as.factor(sprintf(so_mouse@meta.data[,clustColName_new], fmt = '%02d')) #to fix alphabetical ordering of clusters ("1", "10", "2", etc.)
}

gc()

vars_saveByName(so_mouse, "R_data/integrated/", name = "so_mouse_noISG_hvg.special")


# PRINT QC PLOTS AND CLUSTER SUMMARY DATA NO ISGS, SPECIAL HVG--------------------------------------
# , whichPlots = #c("dimPlots", "dimPlots_split", "violins_QC")

clusterQC_noISG_hvg.special <- lapply(seurat_clust_reses, function(x){
  sc_seurat_aggregate_vars(so_mouse, c(features_qc, unlist(features_genes), genes_pjh), group.by = paste0("RNA_snn_res.",sprintf("%.1f", x)), FUN = mean, include_n_and_r = T)
})
names(clusterQC_noISG_hvg.special) <- paste0("res.",sprintf("%.1f", seurat_clust_reses))

for(i in 1:length(seurat_clust_reses)){
  res <- seurat_clust_reses[i]
  writeDataFrameToText(clusterQC_noISG_hvg.special[[i]], file.path(analysisStageFolder, glue("clusterQC_{STAGE}_res.{sprintf(\"%.1f\", res)}.txt")))
}
rm(i, res)

sc_seurat_printQCPlots(so_mouse, folder = file.path(analysisStageFolder,  "plots"), whichPlots = c("dimPlots")) #, whichPlots = c("dimPlots_split") "dimPlots_split", "violins_QC"

#Tables of seurat clusters vs cellIdents for each resolution
mouse_clusts_vs_cellIdents <- lapply(seurat_clust_reses, function(x){
  tableDF(so_mouse@meta.data[, paste0("RNA_snn_res.",sprintf("%.1f", x))], so_mouse$cellIdent)
})
names(mouse_clusts_vs_cellIdents) <- paste0("res.",sprintf("%.1f", seurat_clust_reses))

for(i in 1:length(seurat_clust_reses)){
  res <- seurat_clust_reses[i]
  writeDataFrameToText(mouse_clusts_vs_cellIdents[[i]], file.path(analysisStageFolder, glue("clusts.vs.cellIdents_{STAGE}_res.{sprintf(\"%.1f\", res)}.txt")))
}
rm(i, res)

# CALC CLUSTER DEGS OF WITHOUT ISG WITH SPECIAL HVGS--------------------------------------
message(glue("Calculating DEGs for {STAGE}..."))
degs_clust_harm_clean2_noISG_hvg.special <- list()
for(i in 1:length(seurat_clust_reses)){
  res <- seurat_clust_reses[i]
  message(glue("...res={res}"))
  
  Idents(so_mouse) <- so_mouse@meta.data[,paste0("RNA_snn_res.",sprintf("%.1f", res))]
  degs <- sc_seurat_deg_clean(FindAllMarkers(so_mouse, logfc.threshold = 0.5, min.diff.pct = 0.1))
  writeDataFrameToText(degs, file.path(analysisStageFolder, glue("degs_{STAGE}_res.{sprintf(\"%.1f\", res)}.txt")))
  degs_clust_harm_clean2_noISG_hvg.special[[paste0("res.",sprintf("%.1f", res))]] <- degs
  
}
rm(i, res, degs)

#Count up and down DEGs
degs_summary_clust_harm_clean2_noISG_hvg.special <- list()

for(resName in names(degs_clust_harm_clean2_noISG_hvg.special)){
  degs <- degs_clust_harm_clean2_noISG_hvg.special[[resName]]
  degs <- degs[degs$p_val_adj<0.05,]
  degs_summary_clust_harm_clean2_noISG_hvg.special[[resName]] <- tableDF(degs$cluster, degs$avg_log2FC>0, colNames = c("Up", "Down"))
  writeDataFrameToText(degs_summary_clust_harm_clean2_noISG_hvg.special[[resName]], file.path(analysisStageFolder, glue("degs_summary_{STAGE}_{resName}.txt")))
}
rm(resName, degs)


# SET CELLIDENTS WITHOUT ISG--------------------------------------
table(so_mouse$seurat_clusters, so_mouse$cellIdent.inclISG)

# SCRATCH --------------------------------------

genes_pjh <- c("Cd68", "Csf1r", "Itgam", "Ly6c2", "Fn1","F13a1", "Ccr2", "Clec4n", "Capg", "Cstb", "Cd81", "Cd74", "Adgre1", "Maf", "C3ar1", "C1qa", "Mmp13", "Mertk", "Axl", "Gas6", "Nr4a1", "Itgal", "Adgre4","Fcrl5", "Fcgr4","Nr1h3", "Itgax", "Flt3", "Dpp4", "Cd209a", "Xcr1", "Ccr7", "Siglech")
# genes_pjh <- c("Nr4a1", "Itgal", "Adgre4","Fcrl5", "Fcgr4","Nr1h3", "Itgax")
plots.per.page <- 9
genes_pjh_by_page <- split(genes_pjh, ceiling(1:length(genes_pjh)/plots.per.page))
fig.size(8,10)
pdf(file.path(file.path(analysisStageFolder,  "plots"), glue("featurePlots_genes_pjh_{STAGE}.pdf")), width = 10, height = 8) 
for(genes in genes_pjh_by_page){ #break it up seveal pages
  print(FeaturePlot(so_mouse, features = genes, pt.size = 0.2, order = F, ncol = 3, raster = T) +
          plot_annotation(STAGE)) #do order = F to be consistent with how Paul did it
}
dev.off()

FeatureScatter(so_mouse, "nFeature_RNA", "percent.mt", group.by = "sample", pt.size = 0.5,shuffle = T) +
  facet_wrap(so_mouse$seurat_clusters, ncol = 4)
