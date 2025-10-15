#yaa_nzbw.R

# INITIALIZE TERRA/GOOGLE CLOUD - RELATED VARIABLES --------------------------------------
terra_project <- Sys.getenv('WORKSPACE_NAMESPACE')
terra_workspace <- Sys.getenv('WORKSPACE_NAME')
terra_bucket <- Sys.getenv('WORKSPACE_BUCKET')
terra_R_folder <- glue("{terra_bucket}/R")

#Copy this script from my persistent disk to the workspace bucket
system(glue("gsutil cp R_scripts/yaa_nzbw.R {terra_R_folder}/R_scripts"),intern=TRUE)

if (FALSE){
  #Sync analysis files from my persistent disk to the workspace bucket
  system(glue("gsutil -m rsync -r analysis/ {terra_bucket}/analysis"), intern=TRUE)
  
  #Sync R data objects from my persistent disk to the workspace bucket
  system(glue("gsutil -m rsync -r R_data  {terra_R_folder}/R_data"), intern=TRUE)
  
  #Sync core R scripts from my persistent disk to the workspace bucket 
  system(glue("gsutil -m rsync -r R_scripts/core  {terra_R_folder}/R_scripts/core"), intern=TRUE)
}

#sync FROM bucket TO persistent disk
#R_ata
system(glue("gsutil -m rsync -r {terra_R_folder}/R_data R_data/"), intern=TRUE)

#R_scripts
system(glue("gsutil -m rsync -r {terra_R_folder}/R_scripts R_scripts/"), intern=TRUE)


# INITIALIZE--------------------------------------
library(DoubletFinder)
library(homologene)
library(org.Mm.eg.db)
library(parallel)
library(VennDiagram)

core_folder <- "R_scripts/core"
rnaseqFolder <- core_folder # so code will work in Terra and on hacohenlab server
source(file.path(core_folder, "scRNAseq.R"))
project <- "lupus_mouse"

getwd()

# LOAD 10X RNA DATA --------------------------------------

nygc_10x_folder <- "data/nyGenomeCenter/cellranger_output"
strains <- c("nzbw", "yaa")
#put gene expression matrices in a list
data_10x_RNA <- list()
for(strain in strains){
  message(paste("loading expression data for", strain))
  data_10x_RNA[[strain]] <- Read10X(file.path(nygc_10x_folder, paste0(strain, "_rna") , "filtered_feature_bc_matrix"), strip.suffix = T)
}
rm(strain)

# LOAD HASHTAG COUNTS --------------------------------------
# We dont' need this per se, it was already used by the Cumulus DemuxEM to
# produce resulsts we'll use directly below, but we load this data,
# so we can inspect it and compare it to analogous data that the NYGC people generated.

data_10x_hto_counts_djl <- lapply(strains, function(x){
  a <- as.data.frame(t(data.frame(fread(glue("data/nyGenomeCenter/cellranger_output/{x}_hto/{x}_hto.hashing.csv")), row.names = 1)))
  a$tot <- rowSums(a)
  a$cellName <- rownames(a)
  
  a
})
names(data_10x_hto_counts_djl) <- strains



# LOAD 10X DEMULTIPLEXING DATA --------------------------------------

demuxEM_USE <- FALSE

if(demuxEM_USE){
  #see https://cumulus.readthedocs.io/en/stable/demultiplexing.html#load-demultiplexing-results-into-python-and-r
  library(reticulate)
  py.peg <- import("pegasusio", convert = TRUE)
  
  #put demux info in a list
  data_10x_demux_djl <- list()
  for(strain in strains){
    message(paste("loading demux info for", strain))
    zarr <- py.peg$read_input(file.path("data/nyGenomeCenter/demux_output", strain, paste0(strain, ".out.demuxEM.zarr.zip")))
    obs <- droplevels(zarr$obs) #[zarr$obs$demux_type != "unknown",]keep only singlet and doublet (~99.7% of cells)
    obs$assignment <- gsub("Sample_", "", obs$assignment) #e.g. "Sample_1" -> "1"; "Sample_1,Sample_2" -> "1,2"
    obs$cellName <- rownames(obs)
    data_10x_demux_djl[[strain]] <-  obs
  }
  rm(strain, zarr, obs)
}


# MERGE MY HTO COUNTS DATA AND DEMUX DATA--------------------------------------
if(demuxEM_USE){
  data_10x_hto_counts_demux_djl <- list()
  for (strain in strains){
    data_10x_hto_counts_demux_djl[[strain]] <- merge(data_10x_hto_counts_djl[[strain]], data_10x_demux_djl[[strain]], by = "cellName", all = T)
    rownames(data_10x_hto_counts_demux_djl[[strain]]) <- data_10x_hto_counts_demux_djl[[strain]]$cellName
  }
}


# REDUCE 10X RNA AND DEMULTIPLEXING DATA to common cells--------------------------------------

if(demuxEM_USE){
  #compare number of cells in RNA and demux data
  ncells_rna <- sapply(data_10x_RNA, ncol)
  ncells_demux <- sapply(data_10x_demux_djl, nrow)
  
  venn::venn(list(colnames(data_10x_RNA$nzbw), rownames(data_10x_demux_djl$nzbw)))
  venn::venn(list(colnames(data_10x_RNA$yaa), rownames(data_10x_demux_djl$yaa)))
  cellNames_rna.intersect.demux <- sapply(strains, function(x) intersect(colnames(data_10x_RNA[[x]]), rownames(data_10x_demux_djl[[x]])))
  ncells_rna.intersect.demux <- sapply(cellNames_rna.intersect.demux, length)
  
  #reduce RNA matrices to just the cells that are also in the demux data frames
  data_10x_RNA <- sapply(strains, function(x) data_10x_RNA[[x]][,cellNames_rna.intersect.demux[[x]]])
  # m_rna <- do.call(cbind, data_10x_RNA) #conmbine all the matrices
  # rm(data_10x_RNA)
  cellNames_all <- sapply(data_10x_RNA, colnames) #note this is a list of vectors
  
  #reduce demux data frames to just the cells that are also in the RNA matrices
  data_10x_demux_djl <- lapply(strains, function(x) data_10x_demux_djl[[x]][cellNames_rna.intersect.demux[[x]],])
  names(data_10x_demux_djl) <- strains
  # df_demux <- as.data.frame(rbindlist(data_10x_demux_djl, idcol = "strain")) #from data.table package
  #for some reason rbindlist doesn't seem to retain rownames, so we'll reset them
  # rownames(df_demux) <- cellNames_all
  # df_demux$assignment <- gsub("Sample_", "", df_demux$assignment) #e.g. "Sample_1" -> "1"; "Sample_1,Sample_2" -> "1,2"
  # rm(data_10x_demux_djl)
}


# CREATE METADATA --------------------------------------

if(demuxEM_USE){
  strain.hashtag.sample <- data.frame(fread("data/nyGenomeCenter/metadata/strain.hashtag.sample.txt"))
  
  metadata_djl <- list()
  
  for (strain in strains) {
    metadata <- merge(data_10x_demux_djl[[strain]], strain.hashtag.sample[strain.hashtag.sample$strain==strain, ], by.x = c("assignment"), by.y = c("hashtag"), all.x = TRUE) #include doublets, which don't have a recognized assignment/hashtag
    #This unsorted the rows, so we need to resort
    rownames(metadata) <- metadata$cellName
    metadata <- metadata[cellNames_all[[strain]],]
    metadata$cellName <- NULL #we don't need this any more
    metadata$strain <- NULL
    
    metadata_djl[[strain]] <- metadata
  }
  rm(metadata)
}


# CREATE SEURAT OBJECTS FROM RNA DATA--------------------------------------

sos_all <- list()

for (strain in strains) {
  so <- CreateSeuratObject(counts = data_10x_RNA[[strain]], project = paste0("mouse_lupus_", strain), min.cells = 0, min.features = 0, meta.data = if(demuxEM_USE) metadata_djl[[strain]] else NULL)
  so <- PercentageFeatureSet(so, pattern = "^mt-", col.name = "percent.mt")
  
  #clean up metadata
  a <- so@meta.data
  a$orig.ident <- NULL
  a$n_counts <- NULL
  a$n_genes <- NULL
  a$strain <- strain
  a <- df_move_columns(a, "strain first")
  so@meta.data <- a
  rm(a)
  
  sos_all[[strain]] <- so
}
rm(so)


# LOAD HTO COUNTS INTO HTO ASSAY IN SEURAT OBJECTS  --------------------------------------

nygc_strains <- lapply(strains, function(x) strain.hashtag.sample$sample[strain.hashtag.sample$strain==x])
names(nygc_strains) <- strains

for (strain in strains) {
  so <- sos_all[[strain]]
  # Add HTO data as a new assay independent from RNA
  hto_counts <- t(data_10x_hto_counts_djl[[strain]][Cells(so), grep("Sample_",colnames(data_10x_hto_counts_djl[[strain]]), value = T)])
  rownames(hto_counts) <- nygc_strains[[strain]]
  so[["HTO"]] <- CreateAssayObject(counts = hto_counts)
  # Normalize HTO data, here we use centered log-ratio (CLR) transformation
  so <- NormalizeData(so, assay = "HTO", normalization.method = "CLR")
  
  sos_all[[strain]] <- so
}
rm(hto_counts)

# DO SEURAT'S DEMULTIPLEXING  --------------------------------------

for (strain in strains) {
  so <- sos_all[[strain]]
  so <- HTODemux(sos_all[[strain]], assay = "HTO", positive.quantile = 0.99)
  for(colname in c("HTO_maxID", "HTO_secondID", "HTO_classification")){
    so@meta.data[, colname] <- factor(so@meta.data[, colname], levels = nygc_strains[[strain]])
  }
  so$HTO_classification.global <- factor(so$HTO_classification.global, c("Singlet", "Doublet", "Negative"))
  # so$hash.ID <- gsub("-", "_", so$hash.ID, fixed = T)
  so$hash.ID <- factor(so$hash.ID, c(nygc_strains[[strain]], "Doublet", "Negative"))
  
if(demuxEM_USE){
  so@meta.data <- df_rename_column(so@meta.data, "age", "age_demuxEM")
  so@meta.data <- df_rename_column(so@meta.data, "tissue", "tissue_demuxEM")
}

  a <- so@meta.data
  a$cellName <- rownames(a) #save this b/c merge will unsort and lose row names
  a <- merge(a, strain.hashtag.sample, by.x = c("strain", "HTO_classification"), by.y = c("strain", "sample"), all.x = T)
  rownames(a) <- a$cellName
  a <- a[sort(rownames(a)),]
  a$cellName <- NULL
  a <- df_rename_column(a, "HTO_classification", "sample")
  a <- df_move_columns(a, "sample before age")
  so@meta.data <- a
  
  sos_all[[strain]] <- so
}
rm(a)

lapply(sos_all, function(x) table(x$hash.ID, useNA = "ifany"))
lapply(sos_all, function(x) table(x$tissue, x$hash.ID, useNA = "ifany"))
lapply(sos_all, function(x) table(x$tissue, useNA = "ifany"))

if(demuxEM_USE){
  lapply(sos_all, function(x) table(x$demux_type, x$HTO_classification.global, useNA = "ifany"))
  lapply(sos_all, function(x) table(x$assignment, x$hash.ID, useNA = "ifany"))
}

# RUN SEURAT PIPELINE ON HTO DATA  --------------------------------------

seurat_clust_algName <- "louvain" #"leiden" # 
seurat_clust_algNum <- ifelse(seurat_clust_algName == "leiden", 4, 1)
seurat_clust_res <- 0.2

for (strain in strains) {
  so <- sos_all[[strain]]
  DefaultAssay(so) <- "HTO"
  so <- ScaleData(so, features = rownames(so))
  so <- RunPCA(so, assay = "HTO", features = rownames(so), approx = F)
  so <- FindNeighbors(so, assay = "HTO", dims = 1:4)
  # so <- FindClusters(so, graph.name = "HTO_snn", resolution = 0.2, algorithm = seurat_clust_algNum) 
  so <- RunUMAP(so, dims = 1:4)
  DefaultAssay(so) <- "RNA"
  
  sos_all[[strain]] <- so
}

reduction <- "umap" 
# DimPlot(so, group.by = "demux_type", label = T, shuffle = T)
DimPlot(so, group.by = "HTO_classification.global", label = T, shuffle = T)
DimPlot(so, group.by = "HTO_classification.global_nygc", label = T, shuffle = T)

DimPlot(so, reduction = reduction, group.by = "hash.ID", label = T, shuffle = T, dims = c(2,3))
DimPlot(so, group.by = "HTO_classification_nygc", label = T, shuffle = T)

DimPlot(so, group.by = "HTO_snn_res.0.2", label = T, shuffle = T)
FeaturePlot(so, "nCount_HTO", max.cutoff = 1e3)
so$nCount_HTO_log10 <- log10(so$nCount_HTO)
FeaturePlot(so, "nCount_HTO_log10")
FeaturePlot(so, "nFeature_HTO")
FeaturePlot(so, reduction = reduction, slot = "counts", nygc_strains[[strain]], max.cutoff = 1e3, ncol = 2)
FeaturePlot(so, "percent.mt")

FeaturePlot(so, "nFeature_RNA")

HTOHeatmap(so, classification = "hash.ID", global.classification = "HTO_classification.global")

tableRates(so$HTO_classification.global, so$HTO_snn_res.0.2, MARGIN = 2)
tableRates(so$hash.ID, so$HTO_snn_res.0.2, MARGIN = 2)
# tableRates(so$demux_type, so$HTO_snn_res.0.2, MARGIN = 2)


# lapply(sos_all, function(x) table(x$demux_type))

# lapply(sos_all, function(x) sc_seurat_aggregate_vars(x, "nCount_RNA", "demux_type", FUN = mean))
lapply(sos_all, function(x) sc_seurat_aggregate_vars(x, "nCount_RNA", "HTO_classification.global", FUN = mean))

# lapply(sos_all, function(x) sc_seurat_aggregate_vars(x, "nCount_HTO", "demux_type", FUN = mean))
lapply(sos_all, function(x) sc_seurat_aggregate_vars(x, "nCount_HTO", "HTO_classification.global", FUN = mean))


# genes_test <- c("Nr4a1", "Nr1h3", "Fcrl5", "C3ar1", "Ly6c2", "Tnf", "Ifng", "Cxcl10", "Ifit3")


# LOOK AT OVERLAP BETWEEN MY SEURAT OBJECTS AND NYGC'S --------------------------------------

for (strain in strains) {
  so_djl <- sos_all[[strain]]
  so_nygc <- sos_nygc[[strain]]
  
  # print(venn::venn(list(Cells(so_djl), Cells(so_nygc)),
  #            snames = paste(c("djl", "nygc"), strain, "all"),
  #            ilcs = 1, ggplot = T))
  # 
  # so_single.kid_djl <- sos_raw[[strain]]
  # print(venn::venn(list(Cells(so_single.kid_djl), Cells(so_nygc)),
  #                  snames = paste(c("djl", "nygc"), strain, "single kid"),
  #                  ilcs = 1, ggplot = T))
  
  meta_djl <- so_djl@meta.data
  colnames(meta_djl) <- paste0(colnames(meta_djl), "_djl")
  meta_nygc <- so_nygc@meta.data
  colnames(meta_nygc) <- paste0(colnames(meta_nygc), "_nygc")
  
  a <- merge(so_djl@meta.data, meta_nygc, by = "row.names", all.x = T)
  rownames(a) <- a$Row.names
  a$Row.names <- NULL
  so_djl@meta.data <- droplevels(a)
  
  sos_all[[strain]] <- so_djl
  
  a <- merge(so_nygc@meta.data, meta_djl, by = "row.names", all.x = T)
  rownames(a) <- a$Row.names
  a$Row.names <- NULL
  so_nygc@meta.data <- droplevels(a)
  
  sos_nygc[[strain]] <- so_nygc
}
rm(a, meta_djl, meta_nygc)


table(sos_all$nzbw$hash.ID, sos_all$nzbw$HTO_classification_nygc, useNA="ifany")
table(sos_all$yaa$hash.ID, sos_all$yaa$hash.ID_nygc, useNA="ifany")

table(sos_nygc$nzbw$HTO_classification, sos_nygc$nzbw$hash.ID_djl, useNA="ifany")
table(sos_nygc$yaa$hash.ID, sos_nygc$yaa$hash.ID_djl, useNA="ifany")

# REDUCE TO KIDNEY SINGLETS ONLY --------------------------------------

sos_raw <- list()
for(strain in strains){
  sos_raw[[strain]] <- subset(sos_all[[strain]], subset = HTO_classification.global=="Singlet" & tissue == "kidney")
}


# SET BASIC VARIABLES --------------------------------------

analysisFolder <- "analysis/nyGenomeCenter"
colors_two = c('#00BFC4', '#F8766D')

group.bys <- c("seurat_clusters", "sample", "DF.class")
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
sc_seurat_printPlots <- function(so, folder, strain){
  pdf(file.path(folder, glue("{strain}_DimPlots.pdf")), height = 6, width = 8)
  for (group.by in group.bys){
    if (group.by %in% colnames(so@meta.data)){
      colors_use <- if(nlevels(so@meta.data[,group.by]) == 2) colors_two else NULL
      print(DimPlot(so, group.by = group.by, label = T, shuffle = T, cols = colors_use) + 
              ggtitle(label = strain, subtitle = group.by))
    }
  }
  dev.off()
  
  pdf(file.path(folder, glue("{strain}_featurePlots_QC.pdf")), height = 6, width = 8)
  for(feature in features_qc) {
    if(feature %in% colnames(so@meta.data)){
      print(FeaturePlot(so, features = feature) + ggtitle(label = strain, subtitle = feature))
    }
  }
  dev.off()
  
  pdf(file.path(folder, glue("{strain}_featurePlots_genes.pdf")), height = 6, width = 8)
  for(features in features_genes) {
    print(FeaturePlot(so, features = features, order = T) + plot_annotation(strain))
  }
  dev.off()
  
  pdf(file.path(folder, glue("{strain}_violins_QC.pdf")), height = 6, width = 8)
  print(VlnPlot(so, features_qc, group.by = "seurat_clusters", pt.size = 0, ncol = 2) + plot_annotation(strain))
  dev.off()
  
  pdf(file.path(folder, glue("{strain}_nFeature_vs_nCount.pdf")), height = 6, width = 8)
  for(group.by in group.bys) {
    if(group.by %in% colnames(so@meta.data)){
      colors_use <- if(nlevels(so@meta.data[,group.by]) == 2) colors_two else NULL
      print(FeatureScatter(so, "nCount_RNA", "nFeature_RNA", group.by = group.by, shuffle = T, cols = colors_use) + 
              plot_annotation(strain))
    }
  }
  dev.off()
  
  rm(group.by, colors_use, features)
}


# RUN SEURAT PIPELINE ON RAW DATA --------------------------------------

STAGE <- "raw"
analysisStageFolder <- file.path(analysisFolder, STAGE)

for (strain in strains){
  message(glue("Running Seurat pipeline for {strain}..."))
  sos_raw[[strain]] <- sc_seurat_runPipeline(sos_raw[[strain]], clust_res = seurat_clust_res, clust_algNum = seurat_clust_algNum)
}

# CREATE PLOTS FOR RAW DATA --------------------------------------

for (strain in strains){
  sc_seurat_printPlots(sos_raw[[strain]], folder = analysisStageFolder, strain = strain)  
}
rm(strain)

# RUN SOUPX & RECREATE SOs --------------------------------------

library(SoupX)

soupX_objects <- list() #we'll keep a list of SoupX objects
sos_desouped <- list() #we'll keep a list of desouped Seurat objects

for (strain in strains){
  message(glue("Running SoupX for {strain}..."))
  
  so <- sos_raw[[strain]]
  
  tod <- Read10X(file.path(nygc_10x_folder, paste0(strain, "_rna"), "raw_feature_bc_matrix"), strip.suffix = T) #table of droplets
  soupX_obj <- SoupChannel(tod, so@assays$RNA@counts)
  rm(tod)
  
  soupX_obj <- setClusters(soupX_obj, so$seurat_clusters) #add clustering info to soupX
  soupX_obj <- autoEstCont(soupX_obj) #estimate contamination per cell
  counts_desouped <- adjustCounts(soupX_obj) #calc corrected expression
  
  mdata <- so@meta.data #save metadata so we can add it back when we recreate the seurat object
  colnames(mdata)[2:4] <- paste0(colnames(mdata)[2:4], "_preSoupX") #nCount_RNA, nFeature_RNA & percent.mt
  so_desouped <- CreateSeuratObject(counts = counts_desouped, project = strain, min.cells = 0, min.features = 0)
  rm(counts_desouped)
  so_desouped$orig.ident <- NULL # we don't need this
  so_desouped<- PercentageFeatureSet(so_desouped, pattern = "^mt-", col.name = "percent.mt")
  mdata <- cbind(so_desouped@meta.data, mdata)
  mdata <- df_move_columns(mdata,"strain first")
  so_desouped@meta.data <- mdata
  
  soupX_objects[[strain]] <- soupX_obj
  sos_desouped[[strain]] <- so_desouped
}
rm(so, so_desouped, soupX_obj, mdata)

#compare before and after removing soup
sapply(sos_desouped, function(x) summary(x$nCount_RNA_preSoupX - x$nCount_RNA))
sapply(sos_desouped, function(x) summary(x$nFeature_RNA_preSoupX - x$nFeature_RNA))
sapply(sos_desouped, function(x) summary(x$percent.mt_preSoupX - x$percent.mt))

# RERUN SEURAT PIPELINE AFTER SOUPX --------------------------------------

STAGE <- "desouped"
analysisStageFolder <- file.path(analysisFolder, STAGE)

for (strain in strains){
  message(glue("Running Seurat pipeline for {strain}..."))
  sos_desouped[[strain]] <- sc_seurat_runPipeline(sos_desouped[[strain]], clust_res = seurat_clust_res, clust_algNum = seurat_clust_algNum)
}

# CREATE PLOTS FOR DESOUPED DATA --------------------------------------

for (strain in strains){
  sc_seurat_printPlots(sos_desouped[[strain]], folder = analysisStageFolder, strain = strain)  
}
rm(strain)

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
for (strain in strains){
  message(glue("BASIC QC FILTERING for {strain}..."))
  sos_qcFiltered[[strain]] <- subset(sos_desouped[[strain]], nFeature_RNA > 500 & nFeature_RNA <= 5000 & percent.mt <= 5)
}

# RERUN SEURAT PIPELINE AFTER QC FILTERING --------------------------------------

STAGE <- "qcFiltered"
analysisStageFolder <- file.path(analysisFolder, STAGE)

for (strain in strains){
  message(glue("Running Seurat pipeline for {strain}..."))
  sos_qcFiltered[[strain]] <- sc_seurat_runPipeline(sos_qcFiltered[[strain]], clust_res = seurat_clust_res, clust_algNum = seurat_clust_algNum)
}

# CREATE PLOTS FOR QC FILTERED DATA --------------------------------------

for (strain in strains){
  sc_seurat_printPlots(sos_qcFiltered[[strain]], folder = analysisStageFolder, strain = strain)  
}
rm(strain)

# RUN DOUBLETFINDER ---------------------------------------
# code adapted from Mike Peters

STAGE <- "DFrun"
analysisStageFolder <- file.path(analysisFolder, STAGE)

DF.classifications <- c("Singlet", "Doublet")

#get ready to find doublets
# DF.numberCells <- c(100, 500, 1000, 3000, 5000, 10000) 
# DF.percent <- c(0.08, .4, .8, 2.3, 3.9, 7.6)
DF.numberCells <- c(500, 1000, 2000, 3000, 4000, 5000, 6000, 7000, 8000, 9000, 10000)
DF.percent <- c(0.4, 0.8, 1.6, 2.3, 3.1, 3.9, 4.6, 5.4, 6.1, 6.9, 7.6)

DF.dbltFormationData <- data.frame(DF.numberCells, DF.percent)
# Run simple linear regression
DF.linreg <- lm(DF.percent ~ DF.numberCells, DF.dbltFormationData)
DF.linreg$coefficients

DF.dims <- 1:20

sos_DFrun <- list()

for (strain in strains){
  message(glue("Running Doublet Finder for {strain}..."))
  
  so <- sos_qcFiltered[[strain]]
  
  ## pK Identification
  DF.sweep.res.list <- paramSweep_v3(so, PCs = DF.dims, sct = FALSE, num.cores = 4)
  DF.sweep.stats <- summarizeSweep(DF.sweep.res.list, GT = FALSE)
  pdf(file.path(analysisStageFolder, glue("{strain}_DF_bcmvn.pdf")), height = 6, width = 8)
  DF.bcmvn <- find.pK(DF.sweep.stats)
  dev.off()
  
  ## Homotypic Doublet Proportion Estimate (not using homotypic adjustment at the moment)
  DF.annotations <- as.character(so@meta.data$seurat_clusters)
  DF.homotypic.prop <- modelHomotypic(DF.annotations)
  
  ## Caluclate doublet formation rate for sample
  DF.dbltFormationRate <- (DF.linreg$coefficients[1] + DF.linreg$coefficients[2]*dim(sos_all[[strain]])[2])/100 #use the # of cells from the original seurat object
  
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
  
  sos_DFrun[[strain]] <- so
}
vars_remove("^DF\\.") #clear all the DoubletFinder variables we created
rm(so)

# CREATE PLOTS AND SUMMARY DATA AFTER RUNNING DOUBLET FINDER --------------------------------------

clusterQC_DFrun <- list()
for (strain in strains){
  sc_seurat_printPlots(sos_DFrun[[strain]], folder = analysisStageFolder, strain = strain)  
  
  clusterQC_DFrun[[strain]] <- sc_seurat_aggregate_vars(sos_DFrun[[strain]], c("DF.isDoublet", "DF.score", c(features_qc, unlist(features_genes))), group.by = "seurat_clusters", FUN = mean)
}
rm(strain)

# CALC SEURAT CLUSTER DEGS--------------------------------------

clusterDEGs_DFrun <- list()
for (strain in strains){
  message(glue("Calculating DEGs for {strain}..."))
  clusterDEGs_DFrun[[strain]] <- sc_seurat_deg_clean(FindAllMarkers(sos_DFrun[[strain]], logfc.threshold = 0.5, min.diff.pct = 0.1))
  writeDataFrameToText(clusterDEGs_DFrun[[strain]], file.path(analysisStageFolder, paste0(strain,"_degs.txt")))
}
rm(strain)


rm(strain)

# LOOK AT SEX GENES --------------------------------------
#nzbw appears to be female; yaa male
for (strain in strains){
  message(glue("Calculating sex genes for {strain}..."))
  print(sc_seurat_aggregate_vars(sos_DFrun[[strain]], c("Xist", "Ddx3y"), "DF.class", FUN = mean))
}
rm(strain)

# SAVE SEURAT OBJECS AS SEPARATE OBJECTS --------------------------------------
for (strain in strains){
  message(glue("Saving Seurat object for {strain}..."))
  saveRDS(sos_DFrun[[strain]], glue("R_data/sos_DFrun/so_{strain}.rds"))
}
rm(strain)

# SUBSET CLUSTERS TO KEEP  ---------------------------------------
#Paul selected clusters that appear to be myeloid singlet 

STAGE <- "toIntegrate"
analysisStageFolder <- file.path(analysisFolder, STAGE)

#load cluster QC info with Paul's annotations added.
#We'll use one data frame for nzbw and yaa
clusterDEGs_toIntegrate <- data.frame(fread(file.path(analysisStageFolder, "clusterQC_toIntegrate.txt")))

sos_toIntegrate <- list()
for (strain in strains){
  message(glue("Subsetting Seurat object for integration for {strain}..."))
  clusts <- clusterDEGs_toIntegrate$cluster[clusterDEGs_toIntegrate$strain == strain & clusterDEGs_toIntegrate$keep == "Y"]
  sos_toIntegrate[[strain]] <- subset(sos_DFrun[[strain]], subset = seurat_clusters %in% clusts)
}
rm(strain, clusts)

# RERUN SEURAT PIPELINE ONE LAST TIME --------------------------------------

for (strain in strains){
  message(glue("Running Seurat pipeline for {strain}..."))
  sos_toIntegrate[[strain]] <- sc_seurat_runPipeline(sos_toIntegrate[[strain]], clust_res = seurat_clust_res, clust_algNum = seurat_clust_algNum)
}
rm(strain)

# CREATE PLOTS ONE LAST TIME --------------------------------------

for (strain in strains){
  sc_seurat_printPlots(sos_toIntegrate[[strain]], folder = analysisStageFolder, strain = strain)  
  }
rm(strain)

# SAVE FINAL SEURAT OBJECTS TO INTEGRATE --------------------------------------

for (strain in strains){
  message(glue("Saving Seurat object for integration for {strain}..."))
  saveRDS(sos_toIntegrate[[strain]], glue("R_data/nyGenomeCenter/toIntegrate/so_{strain}_toIntegrate.rds"))
}
rm(strain)





# I G N O R E   B E L O W--------------------------------------

# COMPARE NYGC'S HTO COUNTS DEMULTIPLEXING WITH MINE --------------------------------------

# data_10x_hto_djl.nygc <- list()
nygc_hto <- list()

sos_nygc <- list()

for (strain in strains){
  if(strain == "nzbw"){
    nygc_hto_counts <- data.frame(fread("data/nyGenomeCenter/from_nygc/DAV12804-newhtoscript_nUMI_per_HTO.csv"), row.names = 1)
    }else{
    nygc_hto_counts <- data.frame(fread("data/nyGenomeCenter/from_nygc/DAV-5-20-Pool1_nUMI_per_HTO.csv"), row.names = 1)
  }
  nygc_hto_counts <- nygc_hto_counts[sort(rownames(nygc_hto_counts)),]
  nygc_hto_counts$tot_mapped <- rowSums(nygc_hto_counts[,1:4])
  nygc_hto_counts$tot_tot <- rowSums(nygc_hto_counts[,1:5])
  nygc_hto_counts$cellName <- rownames(nygc_hto_counts)
  
  if(strain == "nzbw"){
    #var named seurat.obj
    load(file.path("data/nyGenomeCenter/from_nygc/DAV12804_seurat_object.Rdata")) 
  } else{
    load(file.path("data/nyGenomeCenter/from_nygc/DAV-5-20-Pool1-incl-blood_seurat_object.Rdata"))
  }
  sos_nygc[[strain]] <- UpdateSeuratObject(seurat.obj) #it's an old (v2) seurat object, so need to updated it to new format
  rm(seurat.obj)
  
  a <- sos_nygc[[strain]]@meta.data[,-1]
 
  colnames(a) <- gsub("hto", "HTO", colnames(a))
  colnames(a) <- gsub("hash", "HTO", colnames(a))
  a <- df_rename_column(a, "HTO_classification_global", "HTO_classification.global")
  a <- df_rename_column(a, "HTO.ID", "hash.ID")
  
  a <- a[sort(rownames(a)), ]
  # a$HTO_maxID <- factor(a$HTO_maxID, levels = nygc_strains$nzbw)
  # a$HTO_secondID <- factor(a$HTO_secondID, levels = nygc_strains$nzbw)
  # a$HTO_classification <- factor(a$HTO_classification, levels = nygc_strains$nzbw)
  
  sos_nygc[[strain]]@meta.data <- a
  
  nygc_hto_counts <- merge(nygc_hto_counts, a, by = "row.names", all = T)

  rownames(nygc_hto_counts) <- nygc_hto_counts$cellName
  nygc_hto_counts$Row.names <- NULL

  nygc_hto[[strain]] <- nygc_hto_counts
}
rm(a, nygc_hto_counts)

#Correlation of hto counts for cells with values for both me and nygc
lapply(data_10x_hto_djl.nygc, function(x) round(cor(x[,1:4], x[,10:13], use = "complete.ob"),3))

#compare Singlet assignments between me and nygc
idx_singlet <- sapply(strains, function(x) data_10x_hto_djl.nygc[[x]]$demux_type == "singlet" & data_10x_hto_djl.nygc[[x]]$hto_classification_global == "Singlet")

hto_table_singlet <- lapply(strains, function(x) table(droplevels(data_10x_hto_djl.nygc[[x]]$assignment[idx_singlet[[x]]]), droplevels(data_10x_hto_djl.nygc[[x]]$hto_classification[idx_singlet[[x]]])))
names(hto_table_singlet) <- strains
hto_table_singlet
# $nzbw
#           Y1_Y2_Y3 S1_S2   S3 blood
# Sample_1     1773     1    2     0
# Sample_2        0   872    0     0
# Sample_3        0     0  776     0
# Sample_4        0     0    0   558
# 
# $yaa
#             A    B    C    D
# Sample_1  922    0   19    0
# Sample_2   10 2431   79   14
# Sample_3    0    0  110    0
# Sample_4    0    0    3 2011


#now include all, not just singlet
hto_table <- lapply(strains, function(x) tableDF(droplevels(data_10x_hto_djl.nygc[[x]]$assignment), droplevels(data_10x_hto_djl.nygc[[x]]$hto_classification)))
names(hto_table) <- strains

# RUN SEURAT HTODemux ON NYGC'S SEURAT OBJECTS --------------------------------------
# See if we get similar results as when NYGC ran it
# It will be at least somewhat different, because we are only starting with what they
# called singlets (and only the what they called myeloid)

for(strain in strains){
  so <- sos_nygc[[strain]]
  so@meta.data <- droplevels(so@meta.data)
  
  colnames(so@meta.data) <- paste0(colnames(so@meta.data),"_old")
  so <- HTODemux(so)
  for(colname in c("HTO_classification", "HTO_maxID", "HTO_secondID")){
    so@meta.data[, colname] <- gsub("-", "_", so@meta.data[, colname], fixed = T) #turn Y1-Y2-Y3 back to Y1_Y2_Y3, etc.
    so@meta.data[, colname] <- factor(so@meta.data[, colname], levels = nygc_strains[[strain]])
  }
  rm(colname)
  table(so$HTO_classification, so$hto_classification_old, useNA="ifany")
}

##nzbw
# Cutoff for Y1-Y2-Y3 : 157 reads
# Cutoff for S1-S2 : 21 reads
# Cutoff for S3 : 19 reads
# Cutoff for blood : 29 reads

#           Y1_Y2_Y3 S1_S2   S3 blood
# Y1_Y2_Y3     1633     0    0     0
# S1_S2           0  1397    0     0
# S3              0     0 1558     0
# blood           0     0    0   628
# <NA>          141   108  117    83






##yaa
# Cutoff for A : 78 reads
# Cutoff for B : 193 reads
# Cutoff for C : 3 reads
# Cutoff for D : 60 reads

#             A    B    C    D
# A        1154    0    0    0
# A_B        68   11    0    0
# B           0 2395    0    0
# B_C         0   89   43    0
# B_D         0    7    0  115
# C           0    0  378    0
# D           0    0    0 2608
# Negative  210   27    9  804


# ADD MY HTO CLASSIFICATIONS TO NYGC SEURAT OBJECTS --------------------------------------
#See if my classifications (of which sample and whether singlet, doublet or unassigned)
#have a pattern in nygc data

for(strain in strains){
  a <- sos_nygc[[strain]]@meta.data
  # a$hto_demuxType_djl <- NA
  a$hto_demuxType_djl <- data_10x_hto_djl.nygc[[strain]][Cells(sos_nygc[[strain]]),]$demux_type
  a$hto_asnmnt_djl <- data_10x_hto_djl.nygc[[strain]][Cells(sos_nygc[[strain]]),]$assignment
  sos_nygc[[strain]]@meta.data <- droplevels(a)
}
rm(a)

for(strain in strains){
  print(DimPlot(sos_nygc[[strain]], group.by = "hto_demuxType_djl", label = T, shuffle = T) +
    ggtitle(label = strain, subtitle = "hto_demuxType_djl"))
}

tableRates(sos_nygc[[strain]]$hto_demuxType_djl, sos_nygc[[strain]]$HTO_classification, useNA = "ifany", MARGIN = 1, digits = 3)

tableRates(sos_nygc[[strain]]$HTO_classification, sos_nygc[[strain]]$seurat_clusters, useNA = "ifany", MARGIN = 2, digits = 3)

tableRates(sos_nygc[[strain]]$hto_demuxType_djl, sos_nygc[[strain]]$seurat_clusters, useNA = "ifany", MARGIN = 2, digits = 3)

tableRates(sos_nygc[[strain]]$hto_demuxType_djl, sos_nygc[[strain]]$seurat_clusters, useNA = "ifany", MARGIN = 1, digits = 3)





