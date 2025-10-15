#mouse_human_integration.R

terra_project <- Sys.getenv('WORKSPACE_NAMESPACE')
terra_workspace <- Sys.getenv('WORKSPACE_NAME')
terra_bucket <- Sys.getenv('WORKSPACE_BUCKET')
terra_R_folder <- glue("{terra_bucket}/R")

#Copy this script from my persistent disk to the workspace bucket
system(glue("gsutil cp R_scripts/mouse_human_integration.R {terra_R_folder}/R_scripts"),intern=TRUE)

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
library(harmony)

core_folder <- "R_scripts/core"
rnaseqFolder <- core_folder # so code will work in Terra and on hacohenlab server
source(file.path(core_folder, "scRNAseq.R"))
project <- "lupus_mouse"

# SET BASIC VARIABLES --------------------------------------

BRANCH <- "human_mouse"
analysisFolder <- file.path("analysis", BRANCH)
RdataFolder <- file.path("R_data", BRANCH)

colors_two = c('#00BFC4', '#F8766D')

group.bys <- c("species", "strain", "sample", "technology", "age", "cellIdent", "RNA_snn_res.1.75", "seurat_clusters")
features_qc <- c("nCount_RNA", "nFeature_RNA", "percent.mt", "S.Score", "G2M.Score", "ccDiff.Score")

features_genes <- list()
features_genes$Immune <- c("PTPRC")
features_genes$TNK <- c("CD3D", "CD8A", "NKG7")
features_genes$BPlasma <- c("CD79A")
features_genes$Myeloid <- c("CD68") #, "CD14")

# CLEAN UP AMP2 METADATA --------------------------------------
amp2_metadata <- so_amp2@meta.data
amp2_metadata$orig.ident <- NULL
amp2_metadata <- df_rename_column(amp2_metadata, "nCount_RNA", "nCount_RNA_preMerge")
amp2_metadata <- df_rename_column(amp2_metadata, "nFeature_RNA", "nFeature_RNA_preMerge")
amp2_metadata <- df_rename_column(amp2_metadata, "percent.mito", "percent.mt")
amp2_metadata$percent.mt <- amp2_metadata$percent.mt*100 #it was really decimal not percent
amp2_metadata <- df_rename_column(amp2_metadata, "sample", "sample.human") #so it will be diff. from mouse
amp2_metadata$species <- factor("human", levels = c("human", "mouse"))
amp2_metadata$strain <- factor("human", levels = c("human", strains))
so_amp2@meta.data <- amp2_metadata
rm(amp2_metadata)
so_amp2 <- CellCycleScoring(so_amp2, s.features = cc.genes_s_human, g2m.features = cc.genes_g2m_human)
so_amp2$ccDiff.Score <- so_amp2$G2M.Score - so_amp2$S.Score

vars_saveByName(so_amp2, "R_data/amp")

# GET COMMON GENES TO MERGE --------------------------------------
library(homologene)
library(org.Mm.eg.db)
library(biomaRt)

#code using biomaRt
#from https://gist.github.com/FloWuenne/f8fc922477df04c1642e9d8945c48d47
musGenes <- c("Hmmr", "Tlx3", "Cpeb4")

# Basic function to convert mouse to human gene names
convertMouseGeneList <- function(x){
  
  require("biomaRt")
  bio_host <- "uswest.ensembl.org"
  human = useMart("ensembl", dataset = "hsapiens_gene_ensembl", host = bio_host)
  mouse = useMart("ensembl", dataset = "mmusculus_gene_ensembl", host = bio_host)
  
  genesV2 = getLDS(attributes = c("mgi_symbol"), filters = "mgi_symbol", values = x , mart = mouse, attributesL = c("hgnc_symbol"), martL = human, uniqueRows=T)
  humanx <- unique(genesV2[, 2])
  
  # Print the first 6 genes found to the screen
  print(head(humanx))
  return(humanx)
}

a <- convertMouseGeneList("Ptprc")

#Convert mouse and amp expression to equivalent mouse/human genes.

geneNames_mouse_mm <- rownames(so_mouse)[rowSums(so_mouse@assays$RNA@counts)>0] #mouse genes that are not all 0's
genes_m2h_map <- mouse2human(geneNames_mouse_mm)
genes_m2h_map$combined_gene <- paste0(genes_m2h_map$humanGene, "_", genes_m2h_map$mouseGene)

geneNames_amp2_hs <- rownames(so_amp2)[rowSums(so_amp2@assays$RNA@counts)>0] #amp2 genes that are not all 0's

geneNames_amp2.inMouse_hs <- sort(intersect(geneNames_amp2_hs, genes_m2h_map$humanGene)) #these are the genes we'll use for merging
amp2_counts_inMouse_hs <- so_amp2@assays$RNA@data[geneNames_amp2.inMouse_hs,] #sort genes alphabetically

so_amp2_toMerge <- CreateSeuratObject(counts = amp2_counts_inMouse_hs)
so_amp2_toMerge@meta.data <- cbind(so_amp2_toMerge@meta.data, so_amp2@meta.data)

genes_m2h_map_common <- genes_m2h_map[genes_m2h_map$humanGene %in% geneNames_amp2.inMouse_hs, ]

geneNames_mouse.inAmp_mm <- genes_m2h_map_common$mouseGene
mouse_counts_inAmp_mm <- so_mouse@assays$RNA@data[geneNames_mouse.inAmp_mm,] 
rownames(mouse_counts_inAmp_mm) <- genes_m2h_map_common$combined_gene #so row names will be unique

#Update mouse expression in 3 steps
#1. For each mouse gene in genes_m2h_map_common, calc how many times it appears (i.e
#how many different human genes it maps to)
genes_mouse_common_count <- table(genes_m2h_map_common$mouseGene)
genes_m2h_map_common$nrep_mouse <- as.vector(genes_mouse_common_count[genes_m2h_map_common$mouseGene])

#2. divide mouse expression by that, row-wise
mouse_counts_inAmp_divide_mm <- (1/genes_m2h_map_common$nrep_mouse)*mouse_counts_inAmp_mm 
rm(mouse_counts_inAmp_mm)

#3. Aggregate mouse expression by human gene name
#do it in chunks because it apparently has to unsparsify the matrix and take up a lot of memory
nCells <- ncol(so_mouse)
cells_chunkSize <- 100
cellNums_chunks <- split(1:nCells, ceiling(seq_along(1:nCells)/cells_chunkSize))

mouse_counts_inAmp_hs <- lapply(1:length(cellNums_chunks), function(chunk) {
    message(glue("chunk {chunk}..."))
    exprsn_chunk <- mouse_counts_inAmp_divide_mm[,cellNums_chunks[[chunk]]]
    as.matrix(aggregate_df(exprsn_chunk, by=list(genes_m2h_map_common$humanGene), FUN=sum))
})

mouse_counts_inAmp_hs <- do.call(cbind, mouse_counts_inAmp_hs)
mouse_counts_inAmp_hs <- Matrix(mouse_counts_inAmp_hs)

vars_saveByName(mouse_counts_inAmp_hs, "R_data/integrated")


#make sure amp2 and mouse have the same genes now
all(rownames(amp2_counts_inMouse_hs)==rownames(mouse_counts_inAmp_hs)) #TRUE

mouse_metadata <- so_mouse@meta.data
mouse_metadata$orig.ident <- NULL
mouse_metadata <- df_rename_column(mouse_metadata, "nCount_RNA", "nCount_RNA_preMerge")
mouse_metadata <- df_rename_column(mouse_metadata, "nFeature_RNA", "nFeature_RNA_preMerge")
mouse_metadata$species <- factor("mouse", levels = c("human", "mouse"))
mouse_metadata$strain <- factor(mouse_metadata$strain, levels = c("human", strains))
so_mouse_toMerge <- CreateSeuratObject(counts = mouse_counts_inAmp_hs)
so_mouse_toMerge@meta.data <- cbind(so_mouse_toMerge@meta.data, mouse_metadata)
rm(mouse_metadata)


# MERGE AMP2 AND MOUSE SEURAT OBJECTS--------------------------------------
STAGE <- "initial"
analysisStageFolder <- file.path(analysisFolder, STAGE)

so_hm <- merge(so_amp2_toMerge, so_mouse_toMerge, project = "amp2_mouse")
#merging changed most factors to character
so_hm$strain <- factor(so_hm$strain, c("human", strains)) 
so_hm$species <- factor(so_hm$species, c("human", "mouse"))
so_hm$sample <- factor(so_hm$sample, mouse_sampleNames)
so_hm$age <- factor(so_hm$age, mouse_ages)
so_hm$technology <- as.factor(so_hm$technology)
so_hm$cellIdent <- as.factor(so_hm$cellIdent)

saveRDS(so_hm, file.path(RdataFolder, glue("so_hm_{STAGE}.rds")))

# RUN SEURAT PIPELINE ON MERGED OBJECT--------------------------------------

seurat_clust_algName <- "louvain" #"leiden" # 
seurat_clust_method <- "igraph" #"matrix"
seurat_clust_algNum <- ifelse(seurat_clust_algName == "leiden", 4, 1)

seurat_clust_res <- 1.0

so_hm <- NormalizeData(so_hm)
so_hm <- FindVariableFeatures(so_hm) #Let's start with the default hvg's and then try more elaborate sets
so_hm <- ScaleData(so_hm) 
so_hm <- RunPCA(so_hm)
ElbowPlot(so_hm, ndims = 50)
ndims_use <- 30
so_hm <- FindNeighbors(so_hm, dims = 1:ndims_use) 
so_hm <- RunUMAP(so_hm, reduction = 'pca', dims = 1:ndims_use)  #, graph = "RNA_nn"
startTime <- sys.time()
so_hm <- FindClusters(so_hm, resolution = seurat_clust_res, algorithm = seurat_clust_algNum, method = seurat_clust_method)
sys.time - startTime
gc()

saveRDS(so_hm, file.path(RdataFolder, glue("so_hm_{STAGE}.rds")))

# PRINT QC PLOTS OF MERGED DATA--------------------------------------
sc_seurat_printPlots(so_hm, folder = analysisStageFolder, whichPlots = "violins_QC") #
#

# RUN HARMONY --------------------------------------
STAGE <- "harm"
analysisStageFolder <- file.path(analysisFolder, STAGE)

so_hm_initial <- so_hm

harm_theta <- c(5,2)
so_hm <- RunHarmony(so_hm, c("species", "strain"), theta = harm_theta, max.iter.harmony = 20, plot_convergence = TRUE)
#with theta = 2, Harmony converged after 2 iterations
#with theta = 5, Harmony converged after 7 iterations
#with theta = 8, Harmony converged after 5 iterations
#with theta = c(2,2), Harmony converged after 2 iterations
#with theta = c(5,2), Harmony converged after 12 iterations

# RUN SEURAT PIPELINE ON HARMONIZED OBJECT--------------------------------------
so_hm@meta.data <- df_rename_column(so_hm@meta.data, "seurat_clusters", "seurat_clusters_harm_theta22")
so_hm <- FindNeighbors(so_hm, reduction = "harmony", dims = 1:30) 
so_hm <- RunUMAP(so_hm, reduction = 'harmony', dims = 1:30)  #, graph = "RNA_nn"
so_hm <- FindClusters(so_hm, resolution = seurat_clust_res, algorithm = seurat_clust_algNum, method = seurat_clust_method)
gc()

# PRINT QC PLOTS AND CLUSTER SUMMARY DATA FOR HARMONIZED DATA--------------------------------------

sc_seurat_printPlots(so_hm, folder = analysisStageFolder)

clusterQC_harm <- sc_seurat_aggregate_vars(so_hm, c(features_qc, unlist(features_genes)), group.by = "seurat_clusters", FUN = mean, include_n_and_r = T)
writeDataFrameToText(clusterQC_harm, file.path(analysisStageFolder, glue("clusterQC_{STAGE}.txt")))

# COMPARE HM CLUSTERS WITH SEPARATE AMP2 AND MOUSE CLUSTERS--------------------------------------

#fraction human/mouse cells in each cluster
hm_clust_species_rates <- tableRates(so_hm$seurat_clusters, so_hm$species, MARGIN = 1, digits = 3)

#mouse
hm_clusts_vs_mouse_cellIdents <- tableDF(so_hm$seurat_clusters, so_hm$cellIdent)
writeDataFrameToText(hm_clusts_vs_mouse_cellIdents, file.path(analysisStageFolder, glue("hm_clusts_vs_mouse_cellIdents_{STAGE}.txt")))

hm_clusts_vs_mouse_cellIdent_Rates <- tableRates(so_hm$seurat_clusters, so_hm$cellIdent, MARGIN = 2, useNA = "ifany", digits = 4)


a <- hm_clust_species_rates$mouse*hm_clusts_vs_mouse_cellIdent_Rates

#human
hm_clusts_vs_amp_clusts <- tableDF(so_hm$seurat_clusters, so_hm$RNA_snn_res.1.75)
writeDataFrameToText(hm_clusts_vs_amp_clusts, file.path(analysisStageFolder, glue("hm_clusts_vs_amp_clusts_{STAGE}.txt")))

#calc correlation between hm_clusts_vs_mouse_cellIdents and hm_clusts_vs_amp_clusts to see
#as measure of similarity between all pairs of mouse cellIdents and amp clusters
hm_amp_vs_mouse_clusts_cor_pearson <- round(cor(hm_clusts_vs_amp_clusts, hm_clusts_vs_mouse_cellIdents),4)
writeDataFrameToText(hm_amp_vs_mouse_clusts_cor_pearson, file.path(analysisStageFolder, glue("hm_amp_vs_mouse_clusts_cor_pearson_{STAGE}.txt")))

hm_amp_vs_mouse_clusts_cor_spearman <- round(cor(hm_clusts_vs_amp_clusts, hm_clusts_vs_mouse_cellIdents, method = "spearman"),4)
writeDataFrameToText(hm_amp_vs_mouse_clusts_cor_spearman, file.path(analysisStageFolder, glue("hm_amp_vs_mouse_clusts_cor_spearman_{STAGE}.txt")))


# CALC CLUSTER DEGS OF HARMONIZED DATA--------------------------------------

message(glue("Calculating DEGs for {STAGE}..."))
degs_clust_harm <- sc_seurat_deg_clean(FindAllMarkers(so_hm, logfc.threshold = 0.5, min.diff.pct = 0.1))
writeDataFrameToText(degs_clust_harm, file.path(analysisStageFolder, glue("degs_{STAGE}.txt")))


# SEE IF NC1 DEG MOUSE GENE NAMES GOT MAPPED TO AMP GENES POORLY--------------------------------------
nCellIdents <- length(cellIdents)
degs_mouse_nSignif <- data.frame(row.names = cellIdents, nTot=rep(0,nCellIdents), avgLogFC_tot=0, nMapped=0, avgLogFC_mapped=0)
for (cellIdent in cellIdents) {
  degs_signif <- degs_mouse[degs_mouse$cellIdent==cellIdent & degs_mouse$avg_log2FC>1,]
  deg_mouse_geneNames_mm <- degs_signif$gene
  
  m2h <- mouse2human(deg_mouse_geneNames_mm)
  deg_mouse_geneNames_hs <- intersect(m2h$humanGene, rownames(so_hm))
  m2h <- m2h[m2h$humanGene %in% deg_mouse_geneNames_hs,]
  deg_mouse_geneNames_mapped_mm <- unique(m2h$mouseGene)
  degs_signif_mapped <- degs_signif[degs_signif$gene %in% deg_mouse_geneNames_mapped_mm,]
  
  degs_mouse_nSignif[cellIdent,] <- c(length(deg_mouse_geneNames_mm), mean(degs_signif$avg_log2FC), length(deg_mouse_geneNames_mapped_mm), mean(degs_signif_mapped$avg_log2FC))
}


# CALCULATE MODULE SCORE FOR EACH MOUSE CELL_IDENT--------------------------------------
# We'll use top DEGs for each cellIdent from the Mouse only object
# Maybe vary # of DEGS or logFC threshold

#use only p_val_adj<0.05
degs_mouse <- subset(degs_mouse, p_val_adj<0.05)

#also min log2FC and pct.1 thresholds
table(degs_mouse$cellIdent, degs_mouse$avg_log2FC>1 & degs_mouse$pct.1>0.5)

geneNames_hs <- rownames(so_hm)

genes_degs_mouse_top_mm <- sapply(cellIdents, function(x) degs_mouse$gene[degs_mouse$avg_log2FC>1 & degs_mouse$pct.1>0.5 & degs_mouse$cellIdent==x]) 
genes_degs_mouse_top_hs <- sapply(genes_degs_mouse_top_mm, function(x) {
  m2h <- mouse2human(x)
  intersect(m2h$humanGene, geneNames_hs)
})

so_hm <- AddModuleScore(so_hm, features = genes_degs_mouse_top_hs)
#rename the score columns
ncols <- ncol(so_hm@meta.data)
mm_score_deg_names <- paste0("mm_score_deg_",cellIdents)
colnames(so_hm@meta.data)[(ncols-length(cellIdents)+1):ncols] <- mm_score_deg_names
rm(ncols)

#Re-classify without ISG scores
cellIdents_noISG <- cellIdents[cellIdents!="ISG"]
mm_score_deg_names_noISG <- mm_score_deg_names[cellIdents!="ISG"]
a <- so_hm@meta.data[, mm_score_deg_names_noISG]
so_hm$mm_deg_maxScore_noISG <- rowMaxes(a)
so_hm$mm_deg_pred_noISG <- cellIdents_noISG[rowWhichMaxes(a)]

# hm_clust_mmDEGscore_means <- sc_seurat_aggregate_vars(so_hm, mm_score_deg_names, "cellIdent", FUN = mean)
# colnames(hm_clust_mmDEGscore_means) <- paste0(cellIdents, "_score")

#with ISG
hm_clust_mmDEGscore_means <- sc_seurat_aggregate_vars(so_hm, mm_score_deg_names, "seurat_clusters", FUN = mean)
colnames(hm_clust_mmDEGscore_means) <- paste0(cellIdents, "_score")
writeDataFrameToText(hm_clust_mmDEGscore_means, file.path(analysisStageFolder, glue("hm_clust_mmDEGscore_means_{STAGE}.txt")))

#without ISG
hm_clust_mmDEGscore_means_noISG <- sc_seurat_aggregate_vars(so_hm, mm_score_deg_names_noISG, "seurat_clusters", FUN = mean)
colnames(hm_clust_mmDEGscore_means_noISG) <- paste0(cellIdents_noISG, "_score")
writeDataFrameToText(hm_clust_mmDEGscore_means_noISG, file.path(analysisStageFolder, glue("hm_clust_mmDEGscore_means_noISG_{STAGE}.txt")))

color_limits <- c(-0.6, 1.3)
group.bys.2 <- c("cellIdent", "RNA_snn_res.1.75", "seurat_clusters", "mm_deg_pred")
group.by.2_titles <- c("Mouse cellIdent", "Amp2 Cluster", "Combined Cluster", "pred. cellIdent")

p1 <- lapply(1:length(group.bys.2), function(i) {
  DimPlot(so_hm, group.by = group.bys.2[i], label = T, label.size = 3, shuffle = T, raster = T) + NoAxes() +
    ggtitle(group.by.2_titles[i]) +
    theme(plot.title = element_text(size=12), legend.key.size = unit(0.1, "cm"))
})

p2 <- lapply(1:length(cellIdents), function(i) {
  FeaturePlot(so_hm, features = mm_score_deg_names[i], raster = T) + 
    scale_colour_gradientn(colours = rev(brewer.pal(n = 11, name = "RdBu")), limits = color_limits, oob = scales::squish) +
    NoAxes() +
    theme(legend.position="none", plot.title = element_text(size=12)) +
    ggtitle(paste0(cellIdents[i], "_score"))
})

p_all <- do.call(wrap_plots, c(p1,p2))
pdf(file.path(analysisStageFolder,"hm_mm_scores_deg.pdf"), width = 15, height = 12)
print(do.call(wrap_plots, p1))
print(do.call(wrap_plots, p2))
dev.off()
rm(p1, p2)

a <- rbind(tableDF(so_hm$cellIdent, so_hm$mm_deg_pred),
           tableDF(so_hm$RNA_snn_res.1.75, so_hm$mm_deg_pred))

table(so_hm$mm_deg_pred, so_hm$cellIdent)

a <- so_hm@meta.data %>% group_by(cellIdent)  %>% summarise_if(starts_with("mm_score_deg") , mean)

# USE PAULS DEGS OF MYELOID SUBSETS TO SCORE hm CELLS--------------------------------------
#One set is Macs & Monos (C1, C2, NC1, NC2 & RM)
#The other is DCs (Ccr7, DC1, DC2, pDC)
#ISG and MDSCs are omitted

degs_mouse_macsMonos <- read.csv("analysis/integrated/degs_myeloid_subsets_pjh/degs_mac.mono_integrated.object.csv", row.names = 1)
degs_mouse_macsMonos <- sc_seurat_deg_clean(degs_mouse_macsMonos)
degs_mouse_macsMonos <- degs_mouse_macsMonos[degs_mouse_macsMonos$p_val_adj<0.05, ]

degs_mouse_DCs <- read.csv("analysis/integrated/degs_myeloid_subsets_pjh/degs_DCs_integrated.object.csv", row.names = 1)
degs_mouse_DCs <- sc_seurat_deg_clean(degs_mouse_DCs)
degs_mouse_DCs <- degs_mouse_macsMonos[degs_mouse_DCs$p_val_adj<0.05, ]

#also min log2FC and pct.1 thresholds
table(degs_mouse_macsMonos$cluster, degs_mouse_macsMonos$avg_log2FC>1 & degs_mouse_macsMonos$pct.1>0.5)

# IMPORT JOYCE KANG'S TRANSFERRED MOUSE LABELS ONTO AMP2--------------------------------------

#We first did it with ISG as one of the cellIdents. Now
#we have gotten rid of the ISG label (but are using the same cells)

# colnames(so_amp2@meta.data) <- gsub("cellIdent", "cellIdent_inclISG", colnames(so_amp2@meta.data))
# amp2_mouse_labels_joyce <- read.csv("Joyce_Kang/AMP2_withlabel_transfer (1).csv", row.names = 1)
# amp2_mouse_labels_joyce <- read.csv("Joyce_Kang/AMP2_withlabel_transfer_221109.csv", row.names = 1)
amp2_mouse_labels_joyce <- read.csv("Joyce_Kang/AMP2_withlabel_transfer_221122.csv", row.names = 1, stringsAsFactors = T)

# amp2_mouse_labels_joyce$cellIdent_Symphony <- as.factor(amp2_mouse_labels_joyce$cellIdent_Symphony)
# amp2_mouse_labels_joyce$cellIdent_Harmony <- as.factor(amp2_mouse_labels_joyce$cellIdent_Harmony)

identical(rownames(amp2_mouse_labels_joyce), colnames(so_amp2)) #TRUE
identical(as.character(amp2_mouse_labels_joyce$Sample), unname(so_amp2$Sample)) #TRUE
amp2_mouse_labels_joyce$Sample <- NULL
amp2_mouse_labels_joyce$Activity <- NULL
so_amp2@meta.data <- cbind(so_amp2@meta.data, amp2_mouse_labels_joyce)

vars_saveByName(so_amp2, "R_data/amp")


#load Joyce's harmonized human+mouse seurat object
# so_hm_joyce <- readRDS("Joyce_Kang/denovo_obj_thetaspecies2.5sample0.5tech0.5.rds")
so_hm_joyce <- readRDS("Joyce_Kang/vg_bySpecies_2/denovo_obj_thetaspecies2.5sample0.5tech0.5_labelTransfer.rds")

# COMPARE THE VARIOUS PREDICTIONS OF AMP2 CELLIDENTS--------------------------------------
preds <- so_amp2@meta.data[,85:91]  #mm_cor... or labels...
label_names <- colnames(preds)
n.labels <- length(label_names)
#there should be a more elegant way to do this than
#double loop, but I can't think of it now
#Also this is just getting overall aggreement. Later we should break it
#down by cellIdent
agreement <- matrix(0, nrow = n.labels, ncol = n.labels, dimnames = list(label_names, label_names))
for(i in 1:n.labels){
  for(j in 1:n.labels){
    agreement[i,j] <- sum (preds[,i]==preds[,j])
  }
}
rm(i,j)
agreement <- round(agreement/nrow(preds),4) #convert sums to fractions

a <- unname(agreement)

pred_cellIdent_rates <- t(sapply(label_names, function(x) tableRates(preds[, x], digits = 3)))


# PRINT DIMPLOTS OF THE PREDICTIONS--------------------------------------
ptSize <- 0.2
#single plot for each predictor
for(label_name in label_names){
  label_name_short <- gsub("_amp2", "", gsub("_pred", "", gsub("labels_", "", gsub("mm_", "", label_name))))
  pdf(file.path(analysisStageFolder, glue("dimplots_{label_name_short}.pdf")), width = 10, height = 8)
  print(sc_seurat_DimPlot(so_amp2, group.by = label_name, title = label_name_short))
  dev.off()
}


#plots split by predicted class
ptSize <- 0.5
for(label_name in label_names){
  label_name_short <- gsub("_amp2", "", gsub("_pred", "", gsub("labels_", "", gsub("mm_", "", label_name))))
  pdf(file.path(analysisStageFolder, glue("dimplots.split_{label_name_short}.pdf")), width = 10, height = 8)
  print(DimPlot(so_amp2, group.by = label_name, label = T, pt.size = ptSize, split.by = label_name, ncol = 3, raster = T) +
          theme(panel.border = element_rect(color = "black", fill = NA, size = 0.5), panel.grid.major = element_line(color = "gray", size = 0.1))) 
  
  dev.off()
}

# SUMMARIZE AMP2 BY SAMPLE AND MAPPED CELLIDENT--------------------------------------
#Code adapted from Joyce Kang
library(ggpubr)
fig.size(5, 10)
so_amp2@meta.data %>%
  subset(cellIdent_Harmony %in% c("C1", "C2")) %>%
  group_by(Sample, Activity, cellIdent_Harmony) %>%
  dplyr::summarise(n = n()) %>%
  mutate(freq = n / sum(n)) %>%
  mutate(fracOfOther = n / (sum(n)-n)) %>%
  filter(Activity != 'NA') %>% # remove patients without Activity available
  mutate(Activity = as.numeric(Activity)) %>%
  ggplot(aes(x = Activity, y = fracOfOther)) +
  geom_point() + facet_wrap(~cellIdent_Harmony, ncol = 6) + ylim(0,1) +
  theme_classic() + geom_smooth(method='lm') +
  stat_cor(p.accuracy = 0.001, r.accuracy = 0.01, size = 3) +
  xlab('Disease Activity') + ylab('Fraction of predicted label')




# ADD AMP2 TECHNOLOGY FROM JOYCE--------------------------------------
#These patients had 3'v2. The rest had 3'v3
so_amp2$technology <- "3'v3"
so_amp2$technology[so_amp2$Sample %in% c('200-2753', '200-0137', '200-2808', '200-1025', '200-0382', '200-2110', '200-1156', '200-0881', '200-1241')] <- "3'v2"

# LOAD AMP ACTIVITY AND CHRONICITY SUBSCORES FROM FILE FROM PAUL--------------------------------------

amp2_pathology <- read.table("data/AMP/AMP_LN_Central_Path_Scoring_12-2022.txt", sep = "\t", header = T)

#One Subject has duplicate 3 entries (3 visits)
amp2_pathology$AMP_Subject_ID[duplicated(amp2_pathology$AMP_Subject_ID)]
#"200-0366" "200-0366"
#We don't know which visit corresponds to the data in the seurat object, so we decided to just throw out all three
amp2_pathology <- amp2_pathology %>% subset(AMP_Subject_ID != "200-0366")

#Some of the Activity scores in the spreadsheet differ from what you get from calculation:
amp2_pathology$Activity_calc <- amp2_pathology$activ_endocap_hypercell + amp2_pathology$activ_Neutrophils_karyorrhexis + 2*amp2_pathology$activ_fibrinoid_necrosis + amp2_pathology$activ_wire_loops._hyaline_thrombi + 2*amp2_pathology$activ_cell_fibrocell_crescents + amp2_pathology$activ_interstitial_inflam
# > table(amp2_pathology$Activity - amp2_pathology$Activity_calc)
# 
# -2  -1   0   1 
# 2   7 121   1 

#Chronicity scores are ok (checked in Excel)

n.venn(so_amp2$Sample, amp2_pathology$AMP_Subject_ID)

so_amp2@meta.data <- df_rename_column(so_amp2@meta.data, "Activity", "Activity_old")
so_amp2@meta.data <- df_rename_column(so_amp2@meta.data, "Chronicity", "Chronicity_old")

amp2_samples <- so_amp2@meta.data[!duplicated(so_amp2$Sample),] #take first row for each sample
rownames(amp2_samples) <- amp2_samples$Sample
amp2_samples <- amp2_samples %>% select(c(Sample, AMP.ID:biopsy.length.from.site.mm)) #sample-level metadata

amp2_samples <- merge(amp2_samples, amp2_pathology, by.x = "Sample", by.y = "AMP_Subject_ID", all.x = T)

table(amp2_samples$Activity_old == amp2_samples$Activity, useNA = "ifany")
table(amp2_samples$Activity_old == amp2_samples$Activity_calc, useNA = "ifany")
table(amp2_samples$Activity_old, amp2_samples$Activity, useNA = "ifany")
table(amp2_samples$Activity - amp2_samples$Activity_old, useNA = "ifany")
hist(amp2_samples$Activity - amp2_samples$Activity_old, breaks = 15)
table(amp2_samples$Activity_old, amp2_samples$Activity_calc, useNA = "ifany")

grep("\\.x$", colnames(amp2_samples), value = T)
#"Sex.x"        "Race.x"       "Ethnicity.x"  "ISN.x"
table(amp2_samples$Sex.x, amp2_samples$Sex.y, useNA = "ifany")
table(amp2_samples$Race.x, amp2_samples$Race.y, useNA = "ifany")
table(amp2_samples$Ethnicity.x, amp2_samples$Ethnicity.y, useNA = "ifany")
table(amp2_samples$ISN.x, amp2_samples$ISN.y, useNA = "ifany")
table(amp2_samples$Chronicity_old, amp2_samples$Chronicity, useNA = "ifany")


#Set new Activity to the calculated version from Pathology spreadsheet
#But where that is NA (patient is not in spreadsheet), use the old version
amp2_samples$Activity_new <- ifelse (is.na(amp2_samples$Activity_calc),  amp2_samples$Activity_old,  amp2_samples$Activity_calc)

#Set new Chronicity to the version from Pathology spreadsheet
#But where that is NA (patient is not in spreadsheet), use the old version
amp2_samples$Chronicity_new <- ifelse (is.na(amp2_samples$Chronicity),  amp2_samples$Chronicity_old,  amp2_samples$Chronicity)

amp2_samples <- amp2_samples %>% select(!c("Activity", "Chronicity", "Activity_calc"))


a <- amp2_samples %>% select(Sample | Activity_new | starts_with("activ_") | Chronicity_new | starts_with("chron_"))

so_amp2@meta.data <- merge(so_amp2@meta.data, a, by = "Sample")
rm(a)

vars_saveByName(so_amp2, "R_data/amp/")


# LOAD AMP APOL1 GENOTYPES FROM FILE FROM PAUL--------------------------------------
#This includes only some of the AMP patients
amp2_APOL1 <- read.table("data/AMP/amp_APOL1_pipeline.txt", sep = "\t", header = T, row.names = 1, colClasses = "factor")
amp2_APOL1 <- amp2_APOL1 %>% rename_with(function(x){paste0("APOL1_", x)}) #Add APOL1_ to start of each column name
amp2_APOL1 <- amp2_APOL1 %>% rownames_to_column(var = "Sample")

#update sample metadata
amp2_samples <- merge(amp2_samples, amp2_APOL1, by = "Sample")

#update amp2 seurat object
so_amp2@meta.data <- merge(so_amp2@meta.data, amp2_APOL1, by = "Sample", all.x = T) #update metadata
rownames(so_amp2@meta.data) <- so_amp2$cells #put cell names back, which merge dropped
vars_saveByName(so_amp2, "R_data/amp/")

#update human-mouse merged seurat object
amp2_APOL1 <- amp2_APOL1 %>% rename_with(.cols = !Sample, function(x){paste0("amp_", x)}) #Add amp_ to start of each column name since they're unique to amp
so_hm@meta.data <- merge(so_hm@meta.data, amp2_APOL1, by = "Sample", all.x = T) #update metadata
so_hm@meta.data <- so_hm@meta.data[Cells(so_hm), ] #make sure everything is in the right order
rownames(so_hm@meta.data) <- so_hm$NAME #put cell names back, which merge dropped

#update human-mouse RM only seurat object
meta.data_hm_RM_joyce <- so_hm_RM@meta.data
so_hm_RM@meta.data <- so_hm@meta.data[Cells(so_hm_RM),] #subset metadata
so_hm_RM$clust_RM <- meta.data_hm_RM_joyce$mycellIdent
so_hm_RM@meta.data <- so_hm_RM@meta.data %>% relocate(clust_RM, .after = cellIdent)
vars_saveByName(so_hm_RM, "R_data/human_mouse/")

#Add clust_RM to so_hm
so_hm$clust_RM <- NA
so_hm@meta.data[Cells(so_hm_RM),]$clust_RM <- so_hm_RM$clust_RM
so_hm@meta.data <- so_hm@meta.data %>% relocate(clust_RM, .after = cellIdent)
vars_saveByName(so_hm, "R_data/human_mouse/")


