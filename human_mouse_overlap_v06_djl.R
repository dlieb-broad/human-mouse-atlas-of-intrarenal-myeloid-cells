---
  title: "human_mouse_overlap"
output: 
  html_notebook: 
  code_folding: hide
fig_caption: yes
---
  
  #  GOAL: IDENTIFY CLUSTER SPECIFIC OVERLAPPING GENES BETWEEN HUMANS AND MICE. DO THIS BY STRAIN 
  
  #0. PRELIM.
  #load libraries
  ```{r}
library(Seurat) 
library(parallel)
library(ggplot2)
library(tidyverse)
library(dplyr)
library(patchwork)
library(homologene)
library(venn)
library(VennDiagram)
# library(topGO)
library(org.Mm.eg.db)
library(harmony)
library(xgboost)

```

#
```{r, setup}
rootDir <- "/Volumes/seq_hacohenlab1/phoover/rnaseq/analysis/sc_RNAseq/mouse/MP/Mouse_Seurat_Analysis/PJH_scripts"
knitr::opts_knit$set(root.dir = rootDir)
setwd(rootDir)

LOCATION <- "/Volumes/seq_hacohenlab1/david"
rnaseqFolder <- file.path(LOCATION, "rna-seq")
source(file.path(rnaseqFolder, "R_scripts/scRNAseq.R"))
project <- "LN_human_mouse"

getwd()
```


1a.LOAD SEURAT OBJECTS FOR MICE
```{r include=FALSE}
setwd(rootDir)
so_yaa <- readRDS("1_yaa/yaa_myeloid/yaa_REDO_renamed_v03_NO_BLOOD.rds")
so_yaa_1k <- so_yaa #this has 1K min gene cutoff per cell, where we used 500 for other strains; we just realized it
so_yaa <- readRDS("1_yaa/yaa_myeloid/zz_old/yaa_nygenome_kidney.blood_young.sick_myeloid_FINAL.rds") #this has min 500
so_yaa <- so_yaa[,so_yaa$compartment=="kidney"] #reduce to kidney only, i.e no blood

setdiff(colnames(so_yaa@meta.data), colnames(so_yaa_1k@meta.data))
#character(0) no meta data in 500 set that's not in 1000 set
setdiff(colnames(so_yaa_1k@meta.data), colnames(so_yaa@meta.data))
# "gene.set.score" "ClusterIdents" #these two columns are in 1000 meta data, but not in 500. 
# Copy it over
cellNames_yaa_1k <- colnames(so_yaa_1k)
metaData_yaa <- so_yaa@meta.data
metaData_yaa$gene.set.score <- NA
metaData_yaa[cellNames_yaa_1k,]$gene.set.score <- so_yaa_1k$gene.set.score
metaData_yaa$ClusterIdents <- factor(NA, levels = levels(so_yaa_1k$ClusterIdents))
metaData_yaa[cellNames_yaa_1k,]$ClusterIdents <- so_yaa_1k$ClusterIdents
so_yaa@meta.data <- metaData_yaa
rm(cellNames_yaa_1k,metaData_yaa)


so_nzbw <- readRDS("2_nzbw/nzbw_myeloid/nzbw_REDO_renamed_v04_NO_BLOOD.rds")
so_nzbw$ClusterIdents <- Idents(so_nzbw)
so_mrl <- readRDS("3_mrl/mrl_myeloid/zz_old/mrl_renamed_v03_NO_BLOOD.rds")
so_mrl$ClusterIdents <- Idents(so_mrl)
so_bxsb <- readRDS("4_bxsb/bxsb_myeloid/zz_old/bxsb_clean_sick.kidney_hmny_v04_renamed_NO_BLOOD.rds")
so_bxsb$ClusterIdents <- Idents(so_bxsb)

```

1b.LOAD TOP MARKERS FOR MICE
```{r include=FALSE}
setwd(rootDir)
markers_yaa <- read.csv("1_yaa/yaa_myeloid/yaa_REDO_renamed_v03_NO_BLOOD.csv")
markers_yaa <- df_rename_column(markers_yaa, "cluster", "clustName")

markers_nzbw <- read.csv("2_nzbw/nzbw_myeloid/nzbw_REDO_renamed_markers_v04_NO_BLOOD.csv")
markers_nzbw <- df_rename_column(markers_nzbw, "cluster", "clustName")

markers_mrl <- read.csv("3_mrl/mrl_myeloid/mrl_renamed_v03_NO_BLOOD.csv")
markers_mrl <- df_rename_column(markers_mrl, "cluster", "clustName")

markers_bxsb <- read.csv("4_bxsb/bxsb_myeloid/bxsb_clean_sick.kidney_hmny_v04_renamed_NO_BLOOD.csv")
markers_bxsb <- df_rename_column(markers_bxsb, "cluster", "clustName")

```

#2a.LOAD SEURAT OBJECTS FOR HUMANS
```{r}
amp_folder <- "../../../../_AMP"

amp1_folder <- file.path(amp_folder,"AMP1_careful")
so_amp1 <- readRDS(file.path(amp1_folder,"seuratObjects/myeloid/amp1_myeloid_pDCs_mm_cluster_sigs.rds"))
amp1_nCells <- ncol(so_amp1)

amp2_folder <- file.path(amp_folder,"AMP2_use.this")
# so_amp2 <-  readRDS(file.path(amp2_folder,"seurat_objects/amp2_myeloid_LN.only_noControl_noRepeat_PHASE1.AND.MOUSE.SCORES.AND.CLUSTS.ADDED.TO.METADATA.rds"))
so_amp2 <-  readRDS(file.path(amp2_folder,"seurat_objects/amp2_myeloid_2022.02.02.rds"))
beep()
amp2_nCells <- ncol(so_amp2)

```

#2b.LOAD TOP MARKERS FOR HUMANS
```{r echo=FALSE}
markers_amp1Myeloid <- read.csv("/Volumes/seq_hacohenlab1/phoover/rnaseq/analysis/sc_RNAseq/mouse/MP/Mouse_Seurat_Analysis/PJH_scripts/human_mouse_overlap/v02_tables/ampMyeloid_subset_markers.csv") #AMP Phase 1
markers_amp1Myeloid_pDC <- read.csv("/Volumes/seq_hacohenlab1/phoover/rnaseq/analysis/sc_RNAseq/_AMP/AMP1_careful/markers/DEG_myeloid_pDC_default.csv")

clustNums_amp1 <- unique(markers_amp1Myeloid$cluster) # 0,1,2,3,4
clustNames_amp1 <- c("CM0-Inflam", "CM1-Phago", "CM3-DC", "CM2-Res_Mac", "CM4-Rep_Mac")
names(clustNums_amp1) <- clustNames_amp1
clustNames_amp1 <- sort(clustNames_amp1)
clustNums_amp1 <- clustNums_amp1[clustNames_amp1]

markers_amp1Myeloid <- df_remove_columns(markers_amp1Myeloid, "X")
markers_amp1Myeloid <- df_move_columns(markers_amp1Myeloid, "gene first")
markers_amp1Myeloid <- df_rename_column(markers_amp1Myeloid, "cluster", "clustNum")
markers_amp1Myeloid$clustName <- sapply(markers_amp1Myeloid$clustNum, function(x) clustNames_amp1[which(clustNums_amp1==x)])

markers_amp2Myeloid <- read.csv("/Volumes/seq_hacohenlab1/phoover/rnaseq/analysis/sc_RNAseq/mouse/MP/Mouse_Seurat_Analysis/PJH_scripts/human_mouse_overlap/v02_tables/amp2_myeloid.markers_21.08.06.csv") #AMP Phase 2

#As of now (9/6/21) we just have cluster numbers for AMP 2, no names,
#but we'll use the numbers (formatted with two digits) as names so code works the same
clustNums_amp2 <- unique(markers_amp2Myeloid$cluster) # 0-21
clustNames_amp2 <- str_pad(clustNums_amp2, 2, pad = "0")
names(clustNums_amp2) <- clustNames_amp2
# clustNames_amp2 <- sort(clustNames_amp2) #not really need until we have useful names
clustNums_amp2 <- clustNums_amp2[clustNames_amp2]

markers_amp2Myeloid <- df_remove_columns(markers_amp2Myeloid, "X")
markers_amp2Myeloid <- df_move_columns(markers_amp2Myeloid, "gene first")
markers_amp2Myeloid <- df_rename_column(markers_amp2Myeloid, "cluster", "clustNum")
markers_amp2Myeloid$clustName <- sapply(markers_amp2Myeloid$clustNum, function(x) clustNames_amp2[which(clustNums_amp2==x)])

if(FALSE) {
  #add corresponding mouse gene
  amp1Mouse_geneMap <- human2mouse(markers_amp1Myeloid$gene)
  markers_amp1Myeloid$gene_ms  
}



```


4c. generate lists of SHARED genes in analogous mouse and human cluster; this will be input for 
```{r include=FALSE}
a_all.genes <-  attr(venn_diagram_CM0_NC1, "intersections") # should save this list of unique and shared genes for a cluster
a_shared.genes <- a_all.genes$`human_CM0:mouse_NC1` 
a_shared.genes # this is 
```

#define functions for comparing gene sets, usually human and mouse,
#but can do two human or two mouse
```{r}
#compare two clusters, returning a list with significant (p_adj<=0.05) common, clust1 only, and clust2 only genes.
#Default is first is human and second is mouse and we will convert human genes to mouse. By default,
#filter both clusters for pval_adj <0.05
clust_compare <- function(clust1Name, clust2Name, clust1Markers = markers_amp1Myeloid, clust2Markers = markers_yaa, clust1_label = "human", clust2_label = "mouse", h2m = TRUE, padj_cutoff = 0.05){
  if(!is.na(padj_cutoff)){
    clust1Markers <- clust1Markers[clust1Markers$p_val_adj < padj_cutoff,]
    clust2Markers <- clust2Markers[clust2Markers$p_val_adj < padj_cutoff,]
  }
  clust1Genes <- clust1Markers$gene[clust1Markers$clustName==clust1Name]
  if(h2m) clust1Genes <- human2mouse(clust1Genes)$mouseGene
  
  clust2Genes <- clust2Markers$gene[clust2Markers$clustName==clust2Name]
  
  res <- list(intersect(clust2Genes,clust1Genes),
              setdiff(clust1Genes,clust2Genes),
              setdiff(clust2Genes,clust1Genes))
  
  names(res) <- c("common", paste0(clust1_label,"_only"), paste0(clust2_label,"_only"))
  
  res
}

#export to text a cluster comparison list created with clust_compare
clust_export_comparison <- function(clustComparison, filePath) {
  partNames <- names(clustComparison)
  text <- paste(paste(partNames[1], paste(clustComparison[[1]], collapse = ","), sep=","),
                paste(partNames[2], paste(clustComparison[[2]], collapse = ","), sep=","),
                paste(partNames[3], paste(clustComparison[[3]], collapse = ","), sep=","),
                sep = "\n")
  write(text, filePath)
}

#Count common genes between two clusters
clust_commonGenes_count <- function(clust1Name, clust2Name, clust1Markers = markers_amp1Myeloid, clust2Markers = markers_yaa, h2m = TRUE, padj_cutoff = 0.05){
  if(!is.na(padj_cutoff)){
    clust1Markers <- clust1Markers[clust1Markers$p_val_adj < padj_cutoff,]
    clust2Markers <- clust2Markers[clust2Markers$p_val_adj < padj_cutoff,]
  }
  clust1Genes <- clust1Markers$gene[clust1Markers$clustName==clust1Name]
  if(h2m) clust1Genes <- human2mouse(clust1Genes)$mouseGene
  
  clust2Genes <- clust2Markers$gene[clust2Markers$clustName==clust2Name]
  
  length(intersect(clust1Genes, clust2Genes))
}

#Calculate a score for common genes between two clusters
clust_commonGenes_score <- function(clust1Name, clust2Name, clust1Markers = markers_amp1Myeloid, clust2Markers = markers_yaa, h2m = TRUE, padj_cutoff = 0.05, nGenes_all = 10000){
  if(!is.na(padj_cutoff)){
    clust1Markers <- clust1Markers[clust1Markers$p_val_adj < padj_cutoff,]
    clust2Markers <- clust2Markers[clust2Markers$p_val_adj < padj_cutoff,]
  }
  clust1Genes <- clust1Markers$gene[clust1Markers$clustName==clust1Name]
  if(h2m) clust1Genes <- human2mouse(clust1Genes)$mouseGene
  
  clust2Genes <- clust2Markers$gene[clust2Markers$clustName==clust2Name]
  
  #score is -log10(p-value) of hypergeometric overlap
  # nGenes_all is # of genes in the relevant universe that the two gene sets are chosen from.
  # Hard to say what that should be. Will let default be 10,000, but can pass it explicitly
  -log10(phyper(q = length(intersect(clust1Genes, clust2Genes)) - 1,
                m = length(clust1Genes),
                n = nGenes_all - length(clust1Genes),
                k = length(clust2Genes),
                lower.tail = FALSE))
  
}

#Create a matrix of counts of common genes between all combos of clusters from two sets
clust_commonGenes_count_matrix <- function(clust1Markers, clust2Markers, h2m = TRUE, padj_cutoff = 0.05){
  clust1Names <- sort(unique(clust1Markers$clustName))
  if(is.null(clust1Names)) clust1Names <- sort(unique(clust1Markers$clustNum))
  clust2Names <- sort(unique(clust2Markers$clustName))
  if(is.null(clust2Names)) clust2Names <- sort(unique(clust2Markers$clustNum))
  browser()
  #Create vectorized version of our common gene count function
  clust_commonGenes_count_vec <- Vectorize(clust_commonGenes_count, c("clust1Name", "clust2Name"))
  
  #Do the pval filtering up front so we don't have to do it for each combination
  if(!is.na(padj_cutoff)){
    clust1Markers <- clust1Markers[clust1Markers$p_val_adj < padj_cutoff,]
    clust2Markers <- clust2Markers[clust2Markers$p_val_adj < padj_cutoff,]
  }
  
  mat <- outer(clust1Names, clust2Names, FUN="clust_commonGenes_count_vec", clust1Markers=clust1Markers, clust2Markers=clust2Markers, h2m = h2m, padj_cutoff=NA)
  
  counts1 <- table(clust1Markers$clustName)
  counts2 <- table(clust2Markers$clustName)
  dimnames(mat) <- list(paste0(clust1Names, " (", counts1, ")"),
                        paste0(clust2Names, " (", counts2, ")"))
  
  t(mat)
  
}

#Create a matrix of scores of common genes between all combos of clusters from two sets
clust_commonGenes_score_matrix <- function(clust1Markers, clust2Markers, h2m = TRUE, padj_cutoff = 0.05, nGenes_all = 10000){
  clust1Names <- sort(unique(clust1Markers$clustName))
  clust2Names <- sort(unique(clust2Markers$clustName))
  
  clust_commonGenes_score_vec <- Vectorize(clust_commonGenes_score, c("clust1Name", "clust2Name"))
  
  #Do the pval filtering up front so we don't have to do it for each combination
  if(!is.na(padj_cutoff)){
    clust1Markers <- clust1Markers[clust1Markers$p_val_adj < padj_cutoff,]
    clust2Markers <- clust2Markers[clust2Markers$p_val_adj < padj_cutoff,]
  }
  
  mat <- outer(clust1Names, clust2Names, FUN="clust_commonGenes_score_vec", clust1Markers=clust1Markers, clust2Markers=clust2Markers, h2m = h2m, padj_cutoff=NA)
  
  counts1 <- table(clust1Markers$clustName)
  counts2 <- table(clust2Markers$clustName)
  dimnames(mat) <- list(paste0(clust1Names, " (", counts1, ")"),
                        paste0(clust2Names, " (", counts2, ")"))
  
  t(mat)
  
}

#create venn diagram showing overlap and non-overlap between genes of two clusters
clust_venn <- function(clust1Name, clust2Name, clust1Markers = markers_amp1Myeloid, clust2Markers = markers_yaa, h2m = TRUE, padj_cutoff = 0.05){
  if(!is.na(padj_cutoff)){
    clust1Markers <- clust1Markers[clust1Markers$p_val_adj < padj_cutoff,]
    clust2Markers <- clust2Markers[clust2Markers$p_val_adj < padj_cutoff,]
  }
  
  clust1Genes <- clust1Markers$gene[clust1Markers$clustName==clust1Name]
  if(h2m) clust1Genes <- human2mouse(clust1Genes)$mouseGene
  
  clust2Genes <- clust2Markers$gene[clust2Markers$clustName==clust2Name]
  
  venn::venn(list(clust1Genes, clust2Genes), snames = c(clust1Name, clust2Name))
}

#Create a list of multiple cluster comparisons using corresponding human/mouse
#clusters listed in a file
clust_compare_list <- function(clustCorrespondencesPath, clust1Markers = markers_amp1Myeloid, clust2Markers = markers_yaa, padj_cutoff = 0.05){
  clust_correspondences <- read.table(clustCorrespondencesPath, header = T)
  
  comparisons <- lapply(1:nrow(clust_correspondences), function(x) clust_compare(clust_correspondences[x,1], clust_correspondences[x,2], clust1Markers=clust1Markers, clust2Markers=clust2Markers, padj_cutoff = padj_cutoff))
  
  names(comparisons) <- paste(clust_correspondences[,1], clust_correspondences[,2], sep = "_vs_")
  
  comparisons
}

#Create data frame with all common, 1st set only and 2nd set only genes for each
#combo of two clusters clusters.
clust_compare_df <- function(clust1Markers, clust2Markers, dataName_1, dataName_2, h2m = TRUE, padj_cutoff = 0.05){
  clust1Names <- sort(unique(clust1Markers$clustName))
  clust2Names <- sort(unique(clust2Markers$clustName))
  
  #Do the pval filtering up front so we don't have to do it for each combination
  if(!is.na(padj_cutoff)){
    clust1Markers <- clust1Markers[clust1Markers$p_val_adj < padj_cutoff,]
    clust2Markers <- clust2Markers[clust2Markers$p_val_adj < padj_cutoff,]
  }
  
  df_all <- data.frame()
  for(clust1Name in clust1Names){
    for(clust2Name in clust2Names){
      clust_compare <- clust_compare(clust1Name = clust1Name, clust2Name = clust2Name, clust1Markers =  clust1Markers, clust2Markers = clust2Markers, clust1_label = "data1", clust2_label = "data2", h2m = h2m, padj_cutoff = NA)
      df_one <- data.frame()
      part <- "common"
      genes <- clust_compare[[part]]
      if(length(genes)>0){
        df_one_part <- data.frame(data1 = dataName_1,
                                  clust1 = clust1Name,
                                  data2 = dataName_2,
                                  clust2 = clust2Name,
                                  part = part,
                                  gene = genes)
        df_one <- rbind(df_one, df_one_part)
      }
      
      
      part <- "data1_only"
      genes <- clust_compare[[part]]
      if(length(genes)>0){
        df_one_part <- data.frame(data1 = dataName_1,
                                  clust1 = clust1Name,
                                  data2 = dataName_2,
                                  clust2 = clust2Name,
                                  part = part,
                                  gene = genes)
        df_one <- rbind(df_one, df_one_part)
      }
      
      part <- "data2_only"
      genes <- clust_compare[[part]]
      if(length(genes)>0){
        df_one_part <- data.frame(data1 = dataName_1,
                                  clust1 = clust1Name,
                                  data2 = dataName_2,
                                  clust2 = clust2Name,
                                  part = part,
                                  gene = genes)
        df_one <- rbind(df_one, df_one_part)
      }
      
      df_all <- rbind(df_all, df_one)
    }
  }
  df_all$data1 <- as.factor(df_all$data1)
  df_all$clust1 <- as.factor(df_all$clust1)
  df_all$data2 <- as.factor(df_all$data2)
  df_all$clust2 <- as.factor(df_all$clust2)
  df_all$part <- as.factor(df_all$part)
  
  df_all
}
```

SCRATCH
```{r}

clusts_human_yaa <- read.table("cluster_correspondences/human_yaa.txt", header = T)

a <- clust_compare("CM0-Inflam", "non_classical_1_yaa", markers_amp1Myeloid, markers_yaa)
a <- clust_compare("CM0-Inflam", "00", markers_amp1Myeloid, markers_amp2Myeloid, "amp1", "amp2", h2m = FALSE)
clust_export_comparison(a, "cluster_overlaps/human_CM0-Inflam_vs_yaa_non_classical_1.txt")

clust_commonGenes_count("CM0-Inflam", "non_classical_1_yaa", markers_amp1Myeloid, markers_yaa)
clust_commonGenes_count("CM0-Inflam", "00", markers_amp1Myeloid, markers_amp2Myeloid, h2m = FALSE)

#amp1 vs each mouse strain
amp1_vs_yaa_counts <- clust_commonGenes_count_matrix(markers_amp1Myeloid, markers_yaa)
amp1_vs_nzbw_counts <- clust_commonGenes_count_matrix(markers_amp1Myeloid, markers_nzbw)
amp1_vs_mrl_counts <- clust_commonGenes_count_matrix(markers_amp1Myeloid, markers_mrl)
amp1_vs_bxsb_counts <- clust_commonGenes_count_matrix(markers_amp1Myeloid, markers_bxsb)

#amp2 vs each mouse strain
amp2_vs_yaa_counts <- clust_commonGenes_count_matrix(markers_amp2Myeloid, markers_yaa, )
amp2_vs_nzbw_counts <- clust_commonGenes_count_matrix(markers_amp2Myeloid, markers_nzbw)
amp2_vs_mrl_counts <- clust_commonGenes_count_matrix(markers_amp2Myeloid, markers_mrl)
amp2_vs_bxsb_counts <- clust_commonGenes_count_matrix(markers_amp2Myeloid, markers_bxsb)

human_amp1_vs_amp2_counts <- clust_commonGenes_count_matrix(markers_amp1Myeloid, markers_amp2Myeloid, h2m = FALSE)

clust_venn("CM0-Inflam", "non_classical_1_yaa")
clust_venn("CM0-Inflam", "00", markers_amp1Myeloid, markers_amp2Myeloid, h2m = FALSE)

q=55-1; m=192; n=10000-m; k=379
-log10(phyper(q, m, n, k, lower.tail = FALSE))
clust_commonGenes_score("CM0-Inflam", "non_classical_1_yaa", markers_amp1Myeloid, markers_yaa)
clust_commonGenes_score("CM0-Inflam", "00", markers_amp1Myeloid, markers_amp2Myeloid, h2m = FALSE)

amp1_vs_yaa_scores_post_h2m_10k <- clust_commonGenes_score_matrix(markers_amp1Myeloid, markers_yaa)
amp1_vs_nzbw_scores_post_h2m_10k <- clust_commonGenes_score_matrix(markers_amp1Myeloid, markers_nzbw)
amp1_vs_mrl_scores_post_h2m_10k <- clust_commonGenes_score_matrix(markers_amp1Myeloid, markers_mrl)
amp1_vs_bxsb_scores_post_h2m_10k <- clust_commonGenes_score_matrix(markers_amp1Myeloid, markers_bxsb)

amp2_vs_yaa_scores <- clust_commonGenes_score_matrix(markers_amp2Myeloid, markers_yaa, )
amp2_vs_nzbw_scores <- clust_commonGenes_score_matrix(markers_amp2Myeloid, markers_nzbw)
amp2_vs_mrl_scores <- clust_commonGenes_score_matrix(markers_amp2Myeloid, markers_mrl)
amp2_vs_bxsb_scores <- clust_commonGenes_score_matrix(markers_amp2Myeloid, markers_bxsb)

human_amp1_vs_amp2_scores <- clust_commonGenes_score_matrix(markers_amp1Myeloid, markers_amp2Myeloid, h2m = FALSE)

aa <- clust_compare_list("cluster_correspondences/human_yaa.txt")

human_clust_counts_signif <-table(markers_amp1Myeloid$clustName[markers_amp1Myeloid$p_val_adj<0.05])

a_counts_over_humanCounts <- round(sweep(a_counts, 2, human_clust_counts_signif, "/"), 4)

a_nzbw_CM2vsres_mac_1 <- clust_compare("CM2-Residential_Mac", "res_mac_1_nzbw", markers_amp1Myeloid, markers_nzbw)
a_nzbw_CM2vsres_mac_2 <- clust_compare("CM2-Residential_Mac", "res_mac_2_nzbw", markers_amp1Myeloid, markers_nzbw)
a_nzbw_CM4vsres_mac_1 <- clust_compare("CM4-Reparative_Mac", "res_mac_1_nzbw", markers_amp1Myeloid, markers_nzbw)
a_nzbw_CM4vsres_mac_2 <- clust_compare("CM4-Reparative_Mac", "res_mac_2_nzbw", markers_amp1Myeloid, markers_nzbw)

amp1_vs_yaa_compare_df <- clust_compare_df(clust1Markers = markers_amp1Myeloid, clust2Markers = markers_yaa, dataName_1 = "amp_myeloid", dataName_2 = "yaa")

amp1_vs_nzbw_compare_df <- clust_compare_df(clust1Markers = markers_amp1Myeloid, clust2Markers = markers_nzbw, dataName_1 = "amp_myeloid", dataName_2 = "nzbw")

amp1_vs_mrl_compare_df <- clust_compare_df(clust1Markers = markers_amp1Myeloid, clust2Markers = markers_mrl, dataName_1 = "amp_myeloid", dataName_2 = "mrl")

amp1_vs_bxsb_compare_df <- clust_compare_df(clust1Markers = markers_amp1Myeloid, clust2Markers = markers_bxsb, dataName_1 = "amp_myeloid", dataName_2 = "bxsb")

amp1_vs_mouse_compare_df <- rbind(amp1_vs_yaa_compare_df, amp1_vs_nzbw_compare_df, amp1_vs_mrl_compare_df, amp1_vs_bxsb_compare_df)
rm(amp1_vs_yaa_compare_df, amp1_vs_nzbw_compare_df, amp1_vs_mrl_compare_df, amp1_vs_bxsb_compare_df)

#take off the redundant strain suffix from cluster names
amp1_vs_mouse_compare_df$clust2 <- as.factor(gsub("(.+)_.+$", "\\1", amp1_vs_mouse_compare_df$clust2))


amp2_vs_yaa_compare_df <- clust_compare_df(clust1Markers = markers_amp2Myeloid, clust2Markers = markers_yaa, dataName_1 = "amp2_myeloid", dataName_2 = "yaa")

amp2_vs_nzbw_compare_df <- clust_compare_df(clust1Markers = markers_amp2Myeloid, clust2Markers = markers_nzbw, dataName_1 = "amp2_myeloid", dataName_2 = "nzbw")

amp2_vs_mrl_compare_df <- clust_compare_df(clust1Markers = markers_amp2Myeloid, clust2Markers = markers_mrl, dataName_1 = "amp2_myeloid", dataName_2 = "mrl")

amp2_vs_bxsb_compare_df <- clust_compare_df(clust1Markers = markers_amp2Myeloid, clust2Markers = markers_bxsb, dataName_1 = "amp2_myeloid", dataName_2 = "bxsb")

amp2_vs_mouse_compare_df <- rbind(amp2_vs_yaa_compare_df, amp2_vs_nzbw_compare_df, amp2_vs_mrl_compare_df, amp2_vs_bxsb_compare_df)

#take off the redundant strain suffix from cluster names
amp2_vs_mouse_compare_df$clust2 <- as.factor(gsub("(.+)_.+$", "\\1", amp2_vs_mouse_compare_df$clust2))

rm(amp2_vs_yaa_compare_df, amp2_vs_nzbw_compare_df, amp2_vs_mrl_compare_df, amp2_vs_bxsb_compare_df)

writeClipboard(amp2_vs_mouse_compare_df[amp2_vs_mouse_compare_df$part=="common",])

human_amp1_vs_amp2_compare_df <- clust_compare_df(clust1Markers = markers_amp1Myeloid, clust2Markers = markers_amp2Myeloid, dataName_1 = "amp1_myeloid", dataName_2 = "amp2_myeloid", h2m = FALSE)

#compare various cluster res. of combined harm. by strain
res0.2_vs_yaa_counts <- clust_commonGenes_count_matrix(markers_no_regress_harm_strain, markers_yaa, h2m = F)
res0.2_vs_nzbw_counts <- clust_commonGenes_count_matrix(markers_no_regress_harm_strain, markers_nzbw, h2m = F)
res0.2_vs_mrl_counts <- clust_commonGenes_count_matrix(markers_no_regress_harm_strain, markers_mrl, h2m = F)
res0.2_vs_bxsb_counts <- clust_commonGenes_count_matrix(markers_no_regress_harm_strain, markers_bxsb, h2m = F)

res0.4_vs_yaa_counts <- clust_commonGenes_count_matrix(markers_no_regress_harm_strain_res0.4, markers_yaa, h2m = F)
res0.4_vs_nzbw_counts <- clust_commonGenes_count_matrix(markers_no_regress_harm_strain_res0.4, markers_nzbw, h2m = F)
res0.4_vs_mrl_counts <- clust_commonGenes_count_matrix(markers_no_regress_harm_strain_res0.4, markers_mrl, h2m = F)
res0.4_vs_bxsb_counts <- clust_commonGenes_count_matrix(markers_no_regress_harm_strain_res0.4, markers_bxsb, h2m = F)

res0.6_vs_yaa_counts <- clust_commonGenes_count_matrix(markers_no_regress_harm_strain_res0.6, markers_yaa, h2m = F)
res0.6_vs_nzbw_counts <- clust_commonGenes_count_matrix(markers_no_regress_harm_strain_res0.6, markers_nzbw, h2m = F)
res0.6_vs_mrl_counts <- clust_commonGenes_count_matrix(markers_no_regress_harm_strain_res0.6, markers_mrl, h2m = F)
res0.6_vs_bxsb_counts <- clust_commonGenes_count_matrix(markers_no_regress_harm_strain_res0.6, markers_bxsb, h2m = F)

res0.8_vs_yaa_counts <- clust_commonGenes_count_matrix(markers_no_regress_harm_strain_res0.8, markers_yaa, h2m = F)
res0.8_vs_nzbw_counts <- clust_commonGenes_count_matrix(markers_no_regress_harm_strain_res0.8, markers_nzbw, h2m = F)
res0.8_vs_mrl_counts <- clust_commonGenes_count_matrix(markers_no_regress_harm_strain_res0.8, markers_mrl, h2m = F)
res0.8_vs_bxsb_counts <- clust_commonGenes_count_matrix(markers_no_regress_harm_strain_res0.8, markers_bxsb, h2m = F)

res0.2_vs_oldClustIdents_counts <- tableDF(so_mouse$seurat_clusters_res0.2, so_mouse$ClusterIdents_old, useNA = "no") #exclude NAs
res0.4_vs_oldClustIdents_counts <- tableDF(so_mouse$seurat_clusters_res0.4, so_mouse$ClusterIdents_old, useNA = "no")
res0.6_vs_oldClustIdents_counts <- tableDF(so_mouse$seurat_clusters_res0.6, so_mouse$ClusterIdents_old, useNA = "no")
res0.8_vs_oldClustIdents_counts <- tableDF(so_mouse$seurat_clusters_res0.8, so_mouse$ClusterIdents_old, useNA = "no")

res0.2_vs_oldClustIdents_rates <- tableRates(so_mouse$seurat_clusters_res0.2, so_mouse$ClusterIdents_old, digits = 4) #automatically excludes NAs
res0.4_vs_oldClustIdents_rates <- tableRates(so_mouse$seurat_clusters_res0.4, so_mouse$ClusterIdents_old, digits = 4)
res0.6_vs_oldClustIdents_rates <- tableRates(so_mouse$seurat_clusters_res0.6, so_mouse$ClusterIdents_old, digits = 4)
res0.8_vs_oldClustIdents_rates <- tableRates(so_mouse$seurat_clusters_res0.8, so_mouse$ClusterIdents_old, digits = 4)

res0.2_vs_oldClustIdents_entropy <- apply(res0.2_vs_oldClustIdents_rates, MARGIN = 1, FUN = entropy)
res0.4_vs_oldClustIdents_entropy <- apply(res0.4_vs_oldClustIdents_rates, MARGIN = 1, FUN = entropy)
res0.6_vs_oldClustIdents_entropy <- apply(res0.6_vs_oldClustIdents_rates, MARGIN = 1, FUN = entropy)
res0.8_vs_oldClustIdents_entropy <- apply(res0.8_vs_oldClustIdents_rates, MARGIN = 1, FUN = entropy)

```

```{r}
DimPlot(bloodkid_so_bxsb, label = T)
DimPlot(so_bxsb, label = T)
```

#load saved seurat object that had combined data for all four mouse strains here
#or recalculate it from scratch in the next section
```{r}

trial <- "no_regress_harm_tech" #"no_regress" #"no_regress_harm_strain"

# so_mouse <- readRDS("0_combined/myeloid/so_mouse_myeloid.rds")

so_mouse_myeloid_no_regress <- readRDS("0_combined/myeloid/so_mouse_myeloid_no_regress.rds")
so_mouse_myeloid_no_regress_harm_tech <- readRDS("0_combined/myeloid/so_mouse_myeloid_no_regress_harm_tech.rds")
so_mouse_myeloid_no_regress_harm_tech_5 <- readRDS("0_combined/myeloid/so_mouse_myeloid_no_regress_harm_tech_5.rds")
so_mouse_myeloid_no_regress_harm_strain <- readRDS("0_combined/myeloid/so_mouse_myeloid_no_regress_harm_strain.rds")
so_mouse_myeloid_regress <- readRDS("0_combined/myeloid/so_mouse_myeloid_regress.rds")
so_mouse_myeloid_regress_harm_tech <- readRDS("0_combined/myeloid/so_mouse_myeloid_regress_harm_tech.rds")
so_mouse_myeloid_regress_nCount_mt_split <- readRDS("0_combined/myeloid/so_mouse_myeloid_regress_nCount_mt_split.rds")

# so_mouse_myeloid_no_regress_harm_strain_0.8 <- readRDS("0_combined/myeloid/so_mouse_myeloid_no_regress_harm_strain_res0.8.rds_RENAMED.rds")

# so_mouse_myeloid_no_regress_harm_strain_0.8_no_b <- readRDS("0_combined/myeloid/so_mouse_myeloid_no_regress_harm_strain_res0.8.rds_RENAMED_USE.THIS.rds")

so_mouse_myeloid_2022.03.24_hmny_bxsb.added_pjh <- readRDS("~/Downloads/NOBACKUP/NOBACKUP lupus_mouse_human/so_hmny_bxsb.added.rds")

if(false){
  so_mouse_myeloid_2022_01_07_hmny_pjh <- readRDS("0_combined/myeloid/2021-12-21_no_ILC/so_hmny_21.01.07.rds")
  beep()
  so_mouse <- so_mouse_myeloid_2022_01_07_hmny_pjh
  #make sure mouse clusters are in alphabetical order and also give some shorter names
  so_mouse$ClusterIdents <- as.character(so_mouse$ClusterIdents)
  mouse_clustIdents <- sort(unique(so_mouse$ClusterIdents))
  names(mouse_clustIdents) <- mouse_clustIdents
  mouse_clustIdents[c("classical_1", "classical_2", "non_classical_1", "non_classical_2", "res_mac_1", "res_mac_2")] <-
    c("cl1", "cl2", "nc1", "nc2", "rm1", "rm2")
  so_mouse$ClusterIdents <- mouse_clustIdents[so_mouse$ClusterIdents]
  so_mouse$ClusterIdents <- as.factor(so_mouse$ClusterIdents) #levels now in alpha order
  
  so_mouse$ClusterIdents_02 <- as.character(so_mouse$ClusterIdents_02)
  mouse_clustIdents2 <- mouse_clustIdents
  mouse_clustIdents2 <- mouse_clustIdents2[mouse_clustIdents2 %nin% c("rm1", "rm2")] #rm1&2
  mouse_clustIdents2 <- c(mouse_clustIdents2, res_mac = "rm")#replace with single rm
  so_mouse$ClusterIdents_02 <- mouse_clustIdents2[so_mouse$ClusterIdents_02]
  
  so_mouse$ClusterIdents_03 <- so_mouse$ClusterIdents_02 #clusterIdents_03 will include the splits of some of the clusters (RM & NC1 for now)
  
  #resmac and non-classica_1 subsets
  
  #resmac
  so_mouse_RM <- readRDS("0_combined/myeloid/2021-12-21_no_ILC/so_hmny_21.01.07_RM.rds")
  so_mouse_RM@meta.data <- droplevels(so_mouse_RM@meta.data)
  #Paul said use res=0.4 for res_macs
  so_mouse_RM$seurat_clusters <- so_mouse_RM$RNA_snn_res.0.4
  so_mouse_RM$ClusterIdents_03 <- paste0("rm_", as.numeric(so_mouse_RM$seurat_clusters))
  
  #assign to parent object
  so_mouse@meta.data$ClusterIdents_03[so_mouse$ClusterIdents_03=="rm"] <- so_mouse_RM$ClusterIdents_03
  
  so_mouse_RM$ClusterIdents_03 <- as.factor(so_mouse_RM$ClusterIdents_03)
  Idents(so_mouse_RM) <- so_mouse_RM$ClusterIdents_03
  
  
  
  #non-classical_1
  so_mouse_nc1 <- readRDS("0_combined/myeloid/2021-12-21_no_ILC/so_hmny_21.01.07_nc1.rds")
  so_mouse_nc1@meta.data <- droplevels(so_mouse_nc1@meta.data)
  #Paul said use res=0.3 for res_macs
  so_mouse_nc1$seurat_clusters <- so_mouse_nc1$RNA_snn_res.0.3
  so_mouse_nc1$ClusterIdents_03 <- paste0("nc1_", as.numeric(so_mouse_nc1$seurat_clusters))
  
  #assign to parent object
  so_mouse@meta.data$ClusterIdents_03[so_mouse$ClusterIdents_03=="nc1"] <- so_mouse_nc1$ClusterIdents_03
  
  so_mouse_nc1$ClusterIdents_03 <- as.factor(so_mouse_nc1$ClusterIdents_03)
  Idents(so_mouse_nc1) <- so_mouse_nc1$ClusterIdents_03
  
  
  so_mouse$ClusterIdents_02 <- as.factor(so_mouse$ClusterIdents_02) #levels now in alpha order
  so_mouse$ClusterIdents_03 <- as.factor(so_mouse$ClusterIdents_03) #levels now in alpha order
  
  Idents(so_mouse) <- so_mouse$ClusterIdents_03
  
  saveRDS(so_mouse, "0_combined/myeloid/2021-12-21_no_ILC/so_hmny_2022.01.09.rds")
}

so_mouse_myeloid_2022.03.16_varGenesTop2kByRank_noISGprolif <- readRDS("0_combined/myeloid/so_mouse_myeloid_2022-03-16_noISGprolif_harm_strain_PJH.rds")
beep()
so_mouse <- so_mouse_myeloid_2022.03.16_varGenesTop2kByRank_noISGprolif

#---------------------------------------------------------------------------------------------------------------


#Combine all 4 mouse seurat objects into one and also marker lists
```{r}
#Combine all 4 mouse seurat objects into one
strains <- c("yaa", "nzbw", "mrl", "bxsb")

markers_yaa$strain <- "yaa"; markers_nzbw$strain <- "nzbw"; markers_mrl$strain <- "mrl"; markers_bxsb$strain <- "bxsb"
markers_all_strains <- rbind(markers_yaa, markers_nzbw, markers_mrl, markers_bxsb)
#remove strain suffix from clustName
markers_all_strains$X <- NULL
markers_all_strains <- df_move_columns(markers_all_strains, "gene first; clustName first; p_val before p_val_adj")
markers_all_strains$clustName <- as.factor(gsub("(.+)_.+$", "\\1", markers_all_strains$clustName))

so_yaa$strain <- "yaa"; so_nzbw$strain <- "nzbw"; so_mrl$strain <- "mrl"; so_bxsb$strain <- "bxsb"
so_mouse <- merge(so_yaa, y = c(so_nzbw, so_mrl, so_bxsb), add.cell.ids = strains, project = "mouse")

#Put cells in random order for convenience of plotting and inspecting subsets
so_mouse_old <- so_mouse #so we can make sure we did it right
nCells <- ncol(so_mouse_old)
#this doesn't work. There seems to be a bug where Seurat object is not reordered if you don't reduce the # of cells
if(FALSE){
  set.seed(4765)
  random_idx <- sample(1:nCells)
  random_cellNames <- sample(colnames(so_mouse_old))
  so_mouse <- so_mouse_old[,random_idx[1:16414]]
  so_mouse <- so_mouse_old[,random_cellNames]  
}else{ #So we'll merge an extra copy of the first two cells [apparent bug: doesn't work for one] to the end and then take a random ordering of all cells except the extra ones
  so_mouse_one <- so_mouse_old[,1:2]
  so_mouse_one <- RenameCells(so_mouse_one, add.cell.id = "xxx") #make names different from originals so we can merge without any problem
  so_mouse <- merge(so_mouse_old, so_mouse_one)
  set.seed(4765)
  so_mouse <- so_mouse[,sample(1:nCells)]
  rm(so_mouse_one)
}
rm(so_mouse_old)
so_mouse$strain <- factor(so_mouse$strain, levels = strains)

#remove some unnecessary metadata
so_mouse$to.remove <- NULL
so_mouse$pANN_0.25_0.06_456 <- NULL
so_mouse$DF.classification <- NULL
so_mouse$DF.classifications_0.25_0.06_456 <- NULL
so_mouse$singlet <- NULL
so_mouse$prop.mito <- NULL

#combine mito pct which is in two different columns
so_mouse@meta.data[so_mouse$strain=="yaa", ]$percent.mt <- so_mouse@meta.data[so_mouse$strain=="yaa", ]$percent.mito
so_mouse$percent.mito <- NULL

#remove two cells that have particularly high percent.mt and weren't filtered out before
so_mouse <- subset(so_mouse, subset = percent.mt<20)


#rename these columns so it will not be written over when we cluster on the combined mouse object
so_mouse@meta.data <- df_rename_column(so_mouse@meta.data, "seurat_clusters", "seurat_clusters_old")
so_mouse@meta.data <- df_rename_column(so_mouse@meta.data, "ClusterIdents", "ClusterIdents_old")

#remove strain suffix from ClusterIdents
so_mouse$ClusterIdents_old <- as.factor(gsub("(.+)_.+$", "\\1", so_mouse$ClusterIdents_old))

#change all character metadata to factor
classes <- sapply(so_mouse@meta.data, class)
classes_char_idx <- which(classes == "character")
for(idx in classes_char_idx) so_mouse@meta.data[,idx] <- as.factor(so_mouse@meta.data[,idx])
rm(classes, classes_char_idx)

#stash active.ident and put strain data in there for convenience
so_mouse$ident_old <- Idents(so_mouse)
so_mouse$ident_old <- as.factor(gsub("(.+)_.+$", "\\1", so_mouse$ident_old)) #also take strain suffix off ident
Idents(so_mouse) <- so_mouse$strain

#summarize factors by strain
classes <- sapply(so_mouse@meta.data, class)
classes_fac_idx <- which(classes == "factor")
mouse_factors <- lapply(so_mouse@meta.data[,classes_fac_idx], function(x) table(x, so_mouse$strain, useNA="ifany"))

#summarize numeric data by strain
classes_num_idx <- which(classes!= "factor") #numeric or integer
mouse_nums <- as.data.frame(t(aggregate_df(so_mouse@meta.data[,classes_num_idx], by = list(so_mouse@meta.data$strain), FUN = mean)))

rm(classes, classes_fac_idx, classes_num_idx)

```

#Run Seurat pipeline on the combined mouse object
```{r}
#Run Seurat pipeline on the combined mouse object

# plotsFolder <-"human_mouse_overlap/plots"
plotsFolder <- "0_combined/myeloid"
trial <-  "2022.05.04_bxsb.added_no.clust18" #"2022.03.24_hmny_bxsb.added_pjh" #"2022-03-16_noISGprolif" #"varGenes_atLeast2Strains" #regress"  #"no_regress" #"regress_nCount_mt_split"
so_mouse@project.name <- trial
# trial <- "regress_nCount_mt_split_harm_tech" 

so_mouse <- NormalizeData(so_mouse) #
# so_mouse <- FindVariableFeatures(so_mouse) 
# 2022-01-20 use variable features calculated below (union of variable features of each strain
#separately minus the var features that are for only one of the four strains)
# VariableFeatures(so_mouse) <- mouse_varGenes_atLeast2Strains

#2022-02-01 use variable features calc. below by taking top 2000 genes
#by avg rank of high var genes for each strain
VariableFeatures(so_mouse) <- mouse_varGenes_top2k_byRank

so_mouse <- ScaleData(so_mouse, vars.to.regress = NULL)  #c("percent.mt", "nCount_RNA"), "nFeature_RNA", , split.by = "strain"
nPCs <- 60
so_mouse <- RunPCA(so_mouse, npcs = nPCs)

pdf(file.path(plotsFolder, trial, paste0("PCA_", trial, ".pdf")))
PCAPlot(so_mouse, dims=c(1,2))
FeatureScatter(so_mouse, "percent.mt", "PC_1", pt.size = 0.5)
dev.off()

plotDefault_samplesDF <- so_mouse@meta.data
plotDefault_PCA <- Embeddings(so_mouse,reduction = "pca")
colNames_all <- colnames(plotDefault_samplesDF)
colNums_numeric <- which(sapply(plotDefault_samplesDF, class) %in% c("numeric","integer"))
colNames_numeric <- colNames_all[colNums_numeric]
colNums_factor <- which(sapply(plotDefault_samplesDF, function(x) class(x) == "factor" & nlevels(x)>1))
colNames_factor <- colNames_all[colNums_factor]
colNames_lm <- union(colNames_factor, colNames_numeric)
# colNames_lm <- setdiff(colNames_lm, c("well","collabParticipantID", "cellTypeShort", "cellTypeLong",
#                                       "controlType", "quality",
#                                        "star_gUnmapped","star_rUnmapped"))

nCols_lm <- length(colNames_lm)
lmDimNames <- list(colNames_lm,paste0("PC",1:nPCs))
lmPC_f <- matrix(0, nrow=nCols_lm, ncol = nPCs, dimnames = lmDimNames)
lmPC_Rsq <- lmPC_p <- lmPC_f
pc_x <- plotDefault_PCA

for(pc in 1:nPCs){
  lms <- lapply(colNames_lm, function(x) lm(pc_x[,pc] ~ plotDefault_samplesDF[,x])) # -1
  lms_summary <- lapply(lms, summary)
  lmPC_Rsq[,pc] <- sapply(lms_summary, function(x) x$r.squared)
  fstat <- lapply(lms_summary, function(x) x$fstatistic)
  lmPC_f[,pc] <- sapply(fstat, function(x) x["value"])
  lmPC_df1 <- sapply(fstat, function(x) x["numdf"]) #function only of col, not PC (more elegant to calculate it once before loop, but this works)
  lmPC_df2 <- sapply(fstat, function(x) x["dendf"]) #ditto
  lmPC_p[,pc] <- pf(q = lmPC_f[,pc], df1 = lmPC_df1, df2 = lmPC_df2, lower.tail = F)
}
lmPC_Rsq <- round(lmPC_Rsq,4)
lmPC_f <- round(lmPC_f,2)
lmPC_q <- p.adjust(lmPC_p, "fdr") #makes it a vector, so we must turn it back into a matrix...
lmPC_q <- matrix(lmPC_q, nrow=nCols_lm, ncol = nPCs, dimnames = lmDimNames)
lmPC_minusLog10q <- round(-log10(lmPC_q),2) 
lmPC_minusLog10q <- apply(lmPC_minusLog10q, MARGIN = c(1,2), function(x) min(x, 300))#All values >300 --> 300
rm(pc, pc_x, lms, lms_summary, fstat)

plot(colMaxes(lmPC_minusLog10q), pch=20, xlab="PC")
lines(colMaxes(lmPC_minusLog10q))

lmPC_topVars <- as.data.frame(which(lmPC_p<0.1, arr.ind = T, useNames = T)) # cutoff
colnames(lmPC_topVars) <- c("row", "PC")
lmPC_nTopVars <- nrow(lmPC_topVars)
lmPC_topVars$var <-  colNames_lm[lmPC_topVars$row]
lmPC_topVars$f <- round(sapply(1:lmPC_nTopVars, function(i) lmPC_f[lmPC_topVars[i,]$row,lmPC_topVars[i,]$PC]),2)
lmPC_topVars$df1 <- round(sapply(1:lmPC_nTopVars, function(i) lmPC_df1[lmPC_topVars[i,]$row]),2)
lmPC_topVars$df2 <- round(sapply(1:lmPC_nTopVars, function(i) lmPC_df2[lmPC_topVars[i,]$row]),2)
rm(lmPC_df1, lmPC_df2)
lmPC_topVars$Rsq <- round(sapply(1:lmPC_nTopVars, function(i) lmPC_Rsq[lmPC_topVars[i,]$row,lmPC_topVars[i,]$PC]),2)
lmPC_topVars$p <- sapply(1:lmPC_nTopVars, function(i) lmPC_p[lmPC_topVars[i,]$row,lmPC_topVars[i,]$PC])
lmPC_topVars$q <- sapply(1:lmPC_nTopVars, function(i) lmPC_q[lmPC_topVars[i,]$row,lmPC_topVars[i,]$PC])
lmPC_topVars$minusLog10q <- round(sapply(1:lmPC_nTopVars, function(i) lmPC_minusLog10q[lmPC_topVars[i,]$row,lmPC_topVars[i,]$PC]),2)
lmPC_topVars <- lmPC_topVars[order(lmPC_topVars$f, decreasing=T),]
lmPC_topVars$row <- NULL
rownames(lmPC_topVars) <- NULL

writeDataFrameToText(rbind(lmPC_minusLog10q, round(lmPC_Rsq,2)), file.path(plotsFolder, trial, paste0("lmPC_", trial, ".txt"))) #so we can do heatmaps in excel

pdf(file.path(plotsFolder, trial, paste0("elbow_", trial, ".pdf")))
ElbowPlot(so_mouse, ndims = nPCs)
a <- Reductions(so_mouse, "pca")@stdev
plot(cumsum(a*a)/sum(a*a))
rm(a)
dev.off()

so_mouse <- JackStraw(so_mouse, dims = nPCs, num.replicate = 50, verbose = T)
so_mouse <- ScoreJackStraw(so_mouse, dims = 1:nPCs)
JackStrawPlot(so_mouse, dims = 1:nPCs)
beep()


# jack_numSignifGenesMin <- 6
# pcs_toUse <- which(jack_numSignifGenes>=jack_numSignifGenesMin) #will use for clustering and tSNE
# pcs_toUse <- which(so_mouse@reductions$pca@jackstraw$overall.p.values[,"Score"]<=0.05) #0.1
pcs_toUse <- 1:20
nPCs_toUse <- length(pcs_toUse)

so_mouse <- RunUMAP(so_mouse, reduction = 'pca', dims = pcs_toUse) 
so_mouse <- FindNeighbors(so_mouse, dims = pcs_toUse, verbose = FALSE) 

# so_mouse <- FindClusters(so_mouse, resolution = 0.2) 
# so_mouse <- FindClusters(so_mouse, resolution = 0.4) 
# so_mouse <- FindClusters(so_mouse, resolution = 0.6) 
so_mouse <- FindClusters(so_mouse, resolution = 0.8)


pdf(file.path(plotsFolder, trial, paste0("UMAP_", trial, ".pdf")))
DimPlot(so_mouse, group.by = "strain")
DimPlot(so_mouse, group.by = "technology")
DimPlot(so_mouse, group.by = "channel")
DimPlot(so_mouse, group.by = "age")
DimPlot(so_mouse, group.by = "seurat_clusters")
FeaturePlot(so_mouse,"nCount_RNA")
FeaturePlot(so_mouse,"nFeature_RNA")
FeaturePlot(so_mouse,"percent.mt")
dev.off()

markers <- FindAllMarkers(so_mouse, min.pct = 0.2,logfc.threshold = 0.5, min.diff.pct = 0.1) #, 
markers <- markers[markers$p_val_adj<0.1,]
writeDataFrameToText(markers, file.path("human_mouse_overlap/plots", trial, paste0("markers_", trial, ".txt")))
vars_rename("^markers$", paste0("mouse_markers_", trial))
# Idents(so_mouse) <- so_mouse$strain
beep()

saveRDS(so_mouse, paste0("0_combined/myeloid/so_mouse_myeloid_", trial, ".rds"))

```

```{r}

popNamesFile <- file.path(rnaseqFolder,"references/human/gene_popularNames.txt") #file that links popular and HUGO gene names
tpm_floor <- 0
plotDefault_factorName <- "strain"
plotDefault_colorByName <- "strain" #"age" #"patient"
plotDefault_feature_xx <- NULL #"plate" #batch" #
plotDefault_labelsName <- "well"
plotDefault_cex <- 0.5
plotDefault_pch <- "strain"
plotDefault_useLabels <- FALSE
plotDefault_showLegend <- TRUE
plotDefault_orderName <- "random"

plotDefault_sampleNames <- colnames(so_mouse)
plotDefault_titlePrefix <- "" #paste(CELLS_USE, "cells")
plotDefault_samplesDF <- droplevels(so_mouse@meta.data[plotDefault_sampleNames,])
plotDefault_exprDF <- so_mouse@assays$RNA@data
plotDefault_genesDF <- sc_createGenesDF(plotDefault_exprDF, tpm_floor, popNamesFile)


```

#Harmonize
```{r}

# trial <- "no_regress_harm_tech" # based on technogy (2x3' + 2x5')
# trial <- "no_regress_harm_tech_theta_5" # theta=5 instead of default 2 to encourage more diversity
# trial <- "no_regress_harm_strain"
# trial <- "no_regress_harm_strain_res0.8"

# trial <- "regress_harm_tech"

# trial <- "varGenes_atLeast2Strains_harm_strain"
# trial <- "varGenes_top2k_byRank_harm_strain"
# trial <- "2022-03-16_noISGprolif_harm_strain"
# trial <- "2022.03.24_bxsb.added_pjh_harm_strain"
trial <- "2022.05.04_bxsb.added_no.clust18"

so_mouse <- RunHarmony(so_mouse, "strain", theta = 2, plot_convergence = TRUE)

pdf(file.path(plotsFolder, trial, paste0("harm_", trial, ".pdf")))

DimPlot(so_mouse, reduction = "pca",  group.by = c('strain'))
DimPlot(so_mouse, reduction = 'harmony', group.by = c('strain'))
DimPlot(so_mouse, reduction = 'pca')
DimPlot(so_mouse, reduction = 'harmony')

ElbowPlot(so_mouse, reduction = "harmony", ndims = nPCs)

a <- Reductions(so_mouse, "harmony")@stdev
plot(cumsum(a*a)/sum(a*a))

dev.off()

#reduction	DimReduc to use. ONLY PCA CURRENTLY SUPPORTED.
# so_mouse <- JackStraw(so_mouse, reduction = "harmony", dims = nPCs, num.replicate = 50, verbose = T)
# so_mouse <- ScoreJackStraw(so_mouse, reduction = "harmony", dims = 1:nPCs)
# JackStrawPlot(so_mouse, reduction = "harmony", dims = 1:nPCs)
# beep()

so_mouse <- RunUMAP(so_mouse, reduction = "harmony", dims = 1:30) #50

so_mouse <- FindNeighbors(so_mouse, reduction = "harmony", dims = 1:30) #30
so_mouse <- FindClusters(so_mouse, resolution = 1.4) 

writeClipboard(table(so_mouse$ClusterIdents_02, so_mouse$RNA_snn_res.1.4, useNA = "ifany"))

Idents(so_mouse) <- so_mouse$RNA_snn_res.1.4
markers <- FindAllMarkers(so_mouse, min.pct = 0.2,logfc.threshold = 0.5, min.diff.pct = 0.1) #, 
markers <- sc_seurat_deg_clean(markers)

writeDataFrameToText(markers, file.path(plotsFolder, trial, paste0("markers_", trial, ".txt")))
vars_rename("^markers$", paste0("mouse_markers_", trial, "_res.1.4"))
beep()

Idents(so_mouse) <- so_mouse$strain

pdf(file.path(plotsFolder, trial, paste0("UMAP_", trial, ".pdf")))
colNames <- c("RNA_snn_res.0.8", "RNA_snn_res.1.0", "RNA_snn_res.1.4", "ClusterIdents_02", "strain", "technology", "channel", "age")
for(v in colNames) {
  print(DimPlot(so_mouse, group.by = v, label = T)  + labs(title = paste0(trial, "\n", v))) #print labels just for seurat_clusters
}
for(v in c("nCount_RNA", "nFeature_RNA", "percent.mt", "score.mt")) {
  print(FeaturePlot(so_mouse, features = v)  + labs(title = paste0(trial, "\n", v)))
}
rm(v)
dev.off()

saveRDS(so_mouse, file.path("0_combined/myeloid", trial, paste0("so_mouse_myeloid_", trial, ".rds")))

```


#For each trial, calc mixing between clusters and strains
#Also calc number of up and down DEG for each cluster
```{r}
setwd(rootDir)
so_names <- vars_listGlobal("so_mouse_")

#cluster strain mixing
cluster_strain_counts <- lapply(so_names, function(x) {
  so <- getVal(x)
  tableDF(so$seurat_clusters, so$strain)
})
names(cluster_strain_counts) <- so_names

cluster_strain_rates <- lapply(so_names, function(x) {
  so <- getVal(x)
  tableRates(so$seurat_clusters, so$strain, MARGIN = 2)
})
names(cluster_strain_rates) <- so_names

lapply(cluster_strain_rates, function(x) writeDataFrameToText(x, "human_mouse_overlap/plots/cluster_strain_rates.txt", append = T))

# number of up and down DEGs per cluster

cluster_get_deg_counts <- function(so_name) {
  so <- getVal(so_name)
  markers <- getVal(gsub("so_mouse_myeloid", "markers", so_name))
  markers <- markers[markers$p_val_adj < 0.05, ]
  if(nrow(markers)>0){
    deg_counts <- tableDF(markers$cluster, markers$avg_log2FC>0) #ok to use table even if there are clusters with no degs b/c seurat_clusters is a factor
    colnames(deg_counts) <- c("up", "down")
  } else{
    clusters <- levels(so$seurat_clusters)
    zeros <- rep(0, length(clusters))
    deg_counts <- data.frame(up=zeros, down=zeros, row.names = clusters)
  }
  deg_counts
}

cluster_deg_counts <- lapply(so_names, cluster_get_deg_counts)
names(cluster_deg_counts) <- so_names

lapply(cluster_deg_counts, function(x) writeDataFrameToText(x, "human_mouse_overlap/plots/cluster_deg_counts.txt", append = T))

cluster_get_cell_counts <- function(so_name) {
  so <- getVal(so_name)
  
  tableDF(so$seurat_clusters, colNames = "cells")
}

cluster_cell_counts <- lapply(so_names, cluster_get_cell_counts)
names(cluster_cell_counts) <- so_names

lapply(cluster_cell_counts, function(x) writeDataFrameToText(x, "human_mouse_overlap/plots/cluster_cell_counts.txt", append = T))

rm(so_names)
setwd(rootDir)
getwd()
```

#After integrating into one s.o. and harmonizing by strain and clustering,
#and combining some numbered clusters, we found that two clusters were
#odd. Once cDC2b (=14) had high mt, and the other non_classsical_1b (=5) had
#only 5 signif DEG, so we will remove those clusters and re do the pipline
```{r}
so_mouse <- so_mouse_myeloid_no_regress_harm_strain_0.8
saveRDS(so_mouse, "0_combined/myeloid/so_mouse_myeloid_no_regress_harm_strain_res0.8_RENAMED.rds")

so_mouse <- subset(so_mouse, subset = ClusterIdents %nin% c("cDC2b", "non_classical_1b"))


```


```{r}
no_regress_harm_strain_vs_yaa_counts <- clust_commonGenes_count_matrix(markers_no_regress_harm_strain, markers_yaa, h2m = F)
no_regress_harm_strain_vs_nzbw_counts <- clust_commonGenes_count_matrix(markers_no_regress_harm_strain, markers_nzbw, h2m = F)
no_regress_harm_strain_vs_mrl_counts <- clust_commonGenes_count_matrix(markers_no_regress_harm_strain, markers_mrl, h2m = F)
no_regress_harm_strain_vs_bxsb_counts <- clust_commonGenes_count_matrix(markers_no_regress_harm_strain, markers_bxsb, h2m = F)
```



```{r}
#Get significant genes that are common to multiple mouse strains and human

genes_conserved <- data.frame()

clust_conserved_genes <- function(human_clust, mouse_clust, h_vs_m_df = amp1_vs_mouse_compare_df){
  df <- h_vs_m_df[h_vs_m_df$part=="common",] #get common genes only
  df <- df[df$human_clust==human_clust,] #for given human cluster only
  # df <- droplevels(df[df$mouse_clust==mouse_clust,]) #for given mouse cluster only (different strains share cluster names)
  df <- droplevels(df[grepl(mouse_clust, df$mouse_clust),]) #for given mouse cluster only (different strains share cluster names, but can use regex to include, e.g. res_mac, res_mac_1, res_mac_2)
  
  strains <- paste0(levels(df$mouse_data), collapse = ",") #string of list of mouse strains with given cluster
  tab <- tableDF(df$gene, df$mouse_data)
  genes <- apply(tab, MARGIN = 1, function(x) all(x)==1) #TRUE for each row, i.e. gene that's in the cluster for all strains
  genes <- names(genes)[genes]
  
  genes_conserved <- data.frame(human="amp_myeloid", human_clust=human_clust, mouse=strains, mouse_clust=mouse_clust, gene=genes)
  
  genes_conserved
}

genes_conserved <- rbind(genes_conserved, clust_conserved_genes("CM0-Inflam", "non_classical_1"))
genes_conserved <- rbind(genes_conserved, clust_conserved_genes("CM0-Inflam", "non_classical_2"))
genes_conserved <- rbind(genes_conserved, clust_conserved_genes("CM3-DC", "cDC1"))
genes_conserved <- rbind(genes_conserved, clust_conserved_genes("CM3-DC", "cDC2"))

#for res_macs, want to combine res_mac_1&2 from two of the strains
amp1_vs_mouse_compare_merge_resMac_df <- amp1_vs_mouse_compare_df
amp1_vs_mouse_compare_merge_resMac_df$mouse_clust <- gsub("res_mac_.", "res_mac", amp1_vs_mouse_compare_merge_resMac_df$mouse_clust)
amp1_vs_mouse_compare_merge_resMac_df$mouse_clust <- factor(amp1_vs_mouse_compare_merge_resMac_df$mouse_clust, levels = sort(unique(amp1_vs_mouse_compare_merge_resMac_df$mouse_clust)))
amp1_vs_mouse_compare_merge_resMac_df <- unique(amp1_vs_mouse_compare_merge_resMac_df) #remove duplicates from genes that were in both res_mac_1 & 2

genes_conserved <- rbind(genes_conserved, clust_conserved_genes("CM4-Rep_Mac", "res_mac", h_vs_m_df = amp1_vs_mouse_compare_merge_resMac_df))



```

#Compare human and mouse clusters by correlating log normalized expression of
#highly variable genes, averaged across cells in each cluster
```{r}
#Compare human and mouse clusters by correlating log normalized expression of
#highly variable genes, averaged across cells in each cluster

mouse_genes_all_yaa <- rownames(so_yaa)
mouse_genes_all_nzbw <- rownames(so_nzbw)
mouse_genes_all_mrl <- rownames(so_mrl)
mouse_genes_all_bxsb<- rownames(so_bxsb)

#Convert human gene names to mouse names for human variable features
var_genes_human <- VariableFeatures(so_amp1) 
var_genes_human_h2m <- human2mouse(VariableFeatures(so_amp1))

var_genes_expr <- so_amp1@assays$RNA@data[var_genes_human, ]

#To be continued...
```

#To find genes of interest between 2 or more clusters, take intersection of markers between those clusters, rank those genes for each cluster (*) and add the rankings. If a gene is ranked first in each cluster, the sum would be minimal.

#*How to rank? Try by pval_adj, logfoldchange, and maybe pct1-pct2. See how those different methods compare
```{r}
# Just start with two clusters at a time for now
clust_rankCommonGenes <- function(clust1Name, clust2Name, clust1Markers = markers_amp1Myeloid, clust2Markers, dataName_1 = "human", dataName_2 = "mouse", h2m = TRUE, padj_cutoff = 0.05){
  clust1Markers <- clust1Markers[clust1Markers$clustName==clust1Name, ] #reduce to this cluster
  clust2Markers <- clust2Markers[clust2Markers$clustName==clust2Name, ] #reduce to this cluster
  clust1Markers$X <- NULL
  clust2Markers$X <- NULL
  clust1Markers$avg_log2FC <- round(clust1Markers$avg_log2FC,4)
  clust2Markers$avg_log2FC <- round(clust2Markers$avg_log2FC,4)
  
  
  if(!is.na(padj_cutoff)){
    clust1Markers <- clust1Markers[clust1Markers$p_val_adj < padj_cutoff,]
    clust2Markers <- clust2Markers[clust2Markers$p_val_adj < padj_cutoff,]
  }
  
  clust1Genes <- clust1Markers$gene
  # clust1Markers$gene <- NULL
  if(h2m) {
    rownames(clust1Markers) <- clust1Genes
    clust1_h2m <- human2mouse(clust1Genes)
    clust1_h2m <- clust1_h2m[!duplicated(clust1_h2m$mouseGene),] #If there are multiple human genes mapping to same mouse gene, we reduce to one
    clust1Markers <- clust1Markers[clust1_h2m$humanGene, ]
    clust1Genes <- clust1_h2m$mouseGene
  }
  
  clust2Genes <- clust2Markers$gene
  # clust2Markers$gene <- NULL
  
  #make the genes the row names. We couldn't do it before b/c gene names are not unique
  #in the marker lists, i.e. same gene can appear in more than one cluster
  rownames(clust1Markers) <- clust1Genes
  rownames(clust2Markers) <- clust2Genes
  
  genes_common <- sort(intersect(clust1Genes,clust2Genes)) #sort so we can merge info from both marker lists
  
  if(length(genes_common)==0) clustMarkers_common <- data.frame()
  else {
    clust1Markers_common <- clust1Markers[genes_common,]
    clust1Markers_common$rank_avg_log2FC <- rank(-clust1Markers_common$avg_log2FC) #minus so biggest log2FC will have lowest rank
    clust1Markers_common$rank_p_val_adj <- rank(clust1Markers_common$p_val_adj)
    colnames(clust1Markers_common) <- paste0(colnames(clust1Markers_common), "_1")
    
    clust2Markers_common <- clust2Markers[genes_common,]
    clust2Markers_common$rank_avg_log2FC <- rank(-clust2Markers_common$avg_log2FC)#minus so biggest log2FC will have lowest rank
    clust2Markers_common$rank_p_val_adj <- rank(clust2Markers_common$p_val_adj)
    colnames(clust2Markers_common) <- paste0(colnames(clust2Markers_common), "_2")
    
    clustMarkers_common <- cbind(clust1Markers_common, clust2Markers_common)
    
    clustMarkers_common_colNames <- colnames(clustMarkers_common)
    clustMarkers_common$avg_log2FC_tot_rank <- rowSums(clustMarkers_common[,grepl("rank_avg_log2FC", clustMarkers_common_colNames)])
    clustMarkers_common$p_val_adj_tot_rank <- rowSums(clustMarkers_common[,grepl("rank_p_val_adj", clustMarkers_common_colNames)])
    
    clustMarkers_common$dataName_1 <- dataName_1
    clustMarkers_common$dataName_2 <- dataName_2
    
    rownames(clustMarkers_common) <- NULL#remove rownames
    
    colMoves <- "dataName_1 first; clustName_1 after dataName_1; gene_1 after clustName_1; p_val_1 before p_val_adj_1; rank_avg_log2FC_1 after avg_log2FC_1"
    colMoves <- paste0(colMoves, "; dataName_2 after rank_p_val_adj_1; clustName_2 after dataName_2; gene_2 after clustName_2; p_val_2 before p_val_adj_2; rank_avg_log2FC_2 after avg_log2FC_2")
    clustMarkers_common <- df_move_columns(clustMarkers_common, colMoves)
    if("clustNum_1" %in% colnames(clustMarkers_common)){
      clustMarkers_common <- df_move_columns(clustMarkers_common, "clustNum_1 after clustName_1")
      
    }
  }
  
  clustMarkers_common
}

#create a df with ranked genes for all pairs of clusters from two sets of markers
clust_rankCommonGenes_all <- function(clust1Markers, clust2Markers, dataName_1, dataName_2, h2m = TRUE, padj_cutoff = 0.05){
  
  clust1Names <- sort(unique(clust1Markers$clustName))
  clust2Names <- sort(unique(clust2Markers$clustName))
  
  #Do the pval filtering up front so we don't have to do it for each combination
  if(!is.na(padj_cutoff)){
    clust1Markers <- clust1Markers[clust1Markers$p_val_adj < padj_cutoff,]
    clust2Markers <- clust2Markers[clust2Markers$p_val_adj < padj_cutoff,]
  }
  
  df_all <- data.frame()
  
  for(clust1Name in clust1Names){
    for(clust2Name in clust2Names){
      df_one <- clust_rankCommonGenes(clust1Name = clust1Name, clust2Name = clust2Name, clust1Markers =  clust1Markers, clust2Markers = clust2Markers, dataName_1 = dataName_1, dataName_2 = dataName_2, h2m = h2m, padj_cutoff = NA)
      df_all <- rbind(df_all, df_one)  
    }
  }
  
  df_all$dataName_1 <- as.factor(df_all$dataName_1)
  df_all$clustName_1 <- as.factor(df_all$clustName_1)
  df_all$dataName_2 <- as.factor(df_all$dataName_2)
  df_all$clustName_2 <- as.factor(df_all$clustName_2)
  
  df_all
}
```

```{r scratch2}

clust1Name <- "19" #"CM0-Inflam"
clust2Name <- "cDC1_yaa"
clust1Markers <- markers_amp2Myeloid #markers_amp1Myeloid
clust2Markers <- markers_yaa
dataName_1 <- "amp2" #"amp1"
dataName_2 <- "mouse"
h2m <- TRUE

a <- clust_rankCommonGenes(clust1Name, clust2Name, clust1Markers, clust2Markers, dataName_1, dataName_2, h2m = h2m)

plot(a$avg_log2FC_tot_rank, a$p_val_adj_tot_rank, type = "n",
     main = paste(dataName_1, clust1Name, "vs.", dataName_2, clust2Name),
     xlab = "Total rank of avg_log2FC", ylab = "Total rank of p_val_adj")
text(a$avg_log2FC_tot_rank, a$p_val_adj_tot_rank, rownames(a), cex = 1)

cor(a$avg_log2FC_tot_rank, a$p_val_adj_tot_rank)

plot(a$rank_p_val_adj_1, a$rank_p_val_adj_2) #), type = "n")
text(a$rank_p_val_adj_amp1, a$rank_p_val_adj_yaa, rownames(a), cex = 1)

plot(a$rank_avg_log2FC_amp1, a$rank_avg_log2FC_yaa, type = "n")
text(a$rank_avg_log2FC_amp1, a$rank_avg_log2FC_yaa, rownames(a), cex = 1)

amp1_vs_yaa_rankCommonGenes_df <- clust_rankCommonGenes_all(markers_amp1Myeloid, markers_yaa, dataName_1 = "amp1", dataName_2 = "yaa")

amp1_vs_nzbw_rankCommonGenes_df <- clust_rankCommonGenes_all(markers_amp1Myeloid, markers_nzbw, dataName_1 = "amp1", dataName_2 = "nzbw")

amp1_vs_mrl_rankCommonGenes_df <- clust_rankCommonGenes_all(markers_amp1Myeloid, markers_mrl, dataName_1 = "amp1", dataName_2 = "mrl")

amp1_vs_bxsb_rankCommonGenes_df <- clust_rankCommonGenes_all(markers_amp1Myeloid, markers_bxsb, dataName_1 = "amp1", dataName_2 = "bxsb")

amp1_vs_mouse_rankCommonGenes_df <- rbind(amp1_vs_yaa_rankCommonGenes_df, amp1_vs_nzbw_rankCommonGenes_df, amp1_vs_mrl_rankCommonGenes_df, amp1_vs_bxsb_rankCommonGenes_df)

rm(amp1_vs_yaa_rankCommonGenes_df, amp1_vs_nzbw_rankCommonGenes_df, amp1_vs_mrl_rankCommonGenes_df, amp1_vs_bxsb_rankCommonGenes_df)

#take off the redundant strain suffix from cluster names
amp1_vs_mouse_rankCommonGenes_df$clustName_2 <- as.factor(gsub("(.+)_.+$", "\\1", amp1_vs_mouse_rankCommonGenes_df$clustName_2))

# -----
amp2_vs_yaa_rankCommonGenes_df <- clust_rankCommonGenes_all(markers_amp2Myeloid, markers_yaa, dataName_1 = "amp2", dataName_2 = "yaa")

amp2_vs_nzbw_rankCommonGenes_df <- clust_rankCommonGenes_all(markers_amp2Myeloid, markers_nzbw, dataName_1 = "amp2", dataName_2 = "nzbw")

amp2_vs_mrl_rankCommonGenes_df <- clust_rankCommonGenes_all(markers_amp2Myeloid, markers_mrl, dataName_1 = "amp2", dataName_2 = "mrl")

amp2_vs_bxsb_rankCommonGenes_df <- clust_rankCommonGenes_all(markers_amp2Myeloid, markers_bxsb, dataName_1 = "amp2", dataName_2 = "bxsb")

amp2_vs_mouse_rankCommonGenes_df <- rbind(amp2_vs_yaa_rankCommonGenes_df, amp2_vs_nzbw_rankCommonGenes_df, amp2_vs_mrl_rankCommonGenes_df, amp2_vs_bxsb_rankCommonGenes_df)

rm(amp2_vs_yaa_rankCommonGenes_df, amp2_vs_nzbw_rankCommonGenes_df, amp2_vs_mrl_rankCommonGenes_df, amp2_vs_bxsb_rankCommonGenes_df)

#take off the redundant strain suffix from cluster names
amp2_vs_mouse_rankCommonGenes_df$clustName_2 <- as.factor(gsub("(.+)_.+$", "\\1", amp2_vs_mouse_rankCommonGenes_df$clustName_2))
```

#Assign AMP1-based clusters to AMP2 cells based on scores based on top markers
```{r}
#AMP1 cluster scores are already defined in AMP2 (based on average z-score of top 10 markers for each amp 1 cluster)
amp2_metaData <- so_amp2@meta.data
amp2_colNames <- colnames(amp2_metaData)
amp2_amp1scoreNames <- amp2_colNames[grep("\\.score", amp2_colNames)] #"CM0.score" "CM1.score" "DC.score"  "RM.score"  "CM4.score"
amp1_clustNames <- gsub(".score", "", amp2_amp1scoreNames) #c("CM0", "CM1", "CM3_DC", "CM2_RM", "CM4")
amp1_clustNums <- 0:4
names(amp1_clustNums) <- amp1_clustNames
names(amp1_clustNames) <- amp1_clustNums

amp2_amp1scoreData <- as.matrix(amp2_metaData[,amp2_amp1scoreNames])

#Assign amp1 cluster to all cells
amp2_metaData$amp1_maxScore <- rowMaxes(amp2_amp1scoreData)
amp2_metaData$amp1_cluster <- apply(amp2_amp1scoreData, MARGIN = 1, FUN = function(x) amp1_clustNames[which.max(x)])
amp2_metaData$amp1_cluster <- factor(amp2_metaData$amp1_cluster, levels = amp1_clustNames)
so_amp2@meta.data <- amp2_metaData

pdf(file.path(amp2_folder,"amp2_amp1Clusts_maxScores.pdf"))
FeaturePlot(so_amp2, features = "amp1_maxScore")
FeaturePlot(so_amp2, features = "amp1_maxScore") + facet_wrap(so_amp2$amp1_cluster, nrow = 2)
dev.off()

pdf(file.path(amp2_folder,"amp2_amp1Clusts_noMinScore.pdf"))
DimPlot(so_amp2, group.by = "amp1_cluster", label = T)
DimPlot(so_amp2, group.by = "amp1_cluster", split.by = "amp1_cluster", ncol = 2)
dev.off()

#Now assign X to any cell whose max score is < various thresholds
for(minScore in seq(0, 1, 0.2)){
  colName <- paste0("amp1_cluster_min", sprintf("%.1f", minScore))
  amp2_metaData[,colName] <- as.character(amp2_metaData$amp1_cluster) 
  amp2_metaData[amp2_metaData$amp1_maxScore<minScore, colName] <- "X"
  amp2_metaData[,colName] <- factor(amp2_metaData[,colName], levels = c(amp1_clustNames, "X"))
  so_amp2@meta.data <- amp2_metaData
  
  pdf(file.path(amp2_folder,paste0("amp2_amp1Clusts_minScore", sprintf("%.1f", minScore), ".pdf")))
  print(DimPlot(so_amp2, group.by = colName, label = T, pt.size = 0.1))
  print(DimPlot(so_amp2, group.by = colName, pt.size = 0.1, split.by = colName, ncol = 2))
  print(FeaturePlot(so_amp2, features = "amp1_maxScore") + facet_wrap(amp2_metaData[,colName], nrow = 3) + labs(title = paste("amp1_maxScore by", colName)))
  
  dev.off()
  
  rm(minScore, colName)
}

amp2_amp1ClusterRates <- data.frame()
for(minScore in seq(0, 1, 0.2)){
  colName <- paste0("amp1_cluster_min", sprintf("%.1f", minScore))
  amp2_amp1ClusterRates <- rbind(amp2_amp1ClusterRates, tableRates(amp2_metaData[,colName], digits = 4))
  rm(minScore, colName)
}
colnames(amp2_amp1ClusterRates) <- c(amp1_clustNames, "X")
rownames(amp2_amp1ClusterRates) <- paste0("min", sprintf("%.1f", seq(0, 1, 0.2)))

saveRDS(so_amp2, file.path(amp2_folder, "seurat_objects/amp2_myeloid_LN.only_noControl_noRepeat_PHASE1.SCORES.AND.CLUSTS.ADDED.TO.METADATA.rds"))
```

#Assign AMP1-based clusters to AMP2 cells this time based on scores based on correlation of variable genes

```{r}
#Calc average expression of variable genes across cells in each cluster in AMP1 set

#looks like variable features were calculated before subsetting out the
#myeloid cells. They include B & T cell markers
amp1_varGenes_old <- VariableFeatures(so_amp1)
amp1_scaledData_old <- so_amp1@assays$RNA@scale.data

amp2_varGenes_old <- VariableFeatures(so_amp2)
amp2_scaledData_old <- so_amp2@assays$RNA@scale.data

#so recalculate var genes and scaled data
so_amp1 <- FindVariableFeatures(so_amp1)
amp1_varGenes <- VariableFeatures(so_amp1)
so_amp1 <- ScaleData(so_amp1)
amp1_scaledData <- so_amp1@assays$RNA@scale.data

so_amp2 <- FindVariableFeatures(so_amp2)
amp2_varGenes <- VariableFeatures(so_amp2)
so_amp2 <- ScaleData(so_amp2)
amp2_scaledData <- so_amp2@assays$RNA@scale.data

# clustNums_amp1 <- c(0,1,2,3,4)
# clustNames_amp1 <- c("CM0-Inflam", "CM1-Phago", "CM3-DC", "CM2-Res_Mac", "CM4-Rep_Mac")
# names(clustNums_amp1) <- clustNames_amp1
# clustNames_amp1 <- sort(clustNames_amp1)
# clustNums_amp1 <- clustNums_amp1[clustNames_amp1]

#get variable genes that are common to amp1 and amp2
amp21_varGenes <- sort(intersect(amp1_varGenes, amp2_varGenes)) #(484 of 2000 each)

#noralized data, common variable genes
amp1_norm_21_clust_sigs <- t(aggregate_df(t(so_amp1@assays$RNA@data[amp21_varGenes, ]), by=list(so_amp1$seurat_clusters), FUN=mean))
amp2_norm_21_clust_sigs <- t(aggregate_df(t(so_amp2@assays$RNA@data[amp21_varGenes, ]), by=list(so_amp2$seurat_clusters), FUN=mean))

amp1_norm_21_cor_pearson <- round(cor(amp1_norm_21_clust_sigs),4)
amp1_norm_21_cor_spearman <- round(cor(amp1_norm_21_clust_sigs, method = "spearman"),4)
amp2_norm_21_cor_pearson <- round(cor(amp2_norm_21_clust_sigs),4)
amp2_norm_21_cor_spearman <- round(cor(amp2_norm_21_clust_sigs, method = "spearman"),4)
amp21_norm_21_cor_pearson <- round(cor(amp2_norm_21_clust_sigs, amp1_norm_21_clust_sigs),4) 
amp21_norm_21_cor_spearman <- round(cor(amp2_norm_21_clust_sigs, amp1_norm_21_clust_sigs, method = "spearman"),4)

writeClipboard(amp1_norm_21_cor_pearson)
writeClipboard(amp1_norm_21_cor_spearman)
writeClipboard(amp2_norm_21_cor_pearson)
writeClipboard(amp2_norm_21_cor_spearman)
writeClipboard(amp21_norm_21_cor_pearson)
writeClipboard(amp21_norm_21_cor_spearman)

plot(amp1_norm_21_clust_sigs[,1], amp1_norm_21_clust_sigs[,2], pch=20, cex=0.2)
abline(0.15897,0.87844)

#scaled data, common variable genes
amp1_scaled_21_clust_sigs <- t(aggregate_df(t(so_amp1@assays$RNA@scale.data[amp21_varGenes, ]), by=list(so_amp1$seurat_clusters), FUN=mean))
amp2_scaled_21_clust_sigs <- t(aggregate_df(t(so_amp2@assays$RNA@scale.data[amp21_varGenes, ]), by=list(so_amp2$seurat_clusters), FUN=mean))

amp1_scaled_21_cor_pearson <- round(cor(amp1_scaled_21_clust_sigs),4)
amp1_scaled_21_cor_spearman <- round(cor(amp1_scaled_21_clust_sigs, method = "spearman"),4)
amp2_scaled_21_cor_pearson <- round(cor(amp2_scaled_21_clust_sigs),4)
amp2_scaled_21_cor_spearman <- round(cor(amp2_scaled_21_clust_sigs, method = "spearman"),4)
amp21_scaled_21_cor_pearson <- round(cor(amp2_scaled_21_clust_sigs, amp1_scaled_21_clust_sigs),4) 
amp21_scaled_21_cor_spearman <- round(cor(amp2_scaled_21_clust_sigs, amp1_scaled_21_clust_sigs, method = "spearman"),4)

writeClipboard(amp1_scaled_21_cor_pearson)
writeClipboard(amp1_scaled_21_cor_spearman)
writeClipboard(amp2_scaled_21_cor_pearson)
writeClipboard(amp2_scaled_21_cor_spearman)
writeClipboard(amp21_scaled_21_cor_pearson)
writeClipboard(amp21_scaled_21_cor_spearman)

plot(amp1_scaled_21_clust_sigs[,3], amp1_scaled_21_clust_sigs[,4], pch=20, cex=0.2)
abline()


#----------------------
#We'll use amp1_scaled_21_clust_sigs
#First calculate corr scores on AMP1 itself to make sure great majority of cells are most highly
#correlated with their own cluster
amp1_metaData <- so_amp1@meta.data
amp1_metaData$seurat_clusters <- factor(amp1_metaData$seurat_clusters, levels = 0:4) #for some reason there's a #5 with no cells, so get rid of that level

amp1_scores_scaled_pearson <- cor(so_amp1@assays$RNA@scale.data[amp21_varGenes,], amp1_scaled_21_clust_sigs)
colnames(amp1_scores_scaled_pearson) <- paste0("score_sp_", amp1_clustNames) #sp = scaled, pearson

amp1_metaData <- cbind(amp1_metaData, amp1_scores_scaled_pearson)
amp1_metaData$score_sp_max <- rowMaxes(amp1_scores_scaled_pearson)
amp1_metaData$clust_sp <- apply(amp1_scores_scaled_pearson, MARGIN = 1, FUN = function(x) amp1_clustNames[which.max(x)])
amp1_metaData$clust_sp <- factor(amp1_metaData$clust_sp, levels = amp1_clustNames)

table(amp1_metaData$seurat_clusters, amp1_metaData$clust_sp)
sum(diag(table(amp1_metaData$seurat_clusters, amp1_metaData$clust_sp)))/amp1_nCells #percent of cells that agree


#repeat with spearman instead of pearson
amp1_scores_scaled_spearman <- cor(so_amp1@assays$RNA@scale.data[amp21_varGenes,], amp1_scaled_21_clust_sigs, method = "spearman") 
colnames(amp1_scores_scaled_spearman) <- paste0("score_ss_", amp1_clustNames) #ss = scaled, spearman

amp1_metaData <- cbind(amp1_metaData, amp1_scores_scaled_spearman)
amp1_metaData$score_ss_max <- rowMaxes(amp1_scores_scaled_spearman)
amp1_metaData$clust_ss <- apply(amp1_scores_scaled_spearman, MARGIN = 1, FUN = function(x) amp1_clustNames[which.max(x)])
amp1_metaData$clust_ss <- factor(amp1_metaData$clust_ss, levels = amp1_clustNames)

table(amp1_metaData$seurat_clusters, amp1_metaData$clust_ss) 
sum(diag(table(amp1_metaData$seurat_clusters, amp1_metaData$clust_ss)))/amp1_nCells #percent of cells that agree

table(amp1_metaData$clust_sp, amp1_metaData$clust_ss) #compare pearson and spearman-defined clusters
sum(diag(table(amp1_metaData$clust_sp, amp1_metaData$clust_ss)))/amp1_nCells #percent of cells that agree


#now let's try same thing using normalized data instead of scaled
amp1_scores_norm_pearson <- cor(as.matrix(so_amp1@assays$RNA@data[amp21_varGenes,]), amp1_norm_21_clust_sigs)
colnames(amp1_scores_norm_pearson) <- paste0("score_sp_", amp1_clustNames) #np = norm, pearson

amp1_metaData <- cbind(amp1_metaData, amp1_scores_norm_pearson)
amp1_metaData$score_np_max <- rowMaxes(amp1_scores_norm_pearson)
amp1_metaData$clust_np <- apply(amp1_scores_norm_pearson, MARGIN = 1, FUN = function(x) amp1_clustNames[which.max(x)])
amp1_metaData$clust_np <- factor(amp1_metaData$clust_np, levels = amp1_clustNames)

table(amp1_metaData$seurat_clusters, amp1_metaData$clust_np)
sum(diag(table(amp1_metaData$seurat_clusters, amp1_metaData$clust_np)))/amp1_nCells #percent of cells that agree


#repeat with spearman instead of pearson
amp1_scores_norm_spearman <- cor(as.matrix(so_amp1@assays$RNA@data[amp21_varGenes,]), amp1_norm_21_clust_sigs, method = "spearman") 
colnames(amp1_scores_norm_spearman) <- paste0("score_ns_", amp1_clustNames) #ns = norm, spearman

amp1_metaData <- cbind(amp1_metaData, amp1_scores_norm_spearman)
amp1_metaData$score_ns_max <- rowMaxes(amp1_scores_norm_spearman)
amp1_metaData$clust_ns <- apply(amp1_scores_norm_spearman, MARGIN = 1, FUN = function(x) amp1_clustNames[which.max(x)])
amp1_metaData$clust_ns <- factor(amp1_metaData$clust_ns, levels = amp1_clustNames)

table(amp1_metaData$seurat_clusters, amp1_metaData$clust_ns) 
sum(diag(table(amp1_metaData$seurat_clusters, amp1_metaData$clust_ns)))/amp1_nCells #percent of cells that agree

table(amp1_metaData$clust_sp, amp1_metaData$clust_ns) #compare pearson and spearman-defined clusters
sum(diag(table(amp1_metaData$clust_sp, amp1_metaData$clust_ns)))/amp1_nCells #percent of cells that agree
#----------
#Now finally calc amp1 corr scores on amp2 cells. We'lll start by using the sp (scaled, pearson) scores
amp2_scores_scaled_pearson <- cor(so_amp2@assays$RNA@scale.data[amp21_varGenes,], amp1_scaled_21_clust_sigs)
colnames(amp2_scores_scaled_pearson) <- paste0("score_sp_", amp1_clustNames) #sp = scaled, pearson

amp2_metaData <- cbind(amp2_metaData, amp2_scores_scaled_pearson)
amp2_metaData$score_sp_max <- rowMaxes(amp2_scores_scaled_pearson)
amp2_metaData$clust_sp <- apply(amp2_scores_scaled_pearson, MARGIN = 1, FUN = function(x) amp1_clustNames[which.max(x)])
amp2_metaData$clust_sp <- factor(amp2_metaData$clust_sp, levels = amp1_clustNames)

table(amp2_metaData$seurat_clusters, amp2_metaData$clust_sp)
table(amp2_metaData$amp1_cluster, amp2_metaData$clust_sp)

cor(amp2_metaData$amp1_maxScore, amp2_metaData$score_sp_max)
cor(amp2_metaData$amp1_maxScore, amp2_metaData$score_sp_max, method = "spearman")
plot(amp2_metaData$amp1_maxScore, amp2_metaData$score_sp_max, pch=20, cex=0.3)

so_amp2@meta.data <- amp2_metaData

pdf(file.path(amp2_folder,"amp2_amp1Clusts_cor_maxScores.pdf"))
print(FeaturePlot(so_amp2, features = "score_sp_max"))
print(FeaturePlot(so_amp2, features = "score_sp_max") + facet_wrap(so_amp2$clust_sp, nrow = 2))
dev.off()

pdf(file.path(amp2_folder,"amp2_amp1Clusts_cor_noMinScore.pdf"))
print(DimPlot(so_amp2, group.by = "clust_sp", label = T))
print(DimPlot(so_amp2, group.by = "clust_sp", split.by = "clust_sp", ncol = 2))
dev.off()

#Now assign X to any cell whose max cor score is < various thresholds
for(minScore in seq(0.1, 0.4, 0.1)){ 
  colName <- paste0("amp1_sp_min", sprintf("%.1f", minScore))
  amp2_metaData[,colName] <- as.character(amp2_metaData$clust_sp) 
  amp2_metaData[amp2_metaData$score_sp_max < minScore, colName] <- "X"
  amp2_metaData[,colName] <- factor(amp2_metaData[,colName], levels = c(amp1_clustNames, "X"))
  so_amp2@meta.data <- amp2_metaData
  
  pdf(file.path(amp2_folder,paste0("amp2_amp1Clusts_cor_minScore", sprintf("%.1f", minScore), ".pdf")))
  print(DimPlot(so_amp2, group.by = colName, label = T, pt.size = 0.1))
  print(DimPlot(so_amp2, group.by = colName, pt.size = 0.1, split.by = colName, ncol = 2))
  print(FeaturePlot(so_amp2, features = "score_sp_max") + facet_wrap(amp2_metaData[,colName], nrow = 3) + labs(title = paste("score_sp_max by", colName)))
  dev.off()
  
  rm(minScore, colName)
}

amp2_amp1_cor_ClusterRates <- data.frame()
for(minScore in seq(0.1, 0.4, 0.1)){
  colName <- paste0("amp1_sp_min", sprintf("%.1f", minScore))
  amp2_amp1_cor_ClusterRates <- rbind(amp2_amp1_cor_ClusterRates, tableRates(amp2_metaData[,colName], digits = 4))
  rm(minScore, colName)
}
colnames(amp2_amp1_cor_ClusterRates) <- c(amp1_clustNames, "X")
rownames(amp2_amp1_cor_ClusterRates) <- paste0("min", sprintf("%.1f", seq(0.1, 0.4, 0.1)))

table(amp2_metaData$amp1_cluster_min0.4, amp2_metaData$amp1_sp_min0.2)


```

#Map mouse clusters onto AMP2 cells, similar to how we mapped AMP1 clusters onto AMP2 cells abvove
```{r}
#create centroid signatures for each strain-cluster combo in the combined mouse seurat object
mouse_metaData <- so_mouse@meta.data
mouse_nCells <- ncol(so_mouse)

#try both noralized data (but just variable genes) and scaled data
#for scaled data we should probably rescale for each strain. We could
#also first recalc variable genes. Maybe do that later
mouse_varGenes <- sort(VariableFeatures(so_mouse))
mouse_strainClust_norm_sigs <- list()
mouse_strainClust_scaled_sigs <- list()
for(strain in strains){
  idx <- so_mouse$strain==strain
  mouse_strainClust_norm_sigs[[strain]] <- t(aggregate_df(t(so_mouse@assays$RNA@data[mouse_varGenes, idx]), by=list(so_mouse$ClusterIdents[idx]), FUN=mean))
  mouse_strainClust_scaled_sigs[[strain]] <- t(aggregate_df(t(so_mouse@assays$RNA@scale.data[mouse_varGenes, idx]), by=list(so_mouse$ClusterIdents[idx]), FUN=mean))
}
rm(idx)

#let's also calculate centroid signatures for the clusters without regard to strain
#normalized
mouse_norm_clust_sigs <- as.matrix(t(aggregate_df(t(so_mouse@assays$RNA@data[mouse_varGenes, ]), by=list(so_mouse$ClusterIdents), FUN=mean)))
#scaled
mouse_scale_clust_sigs <- as.matrix(t(aggregate_df(t(so_mouse@assays$RNA@scale.data[mouse_varGenes, ]), by=list(so_mouse$ClusterIdents), FUN=mean)))

#Do some sanity checks to see how things work within mouse

#Calc corr scores for every mouse cell
#first using scaled data
mouse_scores_cor_scaled_pearson <- cor(so_mouse@assays$RNA@scale.data[mouse_varGenes,], mouse_scale_clust_sigs)
colnames(mouse_scores_cor_scaled_pearson) <- paste0("score_sp_", mouse_clustIdents) #sp = scaled, pearson

mouse_metaData <- cbind(mouse_metaData, mouse_scores_cor_scaled_pearson)
mouse_metaData$score_sp_max <- rowMaxes(mouse_scores_cor_scaled_pearson)
mouse_metaData$clust_sp <- apply(mouse_scores_cor_scaled_pearson, MARGIN = 1, FUN = function(x) mouse_clustIdents[which.max(x)])
mouse_metaData$clust_sp <- factor(mouse_metaData$clust_sp, levels = mouse_clustIdents)
rm(mouse_scores_cor_scaled_pearson)

table(mouse_metaData$ClusterIdents, mouse_metaData$clust_sp)
sum(diag(table(mouse_metaData$ClusterIdents, mouse_metaData$clust_sp)))/mouse_nCells #percent of cells that agree

#now with normalized
mouse_scores_cor_norm_pearson <- cor(as.matrix(so_mouse@assays$RNA@data[mouse_varGenes,]), mouse_norm_clust_sigs)
colnames(mouse_scores_cor_norm_pearson) <- paste0("score_np_", mouse_clustIdents) #np = norm, pearson

mouse_metaData <- cbind(mouse_metaData, mouse_scores_cor_norm_pearson)
mouse_metaData$score_np_max <- rowMaxes(mouse_scores_cor_norm_pearson)
mouse_metaData$clust_np <- apply(mouse_scores_cor_norm_pearson, MARGIN = 1, FUN = function(x) mouse_clustIdents[which.max(x)])
mouse_metaData$clust_np <- factor(mouse_metaData$clust_np, levels = mouse_clustIdents)
rm(mouse_scores_cor_norm_pearson)

table(mouse_metaData$ClusterIdents, mouse_metaData$clust_np)
sum(diag(table(mouse_metaData$ClusterIdents, mouse_metaData$clust_np)))/mouse_nCells #percent of cells that agree

#Repeat with spearman correlation instead of pearson
mouse_scores_cor_scaled_spearman <- cor(so_mouse@assays$RNA@scale.data[mouse_varGenes,], mouse_scale_clust_sigs, method = "spearman")
colnames(mouse_scores_cor_scaled_spearman) <- paste0("score_sp_", mouse_clustIdents) #ss = scaled, spearman

mouse_metaData <- cbind(mouse_metaData, mouse_scores_cor_scaled_spearman)
mouse_metaData$score_ss_max <- rowMaxes(mouse_scores_cor_scaled_spearman)
mouse_metaData$clust_ss <- apply(mouse_scores_cor_scaled_spearman, MARGIN = 1, FUN = function(x) mouse_clustIdents[which.max(x)])
mouse_metaData$clust_ss <- factor(mouse_metaData$clust_ss, levels = mouse_clustIdents)
rm(mouse_scores_cor_scaled_spearman)

table(mouse_metaData$ClusterIdents, mouse_metaData$clust_ss)
sum(diag(table(mouse_metaData$ClusterIdents, mouse_metaData$clust_ss)))/mouse_nCells #percent of cells that agree

#now with normalized
mouse_scores_cor_norm_spearman <- cor(as.matrix(so_mouse@assays$RNA@data[mouse_varGenes,]), mouse_norm_clust_sigs, method = "spearman")
colnames(mouse_scores_cor_norm_spearman) <- paste0("score_ns_", mouse_clustIdents) #ns = norm, spearman

mouse_metaData <- cbind(mouse_metaData, mouse_scores_cor_norm_spearman)
mouse_metaData$score_ns_max <- rowMaxes(mouse_scores_cor_norm_spearman)
mouse_metaData$clust_ns <- apply(mouse_scores_cor_norm_spearman, MARGIN = 1, FUN = function(x) mouse_clustIdents[which.max(x)])
mouse_metaData$clust_ns <- factor(mouse_metaData$clust_ns, levels = mouse_clustIdents)
rm(mouse_scores_cor_norm_spearman)

table(mouse_metaData$ClusterIdents, mouse_metaData$clust_ns)
sum(diag(table(mouse_metaData$ClusterIdents, mouse_metaData$clust_ns)))/mouse_nCells #percent of cells that agree


#DO MOUSE_STRAINS LATER
#now calculate scores for each of the 4x13=52 signatures in all of the AMP2 cells
#use normalized data and pearson corr.
for(strain in strains){
  
}

#Convert mouse cluster signatures and amp2 expression to
#equivalent mouse/human genes. We will do it for both normalized
#and scaled signatures/expression

mouse_varGenes_m2h_map <- mouse2human(mouse_varGenes)
#concat human and mouse gene names as useful unique id
mouse_varGenes_m2h_map$hs_mm <- paste(mouse_varGenes_m2h_map$humanGene, mouse_varGenes_m2h_map$mouseGene, sep = "_")
mouse_varGenes_mapped_unique_mm <- sort(unique(mouse_varGenes_m2h_map$mouseGene))

amp2_genes_all_hs <- sort(rownames(so_amp2))

#normalized
amp2_expr_norm_all_hs <- so_amp2@assays$RNA@data[amp2_genes_all_hs,]#sort rows alphabetically
#for scaled, we need to re-scale data so we're not including just amp2 variable genes
amp2_scaled_data <- so_amp2@assays$RNA@scale.data #first save the previously calc. scaled data so we can put it back later
so_amp2 <- ScaleData(so_amp2, features = amp2_genes_all_hs)
amp2_expr_scaled_all_hs <- so_amp2@assays$RNA@scale.data[amp2_genes_all_hs,]#sort rows alphabetically
so_amp2@assays$RNA@scale.data <- amp2_scaled_data #put the original scaled data back to save space

amp2_genes_inMouse_hs <- sort(intersect(amp2_genes_all_hs, mouse_varGenes_m2h_map$humanGene))
amp2_expr_norm_inMouse_hs <- amp2_expr_norm_all_hs[amp2_genes_inMouse_hs,]
amp2_expr_scaled_inMouse_hs <- amp2_expr_scaled_all_hs[amp2_genes_inMouse_hs,]
rm(amp2_expr_scaled_all_hs) #remove this to free up space. (Scaled data is not sparse)

mouse_varGenes_m2h_map_common <- mouse_varGenes_m2h_map[mouse_varGenes_m2h_map$humanGene %in% amp2_genes_inMouse_hs, ]

mouse_varGenes_common_mm <- sort(unique(intersect(mouse_varGenes_m2h_map_common$mouseGene, mouse_varGenes_mapped_unique_mm)))
mouse_norm_clust_sigs_common_mm <- mouse_norm_clust_sigs[mouse_varGenes_common_mm,]
mouse_scale_clust_sigs_common_mm <- mouse_scale_clust_sigs[mouse_varGenes_common_mm,]
mouse_strainClust_norm_sigs_common_mm <- lapply(mouse_strainClust_norm_sigs, function(x) x[mouse_varGenes_common_mm,])
mouse_strainClust_scaled_sigs_common_mm <- lapply(mouse_strainClust_scaled_sigs, function(x) x[mouse_varGenes_common_mm,])


#final mouse sigs and amp2 expression will have a few duplicated
#rows b/c of many-to-many mouse/human mapping

#mouse
#norm
mouse_norm_clust_sigs_common_withDupes <- mouse_norm_clust_sigs_common_mm[mouse_varGenes_m2h_map_common$mouseGene,]
rownames(mouse_norm_clust_sigs_common_withDupes) <- mouse_varGenes_m2h_map_common$hs_mm
#scaled
mouse_scale_clust_sigs_common_withDupes <- mouse_scale_clust_sigs_common_mm[mouse_varGenes_m2h_map_common$mouseGene,]
rownames(mouse_scale_clust_sigs_common_withDupes) <- mouse_varGenes_m2h_map_common$hs_mm

mouse_strainClust_norm_sigs_common_withDupes <- list()
mouse_strainClust_scaled_sigs_common_withDupes <- list()
for(strain in strains){
  mouse_strainClust_norm_sigs_common_withDupes[[strain]] <- mouse_strainClust_norm_sigs_common_mm[[strain]][mouse_varGenes_m2h_map_common$mouseGene,]
  rownames(mouse_strainClust_norm_sigs_common_withDupes[[strain]]) <- mouse_varGenes_m2h_map_common$hs_mm
  mouse_strainClust_scaled_sigs_common_withDupes[[strain]] <- mouse_strainClust_scaled_sigs_common_mm[[strain]][mouse_varGenes_m2h_map_common$mouseGene,]
  rownames(mouse_strainClust_scaled_sigs_common_withDupes[[strain]]) <- mouse_varGenes_m2h_map_common$hs_mm
}

#human
#norm
amp2_expr_norm_inMouse_withDupes <- amp2_expr_norm_inMouse_hs[mouse_varGenes_m2h_map_common$humanGene,]
rownames(amp2_expr_norm_inMouse_withDupes) <- mouse_varGenes_m2h_map_common$hs_mm
#scaled
amp2_expr_scaled_inMouse_withDupes <- amp2_expr_scaled_inMouse_hs[mouse_varGenes_m2h_map_common$humanGene,]
rownames(amp2_expr_scaled_inMouse_withDupes) <- mouse_varGenes_m2h_map_common$hs_mm
rm(amp2_expr_scaled_inMouse_hs) #free up space

#now finally do the correlations
#norm
amp2_mm_clust_norm_cor_scores <- cor(as.matrix(amp2_expr_norm_inMouse_withDupes), mouse_norm_clust_sigs_common_withDupes)
amp2_mm_norm_ClustCor_names <- paste0("mm_norm_clustCor_",colnames(amp2_mm_clust_norm_cor_scores))
colnames(amp2_mm_clust_norm_cor_scores) <- amp2_mm_norm_ClustCor_names
so_amp2@meta.data <- cbind(so_amp2@meta.data, amp2_mm_clust_norm_cor_scores)

pdf(file.path(amp2_folder,"amp2_mm_norm_ClustCor.pdf"))
lower <- 0; upper <- 0.7
for(colname in amp2_mm_norm_ClustCor_names){
  print(FeaturePlot(so_amp2, features = colname) +
          scale_colour_gradientn(colours = rev(brewer.pal(n = 11, name = "RdBu")), limits = c(lower, upper), oob = scales::squish) & NoAxes())
}
dev.off()
rm(colname)

#scaled
amp2_mm_clust_scaled_cor_scores <- cor(as.matrix(amp2_expr_scaled_inMouse_withDupes), mouse_scale_clust_sigs_common_withDupes)
amp2_mm_scaled_ClustCor_names <- paste0("mm_scaled_clustCor_",colnames(amp2_mm_clust_scaled_cor_scores))
colnames(amp2_mm_clust_scaled_cor_scores) <- amp2_mm_scaled_ClustCor_names
so_amp2@meta.data <- cbind(so_amp2@meta.data, amp2_mm_clust_scaled_cor_scores)

pdf(file.path(amp2_folder,"amp2_mm_scaled_ClustCor.pdf"))
lower <- -0.2; upper <- 0.3
for(colname in amp2_mm_scaled_ClustCor_names){
  print(FeaturePlot(so_amp2, features = colname) +
          scale_colour_gradientn(colours = rev(brewer.pal(n = 11, name = "RdBu")), limits = c(lower, upper), oob = scales::squish) & NoAxes())
}
dev.off()
rm(colname)


amp2_mm_norm_strainClustCor_names <- list()
amp2_mm_scaled_strainClustCor_names <- list()
for(strain in strains){
  amp2_mm_strainClust_norm_cor_scores <- cor(as.matrix(amp2_expr_norm_inMouse_withDupes), mouse_strainClust_norm_sigs_common_withDupes[[strain]])
  amp2_mm_norm_strainClustCor_names[[strain]] <- paste0("mm_norm_strainClustCor_", strain, "_", mouse_clustIdents)
  colnames(amp2_mm_strainClust_norm_cor_scores) <- amp2_mm_norm_strainClustCor_names[[strain]]
  so_amp2@meta.data <- cbind(so_amp2@meta.data, amp2_mm_strainClust_norm_cor_scores)
  
  amp2_mm_strainClust_scaled_cor_scores <- cor(as.matrix(amp2_expr_scaled_inMouse_withDupes), mouse_strainClust_scaled_sigs_common_withDupes[[strain]])
  amp2_mm_scaled_strainClustCor_names[[strain]] <- paste0("mm_scaled_strainClustCor_", strain, "_", mouse_clustIdents)
  colnames(amp2_mm_strainClust_scaled_cor_scores) <- amp2_mm_scaled_strainClustCor_names[[strain]]
  so_amp2@meta.data <- cbind(so_amp2@meta.data, amp2_mm_strainClust_scaled_cor_scores)
  
}
rm(strain,amp2_mm_strainClust_norm_cor_scores,amp2_mm_strainClust_scaled_cor_scores)




#there is no nearest neighbor graph stored in the amp2 seurat object, so recreate it
so_amp2_pre_recalc_NN <- so_amp2
#use k.param = 21 instead of 20 b/c the algorithm counts a cell as its own neighbor
#and we will not be doing that
so_amp2 <- FindNeighbors(so_amp2, reduction = "harmony", dims = 1:30, k.param = 21) 

```


```{r}
amp2_clustNums <- levels(so_amp2$seurat_clusters)
aa_test <- lapply(amp2_clustNums, function(x) sc_seurat_nn_row_count(so_amp2, so_amp2$seurat_clusters==x))
names(aa_test) <- amp2_clustNums

#expected overlap between the chosen cells and the 20 neighbors:
aa_expected <- sapply(amp2_clustNums, function(x) sum(so_amp2$seurat_clusters==x)*20/amp2_nCells) 

cutoff <- quantile(so_amp2$mm_scaled_clustCor_res_mac, 0.99)
aa_resmac <- sc_seurat_nn_row_count(so_amp2, so_amp2$mm_scaled_clustCor_res_mac>cutoff)
aa_resmac_comp <- sc_seurat_nn_row_count(so_amp2, so_amp2$mm_scaled_clustCor_res_mac<=cutoff) #complement
sum(so_amp2$mm_scaled_clustCor_res_mac>cutoff)*20/amp2_nCells #expected neighbors for positive
sum(so_amp2$mm_scaled_clustCor_res_mac<=cutoff)*20/amp2_nCells #expected neighbors for negative
mean(aa_resmac)/(sum(so_amp2$mm_scaled_clustCor_res_mac>cutoff)*20/amp2_nCells)
mean(aa_resmac_comp)/(sum(so_amp2$mm_scaled_clustCor_res_mac<=cutoff)*20/amp2_nCells)


#Average of count of positive neighbors for cells with score greater than various cutoffs
by = 0.01
quantiles <- seq(0,1-by,by)
max_neighbors <- 20

#using correlation-based scores
amp2_nn_means_cor <- lapply(amp2_mm_scaled_ClustCor_names, function(colName) sapply(quantile(so_amp2@meta.data[,colName], quantiles), function(x) mean(sc_seurat_nn_row_count(so_amp2, so_amp2@meta.data[,colName]>x))))
names(amp2_nn_means_cor) <- mouse_clustIdents
amp2_nn_means_cor <- as.data.frame(amp2_nn_means_cor)

#using DEG-based scores
amp2_nn_means_deg <- lapply(amp2_mm_score_deg_names, function(colName) sapply(quantile(so_amp2@meta.data[,colName], quantiles), function(x) mean(sc_seurat_nn_row_count(so_amp2, so_amp2@meta.data[,colName]>x))))
names(amp2_nn_means_deg) <- mouse_clustIdents
amp2_nn_means_deg <- as.data.frame(amp2_nn_means_deg)

#corresponding expected values
amp2_nn_expected <- lapply(amp2_mm_scaled_ClustCor_names, function(colName) sapply(quantile(so_amp2@meta.data[,colName], quantiles), function(x) sum(so_amp2@meta.data[,colName]>x)*max_neighbors/amp2_nCells))
names(amp2_nn_expected) <- mouse_clustIdents

a <- data.frame(quantiles = quantiles, mean_nn = aa_res_mac_nn_means, exp_nn = aa_res_mac_nn_expected, ratio = aa_res_mac_nn_means/aa_res_mac_nn_expected)
pdf("~/Downloads/resMac_clique_quantiles.pdf")
ggplot(a) + geom_point(aes(x=a$quantile, y=a$mean_nn, col="red")) +
  geom_point(aes(x=a$quantile, y=a$exp_nn, col="blue")) 

ggplot(a) + geom_point(aes(x=a$quantile, y=a$ratio))
dev.off()

plot(seq(0,1,0.05), aa_res_mac_nn_means/aa_res_mac_nn_expected)
plot(seq(0,1,0.05), aa_res_mac_nn_means/aa_res_mac_nn_expected)

#cor
pdf("~/Downloads/clique_quantiles_cor.pdf")
for(clust in mouse_clustIdents){
  plot(quantiles, amp2_nn_means_cor[,clust], main = clust, type = "n", ylim=c(0,max_neighbors))
  lines(quantiles, amp2_nn_means_cor[,clust], col = "blue")
  abline(max_neighbors,-max_neighbors)
}
dev.off()
rm(clust)

pdf("~/Downloads/clique_ratios_cor.pdf")
for(clust in mouse_clustIdents){
  ratio <- amp2_nn_means_cor[,clust]/((1-quantiles)*max_neighbors)
  plot(quantiles, ratio, main = paste(clust, "ratio"), type = "n", ylim = c(0,80))
  lines(quantiles, ratio, col = "blue")
}
dev.off()
rm(clust, ratio)

pdf("~/Downloads/clique_diffs_cor.pdf")
for(clust in mouse_clustIdents){
  diffs <- amp2_nn_means_cor[,clust]-((1-quantiles)*max_neighbors)
  plot(quantiles, diffs, main =  paste(clust, "difference"), type = "n", ylim = c(0,max_neighbors))
  lines(quantiles, diffs, col = "blue")
}
dev.off()
rm(clust, diffs)

#deg
pdf("~/Downloads/clique_quantiles_deg.pdf")
for(clust in mouse_clustIdents){
  plot(quantiles, amp2_nn_means_deg[,clust], main = clust, type = "n", ylim=c(0,max_neighbors))
  lines(quantiles, amp2_nn_means_deg[,clust], col = "blue")
  abline(max_neighbors,-max_neighbors)
}
dev.off()
rm(clust)

pdf("~/Downloads/clique_ratios_deg.pdf")
for(clust in mouse_clustIdents){
  ratio <- amp2_nn_means_deg[,clust]/((1-quantiles)*max_neighbors)
  plot(quantiles, ratio, main = clust, type = "n", ylim = c(0,80))
  lines(quantiles, ratio, col = "blue")
}
dev.off()
rm(clust, ratio)

pdf("~/Downloads/clique_diffs_deg.pdf")
for(clust in mouse_clustIdents){
  diffs <- amp2_nn_means_deg[,clust]-((1-quantiles)*max_neighbors)
  plot(quantiles, diffs, main =  paste(clust, "difference"), type = "n", ylim = c(0,max_neighbors))
  lines(quantiles, diffs, col = "blue")
}
dev.off()
rm(clust, diffs)

set.seed(4765)
a <- matrix(0, nrow = 100, ncol=100)
for(i in 1:100){
  a[i, sample(c(1:100)[-i], max_neighbors)] <- 1
}
writeClipboard(a)


#Calculate neighbor scores for each cluster within mouse
mouse_clust_nn_counts <- sapply(mouse_clustIdents, function(x) sc_seurat_nn_row_count(so_mouse, so_mouse$ClusterIdents == x))
boxplot(mouse_clust_nn_counts)
sapply(mouse_clust_nn_counts, mean)

mouse_clust_nn_expected <- sapply(mouse_clustIdents, function(x)  sum(so_mouse$ClusterIdents == x)*19/mouse_nCells)

plot(mouse_clust_nn_expected, sapply(mouse_clust_nn_counts, mean), ylim=c(0,19))
abline(0,1)


#for each cluster, find the quantile that maximizes the difference between observed and expected
#positive nearest neighbors

#correlation-based
sapply(mouse_clustIdents, function(x) which.max(amp2_nn_means_cor[,x]-((1-quantiles)*max_neighbors)))
sapply(mouse_clustIdents, function(x) max(amp2_nn_means_cor[,x]-((1-quantiles)*max_neighbors)))

#DEG-based
sapply(mouse_clustIdents, function(x) which.max(amp2_nn_means_deg[,x]-((1-quantiles)*max_neighbors)))
sapply(mouse_clustIdents, function(x) max(amp2_nn_means_deg[,x]-((1-quantiles)*max_neighbors)))


```


#Calculate scores for all AMP2 cells for each cluster in mouse data, using Seurat's
#AddModuleScore on top 20 DEGs for each cluster
```{r}

mouse_markers_no_regress_harm_strain_res0_8 <- read.csv("/Volumes/seq_hacohenlab1/phoover/rnaseq/analysis/sc_RNAseq/mouse/MP/Mouse_Seurat_Analysis/PJH_scripts/0_combined/myeloid/marker_lists/so_mouse_myeloid_no_regress_harm_strain_res0.8_no_b_DEGS.csv")

#filter down to upregulated and p_adj <0.05 up front
mouse_markers_no_regress_harm_strain_res0_8 <- filter(mouse_markers_no_regress_harm_strain_res0_8, avg_log2FC > 0 & p_val_adj < 0.05)

markers_top_mouse_hs <- lapply(mouse_clustIdents, function(x){
  markers <- filter(mouse_markers_no_regress_harm_strain_res0_8, cluster == x)
  markers <- markers[order(markers$avg_log2FC, decreasing = T), ]
  markers <- head(markers, 20)
  genes_mouse <- markers$gene
  ms_hs_map <- mouse2human(genes_mouse)
  
  unique(ms_hs_map$humanGene)
})
names(markers_top_mouse_hs) <- mouse_clustIdents
#note that we end up with <20 human genes for some clusters b/c some genes are lost in translation

#Now assign scores to amp2
# for(clust in mouse_clustIdents){
so_amp2 <- AddModuleScore(so_amp2, features = markers_top_mouse_hs)
#rename the score columns
ncols <- ncol(so_amp2@meta.data)
amp2_mm_score_deg_names <- paste0("mm_score_deg_",mouse_clustIdents)
colnames(so_amp2@meta.data)[(ncols-length(mouse_clustIdents)+1):ncols] <- amp2_mm_score_deg_names
rm(ncols)

pdf(file.path(amp2_folder,"amp2_mm_scores_deg.pdf"))
lower <- -0.6; upper <- 1.3
for(colname in amp2_mm_score_deg_names){
  print(FeaturePlot(so_amp2, features = colname) +
          scale_colour_gradientn(colours = rev(brewer.pal(n = 11, name = "RdBu")), limits = c(lower, upper), oob = scales::squish) & NoAxes())
}
dev.off()
rm(colname)

pdf(file.path(amp2_folder,"amp2_mm_norm_corScores_vs_deg.pdf"))
for(i in 1:length(mouse_clustIdents)) {
  print(FeatureScatter(so_amp2, feature1 = amp2_mm_score_deg_names[i], feature2 = amp2_mm_norm_ClustCor_names[i], group.by = "amp1_sp_min0.2")) #color by AMP1 cluster assignment
}
dev.off()
rm(i)

pdf(file.path(amp2_folder,"amp2_mm_scaled_corScores_vs_deg.pdf"))
for(i in 1:length(mouse_clustIdents)) {
  print(FeatureScatter(so_amp2, feature1 = amp2_mm_score_deg_names[i], feature2 = amp2_mm_scaled_ClustCor_names[i], group.by = "amp1_sp_min0.2")) #color by AMP1 cluster assignment
}
dev.off()
rm(i)

```

#Now assign a mouse cluster to each amp2 cell based on the cluster with the highest score.
#We can do this for both the deg-based and the corr.-based (using norm and scaled data) scores
scores <- so_amp2@meta.data[,amp2_mm_score_deg_names]
so_amp2$mm_score_deg_max <- rowMaxes(scores)
so_amp2$mm_clustIdent_deg <- mouse_clustIdents[rowWhichMaxes(scores)]

scores <- so_amp2@meta.data[,amp2_mm_norm_ClustCor_names]
so_amp2$mm_score_normCor_max <- rowMaxes(scores)
so_amp2$mm_clustIdent_normCor <- mouse_clustIdents[rowWhichMaxes(scores)]

scores <- so_amp2@meta.data[,amp2_mm_scaled_ClustCor_names]
so_amp2$mm_score_scaledCor_max <- rowMaxes(scores)
so_amp2$mm_clustIdent_scaledCor <- mouse_clustIdents[rowWhichMaxes(scores)]

#also do it for each strain
for(strain in strains){
  scores <- so_amp2@meta.data[,amp2_mm_norm_strainClustCor_names[[strain]]]
  so_amp2@meta.data[,paste0("mm_score_normCor_max_",strain)] <- rowMaxes(scores)
  so_amp2@meta.data[,paste0("mm_clustIdent_normCor_",strain)] <- factor(mouse_clustIdents[rowWhichMaxes(scores)], levels = mouse_clustIdents)
  
  scores <- so_amp2@meta.data[,amp2_mm_scaled_strainClustCor_names[[strain]]]
  so_amp2@meta.data[,paste0("mm_score_scaledCor_max_",strain)] <- rowMaxes(scores)
  so_amp2@meta.data[,paste0("mm_clustIdent_scaledCor_",strain)] <- factor(mouse_clustIdents[rowWhichMaxes(scores)], levels = mouse_clustIdents)
}
rm(scores)

amp2_mm_norm_strainClust_counts<- as.data.frame(lapply(strains, function(x) tableDF(so_amp2@meta.data[,paste0("mm_clustIdent_normCor_", x)])))
colnames(amp2_mm_norm_strainClust_counts) <- strains

amp2_mm_scaled_strainClust_counts<- as.data.frame(lapply(strains, function(x) tableDF(so_amp2@meta.data[,paste0("mm_clustIdent_scaledCor_", x)])))
colnames(amp2_mm_scaled_strainClust_counts) <- strains

#count average number of nearest neighbors for each assigned mouse clustIdent in amp2
#Do it for norm and scaled
amp2_mm_norm_clust_nn_means <- sapply(mouse_clustIdents, function(x) mean(sc_seurat_nn_row_counts(so_amp2, so_amp2$mm_clustIdent_normCor==x)))
amp2_mm_scaled_clust_nn_means <- sapply(mouse_clustIdents, function(x) mean(sc_seurat_nn_row_counts(so_amp2, so_amp2$mm_clustIdent_scaledCor==x)))


#count average number of nearest neighbors for each assigned mouse strainClust in amp2
#Do it for norm and scaled
amp2_mm_norm_strainClust_nn_means <- list()
amp2_mm_scaled_strainClust_nn_means <- list()
for(strain in strains){
  amp2_mm_norm_strainClust_nn_means[[strain]] <- sapply(mouse_clustIdents, function(x) mean(sc_seurat_nn_row_counts(so_amp2, so_amp2@meta.data[,paste0("mm_clustIdent_normCor_", strain)]==x)))
  amp2_mm_scaled_strainClust_nn_means[[strain]] <- sapply(mouse_clustIdents, function(x) mean(sc_seurat_nn_row_counts(so_amp2, so_amp2@meta.data[,paste0("mm_clustIdent_scaledCor_", strain)]==x)))
}
amp2_mm_norm_strainClust_nn_means <- as.data.frame(amp2_mm_norm_strainClust_nn_means)
amp2_mm_scaled_strainClust_nn_means <- as.data.frame(amp2_mm_scaled_strainClust_nn_means)
writeClipboard(amp2_mm_norm_strainClust_nn_means)
writeClipboard(amp2_mm_scaled_strainClust_nn_means)

#Calculate scores for various gene sets in AMP2
amp2_functional_gene_sets <- list()
amp2_functional_gene_sets$Lipid_metabolism <- c("ANXA2", "LIPG", "NR1H3", "PLTP", "PPARG", "RCN3", "NFKBIA", "TCF7L2", "ABCB1", "KCNN4", "FABP4", "LIMA1")
amp2_functional_gene_sets$Endocytosis <- c("CD63", "CLEC9A", "ITGAM", "LRP1", "MRC1", "PPT1", "SIGLEC1", "CD22", "LGALS3", "NR1H3", "PTPN1", "TREM2")
amp2_functional_gene_sets$Innate_response <- c("APOE", "CD84", "CFB", "IFITM2", "LAG3", "LGALS3", "MRC1", "PLD3", "SLAMF7", "TREM2", "VIM", "CTSB", "CTSV", "MMP14", "LRP1", "VCAM1", "C4B", "C4A", "CARD11", "CD22", "CD38", "CLEC12A", "FCGR3A", "FCGR3B", "FPR1", "GPX1", "HMOX1", "ITGAM", "RFTN1", "TNFSF13")
amp2_functional_gene_sets$Protein_catabolism <- c("APOE", "CD84", "CSTB", "GPX1", "HSP90AB1", "NR1H3", "PECAM1", "LILRB3", "PTPN1", "SERPINB6", "XDH", "CTSB", "CTSV", "TREM2")
amp2_functional_gene_sets$ERK_1_2_signaling <- c("APOE", "ATP6V0C", "LRP1", "TREM2")
amp2_functional_gene_set_names <- names(amp2_functional_gene_sets)
so_amp2 <- AddModuleScore(so_amp2, features = amp2_functional_gene_sets)
#rename the score columns
ncols <- ncol(so_amp2@meta.data)
amp2_functional_score_names <- paste0("functional_score_",amp2_functional_gene_set_names)
amp2_functional_gene_set_names_short <- c("lipid", "endo", "innate", "protein", "erk")
colnames(so_amp2@meta.data)[(ncols-length(amp2_functional_gene_set_names)+1):ncols] <- amp2_functional_score_names
rm(ncols)

#do the same for amp1
#A few of the the amp2 functional genes are not in amp1:
#Innate_response:  "CFB" "C4B" "C4A"
#Protein_catabolism: "PECAM1" "XDH" 
#But AddModuleScore will just report that and ignore them
so_amp1 <- AddModuleScore(so_amp1, features = amp2_functional_gene_sets)
ncols <- ncol(so_amp1@meta.data)
colnames(so_amp1@meta.data)[(ncols-length(amp2_functional_gene_set_names)+1):ncols] <- amp2_functional_gene_set_names_short
rm(ncols)


amp2_nn_means_functional_gene_progs <- lapply(amp2_functional_score_names, function(colName) sapply(quantile(so_amp2@meta.data[,colName], quantiles), function(x) mean(sc_seurat_nn_row_count(so_amp2, so_amp2@meta.data[,colName]>x))))
names(amp2_nn_means_functional_gene_progs) <- amp2_functional_gene_set_names
amp2_nn_means_functional_gene_progs <- as.data.frame(amp2_nn_means_functional_gene_progs)

pdf("~/Downloads/amp2_functional_geneSets_clique_quantiles.pdf")
for(gs in amp2_functional_gene_set_names){
  plot(quantiles, amp2_nn_means_functional_gene_progs[,gs], main = gs, type = "n", ylim=c(0,max_neighbors))
  lines(quantiles, amp2_nn_means_functional_gene_progs[,gs], col = "blue")
  abline(max_neighbors,-max_neighbors)
}
dev.off()
rm(gs)

pdf("~/Downloads/amp2_functional_geneSets_clique_quantiles_above_expected.pdf")
for(gs in amp2_functional_gene_set_names){
  plot(quantiles, amp2_nn_means_functional_gene_progs[,gs] - (20-20*quantiles), main = gs, type = "n", ylim=c(0,max_neighbors))
  lines(quantiles, amp2_nn_means_functional_gene_progs[,gs] -(20-20*quantiles), col = "blue")
}
dev.off()
rm(gs)


#  ----------------------------------------------------------------------------

#Get variable features for each strain separately. Variable features from the combined set
#have a lot of genes that only exist in some of the sets (i.e. were all zero in the others)

mouse_varGenes_by_strain <- lapply(strains, function(x) subset(so_mouse, subset = strain == x) %>% FindVariableFeatures() %>% VariableFeatures())
names(mouse_varGenes_by_strain) <- strains

venn::venn(mouse_varGenes_by_strain, zcolor = "red, blue, yellow, black")

#Get variable features that are shared by at least two strains, i.e. not just one.
mouse_varGenes_onlyOneStrain <- unlist(sapply(1:4, function(x) setdiff(mouse_varGenes_by_strain[[x]], unlist(mouse_varGenes_by_strain[-x]))))
mouse_varGenes_atLeast2Strains <- sort(setdiff(unlist(mouse_varGenes_by_strain),mouse_varGenes_onlyOneStrain)) #1906 genes
rm(mouse_varGenes_onlyOneStrain)

#How much does the final set intersect with the set of 2000 for each strain?
sapply(mouse_varGenes_by_strain, function(x) length(intersect(x, mouse_varGenes_atLeast2Strains)))

source("getTopVarGenesByRankAcrossStrains.R")
mouse_varGenes_top2k_byRank <- getTopVarGenesByRankAcrossStrains(so_mouse)
# ------------------------------------------------------------------------------------
#Redefine mouse idents based on clustering wtih diff. high var. genes


so_mouse <- RenameIdents(so_mouse, 
                         "0" = "rm",
                         "1" = "nc1",
                         "2" = "nc2",
                         "3" = "rm",
                         "4" = "rm",
                         "5" = "nc1",
                         "6" = "rm",
                         "7" = "cDC2",
                         "8" = "cl2",
                         "9" = "cl1",
                         "10" = "ISG",
                         "11" = "cDC1",
                         "12" = "nc2",
                         "13" = "nc1",
                         "14" = "prolif",
                         "15" = "cDC2",
                         "16" = "MDSC",
                         "17" = "Ccr7",
                         "18" = "MDSC",
                         "19" = "rm",
                         "20" = "pDC")

class(Idents(so_mouse))
so_mouse$clusterIdents_b <- as.factor(as.character(Idents(so_mouse))) #alphabetaize
Idents(so_mouse) <- so_mouse$clusterIdents_b

so_mouse_myeloid_2022.02.01_varGenesTop2kByRank <- so_mouse

mouse_clustIdent_nn <- data.frame(b_obs=sapply(mouse_clustIdents, function(x) mean(sc_seurat_nn_row_counts(so_mouse, so_mouse$ClusterIdents_b==x))),
                                  b_exp=sapply(mouse_clustIdents, function(x) mean(sc_seurat_nn_row_count_expected(so_mouse, so_mouse$ClusterIdents_b==x))),
                                  a_obs=sapply(mouse_clustIdents, function(x) mean(sc_seurat_nn_row_counts(so_mouse, so_mouse$ClusterIdents_a==x))),
                                  a_exp=sapply(mouse_clustIdents, function(x) mean(sc_seurat_nn_row_count_expected(so_mouse, so_mouse$ClusterIdents_a==x))))
mouse_clustIdent_nn$b_diff <- mouse_clustIdent_nn$b_obs - mouse_clustIdent_nn$b_exp
mouse_clustIdent_nn$a_diff <- mouse_clustIdent_nn$a_obs - mouse_clustIdent_nn$a_exp
mouse_clustIdent_nn$diff_diff <- mouse_clustIdent_nn$b_diff - mouse_clustIdent_nn$a_diff
mouse_clustIdent_nn <- mouse_clustIdent_nn/max_neighbors

#Show improvement of nearest neighbor score (obs. above exp.) compared to default high var genes
pdf(file.path(plotsFolder, trial, "nn.pdf"))
plot(mouse_clustIdent_nn$a_diff, mouse_clustIdent_nn$b_diff, type="n", xlim=c(0,1), ylim=c(0,1),
     main = "mouse ClustIdents mean NN fraction obs. above exp. using high var genes...\ntop 2k by Rank vs. In at least 2 strains", ylab="top 2k by Rank", xlab="In >= 2 strains")
text(mouse_clustIdent_nn$a_diff, mouse_clustIdent_nn$b_diff, mouse_clustIdents)
abline(0,1)
dev.off()

# ------------------------------------------------------------------------------------
# Remove pDCs and find clustIdent markers. We will use those cells and genes for training
# the classifier (see gbm_classifier.R). For now we will not redo the whole Seurat pipeline
# starting with FindVariableFeatures

so_mouse_myeloid_2022.02.08_varGenesTop2kByRank_nopDC <- subset(so_mouse_myeloid_2022.02.01_varGenesTop2kByRank, idents = mouse_clustIdents[mouse_clustIdents!="pDC"])
so_mouse_myeloid_2022.02.08_varGenesTop2kByRank_nopDC@project.name <- "so_mouse_myeloid_2022.02.08_varGenesTop2kByRank_nopDC"
so_mouse_myeloid_2022.02.08_varGenesTop2kByRank_nopDC@meta.data <- droplevels(so_mouse_myeloid_2022.02.08_varGenesTop2kByRank_nopDC@meta.data)
so_mouse <- so_mouse_myeloid_2022.02.08_varGenesTop2kByRank_nopDC

#find markers
markers <- FindAllMarkers(so_mouse, min.pct = 0.2,logfc.threshold = 0.5, min.diff.pct = 0.1) #, 
markers <- markers[markers$p_val_adj<0.1,]
writeDataFrameToText(markers, file.path("human_mouse_overlap/plots", trial, paste0("markers_", trial, "_nopDC.txt")))
vars_rename("^markers$", paste0("mouse_markers_", trial, "_nopDC"))
beep()

# ------------------------------------------------------------------------------------
# Remove ISGs and Proliferating cells and redo Seurat pipeline
# Note this DOES have pDCs

#First subset with JUST the ISG & Prolifs so we can predict on them later
so_mouse_myeloid_2022.03.16_ISGProlifOnly <- subset(so_mouse_myeloid_2022.02.01_varGenesTop2kByRank, idents = c("ISG", "prolif"))
so_mouse_myeloid_2022.03.16_ISGProlifOnly@project.name <- "so_mouse_myeloid_2022.03.16_ISGProlifOnly"
so_mouse_myeloid_2022.03.16_ISGProlifOnly@meta.data <- droplevels(so_mouse_myeloid_2022.03.16_ISGProlifOnly@meta.data)

#Now subset without ISG & Prolifs
so_mouse_myeloid_2022.03.16_varGenesTop2kByRank_noISGprolif <- subset(so_mouse_myeloid_2022.02.01_varGenesTop2kByRank, idents = c("ISG", "prolif"), invert = T)
so_mouse_myeloid_2022.03.16_varGenesTop2kByRank_noISGprolif@project.name <- "so_mouse_myeloid_2022.03.16_varGenesTop2kByRank_noISGprolif"
so_mouse_myeloid_2022.03.16_varGenesTop2kByRank_noISGprolif@meta.data <- droplevels(so_mouse_myeloid_2022.03.16_varGenesTop2kByRank_noISGprolif@meta.data)
so_mouse <- so_mouse_myeloid_2022.03.16_varGenesTop2kByRank_noISGprolif

# ------------------------------------------------------------------------------------
#Calculate correlation of amp2 activity and chronicity scores with each gene to see
#which genes correlate most. We'll do it aggregated by
#patient sample. Activity and chronicity are sample level clinical data.


# #first by cell
# amp2_expr <- t(as.matrix(so_amp2@assays$RNA@data))
# amp2_activity_gene_cors <- cor(amp2_expr, so_amp2$Activity, method = "spearman", use = "complete.obs")
# colnames(amp2_activity_gene_cors) <- "cor_spear_byCell"

#now by sample
amp2_metaData <- so_amp2@meta.data
#convert Activity and Chronicity from char to integer.
#This will also convert "NA" to NA, which is what we want
amp2_metaData$Activity <- as.integer(amp2_metaData$Activity)
amp2_metaData$Chronicity <- as.integer(amp2_metaData$Chronicity)

so_amp2@meta.data <- amp2_metaData

amp2_samples <- amp2_metaData[!duplicated(amp2_metaData$Sample), c(4, 15:45)] #4=Sample and the rest are sample meta data
amp2_sampleIDs <- amp2_samples$Sample
rownames(amp2_samples) <- amp2_sampleIDs

amp2_ActAndChron_bySample <- amp2_samples[,c("Activity", "Chronicity")]
#Of 185 total samples
#30 are Control (all NA for Activity and Chronicity) & 155 LN
#There are 31 LNs with NA for both Activity and Chronicity plus one each
#with Activity = NA only and Chronicity = NA only. We exclude any sample with NA
#for either: 185 - 65 = 120
amp2_ActAndChron_bySample <- na.omit(amp2_ActAndChron_bySample)

amp2_sampleIDs_ActAndChron <- rownames(amp2_ActAndChron_bySample)

amp2_samples_ActAndChron <- amp2_samples[amp2_sampleIDs_ActAndChron,]

#reduce to just cells for samples with Activity and Chronicity
so_amp2_ActAndChron <- so_amp2[, so_amp2$Sample %in% amp2_sampleIDs_ActAndChron]

#Get expression for all cells in samples with Activity and Chronicity
amp2_expr_norm_ActAndChron_nonZeroCellCounts <- rowSums(so_amp2_ActAndChron@assays$RNA@data>0)
#only keep genes expressed in at least 20 cells
so_amp2_ActAndChron <- so_amp2_ActAndChron[amp2_expr_norm_ActAndChron_nonZeroCellCounts>=20,]

# so_amp2_ActAndChron_test <- so_amp2_ActAndChron[1:4,]
# so_amp2_ActAndChron_test <- so_amp2_ActAndChron_test[,1:9]

# amp2_expr_norm_ActAndChron <- as.matrix(so_amp2_ActAndChron@assays$RNA@data)

amp2_ActAndChron_geneMeans_bySample <- aggregate_df(t(as.matrix(so_amp2_ActAndChron@assays$RNA@data)), by = list(so_amp2_ActAndChron$Sample), FUN = mean)

amp2_ActAndChron_geneCors <- cor(amp2_ActAndChron_geneMeans_bySample, amp2_ActAndChron_bySample, method = "spearman")

writeDataFrameToText(amp2_ActAndChron_geneCors, "~/Downloads/lupus_mouse_human/amp2_ActAndChron_geneCors.txt")
# ---------------------------------------------------------------------------------
#Sex genes
amp2_sex_genes <- data.frame(row.names = amp2_sampleIDs,
                             sex = amp2_samples$Sex,
                             XIST = aggregate(so_amp2@assays$RNA@data["XIST", ], by = list(so_amp2$Sample), FUN = mean)[,2],
                             RPS4Y1 = aggregate(so_amp2@assays$RNA@data["RPS4Y1", ], by = list(so_amp2$Sample), FUN = mean)[,2])

#temp
so_amp2 <- read_rds("~/Downloads/NOBACKUP/NOBACKUP lupus_mouse_human/amp2_myeloid_LN.only_noControl_noRepeat_PHASE1.AND.MOUSE.SCORES.AND.CLUSTS.ADDED.TO.METADATA.rds")
amp2_cellNames <- colnames(so_amp2)
amp2_metaData <- so_amp2@meta.data

# so_amp2_21.10.27 <- readRDS("~/Downloads/NOBACKUP/NOBACKUP lupus_mouse_human/amp2_myeloid_21.10.27.rds")
# amp2_metaData_21.10.27 <- so_amp2_21.10.27@meta.data

so_amp2_21.07.21 <- readRDS("~/Downloads/NOBACKUP/NOBACKUP lupus_mouse_human/all_cells.post_clustering_2021.07.21.rds")
amp2_metaData_21.07.21 <- so_amp2_21.07.21@meta.data

# so_amp2_19.12.30 <- readRDS("~/Downloads/NOBACKUP/NOBACKUP lupus_mouse_human/amp2_01_noMT_withMetaData_clusters.rds")
# amp2_metaData_19.12.30 <- so_amp2_19.12.30@meta.data

so_amp2_arnon <- read_rds("~/Downloads/NOBACKUP/NOBACKUP lupus_mouse_human/all_cells.post_clustering_arnon_2022.02.22.rds")
amp2_cellNames_arnon <- colnames(so_amp2_arnon)
amp2_metaData_arnon <- so_amp2_arnon@meta.data
amp2_samples_arnon <- amp2_metaData_arnon[!duplicated(amp2_metaData_arnon$Sample), c(4, 15:45)] #4=Sample and the rest are sample meta data
amp2_sampleIDs_arnon <- amp2_samples_arnon$Sample
amp2_samples_arnon$Sample <- NULL
rownames(amp2_samples_arnon) <- amp2_sampleIDs_arnon

amp2_cellNames_common <- intersect(amp2_cellNames, amp2_cellNames_arnon)

amp2_samplIDs_common <- intersect(amp2_sampleIDs, amp2_sampleIDs_arnon)
venn(list(amp2_cellNames[amp2_metaData$Sample %in% amp2_samplIDs_common],
          amp2_cellNames_arnon[amp2_metaData_arnon$Sample %in% amp2_samplIDs_common]))

amp2_metaData_arnon$isInPaul <- FALSE
amp2_metaData_arnon[amp2_metaData_arnon$Sample %in% amp2_samplIDs_common,]$isInPaul <- TRUE

amp2_metaData_arnon$Sample_paul <- NA
amp2_metaData_arnon[amp2_cellNames_common,]$Sample_paul <- amp2_metaData[amp2_cellNames_common,]$Sample

a <- tableDF(amp2_metaData_arnon$Sample, amp2_metaData_arnon$Sample_paul)

amp2_metaData$isInArnon <- FALSE
amp2_metaData[amp2_metaData$Sample %in% amp2_samplIDs_common,]$isInArnon <- TRUE

amp2_metaData$Sample_arnon <- NA
amp2_metaData[amp2_cellNames_common,]$Sample_arnon <- amp2_metaData_arnon[amp2_cellNames_common,]$Sample

amp2_samples_colNames <- colnames(amp2_samples)
amp2_samples_colNames_arnon <- colnames(amp2_samples_arnon) #arnon's colnames are a subset of Paul's

amp2_samples_merge <- merge(amp2_samples[,amp2_samples_colNames_arnon], amp2_samples_arnon, by = "row.names")
rownames(amp2_samples_merge) <- amp2_samples_merge$Row.names
amp2_samples_merge$Row.names <- NULL

amp2_samples_merge_char <- as.data.frame(lapply(amp2_samples_merge, as.character))

a <- sapply(1:31, function(x) {
  all(amp2_samples_merge_char[,x] == amp2_samples_merge_char[,x+31])
})
names(a) <- amp2_samples_colNames_arnon

apply(a, MARGIN = 2, FUN = function(x) )

amp2_samples_merge_char$Sex.x != amp2_samples_merge_char$Sex.y

amp2_paul_arnon_diffs <- lapply(1:31, function(x){
  amp2_samples_merge_char[,x] != amp2_samples_merge_char[,x+31]
})
names(amp2_paul_arnon_diffs) <- amp2_samples_colNames_arnon

sapply(amp2_paul_arnon_diffs, sum)

amp2_metaData_arnon_2021.06.15 <- readRDS("~/Downloads/NOBACKUP/NOBACKUP lupus_mouse_human/meta_all_filtered_500nGene_1000nUMI_3pctnontargetMTwdoubletandsampleFINAL_for_arnon.rds")
amp2_cellNames_arnon_2021.06.15 <- rownames(amp2_metaData_arnon_2021.06.15)
amp2_samples_arnon_2021.06.15 <- amp2_metaData_arnon_2021.06.15[!duplicated(amp2_metaData_arnon_2021.06.15$Sample), c(1,2,12:61)]

amp2_sampleIDs_arnon <- amp2_samples_arnon$Sample
amp2_samples_arnon$Sample <- NULL
rownames(amp2_samples_arnon) <- amp2_sampleIDs_arnon


# ---------------------------------------------------------------------------------------

#Calc score on mt- genes and confirm that it correlates well with percent.mt column
geneNames_mt <- grep("mt-", rownames(so_mouse), value = T)

so_mouse <- AddModuleScore(so_mouse, features = list(geneNames_mt))
so_mouse@meta.data <- df_rename_column(so_mouse@meta.data, "Cluster1", "score.mt")

mouse_counts_mt <- so_mouse@assays$RNA@counts[geneNames_mt,]
so_mouse$counts_mt_tot <- colSums(mouse_counts_mt)
so_mouse$pct_mt_calc <- round(so_mouse$counts_mt_tot/so_mouse$nCount_RNA*100,4)

#Turns out datq for bxsb cells (first batch) had mt- genes removed

# ---------------------------------------------------------------------------------------
#remove cluster 18 (junk?) of the RNA_snn_res.1.4 from so_mouse_myeloid_2022.03.24_hmny_bxsb.added_pjh
#and rerun pipeline

Idents(so_mouse_myeloid_2022.03.24_hmny_bxsb.added_pjh) <- so_mouse_myeloid_2022.03.24_hmny_bxsb.added_pjh$RNA_snn_res.1.4
so_mouse_myeloid_2022.05.04_hmny_bxsb.added_no.clust18 <- subset(so_mouse_myeloid_2022.03.24_hmny_bxsb.added_pjh, RNA_snn_res.1.4!=18)

so_mouse <- so_mouse_myeloid_2022.05.04_hmny_bxsb.added_no.clust18
#There were a lot of genes with no counts in any cells in the new bxsb cells. Let's remove them now
idx <- which(rowSums(so_mouse@assays$RNA@counts)==0) #8990 of them
so_mouse <- so_mouse[-idx,]

mouse_varGenes_top2k_byRank <- getTopVarGenesByRankAcrossStrains(so_mouse)
VariableFeatures(so_mouse) <- mouse_varGenes_top2k_byRank

# ---------------------------------------------------------------------------------------
#Cluster the bxsb cells only (without the newly added ones)
so_bxsb <- NormalizeData(so_bxsb)
so_bxsb <- FindVariableFeatures(so_bxsb) #(same as before)
so_bxsb <- ScaleData(so_bxsb)
so_bxsb <- RunPCA(so_bxsb, npcs = nPCs)

PCAPlot(so_bxsb, dims=c(1,2))

so_bxsb <- RunUMAP(so_bxsb, dims=1:20)


# ------------------------------------------------------------------------------------------

so_yaa_cd45 <- readRDS("/Volumes/seq_hacohenlab1/phoover/rnaseq/analysis/sc_RNAseq/mouse/xold_seuratObjects/yaa/kidney_young_old/immune/yaa_kidney_youngOld_immune.rds")

DimPlot(so_yaa_cd45)
FeaturePlot(so_yaa_cd45, features = c("Cd68", "Cd3e")) 

# ------------------------------------------------------------------------------------------
#Get DEGs of first bsxb cells vs new

#First name the channel for the new ones, which are NA
table(so_mouse$channel, so_mouse$strain, useNA="ifany")
channels <- sort(unique(so_mouse$channel))
channels <- moveInVector(channels, "D first; B first; A first") #move A, B & D before 11, 12 & 13 strains and channels are in same order
channels <- c(channels, "NZW_XSB_new")

so_mouse@meta.data[is.na(so_mouse$channel), ]$channel <- "NZW_XSB_new"
so_mouse$channel <- factor(so_mouse$channel, levels = channels)

mouse_markers_bxsb_new_vs_old <- FindMarkers(so_mouse, group.by = "channel", ident.1 = "NZW_XSB_new", ident.2 = "NZW_XSB_02")
mouse_markers_bxsb_new_vs_old <- sc_seurat_deg_clean(mouse_markers_bxsb_new_vs_old)

# ---------------------------------------------------------------------------------------
#Lood at mrl01, which was sequenced on same flow cell as NZW_XSB_02,
#which has apparent cell barcode swapping problems

mrl_01_data <- Read10X("/Volumes/seq_hacohenlab1/phoover/rnaseq/Sequencing/lupusMouse/lupus_ms_06/so_mrl_01/outs/filtered_feature_bc_matrix/")
so_mrl_01 <- CreateSeuratObject(counts = mrl_01_data, project = "so_mrl_01", min.cells = 3, min.features = 500)
rm(mrl_01_data)
so_mrl_01 <- PercentageFeatureSet(so_mrl_01, pattern = "^mt-", col.name = "percent.mt")

so_mrl_01 <- NormalizeData(so_mrl_01)
so_mrl_01 <- FindVariableFeatures(so_mrl_01) 
so_mrl_01 <- ScaleData(so_mrl_01)
so_mrl_01 <- RunPCA(so_mrl_01, npcs = nPCs)
so_mrl_01 <- RunUMAP(so_mrl_01, dims=1:20)
FeaturePlot(so_mrl_01, features = c("Cd68", "Cd3d", "Cd19", "Nkg7")) 

so_mrl_01_processed <- readRDS("/Volumes/seq_hacohenlab1/phoover/rnaseq/analysis/sc_RNAseq/mouse/MP/Mouse_Seurat_Analysis/mrl_nzw_new_objects/MRL_01_processed.rds")

DimPlot(so_mrl_01_processed, label = T)
FeaturePlot(so_mrl_01_processed, features = c("Cd68", "Cd3d")) 

mouse_markers_mrl_01 <- FindAllMarkers(so_mrl_01_processed, group.by = "seurat_clusters")
mouse_markers_mrl_01 <- sc_seurat_deg_clean(mouse_markers_mrl_01)

#Now check out a different sequencing of NZW_XSB_02 from another flowcell
NZW_XSB_02_run05_data <- Read10X("/Volumes/seq_hacohenlab1/phoover/rnaseq/Sequencing/lupusMouse/lupus_ms_05/NZW_XSB_02/outs/filtered_feature_bc_matrix")
so_bxsb_run05 <- CreateSeuratObject(counts = NZW_XSB_02_run05_data, project = "NZW_XSB_02_run05", min.cells = 3, min.features = 500)
rm(NZW_XSB_02_run05_data)
so_bxsb_run05 <- NormalizeData(so_bxsb_run05)
so_bxsb_run05 <- FindVariableFeatures(so_bxsb_run05) 
so_bxsb_run05 <- ScaleData(so_bxsb_run05)
so_bxsb_run05 <- RunPCA(so_bxsb_run05, npcs = nPCs)
so_bxsb_run05 <- RunUMAP(so_bxsb_run05, dims=1:20)
FeaturePlot(so_bxsb_run05, features = c("Cd68", "Cd3e")) 

# ---------------------------------------------------------------------------------------
library(DropletUtils)
mol_bxsb02_run06 <- read10xMolInfo("/Volumes/seq_hacohenlab1/phoover/rnaseq/Sequencing/lupusMouse/lupus_ms_06/NZW_XSB_02/outs/molecule_info.h5")
beep()

mol_bxsb02_run06$feature.type <- NULL
mol_bxsb02_run06$data$gem_group <- NULL #they're all 1
mol_bxsb02_run06$data$library <- NULL #they're also all 1

cellNames_bxsb02_run06 <- sort(unique(mol_bxsb02_run06$data$cell))

mol_bxsb02_run06_head <- as.data.frame(head(mol_bxsb02_run06$data, 100))

summary(mol_bxsb02_run06$data$reads)
wm <- which.max(mol_bxsb02_run06$data$reads)
mol_bxsb02_run06$data[wm,]
mol_bxsb02_run06$genes[mol_bxsb02_run06$data[wm,]$gene] #gene with cell&umi with most reads
#"ENSMUSG00000105361"

#for each cluster calc ratio of # of cells with 1 count of Cd3d over # with 0 counts
Cd3d_1over0 <- sapply(0:25, function(x) {
  clust_expr <- so_bxsb_soupX@assays$RNA@counts[,so_bxsb_soupX$seurat_clusters==x]
  
  sum(clust_expr["Cd3d",]==1)/sum(clust_expr["Cd3d",]==0)
})
names(Cd3d_1over0) <- 0:25

#for each cluster calc ratio of # of cells with 1 count of Cd68 over # with 0 counts
Cd68_1over0 <- sapply(0:25, function(x) {
  clust_expr <- so_bxsb_soupX@assays$RNA@counts[,so_bxsb_soupX$seurat_clusters==x]
  
  sum(clust_expr["Cd3d",]==1)/sum(clust_expr["Cd68",]==0)
})
names(Cd68_1over0) <- 0:25

plot(Cd68_1over0, Cd3d_1over0)


so_bxsb_soupX$cellType <- NA
so_bxsb_soupX$cellType[so_bxsb_soupX$seurat_clusters %in% c("5","8")] <- "Myeloid"
so_bxsb_soupX$cellType[so_bxsb_soupX$seurat_clusters %in% c("4","7","16","18","22","23")] <- "T"
so_bxsb_soupX$cellType[so_bxsb_soupX$cellType %nin% c("Myeloid","T")] <- "Und"

#get cell barcodes of ones we markes as T, who have 1 count of Cd3d
bxsb_cd3d_1umi_idx <- which(so_bxsb@assays$RNA@counts["Cd3d",]==1)
bxsb_cd3d_1umi_cell_bcs <- colnames(so_bxsb)[bxsb_cd3d_1umi_idx]
bxsb_cd3d_1umi_cell_bcs <- substring(bxsb_cd3d_1umi_cell_bcs, 1, 16) #remove the "-1" at the end

#Cd3d = ENSMUSG00000032094
Cd3d_gene_idx <- which(mol_bxsb02_run06$genes=="ENSMUSG00000032094") #18108

sum(mol_bxsb02_run06$data$gene==Cd3d_gene_idx) #should equal total counts of Cd3d across cells in bxsb_run06
#plus any non-cells plus whatever we might have filtered out when creating the so_bxsb_soupX seurat object

cug_cd3d <- as.data.frame(mol_bxsb02_run06$data[mol_bxsb02_run06$data$gene==18108,])

cellNames_bxsb_run06 <- colnames(so_bxsb_soupX)
cellNames_bxsb_run06_no_suffix <- substring(cellNames_bxsb_run06, 1, 16) #remove the "-1" at the end
cellNames_bxsb_run06_Cd3d_no_suffix <- intersect(cellNames_bxsb_run06_no_suffix, cug_cd3d$cell)
cellNames_bxsb_run06_Cd3d <- paste0(cellNames_bxsb_run06_Cd3d_no_suffix, "-1") #add it back on

cug_cd3d$cellType <- NA
cug_cd3d$cellType <- sapply(cug_cd3d$cell, function(x) so_bxsb_soupX@meta.data[paste0(x, "-1"),]$cellType)

venn(list(bxsb_cd3d_1umi_cell_bcs, unique(cug_cd3d$cell)))
# ---------------------------------------------------------------------------------------
#Load molecule info for bxsb sample NZW_XSB_01 
mol_bxsb01_run05 <- read10xMolInfo("/Volumes/seq_hacohenlab1/phoover/rnaseq/Sequencing/lupusMouse/lupus_ms_05/NZW_XSB_01/outs/molecule_info.h5")
beep()


mol_bxsb01_run05$feature.type <- NULL
mol_bxsb01_run05$data$gem_group <- NULL #they're all 1
mol_bxsb01_run05$data$library <- NULL #they're also all 1

cug_bxsb01_run05 <- as.data.frame(mol_bxsb01_run05$data)
cellNames_bxsb01_run05 <- sort(unique(cug_bxsb01_run05$cell))

venn(list(cellNames_bxsb01_run05, cellNames_bxsb02_run06))
phyper(q = n.intersect(cellNames_bxsb01_run05, cellNames_bxsb02_run06),
       m = length(cellNames_bxsb01_run05), n = 737000 - length(cellNames_bxsb01_run05), k = length(cellNames_bxsb02_run06), lower.tail = FALSE)

umiCounts_bxsb01_run05 <- table(cug_bxsb01_run05$cell)

#concatentate c u and g
rownames(cug_bxsb01_run05) <- paste(cug_bxsb01_run05$cell, sprintf("%07d", cug_bxsb01_run05$umi), sprintf("%05d", cug_bxsb01_run05$gene), sep = "_")


a <- merge(cug_bxsb01_run05, as.data.frame(mol_bxsb02_run06$data), by = c("cell", "umi", "gene"), all = F)
beep()

# ---------------------------------------------------------------------------------------

mrl.bxsb_10X.folder <-"/Volumes/seq_hacohenlab1/phoover/rnaseq/Sequencing/lupusMouse/lupus_ms_05"
mrl.bxsb_analysis.folder <- "/Volumes/seq_hacohenlab1/phoover/rnaseq/analysis/sc_RNAseq/mouse/MP/Mouse_Seurat_Analysis/mrl_nzw_new_objects"
mrl.bxsb_metaData <- as.data.frame(fread(file.path(mrl.bxsb_10X.folder, "metric_summaries.txt")))
mrl.bxsb_sampleNames_mp <- mrl.bxsb_metaData$sample_mp #Mike's names
mrl.bxsb_sampleNames_djl <- mrl.bxsb_metaData$sample_djl #David's names
rownames(mrl.bxsb_metaData) <- mrl.bxsb_sampleNames_djl

sos_mrl.bxsb <- list()
for(i in 1:length(mrl.bxsb_sampleNames_mp)){
  message(mrl.bxsb_sampleNames_mp[i])
  countsData <- Read10X(file.path(mrl.bxsb_10X.folder, mrl.bxsb_sampleNames_mp[i], "outs/filtered_feature_bc_matrix"))
  so <- CreateSeuratObject(counts = countsData, project = mrl.bxsb_sampleNames_mp[i], min.cells = 3, min.features = 200)
  rm(countsData)
  so$percent.mt <- PercentageFeatureSet(so, pattern = "^mt-")
  so <- NormalizeData(so)
  so <- FindVariableFeatures(so)
  so <- ScaleData(so)
  so <- RunPCA(so)
  so <- RunUMAP(so, dims = 1:20)
  so <- FindNeighbors(so, dims = 1:20)
  so <- FindClusters(so, resolution = 0.1)
  
  sos_mrl.bxsb[[mrl.bxsb_sampleNames_djl[i]]] <- so
}
rm(i,so)

sos_mrl.bxsb_processed <- list()
for(i in (1:length(mrl.bxsb_sampleNames_mp))[-7]){ #there's no NZW_XSB_01_processed.rds, which is the 7th one
  sos_mrl.bxsb_processed[[mrl.bxsb_sampleNames_djl[i]]] <- readRDS(file.path(mrl.bxsb_analysis.folder, paste0(mrl.bxsb_sampleNames_mp[[i]], "_processed.rds")))
  }
rm(i)

#assign clusters as "00", "01", etc.
sos_mrl.bxsb_processed <- lapply(sos_mrl.bxsb_processed, function(x){
  x$cluster <- as.factor(sprintf("%02d", as.integer(x$seurat_clusters)-1))
  Idents(x) <- x$cluster
  x
})

plotFolder <- "~/Downloads/lupus_mouse_human/plots"
pdf(file.path(plotFolder, paste0("mrl_and_bxsb_umaps.pdf")), height = 6, width = 10)
for(sampleName in names(sos_mrl.bxsb)){
  p <- FeaturePlot(sos_mrl.bxsb[[sampleName]], features = c("Cd68", "Cd3d", "Cd19", "nFeature_RNA")) + plot_annotation(title = paste(sampleName, mrl.bxsb_metaData[sampleName,]$tissue.type), theme = theme(plot.title = element_text(size = 18)))
  print(p)
}
dev.off()

#same as above but using processed so's
pdf(file.path(plotFolder, paste0("mrl_and_bxsb_processed_umaps.pdf")), height = 6, width = 10)
for(sampleName in names(sos_mrl.bxsb_processed)){
  p <- FeaturePlot(sos_mrl.bxsb_processed[[sampleName]], features = c("Cd68", "Cd3d", "Cd19", "nFeature_RNA")) + plot_annotation(title = paste(sampleName, mrl.bxsb_metaData[sampleName,]$tissue.type), theme = theme(plot.title = element_text(size = 18)))
  print(p)
}
dev.off()

#same as above but print violin plots by Cluster intead of umap feature plots
#Do it for Counts and Normalized Data
for(slot in c("counts", "data")){
  pdf(file.path(plotFolder, paste0("mrl_and_bxsb_processed_vlns_", slot,".pdf")), height = 6, width = 10)
  for(sampleName in names(sos_mrl.bxsb_processed)){
    p <- VlnPlot(sos_mrl.bxsb_processed[[sampleName]], features = c("Cd68", "Cd3d", "Cd19"), slot = slot, ncol = 2) + plot_annotation(title = paste(sampleName, mrl.bxsb_metaData[sampleName,]$tissue.type), subtitle = slot, theme = theme(plot.title = element_text(size = 18))) 
    print(p)
  }
  dev.off()
}


rm(sampleName, p)

#look at average expression of various markers in each cluster of each sample

#get marker counts and normalized expr across clusters for each sample
markers_crude <- c(Myelo = "Cd68", T = "Cd3d", B = "Cd19")

#counts
mrl.bsxb_cluster_marker_avgs_counts <- list()
for(sampleName in names(sos_mrl.bxsb_processed)){
  so <- sos_mrl.bxsb_processed[[sampleName]]
  m <- aggregate(t(so@assays$RNA@counts[markers_crude, ]), by = list(so$cluster), mean)
  rownames(m) <- sprintf("%02d", 0:(nrow(m)-1))
  m[,1] <- NULL
  m <- round(m,4)
  mrl.bsxb_cluster_marker_avgs_counts[[sampleName]]  <- m
  rm(m)
}

#normalized
mrl.bsxb_cluster_marker_avgs_norm <- list()
for(sampleName in names(sos_mrl.bxsb_processed)){
  so <- sos_mrl.bxsb_processed[[sampleName]]
  m <- aggregate(t(so@assays$RNA@data[markers_crude, ]), by = list(so$cluster), mean)
  rownames(m) <- sprintf("%02d", 0:(nrow(m)-1))
  m[,1] <- NULL
  m <- round(m,4)
  mrl.bsxb_cluster_marker_avgs_norm[[sampleName]]  <- m
  rm(m)
}


#Crudely mark each cluster as Myel(oid), T, B or Und(etermined)
#based on normalized expression of Cd68, Cd3d, Cd19
#For each cluster, if highest expressed marker  has expression < cutoff, set type to Und
#else set it to the cell type corresponding to that marker
cutoff<- 0.6
for(sampleName in names(sos_mrl.bxsb_processed)){
  clusterMarkers_norm <- mrl.bsxb_cluster_marker_avgs_norm[[sampleName]]
  cellTypes <- sapply(1:nrow(clusterMarkers_norm), function(x){
    vals <- clusterMarkers_norm[x,]
    if(max(vals) < cutoff) cellType <- "Und"
    else cellType <-  names(markers_crude)[which.max(vals)]
  }
    )
  mrl.bsxb_cluster_marker_avgs_norm[[sampleName]]$cellType <- cellTypes
  
  so <- sos_mrl.bxsb_processed[[sampleName]]
  so$cellType <- sapply(so$cluster, function(x) mrl.bsxb_cluster_marker_avgs_norm[[sampleName]][x,]$cellType)
  sos_mrl.bxsb_processed[[sampleName]] <- so
}

#If contamination of Cd3d is coming from within each sample, we expect the
#avg counts of it in non-T clusters to be proportional
#to the total counts of Cd3d in the T clusters. And similarly for Cd68, Cd19
mrl.bsxb_inAndOut <- data.frame()
for(sampleName in names(sos_mrl.bxsb_processed)){
  so <- sos_mrl.bxsb_processed[[sampleName]]
  
  #total counts in correct cell types
  in_tot_Cd68 <- sum(so@assays$RNA@counts["Cd68", so$cellType == "Myelo"])
  in_tot_Cd3d <- sum(so@assays$RNA@counts["Cd3d", so$cellType == "T"])
  in_tot_Cd19 <- sum(so@assays$RNA@counts["Cd19", so$cellType == "B"])
  
  #total counts in incorrect cell types
  out_tot_Cd68 <- sum(so@assays$RNA@counts["Cd68", so$cellType != "Myelo"])
  out_tot_Cd3d <- sum(so@assays$RNA@counts["Cd3d", so$cellType != "T"])
  out_tot_Cd19 <- sum(so@assays$RNA@counts["Cd19", so$cellType != "B"])
  
  #avg counts in correct cell types
  in_mean_Cd68 <- mean(so@assays$RNA@counts["Cd68", so$cellType == "Myelo"])
  in_mean_Cd3d <- mean(so@assays$RNA@counts["Cd3d", so$cellType == "T"])
  in_mean_Cd19 <- mean(so@assays$RNA@counts["Cd19", so$cellType == "B"])
  
  #avg counts in incorrect cell types
  out_mean_Cd68 <- mean(so@assays$RNA@counts["Cd68", so$cellType != "Myelo"])
  out_mean_Cd3d <- mean(so@assays$RNA@counts["Cd3d", so$cellType != "T"])
  out_mean_Cd19 <- mean(so@assays$RNA@counts["Cd19", so$cellType != "B"])
 
  mrl.bsxb_inAndOut <- rbind(mrl.bsxb_inAndOut, data.frame(in_tot_Cd68, in_tot_Cd3d, in_tot_Cd19, out_tot_Cd68, out_tot_Cd3d, out_tot_Cd19, in_mean_Cd68, in_mean_Cd3d, in_mean_Cd19, out_mean_Cd68, out_mean_Cd3d, out_mean_Cd19))
  
}
rownames(mrl.bsxb_inAndOut) <- mrl.bxsb_sampleNames_djl[-7]

#Compare in and out across samples for each marker

#total out vs total in
plot(mrl.bsxb_inAndOut$in_tot_Cd68, mrl.bsxb_inAndOut$out_tot_Cd68, pch = 20)
text(mrl.bsxb_inAndOut$in_tot_Cd68, mrl.bsxb_inAndOut$out_tot_Cd68, mrl.bxsb_sampleNames_djl[-7])
summary(lm(out_tot_Cd68 ~ in_tot_Cd68, data = mrl.bsxb_inAndOut))

plot(mrl.bsxb_inAndOut$in_tot_Cd3d, mrl.bsxb_inAndOut$out_tot_Cd3d, pch = 20)
text(mrl.bsxb_inAndOut$in_tot_Cd3d, mrl.bsxb_inAndOut$out_tot_Cd3d, mrl.bxsb_sampleNames_djl[-7])
summary(lm(out_tot_Cd3d ~ in_tot_Cd3d, data = mrl.bsxb_inAndOut))

plot(mrl.bsxb_inAndOut$in_tot_Cd19, mrl.bsxb_inAndOut$out_tot_Cd19, pch = 20)
text(mrl.bsxb_inAndOut$in_tot_Cd19, mrl.bsxb_inAndOut$out_tot_Cd19, mrl.bxsb_sampleNames_djl[-7])
summary(lm(out_tot_Cd19 ~ in_tot_Cd19, data = mrl.bsxb_inAndOut))

#mean out vs total in
plot(mrl.bsxb_inAndOut$in_tot_Cd68, mrl.bsxb_inAndOut$out_mean_Cd68, pch = 20)
text(mrl.bsxb_inAndOut$in_tot_Cd68, mrl.bsxb_inAndOut$out_mean_Cd68, mrl.bxsb_sampleNames_djl[-7])
summary(lm(out_mean_Cd68 ~ in_tot_Cd68, data = mrl.bsxb_inAndOut))

plot(mrl.bsxb_inAndOut$in_tot_Cd3d, mrl.bsxb_inAndOut$out_mean_Cd3d, pch = 20)
text(mrl.bsxb_inAndOut$in_tot_Cd3d, mrl.bsxb_inAndOut$out_mean_Cd3d, mrl.bxsb_sampleNames_djl[-7])
summary(lm(out_mean_Cd3d ~ in_tot_Cd3d, data = mrl.bsxb_inAndOut))

plot(mrl.bsxb_inAndOut$in_tot_Cd19, mrl.bsxb_inAndOut$out_mean_Cd19, pch = 20)
text(mrl.bsxb_inAndOut$in_tot_Cd19, mrl.bsxb_inAndOut$out_mean_Cd19, mrl.bxsb_sampleNames_djl[-7])
summary(lm(out_mean_Cd19 ~ in_tot_Cd19, data = mrl.bsxb_inAndOut))

#mean out vs mean in
plot(mrl.bsxb_inAndOut$in_mean_Cd68, mrl.bsxb_inAndOut$out_mean_Cd68, pch = 20)
text(mrl.bsxb_inAndOut$in_mean_Cd68, mrl.bsxb_inAndOut$out_mean_Cd68, mrl.bxsb_sampleNames_djl[-7])
summary(lm(out_mean_Cd68 ~ in_mean_Cd68, data = mrl.bsxb_inAndOut))

plot(mrl.bsxb_inAndOut$in_mean_Cd3d, mrl.bsxb_inAndOut$out_mean_Cd3d, pch = 20)
text(mrl.bsxb_inAndOut$in_mean_Cd3d, mrl.bsxb_inAndOut$out_mean_Cd3d, mrl.bxsb_sampleNames_djl[-7])
summary(lm(out_mean_Cd3d ~ in_mean_Cd3d, data = mrl.bsxb_inAndOut))

plot(mrl.bsxb_inAndOut$in_mean_Cd19, mrl.bsxb_inAndOut$out_mean_Cd19, pch = 20)
text(mrl.bsxb_inAndOut$in_mean_Cd19, mrl.bsxb_inAndOut$out_mean_Cd19, mrl.bxsb_sampleNames_djl[-7])
summary(lm(out_mean_Cd19 ~ in_mean_Cd19, data = mrl.bsxb_inAndOut))


#See how the distribution of total counts per cell varies by sample and cell type
mrl.bxsb_tot_nCounts_by.sample.and.cellType <- lapply(sos_mrl.bxsb_processed, function(so) {
  ag <- round(aggregate_df(so$nCount_RNA, by = list(so$cellType), sum))
  names <- rownames(ag)
  ag <- ag[,1]
  names(ag) <- names
  
  ag
})

#fix mrl_01, which is missing Myelo
mrl.bxsb_tot_nCounts_by.sample.and.cellType$mrl_01 <- c(Myelo = 0, mrl.bxsb_tot_nCounts_by.sample.and.cellType$mrl_01)
mrl.bxsb_tot_nCounts_by.sample.and.cellType$mrl_01 <- mrl.bxsb_tot_nCounts_by.sample.and.cellType$mrl_01[c("B", "Myelo", "T", "Und")]
mrl.bxsb_tot_nCounts_by.sample.and.cellType <- as.data.frame(bind_rows(mrl.bxsb_tot_nCounts_by.sample.and.cellType))
rownames(mrl.bxsb_tot_nCounts_by.sample.and.cellType) <- names(sos_mrl.bxsb_processed)

mrl.bxsb_mean_nCounts_by.sample.and.cellType <- lapply(sos_mrl.bxsb_processed, function(so) {
  ag <- round(aggregate_df(so$nCount_RNA, by = list(so$cellType), mean))
  names <- rownames(ag)
  ag <- ag[,1]
  names(ag) <- names
  
  ag
})

#fix mrl_01, which is missing Myelo
mrl.bxsb_mean_nCounts_by.sample.and.cellType$mrl_01 <- c(Myelo = 0, mrl.bxsb_mean_nCounts_by.sample.and.cellType$mrl_01)
mrl.bxsb_mean_nCounts_by.sample.and.cellType$mrl_01 <- mrl.bxsb_mean_nCounts_by.sample.and.cellType$mrl_01[c("B", "Myelo", "T", "Und")]
mrl.bxsb_mean_nCounts_by.sample.and.cellType <- as.data.frame(bind_rows(mrl.bxsb_mean_nCounts_by.sample.and.cellType))
rownames(mrl.bxsb_mean_nCounts_by.sample.and.cellType) <- names(sos_mrl.bxsb_processed)

# ---------------------------------------------------------------------------------------
vars_doNotSave <- vars_listGlobal("so_")
vars_saveAllExcept(vars_doNotSave, "~/Downloads/lupus_mouse_human/lupus_mouse_human_except_so.RData")

#save the big objects separately
sapply(vars_doNotSave, function(x){
  message(paste0("Saving ", x,"..."))
  saveRDS(getVal(x), file.path("~/Downloads/NOBACKUP/NOBACKUP lupus_mouse_human", paste0(x, ".rds")))
})
beep()

