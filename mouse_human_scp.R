#mouse_human_scp.R

# INITIALIZE TERRA/GOOGLE CLOUD - RELATED VARIABLES --------------------------------------
terra_project <- Sys.getenv('WORKSPACE_NAMESPACE')
terra_workspace <- Sys.getenv('WORKSPACE_NAME')
terra_bucket <- Sys.getenv('WORKSPACE_BUCKET')
terra_R_folder <- glue("{terra_bucket}/R")

#Copy this script from my persistent disk to the workspace bucket
system(glue("gsutil cp R_scripts/mouse_human_scp.R {terra_R_folder}/R_scripts"),intern=TRUE)

if (FALSE){
  #Sync analysis files from my persistent disk to the workspace bucket
  system(glue("gsutil -m rsync -r analysis/ {terra_bucket}/analysis"), intern=TRUE)
  
  #Sync single cell portal objects from my persistent disk to the workspace bucket
  system(glue("gsutil -m rsync -r single_cell_portal {terra_bucket}/single_cell_portal"), intern=TRUE)
  
  #Sync R data objects from my persistent disk to the workspace bucket
  system(glue("gsutil -m rsync -r R_data  {terra_R_folder}/R_data"), intern=TRUE)
  
  #Sync core R scripts from my persistent disk to the workspace bucket 
  system(glue("gsutil -m rsync -r R_scripts/core  {terra_R_folder}/R_scripts/core"), intern=TRUE)
  
  
  
  #sync FROM bucket TO persistent disk
  #R_data
  system(glue("gsutil -m rsync -r {terra_R_folder}/R_data R_data/"), intern=TRUE)
  
  #R_scripts
  system(glue("gsutil -m rsync -r {terra_R_folder}/R_scripts R_scripts/"), intern=TRUE)
  
  #Joyce_Kang
  system(glue("gsutil -m rsync -r {terra_bucket}/Joyce_Kang Joyce_Kang/"), intern=TRUE)
  
  #regulons
  system(glue("gsutil -m rsync -r {terra_bucket}/regulons regulons/"), intern=TRUE)
}


# INITIALIZE--------------------------------------

core_folder <- "R_scripts/core"
rnaseqFolder <- core_folder # so code will work in Terra and on hacohenlab server
source(file.path(core_folder, "scRNAseq.R"))
project <- "lupus_mouse"

# CREATE FILES TO UPLOAD TO SINGLE CELL PORTAL--------------------------------------
# We'll have one study for mouse all, amp2 all, hm all, mouse RM, amp2 RM, and hm RM 

#mouse
so_mouse$sex <- "male"
so_mouse@meta.data[so_mouse$strain %in% c("nzbw", "mrl"), ]$sex <- "female"

meta.data_mouse <- so_mouse@meta.data
#change factors to character to prevent problems combining with human meta.data
for(i in 1:ncol(meta.data_mouse)){
  if(!is.numeric(meta.data_mouse[,i])) {
    meta.data_mouse[,i] <- as.character(meta.data_mouse[,i])
  }
}
meta.data_mouse <- meta.data_mouse %>% select(!c(seurat_clusters_old:RNA_snn_res.1.0, RNA_snn_res.1.2:RNA_snn_res.2.0)) #everything but these columns
meta.data_mouse <- meta.data_mouse %>% select(!c(nCount_RNA_preSoupX:nFeature_HTO, tissue)) #everything but these columns
meta.data_mouse <- meta.data_mouse %>% df_rename_column("sample", "Sample")
meta.data_mouse <- meta.data_mouse %>% dplyr::rename(nCount_RNA_preMerge = nCount_RNA, nFeature_RNA_preMerge = nFeature_RNA) 
meta.data_mouse <- meta.data_mouse %>% df_rename_column("DF.score", "doublet_score")
meta.data_mouse <- meta.data_mouse %>% rename_with(.cols = c(age,seurat_clusters:ISG.score), function(x){paste0("mouse_", x)}) 

meta.data_mouse$species <- "mouse"

colnames_common <- c("cellIdent", "species", "strain", "Sample", "technology", "sex", "nCount_RNA_preMerge", "nFeature_RNA_preMerge", "percent.mt", "S.Score", "G2M.Score", "Phase", "ccDiff.Score", "doublet_score")

meta.data_mouse <- meta.data_mouse %>% select(all_of(colnames_common), !all_of(colnames_common)) #put common columns before mouse only columns


#amp2
meta.data_amp2 <- so_amp2@meta.data

#Add leading 0 to seurat_clusters so it sorts correctly when changed to character
meta.data_amp2$seurat_clusters <- sprintf("%02d", as.integer(meta.data_amp2$seurat_clusters))

#change factors to character to prevent problems combining with mouse meta.data
for(i in 1:ncol(meta.data_amp2)){
  if(!is.numeric(meta.data_amp2[,i])) {
    meta.data_amp2[,i] <- as.character(meta.data_amp2[,i])
  }
}
rownames(meta.data_amp2) <- meta.data_amp2$cells
meta.data_amp2 <- meta.data_amp2 %>% select(!c(cells:nUMI, percent.mito.sub, nUMInonMT, doublet_threshold, doublet_classification))
meta.data_amp2 <- meta.data_amp2 %>% select(!c(AMP.ID))
meta.data_amp2 <- meta.data_amp2 %>% select(!c(Activity_old:sample.human))
meta.data_amp2 <- meta.data_amp2 %>% select(!c(uwotUMAP1:RNA_snn_res.1.75))
meta.data_amp2 <- meta.data_amp2 %>% rename_with(.cols = c(cell_type:Type, Age:seurat_clusters), function(x){paste0("amp_", x)}) 
meta.data_amp2 <- meta.data_amp2 %>% select(!c(mm_cor_maxScore_withISG:mm_cor_maxScore_noISG, C1:RM, mm_cor_pearson_amp2_scaled.test_pred, labels_Harm_species3samp0.5:labels_Harm_species2.5samp0.5))
meta.data_amp2 <- meta.data_amp2 %>% dplyr::rename(cellIdent = labels_Harm_species2.5samp0.5tech0.5) #to match mouse
meta.data_amp2 <- meta.data_amp2 %>% relocate(cellIdent) #move it to front
meta.data_amp2 <- meta.data_amp2 %>% relocate(mm_cor_pred_noISG, .before = mm_cor_spearman_amp2_pred) 
meta.data_amp2 <- meta.data_amp2 %>% dplyr::rename(mm_cor_pearson_pred = mm_cor_pred_noISG, mm_cor_spearman_pred = mm_cor_spearman_amp2_pred)
meta.data_amp2 <- meta.data_amp2 %>% dplyr::rename(Activity = Activity_new, Chronicity = Chronicity_new)
meta.data_amp2 <- meta.data_amp2 %>% relocate(technology) #move it to front   
meta.data_amp2 <- meta.data_amp2 %>% rename_with(.cols = mm_cor_pearson_pred:last_col(), function(x){paste0("amp_", x)}) 
meta.data_amp2 <- meta.data_amp2 %>% dplyr::rename(sex = Sex) #to match mouse and SCP requirements
meta.data_amp2$sex <- tolower(meta.data_amp2$sex) #to match mouse and SCP requirements
meta.data_amp2 <- meta.data_amp2 %>% select(all_of(colnames_common), !all_of(colnames_common)) #put common columns before amp only columns


#combine mouse and human

#First deal with common columns
meta.data_hm <- rbind(meta.data_mouse[,colnames_common], meta.data_amp2[,colnames_common])
meta.data_hm$NAME <- rownames(meta.data_hm)
meta.data_hm <- meta.data_hm %>% relocate(NAME) #move it to front   

#One more common colummn to add: RM clusters
meta.data_hm$clust_RM <- NA #only RMs have values
meta.data_hm[Cells(so_hm_RM), ]$clust_RM <- so_hm_RM$clust_RM #so_hm_RM$mycellIdent
meta.data_hm <- meta.data_hm %>% relocate(clust_RM, .after = cellIdent) #move it to front   

#add mouse only columns
colnames_mouseOnly <- setdiff(colnames(meta.data_mouse), colnames_common)
meta.data_mouseOnly <- rbind(meta.data_mouse[, colnames_mouseOnly], matrix(nrow = nrow(meta.data_amp2), ncol = length(colnames_mouseOnly), dimnames = list(rownames(meta.data_amp2), colnames_mouseOnly)))
meta.data_hm <- cbind(meta.data_hm, meta.data_mouseOnly)
rm(meta.data_mouseOnly)

#add human only columns
colnames_humanOnly <- setdiff(colnames(meta.data_amp2), colnames_common)
meta.data_humanOnly <- rbind(matrix(nrow = nrow(meta.data_mouse), ncol = length(colnames_humanOnly), dimnames = list(rownames(meta.data_mouse), colnames_humanOnly)), meta.data_amp2[, colnames_humanOnly])
meta.data_hm <- cbind(meta.data_hm, meta.data_humanOnly)
rm(meta.data_humanOnly)

#confirm that values match metadata from joyce's hm seurat object
all(rownames(meta.data_hm) == rownames(so_hm@meta.data))
all(meta.data_hm$technology == so_hm$technology)
all(meta.data_hm$cellIdent == so_hm$cellIdent)
all(meta.data_hm$clust_RM == so_hm$clust_RM)
# etc.

#The only columns that are different are nCount_RNA and nFeature_RNA, which
#were recalculated on the expression matrix after merging mouse and human
#Add these columns to metadata
meta.data_hm$nCount_RNA_postMerge <- meta.data_hm_joyce$nCount_RNA #save this
meta.data_hm$nFeature_RNA_postMerge <- meta.data_hm_joyce$nFeature_RNA
meta.data_hm <- meta.data_hm %>% relocate(nCount_RNA_postMerge, .after = nCount_RNA_preMerge) 
meta.data_hm <- meta.data_hm %>% relocate(nFeature_RNA_postMerge, .after = nFeature_RNA_preMerge) 

#replace meta data in Joyce's hm object with the full meta data
so_hm@meta.data <- meta.data_hm 
so_hm$cellIdent <- as.factor(so_hm$cellIdent)
Idents(so_hm) <- so_hm$cellIdent #make this the default grouping variable

#Also update the RM only hm object
so_hm_RM@meta.data <- so_hm@meta.data[Cells(so_hm_RM),]

#Look at issue where nFeatures vs nCounts looks weird post-merge (plot p2 below)
p1 <- FeatureScatter(so_hm, "nCount_RNA_preMerge", "nFeature_RNA_preMerge", group.by = "species", shuffle = T) + geom_abline(slope = 1)
p2 <- FeatureScatter(so_hm, "nCount_RNA_postMerge", "nFeature_RNA_postMerge", group.by = "species", shuffle = T) + geom_abline(slope = 1)
p3 <- FeatureScatter(so_hm, "nCount_RNA_preMerge", "nCount_RNA_postMerge", group.by = "species", shuffle = T) + geom_abline(slope = 1)
p4 <- FeatureScatter(so_hm, "nFeature_RNA_preMerge", "nFeature_RNA_postMerge", group.by = "species", shuffle = T) + geom_abline(slope = 1)
(p1+p2)/(p3+p4)
rm(p1,p2,p3,p4)

meta.data <- meta.data_hm
meta.data <- meta.data %>% rename_with(function(x){gsub(".", "_", x, fixed = T)}) #SCP doesn't allow periods in column names; replace with underscore

#add columns required by portal
meta.data$biosample_id <- meta.data$Sample
meta.data$donor_id <- meta.data$Sample
meta.data <- meta.data %>% dplyr::rename(Species=species) #we need to rename b/c SCP defines species differently; Species (capital S) is now our field; species (small s) for SCP
meta.data$species <- ifelse(meta.data$Species == "human", "NCBITaxon_9606", "NCBITaxon_10090") #captial S Species
meta.data$species__ontology_label <- ifelse(meta.data$Species == "human", "Homo sapiens", "Mus musculus") #captial S Species
meta.data$disease <- "MONDO_0005556"
meta.data$disease__ontology_label <- "lupus nephritis"
meta.data$organ <- "UBERON_0002113"
meta.data$organ__ontology_label <- "kidney"
meta.data$library_preparation_protocol <- "EFO_0008995"
meta.data$library_preparation_protocol__ontology_label <- "10x technology"
meta.data <- meta.data %>% relocate(biosample_id:donor_id, .after = NAME)

#SCP can't have more than one expression matrix containing the same cell,
#which is our situatin b/c the hm expression contains the same cells as amp2 and mouse.
#So we will add a copy of the metadata to itself with the cell names changed (just adding a prefix).
#We will use the original cell names for umap and expression for amp2 and mouse, and
# the adjusted cell names for umap and expression for hm

meta.data_dupe <- meta.data
meta.data_dupe$NAME <- paste0("hm_", meta.data_dupe$NAME)
rownames(meta.data_dupe) <- meta.data_dupe$NAME
meta.data <- rbind(meta.data, meta.data_dupe)

so_hm <- RenameCells(so_hm, add.cell.id = "hm") #so adjusted name will be used for hm umap and expression (automatically adds underscore)
rm(meta.data_dupe)
so_hm_RM <- RenameCells(so_hm_RM, add.cell.id = "hm")

colTypes <- unname(ifelse(sapply(meta.data, class) == "character", "group", "numeric"))
colTypes[1] <- "TYPE"

meta.data_export <- rbind(colTypes, meta.data) 
destPath <- "single_cell_portal/metadata.txt"
writeDataFrameToText(meta.data_export, destPath, rowNames = F)
gzip(destPath, overwrite = T)
rm(meta.data_export)


exprGroups <-  c("hm", "amp2", "mouse") 
subsets <-  c("all", "RM") 

#umaps
for(exprGroup in exprGroups){
  for(subsetName in subsets){
    if(subsetName == "all"){
      soVarName <- glue("so_{exprGroup}")
    } else{
      soVarName <- glue("so_{exprGroup}_{subsetName}")
    }
    if(exists(soVarName)){
      so <- getVal(soVarName)
  
      umap <- as.data.frame(Embeddings(so, reduction = "umap"))
      #actually, SCP changes layering of cells from biggest group to smallest, so smallest will
      #be on top. So shuffling data (umap or metadata) has no effect
      # set.seed(4765)
      # umap <- umap %>% sample_frac(1L) #shuffle cells in UMAP (no need to sync with metadata or expression)
      colnames(umap) <- c("X", "Y")
      umap <- round(umap, 4) #round coords to make file smaller
      umap$NAME <- rownames(umap)
      umap <- umap %>% relocate(NAME) #make NAME first
      
      umap_export <- rbind(c("TYPE", "numeric", "numeric"), umap)
      destFolder <- glue("single_cell_portal/{exprGroup}")
      dir_createIfNotExist(destFolder)
      destPath <- glue("{destFolder}/{exprGroup}_{subsetName}_umap.txt")
      writeDataFrameToText(umap_export, destPath, rowNames = F)
      gzip(destPath, overwrite = T)
      }
  }
}
rm(so, umap, umap_export, destFolder, destPath)

#expression
#export in matrix market format - 3 files for cellnames, gene EnsemblIDs & names, and expression
for(exprGroup in exprGroups){
  so <- getVal(glue("so_{exprGroup}"))
  
  #SCP requires raw counts and normalized expression
  #We will repeat the cell barcode and features files in those
  for(slotName in c("counts", "data")){  
    destFolder <- glue("single_cell_portal/{exprGroup}/{exprGroup}_{slotName}")
    dir_createIfNotExist(destFolder)
    
    #cell barcodes
    if(TRUE){
      destPath <- glue("{destFolder}/{exprGroup}_barcodes.tsv") 
      fwrite(list(Cells(so)), destPath)
      gzip(destPath, overwrite = T)
    }

    
    #features
    if(TRUE){
      destPath <- glue("{destFolder}/{exprGroup}_features.tsv") 
      fwrite(list(Features(so)), destPath)
      gzip(destPath, overwrite = T)
    }


    #expr matrix
    if(TRUE){
      destPath <- glue("{destFolder}/{exprGroup}_{slotName}.mtx") 
      writeMM(round(GetAssayData(so, slot = slotName),4), destPath)
      gzip(destPath, overwrite = T)
    }

    gc()
  }
  
}
rm(so, destFolder, destPath)

# REGULON ACTIVITY FROM YOCHAY --------------------------------------

#regulon activity for various TFs defined in C1-sick and C2_sick mice
#This is for all mouse cells...
#No, it is for all except the super young cells. Yochay sent a separate file for those
regact_C1sC2s_all <- data.frame(fread("regulons/C1-C2-regs.auc.csv.gz"), row.names = 1)
regNames <- grep("^C[12]_", colnames(regact_C1sC2s_all), value = T)
regact_C1sC2s_all <- regact_C1sC2s_all[,regNames] #reduce to those (gets rid of two columns)

regact_C1sC2s_superyoung <- data.frame(fread("regulons/C1-C2-regs.auc.superyoung.csv.gz"), row.names = 1)
regact_C1sC2s_superyoung <- regact_C1sC2s_superyoung[,regNames] #reduce to those 

regact_C1sC2s_all <- rbind(regact_C1sC2s_all, regact_C1sC2s_superyoung) #Add superyoung to the rest
regact_C1sC2s_all <- regact_C1sC2s_all[Cells(so_mouse),] #Put in proper order (same as in mouse object)
rm(regact_C1sC2s_superyoung)

regNames_split <- strsplit(regNames, ".", fixed = T)
regNames_split[[185]] <- c("C2_sick", "Hmga1.rs1")
regNames_split <- as.data.frame(t(as.data.frame(regNames_split)))
colnames(regNames_split) <- c("subset", "tf")
table(table(regNames_split$tf))
n.venn(regNames_split$tf[regNames_split$subset == "C1_sick"], regNames_split$tf[regNames_split$subset == "C2_sick"])
#70 69 63


regact_C1sC2s_all <- t(regact_C1sC2s_all)


exprGroup <- "mouse"
for(slotName in c("counts", "data")){  
  so <- getVal(glue("so_{exprGroup}"))
  destFolder <- glue("single_cell_portal/{exprGroup}/{exprGroup}_{slotName}")
  dir_createIfNotExist(destFolder)
  
  #cell barcodes
  #No change to cell barcodes
  
  #features
  #We need to append regulon names to gene names
  if(TRUE){
    destPath <- glue("{destFolder}/{exprGroup}_features.tsv") 
    # features_genesAndRegulons <- c(Features(so), paste0("REG__",regNames))
    #I don't know why Features(so) is throwing an error, so we'll just do it this way:
    features_genesAndRegulons <- c(rownames(so), paste0(".m.",regNames)) #m for mouse; I'll generalize this for humans later
    
    fwrite(list(features_genesAndRegulons), destPath)
    gzip(destPath, overwrite = T)
  }
  
  
  #expr matrix
  if(TRUE){
    destPath <- glue("{destFolder}/{exprGroup}_{slotName}.mtx") 
   
    expr_genesAndRegulons <- round(rbind(GetAssayData(so, slot = slotName), regact_C1sC2s_all),4)
    writeMM(expr_genesAndRegulons, destPath)
    gzip(destPath, overwrite = T)
  }
}
rm(destFolder, destPath, expr_genesAndRegulons)

