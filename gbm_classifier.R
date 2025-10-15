# Create gbm classifier on mouse data set to predict cluster identity

#So we can only use genes that will map to amp1 (amp2)

# INITIALIZE TERRA/GOOGLE CLOUD - RELATED VARIABLES --------------------------------------
terra_project <- Sys.getenv('WORKSPACE_NAMESPACE')
terra_workspace <- Sys.getenv('WORKSPACE_NAME')
terra_bucket <- Sys.getenv('WORKSPACE_BUCKET')
terra_R_folder <- glue("{terra_bucket}/R")

#Copy this script from my persistent disk to the workspace bucket
system(glue("gsutil cp R_scripts/gbm_classifier.R {terra_R_folder}/R_scripts"),intern=TRUE)

# INITIALIZE--------------------------------------
library(harmony)

core_folder <- "R_scripts/core"
rnaseqFolder <- core_folder # so code will work in Terra and on hacohenlab server
source(file.path(core_folder, "scRNAseq.R"))
project <- "lupus_mouse"

library(xgboost)

# XGBOOST TUTORIAL --------------------------------------
if(FALSE){
  data(agaricus.train, package='xgboost')
  data(agaricus.test, package='xgboost')
  tut_train <- agaricus.train
  tut_test <- agaricus.test
  
  tut_bst <- xgboost(data = tut_train$data,
                     label = tut_train$label,
                     max.depth = 2, eta = 1,
                     nthread = 2,
                     nrounds = 2,
                     objective = "binary:logistic",
                     eval_metric = "error")
  
  pred <- predict(bst, test$data)
  
  mean(abs(test$label - pred))
  mean((pred>0.5)!=test$label)
  
  tut_dtrain <- xgb.DMatrix(data = tut_train$data, label = tut_train$label)
  tut_dtest <- xgb.DMatrix(data = tut_test$data, label = tut_test$label)
  
  tut_bstDMatrix <- xgb.train(data = tut_dtrain,
                              max.depth = 2,
                              eta = 1,
                              nthread = 2,
                              nrounds = 2,
                              watchlist = list(train=tut_dtrain, test=tut_dtest),
                              objective = "binary:logistic",
                              eval_metric = "error",
                              eval_metric = "logloss",
                              verbose = 2)
  
  tut_train_pred <- predict(tut_bstDMatrix, tut_dtrain)
  tut_test_pred <- predict(tut_bstDMatrix, tut_dtest)
  
  #predictions of experiments
  pred_train <- lapply(bst, function(x) {
    z <- as.data.frame(lapply(x, function(y) predict(y, mouse_dtrain)))
    colnames(z) <- 1:10
    
    z
  })
  pred_test <- lapply(bst, function(x) {
    z <- as.data.frame(lapply(x, function(y) predict(y, mouse_dtest)))
    colnames(z) <- 1:10
    
    z
  })
  
  pred_train_abs_err <- list()
  for(max.depth in  1:8){
    pred_train_abs_err[[max.depth]] <- colMeans(abs(sweep(pred_train[[max.depth]], MARGIN = 1, STATS = (so_mouse_train$ClusterIdents=="res_mac"), FUN = "-")))
    
  }
  pred_train_abs_err <- as.data.frame(pred_train_abs_err)
  colnames(pred_train_abs_err) <- 1:8
  beep()
  
  pred_train_err <- list()
  for(max.depth in  1:8){
    pred_train_err[[max.depth]] <- colMeans((pred_train[[max.depth]]>0.5)!=(so_mouse_train$ClusterIdents=="res_mac"))
    
  }
  pred_train_err <- as.data.frame(pred_train_err)
  colnames(pred_train_err) <- 1:8
  
  pred_test_abs_err <- list()
  for(max.depth in  1:8){
    pred_test_abs_err[[max.depth]] <- colMeans(abs(sweep(pred_test[[max.depth]], MARGIN = 1, STATS = (so_mouse_test$ClusterIdents=="res_mac"), FUN = "-")))
    
  }
  pred_test_abs_err <- as.data.frame(pred_test_abs_err)
  colnames(pred_test_abs_err) <- 1:8
  
  pred_test_err <- list()
  for(max.depth in  1:8){
    pred_test_err[[max.depth]] <- colMeans((pred_test[[max.depth]]>0.5)!=(so_mouse_test$ClusterIdents=="res_mac"))
    
  }
  pred_test_err <- as.data.frame(pred_test_err)
  colnames(pred_test_err) <- 1:8
}



# DEFINE SOME CLASSIFIER VARS AND FUNCTIONS --------------------------------------
analysisFolder <- "analysis/classifier"
analysisStageFolder <- analysisFolder #we'll add a stage subfolder later if needed

clsfr_type <- "cor" #"gbm" #
clsfr_corMethod <- "spearman" #"pearson" #
clsfr_scaleMethod <- "test" #"training" #"none"

#function to make summary df of predictions
clsfr_calcPredSummary <- function(preds, setName, trueIdent, iFold = NULL, excl_classes){
  class_levels <- colnames(preds)
  if(!is.null(excl_classes)){ #classes whose scores we will ignore in making classifications
    class_levels <- setdiff(class_levels, excl_classes)
    preds <- preds[, class_levels]
  }
  
  if(is.null(iFold)) iFold <- 1 #use iFold if you want to keep track of stats across CV nFolds or the like
  pred_summary <- data.frame(setName = setName, iFold = iFold, prediction = as.factor(class_levels[rowWhichMaxes(preds)]),
                             trueIdent = trueIdent, row.names = rownames(preds))
  pred_summary$correct <- as.character(pred_summary$prediction) == as.character(pred_summary$trueIdent) #as.char to avoid any diffs in factor levels
  pred_summary$maxScore <- rowMaxes(preds)
  pred_summary$entropy <- apply(as.matrix(preds), 1, entropy)
  
  pred_summary
}

#function to create confusion matrix from prediction summary df, including totals and accuracies in the margins
clsfr_calcConfusionMatrix <- function(pred_summary){
  pred_summary$prediction <- factor(pred_summary$prediction, sort(unique(pred_summary$trueIdent))) #in case we excluded in any classes from predictions
  confMat <- table(pred_summary$prediction, pred_summary$trueIdent)
  diagVals <- diag(confMat)
  rowstats <- cbind(Total=rowSums(confMat), Accuracy=round(diagVals/rowSums(confMat),4))
  colstats <- rbind(Total=c(colSums(confMat),nrow(pred_summary), NA) , Accuracy=c(round(diagVals/colSums(confMat),4), NA, round(mean(pred_summary$correct),4))) 
  confMat <- cbind(confMat, rowstats)
  confMat <- rbind(confMat, colstats)
  
  confMat
}

clsfr_get_scores_gbm <- function(classifier, xgbData){
  scores <- round(predict(classifier, xgbData),6)
  scores <- matrix(scores, ncol = mouse_nClustIdents, byrow = T)
  colnames(scores) <- mouse_clustIdents_use
  rownames(scores) <- rownames(xgbData)
  
  scores
}

# LOAD AMP SEURAT OBJECT(S) --------------------------------------

sos_amp <- list()
amp1_use <- FALSE
if(amp1_use){
  #Load amp1 seurat object
  so <- readRDS("")
  sos_amp$amp1 <- so 
}

amp2_use <- TRUE
if(amp2_use){
  so <- readRDS("R_data/amp/so_amp2_2022-02-02.rds")
  
  amp_analysisFolder <- file.path("analysis", "amp")
  
  colnames(so@meta.data)
  
  pdf(file.path(amp_analysisFolder, "amp2_dimplots.pdf"), height = 8, width = 10)
  DimPlot(so, group.by = "seurat_clusters", label = T, shuffle = T)
  DimPlot(so, group.by = "cell_type", label = F, shuffle = T)
  DimPlot(so, group.by = "cell_type", label = F, shuffle = T, split.by = "cell_type", ncol = 2)
  dev.off()
  
  gene <- "JCHAIN"
  FeaturePlot(so, gene, order = T)
  
  countNonZero <- function(x) sum(x>0)
  sc_seurat_aggregate_vars(so, gene, "seurat_clusters", FUN = mean, include_n_and_r = F)
  aggregate(so@assays$RNA@counts[gene,]>0, by = list(so$cell_type, so$seurat_clusters), FUN = sum)
  
  sos_amp$amp2 <- so 
}
rm(so)


# DETERMINE GENES TO USE FOR CLASSIFIERS --------------------------------------

#Instead of using high var genes, use DEGs from the cellIdents, since that's what we want to learn
markers <- degs_cellIdent
  #mouse_markers_2022.03.16_noISGprolif
  #mouse_markers_varGenes_top2k_byRank_harm_strain
  #mouse_markers_varGenes_top2k_byRank_harm_strain_nopDC
clsfr_genes_mm <- sort(unique(markers$gene))
rm(markers)

#Get genes common between mouse and Amp phase 2, and use only those genes for training and prediction
library(homologene)
library(org.Mm.eg.db)

#Convert mouse and amp expression to equivalent mouse/human genes. 
clsfr_genes_m2h_map <- mouse2human(clsfr_genes_mm)
rm(clsfr_genes_mm)

#concat human and mouse gene names as useful unique id
clsfr_genes_m2h_map$hs_mm <- paste(clsfr_genes_m2h_map$humanGene, clsfr_genes_m2h_map$mouseGene, sep = "_")
clsfr_genes_mapped_unique_mm <- sort(unique(clsfr_genes_m2h_map$mouseGene))

clsfr_genes_m2h_map_common <- list()
clsfr_amp_data_inMouse_withDupes <- list()

#amp1
if(amp1_use){
  amp_genes_inMouse_hs <- sort(intersect(rownames(so_amp1), clsfr_genes_m2h_map$humanGene))
  amp_data_inMouse_hs <- so_amp1@assays$RNA@data[amp_genes_inMouse_hs,] #sort genes alphabetically
  
  clsfr_genes_m2h_map_common$amp1 <- clsfr_genes_m2h_map[clsfr_genes_m2h_map$humanGene %in% amp_genes_inMouse_hs, ]
  
  clsfr_amp_data_inMouse_withDupes$amp1 <- t(amp_data_inMouse_hs[clsfr_genes_m2h_map_common$amp1$humanGene,])
  colnames(clsfr_amp_data_inMouse_withDupes$amp1) <- clsfr_genes_m2h_map_common$amp1$hs_mm
  rm(amp_data_inMouse_hs)
}

#amp2
if(amp2_use){
  amp_genes_inMouse_hs <- sort(intersect(rownames(so_amp2), clsfr_genes_m2h_map$humanGene))
  amp_data_inMouse_hs <- so_amp2@assays$RNA@data[amp_genes_inMouse_hs,] #sort genes alphabetically
  
  clsfr_genes_m2h_map_common$amp2 <- clsfr_genes_m2h_map[clsfr_genes_m2h_map$humanGene %in% amp_genes_inMouse_hs, ]
  
  clsfr_amp_data_inMouse_withDupes$amp2 <- t(amp_data_inMouse_hs[clsfr_genes_m2h_map_common$amp2$humanGene,])
  colnames(clsfr_amp_data_inMouse_withDupes$amp2) <- clsfr_genes_m2h_map_common$amp2$hs_mm
  rm(amp_data_inMouse_hs)
}

# MAP MOUSE/HUMAN GENES USING JOYCE/ILYA'S CODE --------------------------------------
# Get list of ortholog pairs from biomart
if(FALSE) {
  biomart_ortho = get_ortho(rownames(so_mouse), rownames(so_amp2), 'mouse', 'human')
  #It took a while to run that, so save results that we can load
  writeDataFrameToText(biomart_ortho, "Joyce_Kang/biomart_ortho.txt")
  
}else {
  biomart_ortho <- data.frame(fread("Joyce_Kang/biomart_ortho.txt", header = T), row.names = 1)
}

n.unique(biomart_ortho$MGI.symbol)
n.unique(biomart_ortho$HGNC.symbol)

#Try NCBI HomoloGene
map = read.delim('Joyce_Kang/homologene.data.68.txt', sep = '\t', header = FALSE) 

## Filter to only include mouse (10090) and human (9606) genes
map = map[ map$V2 %in% c(10090, 9606), ]
map = map[, c('V1', 'V2', 'V4')]
colnames(map) = (c('num', 'species', 'symbol'))
map$species = ifelse(map$species == 10090, 'mouse', 'human')


## Go through and manually make mapping from mouse symbol to human symbol
homologene_ortho = tibble(
  MGI.symbol = character(),
  HGNC.symbol = character())

for (i in unique(map$num)) { # for each gene id #
  mouse_orthologs = map[map$species == 'mouse' & map$num == i, ]
  human_orthologs = map[map$species == 'human' & map$num == i, ]
  
  for (j in mouse_orthologs$symbol) {
    for (k in human_orthologs$symbol){
      homologene_ortho = add_row(homologene_ortho, tibble_row(MGI.symbol = j, HGNC.symbol = k))
    }
  }
}
rm(i, j, k, mouse_orthologs, human_orthologs)

length(unique(homologene_ortho$MGI.symbol)) # number of unique mouse genes
length(unique(homologene_ortho$HGNC.symbol)) # number of unique human genes

map_summary <- map %>% 
  group_by(num) %>%
  dplyr::summarise(n = n())
map_wide <- map %>% pivot_wider(names_from = species, values_from = symbol)

a <- map %>%
  dplyr::group_by(num, species) %>%
  dplyr::summarise(n = dplyr::n(), .groups = "drop") %>%
  dplyr::filter(n > 1L) 

# To be able to search for matching ortholog pairs, make a unique key for each pair
homologene_ortho = homologene_ortho %>% mutate(key = paste(HGNC.symbol, MGI.symbol, sep = '_'))
biomart_ortho = biomart_ortho %>% mutate(key = paste(HGNC.symbol, MGI.symbol, sep = '_'))

# Combine the two ortholog tables (union), and drop duplicates
union_mapping = rbind(homologene_ortho, biomart_ortho) %>% unique()
head(union_mapping)
nrow(union_mapping)

# How many pairs are present in biomart vs. homologene
union_mapping$present_in_biomart = ifelse(union_mapping$key %in% biomart_ortho$key, 'biomart_present', 'biomart_missing')
union_mapping$present_in_homologene = ifelse(union_mapping$key %in% homologene_ortho$key, 'homologene_present', 'homologene_missing')
union_mapping %>% sample_frac(1L) %>% head(4)
addmargins(table(union_mapping$present_in_biomart, union_mapping$present_in_homologene))

## Get variable genes in mouse dataset
mouse_vg = VariableFeatures(so_mouse)
length(mouse_vg)
sum(mouse_vg %in% union_mapping$MGI.symbol)
sum(mouse_vg %in% homologene_ortho$MGI.symbol)
sum(mouse_vg %in% biomart_ortho$MGI.symbol)
rm(mouse_vg)

sum(clsfr_genes_mm %in% union_mapping$MGI.symbol)
sum(clsfr_genes_mm %in% homologene_ortho$MGI.symbol)
sum(clsfr_genes_mm %in% biomart_ortho$MGI.symbol)

murine_human_exp = map_species(so_amp2@assays$RNA@data, clsfr_genes_mm, 
                               from='human', to='mouse', orthologs_table=union_mapping, round_fxn=identity)

humanized_mouse_exp = map_species(so_mouse@assays$RNA@data, rownames(ho@assays$RNA@counts), 
                                  from='mouse', to='human', orthologs_table=union_mapping, round_fxn=identity)

union_mapping_degs <- union_mapping %>% subset(MGI.symbol %in% clsfr_genes_mm)
union_mapping_degs_common <- union_mapping_degs %>% subset(HGNC.symbol %in% rownames(so_amp2))
clsfr_genes_mm <- sort(unique(union_mapping_degs_common$MGI.symbol))

#translate human counts to mouse gene names; We use counts to properly handle multi-mapping
#We will normalize below
clsfr_amp_counts_mm = map_species(so_amp2@assays$RNA@counts, clsfr_genes_mm, 
                               from='human', to='mouse', orthologs_table=union_mapping_degs_common, round_fxn=identity)
clsfr_amp_counts_mm <- t(clsfr_amp_counts_mm) #we will do all classification with cells x genes
#normalize
clsfr_amp_data_mm <- sweep(clsfr_amp_counts_mm, MARGIN = 1, STATS = rowSums(clsfr_amp_counts_mm), FUN = "/") * 1e6
clsfr_amp_data_mm <- logRound(clsfr_amp_data_mm)
rm(clsfr_amp_counts_mm)

# LOAD T CELL DATA SET --------------------------------------
# Run mouse multi-class classifier that was trained on myeloid cells on a set of T cells
# We hope that the max probability for these is significantly less than when tested on  myeloid cells

#load T cell seurat object (it's mrl only, kidney+blood)
so_mouse_mrl_T <- readRDS("R_data/LRA/mrl_kidney_young.sick_v03_kidney_blood.rds")

#unfortunately there may be one or more genes used in training the classifier that aren't in this seurat object.
#For now, let's just add those genes and assign them random values from the myeloid data
#Hopefully since there are only a few, it won't make much of a difference.
#Fortunately it's the same four genes for the mouse sets interesected with amp1 and amp2

# mouse_mrl_T_genes_missing <- setdiff(clsfr_genes_m2h_map_common[[clsfr_ampPhase]]$mouseGene, rownames(so_mouse_mrl_T))
mouse_mrl_T_counts <- t(so_mouse_mrl_T@assays$RNA@counts)
rm(so_mouse_mrl_T)
mouse_mrl_T_genes_missing <- setdiff(colnames(clsfr_amp_data_mm), colnames(mouse_mrl_T_counts))
mouse_mrl_T_nGenes_missing <- length(mouse_mrl_T_genes_missing)

if(length(mouse_mrl_T_genes_missing)>0) { #will be 0 if we already added the missing genes
  set.seed(4765)
  
  #Add missing genes to counts; Then we'll normalize
  mouse_mrl_T_expr_missing <- lapply(mouse_mrl_T_genes_missing, function(x) sample(so_mouse@assays$RNA@counts[x,], nrow(mouse_mrl_T_counts), replace = T))
  mouse_mrl_T_expr_missing <- unlist(mouse_mrl_T_expr_missing)
  mouse_mrl_T_expr_missing <- matrix(mouse_mrl_T_expr_missing, ncol = mouse_mrl_T_nGenes_missing, byrow = F)
  colnames(mouse_mrl_T_expr_missing) <- mouse_mrl_T_genes_missing
  
  # so_mouse_mrl_T@assays$RNA@data <- rbind(mouse_mrl_T_expr_missing, so_mouse_mrl_T@assays$RNA@data)
  # mouse_mrl_T_counts <- rbind(mouse_mrl_T_expr_missing, so_mouse_mrl_T@assays$RNA@data)
  mouse_mrl_T_counts <- cbind(mouse_mrl_T_counts, mouse_mrl_T_expr_missing)
  mouse_mrl_T_counts <- mouse_mrl_T_counts[,clsfr_genes_mm]
}
mouse_mrl_T_data <- sweep(mouse_mrl_T_counts, MARGIN = 1, STATS = rowSums(mouse_mrl_T_counts), FUN = "/") * 1e6
mouse_mrl_T_data <- logRound(mouse_mrl_T_data)

rm(mouse_mrl_T_expr_missing, mouse_mrl_T_nGenes_missing, mouse_mrl_T_counts)


# RUN COR OR GBM CLASSIFIER --------------------------------------

#break mouse into training and test with proportional representation from all clusters
library(caret)

clsfr_target_colName <- "cellIdent"
clsfr_target_vals_all <- so_mouse@meta.data[,clsfr_target_colName]
mouse_clustIdents <- levels(clsfr_target_vals_all)
mouse_clustIdents_exclude <-""  #"ISG"
mouse_clustIdents_use <- setdiff(mouse_clustIdents, mouse_clustIdents_exclude)
mouse_nClustIdents <- length(mouse_clustIdents_use)

clsfr_ampPhase <- "amp2" # "amp1" #
#note: final mouse and human expression will have a few duplicated rows b/c of many-to-many mouse/human mapping
# clsfr_genes_mm <- clsfr_genes_m2h_map_common[[clsfr_ampPhase]]$mouseGene 

# clsfr_genes_hs_mm <- clsfr_genes_m2h_map_common[[clsfr_ampPhase]]$hs_mm

#mouse (full training and test)
clsfr_counts <- t(so_mouse@assays$RNA@counts[clsfr_genes_mm,])
#normaize
clsfr_data <- sweep(clsfr_counts, MARGIN = 1, STATS = rowSums(clsfr_counts), FUN = "/") * 1e6
clsfr_data <- logRound(clsfr_data)
rm(clsfr_counts)

# colnames(clsfr_data) <- clsfr_genes_hs_mm

#mouse ISG and prolif
if(FALSE){
  mouse_ISGprolif_data <- t(so_mouse_myeloid_2022.03.16_ISGProlifOnly@assays$RNA@data[clsfr_genes_mm,])
  colnames(mouse_ISGprolif_data) <- clsfr_genes_hs_mm
}


clsfr_target_vals <- list()
clsfr_target_vals$train <- vector("character") #will be set below in loop
clsfr_target_vals$test <- vector("character") #will be set below in loop
# clsfr_target_vals$ISGprolif <- as.character(so_mouse_myeloid_2022.03.16_ISGProlifOnly$ClusterIdents_b)
clsfr_target_vals$T <- "T"
clsfr_target_vals[[clsfr_ampPhase]] <- as.character(if(clsfr_ampPhase=="amp1") Idents(so_amp1) else so_amp2$cell_type)

clsfr_setNames <- names(clsfr_target_vals)

if(clsfr_type=="gbm"){
  clsfr_xgbData <- list()
  clsfr_xgbData$train <- NA
  clsfr_xgbData$test <- NA
  # clsfr_xgbData$ISGprolif <- xgb.DMatrix(data = mouse_ISGprolif_data)
  clsfr_xgbData$T <- xgb.DMatrix(data = mouse_mrl_T_data)
  clsfr_xgbData[[clsfr_ampPhase]] <- xgb.DMatrix(data = clsfr_amp_data_inMouse_withDupes[[clsfr_ampPhase]]) 
}

#keep separate copies of results for AMP1/AMP2 genes and Cor/GBM classifiers
if(!exists("clsfr_pred_summary_by_clsfr")) clsfr_pred_summary_by_clsfr <- list()

clsfr_pred_summary <- list()

nFolds <- 5
set.seed(4765)
clsfr_folds <- createFolds(clsfr_target_vals_all, k=nFolds, returnTrain = T)
for(iFold in 1:nFolds){#
  message(paste("iFold =", iFold))
  clsfr_trainIndex <- clsfr_folds[[iFold]]
  
  so_mouse_train <- so_mouse[,clsfr_trainIndex]
  clsfr_target_vals$train <- clsfr_target_vals_all[clsfr_trainIndex]
  clsfr_data_train <- clsfr_data[clsfr_trainIndex,]
  if(clsfr_scaleMethod != "none") {
    if(clsfr_scaleMethod == "training"){ 
      #we will use these means and sds for scaling the test sets (mouse test, mosue T, amp)
      clsfr_scale_means_training <- colMeans(clsfr_data_train)
      clsfr_scale_sds_training <- colSDs(clsfr_data_train)
    }
    clsfr_data_train <- scale(clsfr_data_train)
  } #if "none", leave data unscaled

  
  so_mouse_test <- so_mouse[,-clsfr_trainIndex] #minus sign gives us all but
  clsfr_target_vals$test <- clsfr_target_vals_all[-clsfr_trainIndex]
  clsfr_data_test <- clsfr_data[-clsfr_trainIndex,]
  if(clsfr_scaleMethod == "training"){
    clsfr_data_test <- scale(clsfr_data_test, center = clsfr_scale_means_training, scale = clsfr_scale_sds_training)
   }else if(clsfr_scaleMethod == "test"){
     clsfr_data_test <- scale(clsfr_data_test)
  } #if "none", leave data unscaled
  
  
  #NOW TRAIN
  
  if(clsfr_type=="cor"){
    clsfr_name <- paste(clsfr_type, clsfr_corMethod, clsfr_ampPhase, sep = "_") #, "hvgTop2kByRank_DEGs_common"
    if(clsfr_scaleMethod != "none"){
      clsfr_name <- paste0(clsfr_name, "_scaled.", clsfr_scaleMethod)
    }
    #calculate centroids for each class
    idx <- which(clsfr_target_vals$train %in% mouse_clustIdents_use) #may exclude some clusts
    clsfr_clust_sigs <- as.matrix(t(aggregate_df(clsfr_data_train[idx,], by=list(droplevels(clsfr_target_vals$train[idx])), FUN=mean)))
    rm(idx)

  }else if(clsfr_type=="gbm"){
    clsfr_xgbData$train <- xgb.DMatrix(data = clsfr_data_train, label=as.integer(clsfr_target_vals$train)-1)
    clsfr_xgbData$test <- xgb.DMatrix(data = clsfr_data_test, label=as.integer(clsfr_target_vals$test)-1)
    watchlist <- list(train = clsfr_xgbData$train, test = clsfr_xgbData$test)
    
    clsfr_eta <- 0.1
    clsfr_max.depth <- 1
    clsfr_nrounds <- 500
    
    clsfr_name <- paste(clsfr_type, "hvgTop2kByRank_DEGs_common", clsfr_ampPhase, clsfr_eta, clsfr_max.depth, clsfr_nrounds, sep = "_") #, "fold", iFold, 
    
    clsfr_xgb_model <-  NULL  #classifier (set to a previously trained model to resume training starting with that)
    
    start_time <- Sys.time()
    message(start_time)
    classifier <- xgb.train(data=clsfr_xgbData$train,
                            max.depth = clsfr_max.depth,
                            eta = clsfr_eta,
                            nthread = 2,
                            nrounds = clsfr_nrounds,
                            watchlist=watchlist, 
                            objective = "multi:softprob", #"multi:softmax",  #"binary:logistic"
                            eval.metric = "mlogloss", eval.metric = "auc", eval.metric = "merror",
                            num_class = mouse_nClustIdents,
                            xgb_model = clsfr_xgb_model,
                            early_stopping_rounds = 20,
                            maximize = FALSE,
                            verbose = 2)
    message(Sys.time() - start_time)
    rm(start_time)

    mouse_clsfrs_gbm_all[[clsfr_name]] <- classifier
    
    plot(tail(classifier$evaluation_log$test_merror,1000), cex=0.5, pch=20)
    
    
  }
  
  #NOW TEST
  clsfr_scores <- list()
  
  if(clsfr_type=="cor"){
    clsfr_scores$train <- round(cor(as.matrix(t(clsfr_data_train)), clsfr_clust_sigs, method = clsfr_corMethod, use = "complete.obs"),6) #train
    clsfr_scores$test <- round(cor(as.matrix(t(clsfr_data_test)), clsfr_clust_sigs, method = clsfr_corMethod, use = "complete.obs"),6) #test

    #T
    if(clsfr_scaleMethod == "training"){
      #center and scale based on training data
      T_data <- scale(mouse_mrl_T_data, center = clsfr_scale_means_training, scale = clsfr_scale_sds_training)
    } else if(clsfr_scaleMethod == "test"){
      #center and scale based on this data
      T_data <- scale(mouse_mrl_T_data)
    } else T_data <- mouse_mrl_T_data #unscaled
    
    clsfr_scores$T <- round(cor(as.matrix(t(T_data)), clsfr_clust_sigs, method = clsfr_corMethod, use = "complete.obs"),6) #need to use complete.na or genes that are all 0's will cause all NAs
    rm(T_data)
    
    #now predict on amp1 or amp2
    if(clsfr_scaleMethod == "training"){
      #center and scale based on training data
      amp_data <- scale(clsfr_amp_data_mm, center = clsfr_scale_means_training, scale = clsfr_scale_sds_training)
    } else if(clsfr_scaleMethod == "test"){
      #center and scale based on this data
      amp_data <- scale(clsfr_amp_data_mm)
    } else amp_data <- clsfr_amp_data_mm #unscaled
    
    clsfr_scores[[clsfr_ampPhase]] <- round(cor(as.matrix(t(amp_data)), clsfr_clust_sigs, method = clsfr_corMethod, use = "complete.obs"),6) #need to use complete.na or genes that are all 0's will cause all NAs
    rm(amp_data)

    clsfr_pred_summary_oneFold <- lapply(clsfr_setNames, function(x) clsfr_calcPredSummary(clsfr_scores[[x]], setName = x, iFold = iFold, trueIdent = clsfr_target_vals[[x]], excl_classes = "ISG"))
    names(clsfr_pred_summary_oneFold) <- clsfr_setNames
    
    clsfr_pred_summary[[iFold]] <- bind_rows(clsfr_pred_summary_oneFold)
    rm(clsfr_pred_summary_oneFold)
    
    if(FALSE){
      mouse_cor_accuracy <- round(mean(clsfr_pred_summary$correct),4) #overall test accuracy
      
      #test confusion matrix
      clsfr_calcConfusionMatrix(clsfr_pred_summary)
      
      pdf("~/Downloads/mouse_boxplots_cor_maxScore&Entropy_by_true_class.pdf", width = 10, height = 7)
      boxplot(clsfr_summary_all$maxScore ~ clsfr_summary_all$trueIdent,
              main = "Max Corr. Score of Predicted Class by True Class \n HVG=top 2k by Rank;genes = DEGs")
      
      boxplot(clsfr_summary_all$entropy ~ clsfr_summary_all$trueIdent,
              main = "Entropy of Corr. Score by True Class \n HVG=top 2k by Rank;genes = DEGs")
      
      dev.off()
    }
    
  
    }else if(clsfr_type=="gbm"){
    clsfr_scores <- lapply(clsfr_setNames, function(x) clsfr_get_scores_gbm(classifier, clsfr_xgbData[[x]]))
    names(clsfr_scores) <- clsfr_setNames
    
    clsfr_pred_summary_oneFold <- lapply(clsfr_setNames, function(x) clsfr_calcPredSummary(clsfr_scores[[x]], setName = x, iFold = iFold, trueIdent = clsfr_target_vals[[x]]))
    names(clsfr_pred_summary_oneFold) <- clsfr_setNames
    
    clsfr_pred_summary[[iFold]] <- bind_rows(clsfr_pred_summary_oneFold)
    rm(clsfr_pred_summary_oneFold)
  
  }
}
#beep()

# CALC CLASSIFIER SUMMARY INFO--------------------------------------

#Combine summary info across nFolds
clsfr_pred_summary <- bind_rows(clsfr_pred_summary)

clsfr_pred_summary_by_clsfr[[clsfr_name]] <- clsfr_pred_summary #save results of this classifier

#accuracy of test set for each fold
idx <- clsfr_pred_summary$setName=="test"
clsfr_fold_means <- aggregate(clsfr_pred_summary$correct[idx], by=list(clsfr_pred_summary$iFold[idx]), FUN=mean)$x
rm(idx)

#accuracy for each set
aggregate(clsfr_pred_summary$correct, by = list(clsfr_pred_summary$setName), FUN = mean)

#confusion matrix for test set
clsfr_confusion <- clsfr_calcConfusionMatrix(droplevels(clsfr_pred_summary[clsfr_pred_summary$setName=="test",]))
writeDataFrameToText(clsfr_confusion,glue("analysis/classifier/{clsfr_name}_confusion_test.txt"))

# SAVE AMP PREDICTIONS IN SOS --------------------------------------
if(FALSE){ #2022-09-01 restore this later if necessary
  #Save copies of the predictions for convenience
  #mcps = mosue_clsfr_pred_summary
  #and just take first fold since there's so little variation and we don't need all those
  #repeated predicitons (though it would be good to see how much they vary between folds)
  mcps_cor_amp1 <- subset(clsfr_pred_summary_by_clsfr$cor_spearman_hvgTop2kByRank_DEGs_common_amp1, iFold ==1)
  mcps_cor_amp1$type <- "cor"; mcps_cor_amp1$ampPhase <- "amp1"
  mcps_cor_amp2 <- subset(clsfr_pred_summary_by_clsfr$cor_spearman_hvgTop2kByRank_DEGs_common_amp2, iFold ==1)
  mcps_cor_amp2$type <- "cor"; mcps_cor_amp1$ampPhase <- "amp2"
  mcps_gbm_amp1 <- subset(clsfr_pred_summary_by_clsfr$gbm_hvgTop2kByRank_DEGs_common_amp1_0.1_1_500, iFold ==1)
  mcps_cor_amp1$type <- "gbm"; mcps_cor_amp1$ampPhase <- "amp1"
  mcps_gbm_amp2 <- subset(clsfr_pred_summary_by_clsfr$gbm_hvgTop2kByRank_DEGs_common_amp2_0.1_1_500, iFold ==1)
  mcps_cor_amp1$type <- "gbm"; mcps_cor_amp1$ampPhase <- "amp2"
}

clfr_maxScore_colName <- glue("mm_{clsfr_name}_maxScore")
clfr_pred_colName <- glue("mm_{clsfr_name}_pred")
clfr_score_colNames <- glue("mm_{clsfr_name}_{cellIdents}")

so <- so_amp2 #sos_amp[[clsfr_ampPhase]]
# just take first fold since there's so little variation and we don't need all those
mcps <- subset(clsfr_pred_summary, iFold == 1 & setName == clsfr_ampPhase)  #mcps = mouse_clsfr_pred_summary
# mcps$type <- clsfr_type
# mcps$ampPhase <- clsfr_ampPhase
so@meta.data[, clfr_maxScore_colName] <- mcps$maxScore
so@meta.data[, clfr_pred_colName] <- mcps$prediction

#add raw scores to amp object

a <- clsfr_scores[[clsfr_ampPhase]]
colnames(a) <- clfr_score_colNames
so@meta.data <- cbind(so@meta.data, a)
rm(a)

VlnPlot(so, features = cellIdents, group.by = "seurat_clusters", pt.size = 0, same.y.lims = T)
FeaturePlot(so, features = cellIdents)

sc_seurat_aggregate_vars(so, cellIdents, "seurat_clusters", FUN = mean, include_n_and_r = F)
sos_amp[[clsfr_ampPhase]] <- so
rm(so, mcps)

if(FALSE){
  #save amp predictions in their so's, so we can do Dim and Feature Plots
  so_amp1$mm_cor_maxScore  <- mcps_cor_amp1$maxScore[mcps_cor_amp1$setName=="amp1"]
  so_amp1$mm_cor_pred <- mcps_cor_amp1$prediction[mcps_cor_amp1$setName=="amp1"]
  
  so_amp2$mm_cor_maxScore  <- mcps_cor_amp2$maxScore[mcps_cor_amp2$setName=="amp2"]
  so_amp2$mm_cor_pred <- mcps_cor_amp2$prediction[mcps_cor_amp2$setName=="amp2"]
  
  so_amp1$mm_gbm_maxScore  <- mcps_gbm_amp1$maxScore[mcps_gbm_amp1$setName=="amp1"]
  so_amp1$mm_gbm_pred <- mcps_gbm_amp1$prediction[mcps_gbm_amp1$setName=="amp1"]
  
  so_amp2$mm_gbm_maxScore  <- mcps_gbm_amp2$maxScore[mcps_gbm_amp2$setName=="amp2"]
  so_amp2$mm_gbm_pred <- mcps_gbm_amp2$prediction[mcps_gbm_amp2$setName=="amp2"]
}





clsfr_names <- names(clsfr_pred_summary_by_clsfr)

# See how predictions vary across nFolds on the same prediction set --------------------------------------
#

# a <- lapply(1:nFolds, function(x) clsfr_pred_summary$[clsfr_pred_summary$setName == "test" & , ]

a <- data.frame(pearson = mouse_clsfrs_pearson_fold_means_pearson,
                spearman = mouse_clsfrs_pearson_fold_means_spearman)
pdf("~/Downloads/mouse_cor_clsfr_accuracy_spearman_vs_pearson.pdf", width = 10, height = 7)
ggplot(a) + geom_point(aes(x=`pearson`, y=`spearman`)) +
  geom_abline(slope = 1, intercept = 0) +
  geom_vline(xintercept = mean(a$pearson), color = "red") +
  geom_hline(yintercept = mean(a$spearman), color = "red") +
  xlim(0.7, 1) + ylim(0.7,1) + labs(title = "Mouse cluster correlation accuracy on 5-fold split\nSpearman vs. Pearson")
dev.off()
rm(a)

# BINARY PREDICTION --------------------------------------

#predict and transform numbers (0 - n-1) back to mouse_clustIdents_use
if(FALSE){
  so_mouse_train$pred_multi_clust_common <- mouse_clustIdents_use[predict(classifier, clsfr_gbm_dtrain_common$T)+1]
  so_mouse_test$pred_multi_clust_common <- mouse_clustIdents_use[predict(classifier, clsfr_gbm_dtest_common$T)+1]
  
  so_mouse$pred_multi_clust_common <- NA
  so_mouse$pred_multi_clust_common[clsfr_trainIndex] <- so_mouse_train$pred_multi_clust_common
  so_mouse$pred_multi_clust_common[-clsfr_trainIndex] <- so_mouse_test$pred_multi_clust_common
  
  mean(so_mouse_train$pred_multi_clust_common==clsfr_target_vals$train)
  mean(so_mouse_test$pred_multi_clust_common==clsfr_target_vals$test)
  writeClipboard(table(so_mouse_test$pred_multi_clust_common, clsfr_target_vals$test)) 
}

# MULTICLASS PREDICTION --------------------------------------

#How was of the test accuracy of the classifier:

#by strain?
clsfr_testAccuracy_byStrain <- lapply(clsfr_names, function(x) {
  clsfr_pred_summary <- clsfr_pred_summary_by_clsfr[[x]]
  tableRates(so_mouse$strain, clsfr_pred_summary$correct[clsfr_pred_summary$setName=="test"], MARGIN = 1)
})
names(clsfr_testAccuracy_byStrain) <- clsfr_names


#by target class?
clsfr_testAccuracy_byTargetClass <- lapply(clsfr_names, function(x) {
  clsfr_pred_summary <- clsfr_pred_summary_by_clsfr[[x]]
  tableRates(clsfr_pred_summary$trueIdent, clsfr_pred_summary$correct, MARGIN = 1)
})
names(clsfr_testAccuracy_byTargetClass) <- clsfr_names

boxplot(clsfr_pred_summary$maxScore ~ clsfr_pred_summary$correct, ylim = c(0,1)) # + clsfr_pred_summary$trueIdent

#Let's see how many of each cluster's DEGs are in the High Var Gene set or not. We
#might want to adjust the HVGs to include these.
markers <- mouse_markers_varGenes_top2k_byRank_harm_strain
table(markers$isHVG, markers$cluster,markers$avg_log2FC>0)

# -----------------------------------------------------------------------------------
#See how percent correct increases as we increase min. threshold for maxScore

quantiles_by <- 0.01
quantiles_seq <- seq(0,1,quantiles_by)
quantiles <- quantile(clsfr_pred_summary$maxScore, quantiles_seq)
quantiles_n <- length(quantiles_seq)

a <- sapply(1:(quantiles_n -1), function(x) mean(clsfr_pred_summary$correct[clsfr_pred_summary$maxScore>quantiles[x] & clsfr_pred_summary$maxScore<=quantiles[x+1]]))

plot(quantiles[-1], a, pch=20, cex=0.3, ylim=c(0,1))
lines(quantiles[-1], a)

clsfr_pred_summary$quantile <- sapply(clsfr_pred_summary$maxScore, function(x) mean(clsfr_pred_summary$maxScore<=x))
a <- sapply(clsfr_pred_summary$quantile, function(x) mean(clsfr_pred_summary$correct[clsfr_pred_summary$quantile<=x]))

#what fraction of  cells are retained at different thresholds?
clsfr_fractionAboveThreshold <- function(maxScores){
  sapply(quantiles_seq, function(x) mean(maxScores>=x)) #quantiles
}
#test-correct
a <- clsfr_fractionAboveThreshold(clsfr_pred_summary$maxScore[clsfr_pred_summary$correct])

plot(quantiles, a, pch=20, cex=0.3, ylim=c(0,1))
lines(quantiles, a, pch=20, cex=0.3, ylim=c(0,1))
#test-incorrect
a <- clsfr_fractionAboveThreshold(clsfr_pred_summary$maxScore[!clsfr_pred_summary$correct])
lines(quantiles, a, pch=20, cex=0.3, ylim=c(0,1), col ="blue")
#T cells
a <- clsfr_fractionAboveThreshold(clsfr_summary_T$maxScore)
lines(quantiles, a, pch=20, cex=0.3, ylim=c(0,1), col ="green")
# a <- clsfr_fractionAboveThreshold(clsfr_summary_train$maxScore[clsfr_summary_train$correct])
# lines(quantiles, a, pch=20, cex=0.3, ylim=c(0,1), col ="red")
abline(v=0.5) #0.786
abline(h=mean(clsfr_pred_summary$maxScore[clsfr_pred_summary$correct]>=0.5), col = "black") #0.649
abline(h=mean(clsfr_pred_summary$maxScore[!clsfr_pred_summary$correct]>=0.5), col = "blue") #0.070
abline(h=mean(clsfr_summary_T$maxScore>=0.5), col = "green")

#make plots of fraction of cells retained vs. max score threshold
clsfr_quantile_df <- function(mcps, quantiles_seq=quantiles_seq, clsfr_type){
  aa_wide <- data.frame(maxScoreThreshold = quantiles_seq, 
                   test_correct = clsfr_fractionAboveThreshold(mcps$maxScore[mcps$setName == "test" & mcps$correct]),
                   test_incorrect = clsfr_fractionAboveThreshold(mcps$maxScore[mcps$setName == "test" & !mcps$correct]),
                   # ISGandProlif = clsfr_fractionAboveThreshold(mcps$maxScore[mcps$setName == "ISGprolif"]),
                   Tcells = clsfr_fractionAboveThreshold(mcps$maxScore[mcps$setName == "T"]),
                   amp2 = clsfr_fractionAboveThreshold(mcps$maxScore[mcps$setName == clsfr_ampPhase]),
                   type = clsfr_type)
  
 aa_narrow <-  gather(data = aa_wide, key = "predictionSet", value = "fractionRetained", -c(maxScoreThreshold, type))
 aa_narrow$predictionSet <- factor(aa_narrow$predictionSet, levels = c("test_correct", "test_incorrect", "Tcells", clsfr_ampPhase)) #, "ISGProlif"
 
 aa_narrow
}

aa_cor_amp2 <- clsfr_quantile_df(clsfr_pred_summary, quantiles_seq = quantiles_seq, clsfr_type = "cor")
# aa <- data.frame(maxScoreThreshold = quantiles_seq, 
#                           test_correct = clsfr_fractionAboveThreshold(clsfr_pred_summary$maxScore[clsfr_pred_summary$setName == "test" & clsfr_pred_summary$correct]),
#                           test_incorrect = clsfr_fractionAboveThreshold(clsfr_pred_summary$maxScore[clsfr_pred_summary$setName == "test" & !clsfr_pred_summary$correct]),
#                           # ISGandProlif = clsfr_fractionAboveThreshold(clsfr_pred_summary$maxScore[clsfr_pred_summary$setName == "ISGprolif"]),
#                           Tcells = clsfr_fractionAboveThreshold(clsfr_pred_summary$maxScore[clsfr_pred_summary$setName == "T"]),
#                           amp2 = clsfr_fractionAboveThreshold(clsfr_pred_summary$maxScore[clsfr_pred_summary$setName == "amp1"]),
#                           type = "cor")

# aa <- gather(data = aa_cor_amp2a, key = "predictionSet", value = "fractionRetained", -c(maxScoreThreshold, type))
# aa$predictionSet <- factor(aa$predictionSet, levels = c("test_correct", "test_incorrect", "ISGandProlif", "Tcells", "amp1"))

minrow_cor_amp2 <- aa_cor_amp2[which.max(aa_cor_amp2$test_correct - aa_cor_amp2$test_incorrect),]

gg_cor_amp2 <- ggplot(aa_cor_amp2, aes(x = maxScoreThreshold, y = fractionRetained)) + geom_line(aes(color = predictionSet, linetype = type)) +
  ggtitle(glue("{clsfr_name}\nFraction of cells retained vs. max Score threshold")) +
  scale_color_manual(values = c("blue", "red", "green", "purple", "orange")) +
  xlim(c(0,1)) #+
  # geom_vline(aes(xintercept = minrow_cor_amp2$maxScoreThreshold), color =  "black", linetype="dashed") + 
  # geom_hline(aes(yintercept = minrow_cor_amp2$test_correct), color = "blue", linetype="dashed") +
  # geom_hline(aes(yintercept = minrow_cor_amp2$test_incorrect), color = "red", linetype="dashed") +
  # geom_hline(aes(yintercept = minrow_cor_amp2$ISGandProlif), color = "green", linetype="dashed") +
  # geom_hline(aes(yintercept = minrow_cor_amp2$Tcells), color = "purple", linetype="dashed") +
  # geom_hline(aes(yintercept = minrow_cor_amp2$amp1), color = "orange", linetype="dashed")

aa_gbm_amp2 <- data.frame(maxScoreThreshold = quantiles_seq, 
                     test_correct = clsfr_fractionAboveThreshold(clsfr_pred_summary$maxScore[clsfr_pred_summary$correct]),
                     test_incorrect = clsfr_fractionAboveThreshold(clsfr_pred_summary$maxScore[!clsfr_pred_summary$correct]),
                     Tcells = clsfr_fractionAboveThreshold(clsfr_summary_T$maxScore),
                     amp2 = clsfr_fractionAboveThreshold(so_amp1@meta.data$maxScore_gbm),
                     type = "gbm")

aa <- gather(data = aa_gbm_amp2, key = "predictionSet", value = "fractionRetained", -c(maxScoreThreshold, type))
aa$predictionSet <- factor(aa$predictionSet, levels = c("test_correct", "test_incorrect", "Tcells", "amp1"))

minrow_gbm <- aa_gbm_amp2[which.max(aa_gbm_amp2$test_correct - aa_gbm_amp2$test_incorrect),]

gg_gbm <- ggplot(aa, aes(x = maxScoreThreshold, y = fractionRetained)) + geom_line(aes(color = predictionSet, linetype = type)) +
  ggtitle("GBM Classifier on Mouse\nFraction of cells retained vs. max Score threshold") +
  scale_color_manual(values = c("blue", "red", "green", "purple")) +
  xlim(c(0,1)) +
  geom_vline(aes(xintercept = minrow_gbm$maxScoreThreshold), color =  "black", linetype="dashed") + 
  geom_hline(aes(yintercept = minrow_gbm$test_correct), color = "blue", linetype="dashed") +
  geom_hline(aes(yintercept = minrow_gbm$test_incorrect), color = "red", linetype="dashed") +
  geom_hline(aes(yintercept = minrow_gbm$Tcells), color = "green", linetype="dashed") +
  geom_hline(aes(yintercept = minrow_cor_amp2$amp1), color = "purple", linetype="dashed")

pdf(file.path(analysisStageFolder, glue("{clsfr_name}_fracRetained_vs_thresh.pdf")), width = 10, height = 4)
plot_grid(gg_cor_amp2) #, gg_gbm
dev.off()


clsfr_summary_test_sort <- clsfr_pred_summary[order(clsfr_pred_summary$maxScore, decreasing = T),]
plot(clsfr_summary_test_sort$maxScore, cummean(clsfr_summary_test_sort$correct), pch=20, cex=0.3, ylim=c(0,1))



#gbm
amp1_dtest_common <- xgb.DMatrix(data = t(amp1_data_inMouse_withDupes))
clsfr_scores_gbm_amp1 <- round(predict(classifier, amp1_dtest_common),6)
clsfr_scores_gbm_amp1 <- matrix(clsfr_scores_gbm_amp1, ncol = mouse_nClustIdents, byrow = T)
rownames(clsfr_scores_gbm_amp1) <- colnames(so_amp1)
colnames(clsfr_scores_gbm_amp1) <- mouse_clustIdents_use
clsfr_pred_summary_gbm_amp1 <- clsfr_calcPredSummary(clsfr_scores_gbm_amp1, setName = "amp1", trueIdent = NA, iFold = 1)
clsfr_pred_summary_gbm_amp1$type <- "gbm"
so_amp1$maxScore_gbm <- clsfr_pred_summary_gbm_amp1$maxScore
so_amp1$prediction_gbm <- clsfr_pred_summary_gbm_amp1$prediction

#Dimplots of predicted mouse class in human
so <- sos_amp[[clsfr_ampPhase]]

ptSize <- 0.3
#single plot
group.by <- paste0("mm_", clsfr_name, "_pred")
gg_amp_cor <- DimPlot(so, group.by = group.by, label = T, pt.size = ptSize,)
# gg_amp2_gbm <- DimPlot(so_amp2, group.by = "mm_gbm_pred", label = T, pt.size = ptSize)
pdf(file.path(analysisStageFolder, glue("{clsfr_name}_dimplots.pdf")), width = 10, height = 8)
print(plot_grid(gg_amp_cor)) #, gg_amp2_gbm
rm(gg_amp_cor)
dev.off()

#plots split by predicted class
gg_amp_cor <- DimPlot(so, group.by = group.by, label = T, pt.size = ptSize, split.by = group.by, ncol = 3) +
  theme(panel.border = element_rect(color = "black", fill = NA, size = 0.5))
# gg_amp2_gbm <- DimPlot(so_amp2, group.by = "mm_gbm_pred", label = T, pt.size = ptSize)
pdf(file.path(analysisStageFolder, glue("{clsfr_name}_dimplots_split.pdf")), width = 10, height = 8)
print(plot_grid(gg_amp_cor)) #, gg_amp2_gbm
rm(gg_amp_cor)
dev.off()
rm(so)

#Show distribution of max scores by predicted class
gg_amp_cor <- ggplot(aa_cor, aes(x = prediction, y = maxScore)) + geom_boxplot(aes(color =  type), outlier.shape = NA, alpha = 0.8) + 
  geom_point(aes(color = type), size = 1, position=position_jitterdodge()) +
  ggtitle(glue("Correlation Classifier on {clsfr_ampPhase}\nMaxScore by Predicted Class"))

gg_amp1_gbm <- ggplot(clsfr_pred_summary_gbm_amp1, aes(x = prediction, y = maxScore)) + geom_boxplot(aes(color =  type), outlier.shape = NA, alpha = 0.8) + 
  geom_point(aes(color = type), size = 1, position=position_jitterdodge()) +
  ggtitle("GBM Classifier on AMP1\nMaxScore by Predicted Class")

pdf("~/Downloads/clsfr_maxScores_on_amp1_by_pred_class.pdf", width = 10, height = 4)
plot_grid(gg_amp_cor, gg_amp1_gbm, nrow = 2)  
dev.off()

# -----------------------------------------------------------------------------------------------
#Re-classify amp1 cells with cor. and gbm classifiers after removing ISG and prolif scores. We are
#not retraining, just ignoring those scores when choosing max

#cor
clsfr_scores_cor_spear_amp1_noISGorProlif <- clsfr_scores_cor_spear_amp1[, mouse_clustIdents_use %nin% c("ISG", "prolif")]
clsfr_pred_summary_cor_spear_amp1_noISGorProlif  <- clsfr_calcPredSummary(clsfr_scores_cor_spear_amp1_noISGorProlif, setName = "amp1", trueIdent = "NA", iFold = 1)
clsfr_pred_summary_cor_spear_amp1_noISGorProlif$type <- "cor"
so_amp1$maxScore_cor_noISGorProlif <- clsfr_pred_summary_cor_spear_amp1_noISGorProlif$maxScore
so_amp1$prediction_cor_noISGorProlif <- clsfr_pred_summary_cor_spear_amp1_noISGorProlif$prediction


#gbm
clsfr_scores_gbm_amp1_noISGorProlif <- clsfr_scores_gbm_amp1[, mouse_clustIdents_use %nin% c("ISG", "prolif")]
clsfr_pred_summary_gbm_amp1_noISGorProlif  <- clsfr_calcPredSummary(clsfr_scores_gbm_amp1_noISGorProlif, setName = "amp1", trueIdent = "NA", iFold = 1)
clsfr_pred_summary_gbm_amp1_noISGorProlif$type <- "cor"
so_amp1$maxScore_gbm_noISGorProlif <- clsfr_pred_summary_gbm_amp1_noISGorProlif$maxScore
so_amp1$prediction_gbm_noISGorProlif <- clsfr_pred_summary_gbm_amp1_noISGorProlif$prediction

#After removing the ISG and prolif. scores, the gbm scores no sum to 1 for each cell, so
#create a normalized version of them
clsfr_scores_gbm_amp1_noISGorProlif_sumTo1 <- round(sweep(clsfr_scores_gbm_amp1_noISGorProlif, MARGIN = 1, STATS = rowSums(clsfr_scores_gbm_amp1_noISGorProlif), FUN = "/"),6)
clsfr_pred_summary_gbm_amp1_noISGorProlif_sumTo1  <- clsfr_calcPredSummary(clsfr_scores_gbm_amp1_noISGorProlif_sumTo1, setName = "amp1", trueIdent = "NA", iFold = 1)
clsfr_pred_summary_gbm_amp1_noISGorProlif_sumTo1$type <- "cor"
so_amp1$maxScore_gbm_noISGorProlif_sumTo1 <- clsfr_pred_summary_gbm_amp1_noISGorProlif_sumTo1$maxScore
so_amp1$prediction_gbm_noISGorProlif_sumTo1 <- clsfr_pred_summary_gbm_amp1_noISGorProlif_sumTo1$prediction


#Dimplots of predicted mouse class in amp1
#(this is not affected by whether gbm scores sum to one or not)
gg_amp_cor_noISGorProlif <- DimPlot(so_amp1, group.by = "prediction_cor_noISGorProlif", label = T, pt.size = ptSize)
gg_amp1_gbm_noISGorProlif <- DimPlot(so_amp1, group.by = "prediction_gbm_noISGorProlif", label = T, pt.size = ptSize)
pdf("~/Downloads/amp1_mouse_dimplots_noISGorProlif.pdf", width = 10, height = 4)
plot_grid(gg_amp_cor_noISGorProlif, gg_amp1_gbm_noISGorProlif)
dev.off()

#Show distribution of max scores by predicted class
gg_amp_cor_noISGorProlif <- ggplot(clsfr_pred_summary_cor_spear_amp1_noISGorProlif, aes(x = prediction, y = maxScore)) + geom_boxplot(aes(color =  type), outlier.shape = NA, alpha = 0.8) + 
  geom_point(aes(color = type), size = 1, position=position_jitterdodge()) +
  ggtitle("Correlation Classifier on AMP1\nMaxScore by Predicted Class\nwithout ISG and Proliferating")

gg_amp1_gbm_noISGorProlif <- ggplot(clsfr_pred_summary_gbm_amp1_noISGorProlif, aes(x = prediction, y = maxScore)) + geom_boxplot(aes(color =  type), outlier.shape = NA, alpha = 0.8) + 
  geom_point(aes(color = type), size = 1, position=position_jitterdodge()) + ylim(c(0,1)) +
  ggtitle("GBM Classifier on AMP1\nMaxScore by Predicted Class\nwithout ISG and Proliferating")

gg_amp1_gbm_noISGorProlif_sumTo1 <- ggplot(clsfr_pred_summary_gbm_amp1_noISGorProlif_sumTo1, aes(x = prediction, y = maxScore)) + geom_boxplot(aes(color =  type), outlier.shape = NA, alpha = 0.8) + 
  geom_point(aes(color = type), size = 1, position=position_jitterdodge()) + ylim(c(0,1)) +
  ggtitle("GBM Classifier on AMP1\nMaxScore by Predicted Class\nwithout ISG and Proliferating\n(scores renormalized to sum to 1 after removing ISG & Prolif)")

pdf("~/Downloads/clsfr_maxScores_on_amp1_by_pred_class_noISGorProlif.pdf", width = 10, height = 10)
plot_grid(gg_amp_cor_noISGorProlif, gg_amp1_gbm_noISGorProlif, gg_amp1_gbm_noISGorProlif_sumTo1, ncol = 1)
dev.off()


#Now show confusion matrix of cor vs  gbm redictions without ISG & prolif
clsfr_confusion <- table(so_amp1$mm_cor_pred, so_amp1$mm_gbm_pred)
writeClipboard(clsfr_confusion)

clsfr_confusion <- table(so_amp2$mm_cor_pred, so_amp2$mm_gbm_pred)
writeClipboard(clsfr_confusion)

#Now show confusion matrix of predictions with and without ISG & prolif for both cor and gbm classifiers
writeClipboard(table(clsfr_pred_summary_cor_spear_amp1_noISGorProlif$prediction, clsfr_pred_summary_cor_spear_amp1$prediction))
writeClipboard(table(clsfr_pred_summary_gbm_amp1_noISGorProlif$prediction, clsfr_pred_summary_gbm_amp1$prediction))

# -----------------------------------------------------------------------------------------------

#get average prob for each cluster for each classifier
clsfr_scores$test <- so_mouse_test@meta.data[, grep("pred_prob", colnames(so_mouse_test@meta.data))]
a <- aggregate_df(clsfr_scores$test, by = list(so_mouse_test$ClusterIdents), FUN = mean)
#See average
apply(a, MARGIN = 1, function(x) mean(x[-x]))

#Do ROC/AUC analysis
library(pROC)
mouse_clust_rocs <- list()
for(clustIdent in mouse_clustIdents_use){
  mouse_pred_prob_name <- mouse_pred_prob_names[clustIdent]
  mouse_clust_rocs[[clustIdent]] <- roc(response = (so_mouse_test$ClusterIdents==clustIdent), so_mouse_test@meta.data[,mouse_pred_prob_name])
}
rm(mouse_pred_prob_name)

sapply(mouse_clustIdents_use, function(x) mouse_clust_rocs[[x]]$auc)

clsfr_thresh <- sapply(mouse_clustIdents_use, function(x) {
  a_roc <- mouse_clust_rocs[[x]]
  a_roc$thresholds[which.min(abs(a_roc$sensitivities - a_roc$specificities))]
})


for(clustIdent in mouse_clustIdents_use) {
  mouse_pred_prob_name <- mouse_pred_prob_names[clustIdent]
  mouse_pred_binary_name <- mouse_pred_binary_names[clustIdent]
  so_mouse_test@meta.data[, mouse_pred_binary_name] <- as.integer(so_mouse_test@meta.data[, mouse_pred_prob_name]>=clsfr_thresh[clustIdent])
}
rm(mouse_pred_prob_name,mouse_pred_binary_name)

a <- so_mouse_test@meta.data[,mouse_pred_binary_names]
table(rowSums(a))

so_mouse_test@meta.data$pred_prob_max <- rowMaxes(so_mouse_test@meta.data[, mouse_pred_prob_names])
so_mouse_test@meta.data$pred_prob_clust <- as.factor(mouse_clustIdents_use[rowWhichMaxes(so_mouse_test@meta.data[, mouse_pred_prob_names])])

plot(a_roc)

n<-ncol(so_mouse_test)
cutoffs <- seq(0,1,0.001)
COND_POS <- rep(mean(so_mouse_test$ClusterIdents=="res_mac_2"), length(cutoffs))
COND_NEG <- rep(mean(so_mouse_test$ClusterIdents!="res_mac_2"), length(cutoffs))
TEST_POS <- sapply(cutoffs, function(x) mean(so_mouse_test$pred_prob_res_mac_2>=x))
TEST_NEG <- sapply(cutoffs, function(x) mean(so_mouse_test$pred_prob_res_mac_2<x))

TP <- sapply(cutoffs, function(x) mean(so_mouse_test$ClusterIdents=="res_mac_2" & so_mouse_test$pred_prob_res_mac_2>=x))
FP <- sapply(cutoffs, function(x) mean(so_mouse_test$ClusterIdents!="res_mac_2" & so_mouse_test$pred_prob_res_mac_2>=x))
FN <- sapply(cutoffs, function(x) mean(so_mouse_test$ClusterIdents=="res_mac_2" & so_mouse_test$pred_prob_res_mac_2<x))
TN <- sapply(cutoffs, function(x) mean(so_mouse_test$ClusterIdents!="res_mac_2" & so_mouse_test$pred_prob_res_mac_2<x))

TPR <- SENS <- TP/COND_POS
TNR <- SPEC <- TN/COND_NEG
FPR <- 1 - TNR

plot(cutoffs, TPR, xlim=c(0,1), ylim=c(0,1), type="n")
lines(cutoffs, COND_POS, col = "black")
lines(cutoffs, COND_NEG, col = "black")

lines(cutoffs, TEST_POS, col = "green")
lines(cutoffs, TEST_NEG, col = "green")

lines(cutoffs, TP, col = "blue")
lines(cutoffs, TN, col = "blue")

# lines(cutoffs, TR, col = "black")
# lines(cutoffs, FR, col = "orange")

lines(cutoffs, SENS, col = "red")
lines(cutoffs, SPEC, col = "red")


plot(SENS, SPEC, xlim=c(0,1), ylim=c(0,1), type="n")
lines(SENS, SPEC, col="red")
abline(0,1)

plot(FPR, TPR, xlim=c(0,1), ylim=c(0,1), type="n")
lines(FPR, TPR, col="red")
abline(0,1)
abline(1,-1)

#find where sensitivity = specificity, i.e. where their abslute diff. is minimized
a <- which.min(abs(SENS-SPEC))
cutoffs[a]
TPR[a]
FPR[a]
abline(h=TPR[a],v=FPR[a])

aa <-which.max(SENS+SPEC)
cutoffs[aa]
TPR[aa]
FPR[aa]
abline(h=TPR[aa],v=FPR[aa], col="green")

# -----------------------------------------------------------------------------------------
# Run mouse multi-class classifier that was trained on myeloid cells (not including pDCs) on a set of pDCs
# We hope that the max probability for these is less than when tested on  myeloid cells but
# higher than when tested on T cells

so_mouse_pDC <- subset(so_mouse_myeloid_2022.02.01_varGenesTop2kByRank, ident = "pDC")
mouse_pDC_data <- so_mouse_pDC@assays$RNA@data[clsfr_genes_m2h_map_common$mouseGene,]#select and sort rows alphabetically
rownames(mouse_pDC_data) <- clsfr_genes_m2h_map_common$hs_mm

mouse_dtest_pDC <- xgb.DMatrix(data = t(mouse_pDC_data))

#Now do prediction
mouse_pDC_class_myeloid_predProbs <- round(predict(classifier, mouse_dtest_pDC),6)
mouse_pDC_class_myeloid_predProbs <- matrix(mouse_pDC_class_myeloid_predProbs, ncol = mouse_nClustIdents, byrow = T)
rownames(mouse_pDC_class_myeloid_predProbs) <- colnames(so_mouse_pDC)
colnames(mouse_pDC_class_myeloid_predProbs) <- mouse_clustIdents_use

# so_mouse_pDC$myeloid_maxScore <- rowMaxes(mouse_pDC_class_myeloid_predProbs)
# so_mouse_pDC$myeloid_class_pred <- mouse_clustIdents_use[rowWhichMaxes(mouse_pDC_class_myeloid_predProbs)]

mouse_pDC_test_summary <- clsfr_calcPredSummary(mouse_pDC_class_myeloid_predProbs, trueIdent = "pDC")


tableRates(a_test_summary2$clustIdent_pred, a_test_summary2$trueIdent, MARGIN = 2, digits = 4)

#confusion matrix
writeClipboard(table(a_test_summary2$clustIdent_pred,a_test_summary2$trueIdent))

#Look for a good threshold where we throw out cells with maxScore below that. We
#want to maximize fraction of correct cells retained and minimize

# -----------------------------------------------------------------------------------------



