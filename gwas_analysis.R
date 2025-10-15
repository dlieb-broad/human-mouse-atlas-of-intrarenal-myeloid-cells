# gwas_analysis.R

# INITIALIZE TERRA/GOOGLE CLOUD - RELATED VARIABLES --------------------------------------
terra_project <- Sys.getenv('WORKSPACE_NAMESPACE')
terra_workspace <- Sys.getenv('WORKSPACE_NAME')
terra_bucket <- Sys.getenv('WORKSPACE_BUCKET')
terra_R_folder <- glue("{terra_bucket}/R")

#Copy this script from my persistent disk to the workspace bucket
system(glue("gsutil cp R_scripts/gwas_analysis.R {terra_R_folder}/R_scripts"),intern=TRUE)

if (FALSE){
  #Sync analysis files from my persistent disk to the workspace bucket
  system(glue("gsutil -m rsync -r GWAS/ {terra_bucket}/GWAS"), intern=TRUE)
  
  #Sync R data objects from my persistent disk to the workspace bucket
  system(glue("gsutil -m rsync -r R_data  {terra_R_folder}/R_data"), intern=TRUE)
  
  #Sync core R scripts from my persistent disk to the workspace bucket 
  system(glue("gsutil -m rsync -r R_scripts/core  {terra_R_folder}/R_scripts/core"), intern=TRUE)
}

#sync FROM bucket TO persistent disk
#GWAS
system(glue("gsutil -m rsync -r {terra_bucket}/GWAS GWAS/"), intern=TRUE)


# LOAD GWAS GENES --------------------------------------

geneNames_hm <- rownames(so_hm)

gwas_data_LN <- data.frame(fread("GWAS/gwas_2023-02-20_LN.tsv"))
gwas_data_SLE <- data.frame(fread("GWAS/gwas_2023-02-20_SLE.tsv"))

gwas_getGenes <- function(gwasFilePath){
  df <-  data.frame(fread(gwasFilePath))
  gwas_genes <- c(df$REPORTED.GENE.S., df$MAPPED_GENE)
  gwas_genes <- gsub(" - ", ",", gwas_genes) #replace space hyphen space with comma
  gwas_genes <- gsub(" ", "", gwas_genes) #remove spaces
  gwas_genes <- sort(unique(unlist(strsplit(gwas_genes, ","))))
  gwas_genes <- setdiff(gwas_genes, "intergenic")

  gwas_genes
}

gwas_genes_LN <- gwas_getGenes("GWAS/gwas_2023-02-20_LN.tsv")
gwas_genes_LN_hm <- intersect(gwas_genes_LN, geneNames_hm)
gwas_genes_SLE <- gwas_getGenes("GWAS/gwas_2023-02-20_SLE.tsv")
gwas_genes_SLE_hm <- intersect(gwas_genes_SLE, geneNames_hm)

gwas_SLEinLN <- as.integer(gwas_genes_SLE_hm %in% gwas_genes_LN_hm)
writeDataFrameToText(gwas_SLEinLN, "GWAS/SLEinLN.txt")

#gwas_data_LN is actually a subset of gwas_data_SLE (with DISEASE.TRAIT containing "nephritis")
#all LN genes are also in SLE genes:



# CREATE HEATMAPS, ETC. --------------------------------------
#For each GWAS gene set (LN & SLE)
#For human: overall, healthy, lupus, each mapped mouse cell type
#For mouse (after mapping genes): overall, young, sick, each cell type

#Set various variables
gwas_set <- "SLE" 
features_use <- getVal(glue("gwas_genes_{gwas_set}_hm"))
# species_use <-"human" # "mouse"  #
# group.by_name <- "type"# "cellIdent"
# if(group.by_name == "type"){
#   group.by_use <- ifelse(species_use == "human", "amp_Type", "mouse_age") 
# } else group.by_use <- group.by_name

# split.by <- NULL# "mouse_age" # "amp_Type" # 
# split.by_name <- "none" %||% split.by
# slot_use <- "scale.data" #counts #data
noLegend <- F
width = 9; height = 9

gwas_doExpr <- F
gwas_doDotPlot <- F
gwas_doDEG <- T

if(gwas_doExpr) gwas_avgExpr <- list()
if(gwas_doDEG) gwas_DEGs <- list()

for(species_use in c("human", "mouse")){
  message(paste0("species: ", species_use))
  
  if(gwas_doExpr) gwas_avgExpr[[species_use]] <- list()
  if(gwas_doDEG) gwas_DEGs[[species_use]] <- list()
  for(group.by_name in c("type", "strain", "cellIdent")){
    message(paste0("  group.by: ", group.by_name))
    
    if(gwas_doExpr) gwas_avgExpr[[species_use]][[group.by_name]] <- list()
    if(gwas_doDEG) gwas_DEGs[[species_use]][[group.by_name]] <- list()
    if(group.by_name == "type"){
      group.by_use <- ifelse(species_use == "human", "amp_Type", "mouse_age") 
    } else group.by_use <- group.by_name
    
    for(slot_use in c("data", "scale.data")){
      message(paste0("    slot: ", slot_use))
      so <- so_hm %>% subset(subset = species == species_use, features = features_use) 
      
      if(n.unique(so@meta.data[, group.by_use])>1){ #don't do anything if there's only one value of the group.by variable
        
        if(slot_use == "scale.data") {
          so <- ScaleData(so, features = features_use)
        }
        
        #Calculate and save average expression to text file
        if(gwas_doExpr){
          so_avgexp = AverageExpression(so, features = features_use, return.seurat = T, group.by = group.by_use, slot = slot_use)
          a <- round(GetAssayData(so_avgexp, slot = slot_use),4)
          
          a <- as.data.frame(cbind(isLN = gwas_SLEinLN, a)) #Add 0/1's indicating whether gene is in LN set (in addition to SLE set)
          a$isLN <- as.factor(a$isLN)
          gwas_avgExpr[[species_use]][[group.by_name]][[slot_use]] <- a
          
          writeDataFrameToText(a, glue("GWAS/avgExp_{species_use}_{group.by_name}_{slot_use}.txt")) #_splitby.{split.by_name}
          rm(a)
        }
        
        
        #Calculate and save DEG info to text file
        if(gwas_doDEG){
          Idents(so) <- so@meta.data[,group.by_use]
          a <- FindAllMarkers(so, features = features_use, logfc.threshold = 0, min.pct= 0, return.thresh = NULL)
          gwas_degs[[species_use]][[group.by_name]] <- sc_seurat_deg_clean(a)
          rm(a)
          
        }
        
        
        
        #Dot Plot
        if(gwas_doDotPlot){
          #only do dot plot for LN b/c SLE has too many genes
          DotPlot(so, features = gwas_genes_LN_hm, group.by = group.by_use, scale = F) +  #, split.by = split.by#, cols = (c("blue", "purple", "red"))
            (if(noLegend) NoLegend()) +
            theme(axis.text.x = element_text(angle = 90, vjust = 0.4)) +
            ylab("CellIdent") +
            ggtitle(glue("GWAS LN {species_use}_{group.by_name}"))
          ggsave(glue("GWAS/dotplot_LN_{species_use}_{group.by_name}.pdf"), width = width, height = height)
        } #_splitby.{split.by_name}
        
        rm(so)
      }
    } 
  }
}



