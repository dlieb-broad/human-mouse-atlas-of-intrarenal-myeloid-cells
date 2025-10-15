#Get top genes by average rank across the four strains
#Default # of genes to get is 2001 instead of 2000, so we can tell
#at a glance that a seurat object's hvg were gotten this way or the default way
getTopVarGenesByRankAcrossStrains <- function(so_mouse, n=2001){
  strains <- c("yaa", "nzbw", "mrl", "bxsb")
  mouse_varGenes_by_strain_all <- lapply(strains, function(x) subset(so_mouse, subset = strain == x) %>% FindVariableFeatures(nfeatures=nrow(so_mouse)) %>% VariableFeatures())
  names(mouse_varGenes_by_strain_all) <- strains
  #venn::venn(mouse_varGenes_by_strain_all, zcolor = "red, blue, yellow, black")
  
  a <- sort(unique(unlist(mouse_varGenes_by_strain_all)))
  
  mouse_varGenes_by_strain_all_df <- data.frame(row.names = a)
  for(strain in strains){
    mouse_var_genes_one_strain <- mouse_varGenes_by_strain_all[[strain]]
    names(mouse_var_genes_one_strain) <- mouse_var_genes_one_strain
    ord <- 1:length(mouse_var_genes_one_strain)
    names(ord) <- mouse_var_genes_one_strain
    mouse_varGenes_by_strain_all_df[,strain] <- ord[a]
  }

  mouse_varGenes_by_strain_all_df2 <- round(sweep(mouse_varGenes_by_strain_all_df, MARGIN = 2, STATS = colMaxes(mouse_varGenes_by_strain_all_df), FUN = "/"),6)
  mouse_varGenes_by_strain_all_df2$max <- rowMaxes(mouse_varGenes_by_strain_all_df2, na.rm = F)
  mouse_varGenes_by_strain_all_df2$mean <- rowMeans(mouse_varGenes_by_strain_all_df2, na.rm = F)
  mouse_varGenes_by_strain_all_df2 <- mouse_varGenes_by_strain_all_df2[order(mouse_varGenes_by_strain_all_df2$mean), ] #sart by mean
  mouse_varGenes_top2k_byRank <- rownames(mouse_varGenes_by_strain_all_df2)[1:n] #top 
  
  mouse_varGenes_top2k_byRank
}
