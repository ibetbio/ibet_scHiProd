library(tidyverse)
library(xlsx)
library(patchwork)
library(cowplot)
library(RColorBrewer)
library(viridis)
library(Seurat)
library(clustree)
library(cluster)
library(UCell)

#LOAD------------
samples <- c('t0H', 't12H_inf_neg', 't12H_inf_pos', 't12H_notinf_neg', 
             't12H_notinf_pos', 't18H_inf_neg', 't18H_inf_pos')

#From exploratory QC
object_pp_list <- list()

for (i in 1:7) {
  object_pp_list[[i]] <- readRDS(file = paste0("data/processed/0_ExploreQC/", samples[[i]], '_preprocess.rds'))
}

#Processed (until clustering)
object_list <- list()

for (i in 1:7) {
  object_list[[i]] <- readRDS(file = paste0("data/processed/", samples[[i]], '_process.rds'))
}

#With gene signature scores
object_list <- list()
for (i in 1:7) {
  object_list[[i]] <- readRDS(file=paste0('data/processed/1_Clustering/', samples[[i]], '_advscores.rds'))
}


#SAVE------------
for (i in 1:length(object_pp_list)) {
  saveRDS(object_pp_list[[i]], file=paste0('data/processed/0_ExploreQC/', samples[[i]], '_preprocess.rds'))
}

for (i in 1:length(object_pp_list)) {
  saveRDS(object_pp_list[[i]], file=paste0('data/processed/', samples[[i]], '_process.rds'))
}

for (i in 1:length(object_list)) {
  saveRDS(object_list[[i]], file=paste0('data/processed/1_Clustering/', samples[[i]], '_advscores.rds'))
}


#1.Normalization + VST + HVG selection + scaling--------
for (i in 1:length(samples)) {
  object_pp_list[[i]] <- NormalizeData(object_pp_list[[i]], normalization.method = "LogNormalize",
                                       scale.factor = 10000, verbose = TRUE)
  
  object_pp_list[[i]] <- FindVariableFeatures(object_pp_list[[i]], selection.method = "vst", 
                                              nfeatures = 2000, verbose = TRUE)
  
  object_pp_list[[i]] <- ScaleData(object_pp_list[[i]], do.scale = TRUE, do.center = TRUE, 
                                   verbose = TRUE)
  gc()
}

#2.#Perform PCA----------
#PCA will only be run on scaled data from the variable features identified previously
for (i in 1:length(samples)) {
  object_pp_list[[i]] <- RunPCA(object_pp_list[[i]], verbose = FALSE)
}

for (i in 1:length(samples)) {
  object_pp_list[[i]] <- JackStraw(object_pp_list[[i]],
                                   reduction = "pca",
                                   assay = 'RNA',
                                   dims = 40, verbose = TRUE)
  object_pp_list[[i]] <- ScoreJackStraw(object_pp_list[[i]],
                                        dims = 1:40, do.plot = FALSE)
}


#Visualize
#Only need to define a priori which object and which PCs to analyse/visualize, 
##plots will be generated w/ same x and y axis range and aspect ratio 1.
obj_count <- 7
PCs_plot <- c(1,2)
PCs_plot <- c(3,4)

low_axis <- min(c(min(Embeddings(object_pp_list[[obj_count]], reduction = "pca")[,PCs_plot[1]]), 
                  min(Embeddings(object_pp_list[[obj_count]], reduction = "pca")[,PCs_plot[2]])))

high_axis <- max(c(max(Embeddings(object_pp_list[[obj_count]], reduction = "pca")[,PCs_plot[1]]), 
                   max(Embeddings(object_pp_list[[obj_count]], reduction = "pca")[,PCs_plot[2]])))

DimPlot(object_pp_list[[obj_count]], reduction = "pca", dims = PCs_plot) +
  xlim(low_axis, high_axis) + ylim(low_axis, high_axis) +
  theme(aspect.ratio=1)

ElbowPlot(object_pp_list[[obj_count]], ndims = 40, reduction = "pca")
JackStrawPlot(object_pp_list[[obj_count]], dims = 1:20)

#Expression of hAdV genes on PCA space
mycols <- cc('gray93', '#E34A33')
featurelist <- c('E1A.5', 'E2B', 'MLP', 'L3', 'AAV2gs01', 'GFP-T2A-BCR')

obj_count <- 7

featureplotlist <- FeaturePlot(object_pp_list[[obj_count]], features = featurelist, cols = mycols, reduction = 'pca', order = T)
featureplotlist + plot_layout(ncol = 3) +
  plot_annotation(title = samples[[obj_count]]) #from patchwork


#3.Sources of variation--------------
#cell cycle distribution
load("data/raw/cycle.rda")
for (i in 1:length(samples)) {
  object_pp_list[[i]] <- CellCycleScoring(object_pp_list[[i]], g2m.features = g2m_genes, s.features = s_genes)
}

DimPlot(object_pp_list[[7]], reduction = "pca", group.by = "Phase")

#mitoGenes distribution
FeaturePlot(object_pp_list[[7]], reduction = "pca", features = "percent.mt", order = TRUE, label = F) & 
  scale_color_viridis_c(option = "H", direction = -1, na.value = "grey50")


#riboGenes distribution
FeaturePlot(object_pp_list[[6]], reduction = "pca", features = "percent.ribo", order = TRUE, label = F) & 
  scale_color_viridis_c(option = "H", direction = -1, na.value = "grey50")


#4. Clustering------------
for (i in 1:length(object_pp_list)) {
  object_pp_list[[i]] <- FindNeighbors(object = object_pp_list[[i]], dims = 1:12)
  object_pp_list[[i]] <- FindClusters(object = object_pp_list[[i]], resolution = c(0.1, 0.2, 0.3, 0.4))
  object_pp_list[[i]] <- RunUMAP(object_pp_list[[i]], dims=1:12, reduction="pca")
}

clustree(object_pp_list[[7]], prefix = "RNA_snn_res.")

for (i in 1:length(object_pp_list)){
  Idents(object_pp_list[[i]]) <- "RNA_snn_res.0.2"
}

obj_count <- 7
DimPlot(object_pp_list[[obj_count]], reduction = "umap", group.by = 'ident')
DimPlot(object_pp_list[[obj_count]], reduction = "umap", group.by = "Phase")
FeaturePlot(object_pp_list[[obj_count]], reduction = "umap", features = "percent.mt", order = TRUE, label = F) & 
  scale_color_viridis_c(option = "H", direction = -1, na.value = "grey50")
FeaturePlot(object_pp_list[[obj_count]], reduction = "umap", features = "percent.ribo", order = TRUE, label = F) & 
  scale_color_viridis_c(option = "H", direction = -1, na.value = "grey50")
FeaturePlot(object_pp_list[[5]], reduction = "umap", features = "nCount_RNA", order = TRUE, label = F) & 
  scale_color_viridis_c(option = "H", direction = -1, na.value = "grey50")

#Expression of hAdV genes on UMAP space
mycols <- c('gray93', '#E34A33')
featurelist <- c('E1A.5', 'E2B', 'MLP', 'L3', 'AAV2gs01', 'GFP-T2A-BCR')

obj_count <- 7

featureplotlist <- FeaturePlot(object_pp_list[[obj_count]], features = featurelist, cols = mycols, reduction = 'umap', order = T)
featureplotlist + plot_layout(ncol = 3) +
  plot_annotation(title = samples[[obj_count]]) #from patchwork

#Silhouette plot to define optimal clustering resolution
##From repo: rrrSingleCellUtils - requires nichenetr
#To be performed separately for each clustering resolution
library(devtools)
devtools::install_github("saeyslab/nichenetr")
remotes::install_github("kidcancerlab/rrrSingleCellUtils")
library(rrrSingleCellUtils)


obj_count <- 7
silh_fullscore <- silhouette_seurat(sobject = object_list[[obj_count]], 
                                     cluster_col = 'RNA_snn_res.0.4',
                                     dims = c(1:12),
                                     reduction = "pca")

silhouette_plot(silh_fullscore) +
  labs(title = samples[[obj_count]])


