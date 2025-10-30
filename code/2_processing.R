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


#From filtered barcode matrices
object_list <- list()

for (i in 1:7) {
  object_list[[i]] <- readRDS(file = paste0("data/processed_2/", samples[[i]], '.rds'))
}


#SAVE------------
#From filtered barcode matrices
for (i in 1:length(object_list)) {
  saveRDS(object_list[[i]], file=paste0("data/processed_2/", samples[[i]], '.rds'))
}

#1.Normalization + VST + HVG selection + scaling + PCA --------
for (i in 1:length(samples)) {
  object_list[[i]] <- NormalizeData(object_list[[i]], normalization.method = "LogNormalize",
                                       scale.factor = 10000, verbose = TRUE)

  object_list[[i]] <- FindVariableFeatures(object_list[[i]], selection.method = "vst",
                                              nfeatures = 2000, verbose = TRUE)

  object_list[[i]] <- ScaleData(object_list[[i]], do.scale = TRUE, do.center = TRUE,
                                   verbose = TRUE)
  gc()
}

#2.Choosing PCs----------
#Elbow plot
plot_list <- list()
for (i in c(1:7)) {
  plot_list[[i]] <- ElbowPlot(object_list[[i]], ndims = 30, reduction = "pca")
}

obj_count <- 7
plot_list[[obj_count]] +
  geom_hline(yintercept = 2) +
  labs(title = samples[obj_count])

#JackStraw
for (i in 1:length(samples)) {
  object_list[[i]] <- JackStraw(object_list[[i]],
                                reduction = "pca",
                                assay = 'RNA',
                                dims = 30, verbose = TRUE)
  object_list[[i]] <- ScoreJackStraw(object_list[[i]],
                                     dims = 1:30, do.plot = FALSE)
}

JackStrawPlot(object_list[[7]], dims = 1:30)

#Visualize
#Only need to define a priori which object and which PCs to analyse/visualize, 
##plots will be generated w/ same x and y axis range and aspect ratio 1.
obj_count <- 7
PCs_plot <- c(1,2)
PCs_plot <- c(3,4)

low_axis <- min(c(min(Embeddings(object_list[[obj_count]], reduction = "pca")[,PCs_plot[1]]), 
                  min(Embeddings(object_list[[obj_count]], reduction = "pca")[,PCs_plot[2]])))

high_axis <- max(c(max(Embeddings(object_list[[obj_count]], reduction = "pca")[,PCs_plot[1]]), 
                   max(Embeddings(object_list[[obj_count]], reduction = "pca")[,PCs_plot[2]])))

DimPlot(object_list[[obj_count]], reduction = "pca", dims = PCs_plot) +
  xlim(low_axis, high_axis) + ylim(low_axis, high_axis) +
  theme(aspect.ratio=1)


#Expression of hAdV genes on PCA space
mycols <- c('gray93', '#E34A33')
featurelist <- c('E1A.5', 'E2B', 'MLP', 'L3', 'AAV2gs01', 'GFP-T2A-BCR')

obj_count <- 7

featureplotlist <- FeaturePlot(object_list[[obj_count]], features = featurelist, cols = mycols, reduction = 'pca', order = T)
featureplotlist + plot_layout(ncol = 3) +
  plot_annotation(title = samples[[obj_count]]) #from patchwork


#3.Sources of variation--------------
#cell cycle distribution
load("data/raw/cycle.rda")
for (i in 1:length(samples)) {
  object_list[[i]] <- CellCycleScoring(object_list[[i]], g2m.features = g2m_genes, s.features = s_genes)
}

DimPlot(object_list[[7]], reduction = "pca", group.by = "Phase")

#mitoGenes distribution
FeaturePlot(object_list[[7]], reduction = "pca", features = "percent.mt", order = TRUE, label = F) & 
  scale_color_viridis_c(option = "H", direction = -1, na.value = "grey50")


#riboGenes distribution
FeaturePlot(object_list[[6]], reduction = "pca", features = "percent.ribo", order = TRUE, label = F) & 
  scale_color_viridis_c(option = "H", direction = -1, na.value = "grey50")


#4. Clustering------------

object_list[[7]] <- object_list[[7]] %>%
  FindNeighbors(dims = 1:10) %>%   #Dataset-specific number of PCs
  FindClusters(resolution = c(0.1, 0.2, 0.3, 0.4)) %>%
  RunUMAP(dims = 1:10, reduction = "pca")


obj_count <- 7

DimPlot(object_list[[obj_count]], reduction = "umap", group.by = "Phase")
FeaturePlot(object_list[[obj_count]], reduction = "umap", features = "percent.mt", order = TRUE, label = F) & 
  scale_color_viridis_c(option = "H", direction = -1, na.value = "grey50")
FeaturePlot(object_list[[obj_count]], reduction = "umap", features = "percent.ribo", order = TRUE, label = F) & 
  scale_color_viridis_c(option = "H", direction = -1, na.value = "grey50")
FeaturePlot(object_list[[5]], reduction = "umap", features = "nCount_RNA", order = TRUE, label = F) & 
  scale_color_viridis_c(option = "H", direction = -1, na.value = "grey50")

DimPlot(object_list[[obj_count]], reduction = "umap", group.by = "RNA_snn_res.0.1")
DimPlot(object_list[[obj_count]], reduction = "umap", group.by = "RNA_snn_res.0.2")
DimPlot(object_list[[obj_count]], reduction = "umap", group.by = "RNA_snn_res.0.3")
DimPlot(object_list[[obj_count]], reduction = "umap", group.by = "RNA_snn_res.0.4")

#Expression of hAdV genes on UMAP space
mycols <- c('gray93', '#E34A33')
featurelist <- c('E1A.5', 'E2B', 'MLP', 'L3', 'AAV2gs01', 'GFP-T2A-BCR')

obj_count <- 7

featureplotlist <- FeaturePlot(object_list[[obj_count]], features = featurelist, cols = mycols, reduction = 'umap', order = T)
featureplotlist + plot_layout(ncol = 3) +
  plot_annotation(title = samples[[obj_count]]) #from patchwork

#Explore clustering resolution: clustree and silhouette plots
#To be performed separately for each clustering resolution
clustree(object_list[[7]], prefix = "RNA_snn_res.")

##Silhouette from repo: rrrSingleCellUtils - requires nichenetr
library(devtools)
devtools::install_github("saeyslab/nichenetr")
remotes::install_github("kidcancerlab/rrrSingleCellUtils")
library(rrrSingleCellUtils)

silh_fullscore <- list()
silh_plot_list <- list()
dims_list <- list(
  c(1:12),
  c(1:12),
  c(1:13),
  c(1:14),
  c(1:12),
  c(1:10),
  c(1:10)
)
list_order <- 0

for (i in 1:7){
  use_dims <- dims_list[[i]]
  for (j in c('RNA_snn_res.0.1', 'RNA_snn_res.0.2', 'RNA_snn_res.0.3', 'RNA_snn_res.0.4')){
    list_order <- list_order + 1
    silh_fullscore[[list_order]] <- silhouette_seurat(sobject = object_list[[i]], 
                                                      cluster_col = j,
                                                      dims = use_dims,
                                                      reduction = "pca")
    silh_plot_list[[list_order]] <- silhouette_plot(silh_fullscore[[list_order]]) + labs(title = paste0(samples[[i]], ' - ', j))
  }
}

wrap_plots(silh_plot_list[1:4], ncol = 4) #from patchwork
wrap_plots(silh_plot_list[5:8], ncol = 4)
wrap_plots(silh_plot_list[9:12], ncol = 4)
wrap_plots(silh_plot_list[13:16], ncol = 4)
wrap_plots(silh_plot_list[17:20], ncol = 4)
wrap_plots(silh_plot_list[21:24], ncol = 4)
wrap_plots(silh_plot_list[25:28], ncol = 4)


for (i in 1:length(object_list)){
  Idents(object_list[[i]]) <- "RNA_snn_res.0.2"
}

DimPlot(object_list[[obj_count]], reduction = "umap", group.by = 'ident')




#5. Calculating % of UMI from AdV, AAV cassette and host genomes ----------
advfeatures <- read.xlsx(file = 'data/metadata/AdVgenes_annotation.xlsx',
                         sheetIndex = 3)
advfeatures <- advfeatures$feature_name
aavfeatures <- c('AAV2gs01', 'GFP-T2A-BCR')

#In individual datasets
for (i in 1:length(samples)){
  adv_genes <- intersect(advfeatures, rownames(object_list[[i]]))
  hostfeatures <- setdiff(rownames(object_list[[i]]), c(adv_genes, aavfeatures))
  object_list[[i]][["percent.AdV"]] <- PercentageFeatureSet(object_list[[i]], features = adv_genes)
  object_list[[i]][["percent.AAV"]] <- PercentageFeatureSet(object_list[[i]], features = aavfeatures)
  object_list[[i]][["percent.host"]] <- PercentageFeatureSet(object_list[[i]], features = hostfeatures)
}

VlnPlot(object_list[[3]], features = c("percent.AdV", "percent.AAV", "percent.host"), group.by = 'orig.ident')

#In grouped dataset
adv_genes <- intersect(advfeatures, rownames(hiprod_full))
hostfeatures <- setdiff(rownames(hiprod_full), c(adv_genes, aavfeatures))
hiprod_full[["percent.AdV"]] <- PercentageFeatureSet(hiprod_full, features = adv_genes)
hiprod_full[["percent.AAV"]] <- PercentageFeatureSet(hiprod_full, features = aavfeatures)
hiprod_full[["percent.host"]] <- PercentageFeatureSet(hiprod_full, features = hostfeatures)



