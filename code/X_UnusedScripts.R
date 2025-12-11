#Title: Scripts unused in the final paper

#Author: Sofia Batalha, 2025

### REQUIRED LIBRARIES ###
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


#FUNCTIONS ----------
#1. VlnPlots for 2 groups with statistics
##All plots with same y-axis scale
plot_wilcox_group <- function(object, gene_list, ident_test){
  plot_wilcox <- function(one_gene){
    VlnPlot(object, 
            features = one_gene,
            group.by = "AAV",
            idents = ident_test[[1]],
            y.max = 6,
            cols = c('gray40', '#E34A33')) + 
      NoLegend() +
      stat_compare_means(comparisons = ident_test, 
                         hide.ns = FALSE,
                         method = 'wilcox.test',
                         paired = F,
                         label = 'p.format')
  }
  purrr::map(gene_list, plot_wilcox) %>% cowplot::plot_grid(plotlist = ., ncol = length(gene_list))
}


plot_ttest_group <- function(object, gene_list, ident_test){
  plot_ttest <- function(one_gene){
    VlnPlot(object, 
            features = one_gene,
            group.by = "AAV",
            idents = ident_test[[1]],
            y.max = 1.05) + 
      NoLegend() +
      stat_compare_means(comparisons = ident_test, 
                         hide.ns = FALSE,
                         method = 't.test',
                         paired = F,
                         label = 'p.format')
  }
  purrr::map(gene_list, plot_ttest) %>% cowplot::plot_grid(plotlist = ., ncol = length(gene_list))
}



#Clustering------------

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



# Expression of Ad5 genes on PCA space ------
mycols <- c('gray93', '#E34A33')
featurelist <- c('E1A.5', 'E2B', 'MLP', 'L3', 'AAV2gs01', 'GFP-T2A-BCR')

obj_count <- 7

featureplotlist <- FeaturePlot(object_list[[obj_count]], 
                               features = featurelist, 
                               cols = mycols, 
                               reduction = 'pca', 
                               order = T)
featureplotlist + 
  plot_layout(ncol = 3) +
  plot_annotation(title = samples[[obj_count]]) #from patchwork



#UMAPs for Cell Cycle phase ----------
t18H_inf_pos <- readRDS("data/processed_2/t18H_inf_pos.rds")

AAVcells <- WhichCells(t18H_inf_pos, expression = AAV2gs01 > 0.049)
notAAVcells <- WhichCells(t18H_inf_pos, expression = AAV2gs01 < 0.049)
t18H_inf_pos@meta.data$AAV <- ifelse(colnames(t18H_inf_pos) %in% AAVcells, "Producer", "Non-producer")


FeaturePlot(object = t18H_inf_pos, 
            reduction = "umap", 
            features = 'AAV2gs01',
            split.by = 'AAV',
            order = TRUE, 
            label = F) +
  theme(aspect.ratio=1) +
  labs(title = 'AAV exp - 18hpi DMSO-pos',
       x = 'UMAP 1',
       y = 'UMAP 2') +
  scale_colour_gradientn(colours = brewer.pal(n = 7, name = "Reds"), na.value = "grey50")
ggsave(paste0('output/CellCycle/18hpos_UMAP_AAV.png'))

FeaturePlot(object = t18H_inf_pos, 
            reduction = "umap", 
            features = 'AAV2gs01',
            cells = AAVcells,
            order = TRUE, 
            label = F) +
  theme(aspect.ratio=1) +
  labs(title = 'AAV exp - 18hpi pos - Prod',
       x = 'UMAP 1',
       y = 'UMAP 2') +
  scale_colour_gradientn(colours = brewer.pal(n = 7, name = "Reds"), na.value = "grey50")
ggsave('output/CellCycle/18hpos_UMAP_AAV-scale.png')



DimPlot(t18H_inf_pos, 
        reduction = "umap", 
        group.by = "Phase",
        split.by = 'AAV',
        cols = c('#55A0FB', '#05BE78', 'maroon'),
        pt.size = 1) &
  theme(aspect.ratio = 1) &
  labs(title = 'Cell cycle - 18hpi pos',
       x = 'UMAP 1',
       y = 'UMAP 2')
ggsave('output/CellCycle/18hpos_UMAP_cellcycle.png')
