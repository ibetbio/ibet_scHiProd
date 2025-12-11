library(tidyverse)
library(xlsx)
library(patchwork)
library(cowplot)
library(RColorBrewer)
library(viridis)
library(Seurat)


#LOAD------------
#Merged & processed
hiprod_full <- readRDS(file='data/processed/2_Grouped/hiprod_full.rds')

#SAVE------------
saveRDS(hiprod_AAV, file='data/processed/2_Grouped/hiprod_AAV.rds')

#1. Subsetting & Processing-----
samples <- c('t12H_inf_neg', 't12H_inf_pos', 't18H_inf_neg', 't18H_inf_pos')
hiprod_AAV <- subset(hiprod_full, subset=(AAV2gs01>0.049) & (orig.ident %in% samples))
VlnPlot(hiprod_AAV, features = c('AAV2gs01'), group.by = 'orig.ident', pt.size=0.4) +
  scale_y_continuous(breaks=seq(0,4.5,0.5)) +
  geom_hline(yintercept=0.05)

VlnPlot(hiprod_AAV, features = c('EarlyGenes_UCell', 'LateGenes_UCell', 'IntGenes_UCell'), pt.size=0.4, group.by = 'orig.ident')


#Note: Normalization was already performed
hiprod_AAV <- hiprod_AAV %>% 
  FindVariableFeatures(selection.method = "vst", nfeatures = 2000, verbose = TRUE) %>%
  ScaleData(do.scale = TRUE, do.center = TRUE, verbose = TRUE) %>%
  RunPCA(verbose = FALSE) 

hiprod_AAV <- hiprod_AAV %>%
  JackStraw(reduction = "pca", assay = 'RNA', dims = 40, verbose = TRUE) %>%
  ScoreJackStraw(dims = 1:40, do.plot = FALSE)

ElbowPlot(hiprod_AAV, ndims = 40, reduction = "pca")
JackStrawPlot(hiprod_AAV, dims = 1:25)

hiprod_AAV <- hiprod_AAV %>%
  FindNeighbors(dims = 1:11) %>%
  FindClusters(resolution = c(0.10, 0.15, 0.20, 0.25, 0.30)) %>%
  RunUMAP(dims=1:11, reduction="pca")


#1.2. Differential expression testing
##For metadata features
library(ggpubr)

#Idents(hiprod_AAV) <- "orig.ident"
Idents(hiprod_AAV) <- "RNA_snn_res.0.2"

#Note: use function for more than one plot
plot_wilcox_group <- function(object, gene_list, ident_test){
  plot_wilcox <- function(one_gene){
    VlnPlot(object, 
            features = one_gene,
            group.by = "RNA_snn_res.0.2",
            idents = ident_test[[1]],
            y.max = 1.05) + 
      NoLegend() +
      stat_compare_means(comparisons = ident_test, 
                         hide.ns = FALSE,
                         method = 'wilcox.test',
                         paired = F,
                         label = 'p.format')
  }
  purrr::map(gene_list, plot_wilcox) %>% cowplot::plot_grid(plotlist = ., ncol = length(gene_list))
}

gene_list_input <- c('EarlyGenes_UCell', 'LateGenes_UCell', 'IntGenes_UCell')
ident_test_input <- list(c('1', '2'))
plot_wilcox_group(object = hiprod_AAV, gene_list = gene_list_input, ident_test = ident_test_input)

#Note: use this for one plot only
ident_test_input <- list(c('t18H_inf_neg', 't18H_inf_pos'))
VlnPlot(hiprod_AAV, 
        features = 'AAV2gs01',
        group.by = "orig.ident",
        idents = ident_test_input[[1]],
        y.max = 4.5) + 
  NoLegend() +
  stat_compare_means(comparisons = ident_test_input, 
                     hide.ns = FALSE,
                     method = 'wilcox.test',
                     paired = F,
                     label = 'p.format')


#2. Visualization--------
##In PCA space
PCs_plot <- c(3,4)
low_axis <- min(c(min(Embeddings(hiprod_AAV, reduction = "pca")[,PCs_plot[1]]), 
                  min(Embeddings(hiprod_AAV, reduction = "pca")[,PCs_plot[2]])))
high_axis <- max(c(max(Embeddings(hiprod_AAV, reduction = "pca")[,PCs_plot[1]]), 
                   max(Embeddings(hiprod_AAV, reduction = "pca")[,PCs_plot[2]])))

DimPlot(hiprod_AAV, reduction = "pca", dims = PCs_plot, group.by = 'orig.ident') +
  xlim(low_axis, high_axis) + 
  ylim(low_axis, high_axis) +
  theme(aspect.ratio=1) +
  labs(title = 'Sample of origin')

DimPlot(hiprod_AAV, reduction = "pca", dims = PCs_plot, group.by = "Phase") +
  xlim(low_axis, high_axis) + 
  ylim(low_axis, high_axis) +
  theme(aspect.ratio=1) +
  labs(title = 'Cell cycle phase')

FeaturePlot(hiprod_AAV, reduction = "pca", features = "percent.mt", order = TRUE, label = F) + 
  scale_color_viridis_c(option = "H", direction = -1, na.value = "grey50") +
  xlim(low_axis, high_axis) + 
  ylim(low_axis, high_axis) +
  theme(aspect.ratio=1) 

FeaturePlot(hiprod_AAV, reduction = "pca", features = "percent.ribo", order = TRUE, label = F) + 
  scale_color_viridis_c(option = "H", direction = -1, na.value = "grey50") +
  xlim(low_axis, high_axis) + 
  ylim(low_axis, high_axis) +
  theme(aspect.ratio=1)

##In UMAP space
DimPlot(hiprod_AAV, reduction = "umap", dims = c(1,2), group.by = 'orig.ident') +
  theme(aspect.ratio=1) +
  labs(title = 'Sample of origin')

DimPlot(hiprod_AAV, reduction = "umap", dims = c(1,2), group.by = "Phase") +
  theme(aspect.ratio=1) +
  labs(title = 'Cell cycle phase')

FeaturePlot(hiprod_AAV, reduction = "umap", features = "percent.mt", order = TRUE, label = F) + 
  scale_color_viridis_c(option = "H", direction = -1, na.value = "grey50") +
  theme(aspect.ratio=1)

FeaturePlot(hiprod_AAV, reduction = "umap", features = "percent.ribo", order = TRUE, label = F) + 
  scale_color_viridis_c(option = "H", direction = -1, na.value = "grey50") +
  theme(aspect.ratio=1)

#Clusters
Idents(hiprod_AAV) <- "RNA_snn_res.0.3"
DimPlot(hiprod_AAV, reduction = "umap", dims = c(1,2)) +
  theme(aspect.ratio=1) +
  labs(title = 'Res = 0.3')


cluster_res <- c('0.1', '0.15', '0.2', '0.25', '0.3')
countclustercells <- list()

for (j in cluster_res) {
  Idents(object = hiprod_AAV) <- paste0("RNA_snn_res.", j)
  countclustercells[[j]] <- FetchData(hiprod_AAV, vars = c("ident", "orig.ident")) %>%
      dplyr::count(ident, orig.ident) %>%
      tidyr::spread(ident, n)
    if (j=='0.1') {
      write.xlsx(countclustercells[[j]], 
                 file = 'output/grouped/subset_AAV/hiprod_AAV_ClusterCellCounts_20240822.xlsx', 
                 sheetName = paste0('res', j), append = FALSE)
    } else {
      write.xlsx(countclustercells[[j]], 
                 file = 'output/grouped/subset_AAV/hiprod_AAV_ClusterCellCounts_20240822.xlsx', 
                 sheetName = paste0('res', j), append = TRUE)
    }
}

#Silhouette plot to define optimal clustering resolution
##To be performed separately for each clustering resolution
library(rrrSingleCellUtils)

silh_fullscore <- silhouette_seurat(sobject = hiprod_AAV, 
                                    cluster_col = 'RNA_snn_res.0.2',
                                    dims = c(1:11),
                                    reduction = "pca")

silh_mean <- silhouette_mean(silh_fullscore)

silhouette_plot(silh_fullscore) +
  geom_hline(yintercept=silh_mean) +
  labs(title = 'Resolution: 0.2')



#Visualize contribution of each sample to each cluster
countclustercells[[5]] %>% 
  pivot_longer(!orig.ident, names_to = "cluster", values_to = "count") %>% 
  ggplot(aes(cluster, count, fill=orig.ident)) +
  geom_col() +
  labs(title = paste0('Res = ', cluster_res[5]))

#Visualize infection stage per cluster
Idents(hiprod_AAV) <- "RNA_snn_res.0.2"
VlnPlot(hiprod_AAV, features = c('EarlyGenes_UCell', 'LateGenes_UCell', 'IntGenes_UCell'), pt.size=0.4)
VlnPlot(hiprod_AAV, features = 'AAV2gs01')


#3. DEG---------
Idents(hiprod_AAV) <- "RNA_snn_res.0.2"

#For all clusters
markers <- FindAllMarkers(hiprod_AAV, 
                          logfc.threshold = 0.25, 
                          test.use = "wilcox",  
                          min.pct = 0.01, 
                          min.diff.pct = 0.1,
                          only.pos = F,
                          verbose = T)
write.xlsx(markers, file = "output/grouped/subset_AAV/hiprod_AAV_ClusterMarkerGenes_20240822.xlsx", 
           sheetName = 'res0.2', append = FALSE)

#Volcano plots
library(EnhancedVolcano)

markers_0 <- filter(markers, cluster == "0")
EnhancedVolcano(markers_0, 
                rownames(markers_0),
                x ="avg_log2FC", 
                y ="p_val_adj",
                title = "Cluster #0 vs all",
                subtitle = 'res=0.2',
                pCutoff = 0.001,
                FCcutoff = 0.585,
                legendPosition = "top",
                labSize = 4,
                pointSize = 1)

markers_1 <- filter(markers, cluster == "1")
EnhancedVolcano(markers_1, 
                rownames(markers_1),
                x ="avg_log2FC", 
                y ="p_val_adj",
                title = "Cluster #1 vs all",
                subtitle = 'res=0.2',
                pCutoff = 0.001,
                FCcutoff = 0.585,
                legendPosition = "top",
                labSize = 4,
                pointSize = 1)

markers_2 <- filter(markers, cluster == "2")
EnhancedVolcano(markers_2, 
                rownames(markers_2),
                x ="avg_log2FC", 
                y ="p_val_adj",
                title = "Cluster #2 vs all",
                subtitle = 'res=0.2',
                pCutoff = 0.001,
                FCcutoff = 0.585,
                legendPosition = "top",
                labSize = 4,
                pointSize = 1)

#Per gene
Idents(hiprod_AAV) <- "RNA_snn_res.0.2"
FindMarkers(hiprod_AAV, 
            ident.1 = "2",  
            features = "CEBPA", 
            test.use = "wilcox",
            slot = 'data',
            logfc.threshold = 0.001, 
            min.pct = 0.001, 
            min.diff.pct = 0.001,
            only.pos = F,
            verbose = T) 


