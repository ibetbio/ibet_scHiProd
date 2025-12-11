library(tidyverse)
library(xlsx)
library(patchwork)
library(cowplot)
library(RColorBrewer)
library(viridis)
library(Seurat)
library(clustree)
library(cluster)
library(rrrSingleCellUtils)
library(UCell)

#LOAD------------
samples <- c('t0H', 't12H_inf_neg', 't12H_inf_pos', 't12H_notinf_neg', 
             't12H_notinf_pos', 't18H_inf_neg', 't18H_inf_pos')

#Processed (until clustering)
object_list <- list()

for (i in 1:7) {
  object_list[[i]] <- readRDS(file = paste0("data/processed_2/", samples[[i]], '.rds'))
}

#Merged
hiprod_full <- readRDS(file='data/processed_2/hiprod_full.rds')

#SAVE------------
saveRDS(hiprod_full, file='data/processed_2/hiprod_full.rds')


#1. Merge objects---------
hiprod_full <- merge(object_list[[1]], 
                     y = c(object_list[[2]], object_list[[3]], object_list[[4]], object_list[[5]], object_list[[6]], object_list[[7]]), 
                     add.cell.ids = c("t0", "t12IN", "t12IP", 't12nIN', 't12nIP', 't18IN', 't18IP'), 
                     project = "HiProd")

rm(object_list)

#2. Process merged object----------
hiprod_full <- hiprod_full %>% 
  NormalizeData(normalization.method = "LogNormalize", scale.factor = 10000, verbose = TRUE) %>%
  FindVariableFeatures(selection.method = "vst", nfeatures = 2000, verbose = TRUE) %>%
  ScaleData(do.scale = TRUE, do.center = TRUE, verbose = TRUE) %>%
  RunPCA(verbose = FALSE) 

hiprod_full <- hiprod_full %>%
  JackStraw(reduction = "pca", assay = 'RNA', dims = 30, verbose = TRUE) %>%
  ScoreJackStraw(dims = 1:30, do.plot = FALSE)

ElbowPlot(hiprod_full, ndims = 40, reduction = "pca")
JackStrawPlot(hiprod_full, dims = 1:25)

#3. Visualization of sample attributes (PCA space)-------------
# PCs_plot <- c(1,2)
# low_axis <- min(c(min(Embeddings(hiprod_full, reduction = "pca")[,PCs_plot[1]]), 
#                   min(Embeddings(hiprod_full, reduction = "pca")[,PCs_plot[2]])))
# high_axis <- max(c(max(Embeddings(hiprod_full, reduction = "pca")[,PCs_plot[1]]), 
#                    max(Embeddings(hiprod_full, reduction = "pca")[,PCs_plot[2]])))

# #PCA by sample of origin
# DimPlot(hiprod_full, reduction = "pca", dims = PCs_plot, group.by = 'orig.ident') +
#   xlim(low_axis, high_axis) + 
#   ylim(low_axis, high_axis) +
#   theme(aspect.ratio=1) +
#   labs(title = 'Sample of origin')

# #Expression of hAdV genes on PCA space
# mycols <- c('gray93', '#E34A33')
# featurelist <- c('E1A.5', 'E2B', 'MLP', 'L3', 'AAV2gs01', 'GFP-T2A-BCR')
# 
# featureplotlist <- FeaturePlot(hiprod_full, 
#                                features = featurelist, 
#                                cols = mycols, 
#                                reduction = 'pca', 
#                                order = T)
# featureplotlist + 
#   plot_layout(ncol = 3) +
#   plot_annotation(title = 'Infection marker genes') #from patchwork

#Other sources of variation
#cell cycle distribution
load("data/raw/cycle.rda")
hiprod_full <- CellCycleScoring(hiprod_full, g2m.features = g2m_genes, s.features = s_genes)

DimPlot(hiprod_full, reduction = "pca", dims = c(1,2), group.by = "Phase") # +
  # xlim(low_axis, high_axis) + 
  # ylim(low_axis, high_axis) +
  # theme(aspect.ratio=1) +
  # labs(title = 'Cell cycle phase')

#mitoGenes distribution
FeaturePlot(hiprod_full, 
            reduction = "pca", 
            features = "percent.mt", 
            order = TRUE, 
            label = F) & 
  scale_color_viridis_c(option = "H", direction = -1, na.value = "grey50")

#riboGenes distribution
FeaturePlot(hiprod_full, reduction = "pca", features = "percent.ribo", order = TRUE, label = F) & 
  scale_color_viridis_c(option = "H", direction = -1, na.value = "grey50")


#4. Clustering------------
hiprod_full <- hiprod_full %>%
  FindNeighbors(dims = 1:20) %>%
  FindClusters(resolution = c(0.1, 0.2, 0.3, 0.4, 0.5, 0.6)) %>%
  RunUMAP(dims=1:20, reduction="pca")

# #Silhouette plot to define optimal clustering resolution
# ##To be performed separately for each clustering resolution
# library(rrrSingleCellUtils)
# 
# silh_fullscore <- silhouette_seurat(sobject = hiprod_full, 
#                                     cluster_col = 'RNA_snn_res.0.6',
#                                     dims = c(1:20),
#                                     reduction = "pca")
# 
# silh_mean <- silhouette_mean(silh_fullscore)
# 
# silhouette_plot(silh_fullscore) +
#   geom_hline(yintercept=silh_mean) +
#   labs(title = 'Resolution: 0.6')

#Calculate and plot viral gene signatures (early and late infection)
adv5early <- c('E1A', 'E1A.5', 'E1B.2', 'E3', 'E3.3', 'E3.4', 'E3.5', 'E2B', 
               'E2B.1', 'E2B.2', 'DBP-Late', 'E4', 'E4.3', 'E4.4', 'E4.5', 
               'E4.6', 'E4.7', 'E4-DBP')
adv5late <- c('IX', 'L1-6K', 'L2', 'L3', 'L4', 'E3-Fiber', 'UXP')
adv5int <- c('ML-L0', 'IVa2')
adv5_markers <- list(EarlyGenes = adv5early, LateGenes = adv5late, IntGenes = adv5int)
hiprod_full <- AddModuleScore_UCell(hiprod_full, features = adv5_markers)

# Idents(hiprod_full) <- "RNA_snn_res.0.6"
# VlnPlot(hiprod_full, features = c('EarlyGenes_UCell', 'LateGenes_UCell', 'IntGenes_UCell'), pt.size=0)
# VlnPlot(hiprod_full, features = c('AAV2gs01'))

##By sample of origin
# VlnPlot(hiprod_full, features = c('EarlyGenes_UCell', 'LateGenes_UCell', 'IntGenes_UCell'), pt.size=0, group.by = 'orig.ident')
# VlnPlot(hiprod_full, features = c('AAV2gs01'), group.by = 'orig.ident')

#Clustree plot
# clustree(hiprod_full, prefix = "RNA_snn_res.")

# #Extract cell number per cluster per sample of origin
# Idents(hiprod_full) <- "RNA_snn_res.0.1"
# Cluster_CellCounts <- FetchData(hiprod_full, vars = c("ident", "orig.ident")) %>%
#   dplyr::count(ident, orig.ident) %>%
#   tidyr::spread(ident, n)
# write.xlsx(Cluster_CellCounts, file = "output/grouped/hiprod_full_ClusterCellCounts_20240820.xlsx",
#           sheetName = "ClusterCellCount_01", append = FALSE)


#5. Visualization of sample attributes (UMAP space)-------------
# Idents(hiprod_full) <- "RNA_snn_res.0.3"
# 
# DimPlot(hiprod_full, reduction = "umap") +
#   labs(title = 'Resolution 0.3')
# 
# #UMAP by sample of origin
# DimPlot(hiprod_full, reduction = "umap", group.by = 'orig.ident') +
#   labs(title = 'Sample of origin')
# 
# #Expression of hAdV genes on PCA space
# mycols <- c('gray93', '#E34A33')
# featurelist <- c('E1A.5', 'E2B', 'MLP', 'L3', 'AAV2gs01', 'GFP-T2A-BCR')
# 
# featureplotlist <- FeaturePlot(hiprod_full, 
#                                features = featurelist, 
#                                cols = mycols, 
#                                reduction = 'umap', 
#                                order = T)
# featureplotlist + 
#   plot_layout(ncol = 3) +
#   plot_annotation(title = 'Infection marker genes') #from patchwork

# #cell cycle distribution
# DimPlot(hiprod_full, reduction = "umap", group.by = "Phase") +
#   labs(title = 'Cell cycle phase')
# 
# #mitoGenes distribution
# FeaturePlot(hiprod_full, reduction = "umap", features = "percent.mt", order = TRUE, label = F) & 
#   scale_color_viridis_c(option = "H", direction = -1, na.value = "grey50")
# 
# #riboGenes distribution
# FeaturePlot(hiprod_full, reduction = "umap", features = "percent.ribo", order = TRUE, label = F) & 
#   scale_color_viridis_c(option = "H", direction = -1, na.value = "grey50")

#6. DEG---------
# Idents(hiprod_full) <- "RNA_snn_res.0.1"
# 
# #For all clusters
# markers <- FindAllMarkers(hiprod_full, 
#                        logfc.threshold = 0.25, 
#                        test.use = "wilcox",  
#                        min.pct = 0.01, 
#                        min.diff.pct = 0.1,
#                        only.pos = T,
#                        verbose = T)
# write.xlsx(markers, file = "output/grouped/hiprod_full_ClusterMarkerGenes_20240820.xlsx", 
#            sheetName = 'res01', append = FALSE)

# #Cluster #3 vs #0
# markers_prod <- FindMarkers(hiprod_full,
#                             ident.1 = 3,
#                             ident.2 = 0,
#                             logfc.threshold = 0.25, 
#                             test.use = "wilcox", 
#                             min.pct = 0.01, 
#                             min.diff.pct = 0.1,
#                             only.pos = F,
#                             verbose = T)
# 
# write.xlsx(markers_prod, file = "output/grouped/hiprod_full_ClusterMarkerGenes2_20240820.xlsx", 
#            sheetName = '#3vs#0', append = FALSE)

# #Cluster #3 (inc. negative markers)
# markers_hiprod <- FindMarkers(hiprod_full,
#                             ident.1 = 3,
#                             logfc.threshold = 0.25, 
#                             test.use = "wilcox", 
#                             min.pct = 0.01, 
#                             min.diff.pct = 0.1,
#                             only.pos = F,
#                             verbose = T)
# 
# write.xlsx(markers_hiprod, file = "output/grouped/hiprod_full_ClusterMarkerGenes3_20240820.xlsx", 
#            sheetName = '#3vsAll', append = FALSE)

# #Volcano plots
# library(BiocManager)
# BiocManager::install("EnhancedVolcano")
# library(EnhancedVolcano)
# 
# EnhancedVolcano(markers_prod, 
#                 rownames(markers_prod),
#                 x ="avg_log2FC", 
#                 y ="p_val_adj",
#                 title = "Cluster #3 vs #0",
#                 subtitle = 'res=0.1',
#                 pCutoff = 0.001,
#                 FCcutoff = 0.585,
#                 legendPosition = "top",
#                 labSize = 4,
#                 pointSize = 1)



#7. Add metadata regarding AAV status -----------
AAVcells <- WhichCells(hiprod_full, expression = AAV2gs01 > 0.049)
notAAVcells <- WhichCells(hiprod_full, expression = AAV2gs01 < 0.049)

hiprod_full@meta.data$AAV <- ifelse(colnames(hiprod_full) %in% AAVcells, "Producer", "Non-producer")

DimPlot(hiprod_full, reduction = "pca", group.by = 'AAV', cols = c('gray93', '#E34A33')) +
  labs(title = 'All samples - AAV producers')


#8. %UMI: AdV, AAV, host ---------------
p1 <- VlnPlot(hiprod_full, 
              features = c("percent.AdV"),
              group.by = "orig.ident",
              pt.size = 0.3,
              alpha = 0.1,
              cols = c('gray35', '#E6A8B5', '#F4D35E', '#A7C5EB', '#8BAF9F', '#7B3B8B', '#B78B56'),
              ncol = 1) +
  geom_boxplot(width=0.15, fill="white") +
  NoLegend() +
  labs(title = 'AdV UMI per cell (%)')
p1
ggsave('output/QC/all_Vln_percentAdV.png')


p2 <- VlnPlot(hiprod_full, 
              features = c("percent.AAV"),
              group.by = "orig.ident",
              pt.size = 0.3,
              alpha = 0.1,
              cols = c('gray35', '#E6A8B5', '#F4D35E', '#A7C5EB', '#8BAF9F', '#7B3B8B', '#B78B56'),
              ncol = 1) +
  geom_boxplot(width=0.15, fill="white") +
  NoLegend() +
  labs(title = 'AAV cassette UMI per cell (%)')
p2
ggsave('output/QC/all_Vln_percentAAV.png')


p3 <- VlnPlot(hiprod_full, 
              features = c("percent.host"),
              group.by = "orig.ident",
              pt.size = 0.3,
              alpha = 0.1,
              cols = c('gray35', '#E6A8B5', '#F4D35E', '#A7C5EB', '#8BAF9F', '#7B3B8B', '#B78B56'),
              ncol = 1) +
  geom_boxplot(width=0.15, fill="white") +
  NoLegend() +
  labs(title = 'Host UMI per cell (%)')
p3
ggsave('output/QC/all_Vln_percenthost.png')


##Statistics
features_test <- c("percent.AdV", "percent.AAV", "percent.host")
test_data <- FetchData(hiprod_full,
                       vars = c(features_test, 'orig.ident'),
                       layer = 'data',
                       clean = FALSE)
samples_test <- c('t12H_inf_neg', 't12H_inf_pos', 't18H_inf_neg', 't18H_inf_pos')
test_data <- test_data[test_data$orig.ident %in% samples_test, ]

test_data$orig.ident <- as.factor(test_data$orig.ident)
CTMs <- test_data %>% ##check this
  group_by(orig.ident) %>%
  summarise(across(1:(ncol(test_data)-1), list(median = median, mean = mean)))

CTMs <- as.data.frame(CTMs)
write.xlsx(CTMs, 
           file = 'output/QC/CentralTendency_percenttranscripts_20250725.xlsx', 
           sheetName = 'allcells', append = FALSE)


test_data_AdV <- data.frame(cellID = rownames(test_data),
                            percentAdV = test_data$percent.AdV,
                            ident = test_data$orig.ident) %>%
  pivot_wider(names_from = ident, values_from = percentAdV)

test_data_AAV <- data.frame(cellID = rownames(test_data),
                            percentAAV = test_data$percent.AAV,
                            ident = test_data$orig.ident) %>%
  pivot_wider(names_from = ident, values_from = percentAAV)

test_data_host <- data.frame(cellID = rownames(test_data),
                            percenthost = test_data$percent.host,
                            ident = test_data$orig.ident) %>%
  pivot_wider(names_from = ident, values_from = percenthost)


columns <- c("t12h_negvspos","t18h_negvspos","neg_12vs18h","pos_12vs18h") 
wilcox_stats <- data.frame(matrix(nrow = 3, ncol = length(columns))) 
colnames(wilcox_stats) <- columns
rownames(wilcox_stats) <- c('percentAdV', 'percentAAV', 'percenthost')


results_wilcox <- list()
results_wilcox[[1]] <- wilcox.test(test_data_AdV$t12H_inf_neg, test_data_AdV$t12H_inf_pos, alternative = "two.sided")
results_wilcox[[2]] <- wilcox.test(test_data_AdV$t18H_inf_neg, test_data_AdV$t18H_inf_pos, alternative = "two.sided")
results_wilcox[[3]] <- wilcox.test(test_data_AdV$t12H_inf_neg, test_data_AdV$t18H_inf_neg, alternative = "two.sided")
results_wilcox[[4]] <- wilcox.test(test_data_AdV$t12H_inf_pos, test_data_AdV$t18H_inf_pos, alternative = "two.sided")

wilcox_stats[1,1] <- results_wilcox[[1]]$p.value
wilcox_stats[1,2] <- results_wilcox[[2]]$p.value
wilcox_stats[1,3] <- results_wilcox[[3]]$p.value
wilcox_stats[1,4] <- results_wilcox[[4]]$p.value

results_wilcox[[5]] <- wilcox.test(test_data_AAV$t12H_inf_neg, test_data_AAV$t12H_inf_pos, alternative = "two.sided")
results_wilcox[[6]] <- wilcox.test(test_data_AAV$t18H_inf_neg, test_data_AAV$t18H_inf_pos, alternative = "two.sided")
results_wilcox[[7]] <- wilcox.test(test_data_AAV$t12H_inf_neg, test_data_AAV$t18H_inf_neg, alternative = "two.sided")
results_wilcox[[8]] <- wilcox.test(test_data_AAV$t12H_inf_pos, test_data_AAV$t18H_inf_pos, alternative = "two.sided")

wilcox_stats[2,1] <- results_wilcox[[5]]$p.value
wilcox_stats[2,2] <- results_wilcox[[6]]$p.value
wilcox_stats[2,3] <- results_wilcox[[7]]$p.value
wilcox_stats[2,4] <- results_wilcox[[8]]$p.value

results_wilcox[[9]] <- wilcox.test(test_data_host$t12H_inf_neg, test_data_host$t12H_inf_pos, alternative = "two.sided")
results_wilcox[[10]] <- wilcox.test(test_data_host$t18H_inf_neg, test_data_host$t18H_inf_pos, alternative = "two.sided")
results_wilcox[[11]] <- wilcox.test(test_data_host$t12H_inf_neg, test_data_host$t18H_inf_neg, alternative = "two.sided")
results_wilcox[[12]] <- wilcox.test(test_data_host$t12H_inf_pos, test_data_host$t18H_inf_pos, alternative = "two.sided")

wilcox_stats[3,1] <- results_wilcox[[9]]$p.value
wilcox_stats[3,2] <- results_wilcox[[10]]$p.value
wilcox_stats[3,3] <- results_wilcox[[11]]$p.value
wilcox_stats[3,4] <- results_wilcox[[12]]$p.value

write.xlsx(wilcox_stats, 
           file = 'output/QC/CentralTendency_percenttranscripts_20250725.xlsx', 
           sheetName = 'allcells_stats', append = TRUE)



##Only producer cells##
prodsamples <- c('t12H_inf_neg', 't12H_inf_pos', 't18H_inf_neg', 't18H_inf_pos')
hiprod_AAV <- subset(hiprod_full, subset=(AAV2gs01>0.049) & (orig.ident %in% prodsamples))

p1 <- VlnPlot(hiprod_AAV, 
              features = c("percent.AdV"),
              group.by = "orig.ident",
              pt.size = 0.3,
              alpha = 0.3,
              cols = c('#E6A8B5', '#F4D35E', '#7B3B8B', '#B78B56'),
              ncol = 1) +
  geom_boxplot(width=0.15, fill="white") +
  NoLegend() +
  labs(title = 'AdV UMI per cell (%)')
p1
ggsave('output/QC/allProd_Vln_percentAdV.png')


p2 <- VlnPlot(hiprod_AAV, 
              features = c("percent.AAV"),
              group.by = "orig.ident",
              pt.size = 0.3,
              alpha = 0.3,
              cols = c('#E6A8B5', '#F4D35E', '#7B3B8B', '#B78B56'),
              ncol = 1) +
  geom_boxplot(width=0.15, fill="white") +
  NoLegend() +
  labs(title = 'AAV cassette UMI per cell (%)')
p2
ggsave('output/QC/allProd_Vln_percentAAV.png')


p3 <- VlnPlot(hiprod_AAV, 
              features = c("percent.host"),
              group.by = "orig.ident",
              pt.size = 0.3,
              alpha = 0.3,
              cols = c('#E6A8B5', '#F4D35E', '#7B3B8B', '#B78B56'),
              ncol = 1) +
  geom_boxplot(width=0.15, fill="white") +
  NoLegend() +
  labs(title = 'Host UMI per cell (%)')
p3
ggsave('output/QC/allProd_Vln_percenthost.png')


##Statistics
features_test <- c("percent.AdV", "percent.AAV", "percent.host")
test_data <- FetchData(hiprod_AAV,
                       vars = c(features_test, 'orig.ident'),
                       layer = 'data',
                       clean = FALSE)
samples_test <- c('t12H_inf_neg', 't12H_inf_pos', 't18H_inf_neg', 't18H_inf_pos')
test_data <- test_data[test_data$orig.ident %in% samples_test, ]

test_data$orig.ident <- as.factor(test_data$orig.ident)

CTMs <- test_data %>% 
  group_by(orig.ident) %>%
  summarise(across(1:(ncol(test_data) - 1), list(median = median, mean = mean)))

CTMs <- as.data.frame(CTMs)
write.xlsx(CTMs, 
           file = 'output/QC/CentralTendency_percenttranscripts_20250725.xlsx', 
           sheetName = 'producers', append = TRUE)


test_data_AdV <- data.frame(cellID = rownames(test_data),
                            percentAdV = test_data$percent.AdV,
                            ident = test_data$orig.ident) %>%
  pivot_wider(names_from = ident, values_from = percentAdV)

test_data_AAV <- data.frame(cellID = rownames(test_data),
                            percentAAV = test_data$percent.AAV,
                            ident = test_data$orig.ident) %>%
  pivot_wider(names_from = ident, values_from = percentAAV)

test_data_host <- data.frame(cellID = rownames(test_data),
                             percenthost = test_data$percent.host,
                             ident = test_data$orig.ident) %>%
  pivot_wider(names_from = ident, values_from = percenthost)


columns <- c("t12h_negvspos","t18h_negvspos","neg_12vs18h","pos_12vs18h") 
wilcox_stats <- data.frame(matrix(nrow = 3, ncol = length(columns))) 
colnames(wilcox_stats) <- columns
rownames(wilcox_stats) <- c('percentAdV', 'percentAAV', 'percenthost')


results_wilcox <- list()
results_wilcox[[1]] <- wilcox.test(test_data_AdV$t12H_inf_neg, test_data_AdV$t12H_inf_pos, alternative = "two.sided")
results_wilcox[[2]] <- wilcox.test(test_data_AdV$t18H_inf_neg, test_data_AdV$t18H_inf_pos, alternative = "two.sided")
results_wilcox[[3]] <- wilcox.test(test_data_AdV$t12H_inf_neg, test_data_AdV$t18H_inf_neg, alternative = "two.sided")
results_wilcox[[4]] <- wilcox.test(test_data_AdV$t12H_inf_pos, test_data_AdV$t18H_inf_pos, alternative = "two.sided")

wilcox_stats[1,1] <- results_wilcox[[1]]$p.value
wilcox_stats[1,2] <- results_wilcox[[2]]$p.value
wilcox_stats[1,3] <- results_wilcox[[3]]$p.value
wilcox_stats[1,4] <- results_wilcox[[4]]$p.value

results_wilcox[[5]] <- wilcox.test(test_data_AAV$t12H_inf_neg, test_data_AAV$t12H_inf_pos, alternative = "two.sided")
results_wilcox[[6]] <- wilcox.test(test_data_AAV$t18H_inf_neg, test_data_AAV$t18H_inf_pos, alternative = "two.sided")
results_wilcox[[7]] <- wilcox.test(test_data_AAV$t12H_inf_neg, test_data_AAV$t18H_inf_neg, alternative = "two.sided")
results_wilcox[[8]] <- wilcox.test(test_data_AAV$t12H_inf_pos, test_data_AAV$t18H_inf_pos, alternative = "two.sided")

wilcox_stats[2,1] <- results_wilcox[[5]]$p.value
wilcox_stats[2,2] <- results_wilcox[[6]]$p.value
wilcox_stats[2,3] <- results_wilcox[[7]]$p.value
wilcox_stats[2,4] <- results_wilcox[[8]]$p.value

results_wilcox[[9]] <- wilcox.test(test_data_host$t12H_inf_neg, test_data_host$t12H_inf_pos, alternative = "two.sided")
results_wilcox[[10]] <- wilcox.test(test_data_host$t18H_inf_neg, test_data_host$t18H_inf_pos, alternative = "two.sided")
results_wilcox[[11]] <- wilcox.test(test_data_host$t12H_inf_neg, test_data_host$t18H_inf_neg, alternative = "two.sided")
results_wilcox[[12]] <- wilcox.test(test_data_host$t12H_inf_pos, test_data_host$t18H_inf_pos, alternative = "two.sided")

wilcox_stats[3,1] <- results_wilcox[[9]]$p.value
wilcox_stats[3,2] <- results_wilcox[[10]]$p.value
wilcox_stats[3,3] <- results_wilcox[[11]]$p.value
wilcox_stats[3,4] <- results_wilcox[[12]]$p.value

write.xlsx(wilcox_stats, 
           file = 'output/QC/CentralTendency_percenttranscripts_20250725.xlsx', 
           sheetName = 'producers_stats', append = TRUE)



