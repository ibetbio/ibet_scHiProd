library(BiocManager)
library(dplyr)
library(patchwork)
library(tidyverse)
library(cowplot)
library(Seurat)
library(xlsx)
library(RColorBrewer)
library(viridis)


#1.Exploring Dyno package ------------
library(dyno)
#Prepare data to input in dyno package
##Load samples of interest
samples <- c('t0H', 't12H_inf_neg', 't12H_inf_pos', 't18H_inf_neg', 't18H_inf_pos')
object_list <- list()
for (i in 1:length(samples)) {
  object_list[[i]] <- readRDS(file = paste0('data/processed_2/1_Clustering/', samples[[i]], '_virusscores.rds'))
}

##Merge and re-normalize
hiprod_merge <- merge(object_list[[1]], 
                     y = c(object_list[[2]], object_list[[3]], object_list[[4]], object_list[[5]]), 
                     add.cell.ids = c("t0", "t12IN", "t12IP", 't18IN', 't18IP'), 
                     project = "HiProd")

rm(object_list)

hiprod_merge <- NormalizeData(hiprod_merge, normalization.method = "LogNormalize", scale.factor = 10000, verbose = TRUE)

##Create a wrapper object with expression and counts
library(Matrix)
countdata <- t(hiprod_merge@assays$RNA@counts)
normdata <- t(hiprod_merge@assays$RNA@data)

hiprod_wrap <- dynwrap::wrap_expression(expression = normdata, 
                               counts = countdata)

rm(countdata)
rm(normdata)


#Explore possible methods for trajectory inference
guidelines <- guidelines_shiny(hiprod_wrap)
guidelines$answers
guidelines$methods_selected


#Running TI methods from within dyno package
##Testing docker installation
dynwrap::test_docker_installation(detailed = TRUE)


#2. Prepare datasets for input---------
##Load samples of interest
samples <- c('t0H', 't12H_inf_neg', 't12H_inf_pos', 't18H_inf_neg', 't18H_inf_pos')
object_list <- list()
for (i in 1:length(samples)) {
  object_list[[i]] <- readRDS(file = paste0('data/processed_2/1_Clustering/', samples[[i]], '_virusscores.rds'))
}

##Merge and re-process until clustering
hiprod_merge <- merge(object_list[[1]], 
                      y = c(object_list[[2]], object_list[[3]], object_list[[4]], object_list[[5]]), 
                      add.cell.ids = c("t0", "t12IN", "t12IP", 't18IN', 't18IP'), 
                      project = "HiProd")

rm(object_list)

hiprod_merge <- hiprod_merge %>%
  NormalizeData(normalization.method = "LogNormalize", scale.factor = 10000, verbose = TRUE) %>%
  FindVariableFeatures(selection.method = "vst", nfeatures = 2000, verbose = TRUE) %>%
  ScaleData(do.scale = TRUE, do.center = TRUE, verbose = TRUE) %>%
  RunPCA(verbose = FALSE)

ElbowPlot(hiprod_merge, ndims = 30, reduction = "pca") +
  geom_hline(yintercept = 2)

hiprod_merge <- hiprod_merge %>%
  JackStraw(reduction = "pca",
            assay = 'RNA',
            dims = 50, 
            verbose = TRUE) %>%
  ScoreJackStraw(dims = 1:50, 
                 do.plot = FALSE)

JackStrawPlot(hiprod_merge, dims = 1:50)

hiprod_merge <- hiprod_merge %>%
  FindNeighbors(dims = 1:14) %>%   
  FindClusters(resolution = c(0.1, 0.2, 0.3, 0.4)) %>%
  RunUMAP(dims = 1:14, reduction = "pca")

Idents(hiprod_merge) <- 'RNA_snn_res.0.1'
DimPlot(hiprod_merge, reduction = "umap", group.by = "AAV", cols = c('gray93', '#E34A33'))
DimPlot(hiprod_merge, reduction = "umap", group.by = "orig.ident")
DimPlot(hiprod_merge, reduction = "umap", group.by = "RNA_snn_res.0.2")
DimPlot(hiprod_merge, reduction = "pca", group.by = "RNA_snn_res.0.4")
DimPlot(hiprod_merge, reduction = "pca", group.by = "AAV", cols = c('gray93', '#E34A33'))
FeaturePlot(hiprod_merge, reduction = "pca", features = 'AAV2gs01') +
  scale_colour_gradientn(colours = brewer.pal(n = 9, name = "Reds"))


saveRDS(hiprod_merge, file = 'data/processed_2/hiprod_merge.rds')

#2.1. Explore clustering resoltions----------

cluster_res <- c('0.1', '0.2', '0.3', '0.4')
countclustercells <- list()

for (j in cluster_res) {
  Idents(object = hiprod_merge) <- paste0("RNA_snn_res.", j)
  countclustercells[[j]] <- FetchData(hiprod_merge, vars = c("ident", "orig.ident")) %>%
    dplyr::count(ident, orig.ident) %>%
    tidyr::spread(ident, n)
  if (j=='0.1') {
    write.xlsx(countclustercells[[j]], 
               file = 'output/trajectoryinference/hiprod_merge_ClusterCellCounts_20250321.xlsx', 
               sheetName = paste0('res', j), append = FALSE)
  } else {
    write.xlsx(countclustercells[[j]], 
               file = 'output/trajectoryinference/hiprod_merge_ClusterCellCounts_20250321.xlsx', 
               sheetName = paste0('res', j), append = TRUE)
  }
}

countclustercells <- list()
for (j in cluster_res) {
  Idents(object = hiprod_merge) <- paste0("RNA_snn_res.", j)
  countclustercells[[j]] <- FetchData(hiprod_merge, vars = c("ident", "AAV")) %>%
    dplyr::count(ident, AAV) %>%
    tidyr::spread(ident, n)
    write.xlsx(countclustercells[[j]], 
               file = 'output/trajectoryinference/hiprod_merge_ClusterCellCounts_20250321.xlsx', 
               sheetName = paste0('res', j, '_AAV'), append = TRUE)
}


hiprod_AAV <- subset(hiprod_merge, subset=(AAV2gs01>0.049)) %>%
  NormalizeData(normalization.method = "LogNormalize", scale.factor = 10000, verbose = TRUE) %>%
  FindVariableFeatures(selection.method = "vst", nfeatures = 2000, verbose = TRUE) %>%
  ScaleData(do.scale = TRUE, do.center = TRUE, verbose = TRUE) %>%
  RunPCA(verbose = FALSE)

VlnPlot(hiprod_AAV, 
        features = 'AAV2gs01',
        group.by = "RNA_snn_res.0.1",
        pt.size = 0.2) +
  geom_boxplot(width=0.1, fill="white") +
  NoLegend()

#3. Slingshot-----------
##OPTION 1 - Convert to SCE object--------
hiprod_SCE <- as.SingleCellExperiment(hiprod_merge)
hiprod_SCE

#Slingshot
library(SingleCellExperiment)
library(slingshot)
library(DelayedMatrixStats)

hiprod_SCE <- slingshot(hiprod_SCE, clusterLabels = 'RNA_snn_res.0.2', reducedDim = 'PCA')

plot(reducedDims(hiprod_SCE)$PCA, 
     col = brewer.pal(9,'Set1')[hiprod_SCE$RNA_snn_res.0.2], 
     pch = 16, 
     cex = 0.5,
     asp = 1)
lines(SlingshotDataSet(hiprod_SCE),
      lwd=2, 
      type = 'lineages', 
      col = 'black')
lines(SlingshotDataSet(hiprod_SCE),
      lwd=2, 
      type = 'curves', 
      col = 'black')
saveRDS(hiprod_SCE, file = 'data/processed_2/hiprod_SCE_slingshot.rds')


##OPTION 2 - extract data to be passed to Slingshot---------
dimred <- hiprod_merge@reductions$pca@cell.embeddings[, 1:34]
clustering <- hiprod_merge$RNA_snn_res.0.3
prodstatus <- hiprod_merge$AAV



#Slingshot
library(slingshot)
library(DelayedMatrixStats)

set.seed(1)

##Lineages---------
lineages <- getLineages(data = dimred,
                        clusterLabels = clustering,
                        dist.method = "slingshot", # It can be: "simple", "scaled.full", "scaled.diag", "slingshot" or "mnn"
                        end.clus = '0')
lineages@metadata$lineages

colors <- brewer.pal(length(levels(clustering)),'Set1')[clustering]

library(scales)
colors <- hue_pal()(length(levels(clustering)))[clustering]

mm <- sparse.model.matrix(~ 0 + factor(clustering)) #Calculate cluster centroids (for plotting the labels later)
colnames(mm) <- levels(factor(clustering))
centroids <- as.matrix(t(t(dimred) %*% mm) / Matrix::colSums(mm))
rm(mm)

{
  plot(dimred, 
      col = colors, 
      pch = 16, 
      cex = 0.3,
      asp = 1)
  lines(as.SlingshotDataSet(lineages), 
        lwd = 2, 
        type = 'lineages', 
        col = "black", 
        cex = 2)
  text(centroids, 
       labels = rownames(centroids), 
       cex = 0.8, 
       font = 2, 
       col = "white")
  }



##Principal curves----------
curves <- getCurves(data = lineages,
                    approx_points = 150,
                    thresh = 0.001,
                    stretch = 2,
                    allow.breaks = F,
                    shrink = T)
{
  plot(dimred, 
      col = colors, 
      pch = 16, 
      cex = 0.3,
      asp = 1)
  lines(as.SlingshotDataSet(curves), 
        lwd = 2, 
        type = 'curves', 
        col = "black", 
        cex = 2)
  text(centroids, 
       labels = rownames(centroids), 
       cex = 2, 
       font = 1, 
       col = "black")
  }


##Pseudotime---------
pseudotime <- slingPseudotime(curves, na = FALSE)
cellWeights <- slingCurveWeights(curves)
lineage_names <- colnames(pseudotime)

pal <- viridis(100, end = 0.95)

###By lineage
colors <- pal[cut(pseudotime[,lineage_names[1]], breaks = 100)]
range <- seq(min(pseudotime), max(pseudotime), length.out = 6) %>%
  round(digits = 0)

{
  plot(dimred, 
       col = colors, 
       pch = 16, 
       cex = 0.3,
       asp = 1,
       main = lineage_names[1])
  legend("bottomleft",
         title = 'Pseudotime',
         col = viridis(6),
         legend = as.character(range),  
         pch = 16)
  lines(as.SlingshotDataSet(lineages), 
        lwd = 2, 
        type = 'lineages', 
        col = "black", 
        cex = 2)
  text(centroids, 
       labels = rownames(centroids), 
       cex = 0.8, 
       font = 2, 
       col = "white")
}


#Pseudotime of each Cluster
library(ggbeeswarm)

pseudotime.df <- as.data.frame(pseudotime)
pseudotime.df[['cluster']] <- clustering
pseudotime.df[['producers']] <- prodstatus

ggplot(pseudotime.df, aes(x = Lineage1, y = clustering, 
                          colour = clustering)) +
  geom_quasirandom(groupOnX = FALSE) + 
  theme_classic() +
  labs(title = 'Cells ordered by Slingshot pseudotime',
       x = "Pseudotime - Lineage 1",
       y = "Cluster (res 0.3)") #+
#scale_colour_manual(values = my_color)

ggplot(pseudotime.df, aes(x = Lineage1, y = prodstatus, 
                         colour = prodstatus)) +
  geom_quasirandom(groupOnX = FALSE) + 
  theme_classic() +
  labs(title = 'Cells ordered by Slingshot pseudotime',
       x = "Pseudotime - Lineage 1",
       y = "Producer status") #+
  #scale_colour_manual(values = my_color)

###Combining pseudotimes of all lineages
pseudotime.df2 <- pseudotime.df
pseudotime.df2[['Global']] <- rowMeans(pseudotime)
pseudotime.df2[['Global']] <- pseudotime.df2[['Global']] / max(pseudotime.df2[['Global']])
pseudotime.df2 <- dplyr::arrange(pseudotime.df2, Global)

pal <- viridis(100, end = 0.95)
colors <- pal[cut(pseudotime.df2[['Global']], breaks = 100)]
range <- seq(min(pseudotime.df2[['Global']]), max(pseudotime.df2[['Global']]), length.out = 6) %>%
  round(digits = 2)


{
  plot(dimred[rownames(pseudotime.df),], #To ensure cells are plotted in increasing order of pseudotime
       col = colors, 
       pch = 16, 
       cex = 0.3,
       asp = 1,
       main = 'Global pseudotime')
  legend("bottomleft",
         title = 'Pseudotime',
         col = viridis(6),
         legend = as.character(range),  
         pch = 16)
  lines(as.SlingshotDataSet(lineages), 
        lwd = 2, 
        type = 'lineages', 
        col = "black", 
        cex = 2)
  text(centroids, 
       labels = rownames(centroids), 
       cex = 0.8, 
       font = 2, 
       col = "white")
}

#Pseudotime of each Cluster
library(ggbeeswarm)

ggplot(pseudotime.df2, aes(x = Global, y = clustering, 
                          colour = clustering)) +
  geom_quasirandom(groupOnX = FALSE) + 
  theme_classic() +
  labs(title = 'Cells ordered by Slingshot pseudotime',
       x = "Pseudotime - Global",
       y = "Cluster (res 0.4)") #+
#scale_colour_manual(values = my_color)

ggplot(pseudotime.df2, aes(x = Global, y = prodstatus, 
                          colour = prodstatus)) +
  geom_quasirandom(groupOnX = FALSE) + 
  theme_classic() +
  labs(title = 'Cells ordered by Slingshot pseudotime',
       x = "Pseudotime - Global",
       y = "Producer status") #+
#scale_colour_manual(values = my_color)



##Genes across pseudotime--------
BiocManager::install("tradeSeq")
library(tradeSeq)

counts <- as.matrix(hiprod_merge@assays$RNA@counts[hiprod_merge@assays$RNA@var.features, ])

#Subsampling cells and filtering genes (to speed up computation) - exploratory
cell_names <- sample(colnames(counts), size = 2278, replace = F)
gene_names <- rownames(counts[rowSums(counts > 5) > ncol(counts)/100, ])


#Selecting parameter k
set.seed(32)
k_selection <- evaluateK(counts = counts[gene_names, cell_names], 
                         pseudotime = pseudotime[cell_names,], 
                         cellWeights = cellWeights[cell_names,],
                         k=3:8, 
                         nGenes = 100, 
                         verbose = FALSE, 
                         plot = TRUE)

#Fitting NB-GAM model
set.seed(1)
GAM_fit <- fitGAM(counts = counts[gene_names, cell_names], 
                  pseudotime = pseudotime[cell_names,], 
                  cellWeights = cellWeights[cell_names,],
                  nknots = 7, #chosen from previous step 
                  verbose = FALSE)

plotGeneCount(curves, clusters = clustering, models = GAM_fit) #what's this for??

#Statistical testing of genes
testing <- associationTest(GAM_fit)
testing$fdr <- p.adjust(testing$pvalue, method = "fdr")
testing$gene <- rownames(testing)

testing <- arrange(testing, pvalue, desc(meanLogFC))

#Plotting one gene at a time
plotGeneCount(curves[cell_names,], 
              clusters = clustering, 
              models = GAM_fit,
              counts = counts[gene_names, cell_names],
              gene = 'IX')

plotSmoothers(GAM_fit, counts[gene_names, cell_names], gene = 'IX')
