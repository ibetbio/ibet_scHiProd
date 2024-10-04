library(dplyr)
library(Seurat)
library(patchwork)
library(tidyverse)
library(cowplot)
library(xlsx)
library(RColorBrewer)
library(viridis)

#LOADS-----------
samples <- c('DB006_01', 'DB007_01', 'DB008_01', 'DB008_20', 'DB012_01', 'DB017_01',
             'DB017_19', 'DB030_01', 'DB030_19', 'DB033_01', 'DB033_19', 'DB034_01',
             'DB034_19', 'HD40', 'HD94')

#LOAD filtered datasets w/ metadata into a list
object_pp_list <- list()

for (i in 1:length(samples)) {
  object_pp_list[[i]] <- readRDS(file = paste0('data/processed/1_preprocessed/', 
                                               samples[[i]], '_preprocess.rds'))
}

#LOAD exp.processed datasets into a list
object_ep_list <- list()

for (i in 8:15) {
  object_ep_list[[i]] <- readRDS(file = paste0('data/processed/2_exploratory/', 
                                               samples[[i]], '_expprocess.rds'))
}

#LOAD def.processed datasets into a list
object_dp_list <- list()
obj_input <- c(1,2,3,5,6,8,10,12,14,15)

for (i in obj_input) {
  object_dp_list[[i]] <- readRDS(file = paste0('data/processed/3_definitive/', 
                                               samples[[i]], '_defprocess.rds'))
}

#LOAD def.processed (+RBC filtered) datasets into a list
object_dp_list <- list()
obj_input <- c(1,2,3,5,6,8,10,12,14,15)

for (i in obj_input) {
  object_dp_list[[i]] <- readRDS(file = paste0('data/processed/3_definitive/', 
                                               samples[[i]], '_RBCfilt.rds'))
}

#SAVES ---------- 
#exploratory processing
for (i in 1:length(samples)) {
  saveRDS(object_pp_list[[i]], 
          file = paste0('data/processed/2_exploratory/', samples[[i]], '_expprocess.rds'))
}

#definitive processing
for (i in c(1,2,3,5,6,8,10,12,14,15)) {
  saveRDS(object_dp_list[[i]], 
          file = paste0('data/processed/3_definitive/', samples[[i]], '_defprocess.rds'))
}


#1.Exploratory processing for QC---------
#Normalization + VST + HVG selection + scaling
for (i in 1:length(samples)) {
  object_pp_list[[i]] <- NormalizeData(object_pp_list[[i]], normalization.method = "LogNormalize",
                                       scale.factor = 10000, verbose = TRUE)
  
  object_pp_list[[i]] <- FindVariableFeatures(object_pp_list[[i]], selection.method = "vst", 
                                              nfeatures = 2000, verbose = TRUE)
  
  object_pp_list[[i]] <- ScaleData(object_pp_list[[i]], do.scale = TRUE, do.center = TRUE, 
                                   verbose = TRUE)
}

#Perform PCA
#PCA will only be run on scaled data from the variable features identified previously
for (i in 1:length(samples)) {
  object_pp_list[[i]] <- RunPCA(object_pp_list[[i]], verbose = FALSE)
}

obj_count <- 15
DimPlot(object_pp_list[[obj_count]], reduction = "pca")
ElbowPlot(object_pp_list[[obj_count]], ndims = 20, reduction = "pca")

#Calculate UMAP (prelim)
for (i in 1:length(samples)) {
  object_pp_list[[i]] <- FindNeighbors(object = object_pp_list[[i]], dims = 1:18)
  object_pp_list[[i]] <- FindClusters(object = object_pp_list[[i]], resolution = 0.3)
  object_pp_list[[i]] <- RunUMAP(object_pp_list[[i]], dims=1:18, reduction="pca")
}

DimPlot(object_pp_list[[1]], reduction = "umap", label = FALSE)


#2.QC: cell cycle distribution--------
load("data/raw/cycle.rda")
for (i in 1:length(samples)) {
  object_pp_list[[i]] <- CellCycleScoring(object_pp_list[[i]], g2m.features = g2m_genes, s.features = s_genes)
}

#Visualize: on PCA plot, colored & separated by cell cycle phase
#DimPlot(object_pp_list[[1]], reduction = "pca", group.by = "Phase", split.by = "Phase")

#Visualize: on UMAP plot, separated by cell cycle phase
DimPlot(object_pp_list[[15]], reduction = "umap", split.by = "Phase") + NoLegend()


#3. QC: mitoGenes distribution----------
FeaturePlot(object_pp_list[[15]], reduction = "umap", features = "percent.mt", order = TRUE, label = TRUE)

#By quartile
for (i in 1:length(samples)) {
  mitoquartile <- summary(object_pp_list[[i]]@meta.data$percent.mt)
  object_pp_list[[i]]@meta.data$mt.quartile <- cut(object_pp_list[[i]]@meta.data$percent.mt, 
                                                   breaks = c(-Inf, mitoquartile[[2]], mitoquartile[[3]], mitoquartile[[5]], Inf), 
                                                   labels = c("Low", "Med-low", "Med-high", "High"))
}

#Visualize: on UMAP plot, separated by mitoGenes quartile
DimPlot(object_pp_list[[15]], reduction = "umap", split.by = "mt.quartile") + NoLegend()


#4. QC: riboGenes distribution-------
#By quartile
for (i in 1:length(samples)) {
  riboquartile <- summary(object_pp_list[[i]]@meta.data$percent.ribo)
  object_pp_list[[i]]@meta.data$ribo.quartile <- cut(object_pp_list[[i]]@meta.data$percent.ribo, 
                                                   breaks = c(-Inf, riboquartile[[2]], riboquartile[[3]], riboquartile[[5]], Inf), 
                                                   labels = c("Low", "Med-low", "Med-high", "High"))
}

#Visualize: on UMAP plot, separated by riboGenes quartile
DimPlot(object_pp_list[[15]], reduction = "umap", split.by = "ribo.quartile") + NoLegend()


#5. Definitive processing----------
#Convert the RNA assay (currently a v5 assay) to a v3 assay, set it as default
for (i in 11:15) {
  object_ep_list[[i]][["RNA"]] <- as(object = object_ep_list[[i]][["RNA"]], Class = "Assay")
}

##For datasets in which v3 Assay was incorrectly labeled:
#Keep only v3 Assay
for (i in c(1,2,3,5)){
  object_dp_list[[i]] <- DietSeurat(object_dp_list[[i]], assays = 'RNA3', dimreducs = 'pca', graphs = NULL, misc = TRUE)
}

#Duplicate 'RNA3' as 'RNA', delete 'RNA3'
for (i in c(1,2,3,5)){
  object_dp_list[[i]][['RNA']] <- object_dp_list[[i]][['RNA3']]
  DefaultAssay(object_dp_list[[i]]) <- 'RNA'
  object_dp_list[[i]] <- DietSeurat(object_dp_list[[i]], assays = 'RNA', dimreducs = 'pca', graphs = NULL, misc = TRUE)
}
##Re-create all object slots associated with previous assay naming (PCA, UMAP)!


#Re-scale log-normalized data (HVGs), regressing out riboGenes
for (i in 11:15) {
  object_ep_list[[i]] <- ScaleData(object_ep_list[[i]], vars.to.regress = 'percent.ribo', 
                                   do.scale = TRUE, do.center = TRUE, verbose = TRUE)
}

#Perform PCA
#PCA will only be run on scaled data from the variable features identified previously
for (i in obj_input) {
  object_dp_list[[i]] <- RunPCA(object_dp_list[[i]], verbose = FALSE)
}
gc()
for (i in 11:15) {
  object_ep_list[[i]] <- JackStraw(object_ep_list[[i]],
                                           reduction = "pca",
                                           assay = 'RNA',
                                           dims = 40, verbose = TRUE)
  object_ep_list[[i]] <- ScoreJackStraw(object_ep_list[[i]],
                                                dims = 1:40, do.plot = FALSE)
}

#Visualize PCA data
#Only need to define a priori which object and which PCs to analyse/visualize, 
##plots will be generated w/ same x and y axis range and aspect ratio 1.
obj_count <- 15
PCs_plot <- c(1,2)
PCs_plot <- c(3,4)

low_axis <- min(c(min(Embeddings(object_ep_list[[obj_count]], reduction = "pca")[,PCs_plot[1]]), 
                  min(Embeddings(object_ep_list[[obj_count]], reduction = "pca")[,PCs_plot[2]])))

high_axis <- max(c(max(Embeddings(object_ep_list[[obj_count]], reduction = "pca")[,PCs_plot[1]]), 
                   max(Embeddings(object_ep_list[[obj_count]], reduction = "pca")[,PCs_plot[2]])))

DimPlot(object_ep_list[[obj_count]], reduction = "pca", dims = PCs_plot) +
  xlim(low_axis, high_axis) + ylim(low_axis, high_axis) +
  theme(aspect.ratio=1)

ElbowPlot(object_ep_list[[obj_count]], ndims = 40, reduction = "pca")
JackStrawPlot(object_ep_list[[obj_count]], dims = 1:20)

#6. Clustering & annotation (individual sample QC)----------
#Clustering
for (i in obj_input) {
  object_dp_list[[i]] <- FindNeighbors(object = object_dp_list[[i]], dims = 1:20)
  object_dp_list[[i]] <- FindClusters(object = object_dp_list[[i]], resolution = c(0.2, 0.3, 0.4, 0.5))
  object_dp_list[[i]] <- RunUMAP(object_dp_list[[i]], dims=1:20, reduction="pca")
}

#Cluster cell count
for (j in 2:5) {
  for (i in obj_input) {
    Idents(object = object_dp_list[[i]]) <- paste0("RNA_snn_res.0.", j)
    countclustercells <- FetchData(object_dp_list[[i]], 
                                   vars = c("ident", "orig.ident")) %>%
      dplyr::count(ident, orig.ident) %>%
      tidyr::spread(ident, n)
    if ((j==2) & (i==1)) {
      write.xlsx(countclustercells, 
                 file = 'output/Cluster_CellCounts_20240709.xlsx', 
                 sheetName = paste0(samples[[i]], '_res0.', j), append = FALSE)
    } else {
      write.xlsx(countclustercells, 
                 file = 'output/Cluster_CellCounts_20240709.xlsx', 
                 sheetName = paste0(samples[[i]], '_res0.', j), append = TRUE)
    }
  }
}

#Cluster annotation (marker genes)
for (i in 8:11) {
  markers_list <- FindAllMarkers(object_ep_list[[i]], verbose = TRUE, logfc.threshold = 0.25, 
                                 min.pct = 0.1, min.diff.pct = 0.25, only.pos = TRUE)
  gc()
  if (i==1) {
    write.xlsx(markers_list, file = 'output/Cluster_MarkerGenes_20240514.xlsx', 
               sheetName = paste0(samples[[i]], '_res0.3'), append = FALSE)
  } else {
    write.xlsx(markers_list, file = 'output/Cluster_MarkerGenes_20240514.xlsx', 
               sheetName = paste0(samples[[i]], '_res0.3'), append = TRUE)
  }
}


#7. Visualization-----------
#Visualize UMAP projection
DimPlot(object_ep_list[[15]], reduction = "umap", label = FALSE)
  
#Visualize canonical lineage genes in heatmap
canonical_markers <- c('CD3D', 'CD3E', 'CD3G', 'TRAC', 'TRBC1', 'CD8A', 'CD8B', 'CD4',
                       'FOXP3', 'TRDC', 'TRGC2', 'KLRB1', 
                       'IL7R', 'SELL', "CCR7", 'LEF1', 
                       'KLRG1', 'GZMH', 'GZMK',
                       'NKG7', 'GZMB', 'PRF1', 'NCAM1',
                       'MKI67', 'PCLAF', 'RRM2',
                       'MS4A1', 'BANK1', 'IGHM', 'CD79A',
                       'HLA-DRA', 'HLA-DPA1', 'CD74', 'CLEC10A',
                       'TCF4', 'ITM2C', 'IRF8',
                       'LYZ', 'AIF1', 'S100A9', 'FCN1',
                       'FCGR3A', 'IFITM3', 'MS4A7',
                       'CDK6', 'SOX4', 'STMN1',
                       'PPBP', 'PF4')

DoHeatmap(object = object_ep_list[[7]], features = canonical_markers, group.by = "ident", 
          draw.lines = TRUE, lines.width = 50, group.bar = TRUE,  
          angle = 0,  slot = "data", assay = "RNA", label = TRUE, combine = TRUE) + 
  scale_fill_viridis(option = "viridis")  
  
#Visualize UMI count + riboGenes on UMAP projection
FeaturePlot(object = object_ep_list[[15]], features = c('nCount_RNA', 'percent.ribo')) &
  scale_colour_gradientn(colours = brewer.pal(n = 7, name = "Reds"))

#Visualize lineage reference genes in violin plot
monocytegenes <- c("LYZ", "MS4A7", "S100A9", "MNDA", "CD14", "FCN1")
pantcellgenes <- c("CD3D", "CD3E", "CD3G", "TRAC", "TRBC1", "IL7R")
cd4genes <- c("LTB", "CD4", "FOXP3", "MAL")
cd8genes <- c("CD8A", "CD8B", "HCST", "CTSW", "LINC02446")
gammadeltagenes <- c("TRDC", "TRGC2", "KLRB1")
nkgenes <- c("NKG7", "GZMB", "FCGR3A", "GNLY", "NCAM1", "KLRF1", 'XCL1', 'KLRC1')
bcellgenes <- c("MS4A1", "BANK1", "IGHM", "CD79A", "CD74", "HLA-DQA1")
dendriticgenes <- c("HLA-DPA1", "HLA-DRA", "HLA-DMA", "HLA-DQA1", "CLEC10A", 'TCF4')
prolifgenes <- c('MKI67', 'PCLAF', 'RRM2')
plateletgenes <- c('PPBP', 'PF4', 'CAVIN2')
erythrogenes <- c('HBB', 'HBA1', 'HBA2')

VlnPlot(object_ep_list[[15]], features = erythrogenes, pt.size = 0)

#8. Filtering out RBC------------
#Check if filtering parameters only remove RBC
obj_input <- c(1,2,5,6,8,10,12,14,15)
object_list_RBC <- list()
for (i in obj_input) {
  object_list_RBC[[i]] <- subset(object_ep_list[[i]], 
                                 subset = (HBB > 0.2 & HBA1 > 0.2) | (HBB > 0.2 & HBA2 > 0.2), 
                                 invert = FALSE)
  object_list_RBC[[i]]@meta.data$celltype <- 'RBC'
}

object_list_RBC[[3]] <- subset(object_ep_list[[3]], 
                               subset = HBA1 > 0.2 & HBA2 > 0.2, 
                               invert = FALSE)
object_list_RBC[[3]]@meta.data$celltype <- 'RBC'


VlnPlot(object_list_RBC[[2]], features = monocytegenes, 
        group.by = 'celltype' , pt.size = 0)


#Remove RBC
obj_input <- c(1,2,5,6,8,10,12,14,15)
for (i in obj_input) {
  object_ep_list[[i]] <- subset(object_ep_list[[i]], 
                                 subset = (HBB > 0.2 & HBA1 > 0.2) | (HBB > 0.2 & HBA2 > 0.2), 
                                 invert = TRUE)
}

##Obj3 had to be done separately because there is no feature 'HBB'
object_ep_list[[3]] <- subset(object_ep_list[[3]], 
                               subset = HBA1 > 0.2 & HBA2 > 0.2, 
                               invert = TRUE)

