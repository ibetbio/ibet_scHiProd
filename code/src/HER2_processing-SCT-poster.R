library(dplyr)
library(Seurat)
library(patchwork)
library(tidyverse)
library(cowplot)
library(xlsx)
library(RColorBrewer)
library(viridis)
library(clustree)

#LOADS-----------
samples <- c('DB006_01', 'DB007_01', 'DB008_01', 'DB008_20', 'DB012_01', 'DB017_01',
             'DB017_19', 'DB030_01', 'DB030_19', 'DB033_01', 'DB033_19', 'DB034_01',
             'DB034_19', 'HD40', 'HD94')

#LOAD RBC-filtered datasets into a list
object_list <- list()
obj_input <- c(1,2,3,5,6,8,10,12,14,15)

for (i in obj_input) {
  object_list[[i]] <- readRDS(file = paste0('data/processed/3_definitive/', 
                                               samples[[i]], '_RBCfilt.rds'))
}

#LOAD Integrated datasets
HDintegrated <- readRDS(file = 'data/processed/4_SCT/HD_int.rds')
HER2integrated <- readRDS(file = 'data/processed/4_SCT/HER2_int.rds')

#LOAD subsets as a list
subsets <- c('mono_subset', 'T_subset', 'NK_subset', 'B_subset', 'DC_subset')
subset_list <- list()
for (i in 1:3) {
  subset_list[[i]] <- readRDS(file = paste0('data/processed/4_SCT/int_clean_subsets/',
                                            subsets[[i]], '.rds'))
}


#SAVES -------------
#SCT processed
for (i in c(6, 8, 10, 12, 14, 15)) {
  saveRDS(object_list[[i]], 
          file = paste0('data/processed/4_SCT/', samples[[i]], '_SCT.rds'))
}

#integrated
saveRDS(HDintegrated, file = 'data/processed/4_SCT/HD_int.rds')
saveRDS(HER2integrated, file = 'data/processed/4_SCT/HER2_int.rds')
saveRDS(HER2integrated_cl, file = 'data/processed/4_SCT/HER2_int_clean.rds')

#subset
saveRDS(mono_subset, file = 'data/processed/4_SCT/int_clean_subsets/mono_subset.rds')
saveRDS(T_subset, file = 'data/processed/4_SCT/int_clean_subsets/T_subset.rds')
saveRDS(NK_subset, file = 'data/processed/4_SCT/int_clean_subsets/NK_subset.rds')
saveRDS(B_subset, file = 'data/processed/4_SCT/int_clean_subsets/B_subset.rds')
saveRDS(DC_subset, file = 'data/processed/4_SCT/int_clean_subsets/DC_subset.rds')

saveRDS(subset_list[[1]], file = 'data/processed/4_SCT/int_clean_subsets/mono_subset.rds')
saveRDS(subset_list[[2]], file = 'data/processed/4_SCT/int_clean_subsets/T_subset.rds')
saveRDS(subset_list[[3]], file = 'data/processed/4_SCT/int_clean_subsets/NK_subset.rds')
saveRDS(subset_list[[4]], file = 'data/processed/4_SCT/int_clean_subsets/B_subset.rds')
saveRDS(subset_list[[5]], file = 'data/processed/4_SCT/int_clean_subsets/DC_subset.rds')

#1. SCTransform + PCA-----
#Eliminate v5 Assay
for (i in c(1,2,3,5)){
  object_list[[i]] <- DietSeurat(object_list[[i]], assays = 'RNA3', dimreducs = NULL, graphs = NULL, misc = TRUE)
}

#Perform separately for first 4 datasets because assay name is not the same
plot_list <- list()

for (i in c(1,2,3,5)) {
  object_list[[i]] <- SCTransform(object_list[[i]], assay = 'RNA3',
                                  variable.features.n = 3000,
                                  vars.to.regress = 'percent.ribo',
                                  return.only.var.genes = FALSE)
  object_list[[i]] <- RunPCA(object_list[[i]], verbose = FALSE)
  plot_list[[i]] <- ElbowPlot(object = object_list[[i]], ndims = 50, reduction = "pca")
  gc()
}

for (i in c(6, 8, 10, 12, 14, 15)) {
  object_list[[i]] <- SCTransform(object_list[[i]], assay = 'RNA',
                                  variable.features.n = 3000,
                                  vars.to.regress = 'percent.ribo',
                                  return.only.var.genes = FALSE)
  object_list[[i]] <- RunPCA(object_list[[i]], verbose = FALSE)
  plot_list[[i]] <- ElbowPlot(object = object_list[[i]], ndims = 50, reduction = "pca")
  gc()
}

plot_list[[15]] + labs(title = paste0('SCT PCA: ', samples[[15]]))

#Rename 'RNA3' to 'RNA' in the first 4 samples (20240527)
db006 <- readRDS(file = 'data/processed/4_SCT/DB006_01_SCT.rds')
db007 <- readRDS(file = 'data/processed/4_SCT/DB007_01_SCT.rds')
db008 <- readRDS(file = 'data/processed/4_SCT/DB008_01_SCT.rds')
db012 <- readRDS(file = 'data/processed/4_SCT/DB012_01_SCT.rds')


db006[['RNA']] <- db006[['RNA3']]
db006 <- DietSeurat(db006, assays = c('RNA', 'SCT'), dimreducs = 'pca', graphs = NULL, misc = TRUE)

db007[['RNA']] <- db007[['RNA3']]
db007 <- DietSeurat(db007, assays = c('RNA', 'SCT'), dimreducs = 'pca', graphs = NULL, misc = TRUE)

db008[['RNA']] <- db008[['RNA3']]
db008 <- DietSeurat(db008, assays = c('RNA', 'SCT'), dimreducs = 'pca', graphs = NULL, misc = TRUE)

db012[['RNA']] <- db012[['RNA3']]
db012 <- DietSeurat(db012, assays = c('RNA', 'SCT'), dimreducs = 'pca', graphs = NULL, misc = TRUE)

saveRDS(db006, file = 'data/processed/4_SCT/DB006_01_SCT.rds')
saveRDS(db007, file = 'data/processed/4_SCT/DB007_01_SCT.rds')
saveRDS(db008, file = 'data/processed/4_SCT/DB008_01_SCT.rds')
saveRDS(db012, file = 'data/processed/4_SCT/DB012_01_SCT.rds')


#2. Reference datasets QC--------
#Clustering
plot_list <- list()

for (i in c(14, 15)) {
  object_list[[i]] <- FindNeighbors(object = object_list[[i]], dims = 1:30)
  object_list[[i]] <- FindClusters(object = object_list[[i]], resolution = c(0.2, 0.3, 0.4, 0.5))
  plot_list[[i]] <- clustree(object_list[[i]], prefix = "SCT_snn_res.")
}

plot_list[[14]] + labs(title = paste0('SCT Clustering: ', samples[[14]]))

#Visualize lineage reference genes in violin plot
monocytegenes <- c("LYZ", "MS4A7", "S100A9", "MNDA", "CD14", "FCN1")
pantcellgenes <- c("CD3D", "CD3E", "CD3G", "TRAC", "TRBC1", "IL7R")
cd4genes <- c("LTB", "CD4", "MAL")
cd8genes <- c("CD8A", "CD8B", "CTSW", "LINC02446")
gammadeltagenes <- c("TRDC", "TRGC2", "KLRB1")
nkgenes <- c("NKG7", "GZMB", "FCGR3A", "GNLY", "NCAM1", "KLRF1", 'XCL1', 'KLRC1')
bcellgenes <- c("MS4A1", "BANK1", "IGHM", "CD79A", "CD74", "HLA-DQA1")
dendriticgenes <- c("HLA-DPA1", "HLA-DRA", "HLA-DMA", "HLA-DQA1", "CLEC10A", 'TCF4')
prolifgenes <- c('MKI67', 'PCLAF', 'RRM2')
plateletgenes <- c('PPBP', 'PF4', 'CAVIN2')
erythrogenes <- c('HBB', 'HBA1', 'HBA2')

Idents(object = object_list[[15]]) <- "SCT_snn_res.0.4"

VlnPlot(object_list[[15]], features = plateletgenes, pt.size = 0, ncol = 3)

#3. NOT USED - Integration of reference datasets-----------
object_int_list <- list()
object_int_list[[1]] <- readRDS(file = 'data/processed/4_SCT/HD40_SCT.rds')
object_int_list[[2]] <- readRDS(file = 'data/processed/4_SCT/HD94_SCT.rds')

int_features <- SelectIntegrationFeatures(object.list = object_int_list, 
                                          nfeatures = 3000)

object_int_list <- PrepSCTIntegration(object_int_list,
                                      anchor.features = int_features,
                                      verbose = TRUE)

integ_anchors <- FindIntegrationAnchors(object.list = object_int_list,
                                        normalization.method = "SCT",
                                        anchor.features = int_features,
                                        scale = FALSE,
                                        reduction = "rpca", 
                                        k.anchor = 5,
                                        k.filter = 200,
                                        k.score = 30)

HDintegrated <- IntegrateData(anchorset = integ_anchors,
                              normalization.method = "SCT")

#4. NOT USED - Processing of integrated dataset (references)------------
#Run PCA
HDintegrated <- RunPCA(HDintegrated, verbose = FALSE)
DimPlot(HDintegrated, reduction = "pca", dims = c(1,2), group.by = "orig.ident")
ElbowPlot(object = HDintegrated, ndims = 50, reduction = "pca")

#Run UMAP
HDintegrated <- RunUMAP(HDintegrated, dims=1:30, reduction = "pca")
DimPlot(HDintegrated, reduction = "umap", label = TRUE, label.size = 4) + 
  labs(title = 'HD integrated - original sample clusters')
DimPlot(HDintegrated, reduction = "umap", label = TRUE, label.size = 0, group.by = "orig.ident") + 
  labs(title = 'HD integrated - original sample clusters')

#Re-Clustering
HDintegrated <- FindNeighbors(object = HDintegrated, dims = 1:30)
HDintegrated <- FindClusters(object = HDintegrated, resolution = c(0.3, 0.4, 0.5, 0.6, 0.7, 0.8))
clustree(HDintegrated, prefix = "integrated_snn_res.") + 
  labs(title = 'HD integrated - reclustered')

#Define clustering resolution
Idents(object = HDintegrated) <- "integrated_snn_res.0.6"

#Run UMAP
HDintegrated <- RunUMAP(HDintegrated, dims=1:30, reduction = "pca")
DimPlot(HDintegrated, reduction = "umap", label = TRUE, label.size = 4) + 
  labs(title = 'HD integrated - reclustered')
DimPlot(HDintegrated, reduction = "umap", label = TRUE, label.size = 0, group.by = "orig.ident") + 
  labs(title = 'HD integrated - reclustered')

#Set RNA Assay for calculations regarding gene expression or DEG
DefaultAssay(HDintegrated) <- "RNA"
HDintegrated <- NormalizeData(HDintegrated, normalization.method = "LogNormalize",
                                     scale.factor = 10000, verbose = TRUE)
HDintegrated <- FindVariableFeatures(HDintegrated, selection.method = "vst", 
                                            nfeatures = 2000, verbose = TRUE)
HDintegrated <- ScaleData(HDintegrated, vars.to.regress = 'percent.ribo', 
                                 do.scale = TRUE, do.center = TRUE, verbose = TRUE)

#Visualize lineage reference genes in violin plot
monocytegenes <- c("LYZ", "MS4A7", "S100A9", "MNDA", "CD14", "FCN1")
pantcellgenes <- c("CD3D", "CD3E", "CD3G", "TRAC", "TRBC1", "IL7R")
cd4genes <- c("LTB", "CD4", "MAL")
cd8genes <- c("CD8A", "CD8B", "CTSW", "LINC02446")
gammadeltagenes <- c("TRDC", "TRGC2", "KLRB1")
nkgenes <- c("NKG7", "GZMB", "FCGR3A", "GNLY", "NCAM1", "KLRF1", 'XCL1', 'KLRC1')
bcellgenes <- c("MS4A1", "BANK1", "IGHM", "CD79A", "CD74", "HLA-DQA1")
dendriticgenes <- c("HLA-DPA1", "HLA-DRA", "HLA-DMA", "HLA-DQA1", "CLEC10A", 'TCF4')
prolifgenes <- c('MKI67', 'PCLAF', 'RRM2')
plateletgenes <- c('PPBP', 'PF4', 'CAVIN2')
erythrogenes <- c('HBB', 'HBA1', 'HBA2')

VlnPlot(HDintegrated, features = plateletgenes, pt.size = 0, ncol = 3)

#Extract cell number per cluster per sample of origin
Cluster_CellCounts <- FetchData(HDintegrated, vars = c("ident", "orig.ident")) %>%
  dplyr::count(ident, orig.ident) %>%
  tidyr::spread(ident, n)
write.xlsx(Cluster_CellCounts, file = "output/SCT_processed/HDint_Cluster_CellCounts_20240523.xlsx", 
           sheetName = "Cluster Cell Count", append = FALSE)



#5. Integration of baseline samples with one reference---------------
samples <- c('DB006_01', 'DB007_01', 'DB008_01', 'DB012_01', 'DB017_01',
             'DB030_01', 'DB033_01', 'DB034_01', 'HD94')

object_int_list <- list()
for (i in 1:length(samples)) {
  object_int_list[[i]] <- readRDS(file = paste0('data/processed/4_SCT/', samples[[i]], '_SCT.rds'))
}

int_features <- SelectIntegrationFeatures(object.list = object_int_list, 
                                          nfeatures = 3000)

object_int_list <- PrepSCTIntegration(object_int_list,
                                      anchor.features = int_features,
                                      verbose = TRUE)

integ_anchors <- FindIntegrationAnchors(object.list = object_int_list,
                                        reference = 9,
                                        normalization.method = "SCT",
                                        anchor.features = int_features,
                                        scale = FALSE,
                                        reduction = "rpca", 
                                        k.anchor = 5,
                                        k.filter = 200,
                                        k.score = 30)

HER2integrated <- IntegrateData(anchorset = integ_anchors,
                              normalization.method = "SCT")


#6. Processing of integrated dataset (baselines + HD94)------------
#Run PCA
HER2integrated <- RunPCA(HER2integrated, verbose = FALSE)
DimPlot(HER2integrated, reduction = "pca", dims = c(1,2), group.by = "orig.ident")
ElbowPlot(object = HER2integrated, ndims = 50, reduction = "pca")

#Run UMAP
HER2integrated <- RunUMAP(HER2integrated, dims=1:30, reduction = "pca")
DimPlot(HER2integrated, reduction = "umap", label = TRUE, label.size = 0, group.by = "orig.ident") + 
  labs(title = 'HER2 baselines integrated - by sample of origin')

#Re-Clustering
HER2integrated <- FindNeighbors(object = HER2integrated, dims = 1:30)
HER2integrated <- FindClusters(object = HER2integrated, resolution = c(0.3, 0.4, 0.5, 0.6, 0.7, 0.8))
clustree(HER2integrated, prefix = "integrated_snn_res.") + 
  labs(title = 'HER2 baselines - reclustered')

#Define clustering resolution
Idents(object = HER2integrated) <- "integrated_snn_res.0.5"

#Visualize new clusters in UMAP
DimPlot(HER2integrated, reduction = "umap", label = TRUE, label.size = 4) + 
  labs(title = 'HER2 baselines - reclustered')


#Set RNA Assay for calculations regarding gene expression or DEG
DefaultAssay(HER2integrated) <- "RNA"
HER2integrated <- NormalizeData(HER2integrated, normalization.method = "LogNormalize",
                              scale.factor = 10000, verbose = TRUE)
HER2integrated <- FindVariableFeatures(HER2integrated, selection.method = "vst", 
                                     nfeatures = 2000, verbose = TRUE)
# HER2integrated <- ScaleData(HER2integrated, vars.to.regress = 'percent.ribo', 
#                           do.scale = TRUE, do.center = TRUE, verbose = TRUE)

#Visualize lineage reference genes in violin plot
monocytegenes <- c("LYZ", "MS4A7", "S100A9", "MNDA", "CD14", "FCN1")
pantcellgenes <- c("CD3D", "CD3E", "CD3G", "TRAC", "TRBC1", "IL7R")
cd4genes <- c("LTB", "CD4", "MAL")
cd8genes <- c("CD8A", "CD8B", "CTSW", "LINC02446")
gammadeltagenes <- c("TRDC", "TRGC2", "KLRB1")
nkgenes <- c("NKG7", "GZMB", "FCGR3A", "GNLY", "NCAM1", "KLRF1", 'XCL1', 'KLRC1')
bcellgenes <- c("MS4A1", "BANK1", "IGHM", "CD79A", "CD74", "HLA-DQA1")
dendriticgenes <- c("HLA-DPA1", "HLA-DRA", "HLA-DMA", "HLA-DQA1", "CLEC10A", 'TCF4')
prolifgenes <- c('MKI67', 'PCLAF', 'RRM2')
plateletgenes <- c('PPBP', 'PF4', 'CAVIN2')

VlnPlot(HER2integrated, features = monocytegenes, pt.size = 0, ncol = 3)
VlnPlot(HER2integrated_cl, features = nkgenes, pt.size = 0, ncol = 3)

#Extract cell number per cluster per sample of origin
Cluster_CellCounts <- FetchData(HER2integrated, vars = c("ident", "orig.ident")) %>%
  dplyr::count(ident, orig.ident) %>%
  tidyr::spread(ident, n)
write.xlsx(Cluster_CellCounts, file = "output/SCT_processed/HER2int_Cluster_CellCounts_20240527.xlsx", 
           sheetName = "Cluster Cell Count", append = FALSE)

#Identify cluster marker genes
markers = list()
for (i in 0:(length(levels(HER2integrated))-1)) {
  ii <- i+1
  markers[[ii]] <- FindConservedMarkers(HER2integrated, ident.1 = i, 
                                        grouping.var = "orig.ident", 
                                        verbose = TRUE, 
                                        logfc.threshold = 0.25, 
                                        min.pct = 0.1, 
                                        min.diff.pct = 0.25, 
                                        only.pos = FALSE)
  if (i==0) {
    write.xlsx(markers[[ii]], file = "output/SCT_processed/HER2int_markergenes05.xlsx", sheetName = paste0("Cluster", i), append = FALSE)
  } else {
    write.xlsx(markers[[ii]], file = "output/SCT_processed/HER2int_markergenes05.xlsx", sheetName = paste0("Cluster", i), append = TRUE)
  }
}

#Rename clusters according to cell annotation
HER2integrated <- RenameIdents(HER2integrated, '0' = "Mono_CD14", 
                               '1' = "NK_CD16", 
                               '2' = "T_CD4_2",
                               '3' = "T_CD8_CTL", 
                               '4' = "T_4", 
                               '5' = "T_CD8_5", 
                               '6' = "T_6", 
                               '7' = "B_7", 
                               '8' = "Mono_CD16", 
                               '9' = "T_CD4_9", 
                               '10' = "T_ab_gd",
                               '12' = "T_gd", 
                               '13' = 'B_13', 
                               '14' = "NK_CD56",
                               '15' = "Platelet_15", 
                               '16' = "B_16", 
                               '17' = "Platelet_17", 
                               '18' = "cDC",
                               '19' = 'pDC',
                               '20' = 'NK_20',
                               '21' = 'B_plasma')

#Remove clusters #11, #15, #17, #22 and #23
HER2integrated_cl <- subset(x = HER2integrated, idents = c("11", 'Platelet_15', 'Platelet_17', '22', '23'), invert = TRUE)
DimPlot(HER2integrated_cl, reduction = "umap", label = FALSE, label.size = 3) +
  theme(aspect.ratio=1) +
  labs(title = 'HER2 baselines - int - clean')


#7. Subset analysis---------
mono_subset <- subset(x = HER2integrated_cl, idents = c("Mono_CD14", "Mono_CD16"))
T_subset <- subset(x = HER2integrated_cl, idents = c("T_CD4_2", "T_CD8_CTL", "T_4", "T_CD8_5", "T_6", "T_CD4_9", "T_ab_gd", "T_gd"))
NK_subset <- subset(x = HER2integrated_cl, idents = c("NK_CD16", "NK_CD56", 'NK_20'))
B_subset <- subset(x = HER2integrated_cl, idents = c("B_7", 'B_13', "B_16", "B_plasma"))
DC_subset <- subset(x = HER2integrated_cl, idents = c("cDC", 'pDC'))

#Prepare for DEG analysis. Scaling all genes. 
for (i in 1:length(subset_list)) {
  DefaultAssay(subset_list[[i]]) <- 'RNA'
  subset_list[[i]] <- NormalizeData(subset_list[[i]], normalization.method = "LogNormalize",
                                    scale.factor = 10000, verbose = TRUE)
  subset_list[[i]] <- FindVariableFeatures(subset_list[[i]], selection.method = "vst", 
                                           nfeatures = 2000, verbose = TRUE)
  subset_list[[i]] <- ScaleData(subset_list[[i]], vars.to.regress = 'percent.ribo',
                                do.scale = TRUE, do.center = TRUE, verbose = TRUE, 
                                features = rownames(subset_list[[i]]))
}

#Find marker genes between subpopulations, less strict parameters (min.diff.pct)
markers <- list()
for (i in 1:length(subset_list)) {
  markers[[i]] <- FindAllMarkers(subset_list[[i]], 
                                      logfc.threshold = 0.25, 
                                      min.pct = 0.1, 
                                      min.diff.pct = 0.2, 
                                      only.pos = FALSE,
                                      verbose = TRUE)
  if (i==1) {
    write.xlsx(markers[[i]], file = "output/SCT_processed/int_clean_subsets/HER2intsubsets_markergenes05.xlsx", 
               sheetName = subsets[[i]], append = FALSE)
  } else {
    write.xlsx(markers[[i]], file = "output/SCT_processed/int_clean_subsets/HER2intsubsets_markergenes05.xlsx", 
               sheetName = subsets[[i]], append = TRUE)
  }
  gc()
}


#Visualize subset marker genes (by subpopulation) w/ heatmap
##TO DO

#Add metadata column: distinguish responders vs non-responders vs HD
for (i in 1:length(subset_list)) {
  subset_list[[i]]@meta.data$resp.group <- NA
  subset_list[[i]]@meta.data$resp.group [subset_list[[i]]@meta.data$orig.ident == "DB006_01"] <- "resp"
  subset_list[[i]]@meta.data$resp.group [subset_list[[i]]@meta.data$orig.ident == "DB008_01"] <- "resp"
  subset_list[[i]]@meta.data$resp.group [subset_list[[i]]@meta.data$orig.ident == "DB030_01"] <- "resp"
  subset_list[[i]]@meta.data$resp.group [subset_list[[i]]@meta.data$orig.ident == "DB034_01"] <- "resp"
  subset_list[[i]]@meta.data$resp.group [subset_list[[i]]@meta.data$orig.ident == "DB007_01"] <- "n-resp"
  subset_list[[i]]@meta.data$resp.group [subset_list[[i]]@meta.data$orig.ident == "DB012_01"] <- "n-resp"
  subset_list[[i]]@meta.data$resp.group [subset_list[[i]]@meta.data$orig.ident == "DB017_01"] <- "n-resp"
  subset_list[[i]]@meta.data$resp.group [subset_list[[i]]@meta.data$orig.ident == "DB033_01"] <- "n-resp"
  subset_list[[i]]@meta.data$resp.group [subset_list[[i]]@meta.data$orig.ident == "HD94"] <- "HD"
}

#test: visualize in UMAP composition of each cluster by response group
DimPlot(subset_list[[5]], reduction = "umap", label = FALSE, 
        group.by = "resp.group", split.by = "ident")

#Visualize expression of selected genes to infer function and phenotype
##Input gene panels
monoinflam_genes <- read.xlsx("data/genepanels/Gene_panels_function.xlsx", 
                             sheetIndex = 1,
                             startRow = 1)
monomigrat_genes <- read.xlsx("data/genepanels/Gene_panels_function.xlsx", 
                              sheetIndex = 3,
                              startRow = 1)
monosuppr_genes <- read.xlsx("data/genepanels/Gene_panels_function.xlsx", 
                              sheetIndex = 4,
                              startRow = 1)
monoAPC_genes <- read.xlsx("data/genepanels/Gene_panels_function.xlsx", 
                              sheetIndex = 5,
                              startRow = 1)
monofull_genes <- read.xlsx("data/genepanels/Gene_panels_function.xlsx", 
                              sheetIndex = 6,
                              startRow = 1)
TnaiveCM_genes <- read.xlsx("data/genepanels/Gene_panels_function.xlsx", 
                              sheetIndex = 7,
                              startRow = 1)
Tact_genes <- read.xlsx("data/genepanels/Gene_panels_function.xlsx", 
                            sheetIndex = 8,
                            startRow = 1)
Tsuppr_genes <- read.xlsx("data/genepanels/Gene_panels_function.xlsx", 
                            sheetIndex = 9,
                            startRow = 1)
Tprolif_genes <- read.xlsx("data/genepanels/Gene_panels_function.xlsx", 
                            sheetIndex = 10,
                            startRow = 1)
NKlinn_genes <- read.xlsx("data/genepanels/Gene_panels_function.xlsx", 
                            sheetIndex = 11,
                            startRow = 1)
NKact_genes <- read.xlsx("data/genepanels/Gene_panels_function.xlsx", 
                          sheetIndex = 12,
                          startRow = 1)
NKmigrate_genes <- read.xlsx("data/genepanels/Gene_panels_function.xlsx", 
                          sheetIndex = 13,
                          startRow = 1)
NKsuppr_genes <- read.xlsx("data/genepanels/Gene_panels_function.xlsx", 
                          sheetIndex = 15,
                          startRow = 1)

##Draw DotPlot for gene panel, divided by clusters and by response group
###MONOCYTES
plot_monoinflam <- DotPlot(object = subset_list[[1]], features = monoinflam_genes$GENE.SYMBOL, 
                           scale = TRUE,
                           split.by = "resp.group", 
                           col.min = -2.5, col.max = 2.5, 
                           dot.scale = 6, dot.min = 0.005, 
                           cols="RdBu") + 
  theme(axis.text.x = element_text(size = 7), axis.text.y = element_text(size = 9)) +
  ggtitle("Monocytes - inflammation") +
  RotatedAxis() + coord_flip()

plot_monomonomigrat <- DotPlot(object = subset_list[[1]], features = monomigrat_genes$GENE.SYMBOL, 
                           scale = TRUE,
                           split.by = "resp.group", 
                           col.min = -2.5, col.max = 2.5, 
                           dot.scale = 6, dot.min = 0.005, 
                           cols="RdBu") + 
  theme(axis.text.x = element_text(size = 7), axis.text.y = element_text(size = 9)) +
  ggtitle("Monocytes - migration") +
  RotatedAxis() + coord_flip()

plot_monosuppr <- DotPlot(object = subset_list[[1]], features = monosuppr_genes$GENE.SYMBOL, 
                               scale = TRUE,
                               split.by = "resp.group", 
                               col.min = -2.5, col.max = 2.5, 
                               dot.scale = 6, dot.min = 0.005, 
                               cols="RdBu") + 
  theme(axis.text.x = element_text(size = 7), axis.text.y = element_text(size = 9)) +
  ggtitle("Monocytes - suppression") +
  RotatedAxis() + coord_flip()

plot_monoAPC <- DotPlot(object = subset_list[[1]], features = monoAPC_genes$GENE.SYMBOL, 
                          scale = TRUE,
                          split.by = "resp.group", 
                          col.min = -2.5, col.max = 2.5, 
                          dot.scale = 6, dot.min = 0.005, 
                          cols="RdBu") + 
  theme(axis.text.x = element_text(size = 7), axis.text.y = element_text(size = 9)) +
  ggtitle("Monocytes - Antigen Presentation") +
  RotatedAxis() + coord_flip()

plot_monofull <- DotPlot(object = subset_list[[1]], features = monofull_genes$GENE.SYMBOL, 
                        scale = TRUE,
                        split.by = "resp.group", 
                        col.min = -2.5, col.max = 2.5, 
                        dot.scale = 6, dot.min = 0.005, 
                        cols="RdBu") + 
  theme(axis.text.x = element_text(size = 7), axis.text.y = element_text(size = 9)) +
  ggtitle("Monocytes - summary") +
  RotatedAxis() + coord_flip() #final panel: display vertically

write.xlsx(plot_monofull$data, file = "output/SCT_processed/int_clean_subsets/mono_subset_Dotplot.xlsx", sheetName = "summary", append = FALSE)

###T CELLS
plot_TnaiveCM <- DotPlot(object = subset_list[[2]], features = TnaiveCM_genes$GENE.SYMBOL,
                         scale = TRUE,
                         #split.by = "resp.group", 
                         col.min = -2.5, col.max = 2.5, 
                         dot.scale = 6, dot.min = 0.005, 
                         cols="RdBu") + 
  theme(axis.text.x = element_text(size = 7), axis.text.y = element_text(size = 9)) +
  ggtitle("T cells - Naive and CM") +
  RotatedAxis() + coord_flip()

plot_Tact <- DotPlot(object = subset_list[[2]], features = Tact_genes$GENE.SYMBOL,
                     #idents = c('T_CD4_2', 'T_CD8_CTL','T_CD4_9' , 'T_ab_gd', 'T_gd'),
                         scale = TRUE,
                         split.by = "resp.group", 
                         col.min = -2.5, col.max = 2.5, 
                         dot.scale = 6, dot.min = 0.005, 
                         cols="RdBu") + 
  theme(axis.text.x = element_text(size = 7), axis.text.y = element_text(size = 9)) +
  ggtitle("T cells - Activation") +
  RotatedAxis() + coord_flip()

plot_Tsuppr <- DotPlot(object = subset_list[[2]], features = Tsuppr_genes$GENE.SYMBOL,
                       idents = c('T_CD4_2', 'T_CD8_CTL','T_CD4_9' , 'T_ab_gd', 'T_gd'),
                     scale = TRUE,
                     split.by = "resp.group", 
                     col.min = -2.5, col.max = 2.5, 
                     dot.scale = 6, dot.min = 0.005, 
                     cols="RdBu") + 
  theme(axis.text.x = element_text(size = 7), axis.text.y = element_text(size = 9)) +
  ggtitle("T cells - Suppression") +
  RotatedAxis() + coord_flip()

plot_Tprolif <- DotPlot(object = subset_list[[2]], features = Tprolif_genes$GENE.SYMBOL,
                       scale = TRUE,
                       split.by = "resp.group", 
                       col.min = -2.5, col.max = 2.5, 
                       dot.scale = 6, dot.min = 0.005, 
                       cols="RdBu") + 
  theme(axis.text.x = element_text(size = 7), axis.text.y = element_text(size = 9)) +
  ggtitle("T cells - Proliferation") +
  RotatedAxis() + coord_flip()

#write.xlsx(plot_monofull$data, file = "output/SCT_processed/int_clean_subsets/T_subset_Dotplot.xlsx", sheetName = "summary", append = FALSE)


###NK CELLS
plot_NKlinn <- DotPlot(object = subset_list[[3]], features = NKlinn_genes$GENE.SYMBOL,
                        scale = TRUE,
                        split.by = "resp.group", 
                        col.min = -2.5, col.max = 2.5, 
                        dot.scale = 6, dot.min = 0.005, 
                        cols="RdBu") + 
  theme(axis.text.x = element_text(size = 7), axis.text.y = element_text(size = 9)) +
  ggtitle("NK cells - Lineage") +
  RotatedAxis() + coord_flip()

plot_NKact <- DotPlot(object = subset_list[[3]], features = NKact_genes$GENE.SYMBOL,
                      idents = c('NK_CD16', 'NK_CD56'),
                       scale = TRUE,
                       split.by = "resp.group", 
                       col.min = -2.5, col.max = 2.5, 
                       dot.scale = 6, dot.min = 0.005, 
                       cols="RdBu") + 
  theme(axis.text.x = element_text(size = 7), axis.text.y = element_text(size = 9)) +
  ggtitle("NK cells - Activation") +
  RotatedAxis() + coord_flip()

plot_NKmigrate <- DotPlot(object = subset_list[[3]], features = NKmigrate_genes$GENE.SYMBOL,
                          idents = c('NK_CD16', 'NK_CD56'),
                      scale = TRUE,
                      split.by = "resp.group", 
                      col.min = -2.5, col.max = 2.5, 
                      dot.scale = 6, dot.min = 0.005, 
                      cols="RdBu") + 
  theme(axis.text.x = element_text(size = 7), axis.text.y = element_text(size = 9)) +
  ggtitle("NK cells - Migration") +
  RotatedAxis() + coord_flip()

plot_NKsuppr <- DotPlot(object = subset_list[[3]], features = NKsuppr_genes$GENE.SYMBOL,
                        idents = c('NK_CD16', 'NK_CD56'),
                          scale = TRUE,
                          split.by = "resp.group", 
                          col.min = -2.5, col.max = 2.5, 
                          dot.scale = 6, dot.min = 0.005, 
                          cols="RdBu") + 
  theme(axis.text.x = element_text(size = 7), axis.text.y = element_text(size = 9)) +
  ggtitle("NK cells - Suppression") +
  RotatedAxis() + coord_flip()


#write.xlsx(plot_monofull$data, file = "output/SCT_processed/int_clean_subsets/T_subset_Dotplot.xlsx", sheetName = "summary", append = FALSE)








