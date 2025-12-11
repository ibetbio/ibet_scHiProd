#Title: Dataset normalization, DimRed and annotation
#Stage: after Cell QC
#Author: Sofia Batalha, 2024

#Description: This script describes the steps of data normalization, variance 
#stabilization, dimensional reduction and annotation.


### REQUIRED LIBRARIES ###
library(tidyverse)
library(xlsx)
library(patchwork)
library(cowplot)
library(RColorBrewer)
library(viridis)
library(Seurat)
library(UCell)




#0. SAMPLES & DIRECTORIES-----
samples <- c('t0H', 't12H_inf_neg', 't12H_inf_pos', 't12H_notinf_neg', 
             't12H_notinf_pos', 't18H_inf_neg', 't18H_inf_pos')

dir_processed <- "data/processed_2/"
dir_metadata <- 'data/metadata/'



#1. Load datasets into a list --------
object_list <- list()

for (i in 1:length(samples)) {
  object_list[[i]] <- readRDS(file = paste0(dir_processed, samples[[i]], '.rds'))
}


#2. Normalization + VST + HVG selection + scaling + PCA --------
for (i in 1:length(samples)) {
  object_list[[i]] <- NormalizeData(object_list[[i]], normalization.method = "LogNormalize",
                                       scale.factor = 10000, verbose = TRUE)

  object_list[[i]] <- FindVariableFeatures(object_list[[i]], selection.method = "vst",
                                              nfeatures = 2000, verbose = TRUE)

  object_list[[i]] <- ScaleData(object_list[[i]], do.scale = TRUE, do.center = TRUE,
                                   verbose = TRUE)
  gc()
}

#3. Choosing PCs for downstream applications ----------
##Elbow plot
plot_list <- list()
for (i in c(1:7)) {
  plot_list[[i]] <- ElbowPlot(object_list[[i]], ndims = 30, reduction = "pca")
}

obj_count <- 7
plot_list[[obj_count]] +
  geom_hline(yintercept = 2) +
  labs(title = samples[obj_count])

##JackStraw
for (i in 1:length(samples)) {
  object_list[[i]] <- JackStraw(object_list[[i]],
                                reduction = "pca",
                                assay = 'RNA',
                                dims = 30, verbose = TRUE)
  object_list[[i]] <- ScoreJackStraw(object_list[[i]],
                                     dims = 1:30, do.plot = FALSE)
}

JackStrawPlot(object_list[[7]], dims = 1:30)



#4. Sources of variation--------------

#Cell cycle distribution
load("data/raw/cycle.rda")
for (i in 1:length(samples)) {
  object_list[[i]] <- CellCycleScoring(object_list[[i]], g2m.features = g2m_genes, s.features = s_genes)
}

DimPlot(object_list[[7]], 
        reduction = "pca", 
        group.by = "Phase")


#MitoGenes distribution
FeaturePlot(object_list[[7]], 
            reduction = "pca", 
            features = "percent.mt", 
            order = TRUE, 
            label = F) & 
  scale_color_viridis_c(option = "H", direction = -1, na.value = "grey50")


#RiboGenes distribution
FeaturePlot(object_list[[6]], 
            reduction = "pca", 
            features = "percent.ribo", 
            order = TRUE, 
            label = F) & 
  scale_color_viridis_c(option = "H", direction = -1, na.value = "grey50")



#5. Visualize PCA ---------
#Only need to define a priori which object and which PCs to analyse/visualize, 
##plots will be generated w/ same x and y axis range and aspect ratio 1.
obj_count <- 7
PCs_plot <- c(1,2)

low_axis <- min(c(min(Embeddings(object_list[[obj_count]], reduction = "pca")[,PCs_plot[1]]), 
                  min(Embeddings(object_list[[obj_count]], reduction = "pca")[,PCs_plot[2]])))

high_axis <- max(c(max(Embeddings(object_list[[obj_count]], reduction = "pca")[,PCs_plot[1]]), 
                   max(Embeddings(object_list[[obj_count]], reduction = "pca")[,PCs_plot[2]])))

DimPlot(object_list[[obj_count]], reduction = "pca", dims = PCs_plot) +
  xlim(low_axis, high_axis) + ylim(low_axis, high_axis) +
  theme(aspect.ratio=1)




#6. Annotate according to AAV producing status -----------
for (i in 1:length(samples)){
  AAVcells <- WhichCells(object_list[[i]], expression = AAV2gs01 > 0.049)
  object_list[[i]]@meta.data$AAV <- ifelse(colnames(object_list[[i]]) %in% AAVcells, "Producer", "Non-producer")
}


obj_count <- 7
DimPlot(object_list[[obj_count]], 
        reduction = "pca", 
        group.by = 'AAV',
        order = TRUE,
        cols = c('gray80', '#E34A33')) +
  theme(aspect.ratio=1) +
  labs(title = paste0('rAAV producers - ', samples[obj_count]),
       x = 'PC 1',
       y = 'PC 2')
ggsave(paste0('output/AAVexpression/', samples[obj_count], '_PCA_prodstatus.png'))



#7. Calculate and plot viral gene signatures (early and late infection)-----------
#Based on UCell

##Define lists of genes for scoring/signatures
adv5early <- c('E1A', 'E1A.5', 'E1B.2', 'E3', 'E3.3', 'E3.4', 'E3.5', 'E2B', 
               'E2B.1', 'E2B.2', 'DBP-Late', 'E4', 'E4.3', 'E4.4', 'E4.5', 
               'E4.6', 'E4.7', 'E4-DBP')
adv5late <- c('IX', 'L1-6K', 'L2', 'L3', 'L4', 'E3-Fiber', 'UXP')
adv5int <- c('ML-L0', 'IVa2')

adv5_markers <- list(EarlyGenes = adv5early, LateGenes = adv5late, IntGenes = adv5int)

##Calculate signature scores
for (i in 1:length(object_list)) {
  object_list[[i]] <- AddModuleScore_UCell(object_list[[i]], features = adv5_markers)
}

##Visualize AdV score and AAV expression
obj_count <- 1

VlnPlot(object_list[[obj_count]], 
        features = c('EarlyGenes_UCell', 'LateGenes_UCell', 'IntGenes_UCell'),
        group.by = 'orig.ident')

VlnPlot(object_list[[obj_count]], 
        features = c('AAV2gs01'),
        group.by = 'orig.ident') + 
  NoLegend() +
  geom_hline(yintercept=0.05)


##Save
for (i in 1:length(object_list)) {
  saveRDS(object_list[[i]], file=paste0(dir_processed, samples[[i]], '.rds'))
}


