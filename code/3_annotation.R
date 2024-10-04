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
library(ggpubr)

#LOAD------------
samples <- c('t0H', 't12H_inf_neg', 't12H_inf_pos', 't12H_notinf_neg', 
             't12H_notinf_pos', 't18H_inf_neg', 't18H_inf_pos')

#Processed (until clustering)
object_list <- list()

for (i in 1:7) {
  object_list[[i]] <- readRDS(file = paste0("data/processed/", samples[[i]], '_process.rds'))
}

#With viral gene signature scores
object_list <- list()
for (i in 1:7) {
  object_list[[i]] <- readRDS(file=paste0('data/processed/1_Clustering/', samples[[i]], '_advscores.rds'))
}


#SAVE------------
for (i in 1:length(object_list)) {
  saveRDS(object_list[[i]], file=paste0('data/processed/1_Clustering/', samples[[i]], '_advscores.rds'))
}


#1.Calculate and plot viral gene signatures (early and late infection)-----------
#Install UCell
renv::install("bioc::UCell")

#Define lists of genes for scoring/signatures
adv5early <- c('E1A', 'E1A.5', 'E1B.2', 'E3', 'E3.3', 'E3.4', 'E3.5', 'E2B', 
               'E2B.1', 'E2B.2', 'DBP-Late', 'E4', 'E4.3', 'E4.4', 'E4.5', 
               'E4.6', 'E4.7', 'E4-DBP')
adv5late <- c('IX', 'L1-6K', 'L2', 'L3', 'L4', 'E3-Fiber', 'UXP')
adv5int <- c('ML-L0', 'IVa2')

adv5_markers <- list(EarlyGenes = adv5early, LateGenes = adv5late, IntGenes = adv5int)

#Calculate signature scores
for (i in 1:length(object_list)) {
  object_list[[i]] <- AddModuleScore_UCell(object_list[[i]], features = adv5_markers)
}

#Visualize AdV score and AAV expression
Idents(object_list[[2]]) <- "RNA_snn_res.0.3"
VlnPlot(object_list[[2]], features = c('EarlyGenes_UCell', 'LateGenes_UCell', 'IntGenes_UCell'))
VlnPlot(object_list[[2]], features = c('AAV2gs01'))

Idents(object_list[[3]]) <- "RNA_snn_res.0.2"
VlnPlot(object_list[[3]], features = c('EarlyGenes_UCell', 'LateGenes_UCell', 'IntGenes_UCell'))
VlnPlot(object_list[[3]], features = c('AAV2gs01'))

Idents(object_list[[6]]) <- "RNA_snn_res.0.3"
VlnPlot(object_list[[6]], features = c('EarlyGenes_UCell', 'LateGenes_UCell', 'IntGenes_UCell'))
VlnPlot(object_list[[6]], features = c('AAV2gs01'))

Idents(object_list[[7]]) <- "RNA_snn_res.0.2"
VlnPlot(object_list[[7]], features = c('EarlyGenes_UCell', 'LateGenes_UCell', 'IntGenes_UCell'))
VlnPlot(object_list[[7]], features = c('AAV2gs01'))

Idents(object_list[[1]]) <- "RNA_snn_res.0.1"
VlnPlot(object_list[[1]], features = c('EarlyGenes_UCell', 'LateGenes_UCell', 'IntGenes_UCell'))

Idents(object_list[[4]]) <- "RNA_snn_res.0.1"
VlnPlot(object_list[[4]], features = c('EarlyGenes_UCell', 'LateGenes_UCell', 'IntGenes_UCell'))

Idents(object_list[[5]]) <- "RNA_snn_res.0.1"
VlnPlot(object_list[[5]], features = c('EarlyGenes_UCell', 'LateGenes_UCell', 'IntGenes_UCell'))

#AAV genes per cluster / per dataset
VlnPlot(object_list[[6]], features = c('AAV2gs01'))

VlnPlot(object_list[[6]], features = c('AAV2gs01'), group.by = 'orig.ident') + 
  NoLegend()

#Differential expression testing
Idents(object_list[[6]]) <- "RNA_snn_res.0.2"
Idents(object_list[[7]]) <- "RNA_snn_res.0.2"

##For genes
FindMarkers(object_list[[7]], ident.1 = "0", ident.2 = "1", 
            features = "AAV2gs01", test.use = "wilcox",
            slot = 'data') #FindMarkers does not work with metadata features!

##For metadata features
test_idents <- list(c('0', '1')) 
VlnPlot(object_list[[7]], 
        features = c('LateGenes_UCell'), 
        idents = test_idents[[1]],
        y.max = 1.05) + 
  stat_compare_means(comparisons = test_idents, 
                     hide.ns = FALSE,
                     method = 'wilcox.test',
                     paired = F,
                     label = 'p.format') #Adding significance to any VlnPlot


#2. Candidate genes (from wet lab)--------------
#CEBPA gene per cluster / per dataset
obj_count <- 7
Idents(object_list[[obj_count]]) <- "RNA_snn_res.0.2"
VlnPlot(object_list[[obj_count]], features = c('CEBPA'))


VlnPlot(object_list[[obj_count]], features = c('CEBPA'), group.by = 'orig.ident') + 
  NoLegend()