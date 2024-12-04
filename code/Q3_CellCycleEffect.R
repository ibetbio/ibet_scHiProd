library(BiocManager)
library(tidyverse)
library(xlsx)
library(patchwork)
library(cowplot)
library(RColorBrewer)
library(viridis)
library(Seurat)
library(ggpubr)

#LOAD------------
samples <- c('t12H_inf_pos', 't18H_inf_neg', 't18H_inf_pos')

#With viral gene signature scores (from filtered barcode matrices)
object_list <- list()
for (i in 1:length(samples)) {
  object_list[[i]] <- readRDS(file = paste0('data/processed_2/1_Clustering/', samples[[i]], '_virusscores.rds'))
}

#Single samples
t12H_inf_pos_virusscores <- readRDS("data/processed_2/1_Clustering/t12H_inf_pos_virusscores.rds")
t18H_inf_neg_virusscores <- readRDS("data/processed_2/1_Clustering/t18H_inf_neg_virusscores.rds")
t18H_inf_pos_virusscores <- readRDS("data/processed_2/1_Clustering/t18H_inf_pos_virusscores.rds")


#SAVE------------
saveRDS(t12H_inf_pos_virusscores, file = 'data/processed_2/1_Clustering/t12H_inf_pos_virusscores.rds')
saveRDS(t18H_inf_neg_virusscores, file = 'data/processed_2/1_Clustering/t18H_inf_neg_virusscores.rds')
saveRDS(t18H_inf_pos_virusscores, file = 'data/processed_2/1_Clustering/t18H_inf_pos_virusscores.rds')

#1. Effect of cell cycle------------
DimPlot(object_list[[1]], reduction = "umap", group.by = 'AAV', cols = c('gray93', '#E34A33'))
countclustercells <- list()

for (i in 1:length(object_list)) {
  countclustercells[[i]] <- FetchData(object_list[[i]], vars = c("Phase", "AAV")) %>%
    dplyr::count(Phase, AAV) %>%
    tidyr::spread(Phase, n)
  
  if (i == 1) {
    write.xlsx(countclustercells[[i]], 
               file = 'output/CellCounts_AAV-vs-CellCycle_20241202.xlsx', 
               sheetName = samples[[i]], append = FALSE)
  } else {
    write.xlsx(countclustercells[[i]], 
               file = 'output/CellCounts_AAV-vs-CellCycle_20241202.xlsx', 
               sheetName = samples[[i]], append = TRUE)
  }
}

countclustercells[[2]]


