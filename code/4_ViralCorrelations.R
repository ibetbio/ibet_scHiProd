#Title: Viral gene correlations
#Author: Sofia Batalha, 2024

#Description: calculation and visualization of gene expression correlations involving
#viral gene products.


### REQUIRED LIBRARIES ###
library(BiocManager)
library(tidyverse)
library(xlsx)
library(patchwork)
library(cowplot)
library(RColorBrewer)
library(viridis)
library(Seurat)
library(ggpubr)
library(reshape2)



#0. SAMPLES & DIRECTORIES-----
samples <- c('t12H_inf_pos', 't18H_inf_neg', 't18H_inf_pos')

dir_processed <- "data/processed_2/"










#FUNCTIONS -----------
#Trimming correlation matrices to upper triangle
get_upper_tri <- function(exp_matrix){
  exp_matrix[lower.tri(exp_matrix)] <- NA
  return(exp_matrix)
}




#1. Load datasets into a list-------------
object_list <- list()

for (i in 1:length(samples)) {
  object_list[[i]] <- readRDS(file = paste0(dir_processed, samples[[i]], '.rds'))
}

for (i in 1:length(object_list)){
  Idents(object_list[[i]]) <- 'AAV'
}


#1. Correlation of rAAV with AdV gene scores (Pearson)-----------
FeatureScatter(object_list[[3]], 'AAV2gs01', 'EarlyGenes_UCell', cols = c('gray20', '#E34A33'), group.by = 'AAV')
FeatureScatter(object_list[[3]], 'AAV2gs01', 'LateGenes_UCell', cols = c('gray20', '#E34A33'), group.by = 'AAV')


##Only producer cells
obj_count <- 3
FeatureScatter(object_list[[obj_count]], 
               'AAV2gs01', 
               'EarlyGenes_UCell', 
               cells = WhichCells(object_list[[obj_count]], expression = AAV2gs01 > 0.049), #Only Producer cells, 
               cols = '#E34A33') +
  NoLegend() +
  theme(aspect.ratio=1)
ggsave(paste0('output/AdVstage/ScatterPlots/', samples[obj_count], '-prod_corEarlyGenes.png'))

FeatureScatter(object_list[[obj_count]], 
               'AAV2gs01', 
               'LateGenes_UCell', 
               cells = WhichCells(object_list[[obj_count]], expression = AAV2gs01 > 0.049), #Only Producer cells, 
               cols = '#E34A33') +
  NoLegend() +
  theme(aspect.ratio=1)
ggsave(paste0('output/AdVstage/ScatterPlots/', samples[obj_count], '-prod_corLateGenes.png'))




#2. Correlation of all viral genes with one another ---------
genelist <- c('AAV2gs01', 'E1A', 'E1A.5', 'E1B.2', 'E3', 'E3.3', 'E3.4', 'E3.5', 
              'E2B', 'E2B.1', 'E2B.2', 'DBP-Late', 'E4', 'E4.3', 'E4.4', 'E4.5', 
              'E4.6', 'E4.7', 'E4-DBP',
              'IX', 'L1-6K', 'L2', 'L3', 'L4', 'E3-Fiber', 'UXP',
              'ML-L0', 'IVa2')

test_data <- list()
cor_matrix <- list()


##Calculate correlation matrix of all by all viral genes - Pearson ----------
for (i in 1:length(object_list)){
  test_data[[i]] <- FetchData(object_list[[i]], vars = genelist, layer = 'data')
  cor_matrix[[i]] <- cor(test_data[[i]], method = "pearson")
}

write.xlsx(cor_matrix[[1]], 
           file = 'output/AdVstage/CorrelationExp_AAV-vs-AdVgenes_20241202.xlsx', 
           sheetName = samples[[1]], append = FALSE)

write.xlsx(cor_matrix[[2]], 
           file = 'output/AdVstage/CorrelationExp_AAV-vs-AdVgenes_20241202.xlsx', 
           sheetName = samples[[2]], append = TRUE)

write.xlsx(cor_matrix[[3]], 
           file = 'output/AdVstage/CorrelationExp_AAV-vs-AdVgenes_20241202.xlsx', 
           sheetName = samples[[3]], append = TRUE)



##Calculate correlation matrix of all by all viral genes - Spearman --------------
for (i in 1:length(object_list)){
  test_data[[i]] <- FetchData(object_list[[i]], vars = genelist, layer = 'data')
  cor_matrix[[i]] <- cor(test_data[[i]], method = "spearman")
}

write.xlsx(cor_matrix[[1]], 
           file = 'output/AdVstage/CorrelationExp_AAV-vs-AdVgenes_spearman_20250421.xlsx', 
           sheetName = samples[[1]], append = FALSE)

write.xlsx(cor_matrix[[2]], 
           file = 'output/AdVstage/CorrelationExp_AAV-vs-AdVgenes_spearman_20250421.xlsx', 
           sheetName = samples[[2]], append = TRUE)

write.xlsx(cor_matrix[[3]], 
           file = 'output/AdVstage/CorrelationExp_AAV-vs-AdVgenes_spearman_20250421.xlsx', 
           sheetName = samples[[3]], append = TRUE)



##Plot in heatmap -------------
trimmed_matrix <- list()
melted_matrix <- list()

for (i in 1:3) {
  trimmed_matrix[[i]] <- get_upper_tri(cor_matrix[[i]])
  melted_matrix[[i]] <- reshape2::melt(trimmed_matrix[[i]], na.rm = TRUE)
}

obj_count <- 3
ggplot(data = melted_matrix[[obj_count]], aes(Var2, Var1, fill = value))+
  geom_tile(color = "white")+
  scale_fill_gradient2(low = "blue", high = "red", mid = "white", 
                       midpoint = 0, limit = c(-1,1), space = "Lab", 
                       #name="Spearman\nCorrelation"
                       name="Pearson\nCorrelation"
  ) +
  theme_minimal()+ 
  theme(axis.text.x = element_text(angle = 45, vjust = 1, 
                                   size = 10, hjust = 1))+
  coord_fixed() +
  labs(title = samples[[obj_count]])

ggsave('output/AdVstage/12hpos_heatmap_corviralgenes-pearson.pdf')
ggsave('output/AdVstage/18hneg_heatmap_corviralgenes-pearson.pdf')
ggsave('output/AdVstage/18hpos_heatmap_corviralgenes-pearson.pdf')

ggsave('output/AdVstage/12hpos_heatmap_corviralgenes-spearman.pdf')
ggsave('output/AdVstage/18hneg_heatmap_corviralgenes-spearman.pdf')
ggsave('output/AdVstage/18hpos_heatmap_corviralgenes-spearman.pdf')



##Plot only correlations with AAV gene ---------
trimmed_matrix <- list()
AAV_cor <- list()
AAV_melt <- list()

for (i in 1:3) {
  trimmed_matrix[[i]] <- get_upper_tri(cor_matrix[[i]])
  AAV_cor[[i]] <- data.frame(trimmed_matrix[[i]])[1, 2:28]
  AAV_melt[[i]] <- melt(AAV_cor[[i]], na.rm = F)
}

plot_lim <- c(min(min(AAV_melt[[1]]$value, na.rm = T), min(AAV_melt[[2]]$value, na.rm = T), min(AAV_melt[[3]]$value, na.rm = T)),
              max(max(AAV_melt[[1]]$value, na.rm = T), max(AAV_melt[[2]]$value, na.rm = T), max(AAV_melt[[3]]$value, na.rm = T)))

obj_count <- 3
ggplot(data = AAV_melt[[obj_count]], aes(x = variable, y = 1, fill = value))+
  geom_tile(color = "white")+
  scale_fill_gradient2(low = "blue", high = "red", mid = "white", 
                       midpoint = 0, limit = plot_lim, space = "Lab", 
                       name="Spearman\nCorrelation"
                       #name="Pearson\nCorrelation"
  ) +
  theme_minimal()+ 
  theme(axis.text.x = element_text(angle = 45, vjust = 1, 
                                   size = 10, hjust = 1))+
  labs(title = paste0(samples[[obj_count]], ' - all cells'))

ggsave('output/AdVstage/12hpos_heatmap_corAAV-AdVgenes.pdf')
ggsave('output/AdVstage/18hneg_heatmap_corAAV-AdVgenes.pdf')
ggsave('output/AdVstage/18hpos_heatmap_corAAV-AdVgenes.pdf')

ggsave('output/AdVstage/12hpos_heatmap_corAAV-AdVgenes_spearman.pdf')
ggsave('output/AdVstage/18hneg_heatmap_corAAV-AdVgenes_spearman.pdf')
ggsave('output/AdVstage/18hpos_heatmap_corAAV-AdVgenes_spearman.pdf')


#2.2. Correlation of all viral genes with one another - only PRODUCER cells ------------
genelist <- c('AAV2gs01', 'E1A', 'E1A.5', 'E1B.2', 'E3', 'E3.3', 'E3.4', 'E3.5', 
              'E2B', 'E2B.1', 'E2B.2', 'DBP-Late', 'E4', 'E4.3', 'E4.4', 'E4.5', 
              'E4.6', 'E4.7', 'E4-DBP',
              'IX', 'L1-6K', 'L2', 'L3', 'L4', 'E3-Fiber', 'UXP',
              'ML-L0', 'IVa2')

test_data_prod <- list()
cor_matrix_prod <- list()

AAVcells <- list()
for (i in 1:length(object_list)){
  AAVcells[[i]] <- WhichCells(object_list[[i]], expression = AAV2gs01 > 0.049)
}


##Calculate correlation matrix of all by all viral genes - Pearson ----------
for (i in 1:length(object_list)){
  test_data_prod[[i]] <- FetchData(object_list[[i]], vars = genelist, layer = 'data', cells = AAVcells[[i]])
  cor_matrix_prod[[i]] <- cor(test_data_prod[[i]], method = "pearson")
}

write.xlsx(cor_matrix_prod[[1]], 
           file = 'output/AdVstage/CorrelationExp_AAV-vs-AdVgenes_prod_20251022.xlsx', 
           sheetName = samples[[1]], append = FALSE)

write.xlsx(cor_matrix_prod[[2]], 
           file = 'output/AdVstage/CorrelationExp_AAV-vs-AdVgenes_prod_20251022.xlsx', 
           sheetName = samples[[2]], append = TRUE)

write.xlsx(cor_matrix_prod[[3]], 
           file = 'output/AdVstage/CorrelationExp_AAV-vs-AdVgenes_prod_20251022.xlsx', 
           sheetName = samples[[3]], append = TRUE)


##Calculate correlation matrix of all by all viral genes - Spearman ----------
for (i in 1:length(object_list)){
  test_data_prod[[i]] <- FetchData(object_list[[i]], vars = genelist, layer = 'data', cells = AAVcells[[i]])
  cor_matrix_prod[[i]] <- cor(test_data_prod[[i]], method = "spearman")
}

write.xlsx(cor_matrix_prod[[1]], 
           file = 'output/AdVstage/CorrelationExp_AAV-vs-AdVgenes_prod_spearman_20251022.xlsx', 
           sheetName = samples[[1]], append = FALSE)

write.xlsx(cor_matrix_prod[[2]], 
           file = 'output/AdVstage/CorrelationExp_AAV-vs-AdVgenes_prod_spearman_20251022.xlsx', 
           sheetName = samples[[2]], append = TRUE)

write.xlsx(cor_matrix_prod[[3]], 
           file = 'output/AdVstage/CorrelationExp_AAV-vs-AdVgenes_prod_spearman_20251022.xlsx', 
           sheetName = samples[[3]], append = TRUE)


##Plot in heatmap -------------
trimmed_matrix_prod <- list()
melted_matrix_prod <- list()

for (i in 1:length(object_list)) {
  trimmed_matrix_prod[[i]] <- get_upper_tri(cor_matrix_prod[[i]])
  melted_matrix_prod[[i]] <- reshape2::melt(trimmed_matrix_prod[[i]], na.rm = TRUE)
}

obj_count <- 3
ggplot(data = melted_matrix_prod[[obj_count]], aes(Var2, Var1, fill = value))+
  geom_tile(color = "white")+
  scale_fill_gradient2(low = "blue", high = "red", mid = "white", 
                       midpoint = 0, limit = c(-1,1), space = "Lab", 
                       name = "Spearman\nCorrelation"
                       #name="Pearson\nCorrelation"
  ) +
  theme_minimal()+ 
  theme(axis.text.x = element_text(angle = 45, vjust = 1, 
                                   size = 10, hjust = 1))+
  coord_fixed() +
  labs(title = paste0(samples[[obj_count]], ' - producers'))

ggsave('output/AdVstage/12hpos-prod_heatmap_corviralgenes-pearson.pdf')
ggsave('output/AdVstage/18hneg-prod_heatmap_corviralgenes-pearson.pdf')
ggsave('output/AdVstage/18hpos-prod_heatmap_corviralgenes-pearson.pdf')

ggsave('output/AdVstage/12hpos-prod_heatmap_corviralgenes-spearman.pdf')
ggsave('output/AdVstage/18hneg-prod_heatmap_corviralgenes-spearman.pdf')
ggsave('output/AdVstage/18hpos-prod_heatmap_corviralgenes-spearman.pdf')


##Plot only correlations with AAV gene ---------------
trimmed_matrix_prod <- list()
AAV_cor_prod <- list()
AAV_melt_prod <- list()

for (i in 1:3) {
  trimmed_matrix_prod[[i]] <- get_upper_tri(cor_matrix_prod[[i]])
  AAV_cor_prod[[i]] <- data.frame(trimmed_matrix_prod[[i]])[1, 2:28]
  AAV_melt_prod[[i]] <- melt(AAV_cor_prod[[i]], na.rm = F)
}

plot_lim_prod <- c(min(min(AAV_melt_prod[[1]]$value, na.rm = T), min(AAV_melt_prod[[2]]$value, na.rm = T), min(AAV_melt_prod[[3]]$value, na.rm = T)),
                   max(max(AAV_melt_prod[[1]]$value, na.rm = T), max(AAV_melt_prod[[2]]$value, na.rm = T), max(AAV_melt_prod[[3]]$value, na.rm = T)))

obj_count <- 1
ggplot(data = AAV_melt_prod[[obj_count]], aes(x = variable, y = 1, fill = value))+
  geom_tile(color = "white")+
  scale_fill_gradient2(low = "blue", high = "red", mid = "white", 
                       midpoint = 0, limit = plot_lim_prod, space = "Lab", 
                       #name="Spearman\nCorrelation"
                       name="Pearson\nCorrelation"
  ) +
  theme_minimal()+ 
  theme(axis.text.x = element_text(angle = 45, vjust = 1, 
                                   size = 10, hjust = 1))+
  labs(title = paste0(samples[[obj_count]], ' - producers'))

ggsave('output/AdVstage/12hpos-prod_heatmap_corAAV-AdVgenes.pdf')
ggsave('output/AdVstage/18hneg-prod_heatmap_corAAV-AdVgenes.pdf')
ggsave('output/AdVstage/18hpos-prod_heatmap_corAAV-AdVgenes.pdf')

ggsave('output/AdVstage/12hpos-prod_heatmap_corAAV-AdVgenes_spearman.pdf')
ggsave('output/AdVstage/18hneg-prod_heatmap_corAAV-AdVgenes_spearman.pdf')
ggsave('output/AdVstage/18hpos-prod_heatmap_corAAV-AdVgenes_spearman.pdf')


#2.3. Correlation of all viral genes with one another - only NON-PRODUCER cells ------------
genelist <- c('AAV2gs01', 'E1A', 'E1A.5', 'E1B.2', 'E3', 'E3.3', 'E3.4', 'E3.5', 
              'E2B', 'E2B.1', 'E2B.2', 'DBP-Late', 'E4', 'E4.3', 'E4.4', 'E4.5', 
              'E4.6', 'E4.7', 'E4-DBP',
              'IX', 'L1-6K', 'L2', 'L3', 'L4', 'E3-Fiber', 'UXP',
              'ML-L0', 'IVa2')

test_data_Nprod <- list()
cor_matrix_Nprod <- list()

notAAVcells <- list()
for (i in 1:length(object_list)){
  notAAVcells[[i]] <- WhichCells(object_list[[i]], expression = AAV2gs01 < 0.049)
}


##Calculate correlation matrix of all by all viral genes - Pearson ----------
for (i in 1:length(object_list)){
  test_data_Nprod[[i]] <- FetchData(object_list[[i]], vars = genelist, layer = 'data', cells = notAAVcells[[i]])
  cor_matrix_Nprod[[i]] <- cor(test_data_Nprod[[i]], method = "pearson")
}

write.xlsx(cor_matrix[[1]], 
           file = 'output/AdVstage/CorrelationExp_AAV-vs-AdVgenes_Nprod_20250421.xlsx', 
           sheetName = samples[[1]], append = FALSE)

write.xlsx(cor_matrix[[2]], 
           file = 'output/AdVstage/CorrelationExp_AAV-vs-AdVgenes_Nprod_20250421.xlsx', 
           sheetName = samples[[2]], append = TRUE)

write.xlsx(cor_matrix[[3]], 
           file = 'output/AdVstage/CorrelationExp_AAV-vs-AdVgenes_Nprod_20250421.xlsx', 
           sheetName = samples[[3]], append = TRUE)


##Calculate correlation matrix of all by all viral genes - Spearman ----------
for (i in 1:length(object_list)){
  test_data_Nprod[[i]] <- FetchData(object_list[[i]], vars = genelist, layer = 'data', cells = notAAVcells[[i]])
  cor_matrix_Nprod[[i]] <- cor(test_data_Nprod[[i]], method = "spearman")
}

write.xlsx(cor_matrix[[1]], 
           file = 'output/AdVstage/CorrelationExp_AAV-vs-AdVgenes_Nprod_spearman_20250421.xlsx', 
           sheetName = samples[[1]], append = FALSE)

write.xlsx(cor_matrix[[2]], 
           file = 'output/AdVstage/CorrelationExp_AAV-vs-AdVgenes_Nprod_spearman_20250421.xlsx', 
           sheetName = samples[[2]], append = TRUE)

write.xlsx(cor_matrix[[3]], 
           file = 'output/AdVstage/CorrelationExp_AAV-vs-AdVgenes_Nprod_spearman_20250421.xlsx', 
           sheetName = samples[[3]], append = TRUE)


##Plot in heatmap -------------
trimmed_matrix_Nprod <- list()
melted_matrix_Nprod <- list()

for (i in 1:length(object_list)) {
  trimmed_matrix_Nprod[[i]] <- get_upper_tri(cor_matrix_Nprod[[i]])
  melted_matrix_Nprod[[i]] <- reshape2::melt(trimmed_matrix_Nprod[[i]], na.rm = TRUE)
}

obj_count <- 3
ggplot(data = melted_matrix_Nprod[[obj_count]], aes(Var2, Var1, fill = value))+
  geom_tile(color = "white")+
  scale_fill_gradient2(low = "blue", high = "red", mid = "white", 
                       midpoint = 0, limit = c(-1,1), space = "Lab", 
                       name = "Spearman\nCorrelation"
                       #name="Pearson\nCorrelation"
  ) +
  theme_minimal()+ 
  theme(axis.text.x = element_text(angle = 45, vjust = 1, 
                                   size = 10, hjust = 1))+
  coord_fixed() +
  labs(title = paste0(samples[[obj_count]], ' - non-producers'))

ggsave('output/AdVstage/12hpos-Nprod_heatmap_corviralgenes-pearson.pdf')
ggsave('output/AdVstage/18hneg-Nprod_heatmap_corviralgenes-pearson.pdf')
ggsave('output/AdVstage/18hpos-Nprod_heatmap_corviralgenes-pearson.pdf')

ggsave('output/AdVstage/12hpos-Nprod_heatmap_corviralgenes-spearman.pdf')
ggsave('output/AdVstage/18hneg-Nprod_heatmap_corviralgenes-spearman.pdf')
ggsave('output/AdVstage/18hpos-Nprod_heatmap_corviralgenes-spearman.pdf')




#3. Scatter plots of AdV genes------------
genesplot <- c('GFP-T2A-BCR', 'E1A', 'E1A.5', 'E1B.2', 'E3', 'E3.3', 'E3.4', 'E3.5', 
               'E2B', 'E2B.1', 'E2B.2', 'DBP-Late', 'E4', 'E4.3', 'E4.4', 'E4.5', 
               'E4.6', 'E4.7', 'E4-DBP',
               'IX', 'L1-6K', 'L2', 'L3', 'L4', 'E3-Fiber', 'UXP',
               'ML-L0', 'IVa2')

genesname <- c('GFP-T2A-BCR', 'E1A', 'E1A-5', 'E1B-2', 'E3', 'E3-3', 'E3-4', 'E3-5', 
               'E2B', 'E2B-1', 'E2B-2', 'DBP-Late', 'E4', 'E4-3', 'E4-4', 'E4-5', 
               'E4-6', 'E4-7', 'E4-DBP',
               'IX', 'L1-6K', 'L2', 'L3', 'L4', 'E3-Fiber', 'UXP',
               'ML-L0', 'IVa2')

##All by all genes
for (i in 1:3) {
  for (j in 1:length(genesplot)) {
    counts <- FetchData(object_list[[i]], vars = genesplot[j], layer = 'data', cells = AAVcells[[i]])
    
    if (sum(counts[,1]) > 0) {
      p1 <- FeatureScatter(object_list[[i]], 
                           feature1 = 'AAV2gs01', 
                           feature2 = genesplot[j], 
                           cells = AAVcells[[i]], 
                           cols = '#E34A33') +
        NoLegend() +
        theme(aspect.ratio=1)
      
      if (i == 1) {
        ggsave(paste0('output/AdVstage/ScatterPlots/12hpos-prod_cor', genesname[j], '.png'),
               plot = p1,
               width = 5.81,
               height = 5.95,
               units = 'in')
      } else if (i == 2) {
        ggsave(paste0('output/AdVstage/ScatterPlots/18hneg-prod_cor', genesname[j], '.png'),
               plot = p1,
               width = 5.81,
               height = 5.95,
               units = 'in')
      } else if (i == 3) {
        ggsave(paste0('output/AdVstage/ScatterPlots/18hpos-prod_cor', genesname[j], '.png'),
               plot = p1,
               width = 5.81,
               height = 5.95,
               units = 'in')
      }
      
    } else {
      next
    }
    
  }
}


##Selected
obj_count <- 3
FeatureScatter(object_list[[obj_count]], 
               'AAV2gs01', 
               'GFP-T2A-BCR', 
               cells = AAVcells[[obj_count]], 
               cols = '#E34A33') +
  NoLegend() +
  theme(aspect.ratio=1)

