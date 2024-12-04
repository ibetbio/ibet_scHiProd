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

#1. Effect of AdV infection stage-------------
for (i in 1:length(object_list)){
  Idents(object_list[[i]]) <- 'AAV'
}

AAVcells <- list()
for (i in 1:length(object_list)){
  AAVcells[[i]] <- WhichCells(object_list[[i]], ident = 'Producer')
}

#1.1. Correlation with AdV gene scores (Pearson)-----------
FeatureScatter(object_list[[3]], 'AAV2gs01', 'EarlyGenes_UCell', cols = c('gray20', '#E34A33'), group.by = 'AAV')
FeatureScatter(object_list[[3]], 'AAV2gs01', 'LateGenes_UCell', cols = c('gray20', '#E34A33'), group.by = 'AAV')

#Correlation with AdV gene scores - only producer cells
obj_count <- 3
FeatureScatter(object_list[[obj_count]], 'AAV2gs01', 'EarlyGenes_UCell', cells = AAVcells[[obj_count]], cols = '#E34A33')
FeatureScatter(object_list[[obj_count]], 'AAV2gs01', 'LateGenes_UCell', cells = AAVcells[[obj_count]], cols = '#E34A33')


#1.2. Correlation with all AdV genes (Pearson)---------
genelist <- c('AAV2gs01', 'E1A', 'E1A.5', 'E1B.2', 'E3', 'E3.3', 'E3.4', 'E3.5', 
              'E2B', 'E2B.1', 'E2B.2', 'DBP-Late', 'E4', 'E4.3', 'E4.4', 'E4.5', 
              'E4.6', 'E4.7', 'E4-DBP',
              'IX', 'L1-6K', 'L2', 'L3', 'L4', 'E3-Fiber', 'UXP',
              'ML-L0', 'IVa2')

test_data <- list()
cor_matrix <- list()

#Calculate correlation matrix of all by all viral genes
for (i in 1:length(object_list)){
  test_data[[i]] <- FetchData(object_list[[i]], vars = genelist)
  cor_matrix[[i]] <- cor(test_data[[i]])
}

write.xlsx(cor_matrix[[1]], 
           file = 'output/CorrelationExp_AAV-vs-AdVgenes_20241202.xlsx', 
           sheetName = samples[[1]], append = FALSE)

write.xlsx(cor_matrix[[2]], 
           file = 'output/CorrelationExp_AAV-vs-AdVgenes_20241202.xlsx', 
           sheetName = samples[[2]], append = TRUE)

write.xlsx(cor_matrix[[3]], 
           file = 'output/CorrelationExp_AAV-vs-AdVgenes_20241202.xlsx', 
           sheetName = samples[[3]], append = TRUE)

##Plot in heatmap 
library(reshape2)

get_upper_tri <- function(exp_matrix){
  exp_matrix[lower.tri(exp_matrix)]<- NA
  return(exp_matrix)
}

trimmed_matrix <- list()
melted_matrix <- list()

for (i in 1:length(object_list)) {
  trimmed_matrix[[i]] <- get_upper_tri(cor_matrix[[i]])
  melted_matrix[[i]] <- melt(trimmed_matrix[[i]], na.rm = TRUE)
}

obj_count <- 3
ggplot(data = melted_matrix[[obj_count]], aes(Var2, Var1, fill = value))+
  geom_tile(color = "white")+
  scale_fill_gradient2(low = "blue", high = "red", mid = "white", 
                       midpoint = 0, limit = c(-1,1), space = "Lab", 
                       name="Pearson\nCorrelation") +
  theme_minimal()+ 
  theme(axis.text.x = element_text(angle = 45, vjust = 1, 
                                   size = 10, hjust = 1))+
  coord_fixed() +
  labs(title = samples[[obj_count]])

##Alternative color palette
ggplot(data = melted_matrix, aes(Var2, Var1, fill = value))+
  geom_tile(color = "white")+
  scale_fill_distiller(name = "Pearson\nCorrelation",
                       type = "seq",
                       palette = 'Spectral',
                       direction = -1,
                       space = "Lab",
                       na.value = "grey50",
                       guide = "colourbar",
                       aesthetics = "fill") +
  theme_minimal()+ 
  theme(axis.text.x = element_text(angle = 45, vjust = 1, 
                                   size = 10, hjust = 1))+
  coord_fixed()

#Plot only correlations with AAV gene
AAV_cor_12pos <- data.frame(trimmed_matrix[[1]])[1, 2:28]
AAV_cor_18neg <- data.frame(trimmed_matrix[[2]])[1, 2:28]
AAV_cor_18pos <- data.frame(trimmed_matrix[[3]])[1, 2:28]

melted_12pos <- melt(AAV_cor_12pos, na.rm = TRUE)
melted_18neg <- melt(AAV_cor_18neg, na.rm = TRUE)
melted_18pos <- melt(AAV_cor_18pos, na.rm = TRUE)

plot_lim <- c(min(min(melted_12pos$value), min(melted_18neg$value), min(melted_18pos$value)),
              max(max(melted_12pos$value), max(melted_18neg$value), max(melted_18pos$value)))

ggplot(data = melted_18pos, aes(x = variable, y = 1, fill = value))+
  geom_tile(color = "white")+
  scale_fill_gradient2(low = "blue", high = "red", mid = "white", 
                       midpoint = 0, limit = plot_lim, space = "Lab", 
                       name="Pearson\nCorrelation") +
  theme_minimal()+ 
  theme(axis.text.x = element_text(angle = 45, vjust = 1, 
                                   size = 10, hjust = 1))+
  labs(title = samples[[3]])


#1.2.2. Correlation with all AdV genes (Pearson) - only AAV producer cells ------------
genelist <- c('AAV2gs01', 'E1A', 'E1A.5', 'E1B.2', 'E3', 'E3.3', 'E3.4', 'E3.5', 
              'E2B', 'E2B.1', 'E2B.2', 'DBP-Late', 'E4', 'E4.3', 'E4.4', 'E4.5', 
              'E4.6', 'E4.7', 'E4-DBP',
              'IX', 'L1-6K', 'L2', 'L3', 'L4', 'E3-Fiber', 'UXP',
              'ML-L0', 'IVa2')

test_data_prod <- list()
cor_matrix_prod <- list()

#Calculate correlation matrix of all by all viral genes
for (i in 1:length(object_list)){
  test_data_prod[[i]] <- FetchData(object_list[[i]], vars = genelist, cells = AAVcells[[i]])
  cor_matrix_prod[[i]] <- cor(test_data_prod[[i]])
}

##Plot in heatmap 
trimmed_matrix_prod <- list()
melted_matrix_prod <- list()

for (i in 1:length(object_list)) {
  trimmed_matrix_prod[[i]] <- get_upper_tri(cor_matrix_prod[[i]])
  melted_matrix_prod[[i]] <- melt(trimmed_matrix_prod[[i]], na.rm = TRUE)
}

obj_count <- 3
ggplot(data = melted_matrix_prod[[obj_count]], aes(Var2, Var1, fill = value))+
  geom_tile(color = "white")+
  scale_fill_gradient2(low = "blue", high = "red", mid = "white", 
                       midpoint = 0, limit = c(-1,1), space = "Lab", 
                       name="Pearson\nCorrelation") +
  theme_minimal()+ 
  theme(axis.text.x = element_text(angle = 45, vjust = 1, 
                                   size = 10, hjust = 1))+
  coord_fixed() +
  labs(title = samples[[obj_count]])

#Plot only correlations with AAV gene
AAV_cor_12pos_prod <- data.frame(trimmed_matrix_prod[[1]])[1, 2:28]
AAV_cor_18neg_prod <- data.frame(trimmed_matrix_prod[[2]])[1, 2:28]
AAV_cor_18pos_prod <- data.frame(trimmed_matrix_prod[[3]])[1, 2:28]

melted_12pos_prod <- melt(AAV_cor_12pos_prod, na.rm = TRUE)
melted_18neg_prod <- melt(AAV_cor_18neg_prod, na.rm = TRUE)
melted_18pos_prod <- melt(AAV_cor_18pos_prod, na.rm = TRUE)

plot_lim_prod <- c(min(min(melted_12pos_prod$value), min(melted_18neg_prod$value), min(melted_18pos_prod$value)),
              max(max(melted_12pos_prod$value), max(melted_18neg_prod$value), max(melted_18pos_prod$value)))

ggplot(data = melted_18pos_prod, aes(x = variable, y = 1, fill = value))+
  geom_tile(color = "white")+
  scale_fill_gradient2(low = "blue", high = "red", mid = "white", 
                       midpoint = 0, limit = plot_lim_prod, space = "Lab", 
                       name="Pearson\nCorrelation") +
  theme_minimal()+ 
  theme(axis.text.x = element_text(angle = 45, vjust = 1, 
                                   size = 10, hjust = 1))+
  labs(title = samples[[3]])



#1.3. Selected AdV genes------------
FeatureScatter(object_list[[3]], 'AAV2gs01', 'E3-Fiber', cols = c('gray20', '#E34A33'), group.by = 'AAV') +
  NoLegend()


obj_count <- 3
FeatureScatter(object_list[[obj_count]], 'AAV2gs01', 'E1A.5', cells = AAVcells[[obj_count]], cols = '#E34A33') +
  NoLegend()

#1.4. GROUPED - Comparison of AdV gene expression with housekeeping-----------
hiprod_full <- readRDS(file='data/processed_2/hiprod_full.rds')

VlnPlot(object_list[[1]], 
        features = 'HPRT1',
        group.by = "AAV") +
  NoLegend()


ident_test_input <- list(c('Non-producer', 'Producer'))
VlnPlot(object_list[[1]], 
        features = 'HPRT1',
        group.by = "AAV",
        idents = ident_test_input[[1]],
        y.max = 3) + 
  NoLegend() +
  stat_compare_means(comparisons = ident_test_input, 
                     hide.ns = FALSE,
                     method = 'wilcox.test',
                     paired = F,
                     label = 'p.format')
