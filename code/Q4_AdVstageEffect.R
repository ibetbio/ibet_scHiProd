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

#All samples
hiprod_full <- readRDS("~/R/scHiProd/data/processed_2/hiprod_full.rds")

#SAVE------------
saveRDS(t12H_inf_pos_virusscores, file = 'data/processed_2/1_Clustering/t12H_inf_pos_virusscores.rds')
saveRDS(t18H_inf_neg_virusscores, file = 'data/processed_2/1_Clustering/t18H_inf_neg_virusscores.rds')
saveRDS(t18H_inf_pos_virusscores, file = 'data/processed_2/1_Clustering/t18H_inf_pos_virusscores.rds')

#FUNCTIONS -----------
#VlnPlots for 2 groups with statistics
##All plots with same y-axis scale
plot_wilcox_group <- function(object, gene_list, ident_test){
  plot_wilcox <- function(one_gene){
    VlnPlot(object, 
            features = one_gene,
            group.by = "AAV",
            idents = ident_test[[1]],
            y.max = 6,
            cols = c('gray40', '#E34A33')) + 
      NoLegend() +
      stat_compare_means(comparisons = ident_test, 
                         hide.ns = FALSE,
                         method = 'wilcox.test',
                         paired = F,
                         label = 'p.format')
  }
  purrr::map(gene_list, plot_wilcox) %>% cowplot::plot_grid(plotlist = ., ncol = length(gene_list))
}


plot_ttest_group <- function(object, gene_list, ident_test){
  plot_ttest <- function(one_gene){
    VlnPlot(object, 
            features = one_gene,
            group.by = "AAV",
            idents = ident_test[[1]],
            y.max = 1.05) + 
      NoLegend() +
      stat_compare_means(comparisons = ident_test, 
                         hide.ns = FALSE,
                         method = 't.test',
                         paired = F,
                         label = 'p.format')
  }
  purrr::map(gene_list, plot_ttest) %>% cowplot::plot_grid(plotlist = ., ncol = length(gene_list))
}

#For correlation matrices
library(reshape2)
get_upper_tri <- function(exp_matrix){
  exp_matrix[lower.tri(exp_matrix)] <- NA
  return(exp_matrix)
}

#1. Effect of AdV infection stage-------------
for (i in 1:length(object_list)){
  Idents(object_list[[i]]) <- 'AAV'
}

AAVcells <- list()
for (i in 1:length(object_list)){
  AAVcells[[i]] <- WhichCells(object_list[[i]], expression = AAV2gs01 > 0.049)
}

notAAVcells <- list()
for (i in 1:length(object_list)){
  notAAVcells[[i]] <- WhichCells(object_list[[i]], expression = AAV2gs01 < 0.049)
}

#1.1. Correlation with AdV gene scores (Pearson)-----------
FeatureScatter(object_list[[3]], 'AAV2gs01', 'EarlyGenes_UCell', cols = c('gray20', '#E34A33'), group.by = 'AAV')
FeatureScatter(object_list[[3]], 'AAV2gs01', 'LateGenes_UCell', cols = c('gray20', '#E34A33'), group.by = 'AAV')

#Correlation with AdV gene scores - only producer cells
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




#1.2. Correlation with all AdV genes ---------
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


for (i in 1:3){ #Do not use until we find out why it's re-ordering some of the variables
  cor_matrix[[i]] <- read.xlsx(file = 'output/AdVstage/CorrelationExp_AAV-vs-AdVgenes_20241202.xlsx',
                               sheetName = samples[[i]])
  rownames(cor_matrix[[i]]) <- cor_matrix[[i]][,1]
  cor_matrix[[i]] <- cor_matrix[[i]][,2:29]
}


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

for (i in 1:3){ #Do not use until we find out why it's re-ordering some of the variables
  cor_matrix[[i]] <- read.xlsx(file = 'output/AdVstage/CorrelationExp_AAV-vs-AdVgenes_spearman_20250421.xlsx',
                               sheetName = samples[[i]])
  rownames(cor_matrix[[i]]) <- cor_matrix[[i]][,1]
  cor_matrix[[i]] <- cor_matrix[[i]][,2:29]
}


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
                       name="Spearman\nCorrelation"
                       #name="Pearson\nCorrelation"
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

#1.2.2. Correlation with all AdV genes - only AAV producer cells ------------
genelist <- c('AAV2gs01', 'E1A', 'E1A.5', 'E1B.2', 'E3', 'E3.3', 'E3.4', 'E3.5', 
              'E2B', 'E2B.1', 'E2B.2', 'DBP-Late', 'E4', 'E4.3', 'E4.4', 'E4.5', 
              'E4.6', 'E4.7', 'E4-DBP',
              'IX', 'L1-6K', 'L2', 'L3', 'L4', 'E3-Fiber', 'UXP',
              'ML-L0', 'IVa2')

test_data_prod <- list()
cor_matrix_prod <- list()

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

#1.2.3. Correlation with all AdV genes - only non-producer cells ------------
genelist <- c('AAV2gs01', 'E1A', 'E1A.5', 'E1B.2', 'E3', 'E3.3', 'E3.4', 'E3.5', 
              'E2B', 'E2B.1', 'E2B.2', 'DBP-Late', 'E4', 'E4.3', 'E4.4', 'E4.5', 
              'E4.6', 'E4.7', 'E4-DBP',
              'IX', 'L1-6K', 'L2', 'L3', 'L4', 'E3-Fiber', 'UXP',
              'ML-L0', 'IVa2')

test_data_Nprod <- list()
cor_matrix_Nprod <- list()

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




#1.3. Selected AdV genes------------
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

FeatureScatter(object_list[[3]], 'AAV2gs01', 'GFP-T2A-BCR', cols = c('gray20', '#E34A33'), group.by = 'AAV') +
  NoLegend()

obj_count <- 3
FeatureScatter(object_list[[obj_count]], 'AAV2gs01', 'GFP-T2A-BCR', cells = AAVcells[[obj_count]], cols = '#E34A33') +
  NoLegend() +
  theme(aspect.ratio=1)



obj_count <- 3
gene_list_input <- c('E3.3', 'E3.4', 'L3', 'E3-Fiber')
ident_test_input <- list(c('Producer', 'Non-producer'))

p1 <- VlnPlot(object_list[[obj_count]], 
        features = gene_list_input[1],
        group.by = "AAV",
        idents = ident_test_input[[1]],
        y.max = 6.5,
        cols = c('gray40', '#E34A33')) + 
  NoLegend() +
  labs(x = NULL) +
  stat_compare_means(comparisons = ident_test_input,
                     hide.ns = FALSE,
                     method = 'wilcox.test',
                     paired = F,
                     label = 'p.format')


p2 <- VlnPlot(object_list[[obj_count]], 
              features = gene_list_input[2],
              group.by = "AAV",
              idents = ident_test_input[[1]],
              y.max = 5.5,
              cols = c('gray40', '#E34A33')) + 
  NoLegend() +
  labs(x = NULL) +
  stat_compare_means(comparisons = ident_test_input,
                     hide.ns = FALSE,
                     method = 'wilcox.test',
                     paired = F,
                     label = 'p.format')

p3 <- VlnPlot(object_list[[obj_count]], 
              features = gene_list_input[3],
              group.by = "AAV",
              idents = ident_test_input[[1]],
              y.max = 7,
              cols = c('gray40', '#E34A33')) + 
  NoLegend() +
  labs(x = NULL) +
  stat_compare_means(comparisons = ident_test_input,
                     hide.ns = FALSE,
                     method = 'wilcox.test',
                     paired = F,
                     label = 'p.format')

p4 <- VlnPlot(object_list[[obj_count]], 
              features = gene_list_input[4],
              group.by = "AAV",
              idents = ident_test_input[[1]],
              y.max = 6,
              cols = c('gray40', '#E34A33')) + 
  NoLegend() +
  labs(x = NULL) +
  stat_compare_means(comparisons = ident_test_input,
                     hide.ns = FALSE,
                     method = 'wilcox.test',
                     paired = F,
                     label = 'p.format')

wrap_plots(p1, p2, p3, p4)

expdata_prod <- FetchData(
  object_list[[obj_count]],
  vars = gene_list_input,
  cells = AAVcells[[obj_count]],
  layer = 'data',
  clean = TRUE)
median(expdata_prod[[1]])
mean(expdata_prod[[1]])

median(expdata_prod[[2]])
mean(expdata_prod[[2]])

median(expdata_prod[[3]])
mean(expdata_prod[[3]])

median(expdata_prod[[4]])
mean(expdata_prod[[4]])

expdata_nonprod <- FetchData(
  object_list[[obj_count]],
  vars = gene_list_input,
  cells = notAAVcells[[obj_count]],
  layer = 'data',
  clean = TRUE)
median(expdata_nonprod[[1]])
mean(expdata_nonprod[[1]])

median(expdata_nonprod[[2]])
mean(expdata_nonprod[[2]])

median(expdata_nonprod[[3]])
mean(expdata_nonprod[[3]])

median(expdata_nonprod[[4]])
mean(expdata_nonprod[[4]])


#1.4. GROUPED - Comparison of AdV gene expression with housekeeping and along time-----------
hiprod_full <- readRDS(file='data/processed_2/hiprod_full.rds')
Idents(hiprod_full) <- 'AAV'

earlygenes <- c('E1A', 'E1B.2', 'E3.3', 'E4.3')
lategenes <- c('E3-Fiber', 'L4', 'L3')

VlnPlot(hiprod_full, 
        features = lategenes,
        group.by = "orig.ident",
        pt.size = 0,
        cols = c('gray35', '#E6A8B5', '#F4D35E', '#A7C5EB', '#8BAF9F', '#7B3B8B', '#B78B56'),
        ncol = 3)

VlnPlot(hiprod_full, 
        features = 'L3',
        group.by = "AAV",
        split.by = "orig.ident",
        pt.size = 0.02,
        cols = c('gray35', '#E6A8B5', '#F4D35E', '#A7C5EB', '#8BAF9F', '#7B3B8B', '#B78B56'))


#Calculate median and average expression across groups
##AdV genes of interest
advgenes <- c('E1A', 'E1B.2', 'E3.3', 'E4.3', 'E3-Fiber', 'L4', 'L3')
advgenes_data <- FetchData(
  hiprod_full,
  vars = c(advgenes, 'orig.ident', 'AAV'),
  layer = 'data',
  clean = FALSE)


samplesofint <- c('t12H_inf_neg', 't12H_inf_pos', 't18H_inf_neg', 't18H_inf_pos')
advgenes_data <- advgenes_data[advgenes_data$orig.ident %in% samplesofint, ]

advgenes_data$orig.ident <- as.factor(advgenes_data$orig.ident)
advgenes_data$AAV <- as.factor(advgenes_data$AAV)

CTMs <- advgenes_data %>%
  group_by(orig.ident, AAV) %>%
  summarise(across(1:7, list(median = median, mean = mean)))

##All viral genes
viralgenes <- c('AAV2gs01', 'E1A', 'E1A.5', 'E1B.2', 'E3', 'E3.3', 'E3.4', 'E3.5', 
              'E2B', 'E2B.1', 'E2B.2', 'DBP-Late', 'E4', 'E4.3', 'E4.4', 'E4.5', 
              'E4.6', 'E4.7', 'E4-DBP',
              'IX', 'L1-6K', 'L2', 'L3', 'L4', 'E3-Fiber', 'UXP',
              'ML-L0', 'IVa2')
viralgenes_data <- FetchData(
  hiprod_full,
  vars = c(viralgenes, 'orig.ident', 'AAV'),
  layer = 'data',
  clean = FALSE)

infsamples <- c('t12H_inf_neg', 't12H_inf_pos', 't18H_inf_neg', 't18H_inf_pos')
viralgenes_data <- viralgenes_data[viralgenes_data$orig.ident %in% infsamples, ]

viralgenes_data$orig.ident <- as.factor(viralgenes_data$orig.ident)
viralgenes_data$AAV <- as.factor(viralgenes_data$AAV)

CTMs <- viralgenes_data %>%
  group_by(orig.ident, AAV) %>%
  summarise(across(1:(ncol(viralgenes_data)-2), list(median = median, mean = mean)))

CTMs <- as.data.frame(CTMs)

write.xlsx(CTMs, 
           file = 'output/CentralTendencyviralgenes_grouped_20241209.xlsx', 
           sheetName = 'splitby', append = FALSE)

##Viral scores
viralscores <- c('EarlyGenes_UCell', 'LateGenes_UCell')
viralscores_data <- FetchData(hiprod_full,
                              vars = c(viralscores, 'orig.ident', 'AAV'),
                              layer = 'data',
                              clean = FALSE)

infsamples <- c('t12H_inf_neg', 't12H_inf_pos', 't18H_inf_neg', 't18H_inf_pos')
viralscores_data <- viralscores_data[viralscores_data$orig.ident %in% infsamples, ]
viralscores_data$orig.ident <- as.factor(viralscores_data$orig.ident)
viralscores_data$AAV <- as.factor(viralscores_data$AAV)

CTMs <- viralscores_data %>%
  group_by(orig.ident, AAV) %>%
  summarise(across(1:(ncol(viralscores_data)-2), list(median = median, mean = mean)))

CTMs <- as.data.frame(CTMs)

write.xlsx(CTMs, 
           file = 'output/AdVstage/CentralTendencyviralscores_grouped_20251006.xlsx', 
           sheetName = 'splitby', append = FALSE)


viralscores_data_2 <- viralscores_data[,1:3]
CTMs_2 <- viralscores_data_2 %>%
  group_by(orig.ident) %>%
  summarise(across(1:(ncol(viralscores_data_2)-1), list(median = median, mean = mean))) %>%
  as.data.frame()

write.xlsx(CTMs_2, 
           file = 'output/AdVstage/CentralTendencyviralscores_grouped_20251006.xlsx', 
           sheetName = 'grouped', append = TRUE)





#1.5. GROUPED: comparison of AdV genes and gene score across samples------
p1 <- VlnPlot(hiprod_full, 
        features = c('EarlyGenes_UCell', 'LateGenes_UCell'),
        group.by = "orig.ident",
        pt.size = 0,
        cols = c('gray35', '#E6A8B5', '#F4D35E', '#A7C5EB', '#8BAF9F', '#7B3B8B', '#B78B56'),
        ncol = 1) &
  geom_boxplot(width=0.1, fill="white")
p1
ggsave('output/AdVstage/all_Vln_EarlyLatescores.pdf')


VlnPlot(hiprod_full, 
        features = 'E1A.5',
        group.by = "orig.ident",
        pt.size = 0,
        cols = c('gray35', '#E6A8B5', '#F4D35E', '#A7C5EB', '#8BAF9F', '#7B3B8B', '#B78B56'),
        ncol = 1) &
  geom_boxplot(width=0.1, fill="white")


VlnPlot(hiprod_full, 
        features = 'L4',
        group.by = "orig.ident",
        pt.size = 0,
        cols = c('gray35', '#E6A8B5', '#F4D35E', '#A7C5EB', '#8BAF9F', '#7B3B8B', '#B78B56'),
        ncol = 1) &
  geom_boxplot(width=0.1, fill="white")




results_wilcox <- list()

##Statistics for plot of Early Genes
Idents(hiprod_full) <- 'orig.ident'
expressiondata <- data.frame(cellID = rownames(p1[[1]]$data),
                             EarlyGenes_UCell = p1[[1]]$data$EarlyGenes_UCell,
                             ident = p1[[1]]$data$ident) %>%
  pivot_wider(names_from = ident, values_from = EarlyGenes_UCell)
results_wilcox[[1]] <- wilcox.test(expressiondata$t12H_inf_neg, expressiondata$t12H_inf_pos, alternative = "two.sided")
results_wilcox[[2]] <- wilcox.test(expressiondata$t18H_inf_neg, expressiondata$t18H_inf_pos, alternative = "two.sided")
results_wilcox[[3]] <- wilcox.test(expressiondata$t12H_inf_neg, expressiondata$t18H_inf_neg, alternative = "two.sided")
results_wilcox[[4]] <- wilcox.test(expressiondata$t12H_inf_pos, expressiondata$t18H_inf_pos, alternative = "two.sided")

results_wilcox[[4]]

##Statistics for plot of Late Genes
expressiondata <- data.frame(cellID = rownames(p1[[2]]$data),
                             LateGenes_UCell = p1[[2]]$data$LateGenes_UCell,
                             ident = p1[[2]]$data$ident) %>%
  pivot_wider(names_from = ident, values_from = LateGenes_UCell)
results_wilcox[[1]] <- wilcox.test(expressiondata$t12H_inf_neg, expressiondata$t12H_inf_pos, alternative = "two.sided")
results_wilcox[[2]] <- wilcox.test(expressiondata$t18H_inf_neg, expressiondata$t18H_inf_pos, alternative = "two.sided")
results_wilcox[[3]] <- wilcox.test(expressiondata$t12H_inf_neg, expressiondata$t18H_inf_neg, alternative = "two.sided")
results_wilcox[[4]] <- wilcox.test(expressiondata$t12H_inf_pos, expressiondata$t18H_inf_pos, alternative = "two.sided")

results_wilcox[[4]]


#1.6. GROUPED: comparison of gene score across samples by AAV status------

Idents(hiprod_full) <- 'orig.ident'
hiprod_prod <- subset(hiprod_full, subset=(AAV2gs01>0.049))
hiprod_Nprod <- subset(hiprod_full, subset=(AAV2gs01<=0.049))
rm(hiprod_full)

p1 <- VlnPlot(hiprod_prod, 
              features = c('EarlyGenes_UCell'),
              group.by = 'orig.ident',
              y.max = 0.7,
              pt.size = 0,
              cols = c('gray35', '#E6A8B5', '#F4D35E', '#A7C5EB', '#8BAF9F', '#7B3B8B', '#B78B56'),
              ncol = 1) &
  geom_boxplot(width=0.1, fill="white") &
  NoLegend() &
  labs(title = 'Early Gene score - producer cells')


p2 <- VlnPlot(hiprod_prod, 
              features = c('LateGenes_UCell'),
              group.by = 'orig.ident',
              y.max = 1,
              pt.size = 0,
              cols = c('gray35', '#E6A8B5', '#F4D35E', '#A7C5EB', '#8BAF9F', '#7B3B8B', '#B78B56'),
              ncol = 1) &
  geom_boxplot(width=0.1, fill="white") &
  NoLegend() &
  labs(title = 'Late Gene score - producer cells')

p3 <- VlnPlot(hiprod_Nprod, 
              features = c('EarlyGenes_UCell'),
              group.by = 'orig.ident',
              y.max = 0.7,
              pt.size = 0,
              cols = c('gray35', '#E6A8B5', '#F4D35E', '#A7C5EB', '#8BAF9F', '#7B3B8B', '#B78B56'),
              ncol = 1) &
  geom_boxplot(width=0.1, fill="white") &
  NoLegend() &
  labs(title = 'Early Gene score - non-producer cells')

p4 <- VlnPlot(hiprod_Nprod, 
              features = c('LateGenes_UCell'),
              group.by = 'orig.ident',
              y.max = 1,
              pt.size = 0,
              cols = c('gray35', '#E6A8B5', '#F4D35E', '#A7C5EB', '#8BAF9F', '#7B3B8B', '#B78B56'),
              ncol = 1) &
  geom_boxplot(width=0.1, fill="white")&
  NoLegend() &
  labs(title = 'Late Gene score - non-producer cells')

expressiondata1 <- data.frame(cellID = rownames(p1[[1]]$data), #Prod Early
                             EarlyGenes_UCell = p1[[1]]$data$EarlyGenes_UCell,
                             ident = p1[[1]]$data$ident) %>%
  pivot_wider(names_from = ident, values_from = EarlyGenes_UCell)

expressiondata2 <- data.frame(cellID = rownames(p2[[1]]$data), #Prod Late
                             LateGenes_UCell = p2[[1]]$data$LateGenes_UCell,
                             ident = p2[[1]]$data$ident) %>%
  pivot_wider(names_from = ident, values_from = LateGenes_UCell)

expressiondata3 <- data.frame(cellID = rownames(p3[[1]]$data), #N-Prod Early
                              EarlyGenes_UCell = p3[[1]]$data$EarlyGenes_UCell,
                             ident = p3[[1]]$data$ident) %>%
  pivot_wider(names_from = ident, values_from = EarlyGenes_UCell)

expressiondata4 <- data.frame(cellID = rownames(p4[[1]]$data), #N-Prod Late
                             LateGenes_UCell = p4[[1]]$data$LateGenes_UCell,
                             ident = p4[[1]]$data$ident) %>%
  pivot_wider(names_from = ident, values_from = LateGenes_UCell)


results_wilcox <- list()
results_wilcox[[1]] <- wilcox.test(expressiondata1$t18H_inf_neg, expressiondata1$t18H_inf_pos, alternative = "two.sided") #18hpos vs neg in producers, EarlyGenes
results_wilcox[[2]] <- wilcox.test(expressiondata3$t18H_inf_neg, expressiondata3$t18H_inf_pos, alternative = "two.sided") #18hpos vs neg in non-producers, EarlyGenes
results_wilcox[[3]] <- wilcox.test(expressiondata2$t18H_inf_neg, expressiondata2$t18H_inf_pos, alternative = "two.sided") #18hpos vs neg in producers, LateGenes
results_wilcox[[4]] <- wilcox.test(expressiondata4$t18H_inf_neg, expressiondata4$t18H_inf_pos, alternative = "two.sided") #18hpos vs neg in non-producers, LateGenes

results_wilcox[[4]]
