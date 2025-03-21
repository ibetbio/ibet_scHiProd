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
  AAVcells[[i]] <- WhichCells(object_list[[i]], ident = 'Producer')
}

notAAVcells <- list()
for (i in 1:length(object_list)){
  notAAVcells[[i]] <- WhichCells(object_list[[i]], ident = 'Non-producer')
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

cor_matrix[[1]] <- read.xlsx(file = 'output/CorrelationExp_AAV-vs-AdVgenes_20241202.xlsx',
                             sheetName = samples[[1]])
cor_matrix[[2]] <- read.xlsx(file = 'output/CorrelationExp_AAV-vs-AdVgenes_20241202.xlsx',
                             sheetName = samples[[2]])
cor_matrix[[3]] <- read.xlsx(file = 'output/CorrelationExp_AAV-vs-AdVgenes_20241202.xlsx',
                             sheetName = samples[[3]])


##Plot in heatmap 
trimmed_matrix <- list()
melted_matrix <- list()

for (i in 1:3) {
  trimmed_matrix[[i]] <- get_upper_tri(cor_matrix[[i]])
  #melted_matrix[[i]] <- melt(trimmed_matrix[[i]], na.rm = TRUE)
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
AAV_cor_12pos <- data.frame(trimmed_matrix[[1]])[1, 3:29]
AAV_cor_18neg <- data.frame(trimmed_matrix[[2]])[1, 3:29]
AAV_cor_18pos <- data.frame(trimmed_matrix[[3]])[1, 3:29]

melted_12pos <- melt(AAV_cor_12pos, na.rm = F)
melted_18neg <- melt(AAV_cor_18neg, na.rm = F)
melted_18pos <- melt(AAV_cor_18pos, na.rm = F)

plot_lim <- c(min(min(melted_12pos$value), min(melted_18neg$value), min(melted_18pos$value)),
              max(max(melted_12pos$value), max(melted_18neg$value), max(melted_18pos$value)))

p1 <- ggplot(data = melted_12pos, aes(x = variable, y = 1, fill = value))+
  geom_tile(color = "white")+
  scale_fill_gradient2(low = "blue", high = "red", mid = "white", 
                       midpoint = 0, limit = plot_lim, space = "Lab", 
                       name="Pearson\nCorrelation") +
  theme_minimal()+ 
  theme(axis.text.x = element_text(angle = 45, vjust = 1, 
                                   size = 10, hjust = 1))+
  labs(title = samples[[1]])
p1
ggsave('output/AdVstage/12hpos_heatmap_corAAV-AdVgenes.pdf')

p2 <- ggplot(data = melted_18neg, aes(x = variable, y = 1, fill = value))+
  geom_tile(color = "white")+
  scale_fill_gradient2(low = "blue", high = "red", mid = "white", 
                       midpoint = 0, limit = plot_lim, space = "Lab", 
                       name="Pearson\nCorrelation") +
  theme_minimal()+ 
  theme(axis.text.x = element_text(angle = 45, vjust = 1, 
                                   size = 10, hjust = 1))+
  labs(title = samples[[2]])
p2
ggsave('output/AdVstage/18hneg_heatmap_corAAV-AdVgenes.pdf')

p3 <- ggplot(data = melted_18pos, aes(x = variable, y = 1, fill = value))+
  geom_tile(color = "white")+
  scale_fill_gradient2(low = "blue", high = "red", mid = "white", 
                       midpoint = 0, limit = plot_lim, space = "Lab", 
                       name="Pearson\nCorrelation") +
  theme_minimal()+ 
  theme(axis.text.x = element_text(angle = 45, vjust = 1, 
                                   size = 10, hjust = 1))+
  labs(title = samples[[3]])
p3
ggsave('output/AdVstage/18hpos_heatmap_corAAV-AdVgenes.pdf')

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
  #melted_matrix_prod[[i]] <- melt(trimmed_matrix_prod[[i]], na.rm = TRUE)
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

melted_12pos_prod <- melt(AAV_cor_12pos_prod, na.rm = F)
melted_18neg_prod <- melt(AAV_cor_18neg_prod, na.rm = F)
melted_18pos_prod <- melt(AAV_cor_18pos_prod, na.rm = F)

plot_lim_prod <- c(min(min(melted_12pos_prod$value), min(melted_18neg_prod$value), min(melted_18pos_prod$value)),
              max(max(melted_12pos_prod$value), max(melted_18neg_prod$value), max(melted_18pos_prod$value)))

p1 <- ggplot(data = melted_12pos_prod, aes(x = variable, y = 1, fill = value))+
  geom_tile(color = "white")+
  scale_fill_gradient2(low = "blue", high = "red", mid = "white", 
                       midpoint = 0, limit = plot_lim_prod, space = "Lab", 
                       name="Pearson\nCorrelation") +
  theme_minimal()+ 
  theme(axis.text.x = element_text(angle = 45, vjust = 1, 
                                   size = 10, hjust = 1))+
  labs(title = samples[[1]])
p1
ggsave('output/AdVstage/12hpos_heatmap_corAAV-AdVgenes_producers.pdf')

p2 <- ggplot(data = melted_18neg_prod, aes(x = variable, y = 1, fill = value))+
  geom_tile(color = "white")+
  scale_fill_gradient2(low = "blue", high = "red", mid = "white", 
                       midpoint = 0, limit = plot_lim_prod, space = "Lab", 
                       name="Pearson\nCorrelation") +
  theme_minimal()+ 
  theme(axis.text.x = element_text(angle = 45, vjust = 1, 
                                   size = 10, hjust = 1))+
  labs(title = samples[[2]])
p2
ggsave('output/AdVstage/18hneg_heatmap_corAAV-AdVgenes_producers.pdf')

p3 <- ggplot(data = melted_18pos_prod, aes(x = variable, y = 1, fill = value)) +
  geom_tile(color = "white") +
  scale_fill_gradient2(low = "blue", high = "red", mid = "white", 
                       midpoint = 0, limit = plot_lim_prod, space = "Lab", 
                       name="Pearson\nCorrelation") +
  theme_minimal() + 
  theme(axis.text.x = element_text(angle = 45, vjust = 1, 
                                   size = 10, hjust = 1))+
  labs(title = samples[[3]])
p3
ggsave('output/AdVstage/18hpos_heatmap_corAAV-AdVgenes_producers.pdf')


#1.3. Selected AdV genes------------
FeatureScatter(object_list[[3]], 'AAV2gs01', 'E3-Fiber', cols = c('gray20', '#E34A33'), group.by = 'AAV') +
  NoLegend()

obj_count <- 2
FeatureScatter(object_list[[obj_count]], 'AAV2gs01', 'E1A.5', cells = AAVcells[[obj_count]], cols = '#E34A33') +
  NoLegend()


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

#xx. GROUPED: comparison of AdV gene score across samples------
p1 <- VlnPlot(hiprod_full, 
        features = c('EarlyGenes_UCell', 'LateGenes_UCell'),
        group.by = "orig.ident",
        pt.size = 0,
        cols = c('gray35', '#E6A8B5', '#F4D35E', '#A7C5EB', '#8BAF9F', '#7B3B8B', '#B78B56'),
        ncol = 1) &
  geom_boxplot(width=0.1, fill="white")
p1
ggsave('output/AdVstage/all_Vln_EarlyLatescores.pdf')

results_wilcox <- list()

##Statistics for plot of Early Genes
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



