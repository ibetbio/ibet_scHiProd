library(BiocManager)
library(tidyverse)
library(xlsx)
library(patchwork)
library(cowplot)
library(RColorBrewer)
library(viridis)
library(Seurat)
library(ggpubr)
library(svglite)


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

##1.1. Chi-sq test of independence -------------
library(stats)

comparisons <- c('t12H_inf_pos', 't18H_inf_neg', 't18H_inf_pos',
                 '0vs12h', '12NInf_DMSOvsnot', '12Inf_DMSOvsnot',
                 '18Inf_DMSOvsnot', 'Inf_12vs18', 'InfDMSO_12vs18',
                 '12_InfvsNInf', '12DMSO_InfvsNInf')

mat_test <- read.xlsx(file = 'output/CellCounts_AAV-vs-CellCycle_20241202.xlsx',
                           sheetName = comparisons[11])
mat_test <- mat_test[ , 1:4] %>% na.omit()

rownames(mat_test) <- mat_test[,1]
mat_test <- mat_test[,2:4]

chisq_res <- chisq.test(mat_test)
chisq_res
chisq_res$p.value








#2. AAV expression by cell cycle phase --------------
object_list_AAV <- lapply(object_list, subset, subset = (AAV2gs01>0.049))

p_12hpos <- VlnPlot(object_list_AAV[[1]], 
                    features = 'AAV2gs01',
                    group.by = "Phase",
                    y.max = 2.5,
                    cols = c('#55A0FB', '#05BE78', '#C0C000')) + 
  geom_boxplot(width=0.2, fill="white") +
  labs(title = 'AAV expression (t12H_inf_pos)')
p_12hpos$layers[[2]]$aes_params$alpha <- 0.2
p_12hpos
ggsave('output/CellCycle/12hpos_Vln_AAVbyCellCycle.pdf')

p_18hneg <- VlnPlot(object_list_AAV[[2]], 
                    features = 'AAV2gs01',
                    group.by = "Phase",
                    y.max = 4,
                    cols = c('#55A0FB', '#05BE78', '#C0C000')) + 
  geom_boxplot(width=0.2, fill="white") +
  labs(title = 'AAV expression (t18H_inf_neg)')
p_18hneg$layers[[2]]$aes_params$alpha <- 0.2
p_18hneg
ggsave('output/CellCycle/18hneg_Vln_AAVbyCellCycle.pdf')

p_18hpos <- VlnPlot(object_list_AAV[[3]], 
                    features = 'AAV2gs01',
                    group.by = "Phase",
                    y.max = 4.5,
                    cols = c('#55A0FB', '#05BE78', '#C0C000')) + 
  geom_boxplot(width=0.2, fill="white") +
  labs(title = 'AAV expression (t18H_inf_pos)')
p_18hpos$layers[[2]]$aes_params$alpha <- 0.2
p_18hpos
ggsave('output/CellCycle/18hpos_Vln_AAVbyCellCycle.pdf')

#Statistics

# expressiondata <- pivot_wider(p_18hpos$data,
#                               names_from = ident,
#                               values_from = AAV2gs01)
# head(expressiondata$G1[[1]], 5)
# wilcox.test(expressiondata$G1[[1]], expressiondata$G2M[[1]], alternative = "two.sided")


results_wilcox <- list()

expressiondata <- data.frame(cellID = rownames(p_12hpos$data),
                                       AAV2gs01 = p_12hpos$data$AAV2gs01,
                                       ident = p_12hpos$data$ident) %>%
  pivot_wider(names_from = ident, values_from = AAV2gs01)
results_wilcox[[1]] <- wilcox.test(expressiondata$G1, expressiondata$G2M, alternative = "two.sided")
results_wilcox[[2]] <- wilcox.test(expressiondata$G1, expressiondata$S, alternative = "two.sided")
results_wilcox[[3]] <- wilcox.test(expressiondata$S, expressiondata$G2M, alternative = "two.sided")

results_wilcox[[3]]


expressiondata <- data.frame(cellID = rownames(p_18hneg$data),
                             AAV2gs01 = p_18hneg$data$AAV2gs01,
                             ident = p_18hneg$data$ident) %>%
  pivot_wider(names_from = ident, values_from = AAV2gs01)
results_wilcox[[1]] <- wilcox.test(expressiondata$G1, expressiondata$G2M, alternative = "two.sided")
results_wilcox[[2]] <- wilcox.test(expressiondata$G1, expressiondata$S, alternative = "two.sided")
results_wilcox[[3]] <- wilcox.test(expressiondata$S, expressiondata$G2M, alternative = "two.sided")

results_wilcox[[3]]


expressiondata <- data.frame(cellID = rownames(p_18hpos$data),
                             AAV2gs01 = p_18hpos$data$AAV2gs01,
                             ident = p_18hpos$data$ident) %>%
  pivot_wider(names_from = ident, values_from = AAV2gs01)
results_wilcox[[1]] <- wilcox.test(expressiondata$G1, expressiondata$G2M, alternative = "two.sided")
results_wilcox[[2]] <- wilcox.test(expressiondata$G1, expressiondata$S, alternative = "two.sided")
results_wilcox[[3]] <- wilcox.test(expressiondata$S, expressiondata$G2M, alternative = "two.sided")

results_wilcox[[3]]



#UMAPS ----------
t18H_inf_pos <- readRDS("data/processed_2/t18H_inf_pos.rds")

AAVcells <- WhichCells(t18H_inf_pos, expression = AAV2gs01 > 0.049)
notAAVcells <- WhichCells(t18H_inf_pos, expression = AAV2gs01 < 0.049)
t18H_inf_pos@meta.data$AAV <- ifelse(colnames(t18H_inf_pos) %in% AAVcells, "Producer", "Non-producer")


FeaturePlot(object = t18H_inf_pos, 
            reduction = "umap", 
            features = 'AAV2gs01',
            split.by = 'AAV',
            order = TRUE, 
            label = F) +
  theme(aspect.ratio=1) +
  labs(title = 'AAV exp - 18hpi DMSO-pos',
       x = 'UMAP 1',
       y = 'UMAP 2') +
  scale_colour_gradientn(colours = brewer.pal(n = 7, name = "Reds"), na.value = "grey50")
ggsave(paste0('output/CellCycle/18hpos_UMAP_AAV.png'))

FeaturePlot(object = t18H_inf_pos, 
            reduction = "umap", 
            features = 'AAV2gs01',
            cells = AAVcells,
            order = TRUE, 
            label = F) +
  theme(aspect.ratio=1) +
  labs(title = 'AAV exp - 18hpi pos - Prod',
       x = 'UMAP 1',
       y = 'UMAP 2') +
  scale_colour_gradientn(colours = brewer.pal(n = 7, name = "Reds"), na.value = "grey50")
ggsave('output/CellCycle/18hpos_UMAP_AAV-scale.png')



DimPlot(t18H_inf_pos, 
        reduction = "umap", 
        group.by = "Phase",
        split.by = 'AAV',
        cols = c('#55A0FB', '#05BE78', 'maroon'),
        pt.size = 1) &
  theme(aspect.ratio = 1) &
  labs(title = 'Cell cycle - 18hpi pos',
       x = 'UMAP 1',
       y = 'UMAP 2')
ggsave('output/CellCycle/18hpos_UMAP_cellcycle.png')
