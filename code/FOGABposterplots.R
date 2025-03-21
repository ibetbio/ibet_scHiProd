library(tidyverse)
library(xlsx)
library(patchwork)
library(cowplot)
library(RColorBrewer)
library(viridis)
library(Seurat)


#Pre-processing QC metrics---------
obj_count <- 2
ggplot(object_list[[obj_count]]@meta.data, aes(x=nFeature_RNA)) +
  geom_density(color="black", fill="blue", alpha = 1) + theme_classic() +
  geom_vline(xintercept=2000) + scale_x_log10() +
  labs(title = '12hpi neg - #Genes/cell')
ggsave('output/singlesamples/12hneg_QC_ngenes.pdf')

ggplot(object_list[[obj_count]]@meta.data, aes(x=nCount_RNA)) +
  geom_density(color="black", fill="blue", alpha = 1) + theme_classic() +
  geom_vline(xintercept=5000) + scale_x_log10() +
  labs(title = '12hpi neg - #UMI/cell')
ggsave('output/singlesamples/12hneg_QC_nUMI.pdf')

ggplot(object_list[[obj_count]]@meta.data, aes(x=percent.mt)) +
  geom_density(color="black", fill="blue", alpha = 1) + theme_classic() +
  geom_vline(xintercept=5) + xlim(0, 10) +
  labs(title = '12hpi neg - %mt genes/cell')
ggsave('output/singlesamples/12hneg_QC_mitogenes.pdf')

obj_count <- 7
ggplot(object_list[[obj_count]]@meta.data, aes(x=nFeature_RNA)) +
  geom_density(color="black", fill="blue", alpha = 1) + theme_classic() +
  geom_vline(xintercept=700) + scale_x_log10() +
  labs(title = '18hpi pos - #Genes/cell')
ggsave('output/singlesamples/18hpos_QC_ngenes.pdf')

ggplot(object_list[[obj_count]]@meta.data, aes(x=nCount_RNA)) +
  geom_density(color="black", fill="blue", alpha = 1) + theme_classic() +
  geom_vline(xintercept=1300) + scale_x_log10() +
  labs(title = '18hpi pos - #UMI/cell')
ggsave('output/singlesamples/18hpos_QC_nUMI.pdf')

ggplot(object_list[[obj_count]]@meta.data, aes(x=percent.mt)) +
  geom_density(color="black", fill="blue", alpha = 1) + theme_classic() +
  geom_vline(xintercept=5) + xlim(0, 10) +
  labs(title = '18hpi pos - %mt genes/cell')
ggsave('output/singlesamples/18hpos_QC_mitogenes.pdf')


#Individual sample features-----------
#Cell cycle phase on PCA space
obj_count <- 7
DimPlot(object_list[[obj_count]], 
        reduction = "pca", 
        group.by = "Phase",
        cols = c('#55A0FB', '#05BE78', 'maroon')) &
  theme(aspect.ratio = 1,
        panel.background = element_rect(fill='transparent', colour = NA),
        plot.background = element_rect(fill='transparent', colour = NA),
        panel.grid.major = element_blank(), 
        panel.grid.minor = element_blank()) &
  labs(title = samples[obj_count],
       x = 'PC 1',
       y = 'PC 2')
ggsave(paste0('output/singlesamples/', samples[obj_count], '_PCA_phase.png'), bg='transparent')


#AAV expression on PCA space
obj_count <- 7
FeaturePlot(object = object_list[[obj_count]], 
            reduction = "pca", 
            features = 'AAV2gs01',
            order = TRUE, 
            label = F) +
  theme(aspect.ratio=1) +
  labs(title = paste0('AAV exp - ', samples[obj_count]),
       x = 'PC 1',
       y = 'PC 2') +
  scale_colour_gradientn(colours = brewer.pal(n = 7, name = "Reds"))
ggsave(paste0('output/singlesamples/', samples[obj_count], '_PCA_AAV.png'))


#GFP expression on PCA space
lims_GFP <- c(0, max(FetchData(object_list[[7]], vars = 'GFP-T2A-BCR')))

obj_count <- 7
FeaturePlot(object = object_list[[obj_count]], 
            reduction = "pca", 
            features = 'GFP-T2A-BCR',
            order = TRUE, 
            label = F) +
  theme(aspect.ratio=1) +
  labs(title = paste0('GFP exp - ', samples[obj_count]),
       x = 'PC 1',
       y = 'PC 2') & 
  scale_color_viridis_c(option = "H", 
                        direction = 1, 
                        na.value = "grey50",
                        limits = lims_GFP)
ggsave(paste0('output/singlesamples/', samples[obj_count], '_PCA_GFP.png'))


#E1A.5 expression on PCA space
lims_E1A <- c(0, max(FetchData(object_list[[6]], vars = 'E1A.5')))

obj_count <- 7
FeaturePlot(object = object_list[[obj_count]], 
            reduction = "pca", 
            features = 'E1A.5',
            order = TRUE, 
            label = F) +
  theme(aspect.ratio=1) +
  labs(title = paste0('E1A.5 exp - ', samples[obj_count]),
       x = 'PC 1',
       y = 'PC 2') & 
  scale_color_viridis_c(option = "H", 
                        direction = 1, 
                        na.value = "grey50",
                        limits = lims_E1A)
ggsave(paste0('output/singlesamples/', samples[obj_count], '_PCA_E1A.png'))


#L4 expression on PCA space
lims_L4 <- c(0, max(FetchData(object_list[[7]], vars = 'L4')))

obj_count <- 7
FeaturePlot(object = object_list[[obj_count]], 
            reduction = "pca", 
            features = 'L4',
            order = TRUE, 
            label = F) +
  theme(aspect.ratio=1) +
  labs(title = paste0('L4 exp - ', samples[obj_count]),
       x = 'PC 1',
       y = 'PC 2') & 
  scale_color_viridis_c(option = "H", 
                        direction = 1, 
                        na.value = "grey50",
                        limits = lims_L4)
ggsave(paste0('output/singlesamples/', samples[obj_count], '_PCA_L4.png'))


#%mt genes on PCA space
obj_count <- 7
FeaturePlot(object = object_list[[obj_count]], 
            reduction = "pca", 
            features = 'percent.mt',
            order = TRUE, 
            label = F) +
  theme(aspect.ratio=1) +
  labs(title = paste0('% mito genes - ', samples[obj_count]),
       x = 'PC 1',
       y = 'PC 2') & 
  scale_color_viridis_c(option = "H", 
                        direction = 1, 
                        na.value = "grey50",
                        limits = c(0, 5))
ggsave(paste0('output/singlesamples/', samples[obj_count], '_PCA_mitogenes.png'))


#Prod vs N-Prod in UMAP space
t18H_inf_pos <- readRDS("data/processed_2/t18H_inf_pos.rds")
t12H_inf_pos <- readRDS("data/processed_2/t12H_inf_pos.rds")
t0H <- readRDS("data/processed_2/t0H.rds")

##18hpi DMSO-pos
AAVcells <- WhichCells(t18H_inf_pos, expression = AAV2gs01 > 0.049)
t18H_inf_pos@meta.data$AAV <- ifelse(colnames(t18H_inf_pos) %in% AAVcells, "Producer", "Non-producer")

DimPlot(t18H_inf_pos, reduction = "umap", group.by = 'AAV', cols = c('gray80', '#E34A33')) +
  theme(aspect.ratio=1) +
  labs(title = '18hpi, DMSO-pos - AAV producers',
       x = 'UMAP 1',
       y = 'UMAP 2')
ggsave('output/singlesamples/t18hpos_UMAP_prod.png')

##12hpi DMSO-pos
AAVcells <- WhichCells(t12H_inf_pos, expression = AAV2gs01 > 0.049)
t12H_inf_pos@meta.data$AAV <- ifelse(colnames(t12H_inf_pos) %in% AAVcells, "Producer", "Non-producer")

DimPlot(t12H_inf_pos, 
        reduction = "umap", 
        group.by = 'AAV', 
        order = TRUE, 
        cols = c('gray80', '#E34A33')) +
  theme(aspect.ratio=1) +
  labs(title = '12hpi, DMSO-pos - AAV producers',
       x = 'UMAP 1',
       y = 'UMAP 2')
ggsave('output/singlesamples/t12hpos_UMAP_prod.png')

##0hpi
AAVcells <- WhichCells(t0H, expression = AAV2gs01 > 0.049)
t0H@meta.data$AAV <- ifelse(colnames(t0H) %in% AAVcells, "Producer", "Non-producer")

DimPlot(t0H, 
        reduction = "umap", 
        group.by = 'AAV', 
        order = TRUE, 
        cols = c('gray80', '#E34A33')) +
  theme(aspect.ratio=1) +
  labs(title = '0hpi - AAV producers',
       x = 'UMAP 1',
       y = 'UMAP 2')
ggsave('output/singlesamples/t0h_UMAP_prod.png')


#Grouped analysis -----------
VlnPlot(hiprod_full, 
        features = c('AAV2gs01'), 
        group.by = 'orig.ident',
        cols = c('gray35', '#E6A8B5', '#F4D35E', '#A7C5EB', '#8BAF9F', '#7B3B8B', '#B78B56'),
        pt.size = 0.02) +
  NoLegend() + 
  geom_hline(yintercept=0.05)

#Cell cycle effect---------




#AdV infection stage effect----------
#Comparison of AdV gene score across samples------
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


#DEG Prod vs N-Prod: volcano plots-------------
library(EnhancedVolcano)

#12hpi, DMSO-pos
DE_AAV <- read.xlsx(file = "output/t12h_inf_pos/t12h_inf_pos-DEG_producers-vs-non_20241106.xlsx", 
          sheetName = 'DEG_wrs_full')
row.names(DE_AAV) <- DE_AAV$NA.
  
EnhancedVolcano(DE_AAV, 
                rownames(DE_AAV),
                x ="avg_log2FC", 
                y ="p_val_adj",
                title = "Producer vs Non-producer",
                subtitle = '12hpi, DMSO-pos',
                pCutoff = 0.001,
                FCcutoff = 0.585,
                legendPosition = "top",
                labSize = 4,
                pointSize = 1)
ggsave('output/t12h_inf_pos/12hpos_Volcano_DEGprod.pdf')
ggsave('output/t12h_inf_pos/12hpos_Volcano_DEGprod.png')


#18hpi, DMSO-neg
DE_AAV <- read.xlsx(file = "output/t18h_inf_neg/t18h_inf_neg-DEG_producers-vs-non_20241010.xlsx", 
                    sheetName = 'DEG_wrs_full')
row.names(DE_AAV) <- DE_AAV$NA.

EnhancedVolcano(DE_AAV, 
                rownames(DE_AAV),
                x ="avg_log2FC", 
                y ="p_val_adj",
                title = "Producer vs Non-producer",
                subtitle = '18hpi, DMSO-neg',
                pCutoff = 0.001,
                FCcutoff = 0.585,
                legendPosition = "top",
                labSize = 4,
                pointSize = 1)
ggsave('output/t18h_inf_neg/18hneg_Volcano_DEGprod.pdf')
ggsave('output/t18h_inf_neg/18hneg_Volcano_DEGprod.png')

#18hpi, DMSO-pos
DE_AAV <- read.xlsx(file = "output/t18h_inf_pos/t18h_inf_pos-DEG_producers-vs-non_20241011.xlsx", 
                    sheetName = 'DEG_wrs_full')
row.names(DE_AAV) <- DE_AAV$NA.

EnhancedVolcano(DE_AAV, 
                rownames(DE_AAV),
                x ="avg_log2FC", 
                y ="p_val_adj",
                title = "Producer vs Non-producer",
                subtitle = '18hpi, DMSO-pos',
                pCutoff = 0.001,
                FCcutoff = 0.585,
                legendPosition = "top",
                labSize = 4,
                pointSize = 1)
ggsave('output/t18h_inf_pos/18hpos_Volcano_DEGprod.pdf')
ggsave('output/t18h_inf_pos/18hpos_Volcano_DEGprod.png')
