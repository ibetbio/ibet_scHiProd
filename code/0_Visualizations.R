#Title: Visualizations
#Author: Sofia Batalha, 2025

#Description: generation of several plots used for publication. Includes some
#statistical tests performed on the data from the respective plots.


### REQUIRED LIBRARIES ###
library(tidyverse)
library(xlsx)
library(patchwork)
library(cowplot)
library(RColorBrewer)
library(viridis)
library(Seurat)




#0. SAMPLES & DIRECTORIES-----
samples <- c('t0H', 't12H_inf_neg', 't12H_inf_pos', 't12H_notinf_neg', 
             't12H_notinf_pos', 't18H_inf_neg', 't18H_inf_pos')

dir_processed <- "data/processed_2/"
dir_metadata <- 'data/metadata/'


#A) SINGLE SAMPLES #############
#1. Load datasets into a list --------
object_list <- list()

for (i in 1:length(samples)) {
  object_list[[i]] <- readRDS(file = paste0(dir_processed, samples[[i]], '.rds'))
}


#Producer identity annotation in PCA space -------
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



#Cell cycle phase on PCA space ---------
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


#AAV expression on PCA space -------------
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


#E1A.5 expression on PCA space ------------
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


#L4 expression on PCA space -------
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







#B) GROUPED #################
#1. Load merged dataset ---------
hiprod_full <- readRDS("data/processed_2/hiprod_full.rds")



#rAAV expression level by sample -----------
VlnPlot(hiprod_full, 
        features = c('AAV2gs01'), 
        group.by = 'orig.ident',
        cols = c('gray35', '#E6A8B5', '#F4D35E', '#A7C5EB', '#8BAF9F', '#7B3B8B', '#B78B56'),
        pt.size = 0.02) +
  NoLegend() + 
  geom_hline(yintercept=0.05)


#Comparison of #Genes across samples (prod vs n-prod)------
library(scales)
hiprod_prod <- subset(hiprod_full, subset=(AAV2gs01>0.049))
hiprod_Nprod <- subset(hiprod_full, subset=(AAV2gs01<=0.049))
lims_genes <- max(FetchData(hiprod_full, vars = 'nFeature_RNA'))

#Producers
p2 <- VlnPlot(hiprod_prod, 
              features = 'nFeature_RNA',
              group.by = 'orig.ident',
              y.max = 9900L,
              pt.size = 0,
              cols = c('gray35', '#E6A8B5', '#F4D35E', '#A7C5EB', '#8BAF9F', '#7B3B8B', '#B78B56'),
              ncol = 1) &
  geom_boxplot(width=0.1, fill="white") &
  NoLegend() &
  labs(title = '#Genes per cell - producer cells')
p2
ggsave('output/QC/prod_Vln_nGenes.pdf')


#Non-producers
p4 <- VlnPlot(hiprod_Nprod, 
              features = 'nFeature_RNA',
              group.by = 'orig.ident',
              y.max = 9900L,
              pt.size = 0,
              cols = c('gray35', '#E6A8B5', '#F4D35E', '#A7C5EB', '#8BAF9F', '#7B3B8B', '#B78B56'),
              ncol = 1) &
  geom_boxplot(width=0.1, fill="white") &
  NoLegend() &
  labs(title = '#Genes per cell - non-producer cells')
p4
ggsave('output/QC/n-prod_Vln_nGenes.pdf')


#Expression of key Ad5 genes across samples (violin) ------
#E1A
VlnPlot(hiprod_full, 
        features = 'E1A.5',
        group.by = "orig.ident",
        pt.size = 0,
        cols = c('gray35', '#E6A8B5', '#F4D35E', '#A7C5EB', '#8BAF9F', '#7B3B8B', '#B78B56'),
        ncol = 1) &
  geom_boxplot(width=0.1, fill="white")

#L4
VlnPlot(hiprod_full, 
        features = 'L4',
        group.by = "orig.ident",
        pt.size = 0,
        cols = c('gray35', '#E6A8B5', '#F4D35E', '#A7C5EB', '#8BAF9F', '#7B3B8B', '#B78B56'),
        ncol = 1) &
  geom_boxplot(width=0.1, fill="white")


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
Idents(hiprod_full) <- 'orig.ident'
expressiondata <- data.frame(cellID = rownames(p1[[1]]$data),
                             EarlyGenes_UCell = p1[[1]]$data$EarlyGenes_UCell,
                             ident = p1[[1]]$data$ident) %>%
  pivot_wider(names_from = ident, values_from = EarlyGenes_UCell)
results_wilcox[[1]] <- wilcox.test(expressiondata$t12H_inf_neg, expressiondata$t12H_inf_pos, alternative = "two.sided")
results_wilcox[[2]] <- wilcox.test(expressiondata$t18H_inf_neg, expressiondata$t18H_inf_pos, alternative = "two.sided")
results_wilcox[[3]] <- wilcox.test(expressiondata$t12H_inf_neg, expressiondata$t18H_inf_neg, alternative = "two.sided")
results_wilcox[[4]] <- wilcox.test(expressiondata$t12H_inf_pos, expressiondata$t18H_inf_pos, alternative = "two.sided")



##Statistics for plot of Late Genes
expressiondata <- data.frame(cellID = rownames(p1[[2]]$data),
                             LateGenes_UCell = p1[[2]]$data$LateGenes_UCell,
                             ident = p1[[2]]$data$ident) %>%
  pivot_wider(names_from = ident, values_from = LateGenes_UCell)
results_wilcox[[1]] <- wilcox.test(expressiondata$t12H_inf_neg, expressiondata$t12H_inf_pos, alternative = "two.sided")
results_wilcox[[2]] <- wilcox.test(expressiondata$t18H_inf_neg, expressiondata$t18H_inf_pos, alternative = "two.sided")
results_wilcox[[3]] <- wilcox.test(expressiondata$t12H_inf_neg, expressiondata$t18H_inf_neg, alternative = "two.sided")
results_wilcox[[4]] <- wilcox.test(expressiondata$t12H_inf_pos, expressiondata$t18H_inf_pos, alternative = "two.sided")



#Comparison of AdV gene score across samples (prod vs n-prod)------
hiprod_prod <- subset(hiprod_full, subset=(AAV2gs01>0.049))
hiprod_Nprod <- subset(hiprod_full, subset=(AAV2gs01<=0.049))
lims_early <- max(FetchData(hiprod_prod, vars = 'EarlyGenes_UCell'))
lims_late <- max(FetchData(hiprod_prod, vars = 'LateGenes_UCell'))

#Prod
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
p1
ggsave('output/AdVstage/AdVscores_byAAV/prod_Vln_Earlyscores.pdf')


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
p2
ggsave('output/AdVstage/AdVscores_byAAV/prod_Vln_Latescores.pdf')


#Non-prod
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
p3
ggsave('output/AdVstage/AdVscores_byAAV/n-prod_Vln_Earlyscores.pdf')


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
p4
ggsave('output/AdVstage/AdVscores_byAAV/n-prod_Vln_Latescores.pdf')


##Statistics for plot of Early Genes
p5 <- VlnPlot(hiprod_full, 
              features = c('EarlyGenes_UCell'),
              group.by = 'orig.ident',
              split.by = 'AAV',
              pt.size = 0,
              ncol = 1) +
  labs(title = 'Early Gene score - producer vs non-producer cells')
p5

pre_data <- p5[[1]]$data %>%
  mutate(split = forcats::fct_recode(split, "Nonproducer" = "Non-producer"))

expressiondata <- data.frame(cellID = rownames(pre_data),
                             EarlyGenes_UCell = pre_data$EarlyGenes_UCell,
                             ident = interaction(pre_data$ident, pre_data$split, sep = '_')) %>%
  pivot_wider(names_from = ident, values_from = EarlyGenes_UCell)

colnames(expressiondata)

results_wilcox <- list()
results_wilcox[[1]] <- wilcox.test(expressiondata$t12H_inf_neg_Nonproducer, expressiondata$t12H_inf_neg_Producer, alternative = "two.sided")
results_wilcox[[2]] <- wilcox.test(expressiondata$t12H_inf_pos_Nonproducer, expressiondata$t12H_inf_pos_Producer, alternative = "two.sided")
results_wilcox[[3]] <- wilcox.test(expressiondata$t18H_inf_neg_Nonproducer, expressiondata$t18H_inf_neg_Producer, alternative = "two.sided")
results_wilcox[[4]] <- wilcox.test(expressiondata$t18H_inf_pos_Nonproducer, expressiondata$t18H_inf_pos_Producer, alternative = "two.sided")

results_wilcox


##Statistics for plot of Late Genes
p6 <- VlnPlot(hiprod_full, 
              features = c('LateGenes_UCell'),
              group.by = 'orig.ident',
              split.by = 'AAV',
              pt.size = 0,
              ncol = 1) +
  labs(title = 'Late Gene score - producer vs non-producer cells')
p6

pre_data <- p6[[1]]$data %>%
  mutate(split = forcats::fct_recode(split,
                                     "Nonproducer" = "Non-producer"))

expressiondata <- data.frame(cellID = rownames(pre_data),
                             LateGenes_UCell = pre_data$LateGenes_UCell,
                             ident = interaction(pre_data$ident, pre_data$split, sep = '_')) %>%
  pivot_wider(names_from = ident, values_from = LateGenes_UCell)

results_wilcox <- list()
results_wilcox[[1]] <- wilcox.test(expressiondata$t12H_inf_neg_Nonproducer, expressiondata$t12H_inf_neg_Producer, alternative = "two.sided")
results_wilcox[[2]] <- wilcox.test(expressiondata$t12H_inf_pos_Nonproducer, expressiondata$t12H_inf_pos_Producer, alternative = "two.sided")
results_wilcox[[3]] <- wilcox.test(expressiondata$t18H_inf_neg_Nonproducer, expressiondata$t18H_inf_neg_Producer, alternative = "two.sided")
results_wilcox[[4]] <- wilcox.test(expressiondata$t18H_inf_pos_Nonproducer, expressiondata$t18H_inf_pos_Producer, alternative = "two.sided")

results_wilcox


##Median and average expression scores ------------
viralscores <- c('EarlyGenes_UCell', 'LateGenes_UCell')
viralscores_data <- FetchData(hiprod_full,
                              vars = c(viralscores, 'orig.ident', 'AAV'),
                              layer = 'data',
                              clean = FALSE)

infsamples <- c('t12H_inf_neg', 't12H_inf_pos', 't18H_inf_neg', 't18H_inf_pos')


#Split by response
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


#Not split by response
viralscores_data_2 <- viralscores_data[,1:3]
CTMs_2 <- viralscores_data_2 %>%
  group_by(orig.ident) %>%
  summarise(across(1:(ncol(viralscores_data_2)-1), list(median = median, mean = mean))) %>%
  as.data.frame()

write.xlsx(CTMs_2, 
           file = 'output/AdVstage/CentralTendencyviralscores_grouped_20251006.xlsx', 
           sheetName = 'grouped', append = TRUE)

