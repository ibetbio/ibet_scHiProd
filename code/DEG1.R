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
samples <- c('t0H', 't12H_inf_neg', 't12H_inf_pos', 't12H_notinf_neg', 
             't12H_notinf_pos', 't18H_inf_neg', 't18H_inf_pos')

#With viral gene signature scores (from filtered barcode matrices)
object_list <- list()
for (i in 1:7) {
  object_list[[i]] <- readRDS(file=paste0('data/processed_2/1_Clustering/', samples[[i]], '_virusscores.rds'))
}

#Single samples
t12H_inf_pos_virusscores <- readRDS("data/processed_2/1_Clustering/t12H_inf_pos_virusscores.rds")
t18H_inf_neg_virusscores <- readRDS("data/processed_2/1_Clustering/t18H_inf_neg_virusscores.rds")
t18H_inf_pos_virusscores <- readRDS("data/processed_2/1_Clustering/t18H_inf_pos_virusscores.rds")


#SAVE------------
saveRDS(t12H_inf_pos_virusscores, file = 'data/processed_2/1_Clustering/t12H_inf_pos_virusscores.rds')
saveRDS(t18H_inf_neg_virusscores, file = 'data/processed_2/1_Clustering/t18H_inf_neg_virusscores.rds')
saveRDS(t18H_inf_pos_virusscores, file = 'data/processed_2/1_Clustering/t18H_inf_pos_virusscores.rds')



#FUNCTIONS -----------
#VlnPlots for 2 groups with statistics
plot_wilcox_group <- function(object, gene_list, ident_test){
  plot_wilcox <- function(one_gene){
    VlnPlot(object, 
            features = one_gene,
            group.by = "AAV",
            idents = ident_test[[1]],
            y.max = 1.05) + 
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

#1. Cluster-based DEG------------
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


#Candidate genes (from wet lab)
#CEBPA gene per cluster / per dataset
obj_count <- 7
Idents(object_list[[obj_count]]) <- "RNA_snn_res.0.2"
VlnPlot(object_list[[obj_count]], features = c('CEBPA'))


VlnPlot(object_list[[obj_count]], features = c('CEBPA'), group.by = 'orig.ident') + 
  NoLegend()

#2. DEG based on manual population gating -----------
#2.1. Classify as producers vs non-producers
AAVcells <- WhichCells(t12H_inf_pos_virusscores, expression = AAV2gs01 > 0.049)
notAAVcells <- WhichCells(t12H_inf_pos_virusscores, expression = AAV2gs01 < 0.049)

t12H_inf_pos_virusscores@meta.data$AAV <- ifelse(colnames(t12H_inf_pos_virusscores) %in% AAVcells, "Producer", "Non-producer")

#2.2. Confirm prod vs non-prod identity-----
DimPlot(t12H_inf_pos_virusscores, reduction = "umap", group.by = 'AAV', cols = c('gray93', '#E34A33')) +
  labs(title = 't12H_inf_pos - AAV producers')
FeaturePlot(t12H_inf_pos_virusscores, features = 'AAV2gs01', cols = c('gray93', '#E34A33'), reduction = 'umap', order = T) +
  labs(title = 't12H_inf_pos - AAV2gs01')

Idents(t12H_inf_pos_virusscores) <- 'AAV'

ident_test_input <- list(c('Producer', 'Non-producer'))
VlnPlot(t12H_inf_pos_virusscores, 
        features = 'AAV2gs01',
        group.by = "AAV",
        idents = ident_test_input[[1]],
        y.max = 2.5) + 
   NoLegend() +
   stat_compare_means(comparisons = ident_test_input,
                     hide.ns = FALSE,
                     method = 'wilcox.test',
                     paired = F,
                     label = 'p.format')

# AverageExpression(t18H_inf_pos_virusscores, features = 'AAV2gs01', group.by = 'AAV', layer = 'data')
# ?AverageExpression

aavexpdata_prod <- FetchData(
  t12H_inf_pos_virusscores,
  vars = 'AAV2gs01',
  cells = AAVcells,
  layer = 'data',
  clean = TRUE)
median(aavexpdata_prod$AAV2gs01)
mean(aavexpdata_prod$AAV2gs01)

aavexpdata_nonprod <- FetchData(
  t12H_inf_pos_virusscores,
  vars = 'AAV2gs01',
  cells = notAAVcells,
  layer = 'data',
  clean = TRUE)
median(aavexpdata_nonprod$AAV2gs01)
mean(aavexpdata_nonprod$AAV2gs01)

#2.3. Compare AdV infection metrics------
Idents(t12H_inf_pos_virusscores) <- 'AAV'
VlnPlot(t12H_inf_pos_virusscores, features = c('EarlyGenes_UCell', 'LateGenes_UCell', 'IntGenes_UCell'))

gene_list_input <- c('EarlyGenes_UCell', 'LateGenes_UCell', 'IntGenes_UCell')
ident_test_input <- list(c('Producer', 'Non-producer'))
plot_wilcox_group(object = t12H_inf_pos_virusscores, gene_list = gene_list_input, ident_test = ident_test_input)
plot_ttest_group(object = t12H_inf_pos_virusscores, gene_list = gene_list_input, ident_test = ident_test_input)

##Average expression
AAVcells <- WhichCells(t12H_inf_pos_virusscores, expression = AAV2gs01 > 0.049)
notAAVcells <- WhichCells(t12H_inf_pos_virusscores, expression = AAV2gs01 < 0.049)

advscoredata_prod <- FetchData(
  t12H_inf_pos_virusscores,
  vars = gene_list_input,
  cells = AAVcells,
  layer = 'data',
  clean = TRUE)

advscoredata_nonprod <- FetchData(
  t12H_inf_pos_virusscores,
  vars = gene_list_input,
  cells = notAAVcells,
  layer = 'data',
  clean = TRUE)

avg_prod <- c(mean(advscoredata_prod$EarlyGenes_UCell), 
              mean(advscoredata_prod$LateGenes_UCell),
              mean(advscoredata_prod$IntGenes_UCell))

avg_prod
  
avg_nonprod <- c(mean(advscoredata_nonprod$EarlyGenes_UCell), 
                 mean(advscoredata_nonprod$LateGenes_UCell),
                 mean(advscoredata_nonprod$IntGenes_UCell))
avg_nonprod

##Median expression
medians_prod <- c(median(advscoredata_prod$EarlyGenes_UCell), 
                  median(advscoredata_prod$LateGenes_UCell),
                  median(advscoredata_prod$IntGenes_UCell))
medians_prod

medians_nonprod <- c(median(advscoredata_nonprod$EarlyGenes_UCell), 
                      median(advscoredata_nonprod$LateGenes_UCell),
                      median(advscoredata_nonprod$IntGenes_UCell))
medians_nonprod

#2.4. Candidate genes----------
#CEBPA gene
Idents(t12H_inf_pos_virusscores) <- 'AAV'

ident_test_input <- list(c('Producer', 'Non-producer'))
VlnPlot(t12H_inf_pos_virusscores, 
        features = 'CEBPA',
        group.by = "AAV",
        idents = ident_test_input[[1]],
        y.max = 1.5) + 
  NoLegend() +
  stat_compare_means(comparisons = ident_test_input,
                     hide.ns = F,
                     method = 'wilcox.test',
                     paired = F,
                     label = 'p.format')

##Quantify CEBPA+ cells in each group
length(WhichCells(t12H_inf_pos_virusscores, cells = AAVcells, expression = CEBPA > 0))
length(WhichCells(t12H_inf_pos_virusscores, cells = notAAVcells, expression = CEBPA > 0))

#2.5. FindMarkers---------
library(EnhancedVolcano)

Idents(t12H_inf_pos_virusscores) <- 'AAV'

DE_AAV <-  FindMarkers(t12H_inf_pos_virusscores, 
            ident.1 = "Producer",  
            test.use = "wilcox",
            slot = 'data',
            logfc.threshold = 0.25, 
            min.pct = 0.01, 
            min.diff.pct = 0.05,
            only.pos = F,
            verbose = T)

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

DE_AAV_up <- DE_AAV[(DE_AAV$p_val_adj < 0.001) & (DE_AAV$avg_log2FC > 0.585), ]
DE_AAV_down <- DE_AAV[(DE_AAV$p_val_adj < 0.001) & (DE_AAV$avg_log2FC < -0.585), ]

write.xlsx(DE_AAV, file = "output/t12h_inf_pos/DEG_producers-vs-non_20241106.xlsx", 
           sheetName = 'DEG_wrs_full', append = FALSE) #wrs = wilcoxon rank sum
write.xlsx(DE_AAV_up, file = "output/t12h_inf_pos/DEG_producers-vs-non_20241106.xlsx", 
           sheetName = 'DEG_wrs_up', append = T)
write.xlsx(DE_AAV_down, file = "output/t12h_inf_pos/DEG_producers-vs-non_20241106.xlsx", 
           sheetName = 'DEG_wrs_down', append = T)

##Convert HGNC symbols to ensembl ID
library(biomaRt)
ensembl <- useEnsembl(biomart = "genes", dataset = "hsapiens_gene_ensembl", mirror = 'www')

queryIDs <- rownames(DE_AAV_down)
symbol_to_ensembl <- getBM(attributes = c('ensembl_gene_id', 'hgnc_symbol'),
                           filters = 'hgnc_symbol',
                           values = queryIDs,
                           mart = ensembl)

#2024-10-10: connectivity issues to ensembl servers

#2.6. FindMarkers w/ pseudobulk + DESeq2--------
#BiocManager::install("DESeq2")
library(DESeq2)

Idents(t18H_inf_neg_virusscores) <- 'AAV'

t18H_inf_neg_pseudo <- AggregateExpression(t18H_inf_neg_virusscores, 
                                           return.seurat = TRUE,
                                           group.by = "AAV", 
                                           normalization.method = "LogNormalize",
                                           scale.factor = 10000,
                                           margin = 1,
                                           verbose = TRUE)

DE_AAV <-  FindMarkers(t18H_inf_neg_pseudo, 
                       ident.1 = "Producer",
                       ident.2 = 'Non-producer',
                       test.use = "DESeq2",
                       slot = 'counts',
                       only.pos = F,
                       verbose = T)

#2024-10-11: pseudobulk approaches require at least 3 replicates

#2.7. Compare gene lists between conditions
DE_down_pos <- read.xlsx(file = "output/t18h_inf_pos/DEG_producers-vs-non_20241011.xlsx", 
          sheetName = 'DEG_wrs_down')
DE_down_neg <- read.xlsx(file = "output/t18h_inf_neg/DEG_producers-vs-non_20241010.xlsx", 
                         sheetName = 'DEG_wrs_down')

DE_up_pos <- read.xlsx(file = "output/t18h_inf_pos/DEG_producers-vs-non_20241011.xlsx", 
                         sheetName = 'DEG_wrs_up')
DE_up_neg <- read.xlsx(file = "output/t18h_inf_neg/DEG_producers-vs-non_20241010.xlsx", 
                         sheetName = 'DEG_wrs_up')

DE_down_common <- intersect(DE_down_pos$NA., DE_down_neg$NA.)
DE_down_common

DE_up_common <- intersect(DE_up_pos$NA., DE_up_neg$NA.)
DE_up_common


