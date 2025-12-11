#Title: Differential gene expression
#Author: Sofia Batalha, 2025

#Description: 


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

#2.5. FindMarkers + Volcano plots---------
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

saves <- c("output/DEG/t12h_inf_pos/t12h_inf_pos-DEG_producers-vs-non_20241106.xlsx",
           "output/DEG/t18h_inf_neg/t18h_inf_neg-DEG_producers-vs-non_20241010.xlsx",
           "output/DEG/t18h_inf_pos/t18h_inf_pos-DEG_producers-vs-non_20241011.xlsx")
save_count <- 3

DE_AAV <- read.xlsx(file = saves[save_count], sheetName = 'DEG_wrs_full')
row.names(DE_AAV) <- DE_AAV[,1]
DE_AAV <- DE_AAV[,2:6]

DE_AAV_up <- DE_AAV[(DE_AAV$p_val_adj < 0.05) & (DE_AAV$avg_log2FC > 0.585), ]
DE_AAV_down <- DE_AAV[(DE_AAV$p_val_adj < 0.05) & (DE_AAV$avg_log2FC < -0.585), ]

write.xlsx(DE_AAV, file = saves[save_count], 
           sheetName = 'DEG_wrs_full', append = FALSE) #wrs = wilcoxon rank sum
write.xlsx(DE_AAV_up, file = saves[save_count], sheetName = 'DEG_wrs_up', append = T)
write.xlsx(DE_AAV_down, file = saves[save_count], sheetName = 'DEG_wrs_down', append = T)

##Convert HGNC symbols to ensembl ID
library(biomaRt)
ensembl <- useEnsembl(biomart = "genes", dataset = "hsapiens_gene_ensembl", mirror = 'www')

queryIDs <- rownames(DE_AAV_down)
symbol_to_ensembl <- getBM(attributes = c('ensembl_gene_id', 'hgnc_symbol'),
                           filters = 'hgnc_symbol',
                           values = queryIDs,
                           mart = ensembl)

#2024-10-10: connectivity issues to ensembl servers

#2.7. Compare gene lists between conditions-----------
DE_down_12pos <- read.xlsx(file = "output/DEG/t12h_inf_pos/t12h_inf_pos-DEG_producers-vs-non_20241106.xlsx", 
                           sheetName = 'DEG_wrs_down')
DE_down_18pos <- read.xlsx(file = "output/DEG/t18h_inf_pos/t18h_inf_pos-DEG_producers-vs-non_20241011.xlsx", 
                           sheetName = 'DEG_wrs_down')
DE_down_18neg <- read.xlsx(file = "output/DEG/t18h_inf_neg/t18h_inf_neg-DEG_producers-vs-non_20241010.xlsx", 
                           sheetName = 'DEG_wrs_down')

DE_up_12pos <- read.xlsx(file = "output/DEG/t12h_inf_pos/t12h_inf_pos-DEG_producers-vs-non_20241106.xlsx", 
                         sheetName = 'DEG_wrs_up')
DE_up_18pos <- read.xlsx(file = "output/DEG/t18h_inf_pos/t18h_inf_pos-DEG_producers-vs-non_20241011.xlsx", 
                         sheetName = 'DEG_wrs_up')
DE_up_18neg <- read.xlsx(file = "output/DEG/t18h_inf_neg/t18h_inf_neg-DEG_producers-vs-non_20241010.xlsx", 
                         sheetName = 'DEG_wrs_up')

common_down_12posvs18pos <- intersect(DE_down_12pos[,1], DE_down_18pos[,1])
common_down_18negvs18pos <- intersect(DE_down_18neg[,1], DE_down_18pos[,1])
common_down_12posvs18neg <- intersect(DE_down_12pos[,1], DE_down_18neg[,1])
common_down_12posvs18negvs18pos <- intersect(common_down_18negvs18pos, DE_down_12pos[,1])
common_down_12posvs18neg
common_down_12posvs18negvs18pos

common_up_12posvs18pos <- intersect(DE_up_12pos[,1], DE_up_18pos[,1])
common_up_18negvs18pos <- intersect(DE_up_18neg[,1], DE_up_18pos[,1])
common_up_12posvs18neg <- intersect(DE_up_12pos[,1], DE_up_18neg[,1])
common_up_12posvs18negvs18pos <- intersect(common_up_18negvs18pos, DE_up_12pos[,1])

common_up_18negvs18pos
common_up_12posvs18pos
common_up_12posvs18neg
common_up_12posvs18negvs18pos

setdiff(setdiff(DE_up_18pos[,1], common_up_12posvs18pos), common_up_18negvs18pos)
setdiff(DE_down_12pos[,1], common_down_12posvs18neg)

#2.8. Gene set functional annotation ------------
library(clusterProfiler)
library(org.Hs.eg.db)
library(enrichplot)


##1. Setup gene list---------
saves <- c("output/DEG/t12h_inf_pos/t12h_inf_pos-DEG_producers-vs-non_20241106.xlsx",
           "output/DEG/t18h_inf_neg/t18h_inf_neg-DEG_producers-vs-non_20241010.xlsx",
           "output/DEG/t18h_inf_pos/t18h_inf_pos-DEG_producers-vs-non_20241011.xlsx")
samples <- c('t12h_inf_pos', 't18h_inf_neg', 't18h_inf_pos')
sample_count <- 3

DEG_results <- read.xlsx(file = saves[sample_count], sheetName = 'DEG_wrs_full')
colnames(DEG_results)[1] <- 'gene'

#1.1. Gene names (for over-representation analysis)
gene_names_up <- DEG_results$gene[(DEG_results$avg_log2FC > 0.58) & (DEG_results$p_val_adj < 0.05)]
gene_names_down <- DEG_results$gene[(DEG_results$avg_log2FC < -0.58) & (DEG_results$p_val_adj < 0.05)]

gene_names_up

#1.2. Gene expression data (for GSEA)
DEG_results_filt <- DEG_results[DEG_results$p_val_adj < 0.05, ]

gene_list <- DEG_results_filt$avg_log2FC
names(gene_list) <- DEG_results_filt$gene
gene_list <- sort(gene_list, decreasing = T)

head(gene_list, 5)
gene_names_up

##2. GO over-representation analysis--------------
#keytypes(org.Hs.eg.db) #view keytypes accepted

GOenrichment <- enrichGO(gene = gene_names_up,
                         OrgDb = org.Hs.eg.db,
                         keyType = "SYMBOL",
                         ont = "BP", #MF, BP, CC 
                         pvalueCutoff = 0.05,
                         pAdjustMethod = "BH",
                         qvalueCutoff = 0.05,
                         minGSSize = 5,
                         maxGSSize = 500,
                         readable = T,
                         pool = FALSE)

##Reduce redundancy of enriched GO terms
GOenrichment <- pairwise_termsim(GOenrichment)
GOenrichment_simp <- simplify(GOenrichment,
                              cutoff = 0.7,
                              by = "p.adjust",
                              select_fun = min,
                              measure = "Wang")
GOenrichment
GOenrichment_simp
head(GOenrichment, 3)

barplot(GOenrichment_simp, 
        x = 'Count',
        color = "qvalue",
        showCategory=40,
        order = F,
        label_format=60) +
  labs(x = "Number of genes",
       fill = 'q-value',
       title = paste0(samples[sample_count], ' - enriched in NON-PRODUCERS (GO - CC)')) +
  theme(axis.text.y = element_text(size = 9),
        axis.text.x = element_text(size = 10),
        axis.title.x = element_text(size = 10),
        legend.text = element_text(size = 10),
        legend.title = element_text(size = 10)) +
  viridis::scale_fill_viridis()

ggsave(paste0('output/DEG/GeneOntology/', samples[sample_count], '_MF_enrichNPROD.pdf'), 
       width = 8.08,
       height = 5.2,
       units = "in",
       dpi = 300)

write.xlsx(GOenrichment_simp@result, 
           file = "output/DEG/GeneOntology/t18h_inf_pos_20251016.xlsx",
           sheetName = 'NonProd_MF',
           append = FALSE)

write.xlsx(GOenrichment_simp@result, 
           file = "output/DEG/GeneOntology/t18h_inf_pos_20251016.xlsx",
           sheetName = 'Prod_BP',
           append = TRUE)



### core plotting function (broken down from barplot.enrichResult at YuLab-SMU/enrichplot) ###
df <- fortify(GOenrichment_simp, showCategory=18, by='Count')

ggplot(df, aes(x = .data[['Count']], y = .data[["Description"]], fill = .data[["p.adjust"]])) +
  geom_col() + 
  scale_y_discrete() +
  set_enrichplot_color(type = "fill", name = "p.adjust") + #to order legend values from min to max
  labs(x = "Number of genes",
       y = NULL,
       fill = 'Adj p',
       title = paste0(samples[sample_count], ' - enriched in PRODUCERS (GO - BP)')) +
  theme(axis.text.y = element_text(size = 9),
        axis.text.x = element_text(size = 10),
        axis.title.x = element_text(size = 10),
        legend.text = element_text(size = 10),
        legend.title = element_text(size = 10)) +
  viridis::scale_fill_viridis()



##3. GSEA - Gene Ontology database ---------
GOgsea <- gseGO(geneList = gene_list,
                OrgDb = org.Hs.eg.db,
                keyType = "SYMBOL",
                ont = "CC", #MF, BP, CC 
                minGSSize = 5,
                maxGSSize = 500,
                pvalueCutoff = 0.05,
                pAdjustMethod = "BH",
                verbose = TRUE,
                seed = FALSE,
                by = "fgsea")
GOgsea

##Barplot
df <- fortify(GOgsea, showCategory=25) %>%
  dplyr::arrange(NES)

ggplot(df, aes(x = Count, y = forcats::fct_inorder(Description), fill = NES)) +
  geom_col() + 
  scale_y_discrete()+
  scale_fill_gradient2(low = "blue", mid = "white",  high = "red",  midpoint = 0) +
  #viridis::scale_fill_viridis() +
  labs(x = "Number of Genes",
       y = '',
       title = paste0(samples[sample_count], ' - GO GSEA Prod vs N-Prod (BP)'))

ggsave(paste0('output/DEG/GeneOntology/', samples[sample_count], '_BP_gsea-bar.pdf'), 
       # width = 5.77,
       # height = 5.2,
       # units = "in",
       dpi = 300)



write.xlsx(GOgsea@result, 
           file = "output/DEG/GeneOntology/t18h_inf_pos_20251016.xlsx",
           sheetName = 'GSEA_CC',
           append = TRUE)



##4. MSigDB over-representation analysis ------------
renv::install('msigdbr')
library(msigdbr)

msigdbr_collections()

#6.1. Obtain gene sets
hallmark_sets <- msigdbr(species = "Homo sapiens", collection = "H") %>%
  dplyr::select(gs_name, gene_symbol)

canonpath_sets <- msigdbr(species = "Homo sapiens", collection = "C2", subcollection = "CP") %>%
  dplyr::select(gs_name, gene_symbol)

regulatory_sets <- msigdbr(species = "Homo sapiens", collection = "C3") %>%
  dplyr::select(gs_name, gene_symbol)


##Analysis & visualization
HALLMARKenrichment <- enricher(gene_names_down,
                               pvalueCutoff = 0.05,
                               pAdjustMethod = "BH",
                               minGSSize = 5,
                               maxGSSize = 500,
                               qvalueCutoff = 0.05,
                               TERM2GENE = hallmark_sets)
HALLMARKenrichment

CANONPATHenrichment <- enricher(gene_names_down,
                               pvalueCutoff = 0.05,
                               pAdjustMethod = "BH",
                               minGSSize = 5,
                               maxGSSize = 500,
                               qvalueCutoff = 0.05,
                               TERM2GENE = canonpath_sets)
CANONPATHenrichment

REGULATORYenrichment <- enricher(gene_names_up,
                                pvalueCutoff = 0.05,
                                pAdjustMethod = "BH",
                                minGSSize = 5,
                                maxGSSize = 500,
                                qvalueCutoff = 0.05,
                                TERM2GENE = regulatory_sets)
REGULATORYenrichment


barplot(REGULATORYenrichment, 
        x = 'Count',
        color = "qvalue",
        showCategory=35,
        order = F,
        label_format=500) +
  labs(x = "Number of genes",
       fill = 'q-value',
       title = paste0(samples[sample_count], ' - enriched in NON-PRODUCERS (C3)')) +
  theme(axis.text.y = element_text(size = 8),
        axis.text.x = element_text(size = 10),
        axis.title.x = element_text(size = 10),
        legend.text = element_text(size = 10),
        legend.title = element_text(size = 10)) +
  viridis::scale_fill_viridis()

ggsave(paste0('output/DEG/MSigDB/', samples[sample_count], '_C3_enrichNPROD.pdf'), 
       width = 8.08,
       height = 5.2,
       units = "in",
       dpi = 300)


##5. GSEA - MSigDB database--------------
HALLMARKgsea <- GSEA(gene_list,
                     minGSSize = 2,
                     maxGSSize = 500,
                     pvalueCutoff = 0.05,
                     pAdjustMethod = "BH",
                     TERM2GENE = hallmark_sets,
                     verbose = TRUE,
                     seed = FALSE,
                     by = "fgsea")
HALLMARKgsea

CANONPATHgsea <- GSEA(gene_list,
                     minGSSize = 2,
                     maxGSSize = 500,
                     pvalueCutoff = 0.05,
                     pAdjustMethod = "BH",
                     TERM2GENE = canonpath_sets,
                     verbose = TRUE,
                     seed = FALSE,
                     by = "fgsea")
CANONPATHgsea

REGULATORYgsea <- GSEA(gene_list,
                     minGSSize = 2,
                     maxGSSize = 500,
                     pvalueCutoff = 0.05,
                     pAdjustMethod = "BH",
                     TERM2GENE = regulatory_sets,
                     verbose = TRUE,
                     seed = FALSE,
                     by = "fgsea")
REGULATORYgsea

##Barplot
df <- fortify(HALLMARKgsea, showCategory=15) %>%
  dplyr::arrange(NES)

ggplot(df, aes(x = Count, y = forcats::fct_inorder(Description), fill = NES)) +
  geom_col() + 
  scale_y_discrete()+
  scale_fill_gradient2(low = "blue", mid = "white",  high = "red",  midpoint = 0) +
  labs(x = "Number of Genes",
       y = '',
       title = paste0(samples[sample_count], ' - Hallmark GSEA Resp vs N-Resp'))

ggsave(paste0('output/DEG/MSigDB/', samples[sample_count], '_H_gsea.pdf'), 
       width = 5.77,
       height = 5.2,
       units = "in",
       dpi = 300)



#6. IPA results --------

IPA_results <- read.xlsx(file = 'output/IPA_FilipaMoura/Functions_prod_vs_non_prod_18h_filtered_p_value_and_z_score_with_main_group.xlsx', 
                         sheetName = '18h_pos_prod_p')

IPA_results <- read.xlsx(file = 'output/IPA_FilipaMoura/Functions_prod_vs_non_prod_18h_filtered_p_value_and_z_score_with_main_group.xlsx', 
                         sheetName = '18h_pos_nonprod_p')


IPA_results %>%
  mutate(Diseases_and_Bio_Functions = fct_reorder(Diseases_and_Bio_Functions, Zscore)) %>%
  ggplot(aes(x = .data[['Zscore']], 
             y = .data[["Diseases_and_Bio_Functions"]], 
             fill = .data[["pvalue"]])) +
  geom_col() + 
  scale_y_discrete() +
  set_enrichplot_color(type = "fill", name = "pvalue") + #to order legend values from min to max
  labs(x = "Z-score",
       y = NULL,
       fill = 'p value',
       title = '18h DMSOpos - enriched in PRODUCERS (IPA)') +
  theme(axis.text.y = element_text(size = 9),
        axis.text.x = element_text(size = 10),
        axis.title.x = element_text(size = 10),
        legend.text = element_text(size = 10),
        legend.title = element_text(size = 10)) +
  viridis::scale_fill_viridis()



