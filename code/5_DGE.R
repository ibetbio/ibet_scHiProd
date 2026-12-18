#Title: Differential gene expression (DGE) analysis
#Author: Sofia Batalha, 2025

#Description: differential gene expression analysis between producer and 
#non-producer cells and downstream analysis, including gene set intersections
#and pathway enrichment analysis, and respective visualizations.


### REQUIRED LIBRARIES ###
library(BiocManager)
library(tidyverse)
library(xlsx)
library(patchwork)
library(cowplot)
library(RColorBrewer)
library(viridis)
library(Seurat)
library(EnhancedVolcano)
library(clusterProfiler)
library(org.Hs.eg.db)
library(enrichplot)
library(msigdbr)


#0. SAMPLES & DIRECTORIES-----
samples <- c('t12H_inf_pos', 't18H_inf_neg', 't18H_inf_pos')

dir_processed <- "data/processed_2/"



#1. Load datasets into a list-------------
object_list <- list()

for (i in 1:length(samples)) {
  object_list[[i]] <- readRDS(file = paste0(dir_processed, samples[[i]], '.rds'))
}

for (i in 1:length(object_list)){
  Idents(object_list[[i]]) <- 'AAV'
}


#2. DGE between Producers and Non-producers ---------
subtitles <- c('12hpi, DMSO-pos', '18hpi, DMSO-neg', '18hpi, DMSO-pos')
saves <- c("output/DEG/t12h_inf_pos/t12h_inf_pos-DEG_producers-vs-non_20241106.xlsx",
           "output/DEG/t18h_inf_neg/t18h_inf_neg-DEG_producers-vs-non_20241010.xlsx",
           "output/DEG/t18h_inf_pos/t18h_inf_pos-DEG_producers-vs-non_20241011.xlsx")


#12hpi, DMSO-pos
DE_AAV <-  FindMarkers(object_list[[1]], 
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
                subtitle = subtitles[1],
                pCutoff = 0.001,
                FCcutoff = 0.585,
                legendPosition = "top",
                labSize = 4,
                pointSize = 1)

write.xlsx(DE_AAV, file = saves[1], 
           sheetName = 'DEG_wrs_full', append = FALSE) #wrs = wilcoxon rank sum

DE_AAV <- read.xlsx(file = saves[1], sheetName = 'DEG_wrs_full')
row.names(DE_AAV) <- DE_AAV[,1]
DE_AAV <- DE_AAV[,2:6]

DE_AAV_up <- DE_AAV[(DE_AAV$p_val_adj < 0.05) & (DE_AAV$avg_log2FC > 0.585), ]
DE_AAV_down <- DE_AAV[(DE_AAV$p_val_adj < 0.05) & (DE_AAV$avg_log2FC < -0.585), ]

write.xlsx(DE_AAV_up, file = saves[1], sheetName = 'DEG_wrs_up', append = T)
write.xlsx(DE_AAV_down, file = saves[1], sheetName = 'DEG_wrs_down', append = T)


#18hpi, DMSO-neg
DE_AAV <-  FindMarkers(object_list[[2]], 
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
                subtitle = subtitles[2],
                pCutoff = 0.001,
                FCcutoff = 0.585,
                legendPosition = "top",
                labSize = 4,
                pointSize = 1)

write.xlsx(DE_AAV, file = saves[2], 
           sheetName = 'DEG_wrs_full', append = FALSE) #wrs = wilcoxon rank sum

DE_AAV <- read.xlsx(file = saves[2], sheetName = 'DEG_wrs_full')
row.names(DE_AAV) <- DE_AAV[,1]
DE_AAV <- DE_AAV[,2:6]

DE_AAV_up <- DE_AAV[(DE_AAV$p_val_adj < 0.05) & (DE_AAV$avg_log2FC > 0.585), ]
DE_AAV_down <- DE_AAV[(DE_AAV$p_val_adj < 0.05) & (DE_AAV$avg_log2FC < -0.585), ]

write.xlsx(DE_AAV_up, file = saves[2], sheetName = 'DEG_wrs_up', append = T)
write.xlsx(DE_AAV_down, file = saves[2], sheetName = 'DEG_wrs_down', append = T)


#18hpi, DMSO-pos
DE_AAV <-  FindMarkers(object_list[[3]], 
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
                subtitle = subtitles[3],
                pCutoff = 0.001,
                FCcutoff = 0.585,
                legendPosition = "top",
                labSize = 4,
                pointSize = 1)

write.xlsx(DE_AAV, file = saves[3], 
           sheetName = 'DEG_wrs_full', append = FALSE) #wrs = wilcoxon rank sum

DE_AAV <- read.xlsx(file = saves[3], sheetName = 'DEG_wrs_full')
row.names(DE_AAV) <- DE_AAV[,1]
DE_AAV <- DE_AAV[,2:6]

DE_AAV_up <- DE_AAV[(DE_AAV$p_val_adj < 0.05) & (DE_AAV$avg_log2FC > 0.585), ]
DE_AAV_down <- DE_AAV[(DE_AAV$p_val_adj < 0.05) & (DE_AAV$avg_log2FC < -0.585), ]

write.xlsx(DE_AAV_up, file = saves[3], sheetName = 'DEG_wrs_up', append = T)
write.xlsx(DE_AAV_down, file = saves[3], sheetName = 'DEG_wrs_down', append = T)



#3. Compare gene lists between conditions-----------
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



#4. Gene set functional annotation ------------
##4.1. Setup gene list---------
saves <- c("output/DEG/t12h_inf_pos/t12h_inf_pos-DEG_producers-vs-non_20241106.xlsx",
           "output/DEG/t18h_inf_neg/t18h_inf_neg-DEG_producers-vs-non_20241010.xlsx",
           "output/DEG/t18h_inf_pos/t18h_inf_pos-DEG_producers-vs-non_20241011.xlsx")
sample_count <- 3

DEG_results <- read.xlsx(file = saves[sample_count], sheetName = 'DEG_wrs_full')
colnames(DEG_results)[1] <- 'gene'

#4.1.1. Gene names (for over-representation analysis)
gene_names_up <- DEG_results$gene[(DEG_results$avg_log2FC > 0.58) & (DEG_results$p_val_adj < 0.05)]
gene_names_down <- DEG_results$gene[(DEG_results$avg_log2FC < -0.58) & (DEG_results$p_val_adj < 0.05)]

gene_names_up

#4.1.2. Gene expression data (for GSEA)
DEG_results_filt <- DEG_results[DEG_results$p_val_adj < 0.05, ]

gene_list <- DEG_results_filt$avg_log2FC
names(gene_list) <- DEG_results_filt$gene
gene_list <- sort(gene_list, decreasing = T)

head(gene_list, 5)
gene_names_up


##4.2. GO over-representation analysis--------------
#keytypes(org.Hs.eg.db) #view keytypes accepted

GOenrichment <- enrichGO(gene = gene_names_up, #gene_names_up or gene_names_down
                         OrgDb = org.Hs.eg.db,
                         keyType = "SYMBOL",
                         ont = "BP", #MF, BP or CC 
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


##Visualization
barplot(GOenrichment_simp, #GOenrichment or GOenrichment_simp
        x = 'Count',
        color = "qvalue",
        showCategory=40, #Up to 40
        order = F,
        label_format=60) +
  labs(x = "Number of genes",
       fill = 'q-value',
       title = paste0(samples[sample_count], ' - enriched in NON-PRODUCERS (GO - CC)')) +  #match with population and ontology
  theme(axis.text.y = element_text(size = 9),
        axis.text.x = element_text(size = 10),
        axis.title.x = element_text(size = 10),
        legend.text = element_text(size = 10),
        legend.title = element_text(size = 10)) +
  viridis::scale_fill_viridis()

ggsave(paste0('output/DEG/GeneOntology/', samples[sample_count], '_MF_enrichNPROD.pdf'), #match with population and ontology
       width = 8.08,
       height = 5.2,
       units = "in",
       dpi = 300)

write.xlsx(GOenrichment_simp@result, 
           file = "output/DEG/GeneOntology/t18h_inf_pos_20251016.xlsx",
           sheetName = 'NonProd_MF', #match with population and ontology
           append = FALSE)

write.xlsx(GOenrichment_simp@result, 
           file = "output/DEG/GeneOntology/t18h_inf_pos_20251016.xlsx",
           sheetName = 'Prod_BP', #match with population and ontology
           append = TRUE)


##4.3. GSEA - Gene Ontology database ---------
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


##Visualization in barplot
df <- fortify(GOgsea, showCategory=25) %>% #Up to 40
  dplyr::arrange(NES)

ggplot(df, aes(x = Count, y = forcats::fct_inorder(Description), fill = NES)) +
  geom_col() + 
  scale_y_discrete()+
  scale_fill_gradient2(low = "blue", mid = "white",  high = "red",  midpoint = 0) +
  labs(x = "Number of Genes",
       y = '',
       title = paste0(samples[sample_count], ' - GO GSEA Prod vs N-Prod (BP)')) #Match with ontology

ggsave(paste0('output/DEG/GeneOntology/', samples[sample_count], '_BP_gsea-bar.pdf'), #Match with ontology
       # width = 5.77,
       # height = 5.2,
       # units = "in",
       dpi = 300)

write.xlsx(GOgsea@result, 
           file = "output/DEG/GeneOntology/t18h_inf_pos_20251016.xlsx",
           sheetName = 'GSEA_CC', #Match with ontology
           append = TRUE)


##4.4. MSigDB over-representation analysis ------------
#4.4.1. Obtain gene sets
hallmark_sets <- msigdbr(species = "Homo sapiens", collection = "H") %>%
  dplyr::select(gs_name, gene_symbol)

canonpath_sets <- msigdbr(species = "Homo sapiens", collection = "C2", subcollection = "CP") %>%
  dplyr::select(gs_name, gene_symbol)

regulatory_sets <- msigdbr(species = "Homo sapiens", collection = "C3") %>%
  dplyr::select(gs_name, gene_symbol)

##Analysis & visualization
HALLMARKenrichment <- enricher(gene_names_down, #gene_names_up or gene_names_down
                               pvalueCutoff = 0.05,
                               pAdjustMethod = "BH",
                               minGSSize = 5,
                               maxGSSize = 500,
                               qvalueCutoff = 0.05,
                               TERM2GENE = hallmark_sets)
HALLMARKenrichment

CANONPATHenrichment <- enricher(gene_names_down, #gene_names_up or gene_names_down
                                pvalueCutoff = 0.05,
                                pAdjustMethod = "BH",
                                minGSSize = 5,
                                maxGSSize = 500,
                                qvalueCutoff = 0.05,
                                TERM2GENE = canonpath_sets)
CANONPATHenrichment

REGULATORYenrichment <- enricher(gene_names_up, #gene_names_up or gene_names_down
                                 pvalueCutoff = 0.05,
                                 pAdjustMethod = "BH",
                                 minGSSize = 5,
                                 maxGSSize = 500,
                                 qvalueCutoff = 0.05,
                                 TERM2GENE = regulatory_sets)
REGULATORYenrichment


##Visualization
barplot(REGULATORYenrichment, #Hallmark, Canonpath or Regulatory
        x = 'Count',
        color = "qvalue",
        showCategory=35, #Up to 40
        order = F,
        label_format=500) +
  labs(x = "Number of genes",
       fill = 'q-value',
       title = paste0(samples[sample_count], ' - enriched in NON-PRODUCERS (C3)')) + #match with population and ontology
  theme(axis.text.y = element_text(size = 8),
        axis.text.x = element_text(size = 10),
        axis.title.x = element_text(size = 10),
        legend.text = element_text(size = 10),
        legend.title = element_text(size = 10)) +
  viridis::scale_fill_viridis()

ggsave(paste0('output/DEG/MSigDB/', samples[sample_count], '_C3_enrichNPROD.pdf'),  #match with population and ontology
       width = 8.08,
       height = 5.2,
       units = "in",
       dpi = 300)


##4.5. GSEA - MSigDB database--------------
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

##Visualization with barplot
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


#5. Visualization of IPA results ---------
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



