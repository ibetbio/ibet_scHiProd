#Title: Cell cycle effect
#Author: Sofia Batalha, 2025

#Description: calculations and visualizations to assess the effect of cell cycle 
#on rAAV productivity.


### REQUIRED LIBRARIES ###
library(BiocManager)
library(tidyverse)
library(xlsx)
library(patchwork)
library(cowplot)
library(RColorBrewer)
library(viridis)
library(Seurat)
library(stats)



#0. SAMPLES & DIRECTORIES-----
samples <- c('t12H_inf_pos', 't18H_inf_neg', 't18H_inf_pos')

dir_processed <- "data/processed_2/"


#1. Load datasets into a list-------------
object_list <- list()

for (i in 1:length(samples)) {
  object_list[[i]] <- readRDS(file = paste0(dir_processed, samples[[i]], '.rds'))
}


#1. Cell counts per cell cycle phase and producer status------------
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



##1.1. Chi-sq test of independence -------------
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

p_18hpos <- VlnPlot(t18H_AAV, 
                    features = 'AAV2gs01',
                    group.by = "Phase",
                    y.max = 4.5,
                    cols = c('#55A0FB', '#05BE78', '#C0C000')) + 
  geom_boxplot(width=0.2, fill="white") +
  labs(title = 'AAV expression (t18H_inf_pos)')
p_18hpos


##Statistics
results_wilcox <- list()

expressiondata <- data.frame(cellID = rownames(p_12hpos$data),
                                       AAV2gs01 = p_12hpos$data$AAV2gs01,
                                       ident = p_12hpos$data$ident) %>%
  pivot_wider(names_from = ident, values_from = AAV2gs01)
results_wilcox[[1]] <- wilcox.test(expressiondata$G1, expressiondata$G2M, alternative = "two.sided")
results_wilcox[[2]] <- wilcox.test(expressiondata$G1, expressiondata$S, alternative = "two.sided")
results_wilcox[[3]] <- wilcox.test(expressiondata$S, expressiondata$G2M, alternative = "two.sided")



expressiondata <- data.frame(cellID = rownames(p_18hneg$data),
                             AAV2gs01 = p_18hneg$data$AAV2gs01,
                             ident = p_18hneg$data$ident) %>%
  pivot_wider(names_from = ident, values_from = AAV2gs01)
results_wilcox[[1]] <- wilcox.test(expressiondata$G1, expressiondata$G2M, alternative = "two.sided")
results_wilcox[[2]] <- wilcox.test(expressiondata$G1, expressiondata$S, alternative = "two.sided")
results_wilcox[[3]] <- wilcox.test(expressiondata$S, expressiondata$G2M, alternative = "two.sided")



expressiondata <- data.frame(cellID = rownames(p_18hpos$data),
                             AAV2gs01 = p_18hpos$data$AAV2gs01,
                             ident = p_18hpos$data$ident) %>%
  pivot_wider(names_from = ident, values_from = AAV2gs01)
results_wilcox[[1]] <- wilcox.test(expressiondata$G1, expressiondata$G2M, alternative = "two.sided")
results_wilcox[[2]] <- wilcox.test(expressiondata$G1, expressiondata$S, alternative = "two.sided")
results_wilcox[[3]] <- wilcox.test(expressiondata$S, expressiondata$G2M, alternative = "two.sided")


median(na.omit(expressiondata$G2M)) #18hpos: 1.12
median(na.omit(expressiondata$S)) #18hpos: 1.32
median(na.omit(expressiondata$G1)) #18hpos: 1.35


