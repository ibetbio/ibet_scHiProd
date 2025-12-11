#Title: Grouping datasets together
#Author: Sofia Batalha, 2024

#Description: 


### REQUIRED LIBRARIES ###
library(tidyverse)
library(xlsx)
library(patchwork)
library(cowplot)
library(RColorBrewer)
library(viridis)
library(Seurat)
library(stats)




#0. SAMPLES & DIRECTORIES-----
samples <- c('t0H', 't12H_inf_neg', 't12H_inf_pos', 't12H_notinf_neg', 
             't12H_notinf_pos', 't18H_inf_neg', 't18H_inf_pos')

dir_processed <- "data/processed_2/"



#1. Load datasets into a list --------
object_list <- list()

for (i in 1:length(samples)) {
  object_list[[i]] <- readRDS(file = paste0(dir_processed, samples[[i]], '.rds'))
}


#2. Merge objects---------
hiprod_full <- merge(object_list[[1]], 
                     y = c(object_list[[2]], object_list[[3]], object_list[[4]], object_list[[5]], object_list[[6]], object_list[[7]]), 
                     add.cell.ids = c("t0", "t12IN", "t12IP", 't12nIN', 't12nIP', 't18IN', 't18IP'), 
                     project = "HiProd")

rm(object_list)


#3. Normalize & Run PCA on merged object----------
hiprod_full <- hiprod_full %>% 
  NormalizeData(normalization.method = "LogNormalize", scale.factor = 10000, verbose = TRUE) %>%
  FindVariableFeatures(selection.method = "vst", nfeatures = 2000, verbose = TRUE) %>%
  ScaleData(do.scale = TRUE, do.center = TRUE, verbose = TRUE) %>%
  RunPCA(verbose = FALSE) 

hiprod_full <- hiprod_full %>%
  JackStraw(reduction = "pca", assay = 'RNA', dims = 30, verbose = TRUE) %>%
  ScoreJackStraw(dims = 1:30, do.plot = FALSE)

ElbowPlot(hiprod_full, ndims = 40, reduction = "pca")
JackStrawPlot(hiprod_full, dims = 1:25)


##Save
saveRDS(hiprod_full, file = paste0(dir_processed, 'hiprod_full.rds'))


#4. Visualizations: %UMI from AdV, AAV, host ---------------
p1 <- VlnPlot(hiprod_full, 
              features = c("percent.AdV"),
              group.by = "orig.ident",
              pt.size = 0.3,
              alpha = 0.1,
              cols = c('gray35', '#E6A8B5', '#F4D35E', '#A7C5EB', '#8BAF9F', '#7B3B8B', '#B78B56'),
              ncol = 1) +
  geom_boxplot(width=0.15, fill="white") +
  NoLegend() +
  labs(title = 'AdV UMI per cell (%)')
p1
ggsave('output/QC/all_Vln_percentAdV.png')


p2 <- VlnPlot(hiprod_full, 
              features = c("percent.AAV"),
              group.by = "orig.ident",
              pt.size = 0.3,
              alpha = 0.1,
              cols = c('gray35', '#E6A8B5', '#F4D35E', '#A7C5EB', '#8BAF9F', '#7B3B8B', '#B78B56'),
              ncol = 1) +
  geom_boxplot(width=0.15, fill="white") +
  NoLegend() +
  labs(title = 'AAV cassette UMI per cell (%)')
p2
ggsave('output/QC/all_Vln_percentAAV.png')


p3 <- VlnPlot(hiprod_full, 
              features = c("percent.host"),
              group.by = "orig.ident",
              pt.size = 0.3,
              alpha = 0.1,
              cols = c('gray35', '#E6A8B5', '#F4D35E', '#A7C5EB', '#8BAF9F', '#7B3B8B', '#B78B56'),
              ncol = 1) +
  geom_boxplot(width=0.15, fill="white") +
  NoLegend() +
  labs(title = 'Host UMI per cell (%)')
p3
ggsave('output/QC/all_Vln_percenthost.png')


##Statistics -----
features_test <- c("percent.AdV", "percent.AAV", "percent.host")
test_data <- FetchData(hiprod_full,
                       vars = c(features_test, 'orig.ident'),
                       layer = 'data',
                       clean = FALSE)
samples_test <- c('t12H_inf_neg', 't12H_inf_pos', 't18H_inf_neg', 't18H_inf_pos')
test_data <- test_data[test_data$orig.ident %in% samples_test, ]

test_data$orig.ident <- as.factor(test_data$orig.ident)
CTMs <- test_data %>% ##check this
  group_by(orig.ident) %>%
  summarise(across(1:(ncol(test_data)-1), list(median = median, mean = mean)))

CTMs <- as.data.frame(CTMs)
write.xlsx(CTMs, 
           file = 'output/QC/CentralTendency_percenttranscripts_20250725.xlsx', 
           sheetName = 'allcells', append = FALSE)


test_data_AdV <- data.frame(cellID = rownames(test_data),
                            percentAdV = test_data$percent.AdV,
                            ident = test_data$orig.ident) %>%
  pivot_wider(names_from = ident, values_from = percentAdV)

test_data_AAV <- data.frame(cellID = rownames(test_data),
                            percentAAV = test_data$percent.AAV,
                            ident = test_data$orig.ident) %>%
  pivot_wider(names_from = ident, values_from = percentAAV)

test_data_host <- data.frame(cellID = rownames(test_data),
                             percenthost = test_data$percent.host,
                             ident = test_data$orig.ident) %>%
  pivot_wider(names_from = ident, values_from = percenthost)


columns <- c("t12h_negvspos","t18h_negvspos","neg_12vs18h","pos_12vs18h") 
wilcox_stats <- data.frame(matrix(nrow = 3, ncol = length(columns))) 
colnames(wilcox_stats) <- columns
rownames(wilcox_stats) <- c('percentAdV', 'percentAAV', 'percenthost')


results_wilcox <- list()
results_wilcox[[1]] <- wilcox.test(test_data_AdV$t12H_inf_neg, test_data_AdV$t12H_inf_pos, alternative = "two.sided")
results_wilcox[[2]] <- wilcox.test(test_data_AdV$t18H_inf_neg, test_data_AdV$t18H_inf_pos, alternative = "two.sided")
results_wilcox[[3]] <- wilcox.test(test_data_AdV$t12H_inf_neg, test_data_AdV$t18H_inf_neg, alternative = "two.sided")
results_wilcox[[4]] <- wilcox.test(test_data_AdV$t12H_inf_pos, test_data_AdV$t18H_inf_pos, alternative = "two.sided")

wilcox_stats[1,1] <- results_wilcox[[1]]$p.value
wilcox_stats[1,2] <- results_wilcox[[2]]$p.value
wilcox_stats[1,3] <- results_wilcox[[3]]$p.value
wilcox_stats[1,4] <- results_wilcox[[4]]$p.value

results_wilcox[[5]] <- wilcox.test(test_data_AAV$t12H_inf_neg, test_data_AAV$t12H_inf_pos, alternative = "two.sided")
results_wilcox[[6]] <- wilcox.test(test_data_AAV$t18H_inf_neg, test_data_AAV$t18H_inf_pos, alternative = "two.sided")
results_wilcox[[7]] <- wilcox.test(test_data_AAV$t12H_inf_neg, test_data_AAV$t18H_inf_neg, alternative = "two.sided")
results_wilcox[[8]] <- wilcox.test(test_data_AAV$t12H_inf_pos, test_data_AAV$t18H_inf_pos, alternative = "two.sided")

wilcox_stats[2,1] <- results_wilcox[[5]]$p.value
wilcox_stats[2,2] <- results_wilcox[[6]]$p.value
wilcox_stats[2,3] <- results_wilcox[[7]]$p.value
wilcox_stats[2,4] <- results_wilcox[[8]]$p.value

results_wilcox[[9]] <- wilcox.test(test_data_host$t12H_inf_neg, test_data_host$t12H_inf_pos, alternative = "two.sided")
results_wilcox[[10]] <- wilcox.test(test_data_host$t18H_inf_neg, test_data_host$t18H_inf_pos, alternative = "two.sided")
results_wilcox[[11]] <- wilcox.test(test_data_host$t12H_inf_neg, test_data_host$t18H_inf_neg, alternative = "two.sided")
results_wilcox[[12]] <- wilcox.test(test_data_host$t12H_inf_pos, test_data_host$t18H_inf_pos, alternative = "two.sided")

wilcox_stats[3,1] <- results_wilcox[[9]]$p.value
wilcox_stats[3,2] <- results_wilcox[[10]]$p.value
wilcox_stats[3,3] <- results_wilcox[[11]]$p.value
wilcox_stats[3,4] <- results_wilcox[[12]]$p.value

write.xlsx(wilcox_stats, 
           file = 'output/QC/CentralTendency_percenttranscripts_20250725.xlsx', 
           sheetName = 'allcells_stats', append = TRUE)



##4.1. Only producer cells-------
prodsamples <- c('t12H_inf_neg', 't12H_inf_pos', 't18H_inf_neg', 't18H_inf_pos')
hiprod_AAV <- subset(hiprod_full, subset=(AAV2gs01>0.049) & (orig.ident %in% prodsamples))

p1 <- VlnPlot(hiprod_AAV, 
              features = c("percent.AdV"),
              group.by = "orig.ident",
              pt.size = 0.3,
              alpha = 0.3,
              cols = c('#E6A8B5', '#F4D35E', '#7B3B8B', '#B78B56'),
              ncol = 1) +
  geom_boxplot(width=0.15, fill="white") +
  NoLegend() +
  labs(title = 'AdV UMI per cell (%)')
p1
ggsave('output/QC/allProd_Vln_percentAdV.png')


p2 <- VlnPlot(hiprod_AAV, 
              features = c("percent.AAV"),
              group.by = "orig.ident",
              pt.size = 0.3,
              alpha = 0.3,
              cols = c('#E6A8B5', '#F4D35E', '#7B3B8B', '#B78B56'),
              ncol = 1) +
  geom_boxplot(width=0.15, fill="white") +
  NoLegend() +
  labs(title = 'AAV cassette UMI per cell (%)')
p2
ggsave('output/QC/allProd_Vln_percentAAV.png')


p3 <- VlnPlot(hiprod_AAV, 
              features = c("percent.host"),
              group.by = "orig.ident",
              pt.size = 0.3,
              alpha = 0.3,
              cols = c('#E6A8B5', '#F4D35E', '#7B3B8B', '#B78B56'),
              ncol = 1) +
  geom_boxplot(width=0.15, fill="white") +
  NoLegend() +
  labs(title = 'Host UMI per cell (%)')
p3
ggsave('output/QC/allProd_Vln_percenthost.png')


##Statistics -------
features_test <- c("percent.AdV", "percent.AAV", "percent.host")
test_data <- FetchData(hiprod_AAV,
                       vars = c(features_test, 'orig.ident'),
                       layer = 'data',
                       clean = FALSE)
samples_test <- c('t12H_inf_neg', 't12H_inf_pos', 't18H_inf_neg', 't18H_inf_pos')
test_data <- test_data[test_data$orig.ident %in% samples_test, ]

test_data$orig.ident <- as.factor(test_data$orig.ident)

CTMs <- test_data %>% 
  group_by(orig.ident) %>%
  summarise(across(1:(ncol(test_data) - 1), list(median = median, mean = mean)))

CTMs <- as.data.frame(CTMs)
write.xlsx(CTMs, 
           file = 'output/QC/CentralTendency_percenttranscripts_20250725.xlsx', 
           sheetName = 'producers', append = TRUE)


test_data_AdV <- data.frame(cellID = rownames(test_data),
                            percentAdV = test_data$percent.AdV,
                            ident = test_data$orig.ident) %>%
  pivot_wider(names_from = ident, values_from = percentAdV)

test_data_AAV <- data.frame(cellID = rownames(test_data),
                            percentAAV = test_data$percent.AAV,
                            ident = test_data$orig.ident) %>%
  pivot_wider(names_from = ident, values_from = percentAAV)

test_data_host <- data.frame(cellID = rownames(test_data),
                             percenthost = test_data$percent.host,
                             ident = test_data$orig.ident) %>%
  pivot_wider(names_from = ident, values_from = percenthost)


columns <- c("t12h_negvspos","t18h_negvspos","neg_12vs18h","pos_12vs18h") 
wilcox_stats <- data.frame(matrix(nrow = 3, ncol = length(columns))) 
colnames(wilcox_stats) <- columns
rownames(wilcox_stats) <- c('percentAdV', 'percentAAV', 'percenthost')


results_wilcox <- list()
results_wilcox[[1]] <- wilcox.test(test_data_AdV$t12H_inf_neg, test_data_AdV$t12H_inf_pos, alternative = "two.sided")
results_wilcox[[2]] <- wilcox.test(test_data_AdV$t18H_inf_neg, test_data_AdV$t18H_inf_pos, alternative = "two.sided")
results_wilcox[[3]] <- wilcox.test(test_data_AdV$t12H_inf_neg, test_data_AdV$t18H_inf_neg, alternative = "two.sided")
results_wilcox[[4]] <- wilcox.test(test_data_AdV$t12H_inf_pos, test_data_AdV$t18H_inf_pos, alternative = "two.sided")

wilcox_stats[1,1] <- results_wilcox[[1]]$p.value
wilcox_stats[1,2] <- results_wilcox[[2]]$p.value
wilcox_stats[1,3] <- results_wilcox[[3]]$p.value
wilcox_stats[1,4] <- results_wilcox[[4]]$p.value

results_wilcox[[5]] <- wilcox.test(test_data_AAV$t12H_inf_neg, test_data_AAV$t12H_inf_pos, alternative = "two.sided")
results_wilcox[[6]] <- wilcox.test(test_data_AAV$t18H_inf_neg, test_data_AAV$t18H_inf_pos, alternative = "two.sided")
results_wilcox[[7]] <- wilcox.test(test_data_AAV$t12H_inf_neg, test_data_AAV$t18H_inf_neg, alternative = "two.sided")
results_wilcox[[8]] <- wilcox.test(test_data_AAV$t12H_inf_pos, test_data_AAV$t18H_inf_pos, alternative = "two.sided")

wilcox_stats[2,1] <- results_wilcox[[5]]$p.value
wilcox_stats[2,2] <- results_wilcox[[6]]$p.value
wilcox_stats[2,3] <- results_wilcox[[7]]$p.value
wilcox_stats[2,4] <- results_wilcox[[8]]$p.value

results_wilcox[[9]] <- wilcox.test(test_data_host$t12H_inf_neg, test_data_host$t12H_inf_pos, alternative = "two.sided")
results_wilcox[[10]] <- wilcox.test(test_data_host$t18H_inf_neg, test_data_host$t18H_inf_pos, alternative = "two.sided")
results_wilcox[[11]] <- wilcox.test(test_data_host$t12H_inf_neg, test_data_host$t18H_inf_neg, alternative = "two.sided")
results_wilcox[[12]] <- wilcox.test(test_data_host$t12H_inf_pos, test_data_host$t18H_inf_pos, alternative = "two.sided")

wilcox_stats[3,1] <- results_wilcox[[9]]$p.value
wilcox_stats[3,2] <- results_wilcox[[10]]$p.value
wilcox_stats[3,3] <- results_wilcox[[11]]$p.value
wilcox_stats[3,4] <- results_wilcox[[12]]$p.value

write.xlsx(wilcox_stats, 
           file = 'output/QC/CentralTendency_percenttranscripts_20250725.xlsx', 
           sheetName = 'producers_stats', append = TRUE)


