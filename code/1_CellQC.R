#Title: Cell quality control and metadata
#Stage: initial Seurat object, before count normalization
#Author: Sofia Batalha, 2024

#Description: This script describes the calculation of cell- and sample-level
#metadata, the identification and removal of low quality cells/barcodes. 


### REQUIRED LIBRARIES ###
library(tidyverse)
library(xlsx)
library(patchwork)
library(RColorBrewer)
library(viridis)
library(Seurat)
library(scales)


#0. SAMPLES & DIRECTORIES-----
samples <- c('t0H', 't12H_inf_neg', 't12H_inf_pos', 't12H_notinf_neg', 
             't12H_notinf_pos', 't18H_inf_neg', 't18H_inf_pos')


dir_rawmatrices <- "data/raw/countmatrices_filtered/"
dir_rawobject <- "data/raw/obj_cellcalling_filtered/"
dir_processed <- "data/processed_2/"
dir_metadata <- 'data/metadata/'



#1. Create count matrix + Create Seurat object + Save Seurat object ----------
#From filtered barcode matrices
for (i in 1:length(samples)) {
  matrix.init <- Read10X(data.dir = paste0(dir_rawmatrices, samples[[i]]))
  object.init <- CreateSeuratObject(counts=matrix.init, project=samples[[i]], min.cells=3, 
                                    min.features = 200)
  saveRDS(object.init, file=paste0(dir_rawobject, samples[[i]], '.rds'))
  if (i==length(samples)) {
    rm(list = c('matrix.init', 'object.init'))
  } 
  gc()
}

#Load datasets into a list
object_list <- list()

for (i in 1:length(samples)) {
  object_list[[i]] <- readRDS(file = paste0(dir_rawobject, samples[[i]], '.rds'))
}


#2. Convert the RNA assay (currently a v5 assay) to a v3 assay, set it as default----------
for (i in 1:length(samples)) {
  object_list[[i]][["RNA"]] <- as(object = object_list[[i]][["RNA"]], Class = "Assay")
}


#3. Calculate cell-level metadata columns: %mtRNA, %rRNA, log10genes per UMI----------
#Save to folder of processed datasets
for (i in 1:length(object_list)) {
  object_list[[i]][["percent.mt"]] <- PercentageFeatureSet(object_list[[i]], pattern="^MT-")
  object_list[[i]][["percent.ribo"]] <- PercentageFeatureSet(object_list[[i]], pattern="^RP[SL]")
  object_list[[i]][["log10genesperUMI"]] <- log10(object_list[[i]]$nFeature_RNA) / log10(object_list[[i]]$nCount_RNA)
  saveRDS(object_list[[i]], file=paste0(dir_rawobject, samples[[i]], '.rds'))
  gc()
}
  
#4. Calculate dataset-level metadata-----------
#Save it to a data.frame that can be easily exported as xls
metacolumns <- c('SampleID', 'mtGenes.avg', 'mtGenes.sd', 'mtGenes.Q0', 'mtGenes.Q25',
                 'mtGenes.Q50', 'mtGenes.Q75', 'mtGenes.Q100', 'riboGenes.avg', 
                 'riboGenes.sd', 'riboGenes.Q0', 'riboGenes.Q25', 'riboGenes.Q50',
                 'riboGenes.Q75', 'riboGenes.Q100', 'UMI.avg', 'UMI.sd', 'UMI.Q0',
                 'UMI.Q25', 'UMI.Q50', 'UMI.Q75', 'UMI.Q100', 'Genes.avg', 
                 'Genes.sd', 'Genes.Q0', 'Genes.Q25', 'Genes.Q50', 'Genes.Q75',
                 'Genes.Q100')
HiProdmetadata <- data.frame(matrix(ncol = length(metacolumns), nrow = length(samples)))
colnames(HiProdmetadata) <- metacolumns
HiProdmetadata[['SampleID']] <- samples

##This for cycle should be turned into a function!
for (i in 1:length(object_list)) {
  HiProdmetadata[i, 'mtGenes.avg'] <- sum(object_list[[i]]$percent.mt)/ncol(object_list[[i]])
  HiProdmetadata[i, 'mtGenes.sd'] <- sd(object_list[[i]]$percent.mt, na.rm = FALSE)
  dist.mtdna <- quantile(object_list[[i]]$percent.mt)
  HiProdmetadata[i, 'mtGenes.Q0'] <- dist.mtdna[[1]]
  HiProdmetadata[i, 'mtGenes.Q25'] <- dist.mtdna[[2]]
  HiProdmetadata[i, 'mtGenes.Q50'] <- dist.mtdna[[3]]
  HiProdmetadata[i, 'mtGenes.Q75'] <- dist.mtdna[[4]]
  HiProdmetadata[i, 'mtGenes.Q100'] <- dist.mtdna[[5]]

  HiProdmetadata[i, 'riboGenes.avg'] <- sum(object_list[[i]]$percent.ribo)/ncol(object_list[[i]])
  HiProdmetadata[i, 'riboGenes.sd'] <- sd(object_list[[i]]$percent.ribo, na.rm = FALSE)
  dist.ribo <- quantile(object_list[[i]]$percent.ribo)
  HiProdmetadata[i, 'riboGenes.Q0'] <- dist.ribo[[1]]
  HiProdmetadata[i, 'riboGenes.Q25'] <- dist.ribo[[2]]
  HiProdmetadata[i, 'riboGenes.Q50'] <- dist.ribo[[3]]
  HiProdmetadata[i, 'riboGenes.Q75'] <- dist.ribo[[4]]
  HiProdmetadata[i, 'riboGenes.Q100'] <- dist.ribo[[5]]

  HiProdmetadata[i, 'UMI.avg'] <- sum(object_list[[i]]$nCount_RNA)/ncol(object_list[[i]])
  HiProdmetadata[i, 'UMI.sd'] <- sd(object_list[[i]]$nCount_RNA, na.rm = FALSE)
  dist.UMI <- quantile(object_list[[i]]$nCount_RNA)
  HiProdmetadata[i, 'UMI.Q0'] <- dist.UMI[[1]]
  HiProdmetadata[i, 'UMI.Q25'] <- dist.UMI[[2]]
  HiProdmetadata[i, 'UMI.Q50'] <- dist.UMI[[3]]
  HiProdmetadata[i, 'UMI.Q75'] <- dist.UMI[[4]]
  HiProdmetadata[i, 'UMI.Q100'] <- dist.UMI[[5]]
  
  HiProdmetadata[i, 'Genes.avg'] <- sum(object_list[[i]]$nFeature_RNA)/ncol(object_list[[i]])
  HiProdmetadata[i, 'Genes.sd'] <- sd(object_list[[i]]$nFeature_RNA, na.rm = FALSE)
  dist.genes <- quantile(object_list[[i]]$nFeature_RNA)
  HiProdmetadata[i, 'Genes.Q0'] <- dist.genes[[1]]
  HiProdmetadata[i, 'Genes.Q25'] <- dist.genes[[2]]
  HiProdmetadata[i, 'Genes.Q50'] <- dist.genes[[3]]
  HiProdmetadata[i, 'Genes.Q75'] <- dist.genes[[4]]
  HiProdmetadata[i, 'Genes.Q100'] <- dist.genes[[5]]
  
  if (i==length(object_list)) {
    write.xlsx(HiProdmetadata, file = paste0(dir_metadata, "HiProdmetadata_bysample.xlsx"),
               sheetName = 'filteredmatrix_clean', append = TRUE)
    rm(list = c('dist.mtdna', 'dist.ribo', 'dist.UMI', 'dist.genes'))
  }
}


#5. Visualization----------
#violin plots + box plot
VlnPlot(object_list[[6]], features= "percent.mt", 
        pt.size=FALSE, ncol=4) + geom_boxplot(fill="white")


#smoothed density plot w/ cutoff value
currentobject <- 7

ggplot(object_list[[7]]@meta.data, aes(x=nFeature_RNA)) +
  geom_density(color="black", fill="blue", alpha = 1) + theme_classic() +
  geom_vline(xintercept=700) + scale_x_log10()

ggplot(object_list[[5]]@meta.data, aes(x=nCount_RNA)) +
  geom_density(color="black", fill="blue", alpha = 1) + theme_classic() +
  geom_vline(xintercept=1500) + scale_x_log10()

ggplot(object_list[[currentobject]]@meta.data, aes(x=percent.mt)) +
  geom_density(color="black", fill="blue", alpha = 1) + theme_classic() +
  geom_vline(xintercept=5) + xlim(0, 10)

ggplot(object_list[[currentobject]]@meta.data, aes(x=percent.ribo)) +
  geom_density(color="black", fill="blue", alpha = 1) + theme_classic() +
  xlim(0, 60)

ggplot(object_list[[currentobject]]@meta.data, aes(x=log10genesperUMI)) +
  geom_density(color="black", fill="blue", alpha = 0.2) + theme_classic() +
  geom_vline(xintercept=0.8) + xlim(0.75, 0.97)


#Scatter plots
FeatureScatter(object_list[[1]], feature1="nCount_RNA", feature2="nFeature_RNA")
FeatureScatter(object_list[[1]], feature1="nFeature_RNA", feature2="percent.mt")


#Scatter plot of 2 variables, plus a 3rd variable as color gradient
ggplot(object_list[[currentobject]]@meta.data, aes(x=nCount_RNA, y=percent.mt, color=nFeature_RNA)) + 
  geom_point() + 
  scale_colour_gradient(low = "gray90", high = "black") +
  stat_smooth(method=lm) +
  scale_x_log10() + 
  ylim(0, 35) +
  theme_classic() +
  geom_vline(xintercept=2000) +
  geom_hline(yintercept = 5)

ggplot(object_list[[currentobject]]@meta.data, aes(x=nCount_RNA, y=percent.mt, color=percent.ribo)) + 
  geom_point() + 
  scale_colour_gradient(low = "gray90", high = "black") +
  stat_smooth(method=lm) +
  scale_x_log10() + 
  ylim(0, 35) +
  theme_classic() +
  geom_vline(xintercept=2000) +
  geom_hline(yintercept = 5)


#6. QC metrics for publication ------------

hiprod_preprocess <- merge(object_list[[1]], 
                           y = c(object_list[[2]], object_list[[3]], object_list[[4]], object_list[[5]], object_list[[6]], object_list[[7]]), 
                           add.cell.ids = c("t0", "t12IN", "t12IP", 't12nIN', 't12nIP', 't18IN', 't18IP'), 
                           project = "HiProd")


p1 <- VlnPlot(hiprod_preprocess, 
              features = c("percent.mt"),
              group.by = "orig.ident",
              pt.size = 0.2,
              alpha = 0.05,
              cols = c('gray35', '#E6A8B5', '#F4D35E', '#A7C5EB', '#8BAF9F', '#7B3B8B', '#B78B56'),
              ncol = 1) +
  geom_boxplot(width = 0.15, fill = "white") +
  geom_hline(yintercept = 5, color="red", alpha = 1, linetype = 2, linewidth = 1) +
  NoLegend() +
  labs(title = 'Mitochondrial UMI per cell (%)')
p1
ggsave('output/QC/all_Vln_percentmito-ptT.png')



p2 <- VlnPlot(hiprod_preprocess, 
              features = c("nFeature_RNA"),
              group.by = "orig.ident",
              pt.size = 0.2,
              alpha = 0.04,
              cols = c('gray35', '#E6A8B5', '#F4D35E', '#A7C5EB', '#8BAF9F', '#7B3B8B', '#B78B56'),
              ncol = 1) +
  scale_y_continuous(labels = label_number()) +
  geom_boxplot(width = 0.1, fill = "white") +
  NoLegend() +
  labs(title = '#Genes per cell')
p2
ggsave('output/QC/all_Vln_Genes-ptT.png')


p3 <- VlnPlot(hiprod_preprocess, 
              features = c("nCount_RNA"),
              group.by = "orig.ident",
              pt.size = 0.2,
              alpha = 0.04,
              cols = c('gray35', '#E6A8B5', '#F4D35E', '#A7C5EB', '#8BAF9F', '#7B3B8B', '#B78B56'),
              ncol = 1) +
  scale_y_continuous(labels = label_number()) +
  geom_boxplot(width = 0.1, fill = "white") +
  NoLegend() +
  labs(title = '#UMI per cell')
p3
ggsave('output/QC/all_Vln_UMI-ptT.png',
       width = 5.58,
       height = 5.78,
       units = "in")


hiprod_subset <- subset(hiprod_preprocess, nCount_RNA<100000)
p4 <- VlnPlot(hiprod_subset, 
              features = c("nCount_RNA"),
              group.by = "orig.ident",
              pt.size = 0.2,
              alpha = 0.04,
              cols = c('gray35', '#E6A8B5', '#F4D35E', '#A7C5EB', '#8BAF9F', '#7B3B8B', '#B78B56'),
              ncol = 1) +
  scale_y_continuous(labels = label_number()) +
  geom_boxplot(width = 0.1, fill = "white") +
  NoLegend() +
  labs(title = '#UMI per cell (<100k)')
p4
ggsave('output/QC/all_Vln_UMIsubset-ptT.png',
       width = 5.58,
       height = 5.78,
       units = "in")


#7. Filter datasets by QC metrics----------
object_list[c(1:5)] <- lapply(X = object_list[c(1:5)], subset, subset = percent.mt<5 & nCount_RNA>5000 & nFeature_RNA>2000)

object_list[[6]] <- subset(object_list[[6]], 
                           subset=percent.mt<5 & nCount_RNA>5000 & nFeature_RNA>1300)

object_list[[7]] <- subset(object_list[[7]], 
                              subset=percent.mt<5 & nCount_RNA>1300 & nFeature_RNA>700)

for (i in 1:length(object_list)) {
  saveRDS(object_list[[i]], file=paste0(dir_processed, samples[[i]], '.rds'))
}

#8. Obtain full gene lists of filtered datasets --------------
gene_list_full <- rownames(object_list[[1]]@assays$RNA@counts)
gene_list_full <- sort(gene_list_full)
genetable <- data.frame(GENES = gene_list_full)
write.xlsx(genetable, file = paste0(dir_metadata, "HiProdGeneList_fbm.xlsx"), 
           sheetName = samples[[1]], append = F)


for (i in 2:length(object_list)){
  gene_list_full <- rownames(object_list[[i]]@assays$RNA@counts)
  gene_list_full <- sort(gene_list_full)
  genetable <- data.frame(GENES = gene_list_full)
  write.xlsx(genetable, file = paste0(dir_metadata, "HiProdGeneList_fbm.xlsx"), 
           sheetName = samples[[i]], append = T)
  gc()
}




#9. QC metrics post-filtering --------------

#Load filtered samples
object_list <- list()
for (i in 1:length(samples)) {
  object_list[[i]] <- readRDS(file = paste0(dir_processed, samples[[i]], '.rds'))
}


obj_count <- 7

ggplot(object_list[[obj_count]]@meta.data, aes(x=nCount_RNA, y=nFeature_RNA, color=percent.mt)) + 
  geom_point() + 
  scale_colour_gradient(low = "gray90", high = "black") +
  scale_x_continuous(labels = label_number()) +
  theme(aspect.ratio=1) +
  labs(title = paste0(samples[obj_count], ' - post-filter'))

ggsave(paste0('output/QC/', samples[obj_count], '-processed_UMIvsGenesvsMito.pdf'))


#10. Calculating % of UMI from AdV, AAV cassette and host genomes ----------
advfeatures <- read.xlsx(file = paste0(dir_metadata, 'AdVgenes_annotation.xlsx'),
                         sheetIndex = 3) #List of all viral transcripts
advfeatures <- advfeatures$feature_name
aavfeatures <- c('AAV2gs01', 'GFP-T2A-BCR')

#In individual datasets
for (i in 1:length(samples)){
  adv_genes <- intersect(advfeatures, rownames(object_list[[i]]))
  hostfeatures <- setdiff(rownames(object_list[[i]]), c(adv_genes, aavfeatures))
  object_list[[i]][["percent.AdV"]] <- PercentageFeatureSet(object_list[[i]], features = adv_genes)
  object_list[[i]][["percent.AAV"]] <- PercentageFeatureSet(object_list[[i]], features = aavfeatures)
  object_list[[i]][["percent.host"]] <- PercentageFeatureSet(object_list[[i]], features = hostfeatures)
}

VlnPlot(object_list[[3]], features = c("percent.AdV", "percent.AAV", "percent.host"), group.by = 'orig.ident')

#In grouped dataset
adv_genes <- intersect(advfeatures, rownames(hiprod_full))
hostfeatures <- setdiff(rownames(hiprod_full), c(adv_genes, aavfeatures))
hiprod_full[["percent.AdV"]] <- PercentageFeatureSet(hiprod_full, features = adv_genes)
hiprod_full[["percent.AAV"]] <- PercentageFeatureSet(hiprod_full, features = aavfeatures)
hiprod_full[["percent.host"]] <- PercentageFeatureSet(hiprod_full, features = hostfeatures)
