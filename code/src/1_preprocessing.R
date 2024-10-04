library(dplyr)
library(Seurat)
library(patchwork)
library(tidyverse)
library(xlsx)

#1. Create count matrix + Create Seurat object + Save Seurat object ----------
samples <- c('DB006_01', 'DB007_01', 'DB008_01', 'DB008_20', 'DB012_01', 'DB017_01',
             'DB017_19', 'DB030_01', 'DB030_19', 'DB033_01', 'DB033_19', 'DB034_01',
             'DB034_19', 'HD40', 'HD94')

for (i in 1:length(samples)) {
  matrix.init <- Read10X(data.dir = paste0("data/raw/filtered_feature_bc_matrix/", 
                                           samples[[i]]))
  object.init <- CreateSeuratObject(counts=matrix.init, project=samples[[i]], min.cells=3, 
                                    min.features = 200)
  saveRDS(object.init, file=paste0("data/raw/", samples[[i]], '.rds'))
  if (i==length(samples)) {
    rm(list = c('matrix.init', 'object.init'))
  } 
  gc()
}


#Load selected datasets
DB006_01 <- readRDS(file = 'data/raw/DB006_01.rds')
DB007_01 <- readRDS(file = 'data/raw/DB007_01.rds')
DB008_01 <- readRDS(file = 'data/raw/DB008_01.rds')
DB008_20 <- readRDS(file = 'data/raw/DB008_20.rds')
DB012_01 <- readRDS(file = 'data/raw/DB012_01.rds')
DB017_01 <- readRDS(file = 'data/raw/DB017_01.rds')
DB017_19 <- readRDS(file = 'data/raw/DB017_19.rds')
DB030_01 <- readRDS(file = 'data/raw/DB030_01.rds')
DB030_19 <- readRDS(file = 'data/raw/DB030_19.rds')
DB033_01 <- readRDS(file = 'data/raw/DB033_01.rds')
DB033_19 <- readRDS(file = 'data/raw/DB033_19.rds')
DB034_01 <- readRDS(file = 'data/raw/DB034_01.rds')
DB034_19 <- readRDS(file = 'data/raw/DB034_19.rds')
HD40 <- readRDS(file = 'data/raw/HD40.rds')
HD94 <- readRDS(file = 'data/raw/HD94.rds')


#Load datasets into a list
object_list <- list(DB006_01, DB007_01, DB008_01, DB008_20, DB012_01, DB017_01, 
                    DB017_19, DB030_01, DB030_19, DB033_01, DB033_19, DB034_01,
                    DB034_19, HD40, HD94)

rm(list = c('DB006_01', 'DB007_01', 'DB008_01', 'DB008_20', 'DB012_01', 'DB017_01',
            'DB017_19', 'DB030_01', 'DB030_19', 'DB033_01', 'DB033_19', 'DB034_01',
            'DB034_19', 'HD40', 'HD94'))
gc()


#Use samplenames only if it is not possible to keep all samples loaded at the same time
#samplenames <- c('DB006_01', 'DB007_01', 'DB008_01', 'DB008_20', 'DB012_01')
  
#2. Calculate cell-level metadata columns: %mtRNA, %rRNA, log10genes per UMI----------
#Save to subfolder in "raw"
for (i in 1:length(object_list)) {
  object_list[[i]][["percent.mt"]] <- PercentageFeatureSet(object_list[[i]], pattern="^MT-")
  object_list[[i]][["percent.ribo"]] <- PercentageFeatureSet(object_list[[i]], pattern="^RP[SL]")
  object_list[[i]][["log10genesperUMI"]] <- log10(object_list[[i]]$nFeature_RNA) / log10(object_list[[i]]$nCount_RNA)
  saveRDS(object_list[[i]], file=paste0("data/raw/with_metadata_cols/", samples[[i]], '.rds'))
  gc()
}
  
#3. Calculate dataset-level metadata-----------
#Save it to a data.frame that can be easily exported as xls
metacolumns <- c('SampleID', 'mtGenes.avg', 'mtGenes.sd', 'mtGenes.Q0', 'mtGenes.Q25',
                 'mtGenes.Q50', 'mtGenes.Q75', 'mtGenes.Q100', 'riboGenes.avg', 
                 'riboGenes.sd', 'riboGenes.Q0', 'riboGenes.Q25', 'riboGenes.Q50',
                 'riboGenes.Q75', 'riboGenes.Q100', 'UMI.avg', 'UMI.sd', 'UMI.Q0',
                 'UMI.Q25', 'UMI.Q50', 'UMI.Q75', 'UMI.Q100', 'Genes.avg', 
                 'Genes.sd', 'Genes.Q0', 'Genes.Q25', 'Genes.Q50', 'Genes.Q75',
                 'Genes.Q100')
HER2metadata <- data.frame(matrix(ncol = length(metacolumns), nrow = length(samples)))
colnames(HER2metadata) <- metacolumns
HER2metadata[['SampleID']] <- samples

for (i in 1:length(object_list)) {
  HER2metadata[i, 'mtGenes.avg'] <- sum(object_list[[i]]$percent.mt)/ncol(object_list[[i]])
  HER2metadata[i, 'mtGenes.sd'] <- sd(object_list[[i]]$percent.mt, na.rm = FALSE)
  dist.mtdna <- quantile(object_list[[i]]$percent.mt)
  HER2metadata[i, 'mtGenes.Q0'] <- dist.mtdna[[1]]
  HER2metadata[i, 'mtGenes.Q25'] <- dist.mtdna[[2]]
  HER2metadata[i, 'mtGenes.Q50'] <- dist.mtdna[[3]]
  HER2metadata[i, 'mtGenes.Q75'] <- dist.mtdna[[4]]
  HER2metadata[i, 'mtGenes.Q100'] <- dist.mtdna[[5]]

  HER2metadata[i, 'riboGenes.avg'] <- sum(object_list[[i]]$percent.ribo)/ncol(object_list[[i]])
  HER2metadata[i, 'riboGenes.sd'] <- sd(object_list[[i]]$percent.ribo, na.rm = FALSE)
  dist.ribo <- quantile(object_list[[i]]$percent.ribo)
  HER2metadata[i, 'riboGenes.Q0'] <- dist.ribo[[1]]
  HER2metadata[i, 'riboGenes.Q25'] <- dist.ribo[[2]]
  HER2metadata[i, 'riboGenes.Q50'] <- dist.ribo[[3]]
  HER2metadata[i, 'riboGenes.Q75'] <- dist.ribo[[4]]
  HER2metadata[i, 'riboGenes.Q100'] <- dist.ribo[[5]]

  HER2metadata[i, 'UMI.avg'] <- sum(object_list[[i]]$nCount_RNA)/ncol(object_list[[i]])
  HER2metadata[i, 'UMI.sd'] <- sd(object_list[[i]]$nCount_RNA, na.rm = FALSE)
  dist.UMI <- quantile(object_list[[i]]$nCount_RNA)
  HER2metadata[i, 'UMI.Q0'] <- dist.UMI[[1]]
  HER2metadata[i, 'UMI.Q25'] <- dist.UMI[[2]]
  HER2metadata[i, 'UMI.Q50'] <- dist.UMI[[3]]
  HER2metadata[i, 'UMI.Q75'] <- dist.UMI[[4]]
  HER2metadata[i, 'UMI.Q100'] <- dist.UMI[[5]]
  
  HER2metadata[i, 'Genes.avg'] <- sum(object_list[[i]]$nFeature_RNA)/ncol(object_list[[i]])
  HER2metadata[i, 'Genes.sd'] <- sd(object_list[[i]]$nFeature_RNA, na.rm = FALSE)
  dist.genes <- quantile(object_list[[i]]$nFeature_RNA)
  HER2metadata[i, 'Genes.Q0'] <- dist.genes[[1]]
  HER2metadata[i, 'Genes.Q25'] <- dist.genes[[2]]
  HER2metadata[i, 'Genes.Q50'] <- dist.genes[[3]]
  HER2metadata[i, 'Genes.Q75'] <- dist.genes[[4]]
  HER2metadata[i, 'Genes.Q100'] <- dist.genes[[5]]
  
  if (i==length(object_list)) {
    write.xlsx(HER2metadata, file = "data/metadata/HER2metadata_bysample.xlsx", 
               sheetName = 'sample metadata', append = FALSE)
    rm(list = c('dist.mtdna', 'dist.ribo', 'dist.UMI', 'dist.genes'))
  }
}


#4. Visualization----------
#violin plots + box plot
VlnPlot(object_list[[6]], features= "percent.mt", 
        pt.size=FALSE, ncol=4) + geom_boxplot(fill="white")

#smoothed density plot w/ cutoff value
currentobject <- 1

ggplot(object_pp_list[[6]]@meta.data, aes(x=nFeature_RNA)) +
  geom_density(color="black", fill="blue", alpha = 1) + theme_classic() +
  geom_vline(xintercept=700) + scale_x_log10()

ggplot(object_pp_list[[5]]@meta.data, aes(x=nCount_RNA)) +
  geom_density(color="black", fill="blue", alpha = 1) + theme_classic() +
  geom_vline(xintercept=1000) + scale_x_log10()

ggplot(object_pp_list[[currentobject]]@meta.data, aes(x=percent.mt)) +
  geom_density(color="black", fill="blue", alpha = 1) + theme_classic() +
  geom_vline(xintercept=12) + xlim(0, 20)

ggplot(object_pp_list[[6]]@meta.data, aes(x=percent.ribo)) +
  geom_density(color="black", fill="blue", alpha = 1) + theme_classic() +
  xlim(0, 70)

ggplot(object_pp_list[[currentobject]]@meta.data, aes(x=log10genesperUMI)) +
  geom_density(color="black", fill="blue", alpha = 0.2) + theme_classic() +
  geom_vline(xintercept=0.8) + xlim(0.75, 0.97)

#Scatter plots
FeatureScatter(object_list[[1]], feature1="nCount_RNA", feature2="nFeature_RNA")

FeatureScatter(object_list[[1]], feature1="nFeature_RNA", feature2="percent.mt")
FeatureScatter(object_list[[2]], feature1="nFeature_RNA", feature2="percent.mt")
FeatureScatter(object_list[[3]], feature1="nFeature_RNA", feature2="percent.mt")
FeatureScatter(object_list[[4]], feature1="nFeature_RNA", feature2="percent.mt")
FeatureScatter(object_list[[5]], feature1="nFeature_RNA", feature2="percent.mt")

#Scatter plot of 2 variables, plus a 3rd variable as color gradient
ggplot(object_pp_list[[15]]@meta.data, aes(x=nCount_RNA, y=percent.ribo, color=nFeature_RNA)) + 
  geom_point() + 
  scale_colour_gradient(low = "gray90", high = "black") +
  stat_smooth(method=lm) +
  scale_x_log10() + 
  ylim(0, 100) +
  theme_classic() +
  geom_vline(xintercept=1000) +
  geom_hline(yintercept = 5)

ggplot(object_list[[2]]@meta.data, aes(x=percent.mt)) + 
  geom_density(color="black", fill="blue", alpha = 1) + theme_classic() + 
  geom_vline(xintercept=15) + xlim(0, 20)

#5. Filter datasets by QC metrics----------

object_pp_list <- list()
currentobject <- 15
object_pp_list[[currentobject]] <- subset(object_list[[currentobject]], 
                                          subset=percent.mt<15 & nCount_RNA>500 & nFeature_RNA>300 & log10genesperUMI>0.8)
saveRDS(object_pp_list[[currentobject]], 
        file = paste0('data/processed/1_preprocessed/', samples[[currentobject]], '_preprocess.rds'))

rm(object_list)
gc()

##FOR NEW SESSION-----------------
#A- LOAD non-filtered datasets w/ metadata into a list
samples <- c('DB006_01', 'DB007_01', 'DB008_01', 'DB008_20', 'DB012_01', 'DB017_01',
             'DB017_19', 'DB030_01', 'DB030_19', 'DB033_01', 'DB033_19', 'DB034_01',
             'DB034_19', 'HD40', 'HD94')
object_list <- list()

for (i in 1:length(samples)) {
  object_list[[i]] <- readRDS(file = paste0('data/raw/with_metadata_cols/', samples[[i]], '.rds'))
}

#B- LOAD filtered datasets w/ metadata into a list
samples <- c('DB006_01', 'DB007_01', 'DB008_01', 'DB008_20', 'DB012_01', 'DB017_01',
             'DB017_19', 'DB030_01', 'DB030_19', 'DB033_01', 'DB033_19', 'DB034_01',
             'DB034_19', 'HD40', 'HD94')
object_pp_list <- list()

for (i in 1:length(samples)) {
  object_pp_list[[i]] <- readRDS(file = paste0('data/processed/1_preprocessed/', samples[[i]], '_preprocess.rds'))
}

#Proceed to 4.Visualization

