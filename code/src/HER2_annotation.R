#library(dplyr) #dplyr included in tidyverse
library(tidyverse)
library(patchwork)
library(cowplot)
library(xlsx)
library(RColorBrewer)
library(viridis)
library(Seurat)


#LOADS-----------
#Load test datasets
hd94_seurat <- readRDS(file = 'data/processed/3_definitive/HD94_defprocess.rds')
db01701_seurat <- readRDS(file = 'data/processed/3_definitive/DB017_01_defprocess.rds')
db00601_seurat <- readRDS(file = 'data/processed/3_definitive/DB006_01_defprocess.rds')


#SAVES ---------- 
#Manual annotation + Azimuth
saveRDS(hd94_seurat, file = 'data/annotated/hd94_azimuth.rds')
saveRDS(db01701_seurat, file = 'data/annotated/db01701_azimuth.rds')
saveRDS(db00601_seurat, file = 'data/annotated/db00601_azimuth.rds')

#scGate
saveRDS(hd94_seurat, file = 'data/annotated/hd94_scGate.rds')
saveRDS(db01701_seurat, file = 'data/annotated/db01701_scGate.rds')
saveRDS(db00601_seurat, file = 'data/annotated/db00601_scGate.rds')

#0. Manual annotation (quick & dirty)-------
Idents(object = hd94_seurat) <- "RNA_snn_res.0.3"
Idents(object = db01701_seurat) <- "RNA_snn_res.0.3"
Idents(object = db00601_seurat) <- "RNA_snn_res.0.3"

hd94_seurat <- RenameIdents(hd94_seurat, `0` = "T_1", `1` = "Mono_1", `2` = "NK_1", 
                              `3` = "T_gd", `4` = "T_2", `5` = "B_1", `6` = "Mono_2", 
                              `7` = "B_2", `8` = "Mono_cDC", `9` = "Platelets", `10` = "T_NK", 
                              `11` = "pDC")

db01701_seurat <- RenameIdents(db01701_seurat, `0` = "T_1", `1` = "T_gd_1", `2` = "NK_1", 
                            `3` = "B_DC", `4` = "T_2", `5` = "Platelets", `6` = "T_3", 
                            `7` = "T_gd_2", `8` = "B_DC", `9` = "Mono_DC")

db00601_seurat <- RenameIdents(db00601_seurat, `0` = "T_1", `1` = "T_2", `2` = "Mono_1", 
                            `3` = "T_3", `4` = "B", `5` = "NK", `6` = "Mono_2", 
                            `7` = "T_B", `8` = "cDC", `9` = "T_Platelets", `10` = "T_4", 
                            `11` = "pDC", `12` = 'Platelets', `13` = 'T_gd_prolif')


DimPlot(hd94_seurat,reduction = "umap", group.by = "ident") +
  labs(title = 'HD94 - manual annotation')
DimPlot(db01701_seurat,reduction = "umap", group.by = "ident") +
  labs(title = 'DB017_01 - manual annotation')
DimPlot(db00601_seurat,reduction = "umap", group.by = "ident") +
  labs(title = 'DB006_01 - manual annotation')


#1.Azimuth---------
#Install packages
renv::install('satijalab/seurat-data')
renv::install('satijalab/azimuth')
library(SeuratData)
library(Azimuth)

#Check datasets included in the SeuratData package
available_data <- AvailableData()

#Set clustering resolution of query dataset
Idents(object = db01701_seurat) <- "RNA_snn_res.0.3"

#Run Azimuth with reference files from Zenodo
hd94_seurat <- RunAzimuth(hd94_seurat,
  reference = 'data/input_references/AzimuthPBMC',
  annotation.levels = c('celltype.l1', 'celltype.l2'),
  umap.name = "umap.ref",
  verbose = TRUE,
  k.weight = 50,
  n.trees = 20,
  mapping.score.k = 100)

#UMAP embeddings from original clustering (res=0.3)
DimPlot(hd94_seurat,reduction = "umap", group.by = "predicted.celltype.l2") +
  labs(title = 'Dataset-specific embeddings')

#UMAP embeddings from Azimuth reference
DimPlot(hd94_seurat,reduction = "umap.ref", group.by = "predicted.celltype.l2") +
  labs(title = 'Reference embeddings')

#Manual annotation over Azimuth embeddings
Idents(object = hd94_seurat) <- "RNA_snn_res.0.3"
db01701_seurat <- RenameIdents(db01701_seurat, `0` = "T_1", `1` = "T_gd_1", `2` = "NK_1", 
                               `3` = "B_DC", `4` = "T_2", `5` = "Platelets", `6` = "T_3", 
                               `7` = "T_gd_2", `8` = "B_DC", `9` = "Mono_DC")
DimPlot(hd94_seurat,reduction = "umap.ref", group.by = "ident") +
  labs(title = 'Manual annotation - Azimuth embeddings')


#2.SingleR ---------
#Install packages
renv::install("bioc::SingleR")
renv::install("bioc::celldex")
library(SingleR)
library(celldex)

#Convert Seurat objects into SingleCellExperiment objects
hd94_SCE <- as.SingleCellExperiment(hd94_seurat)
db01701_SCE <- as.SingleCellExperiment(db01701_seurat)
db00601_SCE <- as.SingleCellExperiment(db00601_seurat)

#Import reference
ref_monaco <- MonacoImmuneData()

#Compute predicted annotation
hd94_pred <- SingleR(test = hd94_SCE, ref = ref_monaco, 
                labels = ref_monaco$label.main, assay.type.test=1)
hd94_pred <- SingleR(test = hd94_SCE, ref = ref_monaco, 
                     labels = ref_monaco$label.fine, assay.type.test=1)

db01701_pred <- SingleR(test = db01701_SCE, ref = ref_monaco,
                     labels = ref_monaco$label.main, assay.type.test=1)
db01701_pred <- SingleR(test = db01701_SCE, ref = ref_monaco,
                        labels = ref_monaco$label.fine, assay.type.test=1)

db00601_pred <- SingleR(test = db00601_SCE, ref = ref_monaco,
                        labels = ref_monaco$label.main, assay.type.test=1)
db00601_pred <- SingleR(test = db00601_SCE, ref = ref_monaco,
                        labels = ref_monaco$label.fine, assay.type.test=1)


#Re-label cells on Seurat object 
hd94_seurat[["SingleR.labels.main"]] <- hd94_pred$labels
hd94_seurat[["SingleR.labels.fine"]] <- hd94_pred$labels
DimPlot(hd94_seurat,reduction = "umap", group.by = "SingleR.labels.fine")

db01701_seurat[["SingleR.labels.main"]] <- db01701_pred$labels
db01701_seurat[["SingleR.labels.fine"]] <- db01701_pred$labels
DimPlot(db01701_seurat,reduction = "umap", group.by = "SingleR.labels.fine")

db00601_seurat[["SingleR.labels.main"]] <- db00601_pred$labels
db00601_seurat[["SingleR.labels.fine"]] <- db00601_pred$labels
DimPlot(db00601_seurat,reduction = "umap", group.by = "SingleR.labels.fine")


#3.SignatuR / UCell / scGate (Carmona Lab)-----------

#Install
renv::install("carmonalab/SignatuR")
renv::install("bioc::UCell")
renv::install("scGate")
renv::install("ggparty")
renv::snapshot()
library(SignatuR)
library(UCell)
library(scGate)
library(ggparty)

#Check SignatuR library
SignatuR
print(SignatuR, "Reference","Signature")

#Initialize scGate models database
gatemodels <- get_scGateDB()

#Visualize model
scGate::plot_tree(gatemodels$human$PBMC$CD4T)
  
#Define model to use
CD4Tmodel <- gatemodels$human$PBMC$CD4T
CD8Tmodel <- gatemodels$human$PBMC$CD8T
gdTmodel <- gatemodels$human$PBMC$gdT
NKmodel <- gatemodels$human$PBMC$NK
Bmodel <- gatemodels$human$PBMC$Bcell
DCmodel <- gatemodels$human$PBMC$panDC
neutmodel <- gatemodels$human$PBMC$Neutrophil
plateletmodel <- gatemodels$human$PBMC$Platelet
monomodel <- gatemodels$human$PBMC$Monocyte
RBCmodel <- gatemodels$human$PBMC$Erythrocyte
mastmodel <- gatemodels$human$PBMC$Mast
HSPCmodel <- gatemodels$human$PBMC$HSPC

#Use model to identify population of interest
hd94_seurat <- scGate(data = hd94_seurat, assay = 'RNA', slot = "data", 
                      model = HSPCmodel, output.col.name = 'is.pure.HSPC', verbose = T)
DimPlot(hd94_seurat, reduction = "umap", group.by = "is.pure.HSPC", 
        cols = c("red", "gray"))+
  labs(title = 'HSPC')

#Use model to identify several populations
PBMCmodel <- gatemodels$human$PBMC

db00601_seurat <- scGate(data = db00601_seurat, assay = 'RNA', slot = "data", 
                      model = PBMCmodel, verbose = T)

cols1 <- brewer.pal(12, 'Paired')

DimPlot(db00601_seurat, reduction = "umap", group.by = "scGate_multi", cols = cols1)+
  labs(title = 'All PBMC gatings')

DimPlot(db00601_seurat, reduction = "umap", group.by = "CellOntology_name", cols = cols1)+
  labs(title = 'All PBMC gatings - Cell Ontology')




