
renv::install('bioc::glmGamPoi', lock = TRUE)
renv::snapshot()

object_ep_list[[1]] <- readRDS(file = paste0('data/processed/3_definitive/', 
                                             samples[[1]], '_defprocess.rds'))

object_ep_list[[8]] <- readRDS(file = paste0('data/processed/3_definitive/', 
                                             samples[[8]], '_defprocess.rds'))

object_ep_list[[15]] <- readRDS(file = paste0('data/processed/3_definitive/', 
                                             samples[[15]], '_defprocess.rds'))

object_ep_list[[1]] <- SCTransform(object_ep_list[[1]], assay = 'RNA3',
                                   variable.features.n = 2000,
                                   vars.to.regress = 'percent.ribo')

object_ep_list[[8]] <- SCTransform(object_ep_list[[8]],
                                   variable.features.n = 2000,
                                   vars.to.regress = 'percent.ribo')

object_ep_list[[15]] <- SCTransform(object_ep_list[[15]],
                                   variable.features.n = 2000,
                                   vars.to.regress = 'percent.ribo')


HVGenes1 <- VariableFeatures(object = object_ep_list[[1]], assay = "RNA3")
HVGenes8 <- VariableFeatures(object = object_ep_list[[8]], assay = "RNA")
HVGenes15 <- VariableFeatures(object = object_ep_list[[15]], assay = "RNA")

HVGenes1sct <- VariableFeatures(object = object_ep_list[[1]], assay = "SCT")
HVGenes8sct <- VariableFeatures(object = object_ep_list[[8]], assay = "SCT")
HVGenes15sct <- VariableFeatures(object = object_ep_list[[15]], assay = "SCT")


HVGenes <- data.frame(
  DB006_01_LogNorm = HVGenes1,
  DB030_01_LogNorm = HVGenes8,
  HD94_LogNorm = HVGenes15,
  DB006_01_sct = HVGenes1sct,
  DB030_01_sct = HVGenes8sct,
  HD94_sct = HVGenes15sct
)


write.xlsx(HVGenes, 
           file = 'output/HVG_20240515.xlsx', 
           sheetName = 'HVGenes', append = FALSE)

HVGenes <- read.xlsx(file = 'output/HVG_20240515.xlsx', sheetName = 'HVGenes')

DB006_01_common <- intersect(HVGenes$DB006_01_LogNorm, HVGenes$DB006_01_sct)
DB030_01_common <- intersect(HVGenes$DB030_01_LogNorm, HVGenes$DB030_01_sct)
HD94_common <- intersect(HVGenes$HD94_LogNorm, HVGenes$HD94_sct)

DB006_01_common[864:2000] <- NA
DB030_01_common[1013:2000] <- NA
HD94_common[1267:2000] <- NA

HVGenes <- cbind(HVGenes, DB006_01_common, DB030_01_common, HD94_common)

all_common <- intersect(HVGenes$DB030_01_common, HVGenes$HD94_common)
patient_common <- intersect(HVGenes$DB030_01_common, HVGenes$DB006_01_common)



