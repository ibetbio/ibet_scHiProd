# Header ------------------------------------------------------------------

# File: "3. PseudoBulk RNA Seq (Cell Subtype) & DGE Analysis"
# 
# Author:       Gonçalo Trindade
# Email:        goncalo.trindade@ibet.pt
# Affiliation:  iBET, ACT Unit
# Date:         August/2023
# Version:      1.0


# 0. Load Packages --------------------------------------------------------
library(tidyverse)
library(Seurat)
library(DESeq2)

# install.packages('pheatmap')


# 1. Create PseudoBulk RNA seq Matrix by Cell Type & with IS Classification ----

# Open  Seurat object
seurat_obj <- readRDS("data/seurat_obj.rds")
View(seurat_obj@meta.data)
DefaultAssay(seurat_obj)

# Subset only cells expressing ITGAM (CD11B - Pan-Myeloid Marker)
seurat_obj <- subset(x = seurat_obj, subset = ITGAM > 0)
View(seurat_obj@meta.data)
head(seurat_obj)

# Aggregate Count Expression by Cell Subtype
cts <- AggregateExpression(seurat_obj, 
                           group.by = c("celltype_major","orig.ident"),
                           assays = 'RNA',
                           slot = "counts",
                           return.seurat = FALSE)

cts <- cts$RNA
View(cts)

write.csv(cts, "results/PseudoBulkCellSubtypeITGAM+.csv")


# 2. Divide Samples by Cell Subtype ---------------------------------

# Read Wu2021 PseudoBulk RNA Expression & Transpose
PseudoBulk <- read.csv('results/PseudoBulkCellSubtypeITGAM+.csv', row.names = 1, header= TRUE)
PseudoBulk <- as.data.frame(t(PseudoBulk))
View(PseudoBulk)

# Get Values of Cluster to Split
split.values <- gsub('_.*', '', rownames(PseudoBulk))
split.values
# Split DataFrame by Cluster
PseudoBulk.split <- split.data.frame(PseudoBulk, f = factor(split.values))
PseudoBulk.split$'Myeloid'[1:8,1:8]
View(PseudoBulk.split)

# Fix Column Names & Transpose
PseudoBulk.split.trans <- lapply(PseudoBulk.split, function(x){
  rownames(x) <- gsub('.*_(.*)', '\\1', rownames(x))
  t(x)
})
PseudoBulk.split.trans$'Myeloid'[1:8,1:8]
View(PseudoBulk.split.trans$'Myeloid')


# 3. Get Sample Level Metadata ---------------------------

# Load Generated Sample Classification
sample.classif <- read.csv('results/SampleClassification.csv', row.names = 1, header= TRUE)
View(sample.classif)

# Filter Cluster Classification to Remove Index Value
sample.classif$Index <- NULL
sample.classif$Cluster <- gsub('-', '.', sample.classif$Cluster)
View(sample.classif)

# Remove Unmatched Samples
matched <- intersect(colnames(PseudoBulk.split.trans$'Myeloid'), rownames(sample.classif))
all <-  union(colnames(PseudoBulk.split.trans$'Myeloid'), rownames(sample.classif))
unmatched <- all[!all %in% matched]
unmatched
sample.classif <- as.data.frame(t(sample.classif))
sample.classif$CID4461 <- NULL
sample.classif <- as.data.frame(t(sample.classif))
View(sample.classif)

# Making sure the Samples Names Match
all(colnames(PseudoBulk.split.trans$'Myeloid') %in% rownames(sample.classif))
# Are they in the same order?
all(colnames(PseudoBulk.split.trans$'Myeloid') == rownames(sample.classif))


# 4. Perform DGE Analysis with DESeq2 ---------------

# Get Counts Matrix for Myeloid Cells
counts_myeloid <- PseudoBulk.split.trans$'Myeloid'
View(counts_myeloid)
write.csv(counts_myeloid, "results/MyeloidCounts_ITGAM.csv")

# Create DESeq2 object   
dds <- DESeqDataSetFromMatrix(countData = counts_myeloid,
                              colData = sample.classif,
                              design = ~ Cluster)
dds

# Filter Genes with less than 10 reads total
keep <- rowSums(counts(dds)) >=10
dds <- dds[keep,]
dds

# Set the factor level
dds$Cluster <- relevel(dds$Cluster, ref = "Non.IS")
dds$Cluster

# Run DESeq2
dds <- DESeq(dds)

# Plot Dispersion Estimates
plotDispEsts(dds)

# Check the coefficients for the comparison
resultsNames(dds)

# Generate results object
res <- results(dds, name = "Cluster_IS_vs_Non.IS")
res

# Explore Results
summary(res)
plotMA(dds)

# Save DGE Analysis Values
write.csv(res, "results/DGE_ITGAM.csv")

# 5. Filter by Lectin Genes -------

res.df <- as.data.frame(res)
View(res.df)

# Load Lectins List
lectins <- read.csv('data/lectins.csv')
View(lectins)

# Create DataFrame to Extract Lectin Genes
DGE.lectins <- data.frame(matrix(ncol = 6, nrow = 0))

# Extract Lectin Genes
for(gene in lectins$Gene){
  DGE.lectins <- rbind(DGE.lectins, res.df[gene,])
}
# Remove NA Rows
DGE.lectins <- na.omit(DGE.lectins)
View(DGE.lectins)

# Save DGE Analysis Values
write.csv(DGE.lectins, "results/DGE_ITGAM_Lectins.csv")


