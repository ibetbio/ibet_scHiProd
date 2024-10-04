#this is a test commit





##########################


VlnPlot(hiprod_full, features = c('AAV2gs01'), group.by = 'orig.ident') +
  scale_y_continuous(breaks=seq(0,4.5,0.5)) +
  geom_hline(yintercept=0.05)

# Fetch the gene expression data
gene_data <- FetchData(hiprod_full, vars = "AAV2gs01")

# Convert to a data frame for ggplot2
gene_data_df <- data.frame(Expression = gene_data[["AAV2gs01"]])

# Generate the density plot
ggplot(gene_data_df, aes(x=Expression)) +
  geom_density(color="black", fill="blue", alpha = 1) + theme_classic() 


