#this is a test commit
















advfeatures <- read.xlsx(file = 'data/metadata/AdVgenes_annotation.xlsx',
                         sheetIndex = 3)
advfeatures <- advfeatures$feature_name
aavfeatures <- c('AAV2gs01', 'GFP-T2A-BCR')

virusfeatures <- c(advfeatures, aavfeatures)

hostgenes_up_12pos <- setdiff(DE_up_12pos[,1], virusfeatures)
hostgenes_up_18pos <- setdiff(DE_up_18pos[,1], virusfeatures)



barplot(GOenrichment_simp, 
        x = 'Count',
        color = "qvalue",
        showCategory = 40,
        order = F,
        label_format=60) +
  labs(x = "Number of genes",
       fill = 'q-value',
       title = '18hpi supp - enriched in NONPRODUCERS (GO - BP)') +
  theme(axis.text.y = element_text(size = 9),
        axis.text.x = element_text(size = 10),
        axis.title.x = element_text(size = 10),
        legend.text = element_text(size = 10),
        legend.title = element_text(size = 10)) +
  viridis::scale_fill_viridis()

ggsave(paste0('output/DEG/GeneOntology/t18H_inf_pos_BP_enrichNPROD.pdf'), 
       width = 8.08,
       height = 5.2,
       units = "in",
       dpi = 300)

write.xlsx(GOenrichment@result, 
           file = "output/DEG/GeneOntology/t12h_inf_pos_20251016.xlsx",
           sheetName = 'Prod_MF',
           append = FALSE)











##########################


# Fetch the gene expression data
gene_data <- FetchData(hiprod_full, vars = "AAV2gs01")

# Convert to a data frame for ggplot2
gene_data_df <- data.frame(Expression = gene_data[["AAV2gs01"]])

# Generate the density plot
ggplot(gene_data_df, aes(x=Expression)) +
  geom_density(color="black", fill="blue", alpha = 1) + theme_classic() 


