setwd("/mnt/data3/appierdo/AutoimmuneLandscape/Analysis/TISSUE_sex_differences/meta_analysis_gene_expression")
library(ComplexHeatmap)
library(ggplot2)

files <- list.files(".", recursive = T, pattern = 'complete_results.tsv')

c <- 0
final_df <- data.frame()
for (file in files) {
  c <- c+1
  disease <- strsplit(file, "/")[[1]][1]
  df <- read.csv(file, sep = '\t')
  df <- df[df$numStudies >=2, ]
  df <- df[df$effectSizeFDR < 0.05, ]
  #df <- df[abs(df$effectSize) > 0.2, ]
  df <- df[, c(1,15)]
  colnames(df) <- c(disease, 'gene')
  
  if (c == 1) {
    final_df <- df
  } else {
    final_df <- merge(final_df, df, by = 'gene', all = T)
  }
  
}


final_df <- final_df[rowSums(is.na(final_df)) <= 2, ]  # al massimo 3 NA
rownames(final_df) <- final_df$gene
final_df$gene <- NULL

final_df <- final_df[, colSums(!is.na(final_df)) > 0, drop = FALSE]


ht <- Heatmap(as.matrix(final_df))



png("heatmap_tissue.png", width = 2400, height = 1800, res = 300)
draw(ht)  # your Heatmap object
dev.off()
