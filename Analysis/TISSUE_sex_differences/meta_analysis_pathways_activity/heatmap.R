## Heatmap pathway M vs F (effect size > 0 = piu' alto nei maschi)
## Righe: pathway con FDR < 0.05 e >= 2 studi in almeno min_sig malattie; celle: ES in tutte le malattie, * = significativo
setwd("/mnt/data3/appierdo/AutoimmuneLandscape/Analysis/TISSUE_sex_differences/meta_analysis_pathways_activity")
library(ComplexHeatmap)

min_sig <- 1

for (gs in c("hallmarks", "kegg", "wikipathways")) {
  files <- list.files(gs, recursive = T, pattern = 'complete_results.tsv')
  files <- files[!grepl("backup", files)]

  es <- NULL; sig <- NULL
  for (file in files) {
    disease <- strsplit(file, "/")[[1]][1]
    df <- read.csv(file.path(gs, file), sep = '\t')
    df <- df[df$numStudies >= 2, ]
    a <- setNames(df[, c("gene", "effectSize")], c("gene", disease))
    b <- setNames(data.frame(df$gene, df$effectSizeFDR < 0.05), c("gene", disease))
    es  <- if (is.null(es))  a else merge(es,  a, by = 'gene', all = T)
    sig <- if (is.null(sig)) b else merge(sig, b, by = 'gene', all = T)
  }

  keep <- rowSums(sig[, -1, drop = FALSE], na.rm = T) >= min_sig
  m <- as.matrix(es[keep, -1, drop = FALSE]); s <- as.matrix(sig[keep, -1, drop = FALSE])
  rownames(m) <- sub("^(HALLMARK|KEGG)_", "", es$gene[keep])
  if (nrow(m) == 0) { message(gs, ": nessun pathway significativo, salto"); next }

  m0 <- m; m0[is.na(m0)] <- 0  # NA (pathway non testato) -> 0 solo per il clustering
  ht <- Heatmap(m, name = "ES (M vs F)", column_title = gs, na_col = "grey90",
                cluster_rows = if (nrow(m) > 1) hclust(dist(m0)) else FALSE,
                cluster_columns = if (ncol(m) > 1) hclust(dist(t(m0))) else FALSE,
                row_names_gp = gpar(fontsize = 6), row_names_max_width = unit(12, "cm"),
                cell_fun = function(j, i, x, y, w, h, fill) if (isTRUE(s[i, j])) grid.text("*", x, y, gp = gpar(fontsize = 7)))

  png(sprintf("heatmap_tissue_%s.png", gs), width = 2400, height = max(1800, 45 * nrow(m) + 600), res = 300)
  draw(ht)
  dev.off()
  message(gs, ": ", nrow(m), " pathway x ", ncol(m), " malattie")
}
