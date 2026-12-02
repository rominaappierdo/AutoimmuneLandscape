## =====================================================================
## PLOT PER PRESENTAZIONE - firma di malattia stratificata per sesso
## Legge SOLO i risultati gia' prodotti (males/, females/, output/) e scrive SOLO in presentation_plots/
## Lancio: Rscript -e 'source("/mnt/data3/appierdo/AutoimmuneLandscape/Analysis/sex_specific_disease_signature/presentation_plots/make_presentation_plots.R")'
## Convenzioni: ES > 0 = piu' alto nei MALATI (dentro quel sesso); diff = ES_M - ES_F
## =====================================================================
suppressPackageStartupMessages({ library(ggplot2); library(ComplexHeatmap); library(circlize) })

SS  <- "/mnt/data3/appierdo/AutoimmuneLandscape/Analysis/sex_specific_disease_signature"
OUT <- file.path(SS, "presentation_plots"); dir.create(OUT, showWarnings = FALSE); setwd(OUT)

SEXCOL <- c(Males = "#2C7BB6", Females = "#D7191C")
CLASSCOL <- c(shared = "#1A9850", opposite = "#762A83", male_specific = "#2C7BB6", female_specific = "#D7191C",
              one_sex_only_no_interaction = "#FDAE61", none = "grey80")
FEAT <- c("genes", "hallmarks", "kegg", "wikipathways")
theme_set(theme_bw(base_size = 12) + theme(strip.background = element_rect(fill = "grey95"), panel.grid.minor = element_blank()))
save_png <- function(p, name, w = 10, h = 6) { ggsave(paste0(name, ".png"), p, width = w, height = h, dpi = 300); message("ok ", name) }

## ---------- dati ----------
summ <- read.delim(file.path(SS, "output", "summary_sex_specific_by_disease.tsv"))
nonnull <- do.call(rbind, lapply(Sys.glob(file.path(SS, "output", "sex_specific_by_disease_*_nonnull.tsv")), read.delim))

res_dir <- function(sex, ctx, ft, dis)
  if (ft == "genes") file.path(SS, sex, paste0(ctx, "_genes"), dis) else file.path(SS, sex, paste0(ctx, "_pathways"), ft, dis)
read_res <- function(dir) {
  f <- list.files(dir, pattern = "complete_results\\.tsv$", full.names = TRUE); f <- f[!grepl("backup", f)]
  if (length(f) != 1) return(NULL)
  r <- read.delim(f); r[r$numStudies >= 2 & !is.na(r$effectSize), c("gene", "effectSize", "effectSizeFDR")]
}
## tutte le feature testate in entrambi i sessi (per scatter e densita'), con la classe del confronto
both <- do.call(rbind, lapply(seq_len(nrow(summ)), function(i) {
  s <- summ[i, ]
  m <- read_res(res_dir("males", s$context, s$feature_type, s$disease)); f <- read_res(res_dir("females", s$context, s$feature_type, s$disease))
  if (is.null(m) || is.null(f)) return(NULL)
  d <- merge(m, f, by = "gene", suffixes = c("_M", "_F"))
  d$context <- s$context; d$feature_type <- s$feature_type; d$disease <- s$disease; d
}))
both$class <- nonnull$class[match(paste(both$context, both$feature_type, both$disease, both$gene),
                                  paste(nonnull$context, nonnull$feature_type, nonnull$disease, nonnull$feature))]
both$class[is.na(both$class)] <- "none"
both$class <- factor(both$class, levels = names(CLASSCOL))
stopifnot(nrow(both) > 0, all(c("BLOOD", "TISSUE") %in% both$context))

## numerosita' (casi/sani per sesso) dagli oggetti MetaIntegrator dell'analisi sui geni
ss <- do.call(rbind, lapply(unique(paste(summ$context, summ$disease)), function(cd) {
  ctx <- sub(" .*", "", cd); dis <- sub(".* ", "", cd)
  do.call(rbind, lapply(c("males", "females"), function(sex) {
    q <- Sys.glob(file.path(res_dir(sex, ctx, "genes", dis), "*metaintegrator_object.qs"))
    if (length(q) == 0) return(NULL)
    o <- qs::qread(q[1])
    do.call(rbind, lapply(names(o$originalData), function(g) {
      cl <- o$originalData[[g]]$class
      data.frame(context = ctx, disease = dis, sex = ifelse(sex == "males", "Males", "Females"), GSE = g,
                 cases = sum(cl == 1), controls = sum(cl == 0),
                 median_ES = median(o$metaAnalysis$datasetEffectSizes[, g], na.rm = TRUE))
    }))
  }))
}))
ss$sex <- factor(ss$sex, levels = c("Males", "Females"))

## ---------- 01 disegno: numerosita' per sesso ----------
agg <- aggregate(cbind(cases, controls) ~ context + disease + sex, ss, sum)
agg$n_GSE <- aggregate(GSE ~ context + disease + sex, ss, length)$GSE
long <- rbind(transform(agg, group = "patients", n = cases), transform(agg, group = "healthy", n = controls))
long$group <- factor(long$group, levels = c("healthy", "patients"))
p <- ggplot(long, aes(sex, n, fill = sex, alpha = group)) + geom_col(width = 0.75) +
  geom_text(data = agg, aes(sex, cases + controls, label = paste0(n_GSE, " GSE")), inherit.aes = FALSE, vjust = -0.3, size = 3) +
  scale_fill_manual(values = SEXCOL, guide = "none") + scale_alpha_manual(values = c(patients = 1, healthy = 0.4)) +
  scale_x_discrete(labels = c(Males = "M", Females = "F")) + scale_y_continuous(expand = expansion(mult = c(0, 0.08))) +
  facet_grid(. ~ context + disease) +
  labs(title = "Campioni usati: malati e sani, separatamente per sesso", subtitle = "Analisi sui geni; un GSE entra in un sesso solo con >= 2 casi e >= 2 sani di quel sesso",
       x = NULL, y = "N campioni", alpha = NULL)
save_png(p, "01_sample_sizes_by_sex")

## ---------- 02 concordanza M vs F (riassunto in una figura) ----------
summ$feature_type <- factor(summ$feature_type, levels = FEAT)
p <- ggplot(summ, aes(feature_type, disease, fill = spearman_ES_M_vs_F)) +
  geom_tile(colour = "white") + geom_text(aes(label = sprintf("%.2f", spearman_ES_M_vs_F)), size = 3.5) +
  scale_fill_gradient2(low = "#D73027", mid = "#FFFFBF", high = "#1A9850", midpoint = 0.5, limits = c(0, 1), name = "Spearman\nES_M vs ES_F") +
  facet_grid(context ~ ., scales = "free_y", space = "free_y") +
  labs(title = "La firma di malattia e' simile nei due sessi", subtitle = "Correlazione tra effect size malati-vs-sani nei maschi e nelle femmine", x = NULL, y = NULL)
save_png(p, "02_concordance_spearman_heatmap", w = 7, h = 6)

## ---------- 03 scatter ES_M vs ES_F per malattia ----------
for (ctx in c("BLOOD", "TISSUE")) for (ft in FEAT) {
  d <- both[both$context == ctx & both$feature_type == ft, ]; if (nrow(d) == 0) next
  d <- d[order(d$class != "none"), ]  # punti colorati sopra
  lab <- summ[summ$context == ctx & summ$feature_type == ft, ]
  lim <- quantile(abs(c(d$effectSize_M, d$effectSize_F)), 0.999, na.rm = TRUE)
  p <- ggplot(d, aes(effectSize_F, effectSize_M, colour = class)) +
    geom_hline(yintercept = 0, colour = "grey60") + geom_vline(xintercept = 0, colour = "grey60") +
    geom_abline(linetype = "dashed") +
    geom_point(size = if (ft == "genes") 0.4 else 1.2, alpha = if (ft == "genes") 0.4 else 0.8, show.legend = TRUE) +
    geom_text(data = lab, aes(x = -Inf, y = Inf, label = sprintf("rho = %.2f", spearman_ES_M_vs_F)), inherit.aes = FALSE, hjust = -0.1, vjust = 1.5, size = 3.5) +
    coord_cartesian(xlim = c(-lim, lim), ylim = c(-lim, lim)) +
    scale_colour_manual(values = CLASSCOL, drop = FALSE) + guides(colour = guide_legend(override.aes = list(size = 3, alpha = 1))) +
    facet_wrap(~disease, nrow = 1) +
    labs(title = sprintf("%s - %s: firma di malattia nei maschi vs nelle femmine", ctx, ft),
         subtitle = "Ogni punto = una feature; diagonale = stesso effetto nei due sessi", x = "ES malati vs sani - FEMMINE", y = "ES malati vs sani - MASCHI", colour = NULL)
  save_png(p, sprintf("03_scatter_ESM_vs_ESF_%s_%s", ctx, ft), w = 3.2 * length(unique(d$disease)) + 2.5, h = 4.2)
}

## ---------- 04 classi: quasi tutto e' "significativo in un sesso solo" ma senza interazione ----------
cnt <- as.data.frame(table(nonnull$context, nonnull$feature_type, nonnull$disease, nonnull$class))
names(cnt) <- c("context", "feature_type", "disease", "class", "n"); cnt <- cnt[cnt$n > 0, ]
cnt$class <- factor(cnt$class, levels = setdiff(names(CLASSCOL), "none")); cnt$feature_type <- factor(cnt$feature_type, levels = FEAT)
p <- ggplot(cnt, aes(disease, n, fill = class)) + geom_col(show.legend = TRUE) +  # mostra in legenda anche le classi vuote (es. opposite = 0)
  scale_fill_manual(values = CLASSCOL[names(CLASSCOL) != "none"], drop = FALSE) + facet_grid(feature_type ~ context, scales = "free", space = "free_x") +
  labs(title = "Classificazione delle feature significative", subtitle = "Arancione = significativo in un solo sesso ma la differenza M-F NON e' significativa (potenza, non biologia)",
       x = NULL, y = "N feature", fill = NULL) + theme(axis.text.x = element_text(angle = 30, hjust = 1))
save_png(p, "04_feature_classes_by_disease", w = 10, h = 9)

## ---------- 05 interazione: volcano diff vs FDR ----------
for (ft in FEAT) {
  d <- nonnull[nonnull$feature_type == ft, ]
  d$sig <- d$FDR_int < 0.05
  # anche le feature "none" non sono nelle tabelle nonnull: qui si mostrano solo quelle significative in almeno un sesso
  p <- ggplot(d, aes(diff, -log10(FDR_int), colour = sig)) + geom_point(size = 1, alpha = 0.7) +
    geom_hline(yintercept = -log10(0.05), linetype = "dashed") +
    scale_colour_manual(values = c(`FALSE` = "grey60", `TRUE` = "black"), labels = c("FDR int >= 0.05", "FDR int < 0.05")) +
    facet_grid(context ~ disease, scales = "free_x") +
    labs(title = sprintf("%s: test di interazione sesso x malattia", ft), subtitle = "diff = ES_M - ES_F; sopra la linea = firma diversa tra i sessi",
         x = "ES_M - ES_F", y = "-log10 FDR interazione", colour = NULL)
  save_png(p, sprintf("05_interaction_volcano_%s", ft), w = 14, h = 6)
}

## ---------- 07 heatmap Hallmarks: ES nei maschi e nelle femmine affiancati ----------
for (ctx in c("BLOOD", "TISSUE")) {
  d <- both[both$context == ctx & both$feature_type == "hallmarks", ]; if (nrow(d) == 0) next
  dis <- sort(unique(d$disease))
  mk <- function(col) sapply(dis, function(x) { y <- d[d$disease == x, ]; setNames(y[[col]], y$gene)[sort(unique(d$gene))] })
  M <- mk("effectSize_M"); F <- mk("effectSize_F"); FM <- mk("effectSizeFDR_M"); FF <- mk("effectSizeFDR_F")
  ord <- as.vector(rbind(seq_along(dis), seq_along(dis) + length(dis)))  # colonne alternate: malattia M, malattia F
  m <- cbind(M, F)[, ord, drop = FALSE]; fdr <- cbind(FM, FF)[, ord, drop = FALSE]
  sex <- rep(c("Males", "Females"), length(dis)); colnames(m) <- paste(rep(dis, each = 2), sex)
  rownames(m) <- sub("^HALLMARK_", "", rownames(m))
  m0 <- m; m0[is.na(m0)] <- 0
  lim <- quantile(abs(m), 0.98, na.rm = TRUE)
  ht <- Heatmap(m, name = "ES malati\nvs sani", col = colorRamp2(c(-lim, 0, lim), c("#2166AC", "white", "#B2182B")), na_col = "grey90",
                cluster_rows = hclust(dist(m0)), cluster_columns = FALSE, column_split = factor(rep(dis, each = 2), levels = dis),
                top_annotation = HeatmapAnnotation(sex = sex, col = list(sex = SEXCOL), show_annotation_name = FALSE),
                show_column_names = FALSE, row_names_gp = gpar(fontsize = 7), column_title_gp = gpar(fontsize = 10),
                cell_fun = function(j, i, x, y, w, h, fill) if (isTRUE(fdr[i, j] < 0.05)) grid.text("*", x, y, gp = gpar(fontsize = 8)))
  png(sprintf("07_heatmap_hallmarks_M_vs_F_%s.png", ctx), width = 3000, height = 2700, res = 300)
  draw(ht, column_title = sprintf("%s - Hallmarks: firma di malattia nei maschi e nelle femmine (* FDR < 0.05)", ctx)); dev.off(); message("ok 07 ", ctx)
}

## ---------- 08 distribuzione genome-wide degli ES (mostra l'artefatto RA) ----------
g <- both[both$feature_type == "genes", ]
gl <- rbind(data.frame(g[, c("context", "disease")], sex = "Males", ES = g$effectSize_M), data.frame(g[, c("context", "disease")], sex = "Females", ES = g$effectSize_F))
gl$sex <- factor(gl$sex, levels = c("Males", "Females"))
med <- aggregate(ES ~ context + disease + sex, gl, median)
p <- ggplot(gl, aes(ES, colour = sex, fill = sex)) + geom_density(alpha = 0.2) + geom_vline(xintercept = 0, colour = "grey50") +
  geom_vline(data = med, aes(xintercept = ES, colour = sex), linetype = "dashed") +
  scale_colour_manual(values = SEXCOL) + scale_fill_manual(values = SEXCOL) + coord_cartesian(xlim = c(-2, 2)) +
  facet_wrap(context ~ disease, nrow = 2) +
  labs(title = "Distribuzione degli effect size su tutti i geni", subtitle = "Linea tratteggiata = mediana. Una mediana lontana da 0 = spostamento globale (artefatto), es. RA nei maschi",
       x = "ES malati vs sani", y = "densita'", colour = NULL, fill = NULL)
save_png(p, "08_genomewide_ES_distribution", w = 14, h = 6)

## ---------- 09 per dataset: quale GSE genera lo spostamento ----------
ss$label <- sprintf("%s\n%d vs %d", ss$GSE, ss$cases, ss$controls)
p <- ggplot(ss, aes(median_ES, reorder(paste(disease, GSE), median_ES), colour = sex, size = cases + controls)) +
  geom_vline(xintercept = 0, colour = "grey50") + geom_point(alpha = 0.8) +
  scale_colour_manual(values = SEXCOL) + scale_size_area(max_size = 6) +
  facet_grid(context + disease ~ ., scales = "free_y", space = "free_y") +
  labs(title = "Mediana genome-wide dell'ES per singolo dataset e sesso", subtitle = "Dataset piccoli/sbilanciati con mediana lontana da 0 = effetto tecnico",
       x = "mediana ES (tutti i geni)", y = NULL, colour = NULL, size = "N campioni") +
  theme(strip.text.y = element_text(angle = 0), axis.text.y = element_text(size = 7))
save_png(p, "09_per_dataset_median_ES", w = 9, h = 12)

## ---------- 10 pan-autoimmune: firma media nei maschi vs nelle femmine ----------
pan <- do.call(rbind, lapply(Sys.glob(file.path(SS, "output", "pan_sex_by_disease_*.tsv")), function(f) read.delim(f)[, c("feature", "context", "feature_type", "ES_pooled_M", "ES_pooled_F", "FDR_HK", "robust")]))
pan$feature_type <- factor(pan$feature_type, levels = FEAT)
p <- ggplot(pan, aes(ES_pooled_F, ES_pooled_M)) + geom_abline(linetype = "dashed") +
  geom_point(aes(colour = robust), size = 0.6, alpha = 0.5) +
  scale_colour_manual(values = c(`FALSE` = "grey50", `TRUE` = "red"), labels = c("non robusto", "robusto")) +
  facet_grid(context ~ feature_type) +
  labs(title = "Pan-autoimmune: firma di malattia media nei maschi vs nelle femmine", subtitle = sprintf("Feature robuste (interazione): %d", sum(pan$robust, na.rm = TRUE)),
       x = "ES pooled - FEMMINE", y = "ES pooled - MASCHI", colour = NULL)
save_png(p, "10_pan_autoimmune_pooled_M_vs_F", w = 12, h = 6)

message("FATTO. Plot in ", OUT)
