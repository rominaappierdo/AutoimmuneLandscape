# Plot per presentazione: firma di malattia stratificata per sesso

Lancio (rigenera tutti i PNG in questa cartella, ~1-2 min; legge solo i risultati gia' prodotti):
`Rscript -e 'source("/mnt/data3/appierdo/AutoimmuneLandscape/Analysis/sex_specific_disease_signature/presentation_plots/make_presentation_plots.R")'`

Convenzioni: ES > 0 = piu' alto nei malati che nei sani (dentro quel sesso); diff = ES_M - ES_F.

| Plot | Messaggio per la slide |
|---|---|
| 01_sample_sizes_by_sex | Disegno: per ogni malattia, malati e sani usati nei maschi e nelle femmine (e n. GSE). Mostra lo sbilanciamento (es. lupus: molte piu' femmine). |
| 02_concordance_spearman_heatmap | Messaggio principale in una figura: la firma di malattia nei maschi e nelle femmine e' molto correlata (tessuto 0.84-0.98 sui pathway). |
| 03_scatter_ESM_vs_ESF_<ctx>_<feature> | Per malattia: ogni punto e' una feature; stanno sulla diagonale. Colori = classe del test di interazione. Hallmarks e' il piu' leggibile. |
| 04_feature_classes_by_disease | Quasi tutte le feature "significative in un solo sesso" (arancione) NON hanno differenza M-F significativa; sex-specific (blu/rosso) solo in RA sangue. |
| 05_interaction_volcano_<feature> | Test di interazione sesso x malattia: quasi nessun punto sopra FDR 0.05, tranne RA sangue. |
| 07_heatmap_hallmarks_M_vs_F_<ctx> | Maschi e femmine affiancati per ogni malattia: stessi pattern (es. interferone nel lupus in entrambi i sessi). |
| 08_genomewide_ES_distribution | Controllo qualita': RA maschi (e in parte psoriasi maschi) hanno tutta la distribuzione spostata = artefatto, non biologia. |
| 09_per_dataset_median_ES | Quale dataset causa lo spostamento: RA GSE110169 maschi; psoriasi GSE66511 (entrambi i sessi). |
| 10_pan_autoimmune_pooled_M_vs_F | Combinando tutte le malattie: firma media M vs F sulla diagonale, 0 feature robuste. |

Ordine suggerito per la presentazione: 01 -> 02 -> 03 (hallmarks) -> 07 -> 04 -> 05 (hallmarks) -> 10; come backup/QC: 08, 09.
