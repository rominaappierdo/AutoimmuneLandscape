# Top pathway M vs F: filtro solo FDR < 0.05 e |effect size| > 0.4
Posizione: /mnt/data3/appierdo/AutoimmuneLandscape/Analysis/sex_differences_top_plots/
Lancio (da R): source("/mnt/data3/appierdo/AutoimmuneLandscape/Analysis/sex_differences_top_plots/plot_top_pathways_sex_differences.R")
- Non rilancia le meta-analisi: legge *_complete_results.tsv e *_metaintegrator_object.qs delle cartelle meta_analysis_pathways_activity.
- Nessun filtro su numStudies. effect size > 0 = piu' alto nei maschi.
- Output solo in output_pathways/<BLOOD|TISSUE>/<gene set>/<malattia>/ (tabella .tsv + forest plot .pdf, solo se almeno un pathway passa) + summary_top_pathways_FDR0.05_ES0.4.tsv
- Se manca il .qs viene scritta solo la tabella.
