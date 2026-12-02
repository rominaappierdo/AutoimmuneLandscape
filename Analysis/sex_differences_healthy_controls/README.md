# Differenze di sesso nei SANI e confronto con i pazienti
Mettere in /mnt/data3/appierdo/AutoimmuneLandscape/Analysis/sex_differences_healthy_controls/  (decomprimere lo zip in .../AutoimmuneLandscape/)

1. `scripts/BLOOD|TISSUE/perform_meta_analysis_gsva_sex_healthy_<malattia>.R` (10 script): stesso ssGSEA + meta-analisi M vs F, ma sui CONTROLLI SANI (stessi filtri GSE/tessuto/timepoint dei pazienti).
   Lancio: source("<percorso assoluto dello script>") , uno alla volta o con nohup. NON toccare le cartelle dei risultati mentre girano.
   Risultati: sex_differences_healthy_controls/<BLOOD|TISSUE>/<hallmarks|kegg|wikipathways>/<malattia>/ ; punteggi in sex_differences_healthy_controls/gene_set_variation_analysis/
   Non sono stati generati: JIA sangue (1 solo GSE di sani con >=2 M e >=2 F) e artrite reumatoide tessuto (0), dove la meta-analisi non e' fattibile.
2. `compare_patients_vs_healthy_sex.R`: DOPO i 10 script. Per ogni pathway: diff = ES_pazienti - ES_sani, z, p, FDR (interazione sesso x malattia) e classe
   (disease_specific / shared_sex_effect / opposite / healthy_only / patient_only_nonsig_interaction). Output in output_comparison/.
Fattibilita' (sani con >=2 M e >=2 F per GSE): sangue crohn 5 GSE (199M/172F), diabete 5 (117/92), lupus 8 (112/299), SM 2 (12/32), RA 2 (28/92), UC 4 (153/130);
tessuto crohn 9 (357/304), psoriasi 4 (21/19), sclerodermia 2 (19/61), UC 11 (182/175).
Attenzione: SM e RA sangue e sclerodermia tessuto hanno pochi sani -> bassa potenza (un "non significativo" nei sani non prova assenza di effetto); gli stessi GSE possono contribuire a piu' malattie.
Non eseguiti qui (niente R/dati): controllati in modo statico.
