# Firma di malattia per sesso (interazione sesso x malattia)
Posizione: /mnt/data3/appierdo/AutoimmuneLandscape/Analysis/sex_specific_disease_signature/  (decomprimere lo zip in .../AutoimmuneLandscape/)

1) scripts/<BLOOD|TISSUE>_<pathways|genes>/perform_meta_analysis_sexstrat_<pathways|genes>_<contesto>_<malattia>.R  (18 script: 9 pathway, 9 geni)
   Stessa pipeline e stessi filtri dei tuoi script malati-vs-sani, ma la meta-analisi viene eseguita DUE volte: solo maschi e solo femmine.
   Un GSE entra in un sesso solo con >=2 casi e >=2 sani di quel sesso. source("<percorso assoluto>") , uno alla volta (nohup); non toccare le cartelle mentre girano.
   Risultati: sex_specific_disease_signature/<males|females>/<BLOOD|TISSUE>_<pathways|genes>/...  (file *ONLYMALES* e *ONLYFEMALES*)
   Fattibili solo 9 malattie/contesti con >=2 GSE in entrambi i sessi: sangue crohn, diabete, lupus, ra, uc; tessuto crohn, psoriasi, sclerodermia, uc.
   Non fattibili: JIA, sclerosi multipla (1 GSE con 2 casi), ra tessuto, lupus tessuto, sjogren e altre.
2) compare_sex_specific_disease_signature.R  -> dopo che hanno finito M e F. Output in output/.
