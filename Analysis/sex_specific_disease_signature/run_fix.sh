#!/bin/bash
# Rilancia le 6 analisi tessuto fallite (dopo i fix) + i due confronti. Riepilogo in logs/status_fix.txt
A=/mnt/data3/appierdo/AutoimmuneLandscape/Analysis
SS=$A/sex_specific_disease_signature; L=$SS/logs; S=$L/status_fix.txt
cd /mnt/data3/appierdo/AutoimmuneLandscape   # root del progetto: .Rprofile attiva renv
: > $S
for f in $SS/scripts/TISSUE_genes/perform_meta_analysis_sexstrat_genes_tissue_scleroderma.R \
         $SS/scripts/TISSUE_pathways/perform_meta_analysis_sexstrat_pathways_tissue_scleroderma.R \
         $SS/scripts/TISSUE_pathways/perform_meta_analysis_sexstrat_pathways_tissue_crohn.R \
         $SS/scripts/TISSUE_genes/perform_meta_analysis_sexstrat_genes_tissue_uc.R \
         $SS/scripts/TISSUE_pathways/perform_meta_analysis_sexstrat_pathways_tissue_uc.R \
         $A/sex_differences_healthy_controls/scripts/TISSUE/perform_meta_analysis_gsva_sex_healthy_uc_GUT.R \
         $SS/compare_sex_specific_disease_signature.R \
         $A/sex_differences_healthy_controls/compare_patients_vs_healthy_sex.R; do
  n=$(basename "$f" .R)
  echo "$(date "+%F %T") START $n" >> $S
  Rscript -e "source(\"$f\")" > $L/$n.log 2>&1; rc=$?
  echo "$(date "+%F %T") END   $n exit=$rc" >> $S
done
echo ALL_DONE >> $S
