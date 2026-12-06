#!/bin/bash
# Main MLMA GWAS (4 representative traits) and D7 MLMA-LOCO sensitivity analysis
set -euo pipefail

GCTA=$(command -v gcta64 || command -v gcta)
BFILE="/data/zhao_data/duck_gwas/duck_glnexus/347.dp3.gq20.miss50.maf0.05.miss0.1.autosomes.sex"
GRM="/data/zhao_data/duck_gwas/duck_glnexus/duck_grm_pruned_tmp"
PHENO="/data/zhao_data/artical/pheno_19.txt"
COVS="/data/zhao_data/artical/cov_sex.txt"
COVP="/data/zhao_data/artical/cov_pca3.txt"

# Main MLMA traits (columns in pheno_19.txt: D7=2, D48=5, AGR_7_48=9, Skeletal_PC1=19)
for item in "D7:4" "D48:7" "AGR_7_48:15" "Skeletal_PC1:22"; do
  T=${item%%:*}; C=${item##*:}
  $GCTA --mlma --autosome-num 39 \
        --bfile "$BFILE" --grm "$GRM" \
        --pheno "$PHENO" --mpheno "$C" \
        --covar "$COVS" --qcovar "$COVP" \
        --maf 0.05 --thread-num 16 \
        --out "out_final/main_mlma/${T}"
done

# Leave-one-chromosome-out (MLMA-LOCO) sensitivity analysis for D7
$GCTA --mlma-loco --autosome-num 39 \
      --bfile "$BFILE" \
      --pheno "$PHENO" --mpheno 2 \
      --covar "$COVS" --qcovar "$COVP" \
      --thread-num 16 \
      --out "out_final/D7_loco_sens39"
