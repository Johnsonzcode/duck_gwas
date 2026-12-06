# Kaijiang Sheldrake Duck Growth & Conformation GWAS

Analysis scripts accompanying the manuscript:
> **Whole-genome sequencing dissects the genetic architecture of growth and body conformation and implicates an intronic G-quadruplex variant in *SLC26A11* in Kaijiang Sheldrake ducks**

## Script Overview

- `scripts/01_filter_and_pca.sh`: Variant filtering (`DP >= 3`, `GQ >= 20`, `F_MISSING < 0.5` then `< 0.1`, `MAF >= 0.05`), LD pruning (`709,960` markers), and population PCA (`PLINK v1.9.0`).
- `scripts/02_genetic_parameters.sh` / `02b_plot_Figure1.R` / `02c_make_TableS2.R`: GRM construction, univariate/bivariate REML estimation (`GCTA v1.94.1`), and generation of Fig. 1 and Table S2.
- `scripts/03a_main_gwas_and_loco.sh` / `03b_plot_Figure2.R`: Unified MLMA GWAS for `D7`, `D48`, `AGR_7_48`, and `Skeletal_PC1`, `D7` `MLMA-LOCO` sensitivity analysis, and Fig. 2 plotting.
- `scripts/04_body_weight_adjustment.sh` / `04b_plot_FigureS3.R`: Body-weight residual adjustment (`adjPC1_ols` and `adjPC1_allom`), MLMA/REML analyses, and Fig. S3 plotting.
- `scripts/05a_chr19_haplotype_g4.sh` / `05b_chr19_joint_lm.sh` / `05c_plot_Figure4.R` / `05d_plot_FigureS4.R`: Chromosome 19 local multilocus genotype G4 analysis, joint linear regression (`AGR_7_48 ~ lead_g + up_alt`), and Fig. 4 / Fig. S4 plotting.
- `scripts/06a_g4_matched_enrichment.R` / `06b_avian_intron7_g4.R`: Five-factor matched permutation test (`1,300` controls, `10,000` replicates, `seed = 2026`) and avian *SLC26A11* intron 7 G4 conservation analysis (`Table S5`).

## Data Availability
- Whole-genome resequencing raw data: NGDC BioProject `PRJCA072491`
- Reference genome assembly: NGDC `GWHJELV00000000.1`
- Multi-tissue RNA-seq annotation data: NGDC `CRA025166`
