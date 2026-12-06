#cd /data/zhao_data/artical/JAS
#Rscript - <<'REOF'
#library(data.table)
#raw <- fread("/data/zhao_data/artical/kaijiangDuck.pheno.tsv", header=TRUE,
#             na.strings=c("NA","#N/A",""))
#names(raw)[1:2] <- c("TubeID","IID")
#raw[, FID := IID]
#skel <- c("BodyLength","KeelLength","ChestDepth","ChestWidth","ShankLength")
#
## 3σ 剔除
#for(col in c("D48", skel)){
#  x <- suppressWarnings(as.numeric(raw[[col]]))
#  m <- mean(x,na.rm=TRUE); s <- sd(x,na.rm=TRUE)
#  x[!is.na(x) & abs(x-m) > 3*s] <- NA
#  raw[[col]] <- x
#}
#cat(sprintf("D48 非缺失: %d\n", sum(!is.na(raw$D48))))
#
## OLS 残差
#for(s in skel){
#  ok <- !is.na(raw[[s]]) & !is.na(raw$D48)
#  fit <- lm(raw[[s]][ok] ~ raw$D48[ok])
#  r <- rep(NA_real_, nrow(raw)); r[ok] <- residuals(fit)
#  raw[[paste0("r_",s)]] <- r
#}
#
## Allometric 残差
#for(s in skel){
#  ok <- !is.na(raw[[s]]) & !is.na(raw$D48) & raw[[s]]>0 & raw$D48>0
#  fit <- lm(log(raw[[s]][ok]) ~ log(raw$D48[ok]))
#  r <- rep(NA_real_, nrow(raw)); r[ok] <- residuals(fit)
#  raw[[paste0("a_",s)]] <- r
#}
#
## PCA + INT（分两次显式写，不用 for-in-list）
#rank_int <- function(x){
#  ok<-!is.na(x); n<-sum(ok); if(n<2) return(x)
#  r<-rank(x[ok],ties.method="average")
#  x[ok]<-qnorm((r-0.375)/(n+1-0.75)); x
#}
#
## OLS 校正 PC1
#rcols <- paste0("r_",skel)
#cc1 <- complete.cases(raw[, ..rcols])
#z1 <- scale(raw[cc1, ..rcols])
#pr1 <- prcomp(z1, center=FALSE, scale.=FALSE)
#l1 <- pr1$rotation[,1]; if(sum(l1)<0) l1 <- -l1
#v1 <- rep(NA_real_, nrow(raw)); v1[cc1] <- as.numeric(z1 %*% l1)
#raw[, adjPC1_ols := rank_int(v1)]
#cat(sprintf("OLS: N=%d, var=%.2f%%\n", sum(cc1), 100*summary(pr1)$importance[2,1]))
#
## Allometric 校正 PC1
#acols <- paste0("a_",skel)
#cc2 <- complete.cases(raw[, ..acols])
#z2 <- scale(raw[cc2, ..acols])
#pr2 <- prcomp(z2, center=FALSE, scale.=FALSE)
#l2 <- pr2$rotation[,1]; if(sum(l2)<0) l2 <- -l2
#v2 <- rep(NA_real_, nrow(raw)); v2[cc2] <- as.numeric(z2 %*% l2)
#raw[, adjPC1_allom := rank_int(v2)]
#cat(sprintf("Allometric: N=%d, var=%.2f%%\n", sum(cc2), 100*summary(pr2)$importance[2,1]))
#
#out <- raw[!is.na(FID), .(FID, IID, adjPC1_ols, adjPC1_allom)]
#fwrite(out, "pheno_adjusted.txt", sep="\t", na="NA")
#cat(sprintf("pheno_adjusted.txt: %d 个体\n", nrow(out)))
#REOF

GCTA=$(command -v gcta64 || command -v gcta)
DENSE=/data/zhao_data/duck_gwas/duck_glnexus/duck_grm_pruned_tmp
PFX=/data/zhao_data/duck_gwas/duck_glnexus/347.dp3.gq20.miss50.maf0.05.miss0.1.autosomes.sex
COVS=/data/zhao_data/artical/cov_sex.txt
COVP=/data/zhao_data/artical/cov_pca3.txt

for item in "adjPC1_ols:1" "adjPC1_allom:2"; do
  T=${item%%:*}; C=${item##*:}
  echo "=== [MLMA] $T $(date +%H:%M:%S) ==="
  $GCTA --bfile $PFX --mlma --autosome-num 39 \
    --grm $DENSE --pheno pheno_adjusted.txt --mpheno $C \
    --covar $COVS --qcovar $COVP \
    --maf 0.05 --thread-num 16 \
    --out out_final/adjusted_mlma/$T 2>&1 | tail -2
  [ -f out_final/adjusted_mlma/$T.mlma ] && echo "[OK] $T" || echo "[FAIL] $T"
done
