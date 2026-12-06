cd /data/zhao_data/artical/JAS
Rscript - <<'REOF'
library(data.table)

# 读基因型（6 核心位点，--recode A 剂量）
g <- fread("locus_evidence/slc_region_geno.raw", header=TRUE)
snp_cols_raw <- names(g)[7:ncol(g)]
names(g)[7:ncol(g)] <- sub('_[ACGT]+$','', snp_cols_raw)
# 列序（按坐标）：918386 918389 918485 918522 919202(lead) 919755
core <- c("19_918386_C_A","19_918389_G_A","19_918485_C_T",
          "19_918522_C_T","19_919202_G_A","19_919755_G_A")
core <- intersect(core, names(g))
G <- as.matrix(g[, ..core])
rownames(G) <- g$IID

# lead 基因型 + 上游 ALT 总剂量（除 lead 外 5 个位点的剂量和）
lead_g <- G[, "19_919202_G_A"]
up_alt <- rowSums(G[, setdiff(core, "19_919202_G_A")], na.rm=TRUE)

# 分组：lead 基因型 × 上游 ALT 层次（0 / 1-4 / 5-10）
alt_tier <- cut(up_alt, c(-0.5, 0.5, 4.5, 10),
               labels=c("0 ALT","1-4 ALT","5-10 ALT"))
grp <- interaction(alt_tier, factor(lead_g, levels=0:2, labels=c("GG","GA","AA")))

# 表型（原始值）
raw <- fread("/data/zhao_data/artical/kaijiangDuck.pheno.tsv", header=TRUE,
             na.strings=c("NA","#N/A",""))
setnames(raw, c("ID","IID"), c("TubeID","IID"))
raw[, FID := IID]
x <- suppressWarnings(as.numeric(raw$D48)); m<-mean(x,na.rm=TRUE); s<-sd(x,na.rm=TRUE)
x[!is.na(x) & abs(x-m)>3*s] <- NA; raw$D48 <- x
set(raw, NULL, "AGR_7_48", (as.numeric(raw$D48)-as.numeric(raw$D7))/41)
xa <- raw$AGR_7_48; ma<-mean(xa,na.rm=TRUE); sa<-sd(xa,na.rm=TRUE)
raw[!is.na(AGR_7_48) & abs(AGR_7_48-ma)>3*sa, AGR_7_48 := NA]
ph <- raw[, .(IID, AGR_7_48, D48)]

d <- data.table(IID=rownames(G), lead_g=lead_g, up_alt=up_alt,
                alt_tier=alt_tier, grp=grp)
d <- merge(d, ph, by="IID")

# ===== 各组描述 + 检验 =====
cat("=== 分组统计 ===\n")
print(d[, .(n=.N,
            AGR_mean=round(mean(AGR_7_48,na.rm=TRUE),2),
            D48_mean=round(mean(D48,na.rm=TRUE),0)),
         by=.(lead_g, alt_tier)][order(lead_g, alt_tier)])

cat("\n=== 关键检验 1a：GG 组内，1-4ALT vs 5-10ALT ===\n")
print(wilcox.test(d[lead_g==0 & up_alt<=4]$AGR_7_48,
                  d[lead_g==0 & up_alt>=5]$AGR_7_48))
print(wilcox.test(d[lead_g==0 & up_alt<=4]$D48,
                  d[lead_g==0 & up_alt>=5]$D48))

cat("\n=== 关键检验 1b：GA+AA 合并组内，1-4ALT vs 5-10ALT ===\n")
print(wilcox.test(d[lead_g>0 & up_alt<=4]$AGR_7_48,
                  d[lead_g>0 & up_alt>=5]$AGR_7_48))
print(wilcox.test(d[lead_g>0 & up_alt<=4]$D48,
                  d[lead_g>0 & up_alt>=5]$D48))

cat("\n=== 关键检验 2：ALT-lead 组内，低ALT(<=4) vs 高ALT(>=5) ===\n")
print(wilcox.test(d[lead_g>0 & up_alt<=4]$AGR_7_48,
                  d[lead_g>0 & up_alt>=5]$AGR_7_48))
print(wilcox.test(d[lead_g>0 & up_alt<=4]$D48,
                  d[lead_g>0 & up_alt>=5]$D48))

cat("\n=== 关键检验 3：整体剂量关系（线性模型，ALT 总数为协变量） ===\n")
m1 <- lm(AGR_7_48 ~ lead_g + up_alt, data=d)
print(summary(m1)$coefficients)
cat(sprintf("lead_g 效应 Beta=%.3f (P=%.3g)；up_alt 效应 Beta=%.3f (P=%.3g)\n",
    coef(m1)[2], summary(m1)$coefficients[2,4],
    coef(m1)[3], summary(m1)$coefficients[3,4]))
REOF
