library(data.table)
library(Biostrings)
library(pqsfinder)

set.seed(2026)
FA_FILE   <- "/data/zhao_data/artical/JAS/genome/duck_genome_num.fasta"
GFF_FILE  <- "/data/zhao_data/artical/JAS/gff_9col.gff"
MLMA_FILE <- "/data/zhao_data/artical/JAS/out_final/main_mlma/AGR_7_48.mlma"
T2_FILE   <- "/data/zhao_data/artical/JAS/tables/Table2_final.tsv"
PQS_LEAD  <- "/data/zhao_data/artical/JAS/locus_evidence/lead_variants_pqs_screen.tsv"

fa <- readDNAStringSet(FA_FILE)
names(fa) <- sub("\\s.*$", "", names(fa))
g <- fread(GFF_FILE, header=FALSE, sep="\t", quote="", fill=TRUE)
g <- g[!is.na(V3) & V3 == "gene" & !is.na(V4), .(CHR=as.character(V1), START=as.numeric(V4), END=as.numeric(V5))]
setkey(g, CHR, START, END)

t2 <- fread(T2_FILE)
t2_u <- unique(t2[, .(SNP, CHR=as.character(CHR), POS=as.numeric(POS), Freq_effect, Within, REF_genome, ALT_genome)])
pqs_l <- fread(PQS_LEAD)
leads <- merge(t2_u, pqs_l[, .(SNP, score_ref, score_alt, delta)], by="SNP")
leads[, maf := pmin(Freq_effect, 1 - Freq_effect)]
leads[, is_in := (Within == "yes")]

get_sub_class <- function(r, a) {
  r <- toupper(r); a <- toupper(a)
  if (nchar(r)!=1 || nchar(a)!=1) return("INDEL_or_other")
  pair <- paste0(r, ">", a)
  if (pair %in% c("G>A","C>T","A>G","T>C")) "Ti" else "Tv"
}
leads[, sub_cls := mapply(get_sub_class, REF_genome, ALT_genome)]
leads[, ref_gc := toupper(REF_genome) %in% c("G","C")]

get_gc1k <- function(chr_c, pos) {
  if (!(chr_c %in% names(fa))) return(NA_real_)
  chlen <- length(fa[[chr_c]])
  if (pos <= 500 || pos + 500 > chlen) return(NA_real_)
  s1k <- as.character(subseq(fa[[chr_c]], pos - 500, pos + 500))
  if (grepl("N", s1k)) return(NA_real_)
  b <- strsplit(toupper(s1k), "")[[1]]
  mean(b %in% c("G", "C"))
}
leads[, gc1k := mapply(get_gc1k, CHR, POS)]

dt <- fread(MLMA_FILE, select=c("Chr","SNP","bp","A1","A2","Freq","p"))
dt <- dt[nchar(A1)==1 & nchar(A2)==1 & p > 0.05 & Freq >= 0.05 & Freq <= 0.95]
cand <- dt[sample(.N, min(.N, 250000))]
cand[, `:=`(CHR=as.character(Chr), START=as.numeric(bp), END=as.numeric(bp), maf=pmin(Freq, 1-Freq))]
ov <- foverlaps(cand, g, by.x=c("CHR","START","END"), by.y=c("CHR","START","END"), type="within", mult="first", nomatch=NA)
cand[, is_in := !is.na(ov$START)]
cand[, gc1k := mapply(get_gc1k, CHR, bp)]
cand <- cand[!is.na(gc1k)]

score_one <- function(chr_c, pos, a1, a2) {
  chlen <- length(fa[[chr_c]])
  if (pos <= 31 || pos + 30 > chlen) return(NULL)
  s61 <- as.character(subseq(fa[[chr_c]], pos - 30, pos + 30))
  if (grepl("N", s61)) return(NULL)
  rb <- substr(s61, 31, 31)
  if (toupper(a1) == rb) alt <- toupper(a2) else if (toupper(a2) == rb) alt <- toupper(a1) else return(NULL)
  s_alt <- paste0(substr(s61, 1, 30), alt, substr(s61, 32, 61))
  p1 <- pqsfinder(DNAString(s61),   min_score=20, verbose=FALSE)
  p2 <- pqsfinder(DNAString(s_alt), min_score=20, verbose=FALSE)
  sc1 <- if (length(p1) > 0) max(score(p1)) else 0
  sc2 <- if (length(p2) > 0) max(score(p2)) else 0
  data.table(sc_ref=sc1, sc_alt=sc2, diff_signed=sc1-sc2, diff_abs=abs(sc1-sc2),
             ref_gc=(rb %in% c("G","C")), sub_cls=ifelse(paste0(rb,">",alt) %in% c("G>A","C>T","A>G","T>C"), "Ti", "Tv"))
}

# 预先给候选池计算中心 REF 碱基类型以支持精确匹配 ref_gc 和 Ti/Tv
get_ref_alt <- function(chr_c, pos, a1, a2) {
  chlen <- length(fa[[chr_c]])
  if (pos <= 31 || pos + 30 > chlen) return(c(NA_character_, NA_character_))
  rb <- as.character(subseq(fa[[chr_c]], pos, pos))
  if (toupper(a1) == rb) c(rb, toupper(a2)) else if (toupper(a2) == rb) c(rb, toupper(a1)) else c(NA_character_, NA_character_)
}
ra <- t(mapply(get_ref_alt, cand$CHR, cand$bp, cand$A1, cand$A2))
cand[, `:=`(REF_b = ra[,1], ALT_b = ra[,2])]
cand <- cand[!is.na(REF_b)]
cand[, ref_gc := (REF_b %in% c("G","C"))]
cand[, sub_cls := ifelse(paste0(REF_b,">",ALT_b) %in% c("G>A","C>T","A>G","T>C"), "Ti", "Tv")]

ctrl_list <- vector("list", nrow(leads))
for (i in seq_len(nrow(leads))) {
  ld <- leads[i]
  if (ld$sub_cls == "INDEL_or_other") {
    pool <- cand[is_in == ld$is_in & abs(maf - ld$maf) <= 0.05 & ref_gc == ld$ref_gc & !(SNP %in% leads$SNP)]
  } else {
    pool <- cand[is_in == ld$is_in & abs(maf - ld$maf) <= 0.05 & ref_gc == ld$ref_gc & sub_cls == ld$sub_cls & !(SNP %in% leads$SNP)]
  }
  pool[, gc_diff := abs(gc1k - ld$gc1k)]
  setorder(pool, gc_diff)
  picked <- pool[1:min(120, .N)]
  res_i <- rbindlist(lapply(seq_len(nrow(picked)), function(r) {
    out <- score_one(picked$CHR[r], picked$bp[r], picked$A1[r], picked$A2[r])
    if (!is.null(out)) out[, gc1k := picked$gc1k[r]]
    out
  }))
  res_i <- res_i[1:min(100, nrow(res_i))]
  res_i[, lead_idx := i]
  ctrl_list[[i]] <- res_i
}
ctrls <- rbindlist(ctrl_list)
n_c <- nrow(ctrls)
c_red <- sum(ctrls$diff_signed > 0)
c_abs <- sum(ctrls$diff_abs > 0)

perm_res <- replicate(10000, {
  sub_idx <- sapply(1:nrow(leads), function(i) sample(which(ctrls$lead_idx == i), 1))
  c(sum(ctrls$diff_signed[sub_idx] > 0), sum(ctrls$diff_abs[sub_idx] > 0))
})

ft_red <- fisher.test(matrix(c(6, 7, c_red, n_c - c_red), 2))
ft_abs <- fisher.test(matrix(c(6, 7, c_abs, n_c - c_abs), 2))
cat(sprintf("\n=== 终极严格匹配结果（匹配 基因区 + MAF + 1kb-GC + REF是否为G/C + 转换/颠换; N=%d）===\n", n_c))
cat(sprintf("1-kb GC%% 验证: Lead = %.1f%% vs 对照 = %.1f%%\n", 100*mean(leads$gc1k), 100*mean(ctrls$gc1k)))
cat(sprintf("严格单向 G4 评分下降 (REF > ALT): Lead = 6/13 (46.2%%) vs 对照 = %d/%d (%.1f%%) | OR = %.2f | Fisher P = %.4g | 置换 P = %.4g\n",
            c_red, n_c, 100*c_red/n_c, ft_red$estimate, ft_red$p.value, (sum(perm_res[1,] >= 6) + 1) / 10001))
cat(sprintf("任意方向 G4 评分改变 (|Δ| > 0):  Lead = 6/13 (46.2%%) vs 对照 = %d/%d (%.1f%%) | OR = %.2f | Fisher P = %.4g | 置换 P = %.4g\n",
            c_abs, n_c, 100*c_abs/n_c, ft_abs$estimate, ft_abs$p.value, (sum(perm_res[2,] >= 6) + 1) / 10001))
