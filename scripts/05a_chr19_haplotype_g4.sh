cd /data/zhao_data/artical/JAS
samtools faidx genome/duck_genome_num.fasta 19:918186-919855 \
  > locus_evidence/hap_window2.fa

Rscript - <<'REOF'
library(data.table)
suppressPackageStartupMessages({library(pqsfinder); library(Biostrings)})

# 列序 = .raw 文件顺序（按坐标排序）
core <- list(   # 依次对应单倍型串的第1~6位
  list(id="19_918386_C_A", pos=918386, ref="C", alt="A"),
  list(id="19_918389_G_A", pos=918389, ref="G", alt="A"),
  list(id="19_918485_C_T", pos=918485, ref="C", alt="T"),
  list(id="19_918522_C_T", pos=918522, ref="C", alt="T"),
  list(id="19_919202_G_A", pos=919202, ref="G", alt="A"),   # lead = 第5位
  list(id="19_919755_G_A", pos=919755, ref="G", alt="A")
)
LEAD_DIGIT <- 5
s <- 918186; e <- 919855
ref_seq <- toupper(as.character(readDNAStringSet("locus_evidence/hap_window2.fa")[[1]]))
cat(sprintf("窗口 %d-%d 长 %d\n", s, e, nchar(ref_seq)))

# REF 校验（这次必须全部 OK）
for(k in seq_along(core)){
  v <- core[[k]]; off <- v$pos - s + 1
  ok <- substr(ref_seq, off, off) == v$ref
  cat(sprintf("  %s off=%d REF=%s %s\n", v$id, off, v$ref, ifelse(ok,"OK","MISMATCH")))
  if(!ok) stop("REF 校验失败，终止")
}

haps <- list("000021"=34, "000012"=23, "000011"=20, "111111"=16,
             "000022"=15, "111110"=13, "000002"=10, "111010"=10,
             "000020"=9, "110111"=9, "222200"=9, "221200"=8)

lead_off <- 919202 - s + 1
res <- list()
for(h in names(haps)){
  chars <- strsplit(h, "")[[1]]
  seq <- ref_seq
  n_sub <- 0
  for(k in seq_along(core)){
    if(chars[k] %in% c("1","2")){
      v <- core[[k]]; off <- v$pos - s + 1
      seq <- paste0(substr(seq,1,off-1), v$alt, substr(seq,off+1,nchar(seq)))
      n_sub <- n_sub + 1
    }
  }
  f <- pqsfinder(DNAString(seq), min_score=20)
  n <- length(f)
  # ① lead 重叠 G4 分数（几何决定，应只有 167/132 两档）
  lead_score <- 0
  if(n>0) for(j in seq_len(n))
    if(start(f)[j] <= lead_off && end(f)[j] >= lead_off)
      lead_score <- max(lead_score, score(f)[j])
  # ② 区域整体 G4 图景（总结构数 + 总分）
  total_score <- if(n>0) sum(score(f)) else 0
  lead_state <- as.integer(chars[LEAD_DIGIT])
  res[[length(res)+1]] <- data.table(
    hap=h, n=haps[[h]],
    lead_geno=lead_state,        # 0=GG, 1=GA, 2=AA
    lead_G4=lead_score,          # 层面①：lead-G4
    region_G4_count=n, region_G4_total=round(total_score)  # 层面②：区域组合
  )
  cat(sprintf("  %-8s n=%2d lead_geno=%d: leadG4=%3.0f  区域G4数=%2d 总分=%4.0f\n",
      h, haps[[h]], lead_state, lead_score, n, total_score))
}
out <- rbindlist(res)
fwrite(out, "locus_evidence/haplotype_G4_v2.tsv", sep="\t")

cat("\n=== 判读 ===\n")
cat("① lead-G4 按 lead 基因型分层（预期：GG→167, GA/AA→132，纯几何）：\n")
print(out[, .(lead_G4_mean=mean(lead_G4)), by=lead_geno])
cat("\n② 区域 G4 总分是否受组合影响（各 haplotype 间有无差异）：\n")
print(out[order(-region_G4_total), .(hap, n, lead_geno, region_G4_count, region_G4_total)])
REOF
