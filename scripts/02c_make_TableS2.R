library(data.table)
library(dplyr)

GP_DIR    <- "/data/zhao_data/artical/JAS/genetic_params"
H2_FILE   <- file.path(GP_DIR, "h2_summary.tsv")
RGRP_FILE <- file.path(GP_DIR, "rg_rp_summary_with_agr.tsv")
PHENO_19  <- "/data/zhao_data/artical/pheno_19.txt"

raw_traits <- c(
  "D7", "D20", "D35", "D48", "AGR_7_48",
  "BodyLength", "KeelLength", "ChestDepth", "ChestWidth", "ShankLength", "ShankCirc",
  "Skeletal_PC1"
)

display_traits <- c(
  "D7", "D20", "D35", "D48", "AGR_7_48",
  "Body length", "Keel length", "Chest depth", "Chest width", "Shank length", "Shank circ",
  "Skeletal_PC1"
)

fix_name <- function(x) {
  x <- trimws(as.character(x))
  ifelse(x == "AGR748", "AGR_7_48", x)
}

fmt_num <- function(x) {
  x <- round(x, 2)
  x[abs(x) < 0.005] <- 0
  sprintf("%.2f", x)
}

# 读取数据
h2_df <- fread(H2_FILE, data.table = FALSE)
h2_df$trait <- fix_name(h2_df$trait)
rownames(h2_df) <- h2_df$trait

rgrp_df <- fread(RGRP_FILE, data.table = FALSE) %>%
  mutate(
    t1 = fix_name(t1),
    t2 = fix_name(t2),
    is_degenerate = is.na(rg) | is.na(rg_se) | rg_se > 5 |
                    (!is.na(h2_a) & h2_a < 1e-4) | (!is.na(h2_b) & h2_b < 1e-4) |
                    (!is.na(status) & status == "NC")
  )

ph19 <- fread(PHENO_19, data.table = FALSE)

n <- length(raw_traits)
mat_out <- matrix("", nrow = n, ncol = n, dimnames = list(display_traits, display_traits))

for (i in seq_len(n)) {
  for (j in seq_len(n)) {
    tr_i <- raw_traits[i]
    tr_j <- raw_traits[j]
    
    if (i == j) {
      # 对角线：h² ± SE（带方括号，与 Figure 1B 一致）
      h2_v <- h2_df[tr_i, "h2"]
      se_v <- h2_df[tr_i, "se"]
      mat_out[i, j] <- sprintf("[%s ± %s]", fmt_num(h2_v), fmt_num(se_v))
    } else {
      hit <- rgrp_df[(rgrp_df$t1 == tr_i & rgrp_df$t2 == tr_j) |
                     (rgrp_df$t1 == tr_j & rgrp_df$t2 == tr_i), , drop = FALSE]
      if (i < j) {
        # 上三角：rg ± SE（与 Figure 1B 一致）
        if (nrow(hit) == 0 || hit$is_degenerate[1]) {
          mat_out[i, j] <- "NC"
        } else {
          rg_v <- as.numeric(hit$rg[1])
          se_v <- as.numeric(hit$rg_se[1])
          if (rg_v >= 0.99) {
            mat_out[i, j] <- "\u22650.99"
          } else if (rg_v <= -0.99) {
            mat_out[i, j] <- "\u2264-0.99"
          } else {
            mat_out[i, j] <- sprintf("%s ± %s", fmt_num(rg_v), fmt_num(se_v))
          }
        }
      } else {
        # 下三角：rp（与 Figure 1B 一致）
        rp_v <- if (nrow(hit) > 0 && !is.na(hit$rp[1])) as.numeric(hit$rp[1]) else NA_real_
        if (is.na(rp_v) && tr_i %in% names(ph19) && tr_j %in% names(ph19)) {
          rp_v <- cor(ph19[[tr_i]], ph19[[tr_j]], use = "pairwise.complete.obs")
        }
        mat_out[i, j] <- fmt_num(rp_v)
      }
    }
  }
}

out_df <- cbind(Trait = display_traits, as.data.frame(mat_out, stringsAsFactors = FALSE))

# 导出带 UTF-8 BOM 的 CSV（Windows/Mac Excel 直接打开不乱码）和 TSV
out_csv <- file.path(GP_DIR, "Table_S2_updated.csv")
con <- file(out_csv, open = "wb")
writeBin(charToRaw("\xEF\xBB\xBF"), con)
write.csv(out_df, con, row.names = FALSE)
close(con)

out_tsv <- file.path(GP_DIR, "Table_S2_updated.tsv")
fwrite(out_df, out_tsv, sep = "\t")

cat("已生成新版 Table S2:\n ", out_csv, "\n ", out_tsv, "\n")
