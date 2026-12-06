library(data.table)
library(ggplot2)
library(patchwork)

set.seed(2026)

use_ggrastr <- requireNamespace("ggrastr", quietly = TRUE)
cat(sprintf("栅格化模式: %s\n",
            ifelse(use_ggrastr, "ggrastr 混合矢量+300dpi栅格", "无ggrastr，自动启用像素网格去重")))

ADJ_DIR <- "/data/zhao_data/artical/JAS/out_final/adjusted_mlma"
OUT_DIR <- "/data/zhao_data/artical/JAS/figures"
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

P_GW  <- 7.04e-8
P_SUG <- 1.41e-6
chr_cols <- c("#B2182B", "#4393C3", "#EF6548", "#08519C")

make_gwas_panels <- function(mlma_file, trait_title) {
  cat(sprintf("正在读取 %s ...\n", basename(mlma_file)))
  dt <- fread(mlma_file, select = c("Chr", "SNP", "bp", "p"), showProgress = FALSE)
  dt[, chr_num := suppressWarnings(as.numeric(Chr))]
  dt[, bp := as.numeric(bp)]
  dt[, p  := as.numeric(p)]
  dt <- dt[!is.na(chr_num) & !is.na(bp) & !is.na(p) & p > 0 & p <= 1]
  setorder(dt, chr_num, bp)

  # 1. 基于全部 ~1635万 变异精确计算 λGC
  chisq <- qchisq(1 - dt$p, df = 1)
  lambda_gc <- median(chisq, na.rm = TRUE) / qchisq(0.5, df = 1)
  cat(sprintf("  [%s] 总变异数 = %d, lambda_GC = %.3f\n",
              trait_title, nrow(dt), lambda_gc))

  # 2. 计算曼哈顿图累积坐标
  chr_info <- dt[, .(chr_len = max(bp)), by = chr_num][order(chr_num)]
  chr_info[, tot := cumsum(chr_len) - chr_len]
  dt <- merge(dt, chr_info[, .(chr_num, tot)], by = "chr_num")
  dt[, bp_cum := bp + tot]
  dt[, logp := -log10(p)]

  axis_df <- dt[, .(center = (min(bp_cum) + max(bp_cum)) / 2), by = chr_num][order(chr_num)]
  show_chrs <- c(1:14, seq(16, max(axis_df$chr_num), by = 2))
  axis_df[, lab := ifelse(chr_num %in% show_chrs, as.character(chr_num), "")]

  lead_row <- dt[which.min(p)][1]
  chr4_row <- dt[chr_num == 4 & bp == 54400815][1]

  # 3. 精简重叠散点
  dt_sig <- dt[logp >= 2.5 | (chr_num == 4 & bp == 54400815)]
  dt_bg  <- dt[logp < 2.5]
  if (use_ggrastr) {
    if (nrow(dt_bg) > 250000) dt_bg <- dt_bg[sample(.N, 250000)]
  } else {
    # 按染色体与像素网格去重（X轴分1200格，Y轴按0.04分格，重叠点每格只留1个）
    max_bp <- max(dt$bp_cum)
    dt_bg[, `:=`(xb = round(bp_cum / (max_bp / 1200)), yb = round(logp / 0.04))]
    dt_bg <- dt_bg[!duplicated(dt_bg[, .(chr_num, xb, yb)])]
    dt_bg[, `:=`(xb = NULL, yb = NULL)]
  }
  dt_plot <- rbind(dt_bg, dt_sig)
  dt_plot[, col_grp := factor(((chr_num - 1) %% 4) + 1)]
  cat(sprintf("  [%s] 曼哈顿图实际绘制点数 = %d\n", trait_title, nrow(dt_plot)))

  ymax <- max(8.5, max(dt_plot$logp, na.rm = TRUE) + 1.2)
  pts_man <- geom_point(size = 0.45, alpha = 0.85)
  if (use_ggrastr) pts_man <- ggrastr::rasterise(pts_man, dpi = 300)

  p_man <- ggplot(dt_plot, aes(x = bp_cum, y = logp, color = col_grp)) +
    pts_man +
    scale_color_manual(values = chr_cols, guide = "none") +
    geom_hline(yintercept = -log10(P_GW),  color = "#E31A1C", linewidth = 0.65) +
    geom_hline(yintercept = -log10(P_SUG), color = "#377EB8", linetype = 2, linewidth = 0.55) +
    geom_point(data = lead_row, aes(x = bp_cum, y = logp),
               inherit.aes = FALSE, shape = 17, size = 3.2, color = "#E31A1C") +
    annotate("text", x = lead_row$bp_cum + 1.5e7, y = lead_row$logp + 0.35,
             label = "2_62977945_G>C", size = 3.0, fontface = "bold", color = "#B2182B", hjust = 0) +
    geom_point(data = chr4_row, aes(x = bp_cum, y = logp),
               inherit.aes = FALSE, shape = 18, size = 3.6, color = "#6A3D9A") +
    annotate("segment",
             x = chr4_row$bp_cum, xend = chr4_row$bp_cum,
             y = 4.2, yend = chr4_row$logp + 0.25,
             arrow = arrow(length = unit(0.15, "cm")), color = "#6A3D9A", linewidth = 0.5) +
    annotate("text", x = chr4_row$bp_cum, y = 4.45,
             label = sprintf("4_54400815_A>G\n(P = %.3f)", chr4_row$p),
             size = 2.7, fontface = "bold", color = "#6A3D9A", lineheight = 0.9) +
    scale_x_continuous(breaks = axis_df$center, labels = axis_df$lab, expand = c(0.015, 0.015)) +
    scale_y_continuous(limits = c(0, ymax), breaks = seq(0, floor(ymax), by = 2), expand = c(0.02, 0)) +
    labs(title = trait_title, x = "Chromosome", y = expression(-log[10](P))) +
    theme_bw(base_size = 10.5) +
    theme(
      panel.grid = element_blank(),
      plot.title = element_text(hjust = 0.5, face = "bold", size = 12),
      axis.text.x = element_text(size = 7.5, color = "black"),
      axis.text.y = element_text(size = 9, color = "black")
    )

  # 4. 构建 QQ 图（精简低位重叠点）
  n_tot <- nrow(dt)
  p_sorted <- sort(dt$p)
  tail_n <- min(10000L, n_tot)
  idx_keep <- unique(c(
    seq_len(tail_n),
    round(exp(seq(log(tail_n + 1L), log(n_tot), length.out = 2000L)))
  ))
  idx_keep <- idx_keep[idx_keep >= 1 & idx_keep <= n_tot]
  qq_df <- data.frame(
    exp = -log10((idx_keep - 0.5) / n_tot),
    obs = -log10(p_sorted[idx_keep])
  )
  if (!use_ggrastr) {
    qq_hi <- qq_df[qq_df$obs >= 2.5, ]
    qq_lo <- qq_df[qq_df$obs < 2.5, ]
    qq_lo <- qq_lo[!duplicated(data.frame(round(qq_lo$exp, 2), round(qq_lo$obs, 2))), ]
    qq_df <- rbind(qq_hi, qq_lo)
  }
  qq_max <- max(c(qq_df$exp, qq_df$obs), na.rm = TRUE)

  pts_qq <- geom_point(size = 0.65, color = "grey25", alpha = 0.8)
  if (use_ggrastr) pts_qq <- ggrastr::rasterise(pts_qq, dpi = 300)

  p_qq <- ggplot(qq_df, aes(x = exp, y = obs)) +
    geom_abline(slope = 1, intercept = 0, color = "#E31A1C", linewidth = 0.7) +
    pts_qq +
    annotate("text", x = qq_max * 0.08, y = qq_max * 0.92,
             label = sprintf("lambda = %.3f", lambda_gc),
             hjust = 0, size = 3.5, fontface = "bold") +
    labs(title = trait_title,
         x = expression(Expected~~-log[10](P)),
         y = expression(Observed~~-log[10](P))) +
    theme_bw(base_size = 10.5) +
    theme(
      panel.grid = element_blank(),
      plot.title = element_text(hjust = 0.5, face = "bold", size = 12),
      axis.text  = element_text(size = 8.5, color = "black")
    )

  list(man = p_man, qq = p_qq, lambda = lambda_gc)
}

res_ols   <- make_gwas_panels(file.path(ADJ_DIR, "adjPC1_ols.mlma"),   "adjPC1_ols")
res_allom <- make_gwas_panels(file.path(ADJ_DIR, "adjPC1_allom.mlma"), "adjPC1_allom")

p_sup <- wrap_plots(
  res_ols$man, res_ols$qq,
  res_allom$man, res_allom$qq,
  ncol = 2, widths = c(3.2, 1.0)
)

out_png <- file.path(OUT_DIR, "FigureS_adjPC1_GWAS.png")
out_pdf <- file.path(OUT_DIR, "FigureS_adjPC1_GWAS.pdf")
ggsave(out_png, p_sup, width = 13.0, height = 7.2, dpi = 300)
ggsave(out_pdf, p_sup, width = 13.0, height = 7.2, device = cairo_pdf)

cat(sprintf("\n[OK] 文件大小: PNG = %.2f MB | PDF = %.2f MB\n",
            file.size(out_png)/1024^2, file.size(out_pdf)/1024^2))
