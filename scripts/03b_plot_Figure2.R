library(data.table)
library(ggplot2)
library(patchwork)
library(grid)

set.seed(42)

use_ggrastr <- requireNamespace("ggrastr", quietly = TRUE)
use_png     <- requireNamespace("png", quietly = TRUE)
cat(sprintf("渲染模式: %s\n",
            if (use_ggrastr) "ggrastr (真混合矢量+300dpi栅格)"
            else if (use_png) "内置Cairo透明PNG+矢量框架 (真混合矢量+300dpi栅格)"
            else "渐变平滑抽稀矢量 (建议 conda install -c conda-forge r-ggrastr 以获最佳体积)"))

GWAS   <- "/data/zhao_data/artical/JAS/out_final/main_mlma"
traits <- c("D7", "D48", "Skeletal_PC1", "AGR_7_48")
P_GW   <- 7.04e-8
P_SUG  <- 1.41e-6
cpal   <- c("#B2182B", "#4393C3", "#EF6548", "#08519C")

make_trait_row <- function(t) {
  cat("正在读取与绘图:", t, "...\n")
  d <- fread(file.path(GWAS, paste0(t, ".mlma")), select = c("Chr", "SNP", "bp", "p"), header = TRUE)
  setnames(d, tolower(names(d)))
  d[, chr_num := suppressWarnings(as.integer(chr))]
  d <- d[!is.na(chr_num) & !is.na(p) & p > 0 & p <= 1]
  d[, logp := -log10(p)]
  setorder(d, chr_num, bp)
  d[, idx := .I]
  n_total <- nrow(d)

  # 1. 全量计算 λGC 与染色体中心刻度
  L  <- median(qchisq(1 - d$p, 1), na.rm = TRUE) / qchisq(0.5, 1)
  cm <- d[, .(center = mean(idx)), by = chr_num][order(chr_num)]
  show_chrs <- c(1:14, seq(16, max(cm$chr_num), by = 2))
  cm[, lab := ifelse(chr_num %in% show_chrs, as.character(chr_num), "")]

  sig  <- d[p < P_SUG][order(p)]
  lead <- if (nrow(sig) > 0) sig[1] else NULL

  xmin_p <- -n_total * 0.012
  xmax_p <-  n_total * 1.012
  ymax   <- max(9.2, max(d$logp) * 1.15)

  # 2. 散点层准备：真栅格模式下保留足够高密度，消除任何接缝
  if (use_ggrastr || use_png) {
    d_hi <- d[logp >= 1.5, .(chr_num, idx, logp)]
    d_lo <- d[logp <  1.5, .(chr_num, idx, logp)]
    if (nrow(d_lo) > 600000) d_lo <- d_lo[sample(.N, 600000)]
    d_plot <- rbind(d_lo, d_hi)
  } else {
    # 无栅格包兜底：用渐变概率平滑抽稀（彻底避免阶跃水平线）
    keep_prob <- ifelse(d$logp >= 1.8, 1.0, 0.008 + 0.04 * (d$logp / 1.8)^2)
    d_plot <- d[runif(.N) < keep_prob, .(chr_num, idx, logp)]
  }
  d_plot[, col_grp := factor((chr_num - 1) %% 4 + 1)]
  d_plot[, col_hex := cpal[as.integer(col_grp)]]

  p_man <- ggplot() +
    scale_x_continuous(breaks = cm$center, labels = cm$lab) +
    scale_y_continuous(breaks = seq(0, floor(ymax), by = 2)) +
    coord_cartesian(xlim = c(xmin_p, xmax_p), ylim = c(0, ymax), expand = FALSE) +
    labs(title = t, x = "Chromosome", y = expression(-log[10](P))) +
    theme_bw(base_size = 11) +
    theme(
      panel.grid = element_blank(),
      plot.title = element_text(hjust = 0.5, face = "bold", size = 13),
      axis.text.x = element_text(size = 7.5, color = "black"),
      axis.text.y = element_text(size = 9.5, color = "black")
    )

  if (use_ggrastr) {
    p_man <- p_man +
      ggrastr::rasterise(
        geom_point(data = d_plot, aes(x = idx, y = logp, color = col_grp),
                   size = 0.42, alpha = 0.9),
        dpi = 300
      ) +
      scale_color_manual(values = cpal, guide = "none")
  } else if (use_png) {
    tmp_png <- tempfile(fileext = ".png")
    png(tmp_png, width = 9.8, height = 3.2, units = "in", res = 300, bg = "transparent", type = "cairo")
    par(mar = c(0, 0, 0, 0), oma = c(0, 0, 0, 0), xaxs = "i", yaxs = "i")
    plot.new()
    plot.window(xlim = c(xmin_p, xmax_p), ylim = c(0, ymax))
    points(d_plot$idx, d_plot$logp, pch = 16, cex = 0.42, col = d_plot$col_hex)
    dev.off()
    img <- png::readPNG(tmp_png)
    unlink(tmp_png)
    p_man <- p_man +
      annotation_custom(rasterGrob(img, width = unit(1, "npc"), height = unit(1, "npc")),
                        xmin = -Inf, xmax = Inf, ymin = -Inf, ymax = Inf)
  } else {
    p_man <- p_man +
      geom_point(data = d_plot, aes(x = idx, y = logp, color = col_grp), size = 0.42, alpha = 0.9) +
      scale_color_manual(values = cpal, guide = "none")
  }

  # 矢量层叠加：阈值线、Lead SNP 红三角与标签
  p_man <- p_man +
    geom_hline(yintercept = -log10(P_GW),  color = "#E31A1C", linewidth = 0.7) +
    geom_hline(yintercept = -log10(P_SUG), color = "#377EB8", linetype = 2, linewidth = 0.55)

  if (!is.null(lead)) {
    is_right <- lead$idx > n_total * 0.72
    p_man <- p_man +
      geom_point(data = lead, aes(x = idx, y = logp),
                 shape = 17, size = 3.2, color = "#E31A1C") +
      annotate("text",
               x = lead$idx + ifelse(is_right, -n_total * 0.015, n_total * 0.015),
               y = lead$logp + 0.42,
               label = lead$snp,
               hjust = ifelse(is_right, 1, 0),
               size = 3.1, fontface = "bold", color = "#B2182B")
  }

  # 3. QQ 图（保留前 10,000 极值 + 尾部对数抽样，保证顶部真实）
  p_sorted <- sort(d$p)
  tail_n   <- min(10000L, n_total)
  idx_keep <- unique(c(
    seq_len(tail_n),
    round(exp(seq(log(tail_n + 1L), log(n_total), length.out = 2500L)))
  ))
  idx_keep <- idx_keep[idx_keep >= 1 & idx_keep <= n_total]
  qq_df <- data.frame(
    exp = -log10((idx_keep - 0.5) / n_total),
    obs = -log10(p_sorted[idx_keep])
  )
  # 去重低区重叠点
  qq_hi <- qq_df[qq_df$obs >= 2.0, ]
  qq_lo <- qq_df[qq_df$obs <  2.0, ]
  qq_lo <- qq_lo[!duplicated(data.frame(round(qq_lo$exp, 2), round(qq_lo$obs, 2))), ]
  qq_df <- rbind(qq_hi, qq_lo)
  qq_max <- max(c(qq_df$exp, qq_df$obs), na.rm = TRUE)

  pts_qq <- geom_point(data = qq_df, aes(x = exp, y = obs),
                       size = 0.65, color = "grey20", alpha = 0.75)
  if (use_ggrastr) pts_qq <- ggrastr::rasterise(pts_qq, dpi = 300)

  p_qq <- ggplot() +
    geom_abline(slope = 1, intercept = 0, color = "#E31A1C", linewidth = 0.75) +
    pts_qq +
    annotate("text", x = qq_max * 0.08, y = qq_max * 0.92,
             label = sprintf("lambda = %.3f", L), hjust = 0, size = 3.8, fontface = "bold") +
    coord_cartesian(xlim = c(0, qq_max * 1.03), ylim = c(0, qq_max * 1.05), expand = FALSE) +
    labs(title = t, x = expression(Expected~~-log[10](P)), y = expression(Observed~~-log[10](P))) +
    theme_bw(base_size = 11) +
    theme(
      panel.grid = element_blank(),
      plot.title = element_text(hjust = 0.5, face = "bold", size = 13),
      axis.text  = element_text(size = 9, color = "black")
    )

  list(man = p_man, qq = p_qq)
}

rows <- lapply(traits, make_trait_row)
p_all <- wrap_plots(
  rows[[1]]$man, rows[[1]]$qq,
  rows[[2]]$man, rows[[2]]$qq,
  rows[[3]]$man, rows[[3]]$qq,
  rows[[4]]$man, rows[[4]]$qq,
  ncol = 2, widths = c(3.1, 1.0)
)

dir.create("figures", showWarnings = FALSE)
out_pdf <- "figures/Figure2_GWAS.pdf"
out_png <- "figures/Figure2_GWAS.png"
ggsave(out_pdf, p_all, width = 13.5, height = 13.5, device = cairo_pdf)
ggsave(out_png, p_all, width = 13.5, height = 13.5, dpi = 300)

cat(sprintf("\n[OK] PDF = %.2f MB | PNG = %.2f MB\n",
            file.size(out_pdf) / 1024^2,
            file.size(out_png) / 1024^2))
