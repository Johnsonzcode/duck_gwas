library(ggplot2)

# 1. 严格来自 DeepTMHMM gff3 的 12 个跨膜螺旋坐标
tms <- data.frame(
  id    = paste0("TM", 1:12),
  start = c(40, 67, 89, 110, 141, 187, 236, 296, 367, 393, 421, 439),
  end   = c(58, 82, 101, 130, 158, 203, 250, 313, 387, 407, 435, 454),
  x     = 1:12
)
tms$label_pos <- paste0(tms$start, "-", tms$end)

# 2. 相邻跨膜螺旋之间的 11 个环（奇数→偶数在胞外 y>=2，偶数→奇数在胞内 y<=0）
loops_meta <- data.frame(
  k    = 1:11,
  side = ifelse(1:11 %% 2 == 1, "extra", "intra"),
  dh   = c(0.55, -0.45, 0.55, -0.60, 1.35, -1.50, 2.05, -2.25, 0.42, -0.70, 0.35),
  txt  = c("59-66", "83-88", "102-109", "131-140", "159-186",
           "204-235", "251-295", "314-366", "388-392", "408-420", "436-438")
)

t_seq <- seq(0, 1, length.out = 60)
loop_pts <- do.call(rbind, lapply(seq_len(nrow(loops_meta)), function(m) {
  k <- loops_meta$k[m]
  y0 <- ifelse(loops_meta$side[m] == "extra", 2.0, 0.0)
  data.frame(
    loop_id = k,
    x = k + t_seq,
    y = y0 + loops_meta$dh[m] * sin(pi * t_seq)
  )
}))

# N 端（胞内 1-39）与 C 端连接段（胞内 455-465）
nterm_df <- data.frame(
  x = c(0.30, 0.45, 0.70, 1.00),
  y = c(-1.35, -1.55, -1.10, 0.00)
)
cterm_link <- data.frame(
  x = c(12.00, 12.20, 12.45),
  y = c(0.00, -0.65, -0.85)
)

# 3. 绘制矢量拓扑图
p <- ggplot() +
  # 脂质双分子层背景
  annotate("rect", xmin = 0.15, xmax = 14.3, ymin = 0, ymax = 2,
           fill = "#F4A582", alpha = 0.45) +
  annotate("segment", x = 0.15, xend = 14.3, y = 2, yend = 2, linewidth = 0.8, color = "grey20") +
  annotate("segment", x = 0.15, xend = 14.3, y = 0, yend = 0, linewidth = 0.8, color = "grey20") +
  annotate("text", x = 0.22, y = 2.25, label = "Extracellular", hjust = 0, size = 3.8, fontface = "bold", color = "grey25") +
  annotate("text", x = 0.22, y = -0.25, label = "Intracellular", hjust = 0, size = 3.8, fontface = "bold", color = "grey25") +

  # 胞外/胞内环与 N/C 端连线
  geom_path(data = loop_pts, aes(x = x, y = y, group = loop_id), linewidth = 0.85, color = "grey25") +
  geom_path(data = nterm_df, aes(x = x, y = y), linewidth = 0.85, color = "grey25") +
  geom_path(data = cterm_link, aes(x = x, y = y), linewidth = 0.85, color = "grey25") +

  # N 端标注
  annotate("point", x = 0.30, y = -1.35, size = 2.6, color = "#4393C3") +
  annotate("text", x = 0.30, y = -1.65, label = "H2N (1-39)", size = 3.1, fontface = "bold", color = "grey20") +

  # 12 个跨膜螺旋（蓝色圆角质感矩形）
  geom_rect(data = tms,
            aes(xmin = x - 0.33, xmax = x + 0.33, ymin = -0.04, ymax = 2.04),
            fill = "#3B6FB6", color = "#1D3F72", linewidth = 0.55) +
  geom_text(data = tms, aes(x = x, y = 1.25, label = id),
            color = "white", size = 3.4, fontface = "bold") +
  geom_text(data = tms, aes(x = x, y = 0.72, label = label_pos),
            color = "#E8F1F8", size = 2.35, fontface = "bold") +

  # 标出长环残基范围与胞外 N282 糖基化位点
  annotate("text", x = 5.5, y = 3.55, label = "159-186", size = 2.7, color = "grey30") +
  annotate("text", x = 6.5, y = -1.72, label = "204-235", size = 2.7, color = "grey30") +
  annotate("text", x = 7.5, y = 4.25, label = "251-295", size = 2.7, color = "grey30") +
  annotate("text", x = 8.5, y = -2.47, label = "314-366", size = 2.7, color = "grey30") +
  annotate("point", x = 7.75, y = 3.98, shape = 18, size = 3.8, color = "#238B45") +
  annotate("text", x = 8.05, y = 3.98, label = "N282 (N-glyco)", hjust = 0,
           size = 2.9, fontface = "bold", color = "#238B45") +

  # 胞内 C 端 STAS 结构域（橙色模块 466-597）
  annotate("rect", xmin = 12.45, xmax = 14.15, ymin = -1.55, ymax = -0.35,
           fill = "#F39C12", color = "#A04000", linewidth = 0.7) +
  annotate("text", x = 13.30, y = -0.82, label = "STAS domain", color = "white", size = 3.6, fontface = "bold") +
  annotate("text", x = 13.30, y = -1.22, label = "(466-597 aa)", color = "#FEF5E7", size = 2.9, fontface = "bold") +
  annotate("text", x = 13.30, y = -1.82, label = "-COOH (597)", size = 3.1, fontface = "bold", color = "grey20") +

  labs(title = "Predicted transmembrane topology of Kaijiang Sheldrake duck SLC26A11 (597 aa)") +
  coord_cartesian(xlim = c(0.0, 14.4), ylim = c(-2.7, 4.6)) +
  theme_void(base_size = 12) +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold", size = 13, margin = margin(b = 8)),
    plot.margin = margin(10, 12, 10, 12)
  )

ggsave("figures/FigureS3_SLC26A11_topology.pdf", p, width = 12.5, height = 5.8, device = cairo_pdf)
ggsave("figures/FigureS3_SLC26A11_topology.png", p, width = 12.5, height = 5.8, dpi = 600)
cat("[OK] 已生成高清 12 次跨膜拓扑图:\n  figures/FigureS3_SLC26A11_topology.pdf\n  figures/FigureS3_SLC26A11_topology.png\n")
