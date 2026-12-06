library(data.table)
library(ggplot2)
library(dplyr)
library(patchwork)

# ==============================================================================
# 1. 路径配置
# ==============================================================================
CLEAN_PHENO <- "/data/zhao_data/artical/kaijiangDuck_phenotypes_cleaned_18traits.tsv"
PHENO_19    <- "/data/zhao_data/artical/pheno_19.txt"
GP_DIR      <- "/data/zhao_data/artical/JAS/genetic_params"
H2_FILE     <- file.path(GP_DIR, "h2_summary.tsv")
RGRP_FILE   <- file.path(GP_DIR, "rg_rp_summary_with_agr.tsv")

# ==============================================================================
# 2. 12 个性状的标准顺序与显示名称
# ==============================================================================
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

# ==============================================================================
# 3. 绘制 Figure 1A（42.44% 最新版）
# ==============================================================================
df_clean  <- fread(CLEAN_PHENO, data.table = FALSE)
skel_cols <- c("BodyLength", "KeelLength", "ChestDepth", "ChestWidth", "ShankLength")
df_pca    <- na.omit(df_clean[, skel_cols])
pca_res   <- prcomp(df_pca, center = TRUE, scale. = TRUE)

var_exp  <- (pca_res$sdev[1]^2 / sum(pca_res$sdev^2)) * 100
loadings <- pca_res$rotation[, 1]
if (sum(loadings) < 0) loadings <- -loadings

df_fig1A <- data.frame(
  Trait = factor(
    c("Body\nlength", "Keel\nlength", "Chest\ndepth", "Chest\nwidth", "Shank\nlength"),
    levels = c("Body\nlength", "Keel\nlength", "Chest\ndepth", "Chest\nwidth", "Shank\nlength")
  ),
  Loading = as.numeric(loadings)
)

p_A <- ggplot(df_fig1A, aes(x = Trait, y = Loading)) +
  geom_col(width = 0.62, fill = "#4A89DC", color = "grey30", linewidth = 0.45) +
  geom_text(
    aes(label = sprintf("%.3f", Loading)),
    vjust = -0.5, size = 3.5, fontface = "bold", color = "black"
  ) +
  scale_y_continuous(
    limits = c(0, 0.62),
    breaks = seq(0, 0.6, by = 0.2),
    expand = expansion(mult = c(0.02, 0.05))
  ) +
  labs(
    x = NULL,
    y = sprintf("PC1 loading (%.2f%% variance)", var_exp)
  ) +
  theme_classic(base_size = 11) +
  theme(
    axis.text.x = element_text(color = "black", size = 9.5, lineheight = 0.9),
    axis.text.y = element_text(color = "black", size = 9.5),
    axis.title.y = element_text(color = "black", size = 10.5, face = "bold")
  )

# ==============================================================================
# 4. 读取 h2_summary.tsv 与 rg_rp_summary_with_agr.tsv 构建 Figure 1B
# ==============================================================================
h2_df <- fread(H2_FILE, data.table = FALSE)
h2_df$trait <- fix_name(h2_df$trait)
h2_vec <- setNames(as.numeric(h2_df$h2), h2_df$trait)[raw_traits]

rgrp_df <- fread(RGRP_FILE, data.table = FALSE)
rgrp_df$t1 <- fix_name(rgrp_df$t1)
rgrp_df$t2 <- fix_name(rgrp_df$t2)

# 读取 pheno_19.txt 作为 rp 的兜底（防止某些未收敛配对缺 rp）
ph19 <- fread(PHENO_19, data.table = FALSE)

# 打印异常/边界配对供核对
cat("=== 非收敛 / 退化 / 边界配对质控列表 ===\n")
rgrp_df <- rgrp_df %>%
  mutate(
    is_degenerate = is.na(rg) | is.na(rg_se) | rg_se > 5 |
                    (!is.na(h2_a) & h2_a < 1e-4) | (!is.na(h2_b) & h2_b < 1e-4) |
                    (!is.na(status) & status == "NC")
  )
print(rgrp_df %>%
        filter(is_degenerate | abs(rg) >= 0.99) %>%
        select(t1, t2, rg, rg_se, h2_a, h2_b, status, is_degenerate))

# 构建 12×12 网格
grid_df <- expand.grid(i = seq_along(raw_traits), j = seq_along(raw_traits))

res_list <- lapply(seq_len(nrow(grid_df)), function(k) {
  i <- grid_df$i[k]; j <- grid_df$j[k]
  tr_i <- raw_traits[i]; tr_j <- raw_traits[j]
  
  if (i == j) {
    val <- h2_vec[tr_i]
    return(data.frame(i = i, j = j, num_val = val, label = sprintf("[%.2f]", val), stringsAsFactors = FALSE))
  }
  
  hit <- rgrp_df[(rgrp_df$t1 == tr_i & rgrp_df$t2 == tr_j) |
                 (rgrp_df$t1 == tr_j & rgrp_df$t2 == tr_i), , drop = FALSE]
  
  if (i < j) {
    # 上三角：遗传相关 rg
    if (nrow(hit) == 0 || hit$is_degenerate[1]) {
      return(data.frame(i = i, j = j, num_val = NA_real_, label = "NC", stringsAsFactors = FALSE))
    }
    val <- as.numeric(hit$rg[1])
    if (val >= 0.99) {
      return(data.frame(i = i, j = j, num_val = min(val, 1.0), label = "\u22650.99", stringsAsFactors = FALSE))
    } else if (val <= -0.99) {
      return(data.frame(i = i, j = j, num_val = max(val, -1.0), label = "\u2264-0.99", stringsAsFactors = FALSE))
    } else {
      return(data.frame(i = i, j = j, num_val = val, label = sprintf("%.2f", ifelse(abs(val) < 0.005, 0, val)), stringsAsFactors = FALSE))
    }
  } else {
    # 下三角：表型相关 rp
    val <- if (nrow(hit) > 0 && !is.na(hit$rp[1])) as.numeric(hit$rp[1]) else NA_real_
    if (is.na(val) && tr_i %in% names(ph19) && tr_j %in% names(ph19)) {
      val <- cor(ph19[[tr_i]], ph19[[tr_j]], use = "pairwise.complete.obs")
    }
    return(data.frame(i = i, j = j, num_val = val, label = sprintf("%.2f", ifelse(abs(val) < 0.005, 0, val)), stringsAsFactors = FALSE))
  }
})

df_fig1B <- bind_rows(res_list) %>%
  mutate(
    text_col = ifelse(!is.na(num_val) & abs(num_val) >= 0.62, "white", "black"),
    Row_disp = factor(display_traits[i], levels = rev(display_traits)),
    Col_disp = factor(display_traits[j], levels = display_traits)
  )

# ==============================================================================
# 5. 绘制 Figure 1B 并拼图导出
# ==============================================================================
p_B <- ggplot(df_fig1B, aes(x = Col_disp, y = Row_disp, fill = num_val)) +
  geom_tile(color = "white", linewidth = 0.8) +
  geom_text(aes(label = label, color = text_col), size = 3.1, fontface = "bold") +
  scale_color_identity() +
  scale_fill_gradient2(
    low = "#3B6FB6", mid = "white", high = "#B2182B",
    midpoint = 0, limits = c(-1, 1),
    breaks = c(-1.0, -0.5, 0.0, 0.5, 1.0),
    labels = c("-1.0", "-0.5", "0.0", "0.5", "1.0"),
    na.value = "grey55",
    name = expression(r[g] / r[p] / h^2)
  ) +
  coord_fixed() +
  labs(x = NULL, y = NULL) +
  theme_minimal(base_size = 11) +
  theme(
    panel.grid = element_blank(),
    axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1, color = "black", size = 9.5),
    axis.text.y = element_text(color = "black", size = 9.5),
    legend.title = element_text(size = 10, face = "bold"),
    legend.text  = element_text(size = 8.5),
    legend.key.height = unit(0.9, "cm"),
    legend.key.width  = unit(0.45, "cm")
  )

p_combined <- p_A + p_B +
  plot_layout(widths = c(1, 1.55)) +
  plot_annotation(tag_levels = "A") &
  theme(plot.tag = element_text(size = 14, face = "bold"))

out_png <- file.path(GP_DIR, "Figure1_updated.png")
out_pdf <- file.path(GP_DIR, "Figure1_updated.pdf")

ggsave(out_png, p_combined, width = 11.0, height = 6.0, dpi = 600)
if (capabilities("cairo")) {
  ggsave(out_pdf, p_combined, width = 11.0, height = 6.0, device = cairo_pdf)
} else {
  ggsave(out_pdf, p_combined, width = 11.0, height = 6.0)
}
cat("\n绘图完成！输出文件:\n ", out_png, "\n ", out_pdf, "\n")
