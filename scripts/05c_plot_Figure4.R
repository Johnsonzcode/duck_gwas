library(data.table)
suppressPackageStartupMessages({library(ggplot2); library(patchwork)})
theme_set(theme_classic(base_size=12) +
          theme(plot.title=element_text(face="bold", size=11.5)))

# ============ A: 同源保守性（原 H 图，移到最前） ============
sp <- c("Human","Mouse","Lizard","Finch","Chicken","Kaijiang duck")
idm <- matrix(c(100,82.85,65.80,65.30,64.94,65.18,
               82.85,100,62.74,62.61,65.68,66.49,
               65.80,62.74,100,68.33,70.70,71.94,
               65.30,62.61,68.33,100,76.91,79.47,
               64.94,65.68,70.70,76.91,100,84.82,
               65.18,66.49,71.94,79.47,84.82,100), nrow=6, byrow=TRUE,
             dimnames=list(sp,sp))
idf <- as.data.table(reshape2::melt(idm))
setnames(idf, c("sp1","sp2","ident"))
idf[, sp1 := factor(sp1, levels=rev(sp))]
idf[, sp2 := factor(sp2, levels=sp)]
pA_cons <- ggplot(idf, aes(x=sp2, y=sp1, fill=ident)) +
  geom_tile(color="white", linewidth=0.5) +
  geom_text(aes(label=sprintf("%.1f",ident)), size=2.8,
            color=ifelse(idf$ident>75,"white","grey20")) +
  scale_fill_gradient(low="#D1E5F0", high="#2166AC", limits=c(60,100), name="% identity") +
  labs(title="SLC26A11 ortholog conservation", x="", y="") +
  theme(axis.text.x=element_text(size=8.5, angle=40, hjust=1),
        axis.text.y=element_text(size=8.5),
        legend.text=element_text(size=8), legend.title=element_text(size=8.5))

# ============ B: 组织表达 TPM（修复堆叠问题，改为个体并排柱状图） ============
tpm <- data.table(sample=c("D1-XY","D1-XZ","D2-GZ","D3-GZ","D3-XZ"),
                  tissue=c("Blood","Heart","Liver","Liver","Heart"),
                  TPM=c(1.13,5.53,5.67,6.65,6.83))
tpm[, tissue := factor(tissue, levels=c("Liver","Heart","Blood"))]
tpm[, sample := factor(sample, levels=c("D2-GZ","D3-GZ","D1-XZ","D3-XZ","D1-XY"))]

pB_expr <- ggplot(tpm, aes(x=tissue, y=TPM, fill=tissue, group=sample)) +
  geom_col(width=0.58, position=position_dodge(width=0.65), color="grey30", linewidth=0.4) +
  geom_text(aes(label=sprintf("%s\n(%.2f)", sample, TPM)),
            position=position_dodge(width=0.65), vjust=-0.35, size=2.6,
            color="grey20", lineheight=0.85) +
  scale_fill_manual(values=c(Liver="#4393C3",Heart="#92C5DE",Blood="#F4A582"), guide="none") +
  labs(title="SLC26A11 expression (TPM)", x="", y="TPM") +
  coord_cartesian(ylim=c(0, 8.5)) +
  theme(axis.text=element_text(size=10))

# ============ C: Intron 7 剪接（原 C 图） ============
ex <- data.table(exon=c("E6","E7","E8","E9","E10"),
                 s=c(918717,919075,919435,919714,920029),
                 e=c(918892,919147,919485,919774,920084))
junc <- data.table(from=c(918892,919147,919485,919774),
                   to=c(919075,919435,919714,920029),
                   reads=c(65,88,79,77),
                   intr=c("int6","int7","int8","int9"))
dep <- fread("locus_evidence/rnaseq/region_depth_bins.tsv")
setnames(dep, c("pos","depth"))
dep[, kb := pos]

pC_splice <- ggplot() +
  geom_area(data=dep, aes(x=kb, y=-0.35 - depth/max(dep$depth)*1.8),
            fill="#C6DBEF", alpha=0.8, color=NA) +
  geom_segment(aes(x=918600,xend=920150,y=0,yend=0), color="grey70", linewidth=0.5) +
  geom_rect(data=ex, aes(xmin=s,xmax=e,ymin=-0.09,ymax=0.09), fill="#4575B4", color=NA) +
  geom_text(data=ex, aes(x=(s+e)/2,y=0.2,label=exon), size=2.6, color="grey40") +
  geom_vline(xintercept=919202, color="purple", linetype=2, linewidth=0.7) +
  geom_curve(data=junc, aes(x=from,xend=to,y=0.09,yend=0.09,color=intr,linewidth=reads),
             curvature=-0.4, show.legend=FALSE) +
  scale_color_manual(values=c(int6="#7FB2D9",int7="#B2182B",int8="#7FB2D9",int9="#7FB2D9")) +
  scale_linewidth(range=c(0.5,2), guide="none") +
  geom_text(data=junc, aes(x=(from+to)/2, y=0.55, label=reads), size=2.9, color="grey20") +
  annotate("text", x=919400, y=-1.6, size=2.8, color="grey25",
           label="RNA-seq coverage (5 samples, pooled)") +
  annotate("text", x=919750, y=0.95, size=2.8, color="#8A0F0F", fontface=3,
           label="c.949+55G>A | intron retention: 0 reads\n(sole junction: annotated, constitutive)") +
  coord_cartesian(xlim=c(918600,920150), ylim=c(-2.4,1.2)) +
  scale_y_continuous(breaks=NULL) +
  labs(title="Intron 7: constitutive splicing (no retention detected)",
       x="Chr19 position (bp)", y="") +
  theme(axis.text=element_text(size=9))

# ============ D: G4 结构破坏（原 D 图） ============
win <- "AGGGAGGGGGGGGGGGATGCAAGGGGCTGGGGGGGCTGGGGGCATTGCTCTTCCCATGGGG"
bases <- strsplit(win,"")[[1]]
gdt <- data.table(pos=rep(1:61,2),
                  allele=rep(c("G (reference)","A (alternate)"), each=61),
                  isG=c(bases=="G", bases=="G"))
gdt[allele=="A (alternate)" & pos==31, isG := FALSE]
gdt[, allele := factor(allele, levels=c("G (reference)","A (alternate)"))]
pD_g4 <- ggplot(gdt, aes(x=pos, y=allele, fill=isG)) +
  geom_tile(color=NA) +
  scale_fill_manual(values=c("TRUE"="#B2182B","FALSE"="#E8F1F8"), guide="none") +
  annotate("point", x=31, y=2, shape=18, size=3.2, color="purple") +
  annotate("text", x=63.5, y=1, label="167", size=3.8, fontface="bold", hjust=0, color="#8A0F0F") +
  annotate("text", x=63.5, y=2, label="132", size=3.8, fontface="bold", hjust=0, color="#8A0F0F") +
  annotate("text", x=63.5, y=0.8, label="G4 score", size=2.6, hjust=0, color="grey30") +
  annotate("text", x=31, y=2.48, label="G>A", size=2.9, color="purple", fontface="bold") +
  coord_cartesian(xlim=c(0,76), clip="off") +
  labs(title="G-quadruplex at lead variant (pqsfinder)", x="61-bp window", y="") +
  theme(axis.text=element_text(size=8.5))

# ============ E: 局部多位点基因型 G4 评分（原 E 图） ============
hap <- fread("locus_evidence/haplotype_G4_v2.tsv", colClasses=list(character="hap"))
hap[, leadgrp := factor(ifelse(lead_geno==0,"GG (reference)","GA/AA (alt)"),
                        levels=c("GA/AA (alt)","GG (reference)"))]
n_alt_vec <- sapply(strsplit(hap$hap, ""), function(d) sum(as.integer(d) > 0))
hap[, n_alt := n_alt_vec]
hap[, lab := sprintf("%s (%s-lead, %dALT, n=%d)",
                     hap, ifelse(lead_geno==0, "G", "A"), n_alt, n)]
hap <- hap[order(region_G4_total, lead_geno)]
hap[, hap_lab := factor(lab, levels=lab)]

pE_hap <- ggplot(hap, aes(x=region_G4_total, y=hap_lab, color=leadgrp)) +
  geom_segment(aes(x=1500, xend=region_G4_total, yend=hap_lab), color="grey75", linewidth=0.5) +
  geom_point(aes(size=n), alpha=0.9) +
  scale_color_manual(values=c("GG (reference)"="#B2182B","GA/AA (alt)"="#4393C3"),
                     name="Lead genotype") +
  scale_size_continuous(range=c(2.2,5.8), name="n") +
  geom_vline(xintercept=c(1508, 1528, 1543, 1563), linetype=3, color="grey60", linewidth=0.35) +
  labs(title="Regional G4 potential by local genotype",
       x="Regional G4 total score (1.67-kb window)", y=NULL) +
  coord_cartesian(xlim=c(1498,1578)) +
  theme(axis.text.y=element_text(size=7.5),
        legend.position="top",
        legend.text=element_text(size=7.5),
        legend.title=element_text(size=8),
        panel.grid.major.x=element_line(color="grey90", linewidth=0.3))

# ============ F: FIMO 转录因子重塑（原 F 图） ============
mot <- data.table(
  motif = c("KLF8","PATZ1","EGR4","ZNF460","PRDM9",
            "KLF17","MAZ","ZNF281","ZNF148","ZNF610"),
  ref   = c(9.78, 9.36, 9.78, 13.40, 15.09, 9.05, 0, 0, 0, 0),
  alt   = c(0, 0, 0, 5.66, 12.04, 12.43, 12.71, 15.21, 12.39, 10.78),
  class = c(rep("Disrupted / weakened",5), rep("Created / strengthened",5)))
mot[, motif := factor(motif, levels=rev(motif))]

pF_motif <- ggplot(mot, aes(x=ref, xend=alt, y=motif)) +
  geom_segment(aes(color=class), linewidth=0.9, show.legend=FALSE) +
  geom_point(aes(x=ref, color=class), size=2.5, shape=16) +
  geom_point(aes(x=alt, color=class), size=2.5, shape=17) +
  scale_color_manual(values=c("Disrupted / weakened"="#B2182B",
                              "Created / strengthened"="#4393C3")) +
  geom_vline(xintercept=0, color="grey70", linewidth=0.4) +
  annotate("text", x=5.6, y=10.6, size=2.4, color="grey25",
           label="Circle = ref score; Triangle = alt score\n(score 0 = site absent)") +
  labs(title="Allele-specific TF motif remodeling (FIMO)",
       x="FIMO motif score", y=NULL) +
  coord_cartesian(xlim=c(-0.8, 16.5), ylim=c(0.4, 11.4), clip="off") +
  theme(axis.text=element_text(size=8.5), legend.position="none")

# ============ G: 只画 Δ>0 的 6 个 lead 位点（删掉 7 个 0 柱子） ============
pqs <- fread("locus_evidence/lead_variants_pqs_screen.tsv")
pqs_nz <- pqs[delta > 0][order(-delta)]
pqs_nz[, lab := SNP]
pqs_nz[SNP=="19_919202_G_A",      lab := "SLC26A11\n(19:919202)"]
pqs_nz[SNP=="5_57014626_G_A",     lab := "near BDNF\n(5:57014626)"]
pqs_nz[SNP=="28_439305_C_T",      lab := "HXB3\n(28:439305)"]
pqs_nz[SNP=="4_32553465_C_G",     lab := "CNO6L\n(4:32553465)"]
pqs_nz[SNP=="14_13142867_G_GAGA", lab := "PCDH1\n(14:13142867)"]
pqs_nz[SNP=="20_5415550_C_T",     lab := "DPH1\n(20:5415550)"]
pqs_nz[, lab := factor(lab, levels=lab)]
pqs_nz[, grp := ifelse(SNP=="19_919202_G_A","lead", ifelse(delta>=20,"otherG4","low"))]

pG_screen <- ggplot(pqs_nz, aes(x=lab, y=delta, fill=grp)) +
  geom_col(width=0.62, color="grey30", linewidth=0.35) +
  scale_fill_manual(values=c(lead="#B2182B",otherG4="#F4A582",low="#C6DBEF"), guide="none") +
  geom_text(aes(label=delta), vjust=-0.4, size=3.0, fontface="bold", color="grey20") +
  coord_cartesian(ylim=c(0, max(pqs_nz$delta)*1.16)) +
  labs(title="G4 disruption across lead variants (Δ > 0)",
       x="", y="Δ pqsfinder score (REF − ALT)") +
  theme(axis.text.x=element_text(size=8, angle=32, hjust=1))

# ============ 2 + 2 + 3 组合导出 ============
row1 <- (pA_cons | pB_expr)
row2 <- (pC_splice | pD_g4)
row3 <- (pE_hap | pF_motif | pG_screen) + plot_layout(widths=c(1.15, 0.95, 0.90))

p_final <- row1 / row2 / row3 +
  plot_layout(heights=c(1.0, 1.0, 1.15)) +
  plot_annotation(tag_levels="A", theme=theme(plot.margin=margin(8,8,8,8))) &
  theme(plot.tag=element_text(size=14, face="bold"))

ggsave("figures/Figure4_evidence_updated.pdf", p_final,
       width=15, height=12.5, units="in", device=cairo_pdf, dpi=300)
ggsave("figures/Figure4_evidence_updated.png", p_final,
       width=15, height=12.5, units="in", dpi=300)
cat("[OK] figures/Figure4_evidence_updated.pdf / .png\n")
