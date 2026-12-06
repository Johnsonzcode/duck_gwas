Rscript - <<'REOF'
library(data.table)
OUT <- "/data/zhao_data/artical/JAS/genetic_params"
traits <- c("D7","D20","D35","D48","BodyLength","KeelLength","ChestDepth",
            "ChestWidth","ShankLength","ShankCirc","Skeletal_PC1")

# 通用解析：fread 直接读 hsq（两列表 + 值 + SE）
read_hsq <- function(f){
  if(!file.exists(f) || file.size(f) < 20) return(NULL)
  d <- tryCatch(fread(f, header=TRUE), error=function(e) NULL)
  if(is.null(d) || nrow(d)==0) return(NULL)
  setnames(d, tolower(names(d)))
  get_row <- function(key){
    i <- which(d[[1]] == key)
    if(length(i)==0) return(c(NA_real_, NA_real_))
    c(suppressWarnings(as.numeric(d$variance[i[1]])),
      suppressWarnings(as.numeric(d$se[i[1]])))
  }
  list(
    h2 = get_row("V(G)/Vp"),
    h2_tr1 = get_row("V(G)/Vp_tr1"),
    h2_tr2 = get_row("V(G)/Vp_tr2"),
    rg = get_row("rG")
  )
}

# ---- 单性状 h² ----
h2_tab <- rbindlist(lapply(c(traits, "AGR_7_48"), function(t){
  x <- read_hsq(file.path(OUT, paste0("h2_", t, ".hsq")))
  data.table(trait=t,
             h2=if(is.null(x)) NA else x$h2[1],
             se=if(is.null(x)) NA else x$h2[2])
}))
h2_tab[, lo := h2 - 1.96*se][, hi := h2 + 1.96*se]
setorder(h2_tab, trait)
fwrite(h2_tab, file.path(OUT, "h2_summary.tsv"), sep="\t")
cat("=== 单性状 h² ===\n")
print(h2_tab)

# ---- 双性状 ----
pt <- rbindlist(lapply(seq_along(traits), function(i){
  rbindlist(lapply((i+1):length(traits), function(j){
    if(j > length(traits)) return(NULL)
    a <- traits[i]; b <- traits[j]
    x <- read_hsq(file.path(OUT, paste0("rg_", a, "_", b, ".hsq")))
    nc <- read_hsq(file.path(OUT, paste0("rgnc_", a, "_", b, ".hsq")))
    data.table(t1=a, t2=b,
               rg = if(is.null(x)) NA else x$rg[1],
               rg_se = if(is.null(x)) NA else x$rg[2],
               h2_a = if(is.null(x)) NA else x$h2_tr1[1],
               h2_b = if(is.null(x)) NA else x$h2_tr2[1],
               rg_nc = if(is.null(nc)) NA else nc$rg[1])
  }))
}))
# r_p
ph <- fread("/data/zhao_data/artical/pheno_19.txt")
pt[, rp := NA_real_][, n_cc := NA_integer_]
for(k in seq_len(nrow(pt))){
  cc <- complete.cases(ph[[pt$t1[k]]], ph[[pt$t2[k]]])
  if(sum(cc) >= 10){
    tt <- cor.test(ph[[pt$t1[k]]][cc], ph[[pt$t2[k]]][cc])
    set(pt, k, "rp", unname(tt$estimate)); set(pt, k, "n_cc", sum(cc))
  }
}
pt[, p := 2*pnorm(-abs(rg/rg_se))]
pt[, lo := tanh(atanh(rg) - 1.96/sqrt(n_cc-3))]
pt[, hi := tanh(atanh(rg) + 1.96/sqrt(n_cc-3))]
pt[, status := fifelse(is.na(rg), "NC",
               fifelse(abs(rg) >= 0.999, "boundary",
               fifelse(!is.na(rg_nc) & abs(rg - rg_nc) > 0.3, "constrain_differ", "OK")))]
setorder(pt, t1, t2)
fwrite(pt, file.path(OUT, "rg_rp_summary.tsv"), sep="\t")
cat("\n=== 双性状汇总 ===\n")
print(pt[, .(t1, t2, rg=round(rg,3), rg_se=round(rg_se,3),
              rp=round(rp,3), p=signif(p,3), status)])
cat(sprintf("\nOK=%d  boundary=%d  NC=%d  constrain_differ=%d\n",
    sum(pt$status=="OK"), sum(pt$status=="boundary"),
    sum(pt$status=="NC"), sum(pt$status=="constrain_differ")))

# ---- 核心配对 ----
ag <- read_hsq(file.path(OUT, "rg_AGR748_D48.hsq"))
if(!is.null(ag)) cat(sprintf("\n核心配对 rg(AGR_7_48, D48) = %.3f (SE=%.3f)\n", ag$rg[1], ag$rg[2]))
agn <- read_hsq(file.path(OUT, "rg_AGR748_D48_nocon.hsq"))
if(!is.null(agn)) cat(sprintf("非约束版 rg = %.3f\n", agn$rg[1]))
REOF
