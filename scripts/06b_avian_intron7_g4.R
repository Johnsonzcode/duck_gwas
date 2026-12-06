#!/usr/bin/env Rscript
# Extraction of homologous SLC26A11 intron 7 across avian orthologs and G4 scoring
library(Biostrings)
library(pwalign)
library(pqsfinder)
library(data.table)

REF_FASTA <- "/data/zhao_data/artical/JAS/genome/duck_genome_num.fasta"
ORTHO_FA  <- "gene.fna"  # NCBI Orthologs genomic FASTA for avian SLC26A11

fa_duck <- readDNAStringSet(REF_FASTA)
names(fa_duck) <- sub("\\s.*$", "", names(fa_duck))
qE7 <- subseq(fa_duck[["19"]], 919075, 919147) # Exon 7 anchor (73 bp)
qE8 <- subseq(fa_duck[["19"]], 919435, 919485) # Exon 8 anchor (51 bp)

g4h_max <- function(seq_str, w = 25L) {
  b <- strsplit(toupper(seq_str), "")[[1]]
  r <- rle(b)
  sc <- sapply(seq_along(r$values), function(k) {
    v <- r$values[k]; len <- min(r$lengths[k], 4L)
    if (v == "G") len else if (v == "C") -len else 0
  })
  vec <- rep(sc, times = r$lengths)
  if (length(vec) < w) return(mean(vec))
  cs <- c(0, cumsum(vec))
  max((cs[(w + 1):length(cs)] - cs[1:(length(cs) - w)]) / w)
}

birds <- readDNAStringSet(ORTHO_FA)
birds <- birds[width(birds) <= 100000]

res <- rbindlist(lapply(names(birds), function(nm) {
  s_f <- birds[[nm]]; s_r <- reverseComplement(s_f)
  af <- pwalign::pairwiseAlignment(qE7, s_f, type = "local")
  ar <- pwalign::pairwiseAlignment(qE7, s_r, type = "local")
  if (pwalign::score(af) >= pwalign::score(ar)) { su <- s_f; a7 <- af } else { su <- s_r; a7 <- ar }
  a8 <- pwalign::pairwiseAlignment(qE8, su, type = "local")
  e7e <- end(pwalign::subject(a7)); e8s <- start(pwalign::subject(a8))
  if (pwalign::score(a7) < 40 || pwalign::score(a8) < 30 || e8s <= e7e + 10 || (e8s - e7e) > 5000) return(NULL)
  int7 <- as.character(subseq(su, e7e + 1L, e8s - 1L))
  if (grepl("N", int7)) return(NULL)
  p <- pqsfinder(DNAString(int7), min_score = 20, verbose = FALSE)
  best <- if (length(p) > 0) which.max(score(p)) else NA_integer_
  data.table(
    Species             = sub(".*\\[organism=([^]]+)\\].*", "\\1", nm),
    Accession           = sub(":.*", "", nm),
    Exon7_aln_score     = round(pwalign::score(a7), 1),
    Exon8_aln_score     = round(pwalign::score(a8), 1),
    Intron7_length_bp   = nchar(int7),
    Max_pqsfinder_score = if (length(p) > 0) max(score(p)) else 0L,
    Number_of_PQS       = length(p),
    Max_G4Hunter_score  = round(g4h_max(int7), 2),
    Dist_to_5ss_bp      = if (!is.na(best)) start(p)[best] - 1L else NA_integer_,
    Dist_to_3ss_bp      = if (!is.na(best)) nchar(int7) - end(p)[best] else NA_integer_
  )
}))

fwrite(res, "bird_true_intron7_g4.tsv", sep = "\t")
