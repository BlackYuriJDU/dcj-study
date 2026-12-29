#!/usr/bin/env Rscript
# Oráculo em R da simulação de métodos: coloc.abf e runsusie + coloc.susie REAIS nas regiões exportadas por
# oraculo.py. Não reimplementa nenhuma equação. Uso: Rscript oraculo.R <pasta>  (coloc 5.2.3, susieR 0.14.2)
suppressMessages({library(coloc); library(susieR); library(parallel)})
pasta <- commandArgs(trailingOnly = TRUE)[1]
LD <- as.matrix(read.table(gzfile(file.path(pasta, "R.tsv.gz")), sep = "\t"))
d <- read.delim(gzfile(file.path(pasta, "regioes.tsv.gz")))
snp <- paste0("v", seq_len(nrow(LD)) - 1)
dimnames(LD) <- list(snp, snp)
grupos <- split(d, interaction(d$hip, d$faixa, d$cfg, d$rep, drop = TRUE))
uma <- function(g) {
  D1 <- list(snp = snp, position = g$var, beta = g$z1 * g$ep1, varbeta = g$ep1^2, type = "cc", N = 17679, LD = LD)
  D2 <- list(snp = snp, position = g$var, beta = g$z2 * g$ep2, varbeta = g$ep2^2, type = "quant", sdY = 1,
             N = g$n2[1], LD = LD)
  invisible(capture.output(a <- suppressWarnings(coloc.abf(D1, D2))$summary))
  s1 <- suppressMessages(runsusie(D1)); s2 <- suppressMessages(runsusie(D2))
  res <- suppressMessages(coloc.susie(s1, s2))$summary
  h <- c(NA, NA)
  if (!is.null(res) && "PP.H4.abf" %in% names(res) && any(!is.na(res$PP.H4.abf))) {
    k <- which.max(res$PP.H4.abf); h <- c(res$PP.H3.abf[k], res$PP.H4.abf[k])
  }
  data.frame(hip = g$hip[1], faixa = g$faixa[1], cfg = g$cfg[1], rep = g$rep[1],
             abf_h3 = sprintf("%.17g", a[["PP.H3.abf"]]), abf_h4 = sprintf("%.17g", a[["PP.H4.abf"]]),
             n_cs1 = length(s1$sets$cs), n_cs2 = length(s2$sets$cs),
             maior_cs = max(0, lengths(s1$sets$cs), lengths(s2$sets$cs)),
             susie_h3 = ifelse(is.na(h[1]), "NA", sprintf("%.17g", h[1])),
             susie_h4 = ifelse(is.na(h[2]), "NA", sprintf("%.17g", h[2])))
}
set.seed(1)
out <- do.call(rbind, mclapply(grupos, uma, mc.cores = 4))
write.table(out, file.path(pasta, "saida_R.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
