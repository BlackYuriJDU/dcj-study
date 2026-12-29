#!/usr/bin/env Rscript
# Oráculo em R da fase 2: runsusie + coloc.susie REAIS nos casos exportados por oraculo_fase2.py, e coloc.abf pela rota
# de p-valor, MAF e N (é o próprio coloc que reconstrói a variância). Uso: Rscript oraculo_fase2.R <pasta>
suppressMessages({library(coloc); library(susieR); library(parallel)})
pasta <- commandArgs(trailingOnly = TRUE)[1]
maf <- scan(file.path(pasta, "maf.txt"), quiet = TRUE)
p <- length(maf); snp <- paste0("v", seq_len(p) - 1)
casos <- read.delim(file.path(pasta, "casos.tsv")); abf <- read.delim(file.path(pasta, "abf.tsv"))
bin <- function(nome, n) readBin(file.path(pasta, paste0(nome, ".bin")), "double", n, endian = "little")
g17 <- function(x) ifelse(is.na(x), "NA", sprintf("%.17g", x))
linha <- function(caso, metodo, h = c(NA, NA), n1 = NA, n2 = NA, maior = NA, falha = 0)
  data.frame(caso = caso, metodo = metodo, h3 = g17(h[1]), h4 = g17(h[2]), n_cs1 = n1, n_cs2 = n2, maior_cs = maior,
             falha = falha)
um <- function(i) {
  k <- casos[i, ]; z <- bin(k$z, 2 * p); LD <- matrix(bin(k$R, p * p), p, p, dimnames = list(snp, snp))
  D <- lapply(1:2, function(q) list(snp = snp, position = seq_len(p), beta = z[(q - 1) * p + seq_len(p)],
    varbeta = rep(1, p), type = "quant", sdY = 1, N = if (q == 1) k$n1 else k$n2, LD = LD))
  s <- tryCatch(lapply(D, function(d) suppressMessages(suppressWarnings(runsusie(d)))), error = function(e) NULL)
  if (is.null(s)) out <- linha(k$caso, "susie", falha = 1) else {
    res <- suppressMessages(coloc.susie(s[[1]], s[[2]]))$summary; h <- c(NA, NA)
    if (!is.null(res) && "PP.H4.abf" %in% names(res) && any(!is.na(res$PP.H4.abf))) {
      m <- which.max(res$PP.H4.abf); h <- c(res$PP.H3.abf[m], res$PP.H4.abf[m])
    }
    cs <- lapply(s, function(x) x$sets$cs)
    out <- linha(k$caso, "susie", h, length(cs[[1]]), length(cs[[2]]), max(0, lengths(cs[[1]]), lengths(cs[[2]])))
  }
  if (k$abf == 1) for (j in seq_len(nrow(abf))) {
    v <- abf[j, ]; pv <- 2 * pnorm(-abs(z))
    D1 <- list(snp = snp, pvalues = pv[seq_len(p)], MAF = maf, N = v$n1, s = v$phi, type = "cc")
    D2 <- list(snp = snp, pvalues = pv[p + seq_len(p)], MAF = maf, N = v$n2, type = "quant")
    invisible(capture.output(a <- suppressMessages(suppressWarnings(coloc.abf(D1, D2)))$summary))
    out <- rbind(out, linha(k$caso, paste0("abf_", v$variante), c(a[["PP.H3.abf"]], a[["PP.H4.abf"]])))
  }
  out
}
set.seed(1)
r <- mclapply(seq_len(nrow(casos)), um, mc.cores = 4, mc.preschedule = FALSE)
stopifnot(all(vapply(r, is.data.frame, TRUE)))
write.table(do.call(rbind, r), file.path(pasta, "saida_R.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
