#!/usr/bin/env Rscript
# Plano G, conferência da parte G1: a grade de 24 configurações da segunda sonda refeita com susieR e coloc.
# Entrada: <pasta>/<conjunto>_z.csv (pos, z1 do GWAS, z2 do eQTL) e _R.csv (LD), gravados por g_confere_R.py.
# Uso: Rscript g_confere_R.R <pasta> <saida.tsv> <conjunto:n> ...
suppressPackageStartupMessages({library(susieR); library(coloc)})
a <- commandArgs(TRUE); saida <- list()
ajusta <- function(z, R, n, L, cob, pur) {
  s <- suppressWarnings(suppressMessages(susie_rss(z = z, R = R, n = n, L = L, coverage = cob, min_abs_corr = pur, max_iter = 1000)))
  colnames(s$lbf_variable) <- colnames(s$alpha) <- names(s$pip) <- rownames(R); s
}
for (x in a[-(1:2)]) {
  q <- sub(":.*", "", x); n2 <- as.numeric(sub(".*:", "", x))
  d <- read.csv(file.path(a[1], paste0(q, "_z.csv"))); R <- as.matrix(read.csv(file.path(a[1], paste0(q, "_R.csv")), header = FALSE))
  id <- paste0("s", seq_len(nrow(d))); dimnames(R) <- list(id, id); z1 <- setNames(d$z1, id); z2 <- setNames(d$z2, id)
  for (L in c(5, 10)) for (cob in c(0.95, 0.99)) for (pur in c(0.5, 0)) {
    s1 <- ajusta(z1, R, 17679, L, cob, pur); s2 <- ajusta(z2, R, n2, L, cob, pur)
    for (p12 in c(1e-5, 5e-6, 1e-6)) {
      r <- if (length(s1$sets$cs) && length(s2$sets$cs)) suppressMessages(coloc.susie(s1, s2, p1 = 1e-4, p2 = 1e-4, p12 = p12))$summary else NULL
      m <- if (is.null(r)) NULL else r[which.max(r$PP.H4.abf), ]
      saida[[length(saida) + 1]] <- data.frame(conjunto = q, L = L, cobertura = cob, pureza_min = pur, p12 = p12,
        n_CS_eQTL = length(s2$sets$cs), H3_R = if (is.null(m)) NA else m$PP.H3.abf, H4_R = if (is.null(m)) NA else m$PP.H4.abf)
    }
  }
}
cat("# susieR", as.character(packageVersion("susieR")), "coloc", as.character(packageVersion("coloc")), "\n", file = a[2])
suppressWarnings(write.table(do.call(rbind, saida), a[2], sep = "\t", quote = FALSE, row.names = FALSE, append = TRUE))
