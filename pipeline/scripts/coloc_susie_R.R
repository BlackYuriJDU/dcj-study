#!/usr/bin/env Rscript
# coloc_susie_R.R — Roda o susieR (susie_rss via coloc::runsusie) e o
# coloc.susie REAIS sobre a mesma entrada da análise em Python (issue #10) e
# grava tudo o que a implementação do projeto precisa reproduzir.
#
# Este script NÃO reimplementa nenhuma equação: só chama as funções do R.
# A comparação é feita em Python (confere_coloc_susie_R.py).
#
# Entradas:
#   pipeline/data/<gene>_crosscheck_input.tsv   (z dos dois traços)
#   pipeline/data/ld_1000g_eur_stx6.tsv.gz      (dosagens 1000G EUR)
# Saída:
#   pipeline/data/<gene>_coloc_susie_R_output.tsv (formato longo)
#
# Uso (na raiz): Rscript pipeline/scripts/coloc_susie_R.R [gene]
# Requer R >= 4.5, coloc 5.2.3, susieR 0.14.2 (conda-forge), mixsqp.

suppressMessages({library(coloc); library(susieR)})
args <- commandArgs(trailingOnly = TRUE)
gene <- if (length(args) >= 1) args[1] else "stx6"
entrada <- sprintf("pipeline/data/%s_crosscheck_input.tsv", gene)
arq_ld <- "pipeline/data/ld_1000g_eur_stx6.tsv.gz"
saida <- sprintf("pipeline/data/%s_coloc_susie_R_output.tsv", gene)

N_GWAS <- 17679
N_EQTL <- 2156            # soma dos cinco conjuntos (proveniencia_qtl.tsv)

# Lê e assina as MESMAS cópias: as entradas são copiadas para um diretório
# temporário antes de ler, e o MD5 registrado é o dessas cópias.
tmp <- tempfile("coloc_susie_"); dir.create(tmp)
copia_ent <- file.path(tmp, basename(entrada)); copia_ld <- file.path(tmp, basename(arq_ld))
stopifnot(file.copy(entrada, copia_ent), file.copy(arq_ld, copia_ld))
d <- read.delim(copia_ent, check.names = FALSE)
g <- read.delim(gzfile(copia_ld), comment.char = "#", colClasses = c(
  "integer", "character", "character", "character", "numeric", "character"))
chave_d <- paste(d$pos_b37, d$ref, d$alt, sep = ":")
chave_g <- paste(g$pos_b37, g$ref, g$alt, sep = ":")
manter <- chave_d %in% chave_g
d <- d[manter, ]
snp <- chave_d[manter]
g <- g[match(snp, chave_g), ]
X <- t(sapply(strsplit(g$dosagens, ""), as.integer))     # variantes × pessoas
LD <- cor(t(X))
dimnames(LD) <- list(snp, snp)
cat("variantes com LD:", length(snp), "\n")

D1 <- list(snp = snp, position = d$pos_b37, beta = d$beta_gwas,
           varbeta = d$se_gwas^2, type = "cc", N = N_GWAS, LD = LD)
D2 <- list(snp = snp, position = d$pos_b37, beta = d$beta_eqtl_meta,
           varbeta = d$se_eqtl_meta^2, type = "quant", sdY = 1, N = N_EQTL,
           LD = LD)
s1 <- suppressMessages(runsusie(D1))
s2 <- suppressMessages(runsusie(D2))
res <- coloc.susie(s1, s2)

linhas <- list()
add <- function(traco, quant, idx, valor)
  linhas[[length(linhas) + 1]] <<- data.frame(
    traco = traco, quantidade = quant, indice = idx,
    valor = sprintf("%.17g", valor))
for (par in list(list("gwas", s1, D1), list("eqtl", s2, D2))) {
  nm <- par[[1]]; s <- par[[2]]; D <- par[[3]]
  add(nm, "niter", 0, s$niter)
  add(nm, "elbo_final", 0, tail(s$elbo, 1))
  for (l in seq_along(s$V)) add(nm, "V", l - 1, s$V[l])
  add(nm, "n_cs", 0, length(s$sets$cs))
  for (k in seq_along(s$sets$cs)) {
    l <- s$sets$cs_index[k]
    add(nm, "cs_index", k - 1, l - 1)
    add(nm, "cs_tamanho", k - 1, length(s$sets$cs[[k]]))
    add(nm, "cs_pureza_min", k - 1, s$sets$purity[k, 1])
    add(nm, "cs_cobertura", k - 1, s$sets$coverage[k])
    for (j in seq_along(snp)) add(nm, sprintf("lbf_L%d", l - 1), j - 1,
                                  s$lbf_variable[l, j])
  }
  for (j in seq_along(snp)) add(nm, "pip", j - 1, s$pip[j])
  z <- D$beta / sqrt(D$varbeta)
  lam <- estimate_s_rss(z, LD, n = D$N)
  add(nm, "lambda_s", 0, lam)
  kr <- kriging_rss(z, LD, n = D$N, s = lam)$conditional_dist
  for (j in seq_along(snp)) {
    add(nm, "condmean", j - 1, kr$condmean[j])
    add(nm, "z_std_diff", j - 1, kr$z_std_diff[j])
    add(nm, "logLR", j - 1, kr$logLR[j])
  }
}
if (!is.null(res$summary) && "PP.H4.abf" %in% names(res$summary)) {
  sm <- res$summary
  for (k in seq_len(nrow(sm))) {
    add("coloc", "idx1", k - 1, sm$idx1[k] - 1)
    add("coloc", "idx2", k - 1, sm$idx2[k] - 1)
    for (h in 0:4) add("coloc", sprintf("PP.H%d", h), k - 1,
                       sm[[sprintf("PP.H%d.abf", h)]][k])
  }
}
out <- do.call(rbind, linhas)
md5 <- unname(c(tools::md5sum(copia_ent), tools::md5sum(copia_ld)))
# Grava num temporário único ao lado e só então substitui a saída
# versionada: uma execução interrompida deixa o oráculo anterior intacto.
parcial <- tempfile(pattern = paste0(basename(saida), "."),
                    tmpdir = dirname(saida), fileext = ".part")
con <- file(parcial, "w")
writeLines(sprintf("# coloc %s, susieR %s, %s; input_md5=%s; ld_md5=%s; nsnps=%d",
                   packageVersion("coloc"), packageVersion("susieR"),
                   R.version.string, md5[1], md5[2], length(snp)), con)
write.table(out, con, sep = "\t", quote = FALSE, row.names = FALSE)
close(con)
if (!file.rename(parcial, saida)) {
  unlink(parcial)
  stop("não consegui substituir ", saida)
}
cat("gravado", saida, "\n")
