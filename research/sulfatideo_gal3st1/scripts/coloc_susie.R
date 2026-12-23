#!/usr/bin/env Rscript
# coloc.susie pré-registrado (PRE_REGISTRO.md, refutação 1; EMENDAS.md, emenda 3): risco de sCJD x sulfatídeo total e
# espécies no GAL3ST1, com a LD de 503 europeus do 1000 Genomas. Só chama susieR e coloc.
#
# Entradas: dados/pares_gal3st1.tsv.gz e dados/ld_1000g_eur_gal3st1.tsv.gz
# Saída:    resultados/coloc_susie.tsv
# Uso (na raiz do repositório): Rscript research/sulfatideo_gal3st1/scripts/coloc_susie.R
# Requer coloc 5.2.3 e susieR 0.14.2.
suppressMessages({library(coloc); library(susieR)})
raiz <- "research/sulfatideo_gal3st1"
d <- read.delim(gzfile(file.path(raiz, "dados/pares_gal3st1.tsv.gz")), colClasses = c(ea = "character", oa = "character"))
g <- read.delim(gzfile(file.path(raiz, "dados/ld_1000g_eur_gal3st1.tsv.gz")), comment.char = "#", colClasses = c(
  "integer", "character", "character", "numeric", "character"))
i <- match(d$pos37, g$pos_b37)
ok <- !is.na(i) & ((d$ea == g$alt[i] & d$oa == g$ref[i]) | (d$ea == g$ref[i] & d$oa == g$alt[i]))
d <- d[ok, ]; g <- g[i[ok], ]
X <- t(sapply(strsplit(g$dosagens, ""), as.integer))
X[d$ea == g$ref, ] <- 2L - X[d$ea == g$ref, ]             # conta o alelo de efeito da sCJD
snp <- as.character(d$pos37)
LD <- cor(t(X)); dimnames(LD) <- list(snp, snp)
f <- rowMeans(X) / 2
cat("variantes com LD:", length(snp), "\n")

N1 <- 17679; N2 <- 6057
z1 <- d$beta_scjd / d$se_scjd
traco <- function(z, n) {                                  # z -> beta e variância na escala de DP
  se <- 1 / sqrt(2 * f * (1 - f) * (n + z^2)); list(b = z * se, v = se^2)
}
ajusta <- function(z, n, tipo) {
  t <- traco(z, n)
  D <- if (tipo == "cc") list(snp = snp, position = d$pos37, beta = d$beta_scjd, varbeta = d$se_scjd^2, type = "cc", N = n, LD = LD)
       else list(snp = snp, position = d$pos37, beta = t$b, varbeta = t$v, type = "quant", sdY = 1, N = n, LD = LD)
  s <- tryCatch(suppressWarnings(suppressMessages(runsusie(D, repeat_until_convergence = FALSE, maxit = 1000))), error = function(e) e)
  list(s = s, lam = estimate_s_rss(z, LD, n = n))
}
descreve <- function(a) if (inherits(a$s, "error")) paste("falhou:", conditionMessage(a$s)) else if (!length(a$s$sets$cs)) "nenhum" else
  paste(sapply(seq_along(a$s$sets$cs), function(k) {
    l <- a$s$sets$cs_index[k]; v <- a$s$sets$cs[[k]]
    sprintf("%s(n=%d,pureza=%.2f)", snp[v[which.max(a$s$alpha[l, v])]], length(v), a$s$sets$purity[k, 1]) }), collapse = ";")
a1 <- ajusta(z1, N1, "cc")
linhas <- list(data.frame(traco = "scjd", lambda = sprintf("%.4f", a1$lam), convergiu = a1$s$converged, conjuntos = descreve(a1),
                          hit_scjd = "", hit_traco = "", PP.H3 = "", PP.H4 = "", PP.H4_p12_1e6 = ""))
for (t in c("total", "sm16_0", "sm16_0_oh", "sm24_0", "sm24_0_oh", "sm24_1", "sm24_1_oh")) {
  p <- d[[paste0("p_", t)]]; b <- d[[paste0("beta_", t)]]
  z <- sign(b) * qnorm(pmin(p, 1) / 2, lower.tail = FALSE)  # z a partir do p: beta e EP publicados têm 1 a 2 algarismos
  a <- ajusta(z, N2, "quant")
  base <- data.frame(traco = t, lambda = sprintf("%.4f", a$lam), convergiu = if (inherits(a$s, "error")) NA else a$s$converged, conjuntos = descreve(a))
  r5 <- if (inherits(a$s, "error")) NULL else coloc.susie(a1$s, a$s, p12 = 1e-5)$summary
  if (is.null(r5) || !nrow(r5)) {
    linhas[[length(linhas) + 1]] <- cbind(base, hit_scjd = "", hit_traco = "", PP.H3 = "", PP.H4 = "", PP.H4_p12_1e6 = "")
  } else {
    r6 <- coloc.susie(a1$s, a$s, p12 = 1e-6)$summary
    linhas[[length(linhas) + 1]] <- cbind(base, hit_scjd = r5$hit1, hit_traco = r5$hit2, PP.H3 = sprintf("%.4f", r5$PP.H3.abf),
                                          PP.H4 = sprintf("%.4f", r5$PP.H4.abf), PP.H4_p12_1e6 = sprintf("%.4f", r6$PP.H4.abf))
  }
}
tab <- do.call(rbind, linhas); print(tab, right = FALSE)
write.table(tab, file.path(raiz, "resultados/coloc_susie.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
