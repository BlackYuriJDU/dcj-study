#!/usr/bin/env Rscript
# coloc.susie nas janelas de imagem (EMENDAS.md, emenda 5; posterior aos resultados do coloc ABF). Só chama susieR e coloc.
#
# Entradas: dados/pares_imagem_{gal3st1,ugt8,fads}.tsv.gz e a LD de 503 europeus do 1000 Genomas
# Saída:    resultados/coloc_susie_imagem_<locus>.tsv
# Uso (na raiz do repositório): Rscript research/sulfatideo_cerebro/scripts/coloc_susie_imagem.R <gal3st1|ugt8|fads>
# Requer coloc 5.2.3 e susieR 0.14.2.
suppressMessages({library(coloc); library(susieR)})
locus <- commandArgs(TRUE)[1]; raiz <- "research/sulfatideo_cerebro"
ld <- if (locus == "gal3st1") "research/sulfatideo_gal3st1/dados/ld_1000g_eur_gal3st1.tsv.gz" else
  file.path(raiz, sprintf("dados/ld_1000g_eur_%s.tsv.gz", locus))
d <- read.delim(gzfile(file.path(raiz, sprintf("dados/pares_imagem_%s.tsv.gz", locus))), colClasses = c(ea = "character", oa = "character"))
g <- read.delim(gzfile(ld), comment.char = "#", colClasses = c("integer", "character", "character", "numeric", "character"))
N <- c(GCST90004385 = 20859, GCST90004329 = 20859, GCST90004330 = 20859, GCST90004345 = 20859, GCST90004063 = 20860, GCST90004230 = 20860)
i <- match(d$pos37, g$pos_b37)
ok <- !is.na(i) & ((d$ea == g$alt[i] & d$oa == g$ref[i]) | (d$ea == g$ref[i] & d$oa == g$alt[i]))
for (t in names(N)) ok <- ok & !is.na(d[[paste0("beta_", t)]])
ok <- ok & !(paste0(d$ea, d$oa) %in% c("AT", "TA", "CG", "GC") & d$maf_scjd >= 0.42 & d$maf_scjd <= 0.58)   # PRE_REGISTRO.md, seção 5
d <- d[ok, ]; g <- g[i[ok], ]
X <- t(sapply(strsplit(g$dosagens, ""), as.integer))
X[d$ea == g$ref, ] <- 2L - X[d$ea == g$ref, ]             # conta o alelo de efeito da sCJD
v <- apply(X, 1, var) > 0; d <- d[v, ]; X <- X[v, ]
snp <- as.character(d$pos37)
LD <- cor(t(X)); dimnames(LD) <- list(snp, snp); f <- rowMeans(X) / 2
cat(locus, "variantes com LD:", length(snp), "\n")
ajusta <- function(D, z, n) {
  s <- tryCatch(suppressWarnings(suppressMessages(runsusie(D, repeat_until_convergence = FALSE, maxit = 1000))), error = function(e) e)
  if (inherits(s, "error")) stop(conditionMessage(s))
  list(s = s, z = z, lam = estimate_s_rss(z, LD, n = n))
}
quant <- function(z, n) { se <- 1 / sqrt(2 * f * (1 - f) * (n + z^2)); ajusta(list(snp = snp, position = d$pos37, beta = z * se, varbeta = se^2, type = "quant", sdY = 1, N = n, LD = LD), z, n) }
A <- list(risco = ajusta(list(snp = snp, position = d$pos37, beta = d$beta_scjd, varbeta = d$se_scjd^2, type = "cc", N = 17679, LD = LD), d$beta_scjd / d$se_scjd, 17679),
          sulfatideo = quant(sign(d$beta_total) * qnorm(pmin(d$p_total, 1) / 2, lower.tail = FALSE), 6057))
for (t in names(N)) A[[t]] <- quant(d[[paste0("beta_", t)]] / d[[paste0("se_", t)]], N[[t]])
descreve <- function(a) if (!length(a$s$sets$cs)) "nenhum" else paste(sapply(seq_along(a$s$sets$cs), function(k) {
  l <- a$s$sets$cs_index[k]; m <- a$s$sets$cs[[k]]
  sprintf("%s(n=%d,pureza=%.2f)", snp[m[which.max(a$s$alpha[l, m])]], length(m), a$s$sets$purity[k, 1]) }), collapse = ";")
linhas <- list()
for (e in c(if (locus == "gal3st1") "risco", "sulfatideo")) for (t in names(N)) {
  base <- data.frame(exposicao = e, traco = t, lambda_exp = sprintf("%.4f", A[[e]]$lam), lambda_img = sprintf("%.4f", A[[t]]$lam),
                     convergiu = A[[e]]$s$converged && A[[t]]$s$converged, conjuntos_exp = descreve(A[[e]]), conjuntos_img = descreve(A[[t]]))
  r <- if (base$conjuntos_exp == "nenhum" || base$conjuntos_img == "nenhum") NULL else coloc.susie(A[[e]]$s, A[[t]]$s, p12 = 1e-5)$summary
  if (is.null(r) || !nrow(r)) linhas[[length(linhas) + 1]] <- cbind(base, hit_exp = "", hit_img = "", z_exp = "", z_img = "", PP.H3 = "", PP.H4 = "", PP.H4_p12_1e6 = "")
  else {
    q <- coloc.susie(A[[e]]$s, A[[t]]$s, p12 = 1e-6)$summary
    linhas[[length(linhas) + 1]] <- cbind(base, hit_exp = r$hit1, hit_img = r$hit2, z_exp = sprintf("%.2f", A[[e]]$z[match(r$hit1, snp)]), z_img = sprintf("%.2f", A[[t]]$z[match(r$hit2, snp)]),
                                          PP.H3 = sprintf("%.4f", r$PP.H3.abf), PP.H4 = sprintf("%.4f", r$PP.H4.abf), PP.H4_p12_1e6 = sprintf("%.4f", q$PP.H4.abf))
  }
}
tab <- do.call(rbind, linhas); print(tab, right = FALSE)
write.table(tab, file.path(raiz, sprintf("resultados/coloc_susie_imagem_%s.tsv", locus)), sep = "\t", quote = FALSE, row.names = FALSE)
