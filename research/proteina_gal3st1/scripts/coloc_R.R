#!/usr/bin/env Rscript
# Conferência independente: refaz com o pacote R `coloc` 5.2.3 as colocalizações que
# `analise.py` calcula com o núcleo do repositório, a partir do MESMO insumo harmonizado
# (dados/pares_proteina.tsv.gz). Acrescenta coloc.susie (vários sinais por traço) no par
# que colocalizou, com a LD de 503 europeus do 1000 Genomas já versionada no projeto.
#
# Uso (na raiz do repositório): Rscript research/proteina_gal3st1/scripts/coloc_R.R
# Saída: research/proteina_gal3st1/resultados/coloc_R.tsv e coloc_susie_R.tsv
suppressMessages({library(coloc); library(susieR)})
raiz <- "research/proteina_gal3st1"
d <- read.delim(gzfile(file.path(raiz, "dados/pares_proteina.tsv.gz")),
                colClasses = c(conjunto = "character", rsid = "character", ea = "character", oa = "character"))
N_SCJD <- 17679   # 4.110 casos + 13.569 controles
N_PROT <- c(liquor_GAL3ST1 = 3506, soro_GAL3ST1 = 5353, liquor_STX6 = 3506, soro_STX6 = 5346,
            liquor_PRNP = 3506, soro_PRNP = 5351, plasma_aask_GAL3ST1 = 466, soro_viking_GAL3ST1 = 200)

linhas <- list()
for (cj in unique(d$conjunto)) {
  x <- d[d$conjunto == cj, ]
  snp <- as.character(x$pos37)
  D1 <- list(snp = snp, position = x$pos37, beta = x$beta_scjd, varbeta = x$se_scjd^2,
             type = "cc", N = N_SCJD, s = 4110 / N_SCJD)
  D2 <- list(snp = snp, position = x$pos37, beta = x$beta_prot, varbeta = x$se_prot^2,
             type = "quant", sdY = 1, N = unname(N_PROT[cj]))
  r5 <- suppressWarnings(coloc.abf(D1, D2, p12 = 1e-5))$summary
  r6 <- suppressWarnings(coloc.abf(D1, D2, p12 = 1e-6))$summary
  linhas[[length(linhas) + 1]] <- data.frame(
    conjunto = cj, n_snps = length(snp),
    PP.H0 = sprintf("%.4f", r5[["PP.H0.abf"]]), PP.H1 = sprintf("%.4f", r5[["PP.H1.abf"]]),
    PP.H2 = sprintf("%.4f", r5[["PP.H2.abf"]]), PP.H3 = sprintf("%.4f", r5[["PP.H3.abf"]]),
    PP.H4 = sprintf("%.4f", r5[["PP.H4.abf"]]), PP.H4_p12_1e6 = sprintf("%.4f", r6[["PP.H4.abf"]]))
}
tab <- do.call(rbind, linhas)
print(tab, right = FALSE)
write.table(tab, file.path(raiz, "resultados/coloc_R.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

# ---- coloc.susie no par de sintaxina-6 no líquor, na janela com LD versionada ----
g <- read.delim(gzfile("pipeline/data/ld_1000g_eur_stx6.tsv.gz"), comment.char = "#",
                colClasses = c("integer", "character", "character", "character", "numeric", "character"))
x <- d[d$conjunto == "liquor_STX6", ]
i <- match(x$pos37, g$pos_b37)
ok <- !is.na(i) & ((x$ea == g$alt[i] & x$oa == g$ref[i]) | (x$ea == g$ref[i] & x$oa == g$alt[i]))
x <- x[ok, ]; g <- g[i[ok], ]
X <- t(sapply(strsplit(g$dosagens, ""), as.integer))
X[x$ea == g$ref, ] <- 2L - X[x$ea == g$ref, ]          # conta o alelo de efeito da sCJD
snp <- as.character(x$pos37)
LD <- cor(t(X)); dimnames(LD) <- list(snp, snp)
cat("coloc.susie: variantes com LD:", length(snp), "\n")

ajusta <- function(D) tryCatch(suppressWarnings(suppressMessages(
  runsusie(D, repeat_until_convergence = FALSE, maxit = 1000))), error = function(e) e)
D1 <- list(snp = snp, position = x$pos37, beta = x$beta_scjd, varbeta = x$se_scjd^2,
           type = "cc", N = N_SCJD, s = 4110 / N_SCJD, LD = LD)
D2 <- list(snp = snp, position = x$pos37, beta = x$beta_prot, varbeta = x$se_prot^2,
           type = "quant", sdY = 1, N = 3506, LD = LD)
s1 <- ajusta(D1); s2 <- ajusta(D2)
descreve <- function(s) if (inherits(s, "error")) paste("falhou:", conditionMessage(s)) else
  if (!length(s$sets$cs)) "nenhum" else paste(sapply(seq_along(s$sets$cs), function(k) {
    l <- s$sets$cs_index[k]; v <- s$sets$cs[[k]]
    sprintf("%s(n=%d,pureza=%.2f)", snp[v[which.max(s$alpha[l, v])]], length(v), s$sets$purity[k, 1])
  }), collapse = ";")
lam1 <- estimate_s_rss(x$beta_scjd / x$se_scjd, LD, n = N_SCJD)
lam2 <- estimate_s_rss(x$beta_prot / x$se_prot, LD, n = 3506)
# ABF nas MESMAS variantes que o susie enxerga, para a comparação entre os dois ser justa
a5 <- suppressWarnings(coloc.abf(D1[names(D1) != "LD"], D2[names(D2) != "LD"], p12 = 1e-5))$summary
a6 <- suppressWarnings(coloc.abf(D1[names(D1) != "LD"], D2[names(D2) != "LD"], p12 = 1e-6))$summary
sus <- data.frame(traco = c("scjd", "liquor_STX6"), lambda = sprintf("%.4f", c(lam1, lam2)),
                  conjuntos = c(descreve(s1), descreve(s2)), n_variantes_com_ld = length(snp),
                  ABF.PP.H4 = sprintf("%.4f", a5[["PP.H4.abf"]]),
                  ABF.PP.H4_p12_1e6 = sprintf("%.4f", a6[["PP.H4.abf"]]))
if (!inherits(s1, "error") && !inherits(s2, "error") && length(s1$sets$cs) && length(s2$sets$cs)) {
  r <- coloc.susie(s1, s2, p12 = 1e-5)$summary
  r6 <- coloc.susie(s1, s2, p12 = 1e-6)$summary
  if (!is.null(r) && nrow(r)) {
    sus <- cbind(sus, hit_scjd = r$hit1[1], hit_prot = r$hit2[1],
                 PP.H3 = sprintf("%.4f", r$PP.H3.abf[1]), PP.H4 = sprintf("%.4f", r$PP.H4.abf[1]),
                 PP.H4_p12_1e6 = sprintf("%.4f", r6$PP.H4.abf[1]), n_pares = nrow(r))
  }
}
print(sus, right = FALSE)
write.table(sus, file.path(raiz, "resultados/coloc_susie_R.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
