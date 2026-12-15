# Plano do censo — ordem dos PRs e planos congelados

## Planos pré-registrados

Os planos estão congelados pelo sha256 abaixo. `scripts/verifica_catalogo.py` (e, por ele, `tests/test_censo_catalogo.py`) falha se um plano mudar depois do pré-registro. Um desvio é declarado no relatório do dataset, não editando o plano.

| Plano | sha256 | Papel |
|---|---|---|
| `planos/GSE124571.md` | `321f8b5676da5ebfd3e48f73e447a222041d89d512b2366ac68d5502cb195263` | Piloto do Trilho A; congela a assinatura de tráfego vesicular |
| `planos/GSE214373.md` | `c843ceeecba4d6f2a71663d57cb1509a9f026add6700185d22ae577eb5d5fd16` | Validação cruzada da assinatura congelada, sem reselecionar genes |
| `planos/GSE214374.md` | `a22484c13260e74d7d8689a09ac95645519b23c21c6d16f5030202b69bf71359` | PR 3a: assinatura congelada no pseudobulk de snRNA-seq por doador (14 dos 20 doadores post-mortem em comum com GSE214373) |

Todos trazem o campo **exposicao_previa**. Triagem dos condicionais (PR 3a): [`TRIAGEM_FINAL.md`](TRIAGEM_FINAL.md); o PXD050656 ficou não avaliável (fora de escopo: ovelha).

## Ordem

1. **PR 0** — `censo/00-fundacao`: este PR. Nenhum dado de análise.
2. **PR 1** — `censo/01-GSE124571`: piloto. Toca só `research/censo/GSE124571/` e `tests/test_censo_GSE124571.py`. Grava a assinatura congelada com sha256.
3. **PR 2** — `censo/02-GSE214373`: só depois do merge do PR 1. Lê a assinatura sem alterá-la.
4. **PR 3a** — `censo/03a-planos-condicionais`: triagem final dos condicionais e plano do GSE214374, sem dado de análise; gate `--perfil fundacao`. Mergeado antes de qualquer download do GSE214374 (prova de pré-registro). O plano lê três artefatos versionados no PR 2 (`GSE214373/MAPEAMENTO.md`, o `gene_info` de `GSE214373/dados/` e `GSE214373/resultados/escores_por_doador.tsv`), então o PR 2 entra antes.
5. **PR 3b** — `censo/03b-GSE214374`: só depois do merge do PR 2 e do PR 3a. Baixa o dado processado e o manifesto de amostras, com sha256. Emendas ao plano entram datadas no relatório, antes do download.
6. PRs seguintes do Trilho A: demais entradas `classe == "A"` com `status == "elegivel_trilho_a"`, um por PR, cada um com seu plano escrito antes (plano novo entra em PR de consolidação, não no PR do dataset).
7. Trilho B: no máximo 3 PRs `censo/expl-<slug>`, cada um com plano próprio.
8. **PR 4**, consolidação: atualiza `CATALOGO.json`, `ATLAS_METADADOS.tsv`, `IMPACTO.md` e `ACHADOS_NAO_PRE_ESPECIFICADOS.md` a partir dos arquivos locais dos PRs já mergeados.
