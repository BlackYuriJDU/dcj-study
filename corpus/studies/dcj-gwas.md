---
id: dcj-gwas
title: "GWAS GCST90001389 — reprodução dos 3 loci no mesmo sumstats"
track: public
status: done
question: "Os três loci publicados (PRNP, STX6, GAL3ST1) são reproduzidos por um QC independente do mesmo sumstats do GWAS de sCJD?"
data:
  - "pipeline/data/GCST90001389_buildGRCh37.tsv.gz (197 MB; não versionado; baixado por obter_gwas.py com MD5 071790d80ccae0b41adabc7e0eefbf53)"
methods:
  - "pipeline/scripts/qc_gwas_gcst90001389.py"
  - "pipeline/scripts/finemap_ld.py"
  - "pipeline/scripts/finemap_stx6.py"
  - "pipeline/scripts/clumping_descoberta.py"
  - "pipeline/scripts/coloc_stx6_eqtl.py"
  - "pipeline/scripts/coloc_meta_stx6.py"
  - "pipeline/scripts/coloc_sqtl_stx6.py"
  - "pipeline/scripts/crosscheck_coloc_R.py"
evidence:
  - "pipeline/reports/relatorio_qc_gwas_gcst90001389.md"
  - "pipeline/reports/relatorio_finemap_loci.md"
  - "pipeline/reports/relatorio_finemap_loci_EUR.md"
  - "pipeline/reports/relatorio_clumping_descoberta.md"
  - "pipeline/reports/relatorio_coloc_stx6.md"
  - "pipeline/reports/relatorio_coloc_meta_stx6.md"
  - "pipeline/reports/relatorio_coloc_sqtl_stx6.md"
  - "pipeline/reports/relatorio_validacao_coloc_R.md"
license: "GWAS Catalog / sumstats públicos; verificar os termos da fonte antes de redistribuir."
owner: "biology-lead"
next: "Manter como verificação documentada; usar como camada de priorização do corpus integrado; a colocalização do STX6 (PP.H4 = 0.98) está registrada e não é mediação; não refazer o GWAS."
---
# dcj-gwas — GWAS GCST90001389

## Contexto

Primeiro produto do projeto que serve como **verificação documentada** para o campo: um QC independente do mesmo sumstats público de sCJD, com reprodução dos três loci já publicados. Não é descoberta nova; é confiabilidade.

## Dados

- `pipeline/data/GCST90001389_buildGRCh37.tsv.gz` — 197 MB; não versionado; `pipeline/scripts/obter_gwas.py` baixa do GWAS Catalog e confere o MD5 `071790d80ccae0b41adabc7e0eefbf53`.
- Fonte: GWAS Catalog, estudo GCST90001389.

## Métodos

- QC: `qc_gwas_gcst90001389.py`.
- Fine-mapping: `finemap_ld.py`, `finemap_stx6.py`.
- Clumping: `clumping_descoberta.py`.
- Relatórios: `pipeline/reports/relatorio_qc_gwas_gcst90001389.md`, `relatorio_finemap_loci.md`, `relatorio_finemap_loci_EUR.md`, `relatorio_clumping_descoberta.md`.

## Números-chave (com proveniência a registrar)

| Número | Valor | Onde confirmar |
|---|---|---|
| Variantes analisadas | 6.314.492 | `relatorio_qc_gwas_gcst90001389.md` |
| λ_GC | 1,0588 | idem |
| Hits GWS | 41 | idem |
| Loci reproduzidos | 3/3 | idem |
| PRNP | chr20:4,67 Mb, p=1,6e-15 | idem |
| STX6 | chr1:180.961.245, p=7,5e-9 | idem |
| GAL3ST1 | chr22:30.950.360, p=6,2e-10 | idem |
| rs3747957 | chr1:180.953.853 A>G, p=9,7e-9, β=−0,148 | `relatorio_finemap_loci.md` |

> O valor **STX6 90,5%** é a massa posterior do cluster LD (r²≥0,8) no finemap (`relatorio_finemap_loci.md:8`), **não** colocalização. Não cite como "90,5% causal".

## Evidência a registrar

- `dcj-gwas:qc:variant_count`
- `dcj-gwas:qc:lambda_gc`
- `dcj-gwas:qc:gws_hits`
- `dcj-gwas:locus:PRNP`
- `dcj-gwas:locus:STX6`
- `dcj-gwas:locus:GAL3ST1`
- `dcj-gwas:finemap:rs3747957`

## Licença e limites

- Sumstats públicos; verificar termos do GWAS Catalog antes de redistribuir o arquivo bruto.
- Réplica estatística, não validação experimental.
- Não refazer o GWAS; o valor está em manter a verificação reproduzível.

## Próximo passo

- Usar este card como camada de priorização do `prion-integrated`.
- Registrar as evidências acima em `corpus/evidence/evidence.jsonl` com `script:linha` e hash.
- Não iniciar nova análise sem um método novo e aprovação.
