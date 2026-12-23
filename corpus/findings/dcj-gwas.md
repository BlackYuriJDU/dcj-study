# dcj-gwas — finding

## Pergunta

Os tres loci publicados (PRNP, STX6, GAL3ST1) sao reproduzidos por um QC independente do mesmo sumstats do GWAS de sCJD?

## O que sabemos

- O QC processou `dcj-gwas:qc:variant_count` = 6,314,492 variantes, com `dcj-gwas:qc:malformed` = 0 linhas malformadas.
- Ha `dcj-gwas:qc:gws_hits` = 41 hits genomicos-significativos; o `dcj-gwas:qc:lambda_gc` = 1.0587 (constante unica 0.454936, igual ao relatorio de lambda) indica inflacao modesta, a investigar. A distincao 1.0588/1.0587 da v0.4 era artefato de duas constantes diferentes; na v0.5 os dois relatorios usam 1.0587 (`dcj-gwas:qc:lambda_gc_sampled`).
- Os tres loci publicados sao reproduzidos: PRNP (`dcj-gwas:locus:PRNP` = 1.62e-15), STX6 (`dcj-gwas:locus:STX6` = 7.51e-09) e GAL3ST1 (`dcj-gwas:locus:GAL3ST1` = 6.18e-10); `dcj-gwas:replication:3of3` = 3.
- O sinal de STX6 e um bloco haplotipico coeso: `dcj-gwas:finemap:STX6_posterior` = 98.1% da massa posterior em r2>=0.8; o indice rs3747957 esta presente com `dcj-gwas:finemap:rs3747957` = 9.74e-09.
- O sinal de PRNP tambem e coeso: `dcj-gwas:finemap:PRNP_posterior` = 58.9% em r2>=0.8 e 100% em r2>=0.50.
- O sinal de GAL3ST1 se concentra em duas variantes comuns em LD forte: `dcj-gwas:finemap:GAL3ST1_posterior` = 100.0% em r2>=0.8. Ate 2026-12-23 este texto dizia, por erro nosso, que o lead estava fora do painel (`CORRECOES.md`).
- **Colocalizacao STX6 x eQTL cerebral (correcao de 2026-11):** `dcj-gwas:coloc:meta_h4` = 0.9796 na meta de 5 coortes (`dcj-gwas:coloc:meta_n` = 390 variantes; 2.156 amostras pela metadata r8; ~2.009 estimadas pela MAF dos arquivos), com os priors padrao do `coloc`; `dcj-gwas:coloc:meta_h3` = 0.0204; com `dcj-gwas:coloc:meta_h4_p12_1e6` = 0.8277 se p12 = 1e-6. GTEx DLPFC e cerebelo sozinhos dao `dcj-gwas:coloc:gtex_dlpfc_h4` = 0.7015 e `dcj-gwas:coloc:gtex_cerebellum_h4` = 0.5672 - inconclusivos isolados; a analise com poder e a meta. O `coloc.abf` real reproduz `dcj-gwas:coloc:r_crosscheck` = 0.979605 (diferenca maxima por variante 1.83e-15). O resultado reproduz Jones et al. 2020 e Kucukali et al. 2025; **nao e mediacao** e nao e descoberta nova (`dcj-gwas:claim:007`).

## O que sugerimos

Os tres loci sao reproduziveis no mesmo sumstats e devem entrar no `prion-integrated` como evidencia genetica humana. Os tres tem blocos haplotipicos coesos; em GAL3ST1 o bloco sao duas variantes comuns. A colocalizacao do STX6 com o eQTL cerebral (PP.H4 = 0.98) sustenta uma variante causal compartilhada sob o modelo de um sinal por traco; **nao mostra mediacao** e reproduz o que ja foi publicado.

## O que nao sabemos

- Qual e a variante causal em cada locus; o fine-mapping e aproximado (ABF, sem modelo conjunto).
- Se a inflacao de lambda_GC reflete estratificacao/ancestralidade ou outra fonte; nao corrigimos os p-values.
- Qual das duas variantes de GAL3ST1 (rs2267158 ou chr22:30,953,295) importa; o LD entre elas nao deixa separar.
- Se os loci tem efeito experimental em modelo celular/animal; esta e uma reproducao estatistica no mesmo sumstats, nao validacao funcional.
- A tabela de n por estrato de MAF e a mesma nos dois lugares: o preprint (`dcj-gwas:qc:lambda_strata_n_preprint` = 162,618 / 266,332 / 164,460 / 38,039) e o relatorio de lambda (`dcj-gwas:qc:lambda_strata_n_report` = 162,618 / 266,332 / 164,460 / 38,039) descrevem a amostra sistematica de 1 em 10 (631,449 de 6,314,492 variantes) em que o lambda e estimado; os lambda por estrato sao identicos. Corrigido em 2026-11-01. Ver `dcj-gwas:claim:006`.

## Evidência (claims)

- `dcj-gwas:claim:001` — reproduz 3/3 dos loci publicados no mesmo sumstats.
- `dcj-gwas:claim:002` — STX6 e bloco haplotipico coeso; rs3747957 presente.
- `dcj-gwas:claim:003` — GAL3ST1 se concentra em duas variantes comuns em LD forte.
- `dcj-gwas:claim:004` — inflacao modesta e 41 hits GWS.
- `dcj-gwas:claim:005` — PRNP e bloco haplotipico coeso.
- `dcj-gwas:claim:006` - n por estrato do preprint e do relatorio batem (mesma amostra de 1 em 10, 631,449 variantes).
- `dcj-gwas:claim:007` - STX6 colocaliza com o eQTL cerebral (PP.H4 = 0.98; 0.83 com p12 = 1e-6); nao e mediacao e nao e novo.

## Números citados

| number_id | valor | evidence_id |
|---|---|---|
| `dcj-gwas:qc:variant_count` | 6,314,492 | `dcj-gwas:qc:variant_count` |
| `dcj-gwas:qc:malformed` | 0 | `dcj-gwas:qc:malformed` |
| `dcj-gwas:qc:lambda_gc` | 1.0587 | `dcj-gwas:qc:lambda_gc` |
| `dcj-gwas:qc:gws_hits` | 41 | `dcj-gwas:qc:gws_hits` |
| `dcj-gwas:locus:PRNP` | 1.62e-15 | `dcj-gwas:locus:PRNP` |
| `dcj-gwas:locus:STX6` | 7.51e-09 | `dcj-gwas:locus:STX6` |
| `dcj-gwas:locus:GAL3ST1` | 6.18e-10 | `dcj-gwas:locus:GAL3ST1` |
| `dcj-gwas:replication:3of3` | 3 | `dcj-gwas:replication:3of3` |
| `dcj-gwas:finemap:rs3747957` | 9.74e-09 | `dcj-gwas:finemap:rs3747957` |
| `dcj-gwas:finemap:STX6_posterior` | 98.1 | `dcj-gwas:finemap:STX6_posterior` |
| `dcj-gwas:finemap:GAL3ST1_posterior` | 100.0 | `dcj-gwas:finemap:GAL3ST1_posterior` |
| `dcj-gwas:finemap:PRNP_posterior` | 58.9 | `dcj-gwas:finemap:PRNP_posterior` |
| `dcj-gwas:qc:lambda_gc_sampled` | 1.0587 | `dcj-gwas:qc:lambda_gc_sampled` |
| `dcj-gwas:qc:lambda_strata_n_report` | 162,618 / 266,332 / 164,460 / 38,039 | `dcj-gwas:qc:lambda_strata_n_report` |
| `dcj-gwas:qc:lambda_strata_n_preprint` | 162,618 / 266,332 / 164,460 / 38,039 | `dcj-gwas:qc:lambda_strata_n_preprint` |
| `dcj-gwas:coloc:meta_h4` | 0.9796 | `dcj-gwas:coloc:meta_h4` |
| `dcj-gwas:coloc:meta_h3` | 0.0204 | `dcj-gwas:coloc:meta_h3` |
| `dcj-gwas:coloc:meta_h4_p12_1e6` | 0.8277 | `dcj-gwas:coloc:meta_h4_p12_1e6` |
| `dcj-gwas:coloc:meta_n` | 390 | `dcj-gwas:coloc:meta_n` |
| `dcj-gwas:coloc:gtex_dlpfc_h4` | 0.7015 | `dcj-gwas:coloc:gtex_dlpfc_h4` |
| `dcj-gwas:coloc:gtex_cerebellum_h4` | 0.5672 | `dcj-gwas:coloc:gtex_cerebellum_h4` |
| `dcj-gwas:coloc:sqtl_max_h4` | 0.60 | `dcj-gwas:coloc:sqtl_max_h4` |
| `dcj-gwas:coloc:r_crosscheck` | 0.979605 | `dcj-gwas:coloc:r_crosscheck` |

## Limites e licença

- Sumstats publicos do GWAS Catalog; verificar os termos da fonte antes de redistribuir o arquivo bruto.
- Replica estatistica, nao validacao experimental; nao e conselho clinico.
- Sem dados de paciente; sem payload restrito.
- O QC nao refaz o GWAS e nao substitui a analise do consorcio.

## Próximo passo

- Usar como camada de priorizacao genetica no `prion-integrated`.
- Nao refazer o GWAS; se aprofundar o fine-mapping, usar genotipos individuais e SuSiE/FINEMAP.
- Investigar a inflacao de lambda_GC antes de qualquer interpretacao mais forte dos p-values.
