# Claims — dcj-gwas

Claims atomicos do estudo. Cada claim cita `evidence_ids` e `number_ids`; ambos resolvem em `corpus/evidence/evidence.jsonl` e `corpus/numbers.json`.

```json
[
  {
    "claim_id": "dcj-gwas:claim:001",
    "study_id": "dcj-gwas",
    "track": "public",
    "claim": "Um QC independente reproduz os tres loci publicados (PRNP, STX6, GAL3ST1) no mesmo sumstats, com sinal genomico-significativo; nao e replicacao independente em outra coorte.",
    "evidence_ids": [
      "dcj-gwas:locus:PRNP",
      "dcj-gwas:locus:STX6",
      "dcj-gwas:locus:GAL3ST1",
      "dcj-gwas:replication:3of3"
    ],
    "number_ids": [
      "dcj-gwas:locus:PRNP",
      "dcj-gwas:locus:STX6",
      "dcj-gwas:locus:GAL3ST1",
      "dcj-gwas:replication:3of3"
    ],
    "confidence": "high",
    "status": "supported",
    "limits": "Reproducao no mesmo sumstats (GCST90001389); independencia do pipeline, nao da amostra. Replica estatistica, nao validacao experimental. QC de primeira passada: sem strand, sem imputacao, lambda_GC=1.0587. Nao refaz o GWAS."
  },
  {
    "claim_id": "dcj-gwas:claim:002",
    "study_id": "dcj-gwas",
    "track": "public",
    "claim": "O sinal de STX6 e um bloco haplotipico coeso: 98.1% da massa posterior em r2>=0.8 no painel ALL; rs3747957 (indice Brain 2025) esta presente com p=9.74e-09.",
    "evidence_ids": [
      "dcj-gwas:finemap:STX6_posterior",
      "dcj-gwas:finemap:rs3747957"
    ],
    "number_ids": [
      "dcj-gwas:finemap:STX6_posterior",
      "dcj-gwas:finemap:rs3747957"
    ],
    "confidence": "medium",
    "status": "supported",
    "limits": "ABF aproximado, sem modelo conjunto (SuSiE/FINEMAP); populacao ALL; rs3747957 e um indice, nao a variante causal."
  },
  {
    "claim_id": "dcj-gwas:claim:003",
    "study_id": "dcj-gwas",
    "track": "public",
    "claim": "O sinal de GAL3ST1 se concentra em duas variantes comuns em LD forte (rs2267158 e chr22:30,953,295; r2 0.80 no painel ALL): 100.0% da massa posterior em r2>=0.8.",
    "evidence_ids": [
      "dcj-gwas:finemap:GAL3ST1_posterior",
      "dcj-gwas:locus:GAL3ST1"
    ],
    "number_ids": [
      "dcj-gwas:finemap:GAL3ST1_posterior",
      "dcj-gwas:locus:GAL3ST1"
    ],
    "confidence": "medium",
    "status": "supported",
    "limits": "Fine-mapping nao identifica a variante causal; as duas variantes nao se separam com estes dados. Ate 2026-12-23 este claim dizia o contrario (lead fora do painel, haplotipo raro), por erro nosso (CORRECOES.md)."
  },
  {
    "claim_id": "dcj-gwas:claim:004",
    "study_id": "dcj-gwas",
    "track": "public",
    "claim": "O QC tem inflacao modesta (lambda_GC=1.0587) e 41 hits GWS em 6,314,492 variantes; os p-values devem ser lidos com essa ressalva.",
    "evidence_ids": [
      "dcj-gwas:qc:lambda_gc",
      "dcj-gwas:qc:variant_count",
      "dcj-gwas:qc:gws_hits"
    ],
    "number_ids": [
      "dcj-gwas:qc:lambda_gc",
      "dcj-gwas:qc:variant_count",
      "dcj-gwas:qc:gws_hits"
    ],
    "confidence": "high",
    "status": "supported",
    "limits": "Lambda aproximado de beta/SE; nao e prova de estratificacao nem correcao dos p-values; o QC nao substitui a analise do consorcio."
  },
  {
    "claim_id": "dcj-gwas:claim:005",
    "study_id": "dcj-gwas",
    "track": "public",
    "claim": "O sinal de PRNP e um bloco haplotipico coeso: 58.9% da massa posterior em r2>=0.8 e 100% em r2>=0.50.",
    "evidence_ids": [
      "dcj-gwas:finemap:PRNP_posterior",
      "dcj-gwas:locus:PRNP"
    ],
    "number_ids": [
      "dcj-gwas:finemap:PRNP_posterior",
      "dcj-gwas:locus:PRNP"
    ],
    "confidence": "medium",
    "status": "supported",
    "limits": "ABF aproximado, sem modelo conjunto; dos 41 hits GWS, 16 estao em PRNP, 23 em STX6 e 2 em GAL3ST1 (v0.5; a divisao anterior de 30 em PRNP estava errada); nao identifica a variante causal."
  },
  {
    "claim_id": "dcj-gwas:claim:006",
    "study_id": "dcj-gwas",
    "track": "public",
    "claim": "A tabela de n por estrato de MAF no preprint usa a mesma amostra sistematica de 1 em 10 do lambda (631,449 de 6,314,492 variantes) e passou a coincidir com a tabela do relatorio de lambda: 162,618/266,332/164,460/38,039, com lambda identicos por estrato.",
    "evidence_ids": [
      "dcj-gwas:qc:lambda_strata_n_preprint",
      "dcj-gwas:qc:lambda_strata_n_report"
    ],
    "number_ids": [
      "dcj-gwas:qc:lambda_strata_n_preprint",
      "dcj-gwas:qc:lambda_strata_n_report"
    ],
    "confidence": "high",
    "status": "supported",
    "limits": "Correcao aplicada em 2026-11-01: a tabela do preprint deriva agora da mesma amostra do lambda. Os 6,314,492 sao o total de variantes do QC; o lambda e estimado na amostra sistematica de 631,449, e os n por estrato tambem."
  },
  {
    "claim_id": "dcj-gwas:claim:007",
    "study_id": "dcj-gwas",
    "track": "public",
    "claim": "O sinal de STX6 colocaliza com o eQTL cerebral de STX6: PP.H4 = 0.9796 na meta de 5 coortes (2.156 amostras pela metadata r8; ~2.009 estimadas pela MAF dos arquivos) com os priors padrao do coloc; 0.8277 com p12 = 1e-6. O resultado reproduz Jones et al. 2020 e Kucukali et al. 2025; nao e mediacao nem descoberta nova.",
    "evidence_ids": [
      "dcj-gwas:coloc:meta_h4",
      "dcj-gwas:coloc:meta_h3",
      "dcj-gwas:coloc:meta_h4_p12_1e6",
      "dcj-gwas:coloc:meta_n",
      "dcj-gwas:coloc:r_crosscheck"
    ],
    "number_ids": [
      "dcj-gwas:coloc:meta_h4",
      "dcj-gwas:coloc:meta_h3",
      "dcj-gwas:coloc:meta_h4_p12_1e6",
      "dcj-gwas:coloc:meta_n",
      "dcj-gwas:coloc:r_crosscheck"
    ],
    "confidence": "medium",
    "status": "supported",
    "limits": "Assume no maximo um sinal causal por traco e nao modela LD; PP.H4 e sensivel a p12; eQTL de tecido adulto bulk (DLPFC/cerebelo); GTEx DLPFC e cerebelo compartilham doadores; colocalizacao nao e mediacao; o resultado nao e novo."
  }
]
```
