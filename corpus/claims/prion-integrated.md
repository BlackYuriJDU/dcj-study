# Claims — prion-integrated

Claims atômicos do estudo de integração. Cada claim cita `evidence_ids` e `number_ids`; ambos resolvem em `corpus/evidence/evidence.jsonl` e `corpus/numbers.json`.

```json
[
  {
    "claim_id": "prion-integrated:claim:001",
    "study_id": "prion-integrated",
    "track": "public",
    "claim": "A interseção nominal entre os 3 loci GWAS reproduzidos no mesmo sumstats e os genes core do cad5-ko nomeados na prosa contém 1 gene, PRNP; o match é tautológico porque Prnp é o próprio readout da tela. O crispra-2026 contribui 0 símbolos por gate de licença, então a interseção gênica não produz alvo.",
    "evidence_ids": [
      "prion-integrated:intersection:gene_count",
      "prion-integrated:intersection:crispra_symbols"
    ],
    "number_ids": [
      "prion-integrated:intersection:gene_count",
      "prion-integrated:intersection:crispra_symbols"
    ],
    "confidence": "high",
    "status": "supported",
    "limits": "Match nominal, exato e case-insensitive, sem sinônimos nem expansão de via; 15 dos 23 core não são nomeados na prosa. Não é score, não é colocalização e não é validação de alvo."
  },
  {
    "claim_id": "prion-integrated:claim:002",
    "study_id": "prion-integrated",
    "track": "public",
    "claim": "Duas análises pós-GWAS publicadas, que reutilizam o mesmo GWAS de sCJD com QTLs diferentes (Küçükali 2025; Jiang 2024), nomeiam STX6 e PDIA4 entre os genes priorizados; em camundongos, o nocaute de Stx6 alonga a incubação priônica de forma modesta.",
    "evidence_ids": [
      "prion-integrated:external:kucukali_stx6",
      "prion-integrated:external:kucukali_pdia4",
      "prion-integrated:external:jiang_targets",
      "prion-integrated:external:jones2023_stx6_ko"
    ],
    "number_ids": [],
    "confidence": "medium",
    "status": "supported",
    "limits": "Nível abstract-only, nada recalculado aqui. As duas análises não são independentes entre si (mesmo GWAS). Gene nomeado por colocalização ou MR é hipótese de risco mediado por expressão, não alvo validado. O efeito do nocaute em camundongo é modesto e há relato de ausência de efeito em modelo celular. A colocalização do STX6 está registrada em `dcj-gwas:claim:007` (PP.H4 = 0.98 com os priors padrão; 0.83 com p12 = 1e-6) e não é mediação. Não substitui o fine-mapping conjunto (C)."
  }
]
```
