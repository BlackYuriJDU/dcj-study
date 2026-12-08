# Claims — cad5-ko

Claims atômicos do estudo. Cada claim cita `evidence_ids` e `number_ids`; ambos resolvem em `corpus/evidence/evidence.jsonl` e `corpus/numbers.json`.

```json
[
  {
    "claim_id": "cad5-ko:claim:001",
    "study_id": "cad5-ko",
    "track": "public",
    "claim": "A tela em CAD5 validou 46 positivos/21 negativos no estado indiferenciado e 41/13 no diferenciado; 23 genes são core (21 positivos + 2 negativos), e 15 dos 21 positivos pertencem à biossíntese do âncora GPI.",
    "evidence_ids": [
      "cad5-ko:screen:46plus21minus",
      "cad5-ko:screen:41plus13minus",
      "cad5-ko:core:23",
      "cad5-ko:core:positive",
      "cad5-ko:core:negative",
      "cad5-ko:core:gpi_positive"
    ],
    "number_ids": [
      "cad5-ko:screen:46plus21minus",
      "cad5-ko:screen:41plus13minus",
      "cad5-ko:core:23",
      "cad5-ko:core:positive",
      "cad5-ko:core:negative",
      "cad5-ko:core:gpi_positive"
    ],
    "confidence": "high",
    "status": "supported",
    "limits": "Linhagem murina imortalizada (CAD5), knockout total; mede PrP de superfície, não infectividade. Artigo peer-reviewed e CC BY 4.0."
  },
  {
    "claim_id": "cad5-ko:claim:002",
    "study_id": "cad5-ko",
    "track": "public",
    "claim": "Dos 23 core, 8 são nomeados na prosa (Prnp, Men1, Mab21l2, Hand2, Dcaf7, Npbwr1, Mepce, Mdh2); os 15 genes GPI não são nomeados individualmente no texto e o suplemento não foi extraído.",
    "evidence_ids": [
      "cad5-ko:core:named_positive",
      "cad5-ko:core:named_negative",
      "cad5-ko:gate:no_supplement"
    ],
    "number_ids": [],
    "confidence": "high",
    "status": "supported",
    "limits": "A afirmação é sobre o que o texto principal nomeia. Não implica que os 15 genes GPI sejam desconhecidos: estão na Figura 6 e no suplemento, apenas não foram extraídos."
  },
  {
    "claim_id": "cad5-ko:claim:003",
    "study_id": "cad5-ko",
    "track": "public",
    "claim": "O inibidor de HSPA5/BiP HM03 (5 uM, 24 h) reduziu PrP de superfície nos estados indiferenciado e diferenciado, de forma qualitativa; o tamanho de efeito está no Supplemental Fig. 7 e não foi extraído.",
    "evidence_ids": [
      "cad5-ko:followup:HM03"
    ],
    "number_ids": [],
    "confidence": "medium",
    "status": "supported",
    "limits": "Declaração qualitativa do texto principal; sem magnitude, sem intervalo de confiança e sem teste estatístico extraído. Não é evidência de eficácia terapêutica."
  }
]
```
