# Claims — crispra-2026

Claims atômicos do estudo. Cada claim cita `evidence_ids` e `number_ids`; ambos resolvem em `corpus/evidence/evidence.jsonl` e `corpus/numbers.json`.

```json
[
  {
    "claim_id": "crispra-2026:claim:001",
    "study_id": "crispra-2026",
    "track": "public",
    "claim": "O preprint reporta 19.839 genes-alvo, 22.442 perturbações, 531 genes com efeito significativo e 45/50 confirmações (90%); os valores são os publicados, não recalculados.",
    "evidence_ids": [
      "crispra-2026:scale:genes",
      "crispra-2026:scale:perturbations",
      "crispra-2026:hits:531",
      "crispra-2026:validation:45of50",
      "crispra-2026:validation:rate"
    ],
    "number_ids": [
      "crispra-2026:scale:genes",
      "crispra-2026:scale:perturbations",
      "crispra-2026:hits:531",
      "crispra-2026:validation:45of50",
      "crispra-2026:validation:rate"
    ],
    "confidence": "medium",
    "status": "supported",
    "limits": "Preprint sem revisão por pares e sem PMID; números lidos do abstract/core do Europe PMC, não do suplemento."
  },
  {
    "claim_id": "crispra-2026:claim:002",
    "study_id": "crispra-2026",
    "track": "public",
    "claim": "A lista de 531 hits não foi extraída: a licença CC BY-NC 4.0 com open_access=false mantém o corpus em metadata-only, de modo que 0 símbolos gênicos estão disponíveis para interseção nominal.",
    "evidence_ids": [
      "crispra-2026:gate:no_hit_list"
    ],
    "number_ids": [],
    "confidence": "high",
    "status": "supported",
    "limits": "É uma afirmação sobre o estado do corpus e da licença, não sobre a biologia. Se o depósito de dados tiver licença própria e permissiva, o gate pode ser revisto com aprovação."
  }
]
```
