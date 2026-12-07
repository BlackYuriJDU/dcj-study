# Claims — schema

Um arquivo por estudo, `claims/<study_id>.md`, com um bloco JSON por claim (ou uma tabela equivalente). Cada claim é atômico e rastreável.

```json
{
  "claim_id": "dcj-gwas:claim:001",
  "study_id": "dcj-gwas",
  "track": "public",
  "claim": "Os três loci publicados são reproduzidos no QC do mesmo sumstats.",
  "evidence_ids": [
    "dcj-gwas:locus:PRNP",
    "dcj-gwas:locus:STX6",
    "dcj-gwas:locus:GAL3ST1"
  ],
  "number_ids": ["dcj-gwas:qc:lambda_gc"],
  "confidence": "high",
  "status": "supported",
  "limits": "Réplica estatística, não validação experimental."
}
```

## Regras

- `claim_id` único e estável.
- `study_id` existe; `track` é válido.
- Pelo menos um `evidence_id` resolvível.
- Todo número citado tem `number_id` correspondente em `numbers.json`; o claim carrega `number_ids`.
- `confidence` é epistêmica (`high|medium|low`), não um p-valor.
- `status` é `supported|contested|unsupported`.
- `limits` é obrigatório: o que o claim **não** prova.
- Claim sem evidência não entra; claim com número fora de `numbers.json` não entra.

## Separação

- `supported` — evidência resolve e sustenta.
- `contested` — evidência conflita ou é frágil.
- `unsupported` — hipótese sem evidência; pode existir, mas não vira conclusão.
