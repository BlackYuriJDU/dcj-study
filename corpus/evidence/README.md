# Evidence — schema

Uma linha por evidência, em `evidence.jsonl`. Sem payload de fonte restrita; só o valor, a referência e o hash.

```json
{
  "evidence_id": "dcj-gwas:qc:lambda_gc",
  "study_id": "dcj-gwas",
  "track": "public",
  "source": "GCST90001389 / relatorio_qc_gwas_gcst90001389.md",
  "source_path": "pipeline/reports/relatorio_qc_gwas_gcst90001389.md",
  "source_line": 11,
  "script": "pipeline/scripts/qc_gwas_gcst90001389.py",
  "value": "1.0587",
  "unit": "lambda_gc",
  "context": "lambda GC do QC",
  "hash": "sha256:...",
  "license": "public",
  "retrieved": "2026-10-22",
  "payload": false
}
```

## Regras

- `evidence_id` único e estável: `<study_id>:<scope>:<key>`.
- `study_id` existe em `corpus/studies/INDEX.md`.
- `track` é `public`, `simulated` ou `real`.
- `source_path` é relativo à raiz do projeto e o arquivo existe.
- `source_line` é inteiro e aponta para a linha exata do fato.
- `script` é opcional; quando presente, é relativo à raiz do projeto.
- `value` é o valor textual exato; `unit` e `context` delimitam o significado.
- `hash` é `sha256:<64 hex>` do arquivo em `source_path`.
- O log de execução é local-only (`~/Documents/dcj-private/provenance/openscience/`); o corpus público não carrega `run_id`.
- `license` é explícita; fonte restrita = metadata-only com `payload:false`.
- Nunca incluir dados de paciente, segredos ou payload NC/GPL.

## Validação

`corpus/validation/` falha fechado se:

- o `evidence_id` duplicar;
- o `study_id` não existir;
- o `source_path` não existir ou escapar da raiz;
- `source_line` estiver ausente ou fora do arquivo;
- o `hash` não bater com o arquivo;
- a `license` estiver ausente ou o `payload` for `true` em fonte restrita.
