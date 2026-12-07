# Corpus — DCJ

> Camada de evidência do projeto **dcj-study**. Tudo aqui é rastreável, licenciado e separado por estudo e por trilha. Nada entra por "parece razoável".

## Por que existe

O projeto já tem `pipeline/` (código e relatórios), `research/` (estado da arte e datasets) e `preprint/` (manuscrito). O log de execuções fica **fora do repositório** (local-only); o corpus público não depende dele. Falta uma camada que responda, para cada afirmação:

1. **De qual estudo isso veio?**
2. **Qual é a evidência exata (source_path:source_line, script, hash)?**
3. **Qual a licença e o que pode ser publicado?**
4. **Isso é dado público, simulado ou real?**

O `corpus/` é essa camada. Ele não substitui o `pipeline/`: ele **cita** o pipeline.

## Estrutura

```
corpus/
├── README.md
├── numbers.json          # todo número publicado, com evidence_id
├── studies/              # um card por estudo (registry)
│   ├── INDEX.md
│   └── <study_id>.md
├── findings/             # narrativa por estudo
├── claims/               # claims atômicos + evidence_ids
├── evidence/             # evidence.jsonl (uma linha por evidência)
├── releases/             # manifesto de release + hashes + licença + public-face
└── validation/           # validadores fail-closed
```

## Princípios

- **Isolamento de estudo:** todo artefato carrega `study_id`. Um claim não mistura estudos.
- **Trilha explícita:** `track: public | simulated | real`. A trilha real nunca recebe dado de paciente; a simulada nunca vira prontuário.
- **Evidência ou não aconteceu:** todo número tem `evidence_id` resolvível para `source_path:source_line`, `script` e hash SHA-256.
- **Fail-closed:** se o ledger não valida, o relatório não sai.
- **Licença antes de conteúdo:** fonte `license-required` ou `non-commercial` entra como ID + data + hash, nunca como payload.
- **Public face:** o material privado (notas de caso, cartas, dossiê) mora fora do repositório, em `~/Documents/dcj-private/`; o release público não o inclui.
- **Sem segredos:** `.env`, `.tavily_key` e credenciais nunca entram aqui.

## Escrita permitida

| Caminho | Quem escreve | Observação |
|---|---|---|
| `corpus/` | `biology-lead` | camada nova; é o foco desta fase |
| `preprint/`, `pipeline/`, `tests/`, `research/` | ninguém sem aprovação | somente leitura para o lead |

## Schema do card de estudo

```yaml
---
id: <slug>
title: <título>
track: public | simulated | real
cites: # opcional: só em estudo de integração; lista os study_id de origem dos number_id citados
  - <study_id de origem>
status: done | active | planned
question: <pergunta única>
data:
  - <caminho ou fonte>
methods:
  - <script ou método>
evidence:
  - <evidence_id ou relatório>
license: <licença e limite>
owner: <quem mantém>
next: <próximo passo>
---
```

`cites` é opcional e existe só em estudo de integração. Números citados por um finding de integração precisam pertencer a estudos listados em `cites`, com o mesmo `track`; o número continua pertencendo ao estudo de origem.

## Schema da linha de evidência (`evidence/evidence.jsonl`)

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

Regras: uma linha = um objeto JSON; `evidence_id` único; `source_path` relativo à raiz do projeto; `source_line` inteiro dentro do arquivo; `script` é opcional; `hash` SHA-256 obrigatório; `payload` sempre `false` para fonte restrita. O validador exige `source_path` existente e `source_line` válido.

## Schema do claim (`claims/<study_id>.md`)

```json
{
  "claim_id": "study:claim:001",
  "study_id": "dcj-gwas",
  "track": "public",
  "claim": "Os três loci publicados são reproduzidos no QC do mesmo sumstats.",
  "evidence_ids": ["dcj-gwas:locus:PRNP", "dcj-gwas:locus:STX6", "dcj-gwas:locus:GAL3ST1"],
  "number_ids": ["dcj-gwas:qc:lambda_gc"],
  "confidence": "high",
  "status": "supported",
  "limits": "Réplica estatística, não validação experimental."
}
```

## `numbers.json`

```json
{
  "schema_version": 1,
  "updated": null,
  "numbers": []
}
```

Cada item: `{ "number_id": "...", "study_id": "...", "value": "...", "unit": "...", "evidence_id": "...", "context": "..." }`. Todo número citado em claim ou finding precisa de `number_id`; o valor tem de bater com o finding.

## Logs de execução (local-only)

- O log de runs (`runs.jsonl`, `provenance.jsonl`) fica em `~/Documents/dcj-private/provenance/openscience/`, **fora do repositório**.
- O corpus público **não** carrega `run_id`: a prova pública é o par `source_path:source_line` + hash SHA-256 do arquivo-fonte.
- Se uma execução futura precisar de log, registre-o no diretório local; não versione o log.

## O que nunca entra aqui

- Dados de paciente real, prontuário, exames nominais ou qualquer identificador.
- Payload de fonte restrita/não comercial (CC-BY-NC, GPL, license-required).
- Segredos, tokens, `.env`, `.tavily_key`.
- Número sem `evidence_id`.
- Claim sem `study_id` e sem `track`.
