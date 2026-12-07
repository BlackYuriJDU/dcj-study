# Releases — schema

Um release é um pacote publicável. Só existe depois que o ledger valida e o `public-face` check passa.

```json
{
  "release_id": "corpus-v0.1-draft",
  "study_id": "prion-integrated",
  "scope": "corpus",
  "track": "public",
  "status": "draft",
  "generated_at": "2026-10-22",
  "files": [
    { "path": "corpus/findings/dcj-gwas.md", "sha256": "sha256:..." }
  ],
  "excluded": [
    "MEMORIA.md",
    "memory/",
    "colaboracao/",
    "ARQUIVO_COMPLETO.md",
    "_PRIVADO_DCJ_NAO_COMPARTILHAR/"
  ],
  "licenses": {
    "dcj-gwas": "public",
    "crispra-2026": "CC-BY-NC-4.0-metadata-only",
    "cad5-ko": "metadata-only"
  },
  "validation": "corpus/validation/corpus-v0.1.json",
  "approved_by": null,
  "approved_at": null
}
```

`study_id` e obrigatorio pelo validador (deve existir no INDEX); `scope` declara o escopo real do pacote. No rascunho v0.1, `scope: corpus` indica que o release cobre o corpus inteiro, e `prion-integrated` e o estudo de integracao (status `active`), nao o escopo do release. Rascunho regenerado em 2026-10-25 apos B1 (mapa de lacunas); `approved_by` continua nulo.

O rascunho atual é `corpus/releases/corpus-v0.1.json`: **34 arquivos** com SHA-256, `approved_by: null`. `node corpus/validation/validate.mjs` passa com aviso de draft; `--release` falha até aprovação explícita.

> Correção de 2026-10-29: este parágrafo dizia "23 arquivos" e atribuía a regeneração a 2026-10-25. O manifest em disco tem 34 arquivos e o campo `generated_at` nele é `2026-10-22`. Contagem e data conferidas contra o arquivo, não contra a memória da sessão.

## Gate obrigatório

1. `evidence.jsonl` válido.
2. Todo número do release em `numbers.json`.
3. Todo claim com evidência.
4. Nenhum payload NC/GPL/restrito.
5. `public-face` check: sem `MEMORIA.md`, `memory/`, `colaboracao/`, `ARQUIVO_COMPLETO.md`, `_PRIVADO_DCJ_NAO_COMPARTILHAR/`.
6. Aprovação explícita do proprietário antes de publicar (push, Zenodo, e-mail).

## Regra

Release não aprovado é rascunho. Não faz push, não cria DOI, não envia para lab.
