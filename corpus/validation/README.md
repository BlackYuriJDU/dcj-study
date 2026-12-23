# Validation — fail-closed

Validadores do corpus. Se qualquer um falhar, o release não sai. Implementado em 2026-10-22; rode com Node 20+.

## Checks obrigatórios

| Check | O que valida | Falha se |
|---|---|---|
| `schema` | frontmatter dos cards + JSONL/JSON | campo ausente ou tipo errado |
| `study` | `study_id` existe no INDEX | id órfão |
| `track` | `public|simulated|real` | valor inválido |
| `evidence` | `evidence_id` resolve para `source_path:source_line` + hash | id não resolve |
| `numbers` | todo número citado está em `numbers.json`, na evidência e na linha citada da fonte | número sem `evidence_id`, diferente da evidência ou ausente da linha (exceção declarada em `derived`) |
| `claims` | todo claim tem evidência | claim vazio |
| `license` | fonte restrita não tem payload | payload NC/GPL/restrito |
| `public-face` | release não inclui arquivos privados | arquivo proibido presente |
| `secrets` | nada de `.env`/token/`.tavily_key` | segredo encontrado |

## Comandos

```bash
node corpus/validation/validate.mjs
node corpus/validation/validate.mjs --release
```

Rodada de 2026-10-29: `ok: true`; **77 evidências, 71 números, 27 claims e 7 findings**. `public-face` deixa de ser `skipped` assim que existe release manifest — hoje ela roda e passa com aviso de draft (`approved_by: null`); `--release` falha enquanto não houver aprovação explícita.

> Correção de 2026-10-29: esta seção dizia "Rodada de 2026-10-22 — 47 evidências, 47 números, 16 claims e 3 findings" e afirmava que `public-face` ficava `skipped`. Os dois pontos estavam desatualizados: os números cresceram e o manifest `corpus-v0.1.json` já existe, então o check roda.

## Nota de 2026-10-25: `cites` em estudo de integração

Um card de estudo de integração pode declarar `cites: [<study_id>...]`. O finding desse estudo pode citar `number_id` dos estudos declarados, desde que o `track` seja o mesmo do card; o número continua pertencendo ao estudo de origem. Citação cross-study não declarada continua falhando (`belongs to ... (declare it in cites)`), e `cites` apontando para estudo inexistente falha no `schema`.

## Contrato de saída

```json
{
  "ok": false,
  "checks": [
    { "name": "evidence", "ok": false, "errors": ["..."] }
  ]
}
```

Exit code `0` = todos passaram; `!= 0` = falha. O agente não "conserta" o release para passar; ele reporta e devolve ao `biology-lead`.

## Regra

Validação é read-only. Quem valida não edita o corpus; quem edita não assina a validação.
