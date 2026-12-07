# Findings — schema

Um arquivo por estudo, `findings/<study_id>.md`. É a narrativa legível do que o corpus sustenta — não o dump de análise.

## Regras

- Todo claim citado tem `claim_id`.
- Todo número citado existe em `corpus/numbers.json`, tem `number_id` e `evidence_id`, e aparece na tabela `## Números citados` (`number_id | valor | evidence_id`).
- Nenhum número novo é calculado aqui; finding não é lugar de análise.
- Separar explicitamente:
  - **Estabelecido** (evidência robusta);
  - **Sugerido** (evidência limitada);
  - **Não sustentado** (hipótese ou resultado frágil).
- Se o ledger não validar, o finding não é publicado.

## Estrutura sugerida

```markdown
# <study_id> — finding

## Pergunta
## O que sabemos
## O que sugerimos
## O que não sabemos
## Evidência (claims)
## Limites e licença
## Próximo passo
```
