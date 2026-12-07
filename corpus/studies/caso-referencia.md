---
id: caso-referencia
title: "Caso Referência — dossiê simulado MM1"
track: simulated
status: active
question: "O caso simulado atende aos critérios CDC/NPDPSC para sCJD MM1, e quais exames são compatíveis com o quadro?"
data:
  - "caso_referencia/dossie_clinico.md"
  - "caso_referencia/linha_do_tempo.csv"
  - "caso_referencia/exames_simulados.csv"
  - "caso_referencia/fontes.md"
methods:
  - "pipeline/scripts/analise_caso_referencia.py"
  - "pipeline/scripts/ponte_caso_referencia.py"
evidence:
  - "pipeline/reports/relatorio_caso_referencia.md"
  - "pipeline/reports/relatorio_ponte_caso_referencia.md"
license: "Projeto (material simulado e didático)."
owner: "biology-lead"
next: "Registrar os 5 itens de evidência abaixo (hoje zero registros) ou aceitar que 'done' não se aplica; usar apenas como material didático."
---
# caso-referencia — dossiê simulado

## Contexto

Trilha **simulada** do projeto: um caso MM1 genérico, construído a partir da literatura, para testar o pipeline e produzir material didático. **Não representa pessoa real.**

## Dados

- `caso_referencia/dossie_clinico.md` — dossiê v0.2.
- `caso_referencia/linha_do_tempo.csv` — evolução temporal.
- `caso_referencia/exames_simulados.csv` — exames compatíveis.
- `caso_referencia/fontes.md` — fontes que sustentam o caso.

## Métodos

- `analise_caso_referencia.py` — validação contra critérios CDC/NPDPSC.
- `ponte_caso_referencia.py` — tabela-ponte entre cada achado simulado e a evidência na coorte real.
- Relatórios: `relatorio_caso_referencia.md`, `relatorio_ponte_caso_referencia.md`.

## Números-chave

| Número | Valor | Onde confirmar |
|---|---|---|
| Versão do dossiê | v0.2 | `caso_referencia/dossie_clinico.md` |
| Critério | CDC/NPDPSC para sCJD | `relatorio_caso_referencia.md` |
| Paciente real | nenhum | regra do projeto |

## Evidência a registrar

> **Nenhum destes 5 itens está registrado** em `evidence.jsonl` / `numbers.json` /
> `claims/` / `findings/` (verificado em 2026-10-29). Por isso o status voltou de
> `done` para `active`: pela legenda do INDEX, `done` exige "evidência validada e
> registrada", e o estudo não tem nenhum registro no ledger.

- `caso-referencia:criteria:cdc`
- `caso-referencia:timeline:onset`
- `caso-referencia:exam:rt-quic`
- `caso-referencia:exam:mri`
- `caso-referencia:bridge:cohort`

## Licença e limites

- Material do projeto, simulado e didático.
- **Nunca** tratar como prontuário, diagnóstico ou dado de paciente.
- Não usar para especular sobre o caso real.

## Próximo passo

- Manter como fixture de teste e material de famílias/labs.
- Se o pipeline mudar, revalidar o caso contra os critérios e registrar a nova evidência.
