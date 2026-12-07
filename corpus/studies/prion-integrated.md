---
id: prion-integrated
title: "Corpus integrado A+B — GWAS + telas 2026"
track: public
cites:
  - dcj-gwas
  - gse160208
  - gse140069
  - cad5-ko
  - crispra-2026
status: active
question: "Quais alvos priônicos sobrevivem à interseção entre genética humana (GWAS) e perturbação funcional (CRISPRa/KO), com evidência rastreável e licença compatível?"
data:
  - "Derivado de dcj-gwas, gse160208, gse140069, crispra-2026 e cad5-ko"
  - "Sem coleta nova; sem dado de paciente"
methods:
  - "Priorização nominal: locus GWAS × hit de perturbação × expressão compatível"
  - "Evidence ledger + claims + numbers.json"
evidence:
  - "corpus/findings/prion-integrated.md"
  - "dcj-gwas:claim:001"
  - "gse160208:claim:002"
  - "gse140069:claim:003"
  - "gse160208:claim:005"
  - "gse140069:claim:005"
  - "cad5-ko:claim:001"
  - "crispra-2026:claim:001"
  - "prion-integrated:claim:001"
  - "prion-integrated:claim:002"
license: "Mista; cada estudo mantém seu gate. Nenhum payload NC/restrito no release."
owner: "biology-lead"
next: "B2 concluído: interseção nominal = 1 gene (PRNP), tautológico; 0 símbolos do crispra por licença. C (fine-mapping conjunto) pendente; B3 = decidir licença do depósito crispra e suplemento cad5. 2026-11-03: evidência externa de pós-GWAS registrada em claim:002 (abstract-only, não recalculada); a colocalização do STX6 que o pipeline já rodou ainda precisa ser ingerida no corpus."
---
# prion-integrated — corpus A+B

## Contexto

Este é o produto integrador: não uma nova tela, mas a **interseção rastreável** entre genética humana e perturbação funcional. O objetivo é entregar a laboratórios uma lista priorizada de alvos, com evidência e limites honestos.

## Dados

- `dcj-gwas` — loci genéticos humanos.
- `crispra-2026` — ganho de função.
- `cad5-ko` — perda de função.
- `gse160208` — expressão cerebral.
- `gse140069` — limite/validação negativa no sangue.

Nenhum dado novo. Nenhum dado de paciente. Nenhum payload NC/restrito.

## Critérios de inclusão (propostos)

Um gene entra na lista se tiver:

1. **Evidência genética:** locus GWAS reproduzido no mesmo sumstats ou variante em região regulatória do locus.
2. **Evidência funcional:** hit em CRISPRa **ou** core em CAD5, com direção registrada.
3. **Evidência de contexto:** expressão compatível em `gse160208` (quando disponível).
4. **Licença:** metadata-only permitido; sem payload restrito.
5. **Rastreabilidade:** `evidence_id` para cada critério.

A interseção é **nominal e documentada**, não um score estatístico inventado pelo agente.

## Saída

> O estudo está `active`: o mapa de lacunas existe (`corpus/findings/prion-integrated.md`), mas a integração plena ainda **não**; os caminhos abaixo seguem **a produzir** e não são evidência existente, exceto o próprio mapa.

- `corpus/findings/prion-integrated.md` — narrativa.
- `corpus/claims/prion-integrated.md` — claims atômicos.
- `corpus/numbers.json` — todos os números citados.
- `corpus/releases/` — manifesto com licença e public-face check.

## Invariantes

- Não iniciar antes de `dcj-gwas`, `crispra-2026` e `cad5-ko` estarem com evidência validada.
- Não calcular estatística nova; usar os números publicados e os do pipeline.
- Não misturar tracks; este estudo é `public`.
- Não copiar payload de CC-BY-NC/GPL.
- Não chamar a lista de "alvo terapêutico validado"; é hipótese priorizada.

## Próximo passo

1. Definir o schema de interseção (campos e critérios de inclusão).
2. Validar o schema com `control-evidence-ledger`.
3. Rodar a primeira interseção em modo dry-run, sem release.
4. Só depois produzir o relatório para laboratórios.
