---
id: crispra-2026
title: "CRISPRa arrayed 2026 — moduladores da abundância de PrPC"
track: public
status: active
question: "Quais genes, quando superexpressos em tela CRISPRa arrayed (TR-FRET de PrPC em glioblastoma), modulam a abundância de PrPC, e como integrá-los ao corpus DCJ?"
data:
  - "Paper externo: Trevisan et al. (2026) — preprint bioRxiv, DOI 10.64898/2026.03.01.707423; 19.839 genes, 22.442 perturbações, 531 hits"
  - "Metadados e números extraídos (sem payload); lista de 531 hits bloqueada pela licença"
methods:
  - "Curadoria de metadados (metadata-only)"
  - "Verificação do gate de licença; nenhuma tentativa de contorno"
evidence:
  - "Snapshot de metadados: corpus/evidence/external/crispra-2026.json (hash no evidence.jsonl)"
  - "DOI resolvido: 10.64898/2026.03.01.707423 (bioRxiv, 2026-03-02; Europe PMC PPR1221525; sem PMID — preprint)"
  - "Licença CC BY-NC 4.0 + open_access=false → 0 símbolos de hit disponíveis"
license: "CC-BY-NC 4.0 confirmada no landing page (2026-10-25) → metadata-only; sem payload no repo; sem uso comercial."
owner: "biology-lead"
next: "B3: verificar se o depósito de dados tem licença própria e permissiva; só então a interseção gênica (0 → 531 símbolos) passa a ser calculável. Acompanhar a versão peer-reviewed."
---
# crispra-2026 — CRISPRa arrayed

## Contexto

Tela de superexpressão em larga escala que mede a abundância de PrPC (substrato da propagação priônica); não mede PrPSc nem infectividade (rótulo corrigido em 2026-11-03 após conferir o resumo do preprint). É a metade "perturbação funcional" do corpus A+B; a outra metade é a genética humana do `dcj-gwas`.

## Dados

- Paper externo: **Trevisan et al. (2026)**, preprint bioRxiv — DOI `10.64898/2026.03.01.707423` (postado 2026-03-02; Europe PMC PPR1221525; sem PMID, não peer-reviewed).
- Escala: **19.839 genes**, **22.442 perturbações**, **531 hits**, **45/50 validados**.
- Acesso: **metadados e números** extraídos; a **lista de 531 hits não está disponível** (CC BY-NC 4.0, `open_access=false`).

## Métodos

1. Resolver DOI/PMID e registrar a citação completa.
2. Extrair a lista de hits como **metadata-only** (símbolo, ID, direção, força, critério), com atribuição.
3. Cruzar nominalmente com:
   - loci do `dcj-gwas` (PRNP, STX6, GAL3ST1);
   - genes diferencialmente expressos do `gse160208`;
   - core do `cad5-ko`.
4. Registrar cada hit citado com `evidence_id` e a licença.
5. Não recalcular estatística da tela; usar apenas os números publicados.

## Números-chave

| Número | Valor | Onde confirmar |
|---|---|---|
| Genes | 19.839 | paper (Trevisan et al., 2026) |
| Perturbações | 22.442 | idem |
| Hits | 531 | idem |
| Validação | 45/50 | idem |

## Evidência registrada

- `crispra-2026:scale:genes`, `crispra-2026:scale:perturbations`
- `crispra-2026:hits:531`, `crispra-2026:validation:45of50`, `crispra-2026:validation:rate`
- `crispra-2026:gate:no_hit_list`
- Snapshot: `corpus/evidence/external/crispra-2026.json`

## Licença e limites

- **CC-BY-NC 4.0.** Não redistribuir payload; não usar comercialmente; citar atribuição.
- 531 hits não são 531 alvos validados; 45/50 é a validação da tela, não em modelo humano.
- A lista é hipótese geradora, não alvo terapêutico.

## Pendências

- DOI resolvido; PMID inexistente (preprint). Acompanhar a versão peer-reviewed.
- A lista de hits não foi extraída; não se sabe se o depósito de dados tem licença própria.
- Conferência de 2026-11-03: a licença CC BY-NC foi confirmada por três fontes independentes (API do bioRxiv, página do bioRxiv e Europe PMC); um espelho de terceiros que listava CC BY está errado. O texto do preprint cita seção "Data Records", código no GitHub e uma plataforma web, mas **não declara repositório, DOI nem licença para os dados**; o endereço do GitHub citado retornou 404 e a plataforma não foi confirmada. Portanto o depósito segue **não localizado** e não se infere licença dele (inferir "NC" ou "livre" seria especulação).
- O gate metadata-only está registrado; nenhuma linha de hit entrou no corpus.

## Próximo passo

- Verificar (B3, com aprovação) a licença do depósito de dados declarado no preprint. Se for permissiva, a interseção gênica passa de 0 para até 531 símbolos.
- Manter os números publicados como estão; não recalcular a tela.
- Não tratar 45/50 como validação em modelo humano.
