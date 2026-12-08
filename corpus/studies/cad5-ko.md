---
id: cad5-ko
title: "CRISPR KO em CAD5 — reguladores de PrP de superfície"
track: public
status: active
question: "Quais genes, quando nocauteados em CAD5, aumentam ou reduzem a PrP de superfície, e como isso complementa a tela CRISPRa?"
data:
  - "Paper externo: Beauchemin & Supattapone (2026), Sci Rep — DOI 10.1038/s41598-026-37137-2; PMID 41565761; PMCID PMC12894898"
  - "Texto principal lido (CC BY 4.0); 46+/21- e 41+/13-, 23 core, 15/21 GPI; 8 genes nomeados na prosa"
methods:
  - "Curadoria de metadados e do texto principal (main-text-only)"
  - "Cruzamento nominal com crispra-2026, dcj-gwas e gse160208"
evidence:
  - "Snapshot de metadados: corpus/evidence/external/cad5-ko.json (hash no evidence.jsonl)"
  - "DOI/PMID resolvidos: 10.1038/s41598-026-37137-2 / PMID 41565761 / PMCID PMC12894898"
  - "Licença do artigo: CC BY 4.0; suplemento e depósitos Mendeley não verificados → não extraídos"
  - "cad5-ko:claim:001, cad5-ko:claim:002, cad5-ko:claim:003"
license: "CC BY 4.0 (artigo, verificado no full text em 2026-10-25); suplemento não verificado → não extraído."
owner: "biology-lead"
next: "B3: decidir se vale verificar os termos do suplemento para completar os 15 genes GPI e o efeito quantitativo do HM03."
---
# cad5-ko — CRISPR KO em CAD5

## Contexto

Tela de perda de função em células CAD5, complementar à CRISPRa: uma varredura de genes que aumentam ou reduzem a PrP de superfície. O desfecho é a expressão de PrP na superfície celular, não propagação nem infectividade (rótulo corrigido em 2026-11-03 após leitura do texto completo; o artigo não mede PrPSc). É a segunda metade da evidência de perturbação funcional.

## Dados

- Paper externo: **Beauchemin & Supattapone (2026)**, *Sci Rep* — DOI `10.1038/s41598-026-37137-2`; PMID 41565761; PMCID PMC12894898.
- Escala: **46+/21−** (indiferenciado) e **41+/13−** (diferenciado); **23 genes core** (21+/2−), com **15/21** dos positivos na via do âncora GPI.
- Nomeados na prosa: Prnp, Men1, Mab21l2, Hand2, Dcaf7, Npbwr1 (positivos); Mepce, Mdh2 (negativos). GPI nomeados: Pigf, Pgap2, Pigyl.
- Acesso: texto principal **CC BY 4.0** lido; **suplemento e depósitos Mendeley não verificados nem extraídos**.

## Métodos

1. Resolver DOI/PMID e registrar a citação completa.
2. Verificar a licença do paper **e** a do suplemento (são coisas diferentes).
3. Extrair os 23 core como metadata-only: símbolo, ID, direção, critério.
4. Cruzar com:
   - hits do `crispra-2026`;
   - loci do `dcj-gwas`;
   - DEGs do `gse160208`.
5. Registrar cada gene citado com `evidence_id` e licença.

## Números-chave

| Número | Valor | Onde confirmar |
|---|---|---|
| Aumentam / reduzem (primeira tela) | 46+ / 21− | paper (Beauchemin & Supattapone, 2026) |
| Aumentam / reduzem (segunda tela) | 41+ / 13− | idem |
| Core | 23 (21+ / 2−) | idem |
| Core positivo na via GPI | 15/21 | idem |
| Nomeados na prosa | 8 de 23 | idem |

## Evidência registrada

- `cad5-ko:screen:46plus21minus`, `cad5-ko:screen:41plus13minus`
- `cad5-ko:core:23`, `cad5-ko:core:positive`, `cad5-ko:core:negative`, `cad5-ko:core:gpi_positive`
- `cad5-ko:core:named_positive`, `cad5-ko:core:named_negative`
- `cad5-ko:followup:HM03`, `cad5-ko:coi:patent`, `cad5-ko:gate:no_supplement`
- Snapshot: `corpus/evidence/external/cad5-ko.json`

## Licença e limites

- A licença do artigo não é automaticamente a licença dos dados suplementares; verificar separadamente.
- Texto principal CC BY 4.0: os 8 genes nomeados e os números das telas foram registrados com atribuição.
- Nada do suplemento, das figuras ou dos depósitos Mendeley foi copiado.
- 23 core é uma interseção de telas; não é validação terapêutica. Os autores declaram pedido de patente relacionado.

## Pendências

- Suplemento não verificado → os 15 genes GPI e o efeito quantitativo do HM03 seguem fora do corpus.
- A lista dos 23 não está completa: só 8 nomeados na prosa.

## Próximo passo

- Decidir (B3) se vale verificar os termos do suplemento para completar os 15 GPI.
- Manter HSPA5/GPI como hipótese de mecanismo; não como alvo.
- A interseção nominal já foi calculada em `prion-integrated` (1 gene, tautológico).
