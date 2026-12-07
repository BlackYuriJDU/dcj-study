# cad5-ko — finding

## Pergunta

Quais genes, quando nocauteados em CAD5, mudam a expressão de PrP^C na superfície — e o que isso acrescenta ao corpus sem virar promessa terapêutica?

## O que está estabelecido

- **Beauchemin & Supattapone (2026)**, *Scientific Reports*; DOI `10.1038/s41598-026-37137-2`; PMID `41565761`; PMCID `PMC12894898`; artigo **CC BY 4.0**, lido no texto completo.
- Tela CRISPR/Cas9 genoma-wide (biblioteca Brie, camundongo) em CAD5, linhagem neuronal-like infectível por príons, com FACS para PrP^C de superfície.
- Reguladores validados: **46 positivos / 21 negativos** no estado indiferenciado; **41 positivos / 13 negativos** no estado diferenciado.
- **23 genes core** compartilhados: **21 positivos + 2 negativos**. Desses 21 positivos, **15/21** estão na via de biossíntese do âncora GPI.
- Genes core nomeados na prosa: **Prnp, Men1, Mab21l2, Hand2, Dcaf7, Npbwr1** (positivos); **Mepce, Mdh2** (negativos). Membros GPI nomeados: **Pigf, Pgap2, Pigyl** (equivalente murino de PIGY).
- Follow-up farmacológico: **HM03** (inibidor de HSPA5/BiP), 5 µM por 24 h, reduziu PrP^C de superfície nos dois estados.

## O que está sugerido

- A abundância de PrP^C na superfície é limitada por um conjunto convergente de vias — **âncora GPI**, **N-glicosilação** e **proteostase de ER (HSPA5/BiP)** —, não por um único gene.
- Isso é compatível com a ideia de que modular tráfego/processamento reduz PrP de superfície sem mexer no gene.

## O que não está sustentado

- Tratar os 23 core como alvos terapêuticos validados: os autores **não testaram** se modular esses genes altera infectividade ou propagação.
- Dizer que reduzir PrP de superfície reduz toxicidade: o artigo não mede esse desfecho.
- A lista completa dos 23: só 8 são nomeados na prosa; os 15 GPI estão na Figura 6 e no suplemento, que **não foi extraído** (termos não verificados).
- O efeito quantitativo do HM03: está no Supplemental Fig. 7, fora do escopo extraído.

## Evidência (claims)

- `cad5-ko:claim:001` — números das duas telas e do core.
- `cad5-ko:claim:002` — genes core nomeados; suplemento não extraído.
- `cad5-ko:claim:003` — HM03 reduz PrP de superfície de forma qualitativa; sem tamanho de efeito.

## Números citados

| number_id | valor | evidence_id |
|---|---|---|
| `cad5-ko:screen:46plus21minus` | `46/21` | `cad5-ko:screen:46plus21minus` |
| `cad5-ko:screen:41plus13minus` | `41/13` | `cad5-ko:screen:41plus13minus` |
| `cad5-ko:core:23` | `23` | `cad5-ko:core:23` |
| `cad5-ko:core:positive` | `21` | `cad5-ko:core:positive` |
| `cad5-ko:core:negative` | `2` | `cad5-ko:core:negative` |
| `cad5-ko:core:gpi_positive` | `15/21` | `cad5-ko:core:gpi_positive` |

## Limites e licença

- Artigo **CC BY 4.0**; fatos do texto principal podem ser reusados com atribuição. Suplemento e depósitos Mendeley **não** foram verificados nem copiados.
- Modelo murino imortalizado (CAD5), knockout total — não é genética humana nem neurônio primário.
- **Conflito de interesse:** os autores declaram pedido de patente relacionado ao trabalho (`cad5-ko:coi:patent`). Isso pesa contra ler o resultado como “alvo terapêutico”.
- Nenhum dado de paciente; nada aqui é conselho clínico.

## Próximo passo

- Decidir, com aprovação, se vale verificar os termos do suplemento para obter os 15 genes GPI restantes.
- Levar HSPA5/GPI como **hipótese de mecanismo** — não como alvo — para a discussão do preprint.
