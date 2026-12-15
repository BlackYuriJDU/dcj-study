# Triagem — classes B, C e fora de escopo

Classe A está em `CATALOGO.json`. Este arquivo lista tudo o que **não** é Trilho A e por quê. Gerado à mão no PR 0 e conferido por `scripts/verifica_catalogo.py` (cada ID aqui tem de existir no catálogo com a mesma classe).

## Classe B — relevante, sem desfecho primário confirmatório

| ID | Status | Motivo |
|---|---|---|
| GSE214374 | pendente_verificacao | 6 bibliotecas humanas; doadores e condição a confirmar no GEO antes de qualquer primário |
| GSE214376 | superserie | Supersérie de GSE214373 + GSE214374; não é unidade de análise |
| PXD050656 | pendente_verificacao | Composição (sCJD × genético × pré-sintomático) não confirmada |
| HPA-PRNP | referencia_controle | Tecido normal, sem sCJD |
| GTEx-PRNP | referencia_controle | Tecido normal; genótipos via dbGaP (DUA) |
| CDC-WONDER-MCD | agregado_descritivo | Vigilância agregada |
| NPDPSC-tabelas | agregado_descritivo | Vigilância agregada |
| HealthInfobase-CJD | agregado_descritivo | Vigilância agregada |
| EuroCJD | sob_pedido | Proposta formal (contato externo) |
| UK-NCJDRSU-biobank | sob_pedido | Material Access Agreement |
| PRN100 | sob_pedido | Dados individuais sob pedido; ensaio clínico |

## Classe C — fora do escopo de sCJD humana ou inviável com os recursos

| ID | Status | Motivo |
|---|---|---|
| GSE90977 | fora_de_escopo_especie | ***Mus musculus***, 16 amostras (modelo animal). O catálogo local o listava como sCJD humana: ver `IMPACTO.md` IMP-001 |
| PRJEB57720 | inviavel_recursos | WGS de cérebro sCJD (150–250 GB FASTQ): excede 30 GB de disco e 16 GB de RAM da VM de nuvem e exige ferramentas fora de `requirements.txt`; sem gasto autorizado. Escopo é sCJD humana; a exclusão é por recursos, não por escopo |
| GSE198063 | fora_de_escopo_especie | Camundongo |
| GSE184767 | fora_de_escopo_especie | Camundongo |
| GSE40562 | comparador_genetico | Insônia familiar fatal (PRNP D178N) |
| GSE30643 | comparador_genetico | gCJD G114V, caso único + controle |
| PRJNA309000 | comparador_genetico | gCJD V180I |
| mgh_prnp_freeze2 | comparador_genetico | Portadores de mutação PRNP (príon genético) |
| NCT05124392 | sem_dataset | Registro de ensaio sem dataset público |

## Notas de contagem

- GSE124571: 21 amostras = 20 doadores (10 sCJD, 10 controles) + 1 réplica técnica (`replicate sCJD_2`). Classe A; a réplica fica fora do primário.
- GSE214373: 14 amostras humanas (5 sCJD / 9 controle). Classe A.
- O "35 amostras humanas" do catálogo local vale para a linha 6 inteira e não é atribuído a nenhuma subsérie.
