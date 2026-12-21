# Pleiotropia da sCJD com doenças neurodegenerativas: resultado

21/12/2026. Rótulo: **extensão; resultado negativo pré-registrado.**

- Pré-registro: `PRE_REGISTRO.md`, congelado antes de qualquer cálculo no commit **d241bc1** deste branch (`prereg-pleiotropia-neuro`), SHA-256 **ae2bd118b3ac3aab839ec4539de3e2f2ba25774307fe9911880fa7614c739a8f**. A tag `prereg-pleiotropia-v1` não pôde ser enviada desta sessão; o registro é o push do branch.
- Desvios: `EMENDAS.md` (posições GRCh37 e duas correções do estimador, com o que eu já tinha visto quando decidi).
- Harmonização e sobreposição: `RELATORIO_HARMONIZACAO.md` e `sobreposicao.md`.

## Resposta curta

Cruzar a sCJD com Alzheimer, Parkinson, ELA, demência com corpos de Lewy, PSP e atrofia de múltiplos sistemas **não revelou nenhum locus candidato de sCJD acima do acaso**. Em todas as doenças, o número de candidatos novos fica dentro do que a permutação produz, e a altura, que não tem relação neurológica, produz tantos quanto elas. Pela regra pré-registrada, os candidatos são tratados como inespecíficos. Nenhuma colocalização passou de PP.H4 = 0,8.

## Resultado principal

condFDR(sCJD | doença): candidatos fortes têm condFDR < 0,01/6; fracos, < 0,01. "Novo" é a mais de 500 kb de PRNP, STX6 e GAL3ST1 e com p ≥ 5×10⁻⁸ na sCJD. O nulo é a permutação do p da outra doença em blocos de 3.000 variantes, 100 vezes; o p empírico é a fração de permutações com pelo menos tantos candidatos quanto o observado.

| Doença | Novos fortes | Nulo: média (p95) | p empírico | Novos fracos | Nulo: média (p95) | p empírico | Loci com conjFDR < 0,05 |
|---|---|---|---|---|---|---|---|
| Alzheimer | 0 | 0,64 (2) | 1,0 | 2 | 3,03 (6) | 0,88 | 1 |
| Parkinson | 0 | 0,62 (2) | 1,0 | 3 | 2,77 (5) | 0,61 | 1 |
| ELA | 0 | 0,64 (2) | 1,0 | 3 | 2,90 (5) | 0,56 | 2 |
| Corpos de Lewy | 0 | 0,70 (2) | 1,0 | 1 | 3,13 (5) | 1,0 | 1 |
| PSP | 0 | 0,67 (2) | 1,0 | 2 | 3,22 (6) | 0,90 | 1 |
| Atrofia de múltiplos sistemas | 2 | 0,68 (2) | 0,11 | 3 | 3,30 (5,05) | 0,72 | 1 |
| **Altura (controle negativo)** | 1 | 0,37 (1) | 0,38 | 4 | 2,15 (4) | 0,12 | 10 |

- PRNP, STX6 e GAL3ST1 passam em todas as doenças, como esperado: quando a outra doença não informa nada, o condFDR se aproxima do FDR comum.
- Versões descorrelacionadas (Alzheimer r = 0,0161; ELA r = 0,0120): os mesmos candidatos fortes e fracos; na ELA, 1 locus conjuntivo em vez de 2 (`resultados/*_desc_resumo.json`).

## Os candidatos, um por um

Dois tipos aparecem e nenhum se sustenta como pleiotropia:

1. **Sinais da própria sCJD perto do limiar genômico**, que passam com qualquer outra doença porque o p da sCJD já é pequeno: rs6498553 (chr16:15,54 Mb, p = 5,7×10⁻⁸, aparece em todas as 6 doenças e na altura com q entre 0,05 e 0,7), rs79139858 (chr22:29,98 Mb, p = 2,3×10⁻⁷), rs79757096 (chr7:92,66 Mb) e rs2469098 (chr15:66,9 Mb). São sinais sugestivos da sCJD, não compartilhados.
2. **Candidatos puxados pela outra doença** (p da sCJD entre 10⁻⁵ e 10⁻⁴): MSA chr5:24,5 Mb (rs16893451; conjFDR 0,005), Parkinson chr13:104,1 Mb, ELA chr6:142,2 Mb e chr20:14,7 Mb, e os loci conjuntivos de cada doença. A altura produz o mesmo tipo de candidato (chr7:148,7 Mb, chr11:30,4 Mb, chr15:66,9 Mb e outros) na mesma quantidade.

Colocalização (coloc ABF, ±250 kb, p12 = 10⁻⁵; `resultados/coloc_*.tsv`): nenhum locus com PP.H4 ≥ 0,8 nem PP.H3 ≥ 0,8. Os maiores PP.H4: MSA chr5:24,5 Mb 0,58; Parkinson chr13:104,1 Mb 0,55; ELA chr6:142,2 Mb 0,46. Com p12 = 10⁻⁶ caem para 0,12, 0,11 e 0,08. Todos indeterminados.

Loci em regiões excluídas do ajuste (reportados à parte, como pré-registrado): Alzheimer chr19:45,23 Mb (APOE; p da sCJD 1,3×10⁻⁴; PP.H4 0,01) e ELA chr6:31,33 Mb (MHC; PP.H4 0,05). Nenhum indica variante compartilhada.

## Controle positivo

O STX6 compartilhado com PSP **não** foi detectado: conjFDR 0,69 e PP.H4 0,28. A PSP com sumário completo no Catalog tem só 446 casos (Garcia-Gonzalez 2025); o efeito vai na mesma direção (p = 0,017), mas não há poder. Isso é falta de poder, não evidência contra o STX6 compartilhado, que já está nos GWAS maiores de PSP.

## Limitações

- Só um GWAS de sCJD (4.110 casos). Sem coorte de replicação.
- PSP pequena e DFT ausente: as duas doenças com mais biologia em comum com o STX6 são as de menor poder aqui.
- A altura usa um painel menor (2,1 milhões de variantes).
- O estimador foi implementado aqui, não é o pleioFDR original, e precisou de duas correções descritas em `EMENDAS.md`. A conclusão se apoia nos controles (permutação e altura), que rodam com o mesmo estimador.
- O resultado nulo vale para estas doenças e estes tamanhos de amostra; não exclui pleiotropia com efeitos menores.

## Próximo teste de maior valor

Os sumários de PSP maiores (Höglinger 2011, Wang 2024) e de DFT (IFGC) não estão no Catalog. Com eles, o controle positivo do STX6 viraria testável e a busca teria poder onde a biologia aponta. Isso exige acesso ao NIAGADS ou pedido aos consórcios.

## Reproduzir

Scripts em `scripts/`, nesta ordem: `harmoniza.py`, `posicoes_grch37.py`, `sobreposicao.py`, `ref_ld_1000g.py` (por cromossomo), `poda_aleatoria.py` (por cromossomo, 100 iterações, semente 1000·chr + iteração), `cfdr.py`, `permutacao.py` (sementes 777 + k), `coloc_abf.py`. Entradas com SHA-256 em `sha256_entradas.txt`. Saídas pequenas em `resultados/`.
