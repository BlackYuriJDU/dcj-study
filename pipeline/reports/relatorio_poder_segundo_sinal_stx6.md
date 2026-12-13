# Poder para um segundo sinal no GWAS de sCJD em STX6 (SuSiE-RSS)

Gerado por `pipeline/scripts/poder_segundo_sinal_stx6.py` (desenho no docstring). Pergunta: o SuSiE-RSS acha **um** sinal no GWAS (`relatorio_coloc_susie_stx6.md`); que segundo sinal ele deixaria passar?

- Variantes: 388 com LD do painel 1000G EUR (503 pessoas). Líder chr1:180,961,245 com z = -5.78.
- Candidatas ao 2º sinal (r² < 0,2 com a líder): 305.
- 200 repetições por cenário; SuSiE-RSS L = 10, n = 17,679; ajustes sem convergência: 0.
- **2º sinal detectado**: um conjunto credível contém a líder e outro contém a variante simulada. **Variante recuperada**: algum conjunto sem a líder contém a variante simulada, mesmo que o conjunto da líder tenha sumido (isso não mostra dois sinais). Falso 2º sinal (t = 0): ≥ 2 conjuntos credíveis.

| LD no ajuste | z marginal esperado do 2º sinal | n | 2º sinal detectado | taxa | IC 95% (exato) | variante recuperada | líder em algum conjunto |
|---|---|---|---|---|---|---|---|
| painel | 0 (só 1 sinal: falso 2º) | 200 | 1 | 0,01 | 0,00–0,03 | — | 0,94 |
| painel | 3 | 200 | 25 | 0,12 | 0,08–0,18 | 0,13 | 0,89 |
| painel | 4 | 200 | 63 | 0,32 | 0,25–0,38 | 0,34 | 0,84 |
| painel | 5 | 200 | 112 | 0,56 | 0,49–0,63 | 0,59 | 0,89 |
| painel | 6 | 200 | 141 | 0,70 | 0,64–0,77 | 0,78 | 0,90 |
| bootstrap das 503 | 0 (só 1 sinal: falso 2º) | 200 | 0 | 0,00 | 0,00–0,02 | — | 0,93 |
| bootstrap das 503 | 3 | 200 | 37 | 0,18 | 0,13–0,25 | 0,20 | 0,88 |
| bootstrap das 503 | 4 | 200 | 71 | 0,35 | 0,29–0,43 | 0,38 | 0,90 |
| bootstrap das 503 | 5 | 200 | 112 | 0,56 | 0,49–0,63 | 0,62 | 0,90 |
| bootstrap das 503 | 6 | 200 | 136 | 0,68 | 0,61–0,74 | 0,75 | 0,83 |

### Poder por r² entre o 2º sinal e a líder (LD do painel)

| z | faixa de r² | n | poder |
|---|---|---|---|
| 3 | r² < 0,02 | 108 | 0,11 |
| 3 | 0,02 ≤ r² < 0,2 | 92 | 0,14 |
| 4 | r² < 0,02 | 79 | 0,32 |
| 4 | 0,02 ≤ r² < 0,2 | 121 | 0,31 |
| 5 | r² < 0,02 | 89 | 0,70 |
| 5 | 0,02 ≤ r² < 0,2 | 111 | 0,45 |
| 6 | r² < 0,02 | 80 | 0,84 |
| 6 | 0,02 ≤ r² < 0,2 | 120 | 0,62 |

## Leitura

- Com LD do painel, o poder é 0,12 com z = 3, 0,32 com z = 4, 0,56 com z = 5, 0,70 com z = 6 (bootstrap: 0,18, 0,35, 0,56, 0,68). Não ver um 2º sinal **não exclui** um sinal secundário: com z = 4 ele escapa em 68% das vezes, com z = 5 em 44% e com z = 6 ainda em 30%.
- Falsos 2º sinais com um único sinal real: 1/200 (painel) e 0/200 (bootstrap). O bootstrap reamostra as mesmas 503 pessoas e subestima a diferença real entre o painel e a amostra do GWAS; a taxa real de falsos sinais tende a ser maior.
- O que isto não mostra: o poder é para este locus, este LD e este n; um 2º sinal com r² ≥ 0,2 com a líder não foi simulado. A colocalização de STX6 (H4 = 0,96) diz respeito ao sinal principal; um 2º sinal fraco não detectado não entraria no coloc.susie.
- Conferência independente: o Claude Science, às cegas e em R (susieR, outra implementação e outras sementes), com o mesmo desenho e o desfecho principal recontado das suas simulações individuais, deu 0,18 / 0,34 / 0,56 / 0,74 (painel) e 0,14 / 0,37 / 0,57 / 0,77 (bootstrap), com falsos 2º sinais 0/200 e 1/200. Os IC 95% exatos se sobrepõem em todos os cenários.
