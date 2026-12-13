# Poder para um segundo sinal no GWAS de sCJD em STX6 (SuSiE-RSS)

Gerado por `pipeline/scripts/poder_segundo_sinal_stx6.py` (desenho no docstring). Pergunta: o SuSiE-RSS acha **um** sinal no GWAS (`relatorio_coloc_susie_stx6.md`); que segundo sinal ele deixaria passar?

- Variantes: 388 com LD do painel 1000G EUR (503 pessoas). Líder chr1:180,961,245 com z = -5.78.
- Candidatas ao 2º sinal (r² < 0,2 com a líder): 305.
- 200 repetições por cenário; SuSiE-RSS L = 10, n = 17,679; ajustes sem convergência: 0.
- Detecção: um conjunto credível com a variante simulada e sem a líder. Falso 2º sinal (t = 0): ≥ 2 conjuntos credíveis.

| LD no ajuste | z marginal esperado do 2º sinal | n | detectados | taxa | IC 95% (exato) | líder em algum conjunto |
|---|---|---|---|---|---|---|
| painel | 0 (só 1 sinal: falso 2º) | 200 | 1 | 0,01 | 0,00–0,03 | 0,94 |
| painel | 3 | 200 | 26 | 0,13 | 0,09–0,18 | 0,89 |
| painel | 4 | 200 | 67 | 0,34 | 0,27–0,40 | 0,84 |
| painel | 5 | 200 | 118 | 0,59 | 0,52–0,66 | 0,89 |
| painel | 6 | 200 | 155 | 0,78 | 0,71–0,83 | 0,90 |
| bootstrap das 503 | 0 (só 1 sinal: falso 2º) | 200 | 0 | 0,00 | 0,00–0,02 | 0,93 |
| bootstrap das 503 | 3 | 200 | 40 | 0,20 | 0,15–0,26 | 0,88 |
| bootstrap das 503 | 4 | 200 | 76 | 0,38 | 0,31–0,45 | 0,90 |
| bootstrap das 503 | 5 | 200 | 125 | 0,62 | 0,55–0,69 | 0,90 |
| bootstrap das 503 | 6 | 200 | 150 | 0,75 | 0,68–0,81 | 0,83 |

### Poder por r² entre o 2º sinal e a líder (LD do painel)

| z | faixa de r² | n | poder |
|---|---|---|---|
| 3 | r² < 0,02 | 108 | 0,11 |
| 3 | 0,02 ≤ r² < 0,2 | 92 | 0,15 |
| 4 | r² < 0,02 | 79 | 0,34 |
| 4 | 0,02 ≤ r² < 0,2 | 121 | 0,33 |
| 5 | r² < 0,02 | 89 | 0,71 |
| 5 | 0,02 ≤ r² < 0,2 | 111 | 0,50 |
| 6 | r² < 0,02 | 80 | 0,90 |
| 6 | 0,02 ≤ r² < 0,2 | 120 | 0,69 |

## Leitura

- Com LD do painel, o poder é 0,13 com z = 3, 0,34 com z = 4, 0,59 com z = 5 e 0,78 com z = 6 (bootstrap: 0,20, 0,38, 0,62, 0,75). Não ver um 2º sinal **não exclui** um sinal secundário de z marginal até ~5 (passa despercebido em cerca de metade das vezes ou mais), e mesmo com z = 6 cerca de 1 em 4 escapa.
- Falsos 2º sinais com um único sinal real: 1/200 (painel) e 0/200 (bootstrap). O bootstrap reamostra as mesmas 503 pessoas e subestima a diferença real entre o painel e a amostra do GWAS; a taxa real de falsos sinais tende a ser maior.
- O que isto não mostra: o poder é para este locus, este LD e este n; um 2º sinal com r² ≥ 0,2 com a líder não foi simulado. A colocalização de STX6 (H4 = 0,96) diz respeito ao sinal principal; um 2º sinal fraco não detectado não entraria no coloc.susie.
- Conferência independente: o Claude Science, às cegas e em R (susieR, outra implementação e outras sementes), obteve com o mesmo desenho 0,19 / 0,38 / 0,60 / 0,84 (painel) e 0,15 / 0,40 / 0,65 / 0,82 (bootstrap), com falsos 2º sinais 0/200 e 1/200. As diferenças cabem no erro de Monte Carlo (os IC 95% se sobrepõem em todos os cenários) e a conclusão é a mesma.
