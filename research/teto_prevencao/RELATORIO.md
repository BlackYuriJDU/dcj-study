# Teto genético da prevenção na sCJD

**Tipo:** extensão (cálculo de viabilidade com dados públicos). Não é descoberta biológica. Não verificamos se alguém já publicou este cálculo exato; não alegamos novidade.

**Pergunta.** Para prevenir a sCJD (com vacina, redutor de PrP ou qualquer outra intervenção) é preciso saber **em quem** intervir. Na doença genética isso é fácil: portadores de mutação do *PRNP*. Na esporádica, a única pista individual hoje é o genótipo. Com os loci conhecidos (códon 129 do *PRNP*, *STX6*, *GAL3ST1*), quanto o risco se concentra numa fração pequena da população? Um ensaio de prevenção recrutado por genótipo seria viável?

## Método (`scripts/teto_genetico.py`)

- Códon 129: riscos genotípicos do modelo sombra já ajustado ao GWAS ([`../onda2_prnp/RELATORIO.md`](../onda2_prnp/RELATORIO.md) §3.1): MM 2,62 e VV 3,10 contra MV = 1; frequências do 1000G EUR (MM 45,5%, MV 43,9%, VV 10,5%).
- *STX6* (chr1:180.961.245, GRCh37) e *GAL3ST1* (chr22:30.950.360): SNP líder do GCST90001389 (arquivo conferido por MD5), |β| 0,149 e 0,169 por alelo (OR 1,16 e 1,18, iguais aos publicados por Jones 2020, PMID 32949544), efeito aditivo no log do risco. A frequência do alelo de risco é o EAF do arquivo; como o EAF vem invertido em parte dos SNPs (no líder do *STX6*, 0,42 para A no GWAS contra 0,57 no 1000G EUR), um cenário usa 1 − EAF. **Correção de 23/12/2026:** a coluna não vem invertida em parte dos SNPs; ela é a MAF em todo o arquivo. O alelo de risco é o G no *STX6* (minoritário, 0,42: o valor usado estava certo) e o T no *GAL3ST1* (majoritário, 0,68: usamos 0,32). O cenário "alelo de risco conferido" corrige isso.
- Loci em cromossomos diferentes, Hardy-Weinberg, modelo multiplicativo, enumeração exata dos 27 genótipos; risco relativo normalizado para média 1 na população.
- Risco de vida da sCJD: 1 em 7.000 (faixa 1/5.000 a 1/10.000). Base: 5.212 mortes por doença priônica nos EUA em 2003–2015 (Maddox 2020, PMID 31757870) sobre cerca de 32 milhões de óbitos no período dá ≈1 em 6.200 para todas as priônicas; 80–85% são esporádicas. É uma aproximação nossa, não um número publicado.
- Ensaio hipotético: pessoas com 65 anos ou mais, 5 anos de seguimento, intervenção que corta o risco pela metade (HR 0,5, otimista), α 0,05, poder 80%, alocação 1:1, eventos pela fórmula de Schoenfeld (65 eventos). Incidência a partir de 65 anos: 5,9 por milhão por ano (todas as priônicas, Maddox 2020) × 0,85.
- Sensibilidades: orientação do alelo de risco (1 − EAF); betas de *STX6*/*GAL3ST1* encolhidos 25% (maldição do vencedor); acréscimo do sinal sugestivo do chr16 (p 5,7×10⁻⁸, não publicado como locus); "teto generoso" com o log RR do códon 129 dobrado mais o chr16.
- Testes (`tests/test_teto_prevencao.py`): normalização, fórmula fechada do 129, **Monte Carlo independente com 2 milhões de pessoas** (concorda em 1%), eventos de Schoenfeld, AUC = 0,5 sem informação.

## Resultado (`resultados/teto.txt`, `resultados/teto.json`)

| Cenário | AUC | RR médio no 1% de maior risco | Risco de vida no 1% | Participantes para o ensaio de 5 anos no 1% |
|---|---|---|---|---|
| Principal (129 + *STX6* + *GAL3ST1*) | 0,63 | 2,1 | 1 em 3.400 | 1,7 milhão |
| Betas encolhidos 25% | 0,63 | 1,9 | 1 em 3.600 | 1,8 milhão |
| Alelo de risco invertido (1 − EAF) | 0,63 | 2,0 | 1 em 3.500 | 1,8 milhão |
| Alelo de risco conferido no 1000G (correção de 23/12/2026) | 0,63 | 2,0 | 1 em 3.400 | 1,7 milhão |
| Só códon 129 | 0,61 | 1,6 | 1 em 4.400 | 2,2 milhões |
| Teto generoso (129 dobrado + chr16) | 0,71 | 3,0 | 1 em 2.400 | 1,2 milhão |
| Sem seleção (população geral 65+) | 0,50 | 1 | 1 em 7.000 | 3,5 milhões |

Nos 10% de maior risco o RR médio é 1,8 (17,7% dos casos); nos 25%, 1,6 (39,7% dos casos).

## Leitura

1. A genética comum conhecida concentra pouco o risco da sCJD: o 1% de maior risco tem cerca de 2 vezes o risco médio, e mesmo no cenário mais generoso fica em 3 vezes. A ordem de grandeza não muda em nenhuma sensibilidade.
2. Um ensaio de prevenção recrutado só por genótipo precisaria de **mais de um milhão de participantes** acompanhados por 5 anos, mesmo com eficácia de 50%. Isso não é viável hoje.
3. Para comparação, na doença genética há marcador de conversão iminente: em 94 portadores de E200K, todos os 11 que adoeceram tiveram RT-QuIC positivo no líquor antes do início, com mediana de 2 anos (Mok 2026, medRxiv, PMID 43060742, sem revisão por pares). Não encontramos marcador equivalente para a sCJD.
4. **Consequência estratégica.** Dentro do escopo modelado (códon 129, *STX6*, *GAL3ST1* e o sinal sugestivo do chr16), a prevenção na sCJD (inclusive qualquer "vacina") não se viabiliza por genótipo. Estes loci **não limitam** o efeito de SNPs comuns ainda não descobertos: se o GWAS crescer e achar novos loci, estes números mudam, e a variância explicada hoje é a que temos. Dado o escopo modelado, a prevenção depende de (a) um biomarcador pré-clínico de semeadura em tecido acessível, que defina quem está em conversão, ou (b) uma intervenção tão segura e barata que justifique uso amplo. Enquanto isso não existir, o caminho realista para a sCJD é tratar cedo quem já tem sintomas, o que torna o **atraso diagnóstico** um alvo de primeira ordem.

5. **Qualificação de 28/12/2026 (o teto sem depender dos loci conhecidos).** O item 4 vale para o escopo modelado. [`../teto_herdabilidade/`](../teto_herdabilidade/RELATORIO.md) calculou o limite que não depende de quais loci já foram achados: os três loci conhecidos explicam 0,0173 da responsabilidade (91,5% disso vem do códon 129), e um escore aditivo que explicasse 0,263 já levaria o mesmo ensaio de 5 anos no 1% de maior risco a 100.000 participantes (86.067 em 0,30). Ou seja, **a inviabilidade não é estrutural**: ela depende de quanto da responsabilidade a variação comum explica, que para a sCJD é um número desconhecido. Mesmo então, achar 86.067 pessoas no 1% exige genotipar 8,6 milhões, de modo que o gargalo passa de concentração de risco para rastreio populacional.

## Limitações

- Os riscos do códon 129 vêm de um modelo ajustado aos z do mesmo GWAS, não de contagens de genótipos publicadas; o cenário "teto generoso" cobre um efeito bem maior. **Atualização de 23/12/2026:** com as contagens publicadas de Bishop 2009 a conclusão se mantém ([`../onda3_codon129_contagens/`](../onda3_codon129_contagens/RELATORIO.md)).
- Só ancestralidade europeia. Variantes raras do *PRNP* não entram (definem a doença genética, outra população).
- Risco de vida e incidência são aproximações dos EUA; ignoramos mortalidade competitiva e a curva etária fina.
- O cálculo cobre só os loci modelados. Loci comuns ainda não descobertos poderiam concentrar mais o risco; nada aqui exclui isso, e o GWAS atual (4.110 casos) tem poder limitado para efeitos pequenos.
- O modelo multiplicativo sem interação é premissa; interação forte entre loci mudaria os números, mas não há evidência dela no GWAS publicado.

## Reproduzir

```
make dados-gwas
.venv/bin/python -I research/teto_prevencao/scripts/teto_genetico.py \
  pipeline/data/GCST90001389_buildGRCh37.tsv.gz research/onda2_prnp/dados/sombra_resumo.json \
  research/teto_prevencao/resultados/teto      # escreve teto.json e teto.txt
.venv/bin/python -m pytest tests/test_teto_prevencao.py -q
```
