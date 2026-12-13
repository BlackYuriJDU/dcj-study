# Colocalização com múltiplos sinais (SuSiE-RSS + coloc.susie) — STX6 e KIAA1614 × GWAS sCJD
*`coloc_susie_stx6.py` em 2026-12-13. Issue #10. Implementação do projeto em Python puro (`pipeline/lib/susie_rss.py`), conferida contra susieR 0.14.2 e coloc 5.2.3 no R (`confere_coloc_susie_R.py`).*

> **O LD é de painel de referência.** O GWAS GCST90001389 não deposita LD da própria amostra. A matriz de LD vem de 503 europeus do 1000 Genomes phase 3 (GRCh37; `obter_ld_1000g.py`, MD5 do arquivo de dosagens 11c50b7809f382621beea7af917c9f40). Discordância entre os z-scores e esse LD pode criar sinais que não existem ou esconder sinais que existem; a meta-eQTL junta cinco coortes com tamanhos e variantes diferentes, o que o modelo de n único do SuSiE-RSS não representa. O diagnóstico abaixo mede essa discordância, mas não a elimina.

## Pergunta e desenho

A §4.6 dá PP.H4 = 0,98 para STX6 sob a hipótese de **uma** variante causal por traço. Aqui o fine-mapping SuSiE-RSS admite até 10 sinais por traço e o coloc.susie testa cada par de sinais (um do GWAS, um do eQTL). As mesmas variantes harmonizadas são usadas para STX6 e para o gene vizinho KIAA1614, cuja análise de uma variante deixou em aberto um segundo eQTL escondido (`relatorio_coloc_kiaa1614.md`).

Tamanhos amostrais passados ao SuSiE-RSS: GWAS n = 17,679; meta-eQTL n = 2,156 (soma dos cinco conjuntos, `proveniencia_qtl.tsv`; sensibilidade com n = 1.000). Variância residual fixa em 1 e variância do prior de cada efeito estimada, como faz o `coloc::runsusie`.

## STX6

Variantes: 388 de 390 da entrada (`stx6_crosscheck_input.tsv`, MD5 fadce8ef76e8aa7418632072ab22d760); sem genótipo no painel: chr1:181,023,605 C>T, chr1:181,042,659 G>T.

### Sinais encontrados pelo SuSiE-RSS (L = 10, cobertura 95%, pureza mínima \|r\| ≥ 0,5)

| Traço | Sinal | variantes no conjunto | pureza mín. \|r\| | cobertura | V estimado | variante de maior posterior | p dessa variante | contém o lead do GWAS |
|---|---|---|---|---|---|---|---|---|
| GWAS sCJD | 1 (L1) | 22 | 0.982 | 0.968 | 0.0018 | chr1:180,961,245 G>A | 7.51e-09 | sim |
| eQTL STX6 | 1 (L1) | 18 | 0.994 | 0.956 | 0.0833 | chr1:180,951,692 A>G | 3.44e-47 | sim |

- Iterações do IBSS até convergir: GWAS 2, eQTL 10. ELBO final: GWAS -25073.5980, eQTL -2970.0665.

### coloc.susie: cada par de sinais

Priors do coloc.susie: p1 = p2 = 10⁻⁴, **p12 = 5×10⁻⁶** (o coloc.abf da §4.6 usa 10⁻⁵). *Comuns* = variantes presentes nos dois conjuntos credíveis.

| Par | H3 | H4 | H4/(H3+H4) | comuns | variante de maior SNP.PP.H4 |
|---|---|---|---|---|---|
| GWAS 1 × eQTL 1 | 0.0401 | **0.9598** | 0.9599 | 18 | chr1:180,951,692 A>G |

### Mesmo resultado em outros p12 e no modelo de uma variante

| p12 | coloc.susie, H4 por par | coloc.abf (1 variante), mesmas variantes: H4 |
|---|---|---|
| 1e-05 (padrão do coloc.abf) | 0.9795 | 0.9796 |
| 5e-06 (padrão do coloc.susie) | 0.9598 | 0.9600 |
| 1e-06 | 0.8270 | 0.8277 |

### Discordância entre z e LD de referência (susieR: estimate_s_rss e kriging_rss)

λ (s) mede quanto os z se afastam do que o LD prevê (0 = consistentes). Uma variante é *suspeita* quando o logLR de troca de alelo passa de 2 e \|z\| > 2.

| Traço | λ | maior \|z padronizado da diferença\| | variantes suspeitas |
|---|---|---|---|
| GWAS sCJD | 0.0037 | 4.95 | nenhuma |
| eQTL STX6 | 0.0953 | 3.76 | nenhuma |

Frequências: a maior diferença entre a MAF do GWAS e a MAF dos 503 europeus do painel é 0.030 (0 variantes acima de 0,05): o painel é compatível com a amostra do GWAS. A MAF não confere a fita das palindrômicas; por isso a sensibilidade sem elas.


### Sensibilidade

| Variação | variantes | sinais GWAS | sinais eQTL | H4 por par | H3 por par |
|---|---|---|---|---|---|
| Análise principal | 388 | 1 | 1 | 0.9598 | 0.0401 |
| Sem as 0 variantes suspeitas no kriging (logLR > 2 e \|z\| > 2, em algum traço) | 388 | 1 | 1 | 0.9598 | 0.0401 |
| Sem palindrômicas (A/T, C/G) | 329 | 1 | 1 | 0.9619 | 0.0380 |
| Só variantes presentes nos 5 conjuntos de eQTL | 344 | 1 | 1 | 0.9599 | 0.0401 |
| n do eQTL = 1.000 (n efetivo menor: doadores do GTEx em comum, heterogeneidade) | 388 | 1 | 1 | 0.9597 | 0.0403 |

## KIAA1614

Variantes: 388 de 390 da entrada (`kiaa1614_crosscheck_input.tsv`, MD5 db7204e466be6b6b7611f47016574622); sem genótipo no painel: chr1:181,023,605 C>T, chr1:181,042,659 G>T.

### Sinais encontrados pelo SuSiE-RSS (L = 10, cobertura 95%, pureza mínima \|r\| ≥ 0,5)

| Traço | Sinal | variantes no conjunto | pureza mín. \|r\| | cobertura | V estimado | variante de maior posterior | p dessa variante | contém o lead do GWAS |
|---|---|---|---|---|---|---|---|---|
| GWAS sCJD | 1 (L1) | 22 | 0.982 | 0.968 | 0.0018 | chr1:180,961,245 G>A | 7.51e-09 | sim |
| eQTL KIAA1614 | 1 (L4) | 3 | 1.000 | 0.997 | 0.0114 | chr1:180,938,850 G>A | 9.01e-17 | não |
| eQTL KIAA1614 | 2 (L2) | 1 | 1.000 | 0.957 | 0.0274 | chr1:180,903,558 A>G | 3.12e-01 | não |
| eQTL KIAA1614 | 3 (L1) | 6 | 0.989 | 0.950 | 0.0386 | chr1:180,901,122 C>T | 1.89e-20 | não |
| eQTL KIAA1614 | 4 (L3) | 3 | 0.785 | 0.968 | 0.0117 | chr1:180,920,177 A>G | 1.27e-13 | não |

- **Cautela, eQTL sinal 2:** a variante de maior posterior não tem associação marginal (p = 0.31). O sinal só aparece condicionado aos outros, o padrão de dois alelos em LD com efeitos opostos. Com LD de referência esse padrão também pode ser artefato; não se apoia conclusão nele.

- Iterações do IBSS até convergir: GWAS 2, eQTL 11. ELBO final: GWAS -25073.5980, eQTL -3003.5413.

### coloc.susie: cada par de sinais

Priors do coloc.susie: p1 = p2 = 10⁻⁴, **p12 = 5×10⁻⁶** (o coloc.abf da §4.6 usa 10⁻⁵). *Comuns* = variantes presentes nos dois conjuntos credíveis.

| Par | H3 | H4 | H4/(H3+H4) | comuns | variante de maior SNP.PP.H4 |
|---|---|---|---|---|---|
| GWAS 1 × eQTL 1 | 0.9082 | **0.0101** | 0.0110 | 0 | chr1:180,956,015 A>G |
| GWAS 1 × eQTL 2 | 0.9997 | **6.76e-06** | 6.76e-06 | 0 | chr1:180,903,558 A>G |
| GWAS 1 × eQTL 3 | 0.9997 | **2.86e-06** | 2.87e-06 | 0 | chr1:180,901,122 C>T |
| GWAS 1 × eQTL 4 | 0.9206 | **0.0009** | 0.0010 | 0 | chr1:180,956,015 A>G |

### Mesmo resultado em outros p12 e no modelo de uma variante

| p12 | coloc.susie, H4 por par | coloc.abf (1 variante), mesmas variantes: H4 |
|---|---|---|
| 1e-05 (padrão do coloc.abf) | 0.0200, 1.35e-05, 5.73e-06, 0.0018 | 4.42e-06 |
| 5e-06 (padrão do coloc.susie) | 0.0101, 6.76e-06, 2.86e-06, 0.0009 | 2.21e-06 |
| 1e-06 | 0.0020, 1.35e-06, 5.73e-07, 0.0002 | 4.42e-07 |

### Discordância entre z e LD de referência (susieR: estimate_s_rss e kriging_rss)

λ (s) mede quanto os z se afastam do que o LD prevê (0 = consistentes). Uma variante é *suspeita* quando o logLR de troca de alelo passa de 2 e \|z\| > 2.

| Traço | λ | maior \|z padronizado da diferença\| | variantes suspeitas |
|---|---|---|---|
| GWAS sCJD | 0.0037 | 4.95 | nenhuma |
| eQTL KIAA1614 | 0.0614 | 4.23 | nenhuma |

Frequências: a maior diferença entre a MAF do GWAS e a MAF dos 503 europeus do painel é 0.030 (0 variantes acima de 0,05): o painel é compatível com a amostra do GWAS. A MAF não confere a fita das palindrômicas; por isso a sensibilidade sem elas.


### Sensibilidade

| Variação | variantes | sinais GWAS | sinais eQTL | H4 por par | H3 por par |
|---|---|---|---|---|---|
| Análise principal | 388 | 1 | 4 | 0.0101, 6.76e-06, 2.86e-06, 0.0009 | 0.9082, 0.9997, 0.9997, 0.9206 |
| Sem as 0 variantes suspeitas no kriging (logLR > 2 e \|z\| > 2, em algum traço) | 388 | 1 | 4 | 0.0101, 6.76e-06, 2.86e-06, 0.0009 | 0.9082, 0.9997, 0.9997, 0.9206 |
| Sem palindrômicas (A/T, C/G) | 329 | 1 | 4 | 0.0087, 7.09e-06, 2.98e-06, 0.0009 | 0.9210, 0.9997, 0.9997, 0.9170 |
| Só variantes presentes nos 5 conjuntos de eQTL | 344 | 1 | 4 | 0.0096, 6.79e-06, 2.87e-06, 0.0012 | 0.9179, 0.9997, 0.9997, 0.8978 |
| n do eQTL = 1.000 (n efetivo menor: doadores do GTEx em comum, heterogeneidade) | 388 | 1 | 4 | 0.0140, 6.81e-06, 2.86e-06, 0.0011 | 0.8772, 0.9997, 0.9997, 0.9037 |

## Leitura

- **STX6.** O SuSiE-RSS encontra 1 sinal no GWAS e 1 sinal no eQTL de STX6; o coloc.susie dá H4 = 0.9598 (p12 = 5×10⁻⁶; 0.9795 com p12 = 10⁻⁵, o da §4.6), e os conjuntos credíveis do par colocalizado se sobrepõem. Admitir mais de um sinal não muda a conclusão da §4.6 com estes dados e este LD de referência.
- **KIAA1614.** O SuSiE-RSS encontra 1 sinal no GWAS e 4 sinais no eQTL de KIAA1614 (1 sem efeito marginal; ver a cautela); nenhum par colocaliza (maior H4 = 0.0101 com p12 = 5×10⁻⁶, 0.0200 com p12 = 10⁻⁵; H3 domina em todos), e nenhum conjunto credível do eQTL tem variante do conjunto do GWAS. O "segundo eQTL escondido" que a análise de uma variante não podia excluir não é o sinal do GWAS.
- **O que isto não mostra.** Colocalização não é mediação. Com LD de referência, um sinal secundário fraco do GWAS pode ficar abaixo do que o SuSiE-RSS detecta, e o resultado depende de os z da meta-eQTL serem coerentes com um único LD europeu. A confirmação definitiva pede LD da própria amostra (genótipos do consórcio) ou um GWAS maior.

