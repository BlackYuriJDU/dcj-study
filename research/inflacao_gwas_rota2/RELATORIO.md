# Rota 2: a inflação do GWAS da sCJD é técnica ou é herdabilidade em SNPs de LD baixo?

> **Leia antes** [`../inflacao_gwas/RELATORIO.md`](../inflacao_gwas/RELATORIO.md), a análise principal. Esta foi feita em paralelo, sem ver a outra, com outra calibração e testes que ela não tem. As duas dão "indeterminado" pela regra. Correções de revisão na emenda 4.

29/12/2026. Rótulo: **extensão**; o que foi decidido depois de ver dados está marcado como exploratório. O plano ([`PLANO.md`](PLANO.md)) foi para o git antes do teste primário; o que mudou está em [`EMENDAS.md`](EMENDAS.md). Sem conferência cega nem revisão humana.

## Resposta curta

1. **Veredito pela regra do plano: indeterminado.** Os dados não separam "só técnico" de "técnico e genético juntos".
2. **"Só genético" é rejeitado, sob as condições do item 4.** A inflação do ruído, a, é 1,046 (IC95% 1,018 a 1,074), para um excesso de 0,062 no intercepto do LDSC. O valor 1, que seria genética pura, é rejeitado mesmo deixando a genética ter qualquer distribuição por LD e frequência, e herdabilidade de até 100% na escala de suscetibilidade (`resultados/p1.json`).
3. **Uma segunda evidência, sem LD, aponta o mesmo (exploratória).** Medido pela frequência dos alelos, 44% do excesso (ep 4 pontos) está do lado dos **controles**. Numa doença rara, a genética da doença desloca os casos, e a conta daria 0%. Uma inflação difusa, sem nada de próprio dos controles, daria 23%. Vale como indício de que os controles se afastam da população, não como medida da parte técnica.
4. **Condições.** A rejeição do item 2 depende de calibrar com os GWAS só de casos e de um teto para a herdabilidade. Sem uma das duas coisas, ela some. Uma segunda rota com o mesmo LD também é compatível com genética pura (seção 3).
5. **PRNP, STX6 e GAL3ST1 continuam abaixo de 5×10⁻⁸** com qualquer correção dentro do intervalo.

"Técnico" aqui é tudo o que não vem da genética da doença: lote, imputação, estratificação, parentesco. O teste não separa um do outro.

## 1. Por que este teste distingue

O LDSC olha o χ² de um SNP por vez, e cada SNP sempre marca a si mesmo. Por isso herdabilidade em LD baixo e inflação do ruído dão o mesmo intercepto. O que as separa é a **combinação** de SNPs vizinhos. Um contraste entre SNPs quase iguais (direção de autovalor baixo da matriz de LD) quase não carrega variante causal nenhuma, mas carrega o ruído inteiro. Então:

- inflação do ruído: o mesmo excesso em todas as direções;
- genética, com qualquer distribuição de efeitos: excesso que encolhe nas direções baixas.

O sinal esperado da genética foi medido em 489 europeus do 1000 Genomas, com cerca de 10 milhões de SNPs como candidatos a causal, em 12 classes de LD e frequência. As direções vêm de outra amostra (UK Biobank).

**Evidência de que funciona:**

| Teste | Resultado |
|---|---|
| Simulação, 500 réplicas, inflação de 1,062 | detectada em 99,6% |
| Simulação, genética pura em cinco arquiteturas | intervalo exclui 1 em até 9% (critério do plano: 10%) |
| Simulação sem nada | exclui 1 em 15%, sempre para baixo: nunca inventa inflação |
| Crohn, dado real com muita genética | excesso de 75% nas direções altas e nenhum nas mais baixas |

A primeira versão da validação **falhou** e foi refeita antes de ver a sCJD (emenda 2). A versão que passou é paramétrica: sorteia da fórmula, e não de genótipos. A simulação com genótipos confirmou a fórmula, mas não serve para medir o poder. Também ficou registrado antes que o limiar de "técnico" seria difícil: com inflação pura de 1,062, ele só é atingido em 18% das vezes.

## 2. Resultado

![Excesso nas direções de LD](resultados/figura1.png)

**Figura 1.** A: excesso nas direções de autovalor 0,3 a 0,8, nos SNPs comuns aos seis GWAS. B: a sCJD calibrada, por faixa.

A calibração divide a sCJD pelos dois GWAS feitos só entre os casos (idade de início e duração, Hummerich 2024): em grande parte os mesmos casos (4.110 de Jones 2020 mais 819 novos, de outro array) e o mesmo servidor de imputação, sem controles.

| SNPs | a (IC95%) | Rótulo pela regra |
|---|---|---|
| Todos (primário) | 1,046 (1,018 a 1,074) | indeterminado |
| Comuns aos seis GWAS | 1,032 (1,006 a 1,057) | ambos |
| Só frequência abaixo de 0,40 (emenda 3) | 1,053 (1,030 a 1,078) | indeterminado |

O rótulo muda com o conjunto de SNPs, e a emenda 3 manda ficar com "indeterminado" nesse caso. As três versões rejeitam a = 1. A terceira é a de sinal mais limpo, e nela o excesso é plano nas oito faixas. Falhou a regra por dois motivos: o limite inferior ficou em 0,030, abaixo do corte de 0,031, e um dos GWAS de calibração (duração) se afasta de 1 mais do que o plano permitia.

**Exploratório, e o argumento mais direto.** Nas direções de autovalor 0,3 a 0,8, os cinco outros GWAS ficam entre 0,97 e 1,00, e a sCJD em 1,03. A diferença média é 0,049 (ep 0,007), ou 0,055 (ep 0,006) só com frequência abaixo de 0,40. Para a genética gerar isso, a herdabilidade observada teria de ser de pelo menos 1,7 (1,9 na outra versão), seja qual for a classe de SNP. Isso equivale a 0,62 na escala de suscetibilidade (0,44 se o excesso estiver no limite inferior do IC95%).

**Outras linhas de evidência (secundárias):**

- **De que lado está o desvio (P3).** 44% do excesso está nos controles. A genética prevê 0%; na simulação, a conta devolve 0% e 101% quando deve dar 0% e 100%. Inflação difusa daria 23%, a fração dos casos na amostra, porque o ruído se reparte pelo tamanho dos grupos. O que os 44% mostram é um desvio nos controles acima disso. A conta supõe que a frequência depositada pesa casos e controles pelo tamanho; a tabela 1 de Jones 2020 é compatível com isso, mas num SNP só.
- **LDSC com o modelo baselineLD (P5)**, que deixa a herdabilidade depender do LD: o intercepto não cai, 1,071 (ep 0,009).
- **Qualidade (P2, exploratório).** O χ² cresce onde a informação é pior (inclinação −0,82, z −6,8); a genética prevê o contrário. Crohn e duração mostram o mesmo em menor grau, então a pista não é específica.

**A alternativa genética pede muito.** Com SNPs causais entre todos os 10 milhões, a variância ∝ 1/LD precisa de h² observada de 1,8 (0,68 na escala de suscetibilidade) para gerar o intercepto de 1,062. O relatório anterior chegou lá com 0,37 porque punha os causais só entre os SNPs do HapMap3. Mas uma arquitetura concentrada em SNPs comuns de LD médio pediria só 0,37 a 0,46. Essa o intercepto sozinho não exclui; as direções baixas, sim.

## 3. Tentativas de derrubar

| Tentativa | O que aconteceu |
|---|---|
| Sem calibração | **a = 1 deixa de ser rejeitado**: 1,017 (0,990 a 1,040), com h² observada de 2,1 |
| Calibrar só por idade / só por duração | 1,032 (0,994 a 1,068), **não rejeita** / 1,053 (1,029 a 1,083) |
| Só autovalor acima de 0,8 | 1,032 (0,983 a 1,079), **não rejeita** |
| h² de suscetibilidade até 0,5, em vez de 1 | 1,056 (1,033 a 1,075), mais forte |
| Sem teto de h² | 0,995 (0,845 a 1,073), **não rejeita**, com h² impossível (12,6) |
| Metade dos blocos: pares / ímpares | 1,057 (1,022 a 1,087) / 1,032 (0,993 a 1,068), **não rejeita** nos ímpares |
| Tirar um cromossomo por vez | a entre 1,043 e 1,049 |
| **Segunda rota: pares de SNPs, sem autovetores** | **1,006 (0,918 a 1,058): compatível com genética pura.** O excesso encolhe quando r² sobe, e "só inflação" ajusta mal |
| P3 com 14 variações (referência, array, informação, LD, frequência) | sempre positivo, entre 41% e 63% |
| P3 com o beta de outros GWAS (tem de dar zero) | zero em Crohn, Lewy, idade e duração. **Não dá na ELA** (z −9,5) |

**A segunda rota discorda em parte.** Pares ainda carregam mais da metade do sinal genético, contra bem menos nas direções baixas, e por isso separam pior: o intervalo dela contém tanto 1 quanto 1,046. Acima de r² 0,6 ela não é confiável, porque a ELA cai abaixo de 1. É a principal razão para não descartar uma parte genética.

**A ELA tem explicação conferida.** Se os dois GWAS compartilharem controles, o P3 cruzado dá negativo. O tamanho do efeito implica cerca de 5,2 mil controles em comum e prevê correlação de 0,045 entre os z; a medida é 0,047 (ep 0,003). **Conferido depois (emenda 5):** o apêndice de Jones 2020 lista 5.020 controles do WTCCC2, e Nicolas 2018 usa 5.663 britânicos do WTCCC. O consórcio e o tamanho batem; não sei se são as mesmas pessoas.

**Outra saída para o P3:** casos imputados pior que os controles. Precisaria de uma diferença de 10 pontos na qualidade, e o resultado é igual nos SNPs tipados no array dos casos.

## 4. O que muda

| Locus | p no arquivo | p com χ²/1,046 | p com χ²/1,074 | Divisor que o tiraria de 5×10⁻⁸ |
|---|---|---|---|---|
| PRNP | 1,6×10⁻¹⁵ | 6,8×10⁻¹⁵ | 1,5×10⁻¹⁴ | 2,14 |
| GAL3ST1 | 6,2×10⁻¹⁰ | 1,5×10⁻⁹ | 2,4×10⁻⁹ | 1,29 |
| STX6 | 7,5×10⁻⁹ | 1,6×10⁻⁸ | 2,5×10⁻⁸ | 1,12 |

Os p são do SNP de maior χ² em cada região no arquivo; os dos SNPs publicados estão na análise principal.

- **Os três ficam.** Jones 2020 também os replicou em casos independentes. O STX6 é o de menor folga. A correção é média: não exclui artefato local.
- **GAL3ST1, observação descritiva.** Em PRNP e STX6 o desvio de frequência está nos casos (os controles ficam perto da população). Em GAL3ST1, parte está nos controles: 0,011, contra um desvio típico de 0,007. É pouco mais que o ruído, mas o tamanho do efeito pode estar um pouco inflado.
- **Sinais fracos perdem mais.** Variantes com p < 10⁻⁵ caem de 213 para 156 (125 no limite superior).
- **Herdabilidade.** O 0,26 publicado só sai supondo zero inflação técnica, e esta análise pesa contra essa suposição. Com o a medido aqui no lugar de 1, o LDSC dá h² observada de 0,09 (0,01 a 0,17).
- **Teto da genética comum** (`../teto_herdabilidade/`): os cenários com 0,26 ficam menos prováveis, e os de h² baixa, mais. O veredito de lá não muda.
- **"Separar exige dados individuais" era forte demais.** Testar a genética sozinha não exige. Medir quanto é genético, e achar a origem técnica, ainda exige.

## 5. Achado à parte: sinal trocado em dois arquivos públicos

Em GCST90435377 e GCST90435378, o beta se refere ao alelo menor, qualquer que seja o `effect_allele` do arquivo. Quem usar a direção do efeito precisa corrigir (`scripts/orienta_casos.py`). O valor de p não é afetado.

**Conferência por outro caminho** (`scripts/confere_sinal.py`, `resultados/confere_sinal.json`): genótipos dos 503 europeus do 1000 Genomas, sem o LD do UK Biobank, no começo do cromossomo 1. Pares de SNPs quase iguais (|r| ≥ 0,9) têm de ter z com o sinal de r.

| Arquivo | Pares | Sinal certo lendo o `effect_allele` | Sinal certo lendo o alelo menor | Pares em que as leituras divergem |
|---|---|---|---|---|
| GCST90435377 | 37.373 | 97,0% | 100% | 1.111, todos a favor do menor |
| GCST90435378 | 18.941 | 92,4% | 100% | 1.434, todos a favor do menor |

**A regra que fixei antes não foi cumprida pela letra:** ela pedia menos de 90% sem a correção. O limiar estava mal escolhido, porque o `effect_allele` é o alelo maior em só 18% a 19% dos SNPs e as duas leituras coincidem na maioria dos pares. Mantenho o achado pela última coluna, e digo que essa leitura é posterior. A frequência depositada nunca passa de 0,43, embora parte dos `effect_allele` seja o alelo maior: ela também é a do menor. Os pares não são independentes (46 e 45 regiões de 1 Mb). Os autores não foram consultados.

## Limitações

1. Só sumário público. Os cinco GWAS de controle ficam 0% a 5% abaixo de 1 nas direções baixas: o LD de referência não é o dos estudos. Esse erro é do tamanho do efeito, e o intervalo de a não o inclui por inteiro.
2. A calibração usa em grande parte os mesmos casos, mas os controles da sCJD têm LD própria, que nada aqui calibra.
3. O apêndice de Jones 2020 só foi lido depois do resultado ([leitura](../inflacao_gwas/APENDICE_JONES2020.md)). Só 8,6% dos controles usaram o array dos casos, o que combina com um desvio do lado dos controles, sem prová-lo.
4. P2, P3 e as direções baixas foram interpretados depois de vistos. O P3 não estava na regra do veredito.
5. A busca por análise anterior desta inflação não achou nada; isso não prova que não exista.

## Próximo teste

Um GWAS entre conjuntos de controles, por array, diria de onde vem a parte técnica. É pedido para os autores.

## Refazer

Sem baixar nada, na raiz desta pasta (o que `tests/test_inflacao_gwas.py` confere):

```
python -I scripts/analisa.py dados/p1_blocos.npz dados/totais.json resultados/p1.json
python -I scripts/valida_p1.py dados/p1_blocos.npz dados/totais.json dados/cov_nula.json resultados/validacao_p1.json
python -I scripts/pares_ajuste.py dados/pares_maf40.npz dados/pares_todos.npz resultados/pares_previsto.json resultados/pares.json
python -I scripts/baixas.py dados/totais.json resultados/baixas.json comum=dados/p1_blocos_seis.npz maf40=dados/p1_blocos_maf40.npz
python -I scripts/h2_com_a.py ../teto_herdabilidade/dados/blocos.json resultados/p1.json resultados/h2_com_a.json
python -I scripts/figura.py resultados/baixas.json resultados/p1.json resultados/figura1.png
```

Da fonte: `confere_sinal.py`, `gwas_npz.py`, `tabela_snps.py`, `orienta_casos.py`, `painel_ld.py`, `totais.py`, `p1.py`; o uso está no topo de cada um. Pede `numcodecs`, que não está no `requirements.txt`. Entradas com SHA-256 em `dados/sha256_entradas.txt`.
