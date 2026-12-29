# A inflação do GWAS da sCJD é técnica ou é genética em SNPs de LD baixo?

29/12/2026. Rótulo: **extensão**. As regras foram enviadas ao git antes de projetar os z da sCJD ([`PLANO.md`](PLANO.md), commit `05bb0a2`; emenda 1, `9b5894d`). O teste principal e as sensibilidades da seção 3 seguem o plano. A leitura a favor de "técnico" e a seção 4 são **posteriores aos dados** ([`EMENDAS.md`](EMENDAS.md), emenda 2). Sem conferência cega nem revisão humana.

> **Atualização de 29/12/2026.** O apêndice de Jones 2020 foi lido depois deste relatório ([`APENDICE_JONES2020.md`](APENDICE_JONES2020.md)). Nenhuma conclusão cai. Ele não informa intercepto, mostra que só 8,6% dos controles usaram o array dos casos, e a composição por país (79% a 86% de noroeste) deixa o teste mais, e não menos, contrário à genética sozinha.

## Resposta curta

1. **Veredito formal: "indeterminado".** O teste principal deu "técnico", mas a regra que fixei exigia o mesmo resultado em todas as sensibilidades, e duas não repetiram.
2. **O que os dados favorecem: pelo menos uma parte técnica.** Se a correção do LD estiver certa (seção 4), para explicar o excesso sozinha a genética precisaria de h² = **4,4** na escala observada. O máximo possível é 2,68, e o que considerei plausível, 1,0 (`resultados/teste.json`). Esta é uma leitura posterior, não o veredito do plano.
3. **A explicação genética que o repositório deixava de pé não reproduz isto.** Herdabilidade concentrada em SNPs de LD baixo, que imitava o LDSC em 94 de 200 simulações, chega aqui a no máximo 0,68 em 100.
4. **Uma segunda análise, feita em paralelo com outra calibração, chega ao mesmo lugar** ([`../inflacao_gwas_rota2/`](../inflacao_gwas_rota2/RELATORIO.md)): inflação de 1,046 (IC95% 1,018 a 1,074) e veredito "indeterminado".
5. **Uma mistura não está excluída, e há sinal dela** (seção 3). Somada à inflação, h² de 0,04 quase não aparece neste teste, e 0,10 escapa em três de cada dez vezes.
6. **PRNP, STX6 e GAL3ST1 continuam abaixo de 5×10⁻⁸** depois de corrigidos. Os sinais fracos encolhem: 213 variantes com p < 10⁻⁵ viram 145.

"Técnico" aqui quer dizer que não é herdabilidade de SNPs com MAF ≥ 1%. O teste não diz se é estratificação, parentesco ou lote.

## 1. Por que este teste separa o que o LDSC não separa

O LDSC extrapola para LD score zero, onde não há SNP nenhum. Herdabilidade em SNPs de LD baixo imita esse intercepto.

Usar os autovalores do LD para separar herdabilidade de confundimento não é ideia nossa: é a base do LDER ([Song 2022](https://doi.org/10.1016/j.ajhg.2022.03.013)), e o HDL ([Ning 2020](https://doi.org/10.1038/s41588-020-0653-y)) também usa a matriz inteira. O que se acrescenta aqui é deixar livre a distribuição dos efeitos por LD e frequência, e medir o teste com simulações neste GWAS.

Aqui a unidade não é o SNP, e sim a **direção da matriz de LD** (autovetor). São 373.190 direções em 1.670 blocos. As duas explicações preveem formas diferentes:

- **Genética:** o excesso de uma direção é proporcional à fração das variantes causais que ela capta. Para variantes comuns, essa fração encolhe até quase zero nas direções de autovalor pequeno. As raras são a exceção (seção 4).
- **Inflação que age como deriva** (estratificação, parentesco, lote): o excesso é o mesmo em todas as direções.
- **Capacidade:** inflar tantas direções custa herdabilidade, e ela tem máximo.

O número principal é o **h²min**, a menor herdabilidade com que a genética sozinha ajusta tão bem quanto o modelo livre. A explicação genética recebe toda a liberdade: 21 classes de variantes (LD × frequência), cada uma com a herdabilidade que quiser.

![Excesso por direção de LD e herdabilidade necessária](resultados/figura1.png)

**Figura 1.** À esquerda, o excesso da sCJD fica perto de 6% em todas as faixas, inclusive onde a genética prevê pouco. A demência com corpos de Lewy, o controle negativo, fica perto de 1. À direita, a herdabilidade que a genética sozinha exigiria.

## 2. O teste funciona?

**Simulação com a verdade conhecida** (LD real, N = 17.679, 100 réplicas por cenário, `resultados/simulacao.json`). "Rejeita" é h²min > 1.

| Verdade | h² | Rejeita a genética sozinha | h²min mediana |
|---|---|---|---|
| Nada | 0 | 0% | 0,00 |
| Genética, qualquer LD | 0,26 | 0% | 0,17 |
| Genética em LD baixo (variância ∝ 1/LD) | 0,64 | 4% | 0,52 |
| Idem, só SNPs do HapMap3 (o T6 do relatório anterior) | 0,37 | 0% | 0,42 |
| Inflação plana de 0,062 | 0 | **96%** | 1,76 |
| Inflação plana + genética | 0,04 | 98% | 1,80 |
| Genética extrema em LD baixo | 2,20 | 100% | 2,86 |
| Variantes raras | 3,18 | 100% | 2,48 |

As duas últimas são genética pura e são rejeitadas. Isso é esperado: o h² delas passa do teto. O teste rejeita "genética com h² plausível", não genética de qualquer tamanho.

**Controles reais, mesmas regras** (`resultados/ataques.json`):

| GWAS | O que se esperava | c | h²min |
|---|---|---|---|
| Canhotismo (UK Biobank) | genética | 0,000 | 0,01 |
| ELA | genética | 0,000 | 0,04 |
| Lewy | sem inflação | 0,000 | 0,05 |
| Crohn | genética | 0,000 | 0,52 |
| Local de nascimento, norte | estratificação | 0,496 | nenhum h² serve |
| Local de nascimento, leste | estratificação | 0,344 | 2,54 |

Os quatro primeiros não rejeitam a genética; os dois estratificados rejeitam. Crohn sai com rótulo "indeterminado", porque 0,52 passa por pouco do corte de 0,5. O ajuste de Crohn e o de ELA é ruim (χ² de 30,9 e 22,5 em 11 faixas), então eles valem pela direção, não pelo valor.

## 3. Resultado na sCJD (`resultados/teste.json`)

| | |
|---|---|
| h²min | **4,37** |
| Inflação plana, sem genética (c) | **0,058** (ep 0,003) |
| Inflação plana, com genética livre até h² = 1 | 0,043 (ep 0,030) |
| χ² do ajuste: livre / só inflação / só genética até h² = 1 | 12,3 / 16,2 / 38,7 |

Só inflação ajusta quase tão bem quanto o modelo livre. Só genética, não. Na simulação, o 4,37 é alto até para inflação pura (o máximo em 100 réplicas foi 4,08): leia-o como "passou do limite", não como medida precisa.

### Sensibilidades

| Mudança | h²min | Resultado |
|---|---|---|
| Composição da amostra: 85% / 55% noroeste europeu | 5,91 / 3,52 | técnico / técnico |
| Sem corrigir θ (fixo em 1) | 6,64 | técnico |
| 50 / 200 grupos de jackknife | 4,44 / 4,68 | técnico / técnico |
| Só SNPs presentes em quatro arrays | 2,22 | técnico |
| Metades do genoma | 1,88 / 1,26 | técnico / técnico |
| Todos + comuns juntos (ajuste ruim) | 3,42 | técnico |
| Só autovalor ≥ 0,1 | 1,85 | **ambos** |
| Só SNPs com MAF ≥ 20% | 0,43 | **indeterminado** |

As duas últimas acionam a regra e fazem o veredito formal ser "indeterminado". Elas falham por motivos diferentes (a emenda 3 corrige o que a emenda 2 dizia):

- **MAF ≥ 20%: falta de poder.** Com inflação pura simulada, essa base rejeita a genética em 1 de 100 réplicas (`resultados/simulacao_comum.json`). O 0,43 observado não ajuda a decidir: 22% das réplicas genéticas dão isso ou mais, e 16% das de inflação plana dão isso ou menos. **Aqui a regra tinha um defeito meu:** exigi que essa checagem repetisse o principal sem medir antes se ela podia. Não troquei a regra depois de ver o resultado.
- **Autovalor ≥ 0,1: sinal de mistura.** Com inflação pura simulada, esse corte rejeita em 40% das réplicas, então tem algum poder. Na sCJD ele rejeita a genética sozinha (h²min 1,85), mas o ajuste melhora ao somar genética à inflação (ganho de 7,7). Com inflação pura e o mesmo corte, um ganho assim aparece em 5 de 100 réplicas. Isso aponta para "técnico e genético juntos".

## 4. O que tentei para derrubar (posterior)

| Ataque | O que aconteceu |
|---|---|
| Erro sistemático no LD calculado, de 1% / 1,5% / 2% por faixa | h²min cai para 3,29 / 2,37 / 1,60. Ainda acima de 1, mas deixa de ser "impossível" |
| Trocar o LD calculado pelo perfil observado em Lewy | h²min 1,90; inflação 0,047 |
| Composição da amostra errada na simulação | **É o ponto mais fraco.** Supor 85% noroeste, quando a amostra é 72%, rejeita genética verdadeira de 0,64 em 35% das réplicas (h²min de até 2,16) |
| Tirar uma faixa de autovalor de cada vez | h²min entre 2,89 e 4,50: nenhuma faixa sozinha sustenta o resultado |
| **Tirar juntas todas as faixas baixas** | **A rejeição some.** Só com autovalor ≥ 0,2, h²min cai para 0,79 (ver abaixo) |
| Ruído próprio de cada SNP (genotipagem ou imputação) | Não aparece: s = −0,0003 (ep 0,0004). O excesso acompanha o LD entre vizinhos |
| Variantes raras (MAF < 1%) | A forma delas é quase plana. Mesmo com captação perfeita, exigiriam h² ≥ 1,43 (0,53 na suscetibilidade) |

### De onde vem a força do teste

Cortando em conjunto as faixas de autovalor baixo (`resultados/cortes.json`; simulações com só cinco réplicas):

| Autovalor a partir de | h²min da sCJD | Ganho ao somar genética | h²min com inflação pura simulada | h²min com genética em LD baixo simulada |
|---|---|---|---|---|
| 0,02 (principal) | 4,37 | 3,9 | 1,22 a 2,15 | 0,38 a 0,62 |
| 0,05 | 2,89 | 6,8 | 0,69 a 1,89 | 0,34 a 0,64 |
| 0,1 | 1,85 | 7,7 | 0,57 a 1,38 | 0,35 a 0,57 |
| 0,2 | 0,79 | 9,4 | 0,45 a 0,85 | 0,34 a 0,49 |
| 0,35 | 0,77 | 9,3 | 0,32 a 0,75 | 0,29 a 0,55 |

- **Contra a genética sozinha, o que decide são as direções baixas**, onde a correção do desajuste de LD é maior: até 43% no principal, para um excesso de 6%. Sem elas o teste perde poder, porque a simulação de inflação pura também cai abaixo de 1. É perda de poder, não refutação; mas o resultado depende de essa correção estar certa. Lewy, corrigida do mesmo jeito, fica perto de 1.
- **O ganho ao somar genética cresce quando se cortam as faixas baixas.** É o segundo motivo para não ler o resultado como "só técnico".

### E o h² de 0,18 dos autores?

Hummerich 2024 obteve 0,18 com o LDSC neste GWAS, sem informar o intercepto. Nas somas de [`../teto_herdabilidade/`](../teto_herdabilidade/RELATORIO.md), 0,18 pede uma inflação de só 1,6%. A daqui, sem genética, é 5,8% (ep 0,3%); a da rota 2 tem limite inferior de 1,8%. O 0,18 fica, portanto, logo fora do que as duas medem. Mas, deixando a genética livre, a inflação daqui é 4,3% com ep de 3,0%, e isso não exclui 1,6%. **O 0,18 parece alto, e não está descartado.**

## 5. Em que condições isto vale

- Herdabilidade de até 1,0 na escala observada, que é 0,37 na suscetibilidade com risco de vida de 1 em 7.000. Seria quase quatro vezes a publicada e daria aos irmãos de um caso cerca de 11 vezes o risco médio.
- Variantes raras com efeito total muito grande não ficam excluídas pela forma, só pelo tamanho.
- A composição da amostra veio das frequências do próprio arquivo e do 1000 Genomas (503 pessoas).
- "Só inflação" não quer dizer genética zero. O teste percebe h² de 0,04 a mais em 19% das réplicas; com 0,10, em 69%. Sem genética nenhuma, ele a acusa em 6%.

## 6. O que muda

**Loci** (`resultados/loci.json`), com χ² dividido por 1,058:

| Locus | p no arquivo | p corrigido | p da replicação (Jones 2020) |
|---|---|---|---|
| PRNP rs1799990 | 2,7×10⁻¹⁵ | 1,5×10⁻¹⁴ | 0,0049 |
| GAL3ST1 rs2267161 | 8,6×10⁻¹⁰ | 2,5×10⁻⁹ | 0,042 |
| STX6 rs3747957 | 9,7×10⁻⁹ | 2,5×10⁻⁸ | 0,0034 |

- **Nenhum dos três cai.** O mais apertado é o STX6: perderia o limiar com inflação de 10,7%, e a estimada é 5,8%. O GAL3ST1 aguenta 27%, mas tem a replicação mais fraca.
- A correção supõe inflação igual no genoma todo. Um artefato local não seria visto assim; a replicação independente é o que protege disso.
- **Sinais fracos:** p < 10⁻⁵ cai de 213 para 145 variantes, e p < 10⁻³ de 10.657 para 7.398. O chr16 sugestivo (BMERB1) vai de 5,7×10⁻⁸ para 1,3×10⁻⁷.

**Conclusões do repositório:**

- O h² de 0,26, obtido com intercepto fixo em 1, conta como genética uma inflação que esta análise não consegue atribuir a ela. A leitura com intercepto livre (0,041) fica mais apoiada.
- No teto de prevenção, as linhas E4 perdem apoio e as E1 ganham. O veredito de "inviável em 5 anos" não muda, porque já valia no caso mais favorável.
- A frase "separar as duas exige dados individuais" era forte demais. O sumário público testa a genética comum contra a inflação plana. **Qual** é a causa técnica continua exigindo os dados individuais.
- A hipótese de erro de imputação SNP a SNP perde força. Sobram estratificação, parentesco e efeito de lote que acompanha o LD.
- Colocalizações: não foram refeitas com o χ² corrigido.

## Limitações

1. Um só GWAS, só europeus, só sumário.
2. O LD de referência é do UK Biobank, e a amostra é multinacional. O desajuste é calculado, não observado.
3. A simulação usa as mesmas 503 pessoas do 1000 Genomas que servem para calcular o desajuste. Ela não testa erro nesse painel; os controles reais testam.
4. O apêndice de Jones 2020 só foi lido depois do resultado (emenda 4). Ele não informa intercepto nem diz se o array entrou como covariável.
5. Eu esperava "técnico" antes de começar, e isso está escrito no plano.
6. As duas análises usam o mesmo GWAS e a mesma ideia. Concordar mostra que o resultado não depende de uma calibração; não é replicação em outros dados.

## Próximo teste

Um GWAS entre os conjuntos de controles, por array, com os dados individuais. Se a inflação de 5,8% aparecer sem nenhum caso, a causa está nos controles. O apêndice indica onde: o Framingham e o eMERGE são americanos e usaram arrays diferentes, e só o eMERGE usou o dos casos.

## Refazer

Sem baixar nada (o que `tests/test_inflacao_gwas.py` confere):

```
cd research/inflacao_gwas
python -I scripts/testa.py dados/base.npz dados/somas_scjd.npz 17679 resultados/teste.json
python -I scripts/ataques.py dados resultados/ataques.json
python -I scripts/cortes.py dados resultados/cortes.json
python -I scripts/figura.py dados resultados resultados/figura1.png
python -I scripts/apendice.py dados resultados/loci.json ../teto_herdabilidade/resultados/h2.json resultados/apendice.json
```

Da fonte: `scripts/prepara.py`, `projeta.py`, `simula.py` e `loci.py`; o uso está no topo de cada um. Entradas com SHA-256 em `dados/sha256_entradas.txt`.
