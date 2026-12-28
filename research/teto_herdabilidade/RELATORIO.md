# O teto da estratificação genética da sCJD sob herdabilidade comum arbitrária

**Tipo:** extensão (cálculo de limite com dados públicos). Não é descoberta biológica, não é
mediação, não é causalidade e não é indicação clínica. Nada aqui recomenda rastreio genético.

**Plano congelado antes de qualquer cálculo:** [`PLANO.md`](PLANO.md)
(sha256 em [`CONGELAMENTO.md`](CONGELAMENTO.md)); desvios em [`EMENDAS.md`](EMENDAS.md).

## Pergunta

[`research/teto_prevencao/`](../teto_prevencao/RELATORIO.md) mostrou que **com os loci conhecidos**
(códon 129 do *PRNP*, *STX6*, *GAL3ST1*) o 1% de maior risco genético tem cerca de 2 vezes o risco
médio e um ensaio de prevenção de 5 anos recrutado por genótipo precisaria de mais de um milhão de
participantes. O próprio relatório declara o limite dessa conta: *"Estes loci não limitam o efeito de
SNPs comuns ainda não descobertos"*.

Este relatório fecha essa lacuna. A pergunta aqui não é quanto os loci conhecidos concentram, e sim
**quanto qualquer escore aditivo poderia concentrar**, dado quanto da responsabilidade (liability) ele
explica. O resultado não depende de quais loci já foram achados.

## Método (`scripts/teto_h2.py`)

Modelo de limiar de responsabilidade (Falconer): responsabilidade = g + e, com g ~ N(0, R²),
e ~ N(0, 1 − R²), doente se passar de T = Φ⁻¹(1 − K). Risco de quem tem responsabilidade genética g:
Φ((g − T)/√(1 − R²)). Risco relativo do estrato dos q maiores = média do risco no estrato ÷ K.

- **R² é a variância da responsabilidade explicada pelo escore**, não a herdabilidade. Com
  normalidade conjunta, usar um escore imperfeito que capta ρ² da responsabilidade genética h² dá
  exatamente o mesmo que um escore perfeito com R² = ρ²·h² (refutação 4 do plano). Por isso o eixo é
  R²: a mesma curva serve para o teto (toda a variação comum, preditor perfeito) e para qualquer
  escore real.
- K (risco de vida de sCJD) = 1/7.000, faixa 1/5.000 a 1/10.000; incidência em 65+ de 5,9 por milhão
  por ano × 0,85; ensaio de 5 anos com HR 0,5, α 0,05, poder 80%, 1:1, eventos por Schoenfeld. São
  os mesmos valores, a mesma origem (Maddox 2020, PMID 31757870) e a **mesma fórmula** de
  `teto_prevencao`, para que as duas contas sejam comparáveis. Como lá, são aproximações do próprio
  repositório, não números publicados.
- O modelo discreto publicado (27 genótipos com risco relativo multiplicativo) é convertido para a
  escala de responsabilidade por uma identidade exata dentro do modelo de limiar: com penetrância
  p_G = RR_G·K, a variância explicada é V₀/(1 + V₀), com V₀ = Var_f(Φ⁻¹(p_G)).

Reproduzir:

```
.venv/bin/python -I research/teto_herdabilidade/scripts/teto_h2.py \
  research/teto_prevencao/resultados/teto.json research/teto_herdabilidade/resultados/teto_h2
.venv/bin/python -m pytest tests/test_teto_herdabilidade.py -q
```

## Resultado 1 — quanto os loci conhecidos explicam da responsabilidade

| Quantidade | Valor |
|---|---|
| R² dos três loci conhecidos (códon 129 + *STX6* + *GAL3ST1*) | **0,0173** |
| R² do códon 129 sozinho | 0,0159 (91,5% do total) |
| Risco relativo do 1% de maior risco, modelo publicado | 2,07 |
| Risco relativo **máximo** possível em qualquer estrato, modelo publicado | 2,34 |
| Risco relativo do 1% de um escore normal com a mesma R² | 3,35 |
| AUC publicada / AUC do modelo de limiar com R² = 0,0173 | 0,632 / 0,641 |

As duas rotas concordam no agregado (AUC dentro de 0,01, o critério fixado no plano) e divergem na
cauda, por um motivo estrutural, não por erro: o escore dos loci conhecidos é dominado pelo códon
129, que tem **três categorias e forma de U** (MM 2,62, MV 1, VV 3,10), então seu risco relativo
máximo é 1,58 e o do conjunto é 2,34 — nenhum estrato pode passar disso. Um escore normal de mesma
variância chega a 3,35 no 1%. A conta disso está em [`EMENDAS.md`](EMENDAS.md) (emenda 1), com a
convergência discreto→contínuo que a sustenta.

O mesmo vale para o códon 129 isolado: com R² 0,0159 ele entrega 1,58 no 1%, contra 3,20 de um
escore normal de igual variância.

**Consequência prática:** a lacuna entre 2,07 e 3,35 é de forma do escore, não de variância. Um
escore poligênico futuro com a mesma variância explicada já concentraria 1,6 vez mais risco no 1%.

## Resultado 2 — o teto, como função de R² (estrato de 1%)

| R² da responsabilidade | AUC | RR no 1% | Risco de vida no 1% | Casos no 1% | Participantes do ensaio | Pessoas a genotipar |
|---|---|---|---|---|---|---|
| 0,0173 (hoje) | 0,641 | 3,4 | 1 em 2.088 | 3,4% | 1,04 milhão | 104 milhões |
| 0,02 | 0,651 | 3,6 | 1 em 1.930 | 3,6% | 958 mil | 96 milhões |
| 0,05 | 0,732 | 6,7 | 1 em 1.040 | 6,7% | 516 mil | 52 milhões |
| 0,10 | 0,812 | 12,3 | 1 em 567 | 12,3% | 281 mil | 28 milhões |
| 0,20 | 0,901 | 25,4 | 1 em 275 | 25,4% | 137 mil | 14 milhões |
| 0,30 | 0,947 | 40,4 | 1 em 173 | 40,4% | **86 mil** | 8,6 milhões |
| 0,50 | 0,987 | 71,4 | 1 em 98 | 71,4% | 49 mil | 4,9 milhões |
| 1,00 (teto absoluto) | 1,000 | 100,0 | 1 em 70 | 100% | 35 mil | 3,5 milhões |

No estrato de 0,1% os números do ensaio caem mais (27,6 mil participantes em R² = 0,30), ao custo de
genotipar 27,6 milhões de pessoas.

![**Figura 1.** Teto da estratificação genética na sCJD. **A.** Risco relativo médio do estrato de 1% e de 10% de maior risco, contra a variância da responsabilidade explicada pelo escore (R²); a estrela marca os três loci conhecidos (R² 0,0173), e ela fica abaixo da curva porque aquele escore tem risco relativo máximo 2,34 (Resultado 1). **B.** Participantes de um ensaio de prevenção de 5 anos recrutado no 1% de maior risco, e quantas pessoas é preciso genotipar para achá-los; a linha horizontal é o limiar de 100.000 fixado no plano e a vertical, o R² = 0,263 que o alcança. Eixos em escala log. Modelo de limiar com risco de vida 1 em 7.000; R² da sCJD é desconhecido.](resultados/figura_teto.png)

**Inversão (desfecho principal E1).** O menor R² em que o ensaio de 5 anos cabe em 100.000
participantes é **0,263** no estrato de 1% e **0,129** no de 0,1%. A partir de 5% de estrato não
existe R² que resolva: nem com R² = 1 o ensaio cai abaixo de 100.000 (174 mil em 5%).

## Resultado 3 — a regra de decisão fixada no plano disparou

O plano dizia: se com R² = 0,30 o estrato de 1% exigir 100.000 participantes ou menos, a conclusão de
`teto_prevencao` é **qualificada**. Exigiu 86.067. Então:

> A inviabilidade do recrutamento por genótipo na sCJD **não é estrutural**. Ela depende de quanto da
> responsabilidade a variação comum explica. Com os loci de hoje (R² 0,017) o ensaio é inviável por
> mais de uma ordem de grandeza; a partir de R² ≈ 0,26 ele entra na faixa de 100.000 participantes,
> que é grande mas concebível.

Duas ressalvas que vêm do mesmo cálculo e não podem ser separadas dele:

1. **O custo não some, muda de lugar.** Para achar 86 mil pessoas no 1% é preciso genotipar 8,6
   milhões. A seleção por genótipo troca seguimento por rastreio, e não existe fração q que
   minimize os dois: quem minimiza o número de genotipados é q = 1, ou seja, não selecionar.
2. **R² da sCJD é desconhecido.** As buscas no PubMed de 28/12/2026 registradas no plano não acharam
   nenhuma estimativa publicada de herdabilidade por SNP para sCJD; o GWAS de Jones 2020 (PMID
   32949544) afirma no resumo que a doença tem "herdabilidade parecida com a de outras doenças
   neurodegenerativas", sem dar o número no texto que conseguimos ler. R² = 0,30 é **cenário
   declarado no plano**, não estimativa. A tabela inteira existe justamente porque o valor é
   desconhecido.

## Resultado 4 — a objeção mais forte: um R² alto seria compatível com um GWAS que achou 3 loci?

**Exploratório, fora do plano** (acrescentado depois de ver os resultados acima: [`EMENDAS.md`](EMENDAS.md),
emenda 3). Um revisor hostil diria: se a variação comum explicasse 30% da responsabilidade, o GWAS já
teria achado muito mais do que três loci. Dá para responder com o próprio modelo, sem nenhuma fórmula
de conversão de escala: reparte-se R² em n variantes causais comuns de efeito igual, calcula-se a
frequência alélica em casos e controles a partir das penetrâncias, e daí o poder de cada variante no
tamanho de amostra do arquivo depositado (4.110 casos, 13.569 controles, α = 5×10⁻⁸).

| R² | Variantes causais mínimas compatíveis com 3 loci (MAF 0,3) |
|---|---|
| 0,05 | 271 |
| 0,10 | 762 |
| 0,20 | 2.627 |
| 0,30 | **6.248** |
| 0,50 | 31.235 |
| 0,70 | 217.232 |
| 0,90 | nenhuma até 1 milhão: **incompatível** |

Com MAF 0,1 os mínimos sobem pouco (282, 827, 2.737, 6.511, 32.551, 226.384). Exemplos do cálculo:
R² = 0,30 repartido em 100 variantes daria OR 1,58 por alelo e 100 loci descobertos; em 1.000, OR
1,16 e cerca de 476; em 10.000, OR 1,047 e 0,8 locus. O GWAS achou 3.

Leitura: **R² = 0,30 não é incompatível com o que o GWAS achou, mas exige que a responsabilidade
esteja espalhada por pelo menos uns 6.000 variantes comuns** — poligenia parecida com a de outros
traços complexos. Já R² perto de 0,9 é incompatível com 3 loci em qualquer poligenia testada: com
tão pouca variância residual o genótipo quase determina a doença, e as associações seriam enormes.
Isso é um limite superior grosseiro vindo do dado, não uma estimativa de herdabilidade.

Ressalvas deste resultado, que é o mais frágil do relatório: efeitos iguais entre as variantes
causais (irreal), variantes independentes e sem LD, um único limiar de descoberta, e o próprio piso
do α — com muitas variantes o número esperado volta a subir por falso-positivo, e por isso a
varredura é log-espaçada entre 50 e 1 milhão e o relatório não lê o mínimo como limite limpo. O
comparador "3 loci" é o que este repositório reproduz no arquivo depositado
(`pipeline/reports/relatorio_qc_gwas_gcst90001389.md`); o artigo original usou desenho de dois
estágios com 41 SNPs genome-wide.

## Sensibilidades (refutação 3 do plano)

| Mudança | R² necessário para 100 mil (1%) | Participantes em R² = 0,30 |
|---|---|---|
| Base (K = 1/7.000, 5 anos, HR 0,5) | 0,263 | 86.067 |
| K = 1/5.000 | 0,276 | 90.700 |
| K = 1/10.000 | 0,251 | 81.668 |
| 10 anos de seguimento | 0,141 | 43.033 |
| HR 0,7 em 5 anos | não existe | 286.803 |
| HR 0,7 em 10 anos | 0,411 | 143.402 |

Preditor imperfeito (refutação 4): com h² = 0,30 e um escore que capta metade da responsabilidade
genética (ρ² = 0,5, R² = 0,15), o estrato de 1% exige 186.738 participantes; com ρ² = 0,25
(R² = 0,075), 367.525.

## O que foi feito para derrubar o resultado

1. **Monte Carlo independente** (10 milhões de pessoas simuladas, semente fixa): RR do 1% em
   R² = 0,30 dá 41,02 contra 40,37 da fórmula (1,6%, dentro do ruído de 1.414 casos simulados), e
   AUC 0,9470 contra 0,9473. Em R² = 0,10, 12,77 contra 12,34.
2. **Três rotas de integração** para a mesma média de cauda (grade em probabilidade, grade linear e
   integral em g): concordam em 4 casas.
3. **Ida e volta da conversão** de modelo de risco relativo para responsabilidade: parte-se do modelo
   de limiar com R² conhecida, geram-se os RR por genótipo e recupera-se a R² com erro de 0,02% a
   1,8% (o erro cresce com R², como esperado numa conversão que supõe variância residual fixa).
4. **Aproximação fechada de cauda** (RR(q) ≈ [1 − Φ(Φ⁻¹(1−q) − c√R²)]/q, c = T/(1−R²)) como quarta
   rota: 3,28 contra 3,35 em R² = 0,0173 e 7,05 contra 6,73 em 0,05. Ela quebra em R² grande
   (69,6 contra 40,4 em 0,30), como se espera de uma aproximação de risco minúsculo — está no
   relatório como limite declarado, não como confirmação.
5. **Bordas:** R² → 0 dá RR 1 e AUC 0,5; q = 1 dá RR 1.
6. **Convergência discreto→contínuo** (exata, por binomial): um escore de 3 a 1.000 loci com a mesma
   R² converge para a curva contínua, o que mostra que a diferença para o modelo publicado vem da
   forma daquele escore (códon 129 em U, risco relativo máximo 2,34), não de discretização em si.

## Limitações

- **R² da sCJD é desconhecido.** A curva é um mapa, não uma estimativa. Converter o λGC do GWAS
  (1,0587, `pipeline/reports/relatorio_qc_gwas_gcst90001389.md`) em herdabilidade exigiria LD de
  referência genome-wide, que não foi calculado aqui.
- O teto supõe escore **normalmente distribuído** e medido sem erro. O Resultado 1 mostra que um
  escore de poucos loci com efeito limitado fica abaixo da curva de mesma R².
- Modelo de limiar: aditividade na responsabilidade, normalidade, sem interação, sem variante rara
  do *PRNP* (que define a doença genética, outra população). Só ancestralidade europeia.
- O risco relativo do modelo de limiar é sobre risco de vida; aplicá-lo como multiplicador da
  incidência em 65+ supõe risco proporcional entre idades, premissa herdada de `teto_prevencao`.
- K e a incidência são aproximações dos EUA; mortalidade competitiva ignorada.
- Nada aqui diz que um ensaio desses deveria ser feito, nem que alguém deveria ser genotipado. O
  cálculo é de viabilidade estatística, e o custo, o dano do rastreio e a ética do uso de genótipo
  não entram nele.
