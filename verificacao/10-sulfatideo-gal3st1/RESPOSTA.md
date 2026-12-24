# Risco de sCJD e sulfatídeo do sangue no GAL3ST1

## Conclusão
1. **O sinal de risco de sCJD no GAL3ST1 e o sinal principal do sulfatídeo do sangue são compatíveis com a mesma variante causal** (sulfatídeo total: PP.H4 0,999 com p12 = 1e-5 e 0,990 com 1e-6). O alelo de risco aumenta o sulfatídeo.
2. **Isso não mostra que o sulfatídeo do sangue causa a doença.** Um segundo sinal do lipídio, no mesmo locus, não traz efeito na sCJD. O cérebro dá resultado nulo, mas numa espécie que também não responde no sangue.
3. **A randomização mendeliana fora do locus é sugestiva e frágil.** O IVW é 0,240 (p = 0,002), mas cai para 0,095 (p = 0,34) sem os cromossomos 4 e 17.

## Prompt 1: colocalização

![GAL3ST1](fig1_gal3st1.png)

Em cima, |z| da sCJD e do sulfatídeo total. No meio, razões de Wald nos dois sinais. Embaixo, efeito do alelo de risco no sangue e no cérebro.

### 1 e 2. coloc.abf e arredondamento
Desvio-padrão a priori de 0,2 nos dois traços (no pacote `coloc`, sdY = 0,2/0,15 para o lipídio).

| Locus | Lipídio | H1 (1e-5) | H3 (1e-5) | H4 (1e-5) | H4 com z do p | H1 (1e-6) | H3 (1e-6) | H4 (1e-6) | H4 com z do p |
|---|---|---|---|---|---|---|---|---|---|
| GAL3ST1 | Total | 2,0×10^−22 | 0,0010 | 0,9990 | 0,9992 | 2,0×10^−21 | 0,0099 | 0,9901 | 0,9918 |
| GAL3ST1 | 16:0 | 1,1×10^−34 | 0,0014 | 0,9986 | 0,9991 | 1,1×10^−33 | 0,0135 | 0,9865 | 0,9915 |
| GAL3ST1 | 16:0-OH | 3,7×10^−27 | 0,0010 | 0,9990 | 0,9989 | 3,7×10^−26 | 0,0099 | 0,9901 | 0,9894 |
| GAL3ST1 | 24:0 | 1,7×10^−12 | 0,0010 | 0,9990 | 0,9991 | 1,7×10^−11 | 0,0099 | 0,9901 | 0,9909 |
| GAL3ST1 | 24:0-OH | 7,5×10^−20 | 0,0014 | 0,9986 | 0,9989 | 7,4×10^−19 | 0,0135 | 0,9865 | 0,9888 |
| GAL3ST1 | 24:1 | 0,884 | 0,0893 | 0,0266 | 0,0266 | 0,905 | 0,0915 | 0,0027 | 0,0027 |
| GAL3ST1 | 24:1-OH | 1,7×10^−12 | 0,0010 | 0,9990 | 0,9992 | 1,7×10^−11 | 0,0099 | 0,9901 | 0,9919 |
| GAL3ST1 | Mono-hexosil | 0,915 | 0,0757 | 0,0095 | 0,0095 | 0,922 | 0,0764 | 0,0010 | 0,0010 |
| GAL3ST1 | Di-hexosil | 0,935 | 0,0556 | 0,0093 | 0,0093 | 0,943 | 0,0561 | 0,0009 | 0,0009 |
| GAL3ST1 | Tri-hexosil | 0,920 | 0,0703 | 0,0092 | 0,0092 | 0,928 | 0,0709 | 0,0009 | 0,0009 |
| PRNP | Total | 0,923 | 0,0595 | 0,0171 | 0,0173 | 0,938 | 0,0604 | 0,0017 | 0,0018 |
| STX6 | Total | 0,900 | 0,0780 | 0,0214 | 0,0209 | 0,918 | 0,0796 | 0,0022 | 0,0021 |

- Colocalizam: total, 16:0, 16:0-OH, 24:0, 24:0-OH e 24:1-OH. **Não há sinal** em 24:1 nem nas hexosilceramidas (PP.H1 alto: só a sCJD tem sinal).
- PRNP e STX6 não mostram sinal de sulfatídeo: a colocalização é própria do GAL3ST1.
- **O arredondamento não muda a conclusão.** O z muda no máximo 0,35 e o PP.H4 dos seis lipídios fica entre 0,986 e 0,999 em todas as versões. Nos demais o PP.H4 nunca passa de 0,03.

### 3. SuSiE-RSS e coloc.susie
Das 1.529 variantes, 1.517 estão no painel, sem alelos incompatíveis e sem sinais de troca de alelo no diagnóstico de LD (uma única suspeita, em 24:0).

- **sCJD:** 1 conjunto, com 22:30950360 e 22:30953295 (rs2267161), r² de 0,92 entre elas. PIP de 0,57 para a primeira.
- **Total e 16:0:** 2 conjuntos. O primeiro tem as mesmas duas variantes. O segundo tem 15, de 31118395 a 31186297, com topo em rs1040422 e r² de 0,001 com o primeiro.
- **16:0-OH, 24:0, 24:0-OH e 24:1-OH:** 1 conjunto, com as mesmas duas variantes.
- **24:1 e hexosilceramidas:** nenhum conjunto.

| Lipídio | Sinal do lipídio | H3 (1e-5) | H4 (1e-5) | H3 (1e-6) | H4 (1e-6) |
|---|---|---|---|---|---|
| Total | 1 | 0,0009 | 0,9991 | 0,0085 | 0,9915 |
| Total | 2 | 0,9297 | 0,0015 | 0,9309 | 0,0002 |
| 16:0 | 1 | 0,0009 | 0,9991 | 0,0088 | 0,9912 |
| 16:0 | 2 | 0,9030 | 0,0022 | 0,9047 | 0,0002 |
| 16:0-OH | 1 | 0,0011 | 0,9989 | 0,0109 | 0,9891 |
| 24:0 | 1 | 0,0009 | 0,9991 | 0,0089 | 0,9911 |
| 24:0-OH | 1 | 0,0011 | 0,9989 | 0,0110 | 0,9890 |
| 24:1-OH | 1 | 0,0008 | 0,9992 | 0,0082 | 0,9918 |

O segundo sinal **não** colocaliza com a sCJD. Ele é modesto: p condicional de cerca de 1e-5 no total e 3e-6 em 16:0, sem chegar à significância genômica. Mas aparece nas cinco versões do teste para total e 16:0 (z arredondado, sem palindrômicas, sem EP anômalo, MAF ≥ 1%); em 16:0-OH, aparece em três de cinco.

### 4. Direção
O alelo de risco **aumenta** o sulfatídeo. Em 22:30953295, o alelo C soma 0,168 ao log-odds de sCJD (OR 1,18) e 0,21 DP ao sulfatídeo total.

### 5. Razão de Wald nos dois sinais
| Lipídio | Wald, sinal 1 (EP) | Wald, sinal 2 (EP) | p, diferença (delta) | p (verossimilhança) | Poder |
|---|---|---|---|---|---|
| Total | 0,81 (0,15) | −0,09 (0,30) | 0,008 | 0,015 | 56% |
| 16:0 | 0,68 (0,12) | −0,08 (0,29) | 0,014 | 0,022 | 51% |
| 16:0-OH | 0,74 (0,14) | −0,09 (0,33) | 0,019 | 0,031 | 46% |

- As razões **diferem**. Se o sulfatídeo do sangue fosse o mediador, com efeito linear, o segundo sinal deveria dar +0,116 no log-odds. O observado é −0,012 (EP 0,043).
- Isso pesa contra o nível no sangue como mediador único. É compatível com efeito do primeiro sinal em outro tecido, com pleiotropia ou com um segundo sinal que age só no sangue.
- **A evidência é moderada** (p de 0,008 a 0,022 no total e em 16:0). O teste tinha 51% a 56% de poder. Se o segundo sinal estiver superestimado, a diferença encolhe. As espécies são correlacionadas e não contam como confirmações independentes.

### 6. Cérebro
- z em 22:30953295: **−0,87** para o alelo T (p = 0,38), ou +0,87 para o alelo de risco C, mesmo sentido do sangue.
- coloc.abf com o z: PP.H1 0,891, H3 0,084 e H4 0,025 (p12 = 1e-5); H4 0,0025 com 1e-6.
- Efeito do alelo C: 0,041 DP (IC 95% −0,051 a 0,133). Com n = 1.016, há 80% de poder para p < 0,05 a partir de 0,13 DP.
- **O que o nulo permite dizer:** um efeito de 0,21 DP, como o do total no sangue, seria detectado (99% de poder para p < 0,05; PP.H4 ≥ 0,8 em 86,5% de 400 simulações). Ele é improvável **nessa espécie**.
- **O que não permite:** a espécie do cérebro é a 24:1, e a 24:1 do sangue também é nula (0,026 DP para o alelo C; p = 0,19). Com um efeito desse tamanho, o poder seria de 9%. O nulo não contradiz o sangue nem exclui efeito em outras espécies do cérebro.

### 7. O que se pode e o que não se pode afirmar
**Pode-se:** há compatibilidade forte com uma variante causal comum; o alelo de risco eleva o sulfatídeo do sangue; os dados reduzem a duas as candidatas testadas.

**Não se pode:** dizer que o sulfatídeo medeia o risco; separar as duas variantes; dizer que o GAL3ST1 é o gene causal só com estes dados; concluir sobre o sulfatídeo do cérebro em geral.

## Prompt 2: randomização mendeliana

![Randomização mendeliana](fig2_mr.png)

Estimativa de cada instrumento, IVW com e sem os cromossomos 4 e 17, e MR-Egger, na poda r² < 0,001.

### 1. Instrumentos
De 639 variantes, 31 saem com a região do chr22. Em 310 das 639 os alelos estavam invertidos entre os traços e foram alinhados; nenhuma era incompatível. **Sobram 7 instrumentos com r² < 0,001 e 8 com r² < 0,01.**

| Variante | Alelo + | β sulfatídeo | β sCJD (EP) | Wald (EP) | F |
|---|---|---|---|---|---|
| 1:55505647 | G | 0,45 | 0,022 (0,106) | 0,05 (0,24) | 37 |
| 4:115463103 | G | 0,19 | 0,075 (0,027) | 0,39 (0,14) | 100 |
| 11:61604814 | C | 0,13 | −0,015 (0,027) | −0,12 (0,21) | 42 |
| 12:67818109 | A | 0,65 | 0,165 (0,145) | 0,25 (0,22) | 29 |
| 17:37400025 | G | 0,12 | 0,079 (0,029) | 0,66 (0,24) | 33 |
| 19:11193091 | T | 0,18 | 0,053 (0,039) | 0,30 (0,22) | 39 |
| 19:45411941 * | C | 0,14 | −0,000 (0,038) | −0,00 (0,27) | 31 |
| 19:45412079 | C | 0,21 | 0,001 (0,049) | 0,00 (0,23) | 34 |

\* Só entra na poda r² < 0,01. Todos estão orientados ao alelo que aumenta o sulfatídeo.

### 2. IVW, Q e MR-Egger
| Poda r² | n | IVW (EP) | p, efeito fixo | p, efeito aleatório | Q (p) | Egger, inclinação (EP) | p | Intercepto (p) |
|---|---|---|---|---|---|---|---|---|
| 0,001 | 7 | 0,240 (0,077) | 0,0020 | 0,0106 | 8,82 (0,18) | 0,145 (0,266) | 0,61 | 0,019 (0,72) |
| 0,010 | 8 | 0,222 (0,074) | 0,0029 | 0,0107 | 9,53 (0,22) | 0,171 (0,253) | 0,52 | 0,010 (0,84) |

O Q não acusa heterogeneidade, mas com 7 instrumentos tem pouco poder. O MR-Egger não apoia nem refuta: o intervalo é largo demais. A mediana ponderada dá 0,283 (p = 0,010) e 0,269 (p = 0,012).

### 3. Retirando cromossomos
| Retirado | β (0,001) | p | β (0,01) | p |
|---|---|---|---|---|
| nenhum | 0,240 | 0,0020 | 0,222 | 0,0029 |
| 1 | 0,263 | 0,0013 | 0,241 | 0,0021 |
| 4 | 0,176 | 0,0556 | 0,158 | 0,0698 |
| 11 | 0,297 | 0,0004 | 0,272 | 0,0007 |
| 12 | 0,238 | 0,0040 | 0,218 | 0,0058 |
| 17 | 0,193 | 0,0184 | 0,177 | 0,0240 |
| 19 | 0,265 | 0,0028 | 0,265 | 0,0028 |
| 1 e 4 | 0,199 | 0,0463 | 0,176 | 0,0614 |
| 1 e 11 | 0,332 | 0,0002 | 0,300 | 0,0004 |
| 1 e 12 | 0,264 | 0,0027 | 0,239 | 0,0043 |
| 1 e 17 | 0,212 | 0,0148 | 0,193 | 0,0203 |
| 1 e 19 | 0,301 | 0,0017 | 0,301 | 0,0017 |
| 4 e 11 | 0,248 | 0,0159 | 0,217 | 0,0240 |
| 4 e 12 | 0,160 | 0,1131 | 0,141 | 0,1375 |
| 4 e 17 | 0,095 | 0,3384 | 0,084 | 0,3688 |
| 4 e 19 | 0,185 | 0,1026 | 0,185 | 0,1026 |
| 11 e 12 | 0,304 | 0,0007 | 0,274 | 0,0013 |
| 11 e 17 | 0,249 | 0,0051 | 0,225 | 0,0077 |
| 11 e 19 | 0,349 | 0,0004 | 0,349 | 0,0004 |
| 12 e 17 | 0,183 | 0,0372 | 0,166 | 0,0474 |
| 12 e 19 | 0,267 | 0,0058 | 0,267 | 0,0058 |
| 17 e 19 | 0,204 | 0,0320 | 0,204 | 0,0320 |

**Sim, depende dos cromossomos 4 e 17.** Sem o 4, o p passa de 0,05. Sem os dois, a estimativa cai para 0,095 (IC 95% −0,10 a 0,29). Esse intervalo ainda contém 0,24, e o poder ali era de 67%: a associação deixa de ter apoio, mas não fica refutada. São 21 pares por poda, então os p servem para medir influência, não como testes.

### 4. Palindrômicos
**Um: 17:37400025 (C/G)**, justamente um dos dois que sustentam o resultado.
- Pela frequência não dá para conferir: o arquivo não traz a da exposição, e a coluna `eaf_out` é, na prática, a do alelo menor.
- **Pelo LD dá, indiretamente.** O sinal de β exposição × β desfecho não depende do alelo contado. As 81 vizinhas não palindrômicas com r² ≥ 0,95 têm todas o mesmo sinal, com Wald de 0,62 a 0,71 contra 0,66 nele. A orientação está coerente.
- Trocá-lo por 17:37397852, não palindrômica, dá IVW de 0,238 (p = 0,002). Se estivesse invertido, o IVW seria 0,106 (p = 0,17).

### 5. Interpretação
- A direção concorda com o GAL3ST1: mais sulfatídeo, mais risco. O tamanho não. O Wald do sinal principal do GAL3ST1 é 0,81, contra 0,24 fora do locus (p = 0,0008). Se 0,24 fosse o efeito causal do nível no sangue, ele não explicaria o tamanho do efeito ali.
- **Pleiotropia é a maior ameaça.** Pelo que sei, sem conferir nestes arquivos, vários instrumentos caem em loci clássicos de lipoproteínas: 1:55505647 no PCSK9, 11:61604814 nos FADS, 19:11193091 junto ao LDLR e as duas de 19:45,41 Mb no APOE. O sulfatídeo do sangue circula em lipoproteínas, então o instrumento pode refletir o lipídio carreador.
- Leitura honesta: hipótese a testar com MR multivariável (LDL, apoB, triglicérides), não evidência de causa.

## Problemas nos dados e no método
1. **A poda r² < 0,001 está abaixo do ruído do painel.** Com 503 pessoas, duas variantes sem LD têm r² médio de 0,002, e 48% dos pares passam de 0,001 por acaso.
2. **r² < 0,01 deixa passar um par dependente:** 19:45411941 e 19:45412079 estão a 138 pb, com r² de 0,0098. r² baixo entre alelos pouco frequentes, a 138 pb, não garante independência. O resultado com 7 é o mais defensável.
3. **`eaf_out` é a frequência do alelo menor**, não a do alelo de efeito: no chr22 ela discorda do painel em 20 de 29 variantes. Não serve para orientar palindrômicas. É o mesmo defeito que apareceu no pacote do STX6.
4. **O LD vem de um painel externo de 503 pessoas**, não das amostras dos GWAS. Isso pesa mais no segundo sinal, que é fraco.
5. **O EP dos lipídios sugere n desigual entre variantes.** Ele passa de 1,4 vez o esperado em 5% delas. Retirar as anômalas não muda os conjuntos principais.
6. **Um erro no arquivo do cérebro:** 22:30725302 (rs182231864) tem frequência 0,99 contra 0,25 no painel, sinal de variantes diferentes unidas pela posição. Está longe do sinal e não afeta o resultado.
7. **A escala do cérebro é outra:** o desvio-padrão implícito é 0,22. Por isso usei o z.
8. **632 variantes de `pares_gal3st1` não têm rsid**, inclusive a líder. O arquivo do cérebro a identifica como rs2267158.
9. **Duas variantes da exposição não têm LD** (17:37406139 e 4:115520169) e saíram da poda. Nenhuma era a líder do cromossomo.
10. **Não há como conferir sobreposição de amostras** nem a direção global dos betas com estes arquivos.
11. O instrumento do chr12 é raro (frequência 0,8% no desfecho), com efeito de 0,65 DP. Pode estar superestimado.

## Arquivos
Tabelas em `tabelas/`; código e saídas em `gal3st1_analise.ipynb` (células em R e Python). Pacotes: R 4.5.3, coloc 5.2.3, susieR 0.14.2. Semente da simulação do cérebro: 101; da mediana ponderada: 1.
