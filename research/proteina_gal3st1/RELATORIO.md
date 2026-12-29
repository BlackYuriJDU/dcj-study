# A camada de proteína dos três loci de risco da sCJD

Rótulo: **extensão** (plano fixado antes de ler os dados das janelas, mas publicado só junto com os
resultados, e com uma regra de exclusão que não foi seguida: `EMENDAS.md`, item 8). Colocalização não
é mediação; nada aqui vira causalidade nem clínica.

Plano: [`PRE_REGISTRO.md`](PRE_REGISTRO.md), sha256
`71e1bf86077deb78abd0e627363960efcd0bdda4a7e283aa90f3b41e3ff7d9c6`, congelado em
[`CONGELAMENTO.md`](CONGELAMENTO.md). Desvios em [`EMENDAS.md`](EMENDAS.md). Arte prévia em
[`BUSCA.md`](BUSCA.md). Rodado em 29/12/2026.

## 1. Em uma linha

O alelo de risco da sCJD no STX6 anda com **mais sintaxina-6 no líquor** (+0,121 desvio-padrão,
IC 95% +0,076 a +0,167, z +5,23, p = 1,7×10⁻⁷) e os dois sinais são compatíveis com **uma variante
causal compartilhada** (PP.H4 0,98; 0,83 no prior mais conservador). Esse resultado cai no locus
que o plano declarou como **calibração** (P3), não na pergunta primária. A pergunta primária, a do
GAL3ST1, fica **indeterminada**: não há sinal cis dessa proteína em líquor nem em soro, e o poder do
arquivo de soro para chegar ao limiar frouxo deste braço (\|z\| ≥ 4) é 86% para um efeito de 0,10
desvio-padrão e 99% para um de 0,12; abaixo de 0,05 nada é excluído. O que de fato exclui 0,10 no
soro é o intervalo no líder, −0,061 a +0,015, e não o poder.

**Pela letra do plano, a primária nem teria resposta:** a conferência de build falhou nas janelas do
GAL3ST1 e do PRNP, e a regra escrita mandava tirá-las da análise. Corrigi as coordenadas em vez disso,
depois de ver os resultados. O que se diz delas abaixo é por regra emendada, não pela pré-registrada.
A janela do STX6 passou na conferência como escrita.

## 2. O que foi feito

Colocalização ABF entre o risco de sCJD (GCST90001389; 4.110 casos, 13.569 controles) e o nível
medido da proteína do próprio gene, em janela de ±250 kb em torno do líder de risco de cada locus,
em oito arquivos públicos de sumário completo. Implementação do repositório
(`pipeline/lib/coloc_abf.py`), conferida contra o pacote `coloc` 5.2.3 em R.

As 3.506 amostras de líquor **não são de pessoas saudáveis**: Western 2024 descreve 1.243 controles
cognitivamente normais, 1.021 casos de Alzheimer de início tardio e 1.242 pessoas com outras doenças
neurodegenerativas, ou seja, 65% têm alguma doença do cérebro. O texto deles não fala em doença priônica.
No líder do STX6 o arquivo traz n = 3.454.

O lado da sCJD não é a janela crua do GWAS: são as tabelas de pares já versionadas do braço do
sulfatídeo (`../sulfatideo_gal3st1/dados/pares_*.tsv.gz`), que já passaram pela interseção com o
GWAS de lipídeo de Cadby 2022. Por isso o número de variantes de risco disponíveis na janela é
menor que o do arquivo original, e os descartes de cada arquivo estão em `descartes` no resumo.

Todos os arquivos harmonizados vêm em GRCh38, inclusive os de estudos declarados em GRCh37, e o GWAS
da sCJD está em GRCh37. A posição GRCh37 de cada variante sai dos blocos da **cadeia oficial do
Ensembl** ([`dados/liftover_b38_b37.tsv`](dados/liftover_b38_b37.tsv), recortados por
`scripts/blocos_liftover.py`), e o par exige posição exata e alelos compatíveis. Isso importa porque
o deslocamento entre as builds **não é constante dentro da janela** do GAL3ST1 e do PRNP; na do STX6,
que é a do resultado principal, um bloco só cobre tudo. Quatro rsID por janela (dois no centro, dois
nas bordas), conferidos no Ensembl REST nas duas builds, têm de bater exatamente, ou o script aborta.
A primeira versão usava um deslocamento só por janela e a segunda uma tolerância de 2 pb: as duas
perdiam pares, e a história está nas emendas 5 e 7. Os recortes foram gravados por
`scripts/obter_pqtl.py`, que calcula o md5 do fluxo descomprimido e **se recusa a gravar** se ele não
bater com o md5 publicado pelo GWAS Catalog. As fontes e os md5 estão em
[`dados/FONTES.tsv`](dados/FONTES.tsv), os sha256 em [`sha256_entradas.txt`](sha256_entradas.txt).

## 3. Resultados

A coluna do \|z\| é o maior \|z\| da proteína **na janela inteira** do recorte, que é o que a regra
de calibração pede, e não só entre as variantes que pareiam com a sCJD.

| Arquivo | n | pares | max \|z\| cis | PP.H1 | PP.H3 | PP.H4 | Veredito |
|---|---|---|---|---|---|---|---|
| **GAL3ST1 no líquor** (primária) | 3.506 | 1.212 | 3,56 | 0,748 | 0,225 | 0,028 | indeterminado |
| GAL3ST1 no soro | 5.353 | 1.379 | 2,84 | 0,921 | 0,055 | 0,023 | indeterminado |
| **Sintaxina-6 no líquor** | 3.506 | 744 | **5,28** | 0,000 | 0,020 | **0,980** | **compartilhado** |
| STX6 no soro | 5.346 | 906 | 2,88 | 0,725 | 0,028 | 0,248 | indeterminado |
| Proteína priônica no líquor | 3.506 | 1.176 | 3,00 | 0,925 | 0,054 | 0,021 | indeterminado |
| PRNP no soro | 5.351 | 1.390 | 3,60 | 0,921 | 0,063 | 0,015 | indeterminado |
| GAL3ST1 no plasma, afro-americanos | 466 | 1.114 | 3,20 | 0,827 | 0,076 | 0,097 | indeterminado |
| GAL3ST1 no soro, Shetland | 200 | 1.513 | 4,23 | 0,789 | 0,156 | 0,054 | indeterminado |

Nos sete nulos, a massa posterior vai para **PP.H1**: sinal de risco presente, sinal de proteína
ausente. Não é PP.H3 (variantes distintas), que precisaria de sinal nos dois traços.

### P1 e P2 — GAL3ST1, a pergunta primária: indeterminado

PP.H4 0,028 no líquor e 0,023 no soro, longe dos dois limiares pré-registrados (0,8 para
compartilhado, 0,8 em PP.H3 para distinto). Nos dois arquivos grandes não há sinal
cis de GAL3ST1 nem no limiar frouxo deste braço: o maior \|z\| da proteína na janela é 3,56 no
líquor, em rs5997677, a 20 kb do líder de risco e sem efeito de risco ali (z da sCJD +1,40), e 2,84
no soro. Dos dois pequenos, o plasma afro-americano chega a 3,20 e o de Shetland a **4,23**, numa
variante sem efeito de risco que não passa Bonferroni na janela (seção 4). Nenhum dos quatro chega
a 5×10⁻⁸.

No líder de risco rs2267158, o efeito na proteína por alelo de risco é **−0,031 desvio-padrão**
(IC 95% −0,081 a +0,019) no líquor e **−0,023** (−0,061 a +0,015) no soro. Nos dois arquivos
pequenos o ponto troca de sinal e o intervalo cobre tudo: +0,118 (−0,046 a +0,281) no plasma
afro-americano e −0,089 (−0,315 a +0,137) em Shetland. Ou seja, nem o sinal do efeito é consistente
entre as quatro coortes, o que é o que se espera quando não há efeito a ver. Enquanto isso, o mesmo alelo aumenta o sulfatídeo total circulante em **+0,21 desvio-padrão** — todos em desvios-padrão
por alelo, mas com transformações diferentes (normal inversa de postos no sulfatídeo, log10 com escore z
no líquor, Box-Cox no soro), e em traços e coortes diferentes. Ou seja: o
produto da enzima se move 0,21 desvio-padrão enquanto a quantidade medida da própria enzima fica
dentro de ±0,09 no líquor e ±0,07 no soro, pelos limites dos intervalos. Isso é **compatível** com
mudança de atividade e não de abundância, e também com o fluido não refletir o Golgi — não decide
entre as duas, e a comparação atravessa traço, tecido e coorte.

### P3 — calibração: o painel não é cego

A regra pré-registrada era: se nenhum dos seis arquivos de fluido tivesse \|z\| ≥ 4 na janela do
próprio gene, o painel seria declarado cego e todo nulo sairia como "indeterminado por falta de
sinal". **Um dos seis passou** (sintaxina-6 no líquor, \|z\| 5,28 na janela, 5,23 entre os pares), então o
painel detecta efeito cis e os nulos têm leitura — mas uma leitura limitada ao que o poder permite
(P6), e o controle positivo é de plataforma e coorte, não do aptâmero do GAL3ST1.

O limiar \|z\| ≥ 4 do plano é frouxo: equivale a p ≈ 6,3×10⁻⁵, nem perto dos 5×10⁻⁸ usuais. **Esta é
a ressalva mais forte contra o resultado positivo deste braço, e ela vem do artigo-fonte.** Western
2024 define nos próprios métodos: *"We defined cis-pQTL as all variant-aptamer associations with raw
P<5×10⁻⁸ that were within 1MB in either direction of the transcription start site (TSS) of the
corresponding protein-coding gene"*. No arquivo deles, o líder de risco tem p = 1,8×10⁻⁷ e o menor p
entre as 5.178 variantes a até 1 Mb do TSS do STX6 é 1,4×10⁻⁷ (rs534102361, a 1,8 kb do líder): por
essa definição, **isto não conta como pQTL cis em Western 2024**. Dentro deste desenho o par está bem
acima do acaso: sobrevive a Bonferroni na janela (0,05/1.280 variantes = 3,9×10⁻⁵) e ainda com os
seis arquivos no denominador. Mas quem exigir significância genômica para a camada de proteína não
tem aqui o que pedir. Tudo o que vem depois herda isso: o PP.H4 0,98 é "dois picos coincidem, um
deles abaixo do limiar de descoberta", e os 99% de poder da tabela de P6 são 99% de alcançar o mesmo
limiar frouxo.

A colocalização de STX6 no líquor é o resultado positivo deste braço. Ela concorda em direção com o
quadro de cérebro já publicado: Küçükali 2025 ([doi 10.1093/brain/awaf032](https://doi.org/10.1093/brain/awaf032),
resumo no PubMed) associa ao risco o aumento genético da expressão e da proteína de STX6 no cérebro,
e o depósito dele traz PP.H4 0,9917 para a proteína em ROSMAP DLPFC
(`../comparacao_kucukali_2025/dados/deposito_loci.tsv`, versionado aqui; o depósito dá o posterior,
não a direção). Em monócitos com LPS a direção é a oposta (`FINDINGS.md`). Aqui o mesmo sinal aparece num fluido que se coleta em vida. Se alguém já
publicou esta colocalização em líquor, não achei (`BUSCA.md`), e o texto completo de Jiang 2024 não
abriu, então não afirmo que seja inédita. No soro, o mesmo par dá PP.H4 0,248 com \|z\| máximo 2,88: não contradiz, só não decide.

PRNP é nulo nos dois fluidos (PP.H4 0,021 e 0,015), coerente com o valor intermediário do depósito
de cérebro (0,4107): nem lá o sinal de risco do PRNP colocalizava bem com a proteína.

### P4 — direção por alelo de risco

| Locus | Fluido | β por alelo de risco | IC 95% | z | p |
|---|---|---|---|---|---|
| STX6 (rs11586493, G) | líquor | **+0,1214** | +0,0759 a +0,1668 | +5,23 | 1,7×10⁻⁷ |
| STX6 | soro | +0,0464 | +0,0116 a +0,0811 | +2,62 | 0,0089 |
| STX6 (rs1044595, C; líder conjunta do par) | soro | +0,0509 | +0,0162 a +0,0856 | +2,87 | 0,0041 |
| GAL3ST1 (rs2267158, T) | líquor | −0,0311 | −0,0812 a +0,0190 | −1,22 | 0,22 |
| GAL3ST1 | soro | −0,0230 | −0,0614 a +0,0155 | −1,17 | 0,24 |
| GAL3ST1 | plasma, afro-americanos | +0,1176 | −0,0461 a +0,2814 | +1,41 | 0,16 |
| GAL3ST1 | soro, Shetland | −0,0893 | −0,3151 a +0,1365 | −0,77 | 0,44 |
| GAL3ST1 (rs2267161, C) | líquor | −0,0341 | −0,0845 a +0,0162 | −1,33 | 0,18 |
| GAL3ST1 (rs2267161, C) | soro | −0,0231 | −0,0619 a +0,0157 | −1,16 | 0,24 |
| GAL3ST1 (rs2267161, C) | plasma, afro-americanos | +0,1380 | −0,0273 a +0,3032 | +1,64 | 0,10 |
| GAL3ST1 (rs2267161, C) | soro, Shetland | −0,0295 | −0,2589 a +0,2000 | −0,25 | 0,80 |
| PRNP (rs2093390, C) | líquor | −0,0179 | −0,0682 a +0,0324 | −0,70 | 0,49 |
| PRNP | soro | +0,0132 | −0,0233 a +0,0497 | +0,71 | 0,48 |

O plano pedia a líder conjunta de cada par e as duas candidatas do GAL3ST1. A primeira versão desta
tabela trazia só o líder de risco: faltavam a líder conjunta do soro de STX6, que é outra variante, e
rs2267161. Nos outros sete arquivos a líder conjunta é o próprio líder de risco.

Com Holm dentro de cada gene, como pré-registrado, contando todas as linhas: em STX6 as três
sobrevivem (1,7×10⁻⁷ < 0,017; 0,0041 < 0,025; 0,0089 < 0,05); em GAL3ST1 e PRNP nenhuma. Atenção ao
alelo: nas cinco variantes, o alelo de efeito do arquivo da sCJD é o **protetor**, então tudo nesta
tabela está reorientado para o alelo que aumenta o risco.

O desvio-padrão da proteína, que o plano fixou em 1 e mandou conferir pelo estimador do `coloc`, sai
entre 0,907 e 1,011 nos oito arquivos (0,949 no líquor de STX6 e 0,990 no do GAL3ST1).

### P5 — qual das duas variantes do GAL3ST1: sem informação

SNP.PP.H4 de rs2267158 0,541 contra rs2267161 0,454 no líquor, 0,577 contra 0,422 no soro, e
**0,512 contra 0,488** no plasma afro-americano, onde o r² entre as duas é 0,758 em vez de 0,926.
Sem sinal de proteína em nenhum dos três, isso só reflete o sinal de risco e o LD local: não
acrescenta nada ao que o sulfatídeo já mostrou, e era isso que o plano previa ao declarar P5 como
descrição e não teste. O arquivo afro-americano só foi obtido depois de várias tentativas
(EMENDAS.md, item 2).

### P6 — menor efeito detectável, e poder

Na variante líder de cada janela, em desvios-padrão da proteína. O poder é **pós-hoc**: o
pré-registro pediu só o MDE.

| Arquivo | erro-padrão | MDE a \|z\| = 4 | poder p/ 0,05 | 0,10 | 0,1214 |
|---|---|---|---|---|---|
| GAL3ST1 no líquor | 0,0256 | 0,102 | 2% | 47% | 77% |
| **GAL3ST1 no soro** | 0,0196 | 0,079 | 7% | **86%** | **99%** |
| Sintaxina-6 no líquor | 0,0232 | 0,093 | 3% | 62% | 89% |
| STX6 no soro | 0,0177 | 0,071 | 12% | 95% | 100% |
| Proteína priônica no líquor | 0,0257 | 0,103 | 2% | 46% | 77% |
| PRNP no soro | 0,0186 | 0,074 | 9% | 92% | 99% |
| GAL3ST1 no plasma, afro-americanos | 0,0835 | 0,334 | 0% | 0% | 1% |
| GAL3ST1 no soro, Shetland | 0,1152 | 0,461 | 0% | 0% | 0% |

A coluna 0,1214 é o tamanho do efeito que de fato apareceu na sintaxina-6 do líquor. Um efeito desse
tamanho no GAL3ST1 teria chegado a \|z\| ≥ 4 com 99% de probabilidade no soro (98,6% exatos) e 77%
no líquor. Três limites dessa tabela: o poder é para \|z\| ≥ 4, não para significância genômica (no
soro, um efeito de 0,1214 chegaria a 5×10⁻⁸ com 77% de probabilidade, e um de 0,10 com 36%); ele é
calculado na variante líder, que é a mais bem medida da janela (no soro o erro-padrão dela é 0,0196
contra 0,0271 na mediana das 1.592 variantes da janela, então na variante típica o poder para 0,1214
cai para 69%);
e poder não é exclusão — 86% de poder em 0,10 é 14% de chance de não ver. Abaixo de 0,05
desvio-padrão nada é excluído em lugar nenhum.

## 4. O que aguentou ataque

- **Segunda implementação.** `coloc` 5.2.3 em R, lendo o mesmo `dados/pares_proteina.tsv.gz`,
  reproduz as cinco posteriores dos oito conjuntos até a quarta casa
  ([`resultados/coloc_R.tsv`](resultados/coloc_R.tsv)).
- **Mais de um sinal.** `coloc.susie` (susieR 0.14.2) no par do líquor de STX6, com LD de 503
  europeus do 1000 Genomas já versionado no repositório, acha **um conjunto crível por traço**
  (n = 21 e 20, pureza 0,98), os dois apontando a mesma variante 1:180.961.245, com PP.H4 0,9794;
  λ de `estimate_s_rss` 0,0038 e 0,0061, ou seja, sumário e LD de referência batem bem
  ([`resultados/coloc_susie_R.tsv`](resultados/coloc_susie_R.tsv)). **Com um alcance menor do que
  parece:** o painel de LD versionado tem 388 variantes em 199 kb, então essa conferência rodou em
  **309 dos 744 pares** (42%), em 40% da largura da janela. Ela é evidência de um sinal só onde
  enxerga, não na janela inteira. O ABF nessas mesmas 309 dá PP.H4 0,9795, e 0,8268 no prior
  conservador, igual ao da janela toda, então a comparação entre os dois métodos é legítima.
- **Prior.** PP.H4 do líquor de STX6 por p12: 0,980 (10⁻⁵), 0,960 (5×10⁻⁶), **0,827 (10⁻⁶)**. Acima
  do limiar pré-registrado nos três, e no mais conservador por pouco: 0,827 contra 0,8. Nos nulos, o
  prior mexe pouco mas não é nada: no soro de STX6 o PP.H4 cai de **0,248** para 0,141 e 0,032, e no
  plasma afro-americano de 0,097 para 0,051 e 0,011; nos outros cinco fica abaixo de 0,06 em todos os
  três priores. Nenhum chega perto de 0,8 em qualquer prior.
- **Janela** (exploratório, decidido depois dos dados). Encolher de ±250 kb para ±100 kb e ±50 kb
  não move o resultado positivo: STX6 no líquor fica em 0,9795 nas três janelas. Nos sete nulos o
  PP.H4 muda menos de 0,01. O posterior vem da vizinhança do líder, não de variantes distantes.
- **Prior de efeito** (pós-hoc). O artigo do sulfatídeo usa W = 0,2² nos traços quantitativos, e este
  plano fixou 0,15². Com 0,2², o PP.H4 fica em 0,9795 no líquor de STX6, 0,0221 e 0,0181 no GAL3ST1
  (líquor e soro) e abaixo de 0,21 nos outros. Nenhum veredito muda.
- **Uma segunda revisão independente**, por outra sessão, refez liftover, pareamento e coloc com código
  próprio e chegou aos mesmos posteriores. O que ela derrubou está em `EMENDAS.md`, item 8, e em
  `CORRECOES.md`.
- **Coordenadas.** Com um deslocamento só por janela, de 19,8% a 20,9% dos pares dos quatro arquivos
  do GAL3ST1 (233 a 299 variantes) e 11,1% e 10,5% dos dois do PRNP (130 e 146) sumiam sem aviso, e
  até 2 pares por arquivo casavam a variante errada. Nos do STX6 o deslocamento único já era exato.
  Refazer tudo com a cadeia oficial **não mudou nenhum veredito**: o PP.H4 do GAL3ST1 no líquor
  passou de 0,0280 na primeira versão para 0,0276, e no soro de 0,0238 para 0,0234.
- **O \|z\| alto no VIKING não conta como sinal cis.** O arquivo de 200 pessoas passa o limiar
  \|z\| ≥ 4 no rs73392169, a 69 kb do líder, com efeito de 0,70 desvio-padrão, frequência 0,93 e sem
  efeito de risco (z da sCJD −0,32). O p do próprio arquivo é 3,3×10⁻⁵, acima do corte de Bonferroni
  para as 2.164 variantes da janela (2,3×10⁻⁵). Não entrou na regra de calibração (emenda 4).

## 5. O que isto não mostra

- **Aptâmero, e o que o nulo do GAL3ST1 não resolve.** Os quatro arquivos de GAL3ST1 são SomaScan.
  A ausência de sinal cis é compatível com duas coisas que estes dados não separam: a troca
  Val29Met não muda a quantidade medida, ou o aptâmero não acompanha esta proteína em fluido. O
  controle positivo (sintaxina-6, z 5,23 no mesmo arquivo de líquor) vale para a plataforma e a
  coorte, **não** para o aptâmero do GAL3ST1. Em STX6 o líder é não codificante, então o artefato
  de epítopo não se aplica ao resultado principal deste braço.
- **Fluido não é cérebro — e isso vale para os dois lados.** GAL3ST1 é proteína de membrana do
  Golgi, tipo II, com o domínio catalítico luminal, e rs2267161 cai dentro da hélice transmembrana
  15–35 (UniProt Q99999): o que um ensaio pega em soro ou líquor é forma solúvel ou liberada, não a
  enzima na membrana. **A sintaxina-6 é igualmente intracelular** — SNARE da rede trans-Golgi — então
  a mesma objeção vale com a mesma força para o que o ensaio mede dela no líquor. A diferença entre
  os dois resultados é que num há sinal e no outro não, não que um meça a proteína certa e o outro
  não. O que colocaliza é a quantidade de sintaxina-6 que chega ao líquor; por que ela chega, e de
  que célula, estes dados não dizem.
- **Sobreposição de amostras não conferida.** As coortes de líquor (ADNI e DIAN entre elas, pelos
  métodos de Western 2024) e os controles do GWAS de sCJD podem ter pessoas em comum; o coloc supõe
  estudos independentes. O artigo de Jones 2020 não nomeia país nem consórcio dos controles no texto
  principal, mas o apêndice dele, lido neste repositório
  (`../inflacao_gwas/APENDICE_JONES2020.md`), lista eMERGE (1.163 pessoas) e Framingham entre as oito
  fontes de controle — as duas dos Estados Unidos, de onde vem o ADNI. Não há como medir a
  sobreposição com dado público, e sobreposição empurra o posterior na direção de H4.
- **Armadilha de quem for refazer isto.** No arquivo harmonizado da sCJD, a coluna
  `effect_allele_frequency` traz a frequência do alelo **menor**, não a do alelo de efeito: em
  rs11586493 ela diz 0,4196 para o alelo A, que no arquivo de líquor tem 0,5815, e nenhuma das
  6.314.492 linhas passa de 0,5. Quem derivar a direção dessa coluna inverte o
  sinal. A análise aqui tira as frequências dos arquivos de proteína, então não depende dela.
- **Um único resultado positivo**, num estudo, numa plataforma, num fluido, e numa amostra em que 65%
  das pessoas têm Alzheimer ou outra doença neurodegenerativa. Não é uma medida em gente saudável.
- **PP.H4 não aponta a variante.** No painel europeu do 1000 Genomas, 22 outras variantes têm
  r² ≥ 0,95 com o líder do STX6, e os conjuntos críveis têm 21 e 20. O que os dados sustentam é um sinal
  compartilhado naquele bloco, não que rs11586493 seja a causal.
- **Existem dados maiores, e eles não foram analisados aqui.** As versões anteriores diziam que estes
  quatro arquivos eram todos os GWAS públicos da proteína GAL3ST1. Está errado (`CORRECOES.md`).
  O **Fenland** (Pietzner 2021, 10.708 pessoas) tem o sumário completo dos três aptâmeros no Synapse
  (GAL3ST1 em syn53002885), sob termos que o usuário precisa aceitar. O **deCODE** (Ferkingstad 2021,
  [doi 10.1038/s41588-021-00978-w](https://doi.org/10.1038/s41588-021-00978-w), 35.559 islandeses)
  entrega o sumário completo por formulário. E o **UK Biobank** mediu a sintaxina-6 por Olink, uma
  tecnologia de anticorpos, em 32.907 europeus (syn51471422), mas não o GAL3ST1 nem a proteína priônica.
  Os três exigem conta ou cadastro, então ficaram para um plano próprio (`BUSCA.md`, seção 4).
- **O que a tabela do deCODE já diz.** A Tabela Suplementar 2 deles lista 28.191 associações com
  p ≤ 1,8×10⁻⁹. Para esses três aptâmeros há 21 (14 do GAL3ST1, 4 do STX6, 3 do PRNP), **todas em trans**
  ([`dados/decode_pqtl_st2.tsv`](dados/decode_pqtl_st2.tsv)). Numa conta aproximada e pós-hoc, a partir do
  erro-padrão do soro, um efeito cis de 0,057 desvio-padrão no líder do GAL3ST1 teria 80% de chance de
  entrar nessa lista. Isso aperta o nulo no sangue, com o mesmo aptâmero e portanto com a mesma dúvida, e
  não diz nada do líquor. Os dois estudos são de islandeses e podem ter pessoas em comum.
- **Ascendência.** Os seis arquivos que têm poder são de europeus. O arquivo afro-americano
  (466 pessoas) e o de Shetland (200) não detectariam nem um efeito de 0,12 desvio-padrão, então
  eles descrevem direção e não testam nada.
- **O que o catálogo diz sobre os aptâmeros não ajuda.** Dois dos oito estudos têm associação curada
  no GWAS Catalog (API v2, 29/12/2026, [`dados/associacoes_catalogo.tsv`](dados/associacoes_catalogo.tsv)),
  todas em trans: o GAL3ST1 em soro (GCST90090264) tem **duas**, rs528298-A em CFH (p = 3×10⁻¹⁴) e
  rs704-G em SARM1/VTN (p = 1×10⁻²⁵), e o STX6 em soro (GCST90086509) tem **uma**, rs74480769-G em C7
  (p = 3×10⁻¹²). Uma versão anterior deste relatório lia as duas primeiras como prova de que o
  aptâmero do GAL3ST1 funciona. **Não provam, e retiro isso** (`CORRECOES.md`). VTN e CFH são pontos
  pleiotrópicos do SomaScan: no próprio estudo de soro o rs704 se associa a **595 proteínas**
  (Gudjonsson 2022, [doi 10.1038/s41467-021-27850-z](https://doi.org/10.1038/s41467-021-27850-z),
  segundo o PubMed), e Pietzner 2021
  ([doi 10.1126/science.abj1541](https://doi.org/10.1126/science.abj1541), segundo o PubMed) lista as
  duas regiões entre oito com 59 a 1.539 proteínas cada e diz que trans-pQTL inespecíficos assim
  "possibly interfere with the measurement technique rather than the biology of the protein target".
  No catálogo, rs704 aparece em 2.110 associações, rs528298 em 104 e rs74480769 em 168. Então **não há
  evidência, a favor nem contra, de que o aptâmero do GAL3ST1 acompanhe essa proteína em fluido**, e
  as duas leituras do nulo seguem abertas.
- **Arte prévia.** Western 2024 (PMC11831731,
  [doi 10.1038/s41588-024-01972-8](https://doi.org/10.1038/s41588-024-01972-8), segundo o PubMed),
  fonte dos arquivos de líquor: o texto principal, na versão do PMC, não contém "STX6", "GAL3ST1",
  "PRNP", "prion" nem "Creutzfeldt". Cita "five members of the syntaxin family" regulados em trans por
  uma região do cromossomo 3, sem dizer quais no texto. A colocalização deles é contra risco de
  Alzheimer. Das tabelas suplementares, abertas depois da segunda revisão (o arquivo principal, com 53
  abas), os três aptâmeros aparecem na lista de anotação (tabela 1), e em nenhuma tabela de pQTL, de
  análise condicional ou de colocalização. Jiang 2024 (PMID 38996988,
  [doi 10.1016/j.nbd.2024.106599](https://doi.org/10.1016/j.nbd.2024.106599)), segundo o resumo no
  PubMed, usa "expression, single-cell expression, DNA methylation, and protein quantitative trait
  locus data from blood and brain tissues" e lista STX6 entre cinco alvos de evidência mais forte;
  o texto completo **não pôde ser aberto** (três rotas falharam), então qual pQTL de proteína eles
  usaram fica **não verificado** aqui, e este relatório não afirma que a camada de proteína do STX6
  nunca foi tocada: afirma que, no líquor e com este desenho, ela é medida aqui.
- Colocalização não é mediação, e variante compartilhada não ordena os fenótipos.

## 6. Como refazer

```sh
# 1. recortes (baixa, confere o md5 publicado e grava só a janela)
#    argumentos: url md5 cromossomo inicio_b38 fim_b38 deslocamento_b38_menos_b37 saida
.venv/bin/python -I research/proteina_gal3st1/scripts/obter_pqtl.py \
  "$(awk -F'\t' '$1=="liquor_STX6"{print $5}' research/proteina_gal3st1/dados/FONTES.tsv)" \
  "$(awk -F'\t' '$1=="liquor_STX6"{print $6}' research/proteina_gal3st1/dados/FONTES.tsv)" \
  1 180742109 181242109 30864 research/proteina_gal3st1/dados/liquor_STX6_GCST90421275.tsv

#    região cis de Western 2024 (±1 Mb do TSS), pelo índice tabix; blocos de liftover; catálogo
.venv/bin/python -I research/proteina_gal3st1/scripts/recorte_por_indice.py \
  "$(awk -F'\t' '$1=="liquor_STX6"{print $5}' research/proteina_gal3st1/dados/FONTES.tsv)" \
  1 180023121 182023121 research/proteina_gal3st1/dados/liquor_STX6_cis_1Mb.tsv.gz
.venv/bin/python -I research/proteina_gal3st1/scripts/blocos_liftover.py \
  GRCh38_to_GRCh37.chain.gz research/proteina_gal3st1/dados/liftover_b38_b37.tsv
.venv/bin/python -I research/proteina_gal3st1/scripts/consulta_catalogo.py \
  research/proteina_gal3st1/dados/associacoes_catalogo.tsv
#    pQTL dos três aptâmeros na Tabela Suplementar 2 do deCODE (endereço no cabeçalho do script)
.venv/bin/python -I research/proteina_gal3st1/scripts/extrai_decode.py \
  41588_2021_978_MOESM4_ESM.xlsx research/proteina_gal3st1/dados/decode_pqtl_st2.tsv

# 2. análise (escreve resultados/resumo.json)
.venv/bin/python -I research/proteina_gal3st1/scripts/analise.py

# 3. conferência independente em R (coloc 5.2.3 e susieR 0.14.2; minutos)
Rscript research/proteina_gal3st1/scripts/coloc_R.R
```

Deslocamentos b38 − b37 usados no recorte: chr22 (GAL3ST1) −395.987, chr1 (STX6) +30.864, chr20
(PRNP) +19.354. Eles só valem na vizinhança do líder, então o `pos37` gravado nos recortes é
aproximado: `analise.py` o descarta e recalcula a partir do `pos38` (emenda 7).

Os números deste relatório são reconferidos por `tests/test_proteina_gal3st1.py` a cada `make test`.
