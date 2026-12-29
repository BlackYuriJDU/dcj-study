# A camada de proteína dos três loci de risco da sCJD

Rótulo: **extensão** (plano fixado e commitado antes dos dados). Colocalização não é mediação;
nada aqui vira causalidade nem clínica.

Plano: [`PRE_REGISTRO.md`](PRE_REGISTRO.md), sha256
`71e1bf86077deb78abd0e627363960efcd0bdda4a7e283aa90f3b41e3ff7d9c6`, congelado em
[`CONGELAMENTO.md`](CONGELAMENTO.md). Desvios em [`EMENDAS.md`](EMENDAS.md). Arte prévia em
[`BUSCA.md`](BUSCA.md). Rodado em 29/12/2026.

## 1. Em uma linha

O alelo de risco da sCJD no STX6 anda com **mais sintaxina-6 no líquor** (+0,121 desvio-padrão,
IC 95% +0,076 a +0,167, z +5,23, p = 1,7×10⁻⁷) e os dois sinais são compatíveis com **uma variante
causal compartilhada** (PP.H4 0,98; 0,83 no prior mais conservador). A pergunta primária, a do
GAL3ST1, fica **indeterminada**: não há sinal cis dessa proteína em líquor nem em soro, e o poder
do arquivo de soro é 86% para um efeito de 0,10 desvio-padrão e 99% para um de 0,12; abaixo de 0,05
nada é excluído.

## 2. O que foi feito

Colocalização ABF entre o risco de sCJD (GCST90001389; 4.110 casos, 13.569 controles) e o nível
medido da proteína do próprio gene, em janela de ±250 kb em torno do líder de risco de cada locus,
em oito arquivos públicos de sumário completo. Implementação do repositório
(`pipeline/lib/coloc_abf.py`), conferida contra o pacote `coloc` 5.2.3 em R.

Todos os arquivos harmonizados vêm em GRCh38, inclusive os de estudos declarados em GRCh37; o
deslocamento por janela foi conferido por duas âncoras de rsID em cada janela antes de qualquer
cálculo, e o script aborta se alguma discordar (`ancoras_de_build_conferidas` no resumo). Os recortes
foram gravados por `scripts/obter_pqtl.py`, que calcula o md5 do fluxo descomprimido e **se recusa a
gravar** se ele não bater com o md5 publicado pelo GWAS Catalog — as fontes e os md5 estão em
[`dados/FONTES.tsv`](dados/FONTES.tsv), os sha256 dos recortes em
[`sha256_entradas.txt`](sha256_entradas.txt).

## 3. Resultados

| Arquivo | n | pares | max \|z\| cis | PP.H1 | PP.H3 | PP.H4 | Veredito |
|---|---|---|---|---|---|---|---|
| **GAL3ST1 no líquor** (primária) | 3.506 | 964 | 3,56 | 0,758 | 0,214 | 0,028 | indeterminado |
| GAL3ST1 no soro | 5.353 | 1.099 | 2,78 | 0,933 | 0,043 | 0,024 | indeterminado |
| **Sintaxina-6 no líquor** | 3.506 | 744 | **5,23** | 0,000 | 0,020 | **0,980** | **compartilhado** |
| STX6 no soro | 5.346 | 906 | 2,88 | 0,725 | 0,028 | 0,248 | indeterminado |
| Proteína priônica no líquor | 3.506 | 1.046 | 2,60 | 0,930 | 0,049 | 0,021 | indeterminado |
| PRNP no soro | 5.351 | 1.244 | 3,15 | 0,925 | 0,059 | 0,015 | indeterminado |
| GAL3ST1 no plasma, afro-americanos | 466 | 883 | 3,20 | 0,837 | 0,064 | 0,098 | indeterminado |
| GAL3ST1 no soro, Shetland | 200 | 1.215 | 4,23 | 0,805 | 0,140 | 0,056 | indeterminado |

Nos sete nulos, a massa posterior vai para **PP.H1**: sinal de risco presente, sinal de proteína
ausente. Não é PP.H3 (variantes distintas), que precisaria de sinal nos dois traços.

### P1 e P2 — GAL3ST1, a pergunta primária: indeterminado

PP.H4 0,028 no líquor e 0,024 no soro, longe dos dois limiares pré-registrados (0,8 para
compartilhado, 0,8 em PP.H3 para distinto). Não existe pQTL cis de GAL3ST1 em nenhum dos quatro
arquivos: o maior \|z\| da proteína na janela é 3,56 no líquor, em rs5997677, a 20 kb do líder de
risco e sem efeito de risco ali (z da sCJD +1,40).

No líder de risco rs2267158, o efeito na proteína por alelo de risco é **−0,031 desvio-padrão**
(IC 95% −0,081 a +0,019) no líquor e **−0,023** (−0,061 a +0,015) no soro. Nos dois arquivos
pequenos o ponto troca de sinal e o intervalo cobre tudo: +0,118 (−0,046 a +0,281) no plasma
afro-americano e −0,089 (−0,315 a +0,137) em Shetland. Ou seja, nem o sinal do efeito é consistente
entre as quatro coortes, o que é o que se espera quando não há efeito a ver. Enquanto isso, o mesmo
alelo aumenta o sulfatídeo total circulante em **+0,21 desvio-padrão** — mesma escala (resíduo
transformado por normal inversa de postos, por alelo), traços e coortes diferentes. Ou seja: o
produto da enzima se move 0,21 desvio-padrão enquanto a quantidade medida da própria enzima fica
dentro de ±0,09 no líquor e ±0,07 no soro, pelos limites dos intervalos. Isso é **compatível** com
mudança de atividade e não de abundância, e também com o fluido não refletir o Golgi — não decide
entre as duas, e a comparação atravessa traço, tecido e coorte.

### P3 — calibração: o painel não é cego

A regra pré-registrada era: se nenhum dos seis arquivos de fluido tivesse \|z\| ≥ 4 na janela do
próprio gene, o painel seria declarado cego e todo nulo sairia como "indeterminado por falta de
sinal". **Um dos seis passou** (sintaxina-6 no líquor, \|z\| 5,23), então o painel detecta efeito
cis de verdade e os nulos têm leitura — mas uma leitura limitada ao que o poder permite (P6), e o
controle positivo é de plataforma e coorte, não do aptâmero do GAL3ST1.

A colocalização de STX6 no líquor é o resultado positivo deste braço. Ela concorda em direção com o
quadro de cérebro já publicado: Küçükali 2025 depositou PP.H4 0,9917 para proteína de STX6 em
ROSMAP DLPFC (`../comparacao_kucukali_2025/dados/deposito_loci.tsv`, versionado aqui), e no cérebro
o alelo de risco aumenta a expressão de STX6 (linha do `FINDINGS.md` sobre monócitos com LPS, onde a
direção é a oposta). Aqui o mesmo sinal aparece num fluido que se coleta em vida. Se alguém já
publicou esta colocalização em líquor, não achei (`BUSCA.md`), e o texto completo de Jiang 2024 não
abriu, então não afirmo que seja inédita. No soro, o mesmo par dá PP.H4 0,248 com \|z\| máximo 2,88: não contradiz, só não decide.

PRNP é nulo nos dois fluidos (PP.H4 0,021 e 0,015), coerente com o valor intermediário do depósito
de cérebro (0,4107): nem lá o sinal de risco do PRNP colocalizava bem com a proteína.

### P4 — direção por alelo de risco

| Locus | Fluido | β por alelo de risco | IC 95% | z | p |
|---|---|---|---|---|---|
| STX6 (rs11586493, G) | líquor | **+0,1214** | +0,0759 a +0,1668 | +5,23 | 1,7×10⁻⁷ |
| STX6 | soro | +0,0464 | +0,0116 a +0,0811 | +2,62 | 0,0089 |
| GAL3ST1 (rs2267158, T) | líquor | −0,0311 | −0,0812 a +0,0190 | −1,22 | 0,22 |
| GAL3ST1 | soro | −0,0230 | −0,0614 a +0,0155 | −1,17 | 0,24 |
| PRNP (rs2093390, C) | líquor | −0,0179 | −0,0682 a +0,0324 | −0,70 | 0,49 |
| PRNP | soro | +0,0132 | −0,0233 a +0,0497 | +0,71 | 0,48 |

Com Holm dentro de cada gene, como pré-registrado: em STX6 os dois sobrevivem (1,7×10⁻⁷ < 0,025 e
0,0089 < 0,05); em GAL3ST1 e PRNP nenhum. Atenção ao alelo: nos três líderes, o alelo de efeito do
arquivo da sCJD é o **protetor**, então tudo nesta tabela está reorientado para o alelo que aumenta
o risco.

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

A coluna 0,1214 é o tamanho do efeito que de fato apareceu na sintaxina-6 do líquor. Um efeito
desse tamanho no GAL3ST1 teria sido visto com 99% de probabilidade no soro e 77% no líquor. Abaixo
de 0,05 desvio-padrão nada é excluído em lugar nenhum.

## 4. O que aguentou ataque

- **Segunda implementação.** `coloc` 5.2.3 em R, lendo o mesmo `dados/pares_proteina.tsv.gz`,
  reproduz as cinco posteriores dos oito conjuntos até a quarta casa
  ([`resultados/coloc_R.tsv`](resultados/coloc_R.tsv)).
- **Mais de um sinal.** `coloc.susie` (susieR 0.14.2) no par do líquor de STX6, com LD de 503
  europeus do 1000 Genomas já versionado no repositório, acha **um conjunto crível por traço**
  (n = 21 e 20, pureza 0,98), os dois apontando a mesma variante 1:180.961.245, com PP.H4 0,9794;
  λ de `estimate_s_rss` 0,0038 e 0,0061, ou seja, sumário e LD de referência batem bem
  ([`resultados/coloc_susie_R.tsv`](resultados/coloc_susie_R.tsv)).
- **Prior.** PP.H4 do líquor de STX6 por p12: 0,980 (10⁻⁵), 0,960 (5×10⁻⁶), **0,827 (10⁻⁶)**. Acima
  do limiar nos três. Nos nulos, mexer no prior não muda nada (PP.H4 ≤ 0,06 em todos).
- **Janela** (exploratório, decidido depois dos dados). Encolher de ±250 kb para ±100 kb e ±50 kb
  não move nenhum posterior: STX6 no líquor fica em 0,9795 nas três janelas, e os nulos variam na
  terceira casa. O posterior vem da vizinhança do líder, não de variantes distantes.
- **O |z| alto no VIKING não é sinal cis.** O arquivo de 200 pessoas passa o limiar \|z\| ≥ 4, mas no
  rs73392169, 70 kb do líder, com efeito de 0,70 desvio-padrão, frequência 0,93 e sem efeito de
  risco (z da sCJD −0,32). Com ~1.200 variantes correlacionadas na janela e n = 200, isso é o que o
  acaso produz; não entra como sinal cis e não entrou na regra de calibração.

## 5. O que isto não mostra

- **Aptâmero, e o que o nulo do GAL3ST1 não resolve.** Os quatro arquivos de GAL3ST1 são SomaScan.
  A ausência de sinal cis é compatível com duas coisas que estes dados não separam: a troca
  Val29Met não muda a quantidade medida, ou o aptâmero não acompanha esta proteína em fluido. O
  controle positivo (sintaxina-6, z 5,23 no mesmo arquivo de líquor) vale para a plataforma e a
  coorte, **não** para o aptâmero do GAL3ST1. Em STX6 o líder é não codificante, então o artefato
  de epítopo não se aplica ao resultado principal deste braço.
- **Fluido não é cérebro.** GAL3ST1 é proteína de membrana do Golgi, tipo II, com o domínio
  catalítico luminal, e rs2267161 cai dentro da hélice transmembrana 15–35 (UniProt Q99999): o que
  um ensaio pega em soro ou líquor é forma solúvel ou liberada, não a enzima na membrana.
- **Sobreposição de amostras não conferida.** As coortes de líquor (ADNI entre elas) e os controles
  norte-americanos do GWAS de sCJD podem ter pessoas em comum; o coloc supõe estudos independentes.
  Não há como medir isso com dado público, e sobreposição empurra o posterior na direção de H4.
- **Um único resultado positivo**, numa coorte, numa plataforma, num fluido.
- **Ascendência.** Os seis arquivos que têm poder são de europeus. O arquivo afro-americano
  (466 pessoas) e o de Shetland (200) não detectariam nem um efeito de 0,12 desvio-padrão, então
  eles descrevem direção e não testam nada.
- **Rota do catálogo indisponível.** Os seis estudos de fluido não têm associação curada no GWAS
  Catalog (zero em todos, conferido pela API v2 em 29/12/2026), então não dá para usar "este ensaio
  tem pQTL em outro lugar do genoma" como controle de que cada aptâmero mede algo herdável.
- **Arte prévia.** Western 2024 (PMC11831731), fonte dos arquivos de líquor, foi lido verbatim em
  ~119.800 de 190.889 caracteres (resumo, resultados, discussão e métodos) e **não** contém
  "Creutzfeldt", "prion", "CJD", "STX6", "syntaxin-6" nem "GAL3ST1": a colocalização deles é contra
  risco de Alzheimer. Jiang 2024 (PMID 38996988,
  [doi 10.1016/j.nbd.2024.106599](https://doi.org/10.1016/j.nbd.2024.106599)), segundo o resumo no
  PubMed, usa "expression, single-cell expression, DNA methylation, and protein quantitative trait
  locus data from blood and brain tissues" e lista STX6 entre cinco alvos de evidência mais forte;
  o texto completo **não pôde ser aberto** (três rotas falharam), então qual pQTL de proteína eles
  usaram fica **não verificado** aqui, e este relatório não afirma que a camada de proteína do STX6
  nunca foi tocada — afirma que, no líquor e com este desenho, ela é medida aqui.
- Colocalização não é mediação, e variante compartilhada não ordena os fenótipos.

## 6. Como refazer

```sh
# 1. recortes (baixa, confere o md5 publicado e grava só a janela)
#    argumentos: url md5 cromossomo inicio_b38 fim_b38 deslocamento_b38_menos_b37 saida
.venv/bin/python -I research/proteina_gal3st1/scripts/obter_pqtl.py \
  "$(awk -F'\t' '$1=="liquor_STX6"{print $5}' research/proteina_gal3st1/dados/FONTES.tsv)" \
  "$(awk -F'\t' '$1=="liquor_STX6"{print $6}' research/proteina_gal3st1/dados/FONTES.tsv)" \
  1 180742109 181242109 30864 research/proteina_gal3st1/dados/liquor_STX6_GCST90421275.tsv

# 2. análise (escreve resultados/resumo.json)
.venv/bin/python -I research/proteina_gal3st1/scripts/analise.py

# 3. conferência independente em R (coloc 5.2.3 e susieR 0.14.2; minutos)
Rscript research/proteina_gal3st1/scripts/coloc_R.R
```

Deslocamentos b38 − b37 por janela, conferidos por duas âncoras cada: chr22 (GAL3ST1) −395.987,
chr1 (STX6) +30.864, chr20 (PRNP) +19.354.

Os números deste relatório são reconferidos por `tests/test_proteina_gal3st1.py` a cada `make test`.
