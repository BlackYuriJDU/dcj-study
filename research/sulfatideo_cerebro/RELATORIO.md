# O sinal de GAL3ST1 também é o sinal da microestrutura da substância branca

Rótulo: **extensão**, com uma parte de **reprodução** (ver `../../FINDINGS.md`). Pré-registro
congelado em `PRE_REGISTRO.md` (SHA-256 em `CONGELAMENTO.md`), publicado no commit 40d4f7c antes de
baixar qualquer GWAS de imagem. Mudanças posteriores em `EMENDAS.md`. Continua
`../sulfatideo_gal3st1/`.

## O que isto fecha

Em `../sulfatideo_gal3st1/` o elo que ficava faltando era o cérebro: o único GWAS público de
sulfatídeo cerebral tem 1.016 pessoas e mede justamente a espécie que não acompanha no sangue, e o
teste ficou indeciso. Aqui o desfecho de cérebro passa a ser a microestrutura da substância branca
medida por ressonância em cerca de 20.859 pessoas do UK Biobank, vinte vezes mais.

## Dados

- Risco de sCJD: GCST90001389 (Jones e col. 2020, Lancet Neurol), GRCh37.
- Sulfatídeo total circulante: GCST90025214 (Cadby e col. 2022, Nat Commun), GRCh37, resíduos
  transformados por normal inversa baseada em postos.
- Imagem: seis GWAS de Smith SM e col. 2021 no GWAS Catalog, n de 20.859 a 20.860, britânicos.
  Quatro de ICVF (GCST90004385 ProbtrackX fma, GCST90004329 genu do corpo caloso, GCST90004330
  corpo do corpo caloso, GCST90004345 ramo posterior da cápsula interna direita) e dois de MD
  (GCST90004063 cíngulo hipocampal direito, GCST90004230 ProbtrackX fmi). Painel fixado no
  pré-registro por uma regra que não olha para UGT8.
- eQTL por tipo de célula: Bryois e col. 2022, Zenodo 6104982, oito tipos; md5 de cada arquivo
  conferido contra o registro e anotado em `dados/proveniencia_bryois.tsv`.

Os arquivos harmonizados do GWAS Catalog trazem a posição em GRCh38 mesmo com GRCh37 no nome, e a
ordem das colunas muda de arquivo para arquivo (`EMENDAS.md`, emenda 2). Foram lidos direto do FTP
do EBI por índice tabix remoto, sem baixar os 1,4 GB de cada um, e casados por rsID com o recorte
GRCh37 do GWAS da sCJD.

## H8a — o efeito na variante líder, orientado ao alelo que aumenta o sulfatídeo

Em PRNP, onde o sulfatídeo não tem sinal, a orientação é pelo alelo de risco. Valores em z.

| locus | líder | sulfatídeo | risco | ICVF fma | ICVF genu | ICVF corpo | ICVF cápsula | MD cíngulo | MD fmi |
|---|---|---|---|---|---|---|---|---|---|
| GAL3ST1 | rs2267161 | +10,5 | +6,13 | **-8,53** | **-7,69** | **-9,29** | **-8,26** | **+6,06** | **+5,81** |
| UGT8 | rs1460784 | +10,0 | +2,75 | -0,90 | -2,41 | -1,78 | -1,45 | +0,91 | +1,07 |
| FADS1/2 | rs174577 | +6,5 | -0,57 | +2,79 | +3,27 | +3,31 | +2,99 | -1,91 | -2,60 |
| PRNP | rs2093390 | -1,14 | +7,97 | -0,47 | -0,91 | -1,00 | -0,69 | +0,45 | -0,44 |

A previsão declarada antes de olhar era ICVF negativo e MD positivo. Ela se cumpre nos seis traços
em GAL3ST1 e nos seis em UGT8. Em FADS sai invertida nos seis. Em PRNP não há efeito. Os seis
traços vêm das mesmas pessoas e medem tratos que se sobrepõem, então contam como dois desfechos,
não seis testes; nenhum p corrigido por multiplicidade é calculado em cima disso.

## H8b e H8c — colocalização

| locus | imagem × sulfatídeo | imagem × risco |
|---|---|---|
| GAL3ST1 | **PP.H4 0,999 nos seis** (0,989–0,990 em p12 = 1e-6) | **PP.H4 0,999 nos seis** (0,987–0,991) |
| UGT8 | 0,005 a 0,077, com PP.H1 de 0,52 a 0,96 | 0,003 a 0,061, com PP.H0 de 0,42 a 0,83 |
| FADS1/2 | 0,60 (genu) e 0,64 (corpo), direção invertida; 0,02 a 0,26 nos outros | 0,001 a 0,054 |
| PRNP | 0,001 a 0,002, com PP.H0 ~0,90 | 0,006 a 0,008, com PP.H1 ~0,96 |

Em GAL3ST1, portanto, **o sinal de risco, o sinal do sulfatídeo circulante e o sinal da
microestrutura da substância branca são um sinal só**. Essa é a parte de reprodução: o padrão já
estava descrito neste repositório como observação a partir do Open Targets
(`../execucao_onda1_v2.1/RELATORIO.md`, §3); aqui ele é refeito com código próprio, com os
sumários completos e com os controles.

Em UGT8 a colocalização **não** sustenta sinal compartilhado: PP.H1 alto quer dizer sinal só na
exposição, com a imagem fraca demais para o teste decidir.

## O que não se sustentou

**O nível de sulfatídeo não prevê a direção na substância branca.** Se o que importasse fosse o nível,
qualquer locus que o aumentasse deslocaria a substância branca na mesma direção. FADS1/2 aumenta o
sulfatídeo (z +6,5) e **aumenta** o ICVF (z +2,8 a +3,3), com colocalização moderada no corpo
caloso (PP.H4 0,60 e 0,64), e não mexe no risco (z -0,57). Ou seja, o nível medido de sulfatídeo
circulante não determina a direção na substância branca. FADS altera a dessaturação de ácidos
graxos e com isso a composição de todas as classes de lipídio, então o efeito dele sobre o
sulfatídeo total não é a mesma intervenção que mexer no passo de sulfação; mas isso é
interpretação, não resultado. São quatro loci numa coorte só, e FADS1/2 é muito pleiotrópico, então
o contraste descreve os dados e não isola a via. Ele converge com o que a frente do GAL3ST1 achou
depois, na `main`: o segundo sinal de sulfatídeo do locus, a 236 kb, move o lipídio e não move o
risco (razão de Wald -0,04, ep 0,32, contra 0,83 na líder).

**UGT8 fica como sugestão, não como resultado.** Além do PP.H4 baixo, a análise condicional
aproximada na janela (`resultados/condicional_ugt8.json`) mostra que ali há mais de um sinal: na
exposição, depois de condicionar em rs1460784, sobra |z| de 4,16 perto de b37 4:115,63 Mb; na
imagem, o pico bruto da janela não é a líder do sulfatídeo e sim b37 4:115.534.729 (z -3,55, r =
0,26 com a líder), que fica dentro de UGT8 e sobrevive ao condicionamento com z -3,03. Com mais de
um sinal em cada traço, um coloc de variante única não decide nada nessa janela.

**Os eQTL não decidem (H9).** Entre os oito tipos de célula de Bryois e col., GAL3ST1 e UGT8 só
passam o filtro de expressão em **oligodendrócitos e OPCs/COPs**; nos outros seis não há nem par
testado. Nenhum eQTL coloca: GAL3ST1 × risco dá PP.H4 0,032 em oligodendrócitos e 0,064 em
OPCs/COPs, com PP.H1 de 0,88 a 0,90, e na variante líder o z do eQTL é -0,76 e -1,32. Isso é o
esperado: Küçükali e col. 2025 mostram que a variante índice de GAL3ST1 é uma troca de aminoácido
(p.Val29Met) e dizem que por isso o gene não deve aparecer em TWAS ou PWAS. Em UGT8 o maior |z| de
eQTL em toda a janela é 2,6, então o teste é fraco demais para dizer qualquer coisa.

## Limitações

1. Colocalização não é mediação. Mesmo em GAL3ST1, onde os três sinais são um só, não está
   mostrado que a microestrutura esteja no caminho causal entre a variante e a doença.
2. Os três traços colocalizam entre si em parte porque a variante é a mesma; isso não diz qual
   fenótipo vem primeiro.
3. ICVF e MD são medidas indiretas. ICVF estima fração de volume intracelular e cai tanto com
   perda axonal quanto com desorganização; não é medidor de mielina.
4. Os GWAS de imagem são de pessoas saudáveis do UK Biobank, não de pacientes, e todos vêm da
   mesma coorte, então os seis traços não são réplicas independentes.
5. Sobreposição de amostra entre os GWAS de imagem e o de sulfatídeo não foi verificada.
6. O painel de LD são 503 europeus do 1000 Genomas, não a amostra dos estudos; a análise
   condicional herda esse erro e testa um sinal secundário por vez.
7. O braço de UGT8 tem poder baixo: com n de cerca de 20.859 e efeito de z 2,4 no melhor traço,
   nada se decide.

## Para refazer

```
python3 -I scripts/imagem.py <scjd_janela.tsv> <sulfatideo_janela.tsv> <chr> <ini37> <fim37> \
        <deslocamento_b38_menos_b37> <GCST> img.tsv exp.tsv
python3 -I scripts/lider.py exp.tsv <scjd_janela.tsv> <rsid> exposicao lider.json img1.tsv ...
python3 -I ../sulfatideo_gal3st1/scripts/coloc_locus.py exp.tsv img1.tsv <nome> coloc.json
python3 -I scripts/extrai_bryois_via.py <pasta_do_zenodo> dados
python3 -I ../sulfatideo_gal3st1/scripts/condicional.py exp.tsv img1.tsv <janela.npz> <pos37> cond.json
```

Deslocamentos usados: chr4 -921.156, chr11 +232.528, chr20 +19.354, chr22 -395.987, cada um
conferido contra o mapa de posições do arquivo harmonizado da sCJD.

## Próximo teste de maior valor

Separar o que a imagem mede. Se o nível de sulfatídeo não explica a direção, o que explica? Duas
frentes dão para testar com dado público: (a) repetir H8a e H8b nos outros loci do GWAS do
sulfatídeo, um por um, para ver se a direção acompanha o risco ou a via, com instrumentos
suficientes para um teste formal e não só quatro loci; (b) olhar a composição por espécie, já que
em `../sulfatideo_gal3st1/` a única espécie que não acompanha o risco é d18:1/24:1 não hidroxilado,
e FADS é exatamente um locus de dessaturação de cadeia.
