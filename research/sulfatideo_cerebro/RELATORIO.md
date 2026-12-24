# O sinal de GAL3ST1 também é o sinal da microestrutura da substância branca

Rótulo: **extensão**, com uma parte de **reprodução** (ver `../../FINDINGS.md`). Pré-registro
congelado em `PRE_REGISTRO.md` (SHA-256 em `CONGELAMENTO.md`), publicado no commit 40d4f7c antes de
baixar qualquer GWAS de imagem. Mudanças posteriores em `EMENDAS.md`. Continua
`../sulfatideo_gal3st1/`. Em 24/12/2026 tudo foi refeito por outro código, a partir de recortes que agora estão
em `dados/`, e o `coloc.susie` foi acrescentado (emenda 5).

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
do EBI por índice tabix remoto, sem baixar os arquivos inteiros, e casados por rsID (ou pela posição convertida,
quando falta o rsID) com o recorte GRCh37 do GWAS da sCJD. As palindrômicas com frequência entre 0,42 e 0,58 saem.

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
| UGT8 | 0,005 a 0,077, com PP.H1 de 0,50 a 0,96 | 0,003 a 0,062, com PP.H0 de 0,41 a 0,83 |
| FADS1/2 | 0,60 (genu) e 0,64 (corpo), direção invertida; 0,02 a 0,26 nos outros | 0,001 a 0,054 |
| PRNP | 0,001 a 0,002, com PP.H0 ~0,90 | 0,006 a 0,008, com PP.H1 ~0,96 |

Em GAL3ST1, portanto, **o sinal de risco, o sinal do sulfatídeo circulante e o sinal da
microestrutura da substância branca são um sinal só**. Essa é a parte de reprodução: o padrão já
estava descrito neste repositório como observação a partir do Open Targets
(`../execucao_onda1_v2.1/RELATORIO.md`, §3); aqui ele é refeito com código próprio, com os
sumários completos e com os controles.

Em UGT8 a colocalização **não** sustenta sinal compartilhado: PP.H1 alto quer dizer sinal só na
exposição, com a imagem fraca demais para o teste decidir.

## Com mais de um sinal por janela (`coloc.susie`, emenda 5, posterior aos resultados acima)

- **GAL3ST1.** Nos seis traços a imagem tem um conjunto crível com as mesmas duas variantes do risco, rs2267158 e
  rs2267161. O PP.H4 desse par vai de 0,9989 a 0,9991 contra o risco e de 0,9984 a 0,9994 contra o sulfatídeo (0,984 ou
  mais em p12 = 1e-6). Dois traços de ICVF têm ainda um segundo conjunto, de pureza baixa (0,67 e 0,52), que não é
  compartilhado (PP.H4 de até 0,007 contra o risco). O segundo sinal do sulfatídeo também não aparece na imagem.
- **UGT8.** O sulfatídeo tem um conjunto crível de 9 variantes; a imagem não tem nenhum, em nenhum traço. Indeciso.
- **FADS1/2.** O sulfatídeo tem um conjunto; em cinco dos seis traços a imagem não tem nenhum, inclusive nos dois do
  corpo caloso em que o coloc ABF deu 0,60 e 0,64. No sexto (cápsula interna) ela tem, a 90 kb da líder do
  sulfatídeo, e é outro sinal: PP.H3 = 0,994, PP.H4 = 0,0001.

## O que não se sustentou

**O padrão de GAL3ST1 não se repete em FADS1/2.** Se o que importasse fosse o nível de sulfatídeo,
qualquer locus que o aumentasse deslocaria a substância branca na mesma direção. FADS1/2 aumenta o
sulfatídeo (z +6,5), não mexe no risco (z -0,57) e, na líder, vai no sentido contrário no ICVF (z +2,8 a +3,3). Mas
esse sentido contrário é fraco: não há sinal de imagem definido que seja compartilhado com o sulfatídeo ali (seção
anterior). A versão de 23/12 deste relatório dizia que o nível "não prevê a direção"; o que os dados mostram é menos
que isso: não há confirmação do padrão fora de GAL3ST1, e também não há prova de inversão. FADS altera a dessaturação de ácidos
graxos e com isso a composição de todas as classes de lipídio, então o efeito dele sobre o
sulfatídeo total não é a mesma intervenção que mexer no passo de sulfação; mas isso é
interpretação, não resultado. São quatro loci numa coorte só, e FADS1/2 é muito pleiotrópico, então
o contraste descreve os dados e não isola a via. Ele converge com o que a frente do GAL3ST1 achou
depois, na `main`: o segundo sinal de sulfatídeo do locus, a 236 kb, move o lipídio e não move o
risco (razão de Wald -0,04, ep 0,32, contra 0,83 na líder; ajustando um sinal pelo outro, -0,09 contra 0,81).

**UGT8 fica como sugestão, não como resultado.** Além do PP.H4 baixo, a análise condicional
aproximada na janela (`resultados/condicional_ugt8.json`) dá, na exposição, um |z| de 4,16 perto de b37
4:115,63 Mb depois de condicionar em rs1460784, o que sugere um segundo sinal fraco. Na imagem, em cinco dos seis
traços o pico da janela é b37 4:115.534.729, dentro de UGT8, e não a líder do sulfatídeo (r = 0,26 com ela): |z| de
3,55 a 3,76 no ICVF e 4,39 no MD do ProbtrackX fmi, e de 3,03 a 4,26 depois de condicionar na líder. É um indício de
sinal de imagem em UGT8 que não é o do sulfatídeo, mas fica abaixo do limiar genômico e o `coloc.susie` não forma
conjunto crível com ele. A versão de 23/12 só olhava um traço e falava em "mais de um sinal em cada traço", o que é
mais do que isso permite.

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

Com o que está versionado, na raiz do repositório e sem baixar nada (segundos, e cerca de meio minuto por locus no R):

```
.venv/bin/python -I research/sulfatideo_cerebro/scripts/reanalise_imagem.py
Rscript research/sulfatideo_cerebro/scripts/coloc_susie_imagem.R gal3st1   # e ugt8, fads
```

Da fonte, `scripts/prepara_pares_imagem.py` e `scripts/ld_imagem.py` refazem os recortes e a LD. O caminho original, de
21 a 23/12, que gerou os arquivos `coloc_*.json` e `lider_*.json`:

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

Descobrir se o padrão de GAL3ST1 existe em algum outro locus do sulfatídeo. Duas
frentes dão para testar com dado público: (a) repetir H8a e H8b nos outros loci do GWAS do
sulfatídeo, um por um, para ver se a direção acompanha o risco ou a via, com instrumentos
suficientes para um teste formal e não só quatro loci; (b) olhar a composição por espécie, já que
em `../sulfatideo_gal3st1/` a única espécie que não acompanha o risco é d18:1/24:1 não hidroxilado,
e FADS é exatamente um locus de dessaturação de cadeia.
