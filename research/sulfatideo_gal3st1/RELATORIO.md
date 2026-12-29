# O sinal de risco da sCJD em GAL3ST1 é o mesmo sinal que move o sulfatídeo circulante

Rótulo: **extensão** (ver `../../FINDINGS.md`). Pré-registro congelado em `PRE_REGISTRO.md`
(SHA-256 em `CONGELAMENTO.md`), publicado no commit a54175e antes de qualquer colocalização ou
randomização mendeliana ser calculada. Mudanças posteriores estão em `EMENDAS.md`.

## O que foi testado

O GWAS da sCJD aponta GAL3ST1, que codifica a cerebrosídeo sulfotransferase, a única enzima que
sulfata esfingolipídios para fazer sulfatídeo. Essa atribuição vinha da proximidade do gene e da
plausibilidade biológica. **A ligação com o sulfatídeo já é conhecida.** [Küçükali e col. 2025](https://doi.org/10.1093/brain/awaf032)
relatam que o alelo de risco rs2267161-C (p.Met29Val) aumenta o sulfatídeo do sangue, com p de 2,5×10⁻¹⁵
a 2,7×10⁻³⁷, os mesmos números de Cadby usados aqui, e propõem que a variante de proteína aumenta a
produção de sulfatídeo.

O que não achamos publicado é o teste formal de que os dois sinais são o mesmo (colocalização) nem o
sulfatídeo medido como exposição numa randomização mendeliana. A busca no PubMed e no OpenAlex, em 21 e
23/12/2026, devolve trabalhos que ligam GAL3ST1 e a sCJD (PMIDs 32565065, 32949544, 39865733 e uma
revisão de 2025, doi 10.1007/978-3-031-97055-9_10) e nenhum que faça esses dois testes.

Traços usados, todos do GWAS Catalog (hashes das entradas em `sha256_entradas.txt`):

- risco de sCJD: GCST90001389, Jones e col. 2020, Lancet Neurol, 4.110 casos e 13.569 controles
  de ascendência europeia, GRCh37
- sulfatídeo circulante e espécies: GCST90025134, 35, 36, 37, 38, 39 e GCST90025214, Cadby e col.
  2022, Nat Commun, 6.057 pessoas de ascendência europeia (Busselton, ADNI e AIBL), GRCh37,
  resíduos transformados por normal inversa baseada em postos, logo os betas são por desvio-padrão
- controles negativos de lipídio: mono, di e trihexosilceramida, GCST90025203, 193 e 217, mesmo
  estudo
- sulfatídeo cerebral d18:1/24:1: GCST90318542, Wang e col. 2024, Nat Genet, 1.016 pessoas
  (Knight ADRC, ROSMAP e MAYO), GRCh38

Janela do locus: b37 chr22:30.700.000–31.200.000. Colocalização por ABF de Wakefield com
W = 0,2², p1 = p2 = 1e-4 e p12 = 1e-5, mais a sensibilidade em p12 = 1e-6. Alelos orientados pelo
alelo de efeito da sCJD, com troca de fita tratada. Conversão b38 para b37 conferida variante a
variante por rsID.

## O que se sustentou

**O sinal é o mesmo (H1).** O risco de sCJD e o sulfatídeo circulante total colocalizam com
PP.H4 = 0,999 (0,990 em p12 = 1e-6), com 1.529 variantes pareadas e a mesma variante líder,
rs2267158 (b37 22:30.950.360), nos dois traços (z do risco -6,19, z do traço -10,5).

- **Arredondamento.** Cadby publica beta e erro-padrão com um a dois algarismos. Com o z recuperado do p e o
  erro-padrão calculado da frequência no 1000 Genomas (1.517 pares), o PP.H4 fica em 0,9992 (0,9918 em p12 = 1e-6).
- **Mais de um sinal (`coloc.susie`, pré-registrado).** A sCJD tem um conjunto credível, só com rs2267158 e
  rs2267161. O sulfatídeo total tem dois. O primeiro são as mesmas duas variantes, com PP.H4 = 0,9991 contra o risco
  (0,9915 em p12 = 1e-6). O segundo fica a 236 kb e não é compartilhado: PP.H3 = 0,93 e PP.H4 = 0,0015.

**A direção é a prevista (H2).** O alelo que aumenta o risco é o que aumenta o sulfatídeo. Isso
era a parte declarada como pós-hoc no pré-registro, porque eu já tinha visto os p marginais dos
dois traços na região antes de congelar; o que não tinha visto era nenhuma colocalização.

**Vale para quase todas as espécies (H3).** Cinco das seis espécies de sulfatídeo colocalizam
com PP.H4 entre 0,9986 e 0,999 e direção concordante: d18:1/16:0, d18:1/16:0(OH), d18:1/24:0,
d18:1/24:0(OH) e d18:1/24:1(OH). Nas duas em que a líder do traço é rs2267161 em vez de
rs2267158, as duas variantes estão no mesmo sinal (r = 0,958 no painel europeu do 1000 Genomas).
As cinco também passam no `coloc.susie`, com PP.H4 de 0,9989 a 0,9992; a sexta não tem conjunto credível. A exceção é d18:1/24:1 não hidroxilado, com PP.H4 = 0,027 e
z de apenas -1,6 na líder, ou seja, o locus quase não mexe nessa espécie. Isso contraria a
expectativa simples de que a hidroxilação separaria as espécies, já que d18:1/24:0 não
hidroxilado colocaliza e d18:1/24:1 não hidroxilado não.

**É específico do sulfatídeo (H5, parte dos lipídios).** As três hexosilceramidas não
colocalizam: PP.H4 de 0,0092 a 0,0095, com z na líder de -0,28, -0,08 e -0,00. A
monohexosilceramida inclui a galactosilceramida, que é o substrato que GAL3ST1 sulfata, e o
locus não mexe nela de forma detectável: o efeito aparece no produto sulfatado, não no substrato.

**É específico do locus (H5, parte dos loci).** O sulfatídeo circulante não colocaliza com os
outros dois sinais de risco da sCJD: PP.H4 = 0,017 em PRNP (b37 chr20:4,4–4,95 Mb, 1.580 pares)
e 0,021 em STX6 (b37 chr1:180,7–181,2 Mb, 984 pares).

**Nenhum gene vizinho explica melhor pela expressão (refutação 2 e H7).** No depósito de Küçükali 2025
([doi:10.5281/zenodo.12507355](https://doi.org/10.5281/zenodo.12507355), CC BY 4.0), o risco de sCJD não colocaliza com a
expressão de GAL3ST1 em nenhum dos 13 conjuntos (maior PP.H4 = 0,086, em oligodendrócitos). Dos 15 genes
codificantes com nome a até 250 kb da líder (Ensembl, GRCh37), 14 foram testados e nenhum chega a 0,8. Os maiores são MTFP1 na micróglia (0,69) e RNF215
no córtex frontal (0,53); INPP5J, a mais de 500 kb, chega a 0,72 num conjunto. Isso combina com um efeito
pela proteína, e não pela quantidade de RNA: rs2267161 troca o aminoácido 29 (Met/Val). O depósito não tem
proteína de GAL3ST1, então essa camada continua sem teste (`dados/vizinhos_kucukali.tsv`).

**Há um sinal só no risco.** Condicionando na líder (`scripts/condicional.py`), o maior |z|
restante é 3,02 no risco, entre 1.516 variantes, ou seja, nada. No sulfatídeo sobra um sinal
fraco e independente da líder (r = -0,02) a 236 kb, em rs1040422, que não tem efeito nenhum no
risco (p = 0,89). O pressuposto de uma única variante causal do coloc ABF se sustenta no risco,
que é onde ele importa aqui. O `coloc.susie` chega à mesma conclusão.

**O segundo sinal não acompanha o risco (exploratório, visto depois).** Se o nível de sulfatídeo no sangue
bastasse para mudar o risco, rs1040422 também deveria mexer nele, na mesma proporção. A razão de Wald é
0,83 (ep 0,14) na líder e -0,04 (ep 0,32) no segundo sinal; a diferença dá z = 2,51, p = 0,012. Ajustando cada sinal pelo
outro, como fez a conferência cega, dá 0,81 (ep 0,15) contra -0,09 (ep 0,30), p = 0,008 (emenda 4). O segundo sinal é
fraco (p = 2,9×10⁻⁶ no sulfatídeo, abaixo do limiar genômico) e fica num íntron de OSBP2, então pode ter outro
mecanismo. Mesmo assim, aponta para a enzima, e não para o nível no sangue, como o que acompanha o risco.

**O gene mais próximo é GAL3ST1.** Pelo Open Targets, rs2267158 fica a
262 pb de GAL3ST1; o segundo gene codificante mais próximo é SEC14L6, a 7,6 kb, depois PES1 a
22,3 kb, SEC14L4 a 48,7 kb e TCN2 a 52,8 kb. Proximidade não é atribuição de gene. O argumento mais forte
é a outra variante do conjunto credível, rs2267161, que é missense em GAL3ST1. A líder rs2267158 fica logo
depois do fim do gene (3′; o gene está na fita negativa), e não no promotor.

**A randomização mendeliana fora de GAL3ST1 aponta na mesma direção, mas é frágil (H6; exploratória).** Instrumentos: as 712 variantes com
p < 5e-8 no sulfatídeo circulante total, 639 casadas no GWAS da sCJD por posição b37, podadas por
LD (r² < 0,01 em 1 Mb) no painel europeu do 1000 Genomas, excluída a região chr22:30,4–31,5 Mb.
Restam 8 instrumentos. O pré-registro pedia r² < 0,001, que deixa 7 (sai uma das duas variantes de APOE) e dá
quase o mesmo: IVW 0,240 (ep 0,077), p = 0,0020 (emenda 3).

**O que derruba o resultado.** Sem o chr4 (UGT8), p = 0,070. Sem o chr4 e sem o chr17, p = 0,37 (0,34 com a poda
pré-registrada). O instrumento do chr17 é palindrômico (C/G) e Cadby não publica a frequência, então a
orientação dele não pode ser conferida pela frequência. Pela LD pode, como mostrou a conferência cega: as 81 vizinhas não
palindrômicas com r² ≥ 0,95 têm razão de Wald do mesmo sinal e do mesmo tamanho (0,62 a 0,71, contra 0,66 nele), e as
552 variantes não palindrômicas estão todas na mesma fita nos dois arquivos. A LD sustenta a orientação
dele em relação às vizinhas; uma inversão do arquivo inteiro não apareceria nesta conta. O que mantém esta parte como
exploratória é depender de dois instrumentos.

- IVW: 0,2219 (ep 0,0745), z = 2,98, p = 0,0029, OR 1,25 por desvio-padrão de sulfatídeo
- mediana ponderada: 0,269
- MR-Egger: inclinação 0,171 (ep 0,253), intercepto 0,0097 (ep 0,0446), z = 0,22, ou seja, sem
  sinal de pleiotropia direcional
- Q de Cochran: 9,53 com 7 graus de liberdade, p = 0,22, I² = 27%
- cis em GAL3ST1, razão de Wald com rs2267158 (F = 110): 0,804 (ep 0,130)

Por locus, as razões de Wald são: chr4 rs1460784 +0,392 (ep 0,143, p = 0,006), chr17 rs8076462
+0,658 (ep 0,243, p = 0,007), chr19 rs11193091 +0,297 (ep 0,218), chr12 +0,254 (ep 0,223),
chr1 rs11591147 (PCSK9 R46L) +0,048 (ep 0,236), chr11 rs174577 (FADS1/2) -0,119 (ep 0,209) e
as duas de APOE, rs429358 e rs7412, +0,004 e -0,000 (ep 0,23 e 0,27).

Dois pontos nessa lista pesam. O instrumento de chr4, rs1460784, fica a 56,9 kb a montante de
UGT8, a enzima que faz a galactosilceramida que GAL3ST1 sulfata, ou seja, o passo anterior da
mesma via; o alelo que baixa o sulfatídeo baixa o risco. E as duas variantes de APOE, que mexem
bastante no sulfatídeo circulante, não mexem nada no risco, o que é um argumento contra
confundimento por lipoproteína. Mas esse mesmo dado também pesa contra a ideia de que qualquer mudança no
sulfatídeo do sangue mude o risco. O próprio Cadby e col. marcam APOE e FADS como regiões onde as
estimativas ajustadas podem estar enviesadas.

## O que não se sustentou, e o que isso pode e não pode significar

**O sulfatídeo cerebral não acompanha (H4).** O único GWAS público de sulfatídeo no cérebro
(d18:1/24:1, n = 1.016) não tem sinal no locus: PP.H1 = 0,89, PP.H4 = 0,025 (até 24/12 este relatório dizia 0,96 e
0,0061, com o beta na escala errada; emenda 4). Em rs2267161 o z do
traço é -0,87 no alelo que baixa o risco: a direção é a do sangue, mas sem significância. Isso **não** quer dizer que o mecanismo seja periférico. Primeiro, a espécie
medida no cérebro é justamente a única que não colocaliza no sangue, onde o efeito nela é de só 0,03
desvio-padrão. Segundo, o poder depende do tamanho do efeito: com 1.016 pessoas, um efeito de 0,20
desvio-padrão, como o do sulfatídeo total no sangue, daria |z| perto de 4,3 e teria aparecido; um de 0,03 daria
0,7. Os erros-padrão desse arquivo são pequenos demais para esse tamanho de amostra: o traço não está em unidades de
desvio-padrão (um desvio-padrão vale cerca de 0,22 na escala do arquivo). Por isso o coloc usa o beta refeito a partir do
z, da frequência e de n. A leitura honesta é que o teste no
cérebro ficou indeciso, não negativo.

**H7 ficou pela metade.** A camada da expressão foi respondida com o depósito de Küçükali 2025 (acima): não
acompanha o sinal. A camada da proteína no cérebro não tem dado público que cubra GAL3ST1. No soro
tem: o GWAS da proteína GAL3ST1 do Gudjonsson 2022 (GWAS Catalog GCST90090264, 5.353 islandeses,
GRCh37, por aptâmero) é público e não foi testado aqui. Conferido em 29/12/2026 no arquivo de
metadados do próprio catálogo. O teste precisa de pré-registro próprio, porque a líder é uma
variante que troca aminoácido e, nessa plataforma, um sinal cis assim pode ser do aptâmero e não do
nível da proteína.

## Limitações

1. Colocalização não é mediação. O que está mostrado é que um sinal genético só explica os dois
   traços, não que o sulfatídeo circulante esteja no caminho causal entre a variante e a doença.
   A variante pode agir pela atividade da enzima no cérebro e o sulfatídeo do sangue ser só um
   marcador da mesma atividade. O instrumento cis mede a enzima, não o lipídio. O segundo sinal do
   sulfatídeo, que não mexe no risco, reforça essa leitura.
2. A exposição é medida no sangue e a doença é no cérebro. Ver H4 acima.
3. O cis em GAL3ST1 sofre maldição do vencedor: a variante foi descoberta no mesmo GWAS da sCJD
   que serve de desfecho, então 0,804 é uma superestimativa. A estimativa de fora do locus,
   0,222, não tem esse problema.
4. A randomização mendeliana genômica se apoia no locus de UGT8: tirando chr4, o IVW cai para
   0,158 (ep 0,087, p = 0,070). Todas as oito estimativas de deixa-um-de-fora ficam positivas,
   entre 0,158 e 0,272, mas o resultado não é robusto à saída desse instrumento, e sem o chr4 e o chr17
   sobra 0,084 (ep 0,094).
5. Sobreposição de amostras não foi verificada. Cadby e col. usam Busselton, ADNI e AIBL; os
   controles da sCJD vêm de sete países, inclusive dos Estados Unidos, de onde vem o ADNI. Uma
   sobreposição pequena é possível e não dá para medir pelos sumários.
6. O painel de LD são 503 europeus do 1000 Genomas, não a amostra dos estudos, o que erra mais
   em variantes raras. A poda e a análise condicional herdam esse erro.
7. Os priores do coloc são os padrões do campo; a sensibilidade em p12 = 1e-6 está em cada saída.
8. Nada aqui diz respeito a tratamento ou a prognóstico de pessoa alguma.

## Para refazer

Com o que está versionado, em segundos e sem baixar nada (na raiz do repositório):

```
.venv/bin/python -I research/sulfatideo_gal3st1/scripts/reanalise.py
Rscript research/sulfatideo_gal3st1/scripts/coloc_susie.R
```

O primeiro refaz as colocalizações no sangue e no cérebro, as sensibilidades e a MR (`resultados/reanalise.json`); o segundo, o
`coloc.susie` (`resultados/coloc_susie.tsv`). `tests/test_sulfatideo.py` confere os dois contra este texto. As janelas de
Cadby 2022 e de Wang 2024 são CC0. Para partir dos arquivos completos:

```
python3 -I scripts/prepara_pares.py <GCST90001389_buildGRCh37.tsv.gz> <pasta com os GCST*_buildGRCh37.tsv.gz de Cadby> dados <GCST90318542.h.tsv.gz>
python3 -I scripts/vizinhos_deposito.py <pasta com os zips do Zenodo>
python3 -I scripts/scjd_regiao.py <GCST90001389_buildGRCh37.tsv.gz> <sCJD.h.tsv.gz> 22 30700000 31200000 scjd_gal3st1.tsv
python3 -I scripts/extrai_regiao.py <GCST900252xx_buildGRCh37.tsv.gz> 22 30700000 31200000 traco.tsv
python3 -I scripts/coloc_locus.py scjd_gal3st1.tsv traco.tsv <nome> coloc.json
python3 -I scripts/ref_janela.py <ALL.chr22...vcf.gz> <painel> 22 30700000 31200000 janela.npz
python3 -I scripts/condicional.py scjd_gal3st1.tsv traco.tsv janela.npz 30950360 condicional.json
python3 -I scripts/mr.py dados/mr_pares.tsv <dir_ref> mr.json --excluir 22:30400000-31500000
```

As saídas estão em `resultados/` e os pares da randomização mendeliana em `dados/`.

## Próximo teste de maior valor

Olhar a via no cérebro com poder maior: refazer H4 com GWAS de sulfatídeo cerebral de outras
espécies quando houver, e medir a atividade da enzima com Met29 e Val29. O resultado de UGT8 vale um teste próprio, porque
é um segundo gene da mesma via com direção concordante e ainda não é um locus de risco conhecido
da sCJD.
