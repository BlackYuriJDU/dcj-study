# Pré-registro: a via do sulfatídeo e a substância branca no cérebro vivo

Escrito em 23/12/2026, **antes** de baixar qualquer GWAS de imagem e antes de qualquer cálculo
nesta frente. Continua `../sulfatideo_gal3st1/` (commit 5e832f4), onde ficou mostrado que o sinal
de risco da sCJD em GAL3ST1 e o sinal do sulfatídeo circulante são o mesmo sinal, e que fora
daquele locus a randomização mendeliana concorda, puxada pelo locus de UGT8.

## 1. Por que este teste

O elo que falta é o cérebro. O único GWAS público de sulfatídeo cerebral tem 1.016 pessoas e mede
justamente a espécie que não acompanha no sangue, então ficou indeciso. Os GWAS de imagem do UK
Biobank medem microestrutura da substância branca em cerca de 20.900 pessoas, vinte vezes mais, e
dão um desfecho de cérebro vivo em vez de um lipídio medido num tecido post mortem.

A pergunta é se a **via** do sulfatídeo, e não só o gene GAL3ST1, toca a substância branca: se o
locus de UGT8, a enzima do passo anterior da via, desloca a microestrutura na mesma direção que o
locus de GAL3ST1, isso é difícil de explicar por coincidência de um locus só.

## 2. O que eu já vi, antes de escrever isto

Declaro para que ninguém leia como confirmatório o que já era conhecido:

- **Küçükali e col. 2025** (*Brain*, doi:10.1093/brain/awaf032), lido hoje: a variante índice de
  GAL3ST1, rs2267161, é uma troca de aminoácido (p.Val29Met, CADD 18,13, MAF 31,1% em europeus
  não finlandeses); os autores dizem que por isso **não** se espera que GAL3ST1 apareça em TWAS ou
  PWAS, e não apareceu. Eles também já citam que essa variante tem associação forte com
  sulfatídeos do sangue (cinco classes e o total, P de 2,5e-15 a 2,7e-37), com o alelo de risco
  aumentando os níveis. Ou seja, a **associação** entre a variante e o sulfatídeo do sangue já
  era publicada; o que `../sulfatideo_gal3st1/` acrescentou foi a colocalização formal, as
  espécies, os controles negativos e a randomização mendeliana. O artigo não cita UGT8 nenhuma vez.
- **Este repositório**, em `../execucao_onda1_v2.1/RELATORIO.md` e `../taxa_base_imagem/`: o
  conjunto crível de GAL3ST1 da sCJD colocaliza, no Open Targets 26.12, com 154 GWAS de imagem
  cerebral, e o padrão já estava descrito como observação: o alelo de risco se associa a **menor
  ICVF e FA e maiores difusividades**, e a maior sulfatídeo plasmático (18 de 18 colocalizações
  com Cadby, todas no mesmo sentido). Vi hoje a tabela `ot_coloc_scjd.tsv` inteira, inclusive os
  valores de h4, CLPP e sinal de cada traço de imagem em GAL3ST1.
- **Não vi nada** de imagem no locus de UGT8, em nenhuma fonte, nem de FADS, nem de PRNP além do
  que está nos relatórios acima (PRNP não colocaliza com imagem).

Portanto: o braço de GAL3ST1 deste teste é **reprodução** do que já foi observado, com meu próprio
código; o braço de UGT8 é o **teste** de verdade.

## 3. Painel de traços, fixado agora

Escolhido por uma regra que não olha para UGT8: os traços de imagem com maior CLPP na
colocalização com o conjunto crível de GAL3ST1 na tabela já vista, quatro de ICVF e dois de MD,
todos de Smith SM e col. 2021 no GWAS Catalog, com sumários completos.

| # | Acesso | Traço | Família | Sinal já visto em GAL3ST1 |
|---|---|---|---|---|
| 1 | GCST90004385 | IDP dMRI ProbtrackX ICVF fma | ICVF | risco → menor |
| 2 | GCST90004329 | IDP dMRI TBSS ICVF Genu of corpus callosum | ICVF | risco → menor |
| 3 | GCST90004330 | IDP dMRI TBSS ICVF Body of corpus callosum | ICVF | risco → menor |
| 4 | GCST90004345 | IDP dMRI TBSS ICVF Posterior limb of internal capsule R | ICVF | risco → menor |
| 5 | GCST90004063 | IDP dMRI TBSS MD Cingulum hippocampus R | MD | risco → maior |
| 6 | GCST90004230 | IDP dMRI ProbtrackX MD fmi | MD | risco → maior |

Cerca de 20.859 a 20.860 pessoas de ascendência britânica em cada um. Os seis vêm das mesmas
pessoas e medem tratos que se sobrepõem, então **não são seis testes independentes**: contam como
dois desfechos, ICVF e MD, e nenhum p corrigido por multiplicidade será calculado em cima de
concordância de sinal entre traços correlacionados.

## 4. Loci e janelas (GRCh37)

| Locus | Janela | Papel |
|---|---|---|
| GAL3ST1 | chr22:30.700.000–31.200.000 | controle positivo, reprodução |
| UGT8 | chr4:115.200.000–115.750.000 | **o teste** |
| FADS1/2 | chr11:61.350.000–61.850.000 | controle de especificidade: locus de lipídio que move o sulfatídeo e não moveu o risco (Wald -0,119, ep 0,209) |
| PRNP | chr20:4.400.000–4.950.000 | controle negativo: maior locus de risco, sem relação com a via |

## 5. Orientação dos alelos

Em cada locus, o **alelo que aumenta o sulfatídeo** é definido pelo GWAS do sulfatídeo total
circulante (GCST90025214, Cadby e col. 2022), na variante líder daquele locus naquele GWAS:
rs2267161 em GAL3ST1, rs1460784 em UGT8, rs174577 em FADS. Em PRNP, onde o sulfatídeo não tem
sinal, a orientação é pelo alelo de risco da sCJD. Todo efeito de imagem é relatado nesse alelo,
com troca de fita tratada e variantes palindrômicas com MAF entre 0,42 e 0,58 descartadas.

## 6. Hipóteses

**H8a (primária).** Na variante líder do sulfatídeo de cada locus, orientado ao alelo que aumenta
o sulfatídeo, o efeito de imagem tem o sinal previsto: **negativo nos quatro traços de ICVF e
positivo nos dois de MD**. Previsão declarada antes de olhar: em UGT8 o padrão é o mesmo de
GAL3ST1. Relato o beta, o erro-padrão e o z de cada traço.

**H8b (secundária).** Colocalização (coloc ABF, W = 0,2², p1 = p2 = 1e-4, p12 = 1e-5, com
sensibilidade em p12 = 1e-6) entre cada traço do painel e o GWAS do sulfatídeo total em cada
janela. Chamo de colocalizado PP.H4 ≥ 0,8. Relato sempre PP.H0 a PP.H4 e o z do traço de imagem
na líder, para que um PP.H4 baixo possa ser lido como indeciso em vez de negativo.

**H8c (terciária).** A mesma colocalização contra o GWAS de risco da sCJD, em vez do sulfatídeo.
Em UGT8 isso tem pouco poder, porque ali a sCJD tem p = 0,006; serve para descrever, não para
decidir.

**H9 (pré-registrada antes, em `../sulfatideo_gal3st1/PRE_REGISTRO.md`).** Expressão de GAL3ST1 e
UGT8 por tipo de célula no cérebro (Bryois e col. 2022, 8 tipos), e se algum eQTL colocaliza com
o sinal de risco. Previsão a partir de Küçükali: **nulo para GAL3ST1**, porque o mecanismo é de
troca de aminoácido e não de expressão; para UGT8 não há previsão publicada.

## 7. O que refutaria

- **H8a refutada** se em UGT8 o sinal de ICVF for positivo, ou o de MD negativo, com |z| ≥ 2.
- **Especificidade perdida** se FADS mostrar o mesmo padrão com força parecida: aí "locus de
  lipídio toca substância branca" é genérico e o resultado de UGT8 vale pouco.
- **Confundimento por outro gene** se a colocalização em UGT8 apontar um líder distante do gene,
  ou se houver outro gene candidato mais próximo. Vou listar os genes da janela pelo Open Targets,
  como fiz em GAL3ST1.
- **Mais de um sinal causal** na janela de UGT8: repito a análise condicional aproximada de
  `../sulfatideo_gal3st1/scripts/condicional.py`, com o painel europeu do 1000 Genomas.
- **Nada disso prova mediação.** Mesmo com tudo saindo como previsto, o que fica mostrado é que
  dois genes da mesma via deslocam a microestrutura da substância branca no mesmo sentido, não que
  a microestrutura esteja no caminho causal entre a variante e a doença.

## 8. Limites conhecidos desde já

- Os GWAS de imagem são de pessoas saudáveis do UK Biobank, com idade média alta, não de pacientes.
- ICVF e MD são medidas indiretas: ICVF estima a fração de volume intracelular e cai com perda
  axonal e com desorganização; não é um medidor de mielina.
- O painel de LD são 503 europeus do 1000 Genomas, não a amostra dos estudos.
- Sobreposição de amostra entre os GWAS de imagem e o de sulfatídeo não foi verificada; ambos são
  de europeus, de coortes diferentes (UK Biobank contra Busselton, ADNI e AIBL).
- Qualquer mudança depois deste ponto entra em `EMENDAS.md`, com a data e com o que eu já tinha
  visto quando a fiz.
