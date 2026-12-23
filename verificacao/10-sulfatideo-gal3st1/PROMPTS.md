# Conferência cega no Claude Science: risco de sCJD e sulfatídeo do sangue no GAL3ST1

Anexe `dados/` e este `PROMPTS.md` (as descrições dos arquivos abaixo fazem parte da tarefa) e cole os prompts, em ordem. Este pacote não traz gabarito; ele fica guardado à parte e só é aberto depois.

## Arquivos

Todos em GRCh37. O GWAS de sCJD é o GCST90001389 (4.110 casos e 13.569 controles; n = 17.679). Os lipídios são de Cadby et al. 2022 (6.057 pessoas; traço transformado por normal inversa).

- `pares_gal3st1.tsv.gz`: chr22:30,70–31,20 Mb. Colunas: `rsid`, `pos37`, `ea` (alelo de efeito, o mesmo para todos os traços), `oa`, `beta_scjd`, `se_scjd`, `p_scjd` e, para cada lipídio, `beta_`, `se_` e `p_`. Lipídios: `total` (sulfatídeo total), `sm16_0`, `sm16_0_oh`, `sm24_0`, `sm24_0_oh`, `sm24_1`, `sm24_1_oh` (espécies de sulfatídeo; `oh` = hidroxilada), `monohex`, `dihex`, `trihex` (hexosilceramidas). Os betas e erros-padrão dos lipídios vêm arredondados na fonte.
- `pares_prnp.tsv.gz` (chr20:4,40–4,95 Mb) e `pares_stx6.tsv.gz` (chr1:180,70–181,20 Mb): as mesmas colunas, só com `total`.
- `pares_cerebro.tsv.gz`: chr22, sCJD e uma espécie de sulfatídeo medida no cérebro (d18:1/24:1; Wang et al. 2024, n = 1.016). A escala do beta do cérebro não é conhecida; use o z.
- `ld_1000g_eur_gal3st1.tsv.gz`: dosagens 0/1/2 do alelo ALT em 503 europeus do 1000 Genomes fase 3, uma variante por linha.
- `mr_pares.tsv`: variantes com p < 5e-8 no sulfatídeo total (`_exp`) casadas com a sCJD (`_out`), genoma inteiro. Os alelos podem estar invertidos entre os dois.
- `ld_1000g_eur_mr.tsv.gz`: dosagens para `mr_pares.tsv` (cromossomos 4, 11, 12, 17 e 19; as do 22 não são usadas e o cromossomo 1 tem uma variante só). O alelo contado não é informado; use só r².

## Prompt 1

```
Você é um geneticista estatístico cético. Trabalhe só com os arquivos anexados e mostre o código.

Contexto: o GAL3ST1 (chr22) é um locus de risco de doença de Creutzfeldt-Jakob esporádica e codifica a enzima que faz sulfatídeo. Queremos saber se o sinal de risco e o sinal do sulfatídeo do sangue são o mesmo.

1. Rode coloc.abf (p1 = p2 = 1e-4; p12 = 1e-5 e também 1e-6) entre a sCJD e cada lipídio de pares_gal3st1, e entre a sCJD e o sulfatídeo total em PRNP e STX6. Para o caso-controle use desvio-padrão a priori 0,2 no log-odds; para o lipídio, 0,2. Dê PP.H1, PP.H3 e PP.H4.
2. Os betas e erros-padrão dos lipídios são arredondados. Isso muda a conclusão? Refaça com o z recuperado do p.
3. Rode SuSiE-RSS em cada traço do GAL3ST1 (L = 10, cobertura 0,95, pureza 0,5) com o LD do painel, e coloc.susie (p12 = 1e-5 e 1e-6). Quantos conjuntos credíveis em cada traço, com quais variantes? Dê PP.H3 e PP.H4 de cada par.
4. O alelo que aumenta o risco aumenta ou diminui o sulfatídeo?
5. Se algum lipídio tiver mais de um sinal independente, calcule a razão de Wald (efeito na sCJD / efeito no lipídio, em DP) em cada um e teste se são iguais. O que isso diz?
6. Repita o coloc.abf com pares_cerebro e dê o z do cérebro em 22:30953295. O que um resultado nulo permite concluir com esse n?
7. Interprete: o que se pode e o que não se pode afirmar?

Aponte qualquer problema nos dados ou no método.
```

## Prompt 2

```
Agora a randomização mendeliana, só com mr_pares.tsv e ld_1000g_eur_mr.tsv.gz.

1. Exclua chr22:30,4–31,5 Mb. Oriente os alelos. Pode por LD dentro de cada cromossomo (r² < 0,001 em janela de 1 Mb, mantendo a de menor p na exposição). Quantos instrumentos sobram e quais? Repita com r² < 0,01.
2. IVW de efeito fixo, Q de Cochran e MR-Egger, nas duas podas.
3. Retire um cromossomo por vez e depois todos os pares de cromossomos. O resultado depende de algum?
4. Algum instrumento é palindrômico? Dá para conferir a orientação dele com estes dados?
5. Interprete com ceticismo.
```
