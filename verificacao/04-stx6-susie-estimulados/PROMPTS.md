# Conferência cega no Claude Science: STX6 com vários sinais (SuSiE + coloc.susie) em mieloides estimulados

Anexe `dados/` e cole o prompt. Abra o `GABARITO.md` só depois.

## Arquivos
- `gwas_stx6.tsv`: GWAS de sCJD GCST90001389 (GRCh37; 4.110 casos e 13.569 controles; n = 17.679), chr1:180,90–181,10 Mb. Use `beta` e `standard_error`.
- `eqtl_QTD*_stx6.tsv`: eQTL de STX6, eQTL Catalogue r8, **GRCh38**, sem cabeçalho (pos_b38, ref, alt, rsid, p, beta, se, maf; efeito = ALT). Conjuntos e n: QTD000075 CommonMind DLPFC (586), QTD000434 ROSMAP DLPFC (560), QTD000051 BrainSeq DLPFC (479), QTD000081 Fairfax monócito em repouso (420), QTD000083 Fairfax LPS 2 h (256), QTD000082 Fairfax IFNγ 24 h (370), QTD000379 Nedelec macrófago com Listeria (163), QTD000389 Nedelec com Salmonella (167).
- `ld_1000g_eur_stx6.tsv.gz`: dosagens 0/1/2 do alelo ALT em 503 europeus do 1000 Genomes fase 3 (GRCh37), uma variante por linha (coluna `dosagens`, um caractere por pessoa).

## Prompt

```
Você é um geneticista estatístico cético. Trabalhe só com os arquivos anexados e mostre o código. Use susieR e coloc (R) se possível.

Contexto: um coloc ABF (uma variante causal por traço) indicou que o sinal do GWAS de doença de Creutzfeldt-Jakob esporádica em STX6 colocaliza com o eQTL de STX6 no cérebro e em monócitos e macrófagos estimulados, mas não em repouso. A pergunta é se isso se mantém quando se admitem vários sinais por traço.

1. Converta o eQTL de GRCh38 para GRCh37 e harmonize com o GWAS pelos dois alelos. Fique só com as variantes que têm genótipo no painel. Monte o LD do painel.
2. Para cada traço (o GWAS e cada eQTL), rode SuSiE-RSS (L = 10, coverage 0,95, min_abs_corr 0,5), usando o n de cada estudo. Reporte os conjuntos credíveis (variante de maior PIP, tamanho) e se eles contêm o líder do GWAS (GRCh37 180961245). Meça a discordância entre z e LD (o λ de estimate_s_rss, ou kriging_rss).
3. Rode o coloc.susie entre o GWAS e cada eQTL (p1 = p2 = 1e-4, p12 = 5e-6), e também o coloc.abf nas mesmas variantes.
4. Interprete em que contextos a colocalização se mantém, onde o eQTL principal é outra variante e onde não há poder. Diga se a afirmação "replica em dois estudos independentes (Fairfax e Nedelec)" sobrevive.

Aponte qualquer problema nos dados ou no método.
```
