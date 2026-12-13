# Conferência cega no Claude Science: STX6 em células mieloides × cérebro (E4b)

Anexe a pasta `dados/` e cole o prompt abaixo. Abra o `GABARITO.md` só depois da resposta.

## Arquivos
- `gwas_stx6.tsv`: GWAS de sCJD GCST90001389 (GRCh37; 4.110 casos e 13.569 controles), chr1:180,90–181,10 Mb. Use `beta` e `standard_error`.
- `eqtl_QTD*_stx6.tsv`: eQTL de STX6 (ENSG00000135823), eQTL Catalogue r8, **GRCh38**, sem cabeçalho. Colunas: pos_b38, ref, alt, rsid, p, beta, se, maf. O efeito é do alelo ALT. Conjuntos:
  - Cérebro: QTD000075 CommonMind DLPFC (n 586), QTD000434 ROSMAP DLPFC (560), QTD000051 BrainSeq DLPFC (479), QTD000176 GTEx DLPFC (268), QTD000166 GTEx cerebelo (263).
  - Mieloides em repouso: QTD000021 BLUEPRINT monócito (191), QTD000409 Quach monócito (200), QTD000609 OneK1K CD14 (560), QTD000610 OneK1K CD16 (373), QTD000603 Perez monócito clássico (165), QTD000001 Alasoo macrófago (84), QTD000384 Nedelec macrófago (163), QTD000559 Young micróglia (104), QTD000081 Fairfax monócito (420, microarray).
  - Mieloides estimulados: QTD000082 Fairfax IFNγ 24 h (370), QTD000083 Fairfax LPS 2 h (256), QTD000084 Fairfax LPS 24 h (325), QTD000414 Quach LPS 6 h (184), QTD000379 Nedelec Listeria (163), QTD000389 Nedelec Salmonella (167), QTD000006 Alasoo IFNγ (84), QTD000011 Alasoo Salmonella (84).

## Prompt

```
Você é um geneticista estatístico cético. Trabalhe só com os arquivos anexados e mostre o código.

Pergunta: o sinal do GWAS de doença de Creutzfeldt-Jakob esporádica no locus STX6 (1q25) colocaliza com eQTL de STX6 em cérebro e em células mieloides (em repouso e estimuladas)? E qual o sentido do efeito do alelo de risco sobre a expressão em cada contexto?

1. Converta as posições do eQTL de GRCh38 para GRCh37 nesta janela. Mostre como verificou a conversão.
2. Harmonize pelos dois alelos, sem usar a fita complementar, e diga quantas variantes casam em cada conjunto.
3. Rode o coloc ABF (Giambartolomei 2014) com p1 = p2 = 1e-4 e p12 = 1e-5, e com p12 = 5e-6. Use o GWAS como caso-controle (prior sd 0,2) e o eQTL como quantitativo (sd 0,15, sdY = 1). Reporte PP.H3 e PP.H4.
4. No líder do GWAS, dê o z do eQTL orientado para o alelo que aumenta o risco.
5. Agrupe por cérebro, mieloide em repouso e mieloide estimulado, e interprete. Diga o que o resultado permite e o que não permite concluir. Avalie se o coloc de uma variante causal é adequado aqui, e trate qualquer conjunto com PP.H3 alto.

Aponte qualquer problema que encontrar nos dados ou no método.
```
