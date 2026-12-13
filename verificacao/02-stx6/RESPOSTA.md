# 01 · coloc ABF: STX6 no cérebro × células mieloides

Arquivo: `resultados/coloc_stx6_sCJD.csv`, com uma linha por conjunto do eQTL Catalogue (21 conjuntos com dados; o QTD000610 veio vazio).

Colunas principais:
- `n_match`: variantes harmonizadas
- `PP_H3` e `PP_H4`: com p12 = 1e-5
- `PP_H3_p12_5e6` e `PP_H4_p12_5e6`: com p12 = 5e-6
- `z_eqtl_lead_risk`: z do eQTL no líder do GWAS (chr1:180961245, GRCh37), orientado para o alelo de risco G

Como foi feito:
- **Liftover:** pyliftover com a cadeia hg38ToHg19 da UCSC. Todas as 1.168 posições mapearam para o chr1, fita +, com deslocamento constante de 30.864.
- **Harmonização:** pelos dois alelos, sem complementar a fita.
- **Coloc ABF:** priors sd de 0,2 (GWAS) e 0,15 (eQTL, sdY = 1).

Resultados:
- **Cérebro:** PP.H4 de 0,98 nas DLPFC grandes; o alelo de risco ↑ STX6 nos 5 conjuntos.
- **Mieloides em repouso:** sem colocalização. O Fairfax monócito tem PP.H3 de 0,999, com indício de dois sinais de eQTL; precisaria de SuSiE com LD.
- **Mieloides estimuladas:** H4 ≥ 0,87 em Fairfax IFNγ, Fairfax LPS 2 h e Nedelec Listeria, com o alelo de risco ↓ STX6.

Problemas encontrados nos dados:
- O arquivo QTD000610 está vazio.
- O `beta` do GWAS não é ln(OR): o sinal discorda em 10% das variantes.
- As coortes de ancestralidade mista (BrainSeq, Quach, Perez, Nedelec) têm MAF discordante, o que indica LD diferente.
- Os três conjuntos do Alasoo vêm das mesmas 84 pessoas.
