# Colocalização no 1q25: STX6 × KIAA1614 (issue #13)
*`coloc_kiaa1614.py` em 2026-12-09. Mesmo pipeline, mesmos cinco conjuntos do eQTL Catalogue r8, mesma janela e mesmos priors da análise de STX6 (`relatorio_coloc_meta_stx6.md`). Proveniência e checksums dos caches de KIAA1614 em `pipeline/data/proveniencia_qtl_kiaa1614.tsv`.*

## Meta-eQTL (efeito fixo, cinco conjuntos) × GWAS

| Gene | variantes casadas | PP.H3 | PP.H4 | PP.H4 com p12 = 10⁻⁶ | variante de maior SNP.PP.H4 (GRCh37) | SNP.PP.H4 | conjunto crível de 95% |
|---|---|---|---|---|---|---|---|
| STX6 | 390 | 0.0204 | 0.9796 | 0.8277 | 1:180951692 A>G (rs3789362) | 0.105 | 17 variantes |
| KIAA1614 | 390 | 0.9997 | 0.0000 | 0.0000 | 1:180901122 C>T (rs12144934) | 0.361 | 6 variantes |

eQTL mais forte da meta entre as variantes casadas:
- STX6: 1:180951692 (rs3789362), p do eQTL 3.44e-47; p do GWAS nessa variante 9.99e-09.
- KIAA1614: 1:180901122 (rs12144934), p do eQTL 1.89e-20; p do GWAS nessa variante 8.45e-01.

## Os dois genes apontam para a mesma variante?

- Conjuntos críveis de 95%: 17 variantes (STX6) e 6 (KIAA1614), 0 em comum.
- Massa posterior nas variantes em comum: 0.000 da de STX6 e 0.000 da de KIAA1614.
- Mesma variante de maior SNP.PP.H4 nos dois genes: não.

## Sentido do efeito no líder do GWAS (1:180961245, GRCh37)

- STX6: z do GWAS -5.78, z do meta-eQTL -14.37 no mesmo alelo: o alelo de risco **aumenta** a expressão de STX6.
- KIAA1614: z do GWAS -5.78, z do meta-eQTL -4.49 no mesmo alelo: o alelo de risco **aumenta** a expressão de KIAA1614.

## Por conjunto (cada conjunto sozinho, nas variantes da análise principal)

| Conjunto | n | PP.H4 STX6 | PP.H4 KIAA1614 | menor p do eQTL STX6 | menor p do eQTL KIAA1614 |
|---|---|---|---|---|---|
| CommonMind DLPFC (QTD000075) | 586 | 0.9782 | 0.3895 | 2.12e-13 | 1.60e-06 |
| ROSMAP DLPFC (QTD000434) | 560 | 0.9790 | 0.0000 | 1.39e-23 | 4.10e-14 |
| BrainSeq DLPFC (QTD000051) | 479 | 0.9792 | 0.0981 | 1.63e-11 | 1.59e-04 |
| GTEx_v10 DLPFC (QTD000176) | 268 | 0.7015 | 0.8086 | 1.49e-04 | 1.74e-05 |
| GTEx_v10 cerebelo (QTD000166) | 263 | 0.5672 | 0.0438 | 1.76e-04 | 2.90e-03 |

## Leitura

Na meta dos cinco conjuntos, o eQTL de KIAA1614 e o GWAS apontam para variantes diferentes (PP.H3 = 0,9997). O eQTL mais forte de KIAA1614 está em 1:180901122 (rs12144934, p = 1.89e-20), onde o GWAS não tem sinal (p = 8.45e-01). Para STX6 o resultado é o inverso: PP.H4 = 0,9796. Os conjuntos críveis dos dois genes não têm variante em comum.

Isso não elimina KIAA1614. O `coloc.abf` supõe no máximo uma variante causal por traço; se KIAA1614 tiver um segundo eQTL, mais fraco, que coincida com o sinal do GWAS, a análise o esconde atrás do eQTL principal. No líder do GWAS o z do meta-eQTL de KIAA1614 é −4,49: isso é compatível com um segundo eQTL, mas também pode vir de LD parcial com o eQTL principal. Separar os sinais pede `coloc.susie` ou análise condicional com LD da amostra (issue #10).

Sozinho, o GTEx_v10 DLPFC dá PP.H4 = 0,8086 para KIAA1614. As colocalizações de KIAA1614 relatadas pelo Open Targets usam outras regiões cerebrais do GTEx v10, que não estão entre os cinco conjuntos daqui; as três coortes maiores de DLPFC (CommonMind, ROSMAP e BrainSeq) puxam a meta para o eQTL principal de KIAA1614.

A colocalização testa se o GWAS e o eQTL de um gene compartilham a variante causal na região. Ela não decide entre genes vizinhos cujos eQTL estão no mesmo bloco de desequilíbrio de ligação: se os dois genes colocalizam com a mesma variante, o resultado é compatível com STX6, com KIAA1614 ou com os dois como gene-alvo. O gene-alvo continua em aberto e pede evidência de outro tipo (por exemplo, experimento de perturbação ou dados por tipo celular).

