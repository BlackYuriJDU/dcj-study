# Gabarito (abrir só depois da resposta do Claude Science)

Fonte: PR #28 (https://github.com/BlackYuriJDU/dcj-study/pull/28), `pipeline/reports/relatorio_coloc_susie_stx6.md`. Implementação conferida contra susieR 0.14.2 + coloc 5.2.3 reais (|Δ| ≤ 1,3×10⁻⁷). SHA-256 dos dados: `eur_1000g_dosagens.tsv.gz` d4352af2…6bec; `stx6_gwas_eqtl.tsv` c3390889…cb5; `kiaa1614_gwas_eqtl.tsv` d87d149c…8c30.

## Prompt 1 (tolerância: mesmos números de sinais; pureza ±0,02; λ ±20%)
- 388 variantes com genótipo (faltam chr1:181.023.605 C>T e 181.042.659 G>T). Maior |MAF GWAS − MAF painel| = 0,030.
- n usado: GWAS 17.679; meta-eQTL 2.156 (soma da metadata). Atenção: o campo `an` do GTEx no eQTL Catalogue dá n do GTEx v8 (menor), o que é uma discrepância conhecida. Uma escolha diferente de n não muda os sinais.
- GWAS: **1 sinal**, 22 variantes, pureza 0,982, topo chr1:180.961.245 G>A (p 7,5×10⁻⁹), contém o lead.
- eQTL STX6: **1 sinal**, 18 variantes, pureza 0,994, topo chr1:180.951.692 A>G (p 3,4×10⁻⁴⁷), contém o lead do GWAS.
- eQTL KIAA1614: **4 sinais**: 180.938.850 (3 variantes, p 9×10⁻¹⁷), 180.901.122 (6 variantes, p 1,9×10⁻²⁰), 180.920.177 (3 variantes, pureza 0,785, p 1,3×10⁻¹³) e 180.903.558 (1 variante, **p marginal 0,31**, ou seja, só aparece condicionado aos outros, e pode ser artefato do LD de referência).
- λ: GWAS 0,0037; eQTL STX6 0,095; eQTL KIAA1614 0,061. Nenhuma variante com logLR > 2 e |z| > 2 (nenhuma troca de alelo suspeita).

## Prompt 2 (tolerância: ±0,02 em H4 > 0,5; ordem de grandeza nos pequenos; mesma conclusão)
- GWAS × STX6: um par, H4 = 0,960 (p12 5e-6), 0,980 (1e-5), 0,827 (1e-6). coloc.abf nas mesmas variantes: 0,960 / 0,980 / 0,828.
- GWAS × KIAA1614: quatro pares, todos com H3 ≥ 0,91; maior H4 = 0,0101 (5e-6), 0,020 (1e-5). Nenhum conjunto do eQTL tem variante do conjunto do GWAS. coloc.abf: H4 = 2×10⁻⁶ (5e-6).
- Robustez (STX6, H4 com p12 5e-6): sem palindrômicas 0,962 (329 variantes); só n_datasets = 5 0,960 (344); n eQTL = 1.000 0,960. KIAA1614 continua sem par colocalizado em todas.
- Conclusão esperada: os dados apontam STX6, não KIAA1614. Colocalização não é mediação, e o LD é de referência.

## Prompt 3
Sem gabarito. É o próximo teste do projeto: me mande a resposta inteira.
