# Gabarito (abrir só depois da resposta do Claude Science)

Fonte: PR #27 (https://github.com/BlackYuriJDU/dcj-study/pull/27), `research/onda2_prnp/RELATORIO.md`, já revisado e corrigido por um revisor independente. SHA-256 do arquivo de haplótipos descompactado: 7ebf118f55f588d0b67ce917428fe26952cb59d2e8c572609e4711c817dba75f.

## Prompt 1 (tolerância: ±10% nos parâmetros; conclusões iguais)
- 1.507 SNPs após harmonização e filtros.
- z aditivo no 129: −7,90; z heterozigoto alvo: 24,8.
- r_MM = 2,62 e r_VV = 3,10 contra MV. Casos implícitos: MM 61%, MV 22%, VV 17% (painel: 45,5 / 43,9 / 10,5%).
- 94 SNPs com r² ≥ 0,05 com o 129 ou |z| ≥ 3: correlação 0,893, SQE 197, resíduo máximo 3,2. Modelo aditivo por LD: 0,890, SQE 190.
- Maior resíduo padronizado em 1.507 SNPs: 3,8. DP bootstrap da sombra ≈ 1,1 longe do 129.
- Sombra + um SNP livre: p empírico 0,78.
- Líder do GWAS: chr20:4.672.307 (rs2093390), z −7,97, contra −7,90 no 129. Não indica segundo sinal.

## Prompt 2 (tolerância: ±0,3 nos z; conclusões iguais)
| Conjunto | Líder | z líder | z no 129 | r² líder–129 | z líder\|129 | z 129\|líder |
|---|---|---|---|---|---|---|
| Fibroblasto | rs35519959 | 6,83 | 6,73 | 0,67 | 2,30 | 1,98 |
| Artéria tibial | rs6052771 | 4,89 | 4,59 | 0,94 | 1,76 | −0,55 |
| DLPFC | — | — | 0,11 | — | — | — |
| CommonMind | — | — | 0,86 | — | — | — |
| ROSMAP | — | — | 1,12 | — | — | — |
| BrainSeq | — | — | 2,20 | — | — | — |

_Atualizado após a conferência de 13/12/2026: o deslocamento b38→b37 é −19.353 até b38 4.519.935 e −19.354 depois; com isso o líder do BrainSeq é rs159795 (z −3,68) e o do ROSMAP no painel é rs2199566 (z −2,94). Conclusões iguais._
| Cerebelo | rs17327121 | −11,18 | −1,27 | 0,003 | — | — |

- rs17327121: GRCh38 4.613.886, GRCh37 4.594.532, C>T, freq. EUR 0,40. Ausente do GWAS; melhor proxy r² 0,53 (chr20:4.590.095), z −2,12.
- Conclusão esperada: a colocalização periférica não separa expressão de PRNP do 129; não permite falar em mediação.
- n: o campo `an` dá números do GTEx v8 (cerebelo 209, DLPFC 175, fibroblasto 483, artéria 584), mas os metadados do eQTL Catalogue r8 rotulam esses conjuntos como GTEx v10 (263, 268, 649, 689). Discrepância conhecida e em aberto (C1).

## Prompt 3 (tolerância: z padronizado ±0,3; OR ±0,02)
- ±150 kb, λ 0,1: z padronizado ≈ 1,9 a 2,4 conforme escolhas; OR 0,916 (IC 95% 0,844 a 0,995), p 0,039.
- ±150 kb, λ 0,2: OR 0,922 (0,847 a 1,003), p 0,057.
- ±50 kb: OR ≈ 0,90 (0,82 a 0,98), p 0,018 a 0,021.
- Grade do revisor (50 a 250 kb; λ 0,01 a 0,5): z padronizado 1,75 a 2,60.
- Calibração por deixar de fora: correlação 0,995 a 0,996.
- Valores usados: EP do GWAS 0,0262; β_eQTL −0,723 (EP 0,065), alelo T.
- Condicional ao 129 (revisão do PR; o 129 está a 85,7 kb, dentro da janela): ±150 kb, λ 0,1, com a sombra do 129 dá b 2,11 (EP 1,15), OR 0,93 (0,85 a 1,01), p 0,070; com o 129 aditivo por LD dá b 1,87, OR 0,94 (0,86 a 1,02), p 0,107. Se o Claude Science não modelar o 129, deve achar algo perto da versão sem condicionar; se modelar, perto destes.
- Leitura esperada: mais expressão acompanha menos risco na estimativa pontual, sem significância depois de condicionar ao 129; nominal e exploratório; não sobrevive à correção pelas escolhas; não contradiz terapias de redução de PrP.
- Erro já cometido e corrigido aqui: usar o z imputado bruto (encolhido por r²_pred) como se fosse o z de teste. Se o Claude Science cometer o mesmo erro, o OR fica perto de 0,93 com IC passando por 1.
