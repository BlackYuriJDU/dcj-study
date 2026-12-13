# 03 · SuSiE-RSS + coloc.susie: cérebro × mieloides estimulados

Esta análise usa os mesmos arquivos de GWAS e eQTL do pacote 01 (são idênticos byte a byte). O LD vem do mesmo painel de 503 europeus do 1000G usado no pacote 02.

Como foi feito:
- **Liftover:** pyliftover hg38→hg19, com deslocamento constante de 30.864.
- **Harmonização:** pelos dois alelos, no ALT do painel. As 388 variantes do GWAS estão no painel; cada eQTL casa entre 359 e 387 delas.
- **SuSiE-RSS:** L = 10, coverage de 0,95, pureza mínima |r| ≥ 0,5, usando o n de cada estudo.
- **Coloc:** coloc.susie e coloc.abf com p1 = p2 = 1e-4 e p12 = 5e-6.

Arquivos em `resultados/`:
- `conjuntos_crediveis_susie.csv`
- `diagnostico_LD_lambda_kriging.csv`
- `coloc_susie_e_abf.csv`
- `sensibilidade_coloc_sem_filtro_pureza.csv`

## Resultado por contexto (H4 com p12 = 5e-6)

| Conjunto | coloc.abf H4 | coloc.susie | Leitura |
|---|---|---|---|
| CommonMind, ROSMAP, BrainSeq DLPFC | 0,96 | H4 0,96 (conjunto credível contém o líder) | **colocaliza** |
| Fairfax monócito repouso | 0,00 (H3 1,00) | H3 1,00 | eQTL principal é outra variante (180994590, r = −0,31 com o líder) |
| Fairfax LPS 2 h | 0,96 | H4 0,96 | **colocaliza**; o alelo de risco ↓ STX6 (sentido oposto ao cérebro) |
| Fairfax IFNγ 24 h | 0,94 | H3 0,99 | **não resolvido**: há 2 sinais. O conjunto puro (181012797, r = 0,40) não é o do GWAS; o do líder fica impuro (pureza 0,15) e é descartado. Sem o filtro de pureza, H4 = 0,77 |
| Nedelec Listeria | 0,77 | nenhum conjunto credível puro | **sem poder** (n = 163); sem o filtro, H4 = 0,68 |
| Nedelec Salmonella | 0,47 | H3 0,93–0,95 nos 2 conjuntos | eQTL principal é outra variante (181008916, r = 0,76; e 180994590) |

**"Replica em dois estudos independentes (Fairfax e Nedelec)": não sobrevive.**
- No Nedelec nenhum conjunto credível puro contém o líder: Salmonella vai para H3 e Listeria não tem poder.
- No Fairfax só o LPS 2 h se mantém limpo, e os conjuntos do Fairfax são as mesmas pessoas, então não contam como réplicas independentes entre si.

## Problemas encontrados
- A coluna `effect_allele_frequency` do GWAS é na verdade a MAF: a correlação é de 0,998 com a MAF do painel e de 0,77 com a frequência do ALT, e o valor nunca passa de 0,5.
- λ alto em BrainSeq (0,13), Nedelec Listeria (0,12) e Nedelec Salmonella (0,17). São coortes de ancestralidade mista, e o LD europeu não as representa bem. O kriging não sinalizou nenhuma variante.
- O coloc.abf, que supõe uma variante causal, dá H4 alto no Fairfax IFNγ por "misturar" dois sinais. Em um ajuste conjunto (lead + 181012797), as duas variantes têm efeito condicional de cerca de 4,6–4,9 em z.
- O resultado do coloc.susie depende do filtro de pureza quando o sinal do líder se confunde com o de 180994590.
