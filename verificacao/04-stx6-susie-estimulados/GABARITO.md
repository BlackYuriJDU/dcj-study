# Gabarito (abrir só depois)

Fonte: PR #31, `research/onda2_stx6/RELATORIO.md` §5b. Offset b38→b37: −30.864. Tolerância: PP ±0,05; mesma variante líder ou outra no mesmo conjunto credível.

| Conjunto | Conjuntos credíveis do eQTL (líder b37, tamanho) | Contém o líder do GWAS? | coloc.susie PP.H3 / PP.H4 | ABF nas mesmas variantes | λ LD do eQTL |
|---|---|---|---|---|---|
| CommonMind DLPFC | 180.943.529 (21) | sim | 0,04 / **0,96** | 0,98 | 0,03 |
| ROSMAP DLPFC | 180.950.869 (21) | sim | 0,04 / **0,96** | 0,98 | 0,01 |
| BrainSeq DLPFC | 180.949.780 (19) | sim | 0,04 / **0,96** | 0,98 | 0,13 |
| Fairfax monócito, repouso | 180.994.590 (7) | não | **1,00** / 0,00 | 0,00 | 0,01 |
| Fairfax monócito, LPS 2 h | 180.949.628 (21) | sim | 0,04 / **0,96** | 0,98 | 0,00 |
| Fairfax monócito, IFNγ 24 h | 181.012.797 (14) | não | **0,99** / 0,01 | 0,97 | 0,01 |
| Nedelec macrófago, Listeria | nenhum | — | — | 0,87 | 0,12 |
| Nedelec macrófago, Salmonella | 180.994.590 (2); 181.008.916 (4) | não | **0,95** / 0,00; 0,93 / 0,07 | 0,64 | 0,17 |

O GWAS tem um só conjunto credível (22 variantes, com o líder) em todas as linhas.

Leitura:
1. **Só o Fairfax LPS 2 h se mantém.** O conjunto do eQTL contém o líder do GWAS, e o coloc.susie dá 0,96, igual ao cérebro.
2. **Fairfax IFNγ 24 h e Nedelec Salmonella caem.** Com vários sinais, o eQTL principal fica em outra variante (180.994.590, a mesma do Fairfax em repouso, ou 181.012.797/181.008.916), e o par vira H3. O ABF dava H4 alto porque forçava um sinal só.
3. **Nedelec Listeria não tem conjunto credível** com n = 163; não dá para dizer nada.
4. Portanto, a "replicação em dois estudos independentes" do §1 **não se sustenta** com vários sinais por traço. O que sobra é um contexto (monócitos com LPS por 2 h, n = 256, microarray) em que a variante de risco colocaliza com menos STX6. Os macrófagos do Nedelec têm λ de 0,12 a 0,17 (ancestralidade mista, LD diferente do painel), o que torna o SuSiE menos confiável ali.

