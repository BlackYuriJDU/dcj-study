# Gabarito (não enviar junto com o pacote cego)

Fonte: `research/onda2_stx6/scripts/condicional_fairfax.py`, saída `resultado_condicional.tsv` (PR #35, commit 3f3b657). Offset b38→b37 constante −30.864; LD 1000G EUR (503); condicional com conjunto fixo, z_j|S = (z_j − R_jS R_SS⁻¹ z_S)/√(1−q), se_c = se/√(1−q), exclui q > 0,95.

## Parte A (PP.H3 / PP.H4 com p12 5e-6; entre parênteses p12 1e-5)
| Conjunto | Condicionado em | n var | z líder antes → depois | maior |z| depois (pos; r com líder) | H3 / H4 |
|---|---|---|---|---|---|
| Fairfax repouso | nada | 371 | 3,76 | 7,15 (180994590; −0,31) | 1,000 / 0,000 |
| Fairfax repouso | 180994590 | 369 | 3,76 → 1,63 | 2,20 (180937117; −0,16) | 0,023 / 0,048 (0,092) |
| Fairfax LPS 2 h | nada | 359 | 5,58 | 5,59 (180949628; 1,00) | 0,042 / 0,958 (0,979) |
| Fairfax LPS 2 h | líder | 336 | — | 3,37 (180940588; 0,77) | 0,037 / 0,067 |
| Fairfax IFNγ 24 h | nada | 373 | 6,57 | 6,75 (181012229; 0,40) | 0,057 / 0,943 (0,971) |
| Fairfax IFNγ 24 h | 181012797 | 359 | 6,57 → 4,23 | 5,30 (180999351; 0,12) | 0,184 / 0,794 (0,885) |
| Fairfax IFNγ 24 h | 181012797+180994590 | 357 | 6,57 → 3,18 | 3,51 (181008007; 0,63) | 0,062 / 0,529 (0,692) |
| Fairfax LPS 24 h | nada | 373 | 1,71 | 2,47 (180905263; 0,13) | 0,029 / 0,058 |
| Nedelec Salmonella | 180994590+181008916 | 359 | 5,87 → −4,91 | 8,19 (180957130) | instável: LD do painel não serve |

Controles negativos (variante com |r| < 0,05 com o líder, a de maior |z|): z do líder muda ≤ 0,1 e o coloc não muda no Fairfax; no Nedelec Salmonella o H4 vai de 0,47 a 0,68.

## Parte B (beta do ALT no líder 180961245)
| Fairfax | beta (se) | condicionado |
|---|---|---|
| repouso | 0,1844 (0,0490) | 0,0841 (0,0516) em 180994590 |
| LPS 2 h | 0,3593 (0,0644) | igual |
| IFNγ 24 h | 0,4053 (0,0617) | 0,2849 (0,0673) em 181012797 |
| LPS 24 h | 0,1026 (0,0600) | igual |

z_dif contra repouso, EP √(se1²+se2²) (conservador por doadores compartilhados): LPS 2 h +2,16 (p 0,031) / condicionado +3,34 (p 0,00084); IFNγ +2,80 (0,005) / +2,37 (0,018); LPS 24 h −1,06 (0,29) / +0,23 (0,81).

## Leitura esperada
LPS 2 h: um sinal, o do GWAS. Repouso: o eQTL é outra variante; o líder quase não tem efeito próprio. Efeito no líder sobe com LPS 2 h e some em 24 h (eQTL de resposta transitório; pós-hoc). IFNγ: não resolvido. Nedelec: não interpretável com LD EUR.

Tolerância: 2ª casa decimal em z e PP; métodos diferentes para achar os sinais (COJO passo a passo vs SuSiE) podem escolher outra variante líder do mesmo sinal, o que é aceitável se r² > 0,8.
