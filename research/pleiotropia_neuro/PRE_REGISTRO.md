# Pré-registro: pleiotropia da sCJD com outras doenças neurodegenerativas

Rascunho escrito em 20/12/2026, antes de baixar ou olhar qualquer sumário de GWAS das doenças secundárias. Ainda não está registrado no OSF; o registro público é decisão do autor.

Rótulo: **hipótese / extensão**. Nenhum locus achado aqui é "descoberta" sem replicação em coorte independente de sCJD.

## Pergunta

1. Condicionar a sCJD em GWAS de outras doenças neurodegenerativas revela loci candidatos de sCJD que o GWAS sozinho não alcança?
2. Quais loci têm associação com a sCJD e com outra doença ao mesmo tempo, e nesses loci a variante causal é a mesma?

## Dados (escolhidos antes de olhar; todos com sumário completo no GWAS Catalog, ancestralidade europeia)

| Papel | Doença | Estudo | Acesso | Amostra |
|---|---|---|---|---|
| Primário | sCJD | Jones 2020 | GCST90001389 | 4.110 casos, 13.569 controles |
| Secundário | Alzheimer (diagnóstico clínico, sem casos por proxy) | Kunkle 2019 | GCST007511 | 21.982 / 41.944 |
| Secundário | Parkinson (sem 23andMe e sem proxy) | Nalls 2019 | GCST009324 | 15.056 / 12.637 |
| Secundário | ELA | van Rheenen 2021 (europeus) | GCST90027164 | 27.205 / 110.881 |
| Secundário | Demência com corpos de Lewy | Chia 2021 | GCST90001390 | 2.591 / 4.027 |
| Secundário | PSP | Garcia-Gonzalez 2025 | GCST90565775 | 446 / 3.463 |
| Secundário | Atrofia de múltiplos sistemas | Chia 2024 | GCST90406924 | 888 / 7.128 |
| Controle negativo | Altura | Yengo 2018 (europeus) | GCST006901 | 456.426 + 237.103 |

Fora por falta de sumário completo público no Catalog (conferido em 20/12/2026): DFT (Ferrari 2014), PSP de Höglinger 2011, Chen 2018 e Farrell 2024. Se os sumários de PSP do NIAGADS ficarem acessíveis, entram como análise secundária declarada, nunca para substituir o resultado principal.

## Harmonização

- Coordenadas GRCh37, as do GWAS da sCJD. Casamento por rsID, conferido por posição e alelos; o efeito é orientado para o mesmo alelo da sCJD.
- Saem: variantes com alelos que não batem, palindrômicas (A/T, C/G) com frequência entre 0,42 e 0,58, frequência menor que 1%, e INFO menor que 0,8 quando o arquivo traz INFO.
- Cada arquivo baixado tem SHA-256 registrado.

## Sobreposição de amostras

- Medida principal: correlação de Pearson dos z entre as variantes com p > 0,1 nas duas doenças.
- Se |r| > 0,05, a dupla é marcada e repito a análise com z secundário descorrelacionado: z' = (z − r·z_sCJD)/√(1 − r²). Reporto as duas versões.

## Método principal: FDR condicional e conjuntivo

- condFDR(sCJD | T) estimado como no método de Andreassen: p·N(q ≤ q_i)/N(p ≤ p_i, q ≤ q_i), com p da sCJD e q da doença T.
- Poda aleatória por LD: 100 iterações, uma variante aleatória por grupo com r² > 0,1 no 1000 Genomes fase 3 europeu (503 pessoas); o resultado é a média das iterações.
- Se não houver referência de LD genômica viável aqui, a alternativa declarada é poda por janela de 500 kb em torno de variantes escolhidas ao acaso, e isso fica escrito no relatório.
- conjFDR(sCJD & T) = máximo de condFDR(sCJD | T) e condFDR(T | sCJD).
- Regiões fora do ajuste: MHC (chr6:25–35 Mb), inversão 8p23.1 (chr8:7,2–12,5 Mb), MAPT (chr17:43,4–44,9 Mb) e APOE (chr19:44,4–46,5 Mb). Loci de MAPT e APOE são reportados à parte.

## Limiares e definições

- **Candidato forte de sCJD:** condFDR(sCJD | T) < 0,01/6 ≈ 0,0017 (Bonferroni nas 6 doenças secundárias).
- **Candidato fraco:** condFDR < 0,01.
- **Novo:** líder a mais de 500 kb de PRNP, STX6 e GAL3ST1 e com p ≥ 5×10⁻⁸ na sCJD.
- **Locus compartilhado:** conjFDR < 0,05.
- Loci definidos por agrupamento com r² < 0,1 numa janela de 500 kb.

## Confirmação independente nos loci que passarem

- Colocalização coloc ABF (priors p1 = p2 = 10⁻⁴, p12 = 10⁻⁵; sensibilidade com p12 = 10⁻⁶), janela de ±250 kb.
- PP.H4 ≥ 0,8: mesma variante causal. PP.H3 ≥ 0,8: variantes diferentes. O resto: indeterminado.
- Quando houver mais de duas doenças no mesmo locus: colocalização de vários traços como descrição.
- Ligação a genes por eQTL cerebral e de oligodendrócito já usados no repositório. Colocalização não é mediação.

## Controles e tentativas de refutação

1. **Altura como controle negativo:** se a altura produzir tantos candidatos quanto as doenças neurológicas, os achados são tratados como inespecíficos.
2. **Nulo por permutação:** p da doença secundária embaralhado entre blocos de LD, 100 vezes; reporto a distribuição do número de candidatos.
3. **Positivo esperado:** o STX6 deve aparecer como compartilhado com PSP se houver poder. Se não aparecer, isso é falta de poder da PSP pequena, e digo isso.
4. Sensibilidade com e sem descorrelação por sobreposição, e com os priors do coloc.

## Replicação

- Não existe hoje outro GWAS europeu de sCJD com sumário público. O GWAS chinês (A et al. 2026; 143 casos, 301 controles) só serve para conferir a direção do efeito, se os sumários forem públicos.
- Por isso todo candidato sai rotulado como hipótese que precisa de replicação.

## Expectativa declarada

Com 4.110 casos e λGC 1,06, espero poucos candidatos novos, possivelmente nenhum. Um resultado nulo bem documentado também será relatado.

## O que não farei

- Não chamarei de descoberta nenhum locus sem replicação.
- Não mudarei limiares, doenças ou regiões depois de ver os resultados. Qualquer desvio fica numa seção "Desvios do pré-registro", com motivo e data.
