# Plano: a inflação do GWAS da sCJD é técnica ou é herdabilidade em SNPs de LD baixo?

Escrito em 29/12/2026, **antes** de projetar os z da sCJD nos autovetores do LD. O registro é o commit deste arquivo. Mudanças posteriores vão para `EMENDAS.md`.

## Pergunta

`../teto_herdabilidade/RELATORIO.md` mostra que 80% do excesso de χ² do GCST90001389 fica no intercepto do LDSC (1,062) e que duas explicações continuam de pé: problema técnico, ou herdabilidade concentrada em SNPs de LD baixo (variância ∝ 1/LD). O relatório diz que o sumário não separa as duas. **Dá para separar com dados públicos?**

## Por que o LDSC não separa e este teste separa

O LDSC extrapola: o LD score de um SNP nunca é menor que 1, e herdabilidade em SNPs de LD baixo imita um intercepto. Troco a unidade: em vez de SNPs, **autovetores da matriz de LD**. Em cada bloco, R = VΛV′ e u_k = v_k′z/√λ_k. Se z vem de efeitos b em variantes quaisquer:

- genética: E[u_k²] = 1 + N·Σ_c β_c²·R²(c, k), em que R²(c, k) é a fração da variante c captada pela direção k. A soma sobre k não passa de N·h². Para variantes dentro da matriz, o termo é proporcional a λ_k e **some quando λ_k → 0**, seja qual for a arquitetura;
- estratificação, parentesco ou lote que age como deriva: z ~ N(0, (1+c)R), e E[u_k²] = 1 + c em **todas** as direções;
- erro próprio de cada SNP (genotipagem, imputação): o excesso cresce como 1/λ_k.

São formas diferentes. E há uma segunda trava, a **capacidade**: inflar centenas de milhares de direções exige um h² total que pode passar do possível.

## O que eu já sabia ao escrever isto

Tudo de `../teto_herdabilidade/` (intercepto 1,062, χ² por faixa de LD, os três loci). Do z da sCJD neste diretório, só um controle de sinal: entre pares com |r| > 0,95 e z alto, 45.806 sinais concordam e 6 não. Vi os resultados dos controles reais e das simulações com uma das bases (abaixo); foram eles que fixaram as regras. **Não vi** u_k² da sCJD. Minha expectativa é "técnico".

## Dados

- GCST90001389 (MD5 no `pipeline/`).
- LD do UK Biobank, 375.120 europeus, HapMap3, 1.703 blocos (referência do PRS-CS, `ldblk_ukbb_eur`). Sem palindrômicos.
- 1000 Genomas, 503 europeus (Zenodo 4709547), 9,7 milhões de variantes com MAF ≥ 1%.
- Controles: Crohn (GCST004132), ELA (GCST005647), Lewy (GCST90001390) e GWAS do UK Biobank (Neale, rodada 2).

## Medida

SNPs presentes na sCJD, em Crohn, em Lewy e no UK Biobank, MAF ≥ 1%. Duas bases juntas: **todos** os SNPs e só os **comuns** (MAF ≥ 20%), porque variantes causais de MAF 1–5% marcam mal os SNPs comuns. Direções com λ ≥ 0,02 em 11 faixas (0,02; 0,05; 0,1; 0,2; 0,35; 0,6; 1; 2; 4; 8; 16). Modelo da média de u² por faixa:

u² = (1+c)·[1 + θ(m−1)] + N·Σ_g τ_g·T_g, com c ≥ 0, τ_g ≥ 0 e Σ h²_g ≤ H.

- **m** é o desajuste entre o LD da amostra e o do UK Biobank, calculado nas mesmas direções com genótipos do 1000G misturados na composição da amostra. A composição sai das frequências do próprio arquivo, sem usar z: 72% noroeste (GBR+CEU), 3% FIN, 16% TSI, 9% IBS. θ é livre entre 0 e 1,6.
- **T_g** é R²(c, k) medido no 1000G para 21 classes de variantes causais (7 faixas de LD × 3 de MAF), com o viés de amostra finita descontado. Cada classe pode ter a herdabilidade que quiser: a explicação genética recebe **toda** a liberdade.
- Covariância por jackknife em 100 grupos de blocos. Fora: MHC, inversão do chr8, e PRNP, STX6 e GAL3ST1 ± 1 Mb.

**Número principal: h²min**, o menor h² total (escala observada, N = 17.679) com que a genética sozinha (c = 0) ajusta tão bem quanto o modelo livre (Δχ² ≤ 3,84).

## Regras de decisão

O teto de plausibilidade é **1,0** na escala observada: vale 0,37 na suscetibilidade (risco de vida de 1 em 7.000), quase quatro vezes o publicado, e daria aos irmãos de um caso risco 11 vezes maior. O teto absoluto é 2,68 (suscetibilidade 1).

- **Genética sozinha rejeitada** se h²min > 1,0. "Impossível" só se h²min > 2,68.
- **Técnico**: rejeitada, e o modelo com c não melhora com genética (ganho de χ² < 6 entre H = 0 e H = 1).
- **Ambos**: rejeitada, e o ganho é ≥ 6.
- **Genético**: h²min ≤ 0,5 e limite superior de 95% de c (com H = 1) < 0,031, metade da inflação.
- **Indeterminado**: qualquer outro caso, ou se o veredito principal cair em alguma sensibilidade: (1) composição 85% ou 55% noroeste; (2) só λ ≥ 0,1; (3) θ fixo em 1; (4) só uma das bases; (5) só SNPs presentes em quatro arrays Illumina, onde a imputação pesa menos; (6) 50 ou 200 grupos de jackknife; (7) metades do genoma, cada uma com o mesmo sentido (h²min acima do h²min mediano da simulação genética de 0,64).

Variantes raras (MAF < 1%) dão um perfil quase plano e **não** se distinguem de deriva pela forma, só pela capacidade. Essa condição vai junto do veredito.

## O teste tem de passar antes de valer

1. **Simulação com LD real** (N = 17.679, composição da amostra, todas as variantes do 1000G causais, excesso médio igual ao observado): falso "rejeitada" em ≤ 5–10% das réplicas quando o h² verdadeiro é ≤ 0,65; rejeição em ≥ 80% com deriva de 0,062.
2. **Controles reais**: canhotismo e Crohn (genéticos) não podem rejeitar a genética; local de nascimento no Reino Unido, coordenada norte (estratificação conhecida), tem de rejeitar; Lewy tem de ter c perto de 0.

Já visto com a base "todos": 0 a 5% de rejeição com h² ≤ 0,64; 95% com deriva; controles certos. Se as duas bases juntas não passarem em (1), fica a base "todos" sozinha e a troca é declarada.

## Limites já conhecidos

Só europeus. "Técnico" reúne estratificação, parentesco e lote: o teste diz que o excesso não é herdabilidade de SNPs comuns, não qual desses é. Sem dados individuais, a origem fica como hipótese.
