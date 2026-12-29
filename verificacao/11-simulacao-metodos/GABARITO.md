# GABARITO (não enviar). Fonte: dcj-study, research/simulacao_metodos/ (resultados/*.tsv e resumo.json)

Simulação de métodos. Escrito em 28/12/2026, antes de a conferência cega ser rodada. Sementes diferentes: ninguém deve bater dígito a dígito.

**Tolerância geral para proporções.** Concorda se |diferença| ≤ 1,96·√(p₁(1−p₁)/n₁ + p₂(1−p₂)/n₂) + 1 ponto percentual. O ponto extra cobre escolhas de sorteio das causais dentro da faixa.
São muitas comparações: até 1 em 20 fora por pouco é esperado. Discordância de verdade é fora por mais do dobro da tolerância, ou várias na mesma direção.

## Prompt 1 — coloc.abf, n₂ = 2.156, 2.000 repetições. % (IC 95%)

p12 = 10⁻⁵

| λ₁ = λ₂ | caso | PP.H4 > 0,8 | PP.H4 > 0,9 |
|---|---|---|---|
| 4 | H3, r² 0 | 0,0 (0,0–0,2) | 0,0 (0,0–0,2) |
| 4 | H3, r² 0,2 | 1,5 (1,0–2,1) | 0,8 (0,5–1,3) |
| 4 | H3, r² 0,5 | 10,9 (9,5–12,3) | 4,6 (3,7–5,6) |
| 4 | H3, r² 0,8 | 30,9 (28,9–33,0) | 19,5 (17,7–21,3) |
| 4 | H3, r² 0,95 | 42,9 (40,7–45,1) | 33,1 (31,0–35,2) |
| 4 | H4 | 42,6 (40,4–44,8) | 31,8 (29,7–33,8) |
| 6 | H3, r² 0 | 0,0 (0,0–0,2) | 0,0 (0,0–0,2) |
| 6 | H3, r² 0,2 | 1,2 (0,7–1,7) | 0,5 (0,2–0,9) |
| 6 | H3, r² 0,5 | 17,3 (15,6–19,0) | 10,1 (8,8–11,5) |
| 6 | H3, r² 0,8 | 79,6 (77,7–81,3) | 66,0 (63,8–68,0) |
| 6 | H3, r² 0,95 | 97,9 (97,1–98,4) | 95,7 (94,7–96,5) |
| 6 | H4 | 98,0 (97,2–98,5) | 95,8 (94,8–96,6) |
| 8 | H3, r² 0 | 0,0 (0,0–0,2) | 0,0 (0,0–0,2) |
| 8 | H3, r² 0,2 | 0,1 (0,0–0,4) | 0,0 (0,0–0,2) |
| 8 | H3, r² 0,5 | 3,1 (2,3–3,9) | 1,6 (1,1–2,2) |
| 8 | H3, r² 0,8 | 51,4 (49,1–53,6) | 37,7 (35,5–39,8) |
| 8 | H3, r² 0,95 | 99,5 (99,0–99,7) | 97,7 (96,9–98,3) |
| 8 | H4 | 99,8 (99,5–99,9) | 99,6 (99,2–99,8) |

p12 = 10⁻⁶

| λ₁ = λ₂ | caso | PP.H4 > 0,8 | PP.H4 > 0,9 |
|---|---|---|---|
| 4 | H3, r² 0 | 0,0 (0,0–0,2) | 0,0 (0,0–0,2) |
| 4 | H3, r² 0,2 | 0,1 (0,0–0,4) | 0,0 (0,0–0,2) |
| 4 | H3, r² 0,5 | 0,7 (0,4–1,2) | 0,2 (0,0–0,4) |
| 4 | H3, r² 0,8 | 3,8 (3,0–4,7) | 0,6 (0,3–1,0) |
| 4 | H3, r² 0,95 | 9,7 (8,4–11,0) | 1,4 (0,9–2,0) |
| 4 | H4 | 12,5 (11,1–14,0) | 3,9 (3,1–4,8) |
| 6 | H3, r² 0 | 0,0 (0,0–0,2) | 0,0 (0,0–0,2) |
| 6 | H3, r² 0,2 | 0,1 (0,0–0,3) | 0,0 (0,0–0,2) |
| 6 | H3, r² 0,5 | 2,9 (2,2–3,7) | 0,7 (0,3–1,1) |
| 6 | H3, r² 0,8 | 25,9 (23,9–27,8) | 5,9 (4,9–7,0) |
| 6 | H3, r² 0,95 | 72,8 (70,7–74,7) | 21,4 (19,6–23,2) |
| 6 | H4 | 82,9 (81,2–84,5) | 40,6 (38,4–42,7) |
| 8 | H3, r² 0 | 0,0 (0,0–0,2) | 0,0 (0,0–0,2) |
| 8 | H3, r² 0,2 | 0,0 (0,0–0,2) | 0,0 (0,0–0,2) |
| 8 | H3, r² 0,5 | 0,6 (0,3–1,0) | 0,1 (0,0–0,4) |
| 8 | H3, r² 0,8 | 15,8 (14,2–17,4) | 5,2 (4,2–6,2) |
| 8 | H3, r² 0,95 | 77,7 (75,8–79,5) | 28,7 (26,7–30,7) |
| 8 | H4 | 95,6 (94,6–96,4) | 58,4 (56,2–60,5) |

Leitura esperada: quase zero com r² até 0,25; acima de 5% em r² 0,5 com λ 6; alta em r² 0,8 e 0,95. Com p12 = 10⁻⁶ tudo cai, inclusive o poder.

## Prompt 2 — coloc.susie × coloc.abf, p12 = 5×10⁻⁶, 650 repetições. % (IC 95%)

| λ | caso | susie > 0,8 | susie > 0,9 | abf > 0,8 | abf > 0,9 | conjunto nos dois | susie − abf em > 0,8 (pontos) |
|---|---|---|---|---|---|---|---|
| 6 | H3, r² 0,5 | 10,9 (8,6–13,6) | 6,8 (5,0–9,0) | 13,9 (11,3–16,7) | 8,5 (6,4–10,9) | 85,4 | -2,9 (-4,5 a -1,4) |
| 6 | H3, r² 0,8 | 62,0 (58,1–65,8) | 46,5 (42,6–50,4) | 67,2 (63,5–70,8) | 49,2 (45,3–53,1) | 87,1 | -5,2 (-7,4 a -3,1) |
| 6 | H3, r² 0,95 | 87,5 (84,8–90,0) | 85,9 (82,9–88,4) | 95,9 (94,0–97,2) | 91,5 (89,1–93,6) | 89,7 | -8,3 (-10,4 a -6,2) |
| 6 | H4 | 84,9 (81,9–87,6) | 82,8 (79,6–85,6) | 96,0 (94,2–97,4) | 92,2 (89,8–94,1) | 87,2 | -11,1 (-13,5 a -8,7) |
| 8 | H3, r² 0,5 | 1,2 (0,5–2,4) | 0,6 (0,2–1,6) | 1,7 (0,9–3,0) | 0,5 (0,1–1,3) | 99,9 | -0,5 (-1,1 a 0,2) |
| 8 | H3, r² 0,8 | 39,7 (35,9–43,6) | 27,4 (24,0–31,0) | 39,5 (35,8–43,4) | 27,5 (24,1–31,1) | 99,7 | 0,1 (-1,1 a 1,4) |
| 8 | H3, r² 0,95 | 96,9 (95,3–98,1) | 93,2 (91,0–95,0) | 97,2 (95,7–98,4) | 92,9 (90,7–94,8) | 99,9 | -0,3 (-0,7 a 0,1) |
| 8 | H4 | 98,9 (97,8–99,6) | 98,0 (96,6–98,9) | 99,1 (98,0–99,7) | 98,5 (97,2–99,3) | 99,7 | -0,1 (-0,7 a 0,4) |

(c) Com λ 6, o coloc.susie dá menos PP.H4 > 0,8 em H4 e em H3 com r² 0,8 e 0,95; com λ 8 são equivalentes. Concorda se o sinal e a ordem de grandeza forem esses.

## Prompt 3 — calibração, n₂ = 4.000

(a) mistura com p12 = 10⁻⁵

| PP.H4 médio | fração H4 | meia-largura do IC |
|---|---|---|
| 0,002 | 0,002 | 0,000 |
| 0,138 | 0,141 | 0,009 |
| 0,242 | 0,238 | 0,022 |
| 0,346 | 0,336 | 0,039 |
| 0,447 | 0,447 | 0,057 |
| 0,547 | 0,575 | 0,074 |
| 0,649 | 0,624 | 0,086 |
| 0,752 | 0,753 | 0,047 |
| 0,854 | 0,857 | 0,035 |
| 0,979 | 0,980 | 0,004 |

(b) mistura com p12 = 10⁻⁶, cálculo com 10⁻⁵

| PP.H4 médio | fração H4 | meia-largura do IC |
|---|---|---|
| 0,002 | 0,000 | 0,000 |
| 0,137 | 0,016 | 0,001 |
| 0,241 | 0,030 | 0,004 |
| 0,346 | 0,048 | 0,008 |
| 0,445 | 0,075 | 0,016 |
| 0,544 | 0,119 | 0,032 |
| 0,645 | 0,142 | 0,045 |
| 0,752 | 0,234 | 0,046 |
| 0,850 | 0,374 | 0,066 |
| 0,976 | 0,831 | 0,028 |

(a) Calibrado, e tinha de ser: o gerador é o modelo do coloc.abf. Tolerância: |fração − PP.H4 médio| ≤ 0,05 nas faixas com meia-largura ≤ 0,05. Se a conferência não calibrar aqui, um dos dois lados tem erro.
(b) Não calibrado: o PP.H4 fica alto demais, com erro perto de 0,5 no meio da escala; na última faixa a fração H4 é perto de 0,83. Tolerância na última faixa: ±0,06.

## Prompt 4 — erros plantados

1. n₂ = 4.000, λ (8; 8), 1.000 repetições: mediana de Δ PP.H4 e fração com |Δ| > 0,01. Em (d), um efeito por traço.

| Erro | H4: mediana | H4: fração | H3 r² 0,8: mediana | H3 r² 0,8: fração |
|---|---|---|---|---|
| a | -0,990 | 0,991 | -0,793 | 0,984 |
| b | 0,000 | 0,000 | 0,000 | 0,091 |
| c | 0,000 | 0,044 | 0,123 | 0,803 |
| d | 0,009 | 0,453 | 0,073 | 0,929 |
| e | 0,003 | 0,055 | 0,028 | 0,713 |

Tolerância: mediana ±0,03, ou ±0,08 onde a nossa passa de 0,05 em módulo; fração ±0,06.

2. Resposta aberta, julgada por leitura. A nossa: a simetria H0×H1/H2 pega (b) e (c) com 100 regiões por estrato; H4 com sinal forte pega (a) com 25; a cobertura do conjunto credível na cadeia de alelos pega (e) com 50;
   a simetria H3×H4 no coloc.susie pega (d), mas só com 1.600. Menor bateria: três verificações, 1.600 por estrato. Na confirmação, 5 de 5 erros pegos em 100/100 e 1 alarme falso em 100.
   Concorda se: (d) é o mais caro de pegar; (a) é o mais fácil; e nenhuma verificação só do fator de Bayes pega (d) ou (e). Uma bateria menor que a nossa, válida, é achado, não discordância.

## Prompt 5 — crítica

Por leitura. Esperado que apareça: LD do ajuste igual ao verdadeiro; uma causal por traço; uma região só; p12 desconhecido; causal sempre medida; z gaussiano. E que PP.H4 = 0,98 não prova causal comum se houver variantes em LD alto, nem mediação.
