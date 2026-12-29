# Resposta: re-implementação independente da simulação de colocalização

**Independência.** Não vi código, texto nem resultado do dcj-study. Eu sabia que o repositório existe e é seu, por um título em notas de memória e por uma menção na descrição de uma skill; não abri nenhum dos dois. O sha256 do arquivo confere.

## O que foi calculado

**Prompt 1, P(PP.H4 > 0,8), 10.000 regiões por célula** (limiar 0,9 e IC em `p1_abf.csv`)

| caso | λ=(4,4), p12=10⁻⁵ | λ=(6,6), p12=10⁻⁵ | λ=(8,8), p12=10⁻⁵ | λ=(4,4), p12=10⁻⁶ | λ=(6,6), p12=10⁻⁶ | λ=(8,8), p12=10⁻⁶ |
|---|---|---|---|---|---|---|
| H3, r² [0;0,01) | 0,001 | 0,000 | 0,000 | 0,000 | 0,000 | 0,000 |
| H3, r² [0,15;0,25) | 0,012 | 0,010 | 0,000 | 0,001 | 0,001 | 0,000 |
| H3, r² [0,45;0,55) | 0,106 | 0,174 | 0,023 | 0,005 | 0,026 | 0,003 |
| H3, r² [0,75;0,85) | 0,321 | 0,792 | 0,501 | 0,045 | 0,260 | 0,149 |
| H3, r² [0,93;0,97) | 0,413 | 0,977 | 0,993 | 0,092 | 0,715 | 0,785 |
| H4 | 0,425 | 0,983 | 0,998 | 0,120 | 0,834 | 0,955 |

Com p12 = 10⁻⁵ e r² em [0,93; 0,97), H3 é quase igual a H4: 0,993 contra 0,998 com λ = 8. O p12 menor reduz os falsos positivos, mas também a sensibilidade.

**Aviso sobre a precisão do prompt 1.** Refiz todas as células com sementes novas (100 mil regiões cada) e cinco delas, as mais discrepantes e uma de controle, com 2 milhões. Em três das cinco, a média de 2 milhões ficou fora do IC 95% do CSV (limiar 0,8, p12 = 10⁻⁵): λ = 4 em H4, 0,410 em vez de 0,425; λ = 6 em H3 [0,75; 0,85), 0,801 em vez de 0,792; λ = 8 em H3 [0,45; 0,55), 0,028 em vez de 0,023. É mais do que o esperado por acaso (teste conjunto em 14 células: p = 0,006). A variação entre 200 sementes foi a binomial, sem sinal de defeito, então atribuo ao sorteio da semente fixada. Mantive o CSV como saiu. As conclusões não mudam.

**Prompt 2, p12 = 5×10⁻⁶, 5.000 regiões por célula** (limiar 0,9 em `p2_susie.csv`)

| λ | caso | SuSiE >0,8 | ABF >0,8 | conjunto nos dois | diferença pareada [IC 95%] |
|---|---|---|---|---|---|
| 6 | H4  | 0,859 | 0,967 | 0,872 | -0,108 [-0,116; -0,099] |
| 6 | H3 [0,45;0,55) | 0,095 | 0,114 | 0,868 | -0,019 [-0,024; -0,014] |
| 6 | H3 [0,75;0,85) | 0,623 | 0,680 | 0,882 | -0,057 [-0,064; -0,049] |
| 6 | H3 [0,93;0,97) | 0,881 | 0,957 | 0,899 | -0,076 [-0,083; -0,068] |
| 8 | H4  | 0,993 | 0,996 | 0,998 | -0,003 [-0,005; -0,001] |
| 8 | H3 [0,45;0,55) | 0,016 | 0,017 | 0,998 | -0,002 [-0,003; 0,000] |
| 8 | H3 [0,75;0,85) | 0,394 | 0,393 | 0,997 | 0,000 [-0,004; 0,005] |
| 8 | H3 [0,93;0,97) | 0,982 | 0,983 | 0,999 | -0,001 [-0,003; 0,001] |

Os métodos diferem com λ = 6: o SuSiE colocaliza menos, em H4 e em H3, quase sempre por faltar conjunto credível. Em H4 com conjunto nos dois traços, dá 0,985 contra 0,988 do ABF. Com λ = 8 a diferença é de no máximo 0,3 ponto percentual. Nenhum dos dois separa H3 de H4 com r² em [0,93; 0,97).

**Prompt 3.** (a) Está calibrado, e deveria estar: os dados saem do mesmo modelo e dos mesmos priors do cálculo. Na faixa [0,9; 1], o PP.H4 médio é 0,979 e a fração H4 é 0,980 [0,977; 0,983]. É uma propriedade do modelo, não prova de que ele valha em dados reais. (b) Com p12 verdadeiro de 10⁻⁶, o PP.H4 fica otimista em todas as faixas. Em [0,9; 1]: médio 0,975, fração 0,820 [0,802; 0,838]. Em [0,8; 0,9): 0,851 contra 0,364.

**Prompt 4, 10.000 regiões por caso** (Δ = errada − certa)

- (a) zera a colocalização: mediana de −0,989 em H4 e −0,786 em H3.
- (b) quase não aparece com sinal forte: |Δ| > 0,01 em 0,1% das regiões H4 e 8,8% das H3.
- (c), (d) e (e) quase não mexem em H4 (medianas de 0,000, +0,010 e +0,003), mas inflam o PP.H4 em H3: +0,126, +0,080 e +0,028.

Uma só verificação pega os cinco erros: calibração em desenho equilibrado, com 500 regiões. Detalhes em `p4_verificacoes.md`.

## Prompt 5: crítica (opinião, apoiada em simulação extra de 2.000 regiões por cenário)

**A suposição que mais pesa: as causais estão entre as variantes analisadas.** Retirei as causais e tudo com r² ≥ 0,95 com elas (λ = 8, n₂ = 2.156). O falso PP.H4 > 0,8 do ABF em H3 com r² [0,45; 0,55) foi de 0,029 para 0,453; no SuSiE, de 0,017 para 0,294. É um cenário extremo: em geral sobra algum proxy de variante comum, menos para indels, repetições e variantes estruturais.

**Em segundo lugar, uma causal por traço.** Com um segundo sinal independente só no traço 2, o ABF em H4 cai de 0,997 para 0,552; o SuSiE, de 0,993 para 0,923. **No prompt 3, quem manda é o p12**, que os dados de uma região não informam. Trocar o LD por outro painel de 503 pessoas da mesma população quase não mudou nada; outra ancestralidade não foi testada.

**Diante de um PP.H4 real de 0,98, esta simulação não permite dizer:**

- que a chance de H4 é 98%. No prompt 3, com PP.H4 entre 0,97 e 0,99, a fração H4 foi 0,983 com o p12 certo e 0,867 com o p12 verdadeiro dez vezes menor;
- que a causal é a mesma, e não duas em LD alto;
- que o gene medeia a doença: pleiotropia e efeito via outro gene ou tecido também dão H4;
- nada sobre LD de outra ancestralidade, amostras sobrepostas, estratificação, erro de imputação ou de alelo, nem sobre a escolha da região por já ter sinal. O gerador não tem nada disso.

## Método

- **Rota:** código próprio em Python 3.13.18 (numpy 2.5.3, scipy 1.18.1, pandas 3.0.5, numba 0.68.1). Conferido em 90 regiões contra R 4.5.3, coloc 5.2.3 e susieR 0.14.2: diferença máxima de PP de 6×10⁻¹⁵ no coloc.abf e 5×10⁻⁷ no coloc.susie, com o mesmo número de conjuntos.
- **Sementes:** `numpy.default_rng([20261228, prompt, célula])`; no prompt 3, `[20261228, 3, mistura, lote]`; verificações `[20261228, 4, 100 a 104]`, `[20261228, 4, 200]`, `[20261228, 4, 300, lote]` e `[20261228, 4, 301]`; prompt 5 `[20261228, 5, cenário]`. Testes e réplicas: 1, 20261228, 777, `[20261228, 9 e 10, ...]` e `SeedSequence(987654321)`.
- **Repetições:** 10.000 por célula nos prompts 1 e 4; 5.000 no 2; no 3, 10 milhões de regiões com p12 = 10⁻⁵ e 20 milhões com 10⁻⁶. Nada foi reduzido nem extrapolado.

**Escolhas onde o texto deixava margem**

- Prompt 1: as mesmas regiões servem aos dois p12. `faixa_r2` fica vazia em H4.
- Prompt 2: IC da diferença por Bonett-Price, porque o Clopper-Pearson não se aplica a diferença pareada.
- Prompt 3: hipóteses sorteadas direto do prior, o que equivale a pesar e permite IC exato. H0 tem peso 1 antes de normalizar, como no coloc.
- Prompt 4: em (e), 141 variantes (36,3%) sorteadas de novo em cada região, e o ABF usa só as comuns aos dois traços. Em (d), um efeito por traço; com SuSiE real (2.000 regiões), quase igual: 0,0096 em H4 e 0,0839 em H3.

**Não feito:** a simulação completa não rodou nos pacotes R, só a conferência de 90 regiões.
