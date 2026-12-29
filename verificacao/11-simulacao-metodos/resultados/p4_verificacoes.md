# Prompt 4.2: verificações que pegam os cinco erros

Nenhuma compara com a versão certa. Todas usam só a verdade da simulação: priors declarados, hipótese sorteada, causal e número de variantes. "Regiões" é o menor número testado que reprova a versão errada em pelo menos 95% das vezes, com alarme falso perto de 1% na versão certa. "Não" quer dizer que a verificação não pega o erro.

| verificação | a | b | c | d | e |
|---|---|---|---|---|---|
| V1. H4 fácil (λ = 8, 8) dá PP.H4 > 0,5 | 1 | não | não | não | não |
| V2. H3 fácil (r² < 0,01, λ = 8, 8) dá PP.H4 < 0,5 | não | não | não | não | não |
| V3. Região sem informação devolve o prior | 1 | 1 | não | 1 | 1 |
| **V4. Calibração em desenho equilibrado** | **15** | **50** | **400** | **400** | **500** |
| V5. Calibração do PP.H4 na mistura natural (aprox.) | 5 mil | 160 | 7 mil | 16 mil | 125 mil |
| V6. Variantes analisadas = variantes simuladas | não | não | não | não | 1 |
| V7. Média de 1/BF na causal = 1 | não | 10 | 30 | não | não |

## Menor conjunto

**Em número de verificações: uma, a V4, com 500 regiões.** Nesse tamanho, cada erro é reprovado em pelo menos 97% dos blocos, e os cinco juntos em 96,1% (2.000 blocos disjuntos). Alarme falso da versão certa: 1,1%. Com 1.000 regiões, os cinco foram pegos em todos os 1.000 blocos.

**Em número de regiões: duas verificações, V3 + V7, com 1 + 100 regiões.** V3 pega (a), (b), (d) e (e); V7 pega (c) e confirma (b). A V7 já tem poder com 30 regiões, mas aí o alarme falso é 4,2%; com 100, cai para 2,1%.

**Recomendação (opinião):** rodar V3 sempre, porque é imediata e aponta a causa, e V4 com 1.000 regiões antes de publicar. V1 e V2, as mais intuitivas, deixam passar quatro dos cinco erros.

## Como fazer cada uma

- **V3.** Dê z = 0 em todas as variantes e erro-padrão enorme (10⁶ vezes o normal). Sem informação, PP.H0 a PP.H4 têm de ser iguais aos priors declarados para 388 variantes (tolerância de 1%). Resultado, PP.H4 dividido pelo prior: certa 1,000; (a) ~0; (b) ~0; (c) 1,000; (d) 1,996; (e) 0,655. No (d), é preciso chamar a etapa de colocalização direto, porque o SuSiE não forma conjunto credível sem sinal.
- **V4.** Sorteie H0 a H4 com 20% cada e efeitos do prior. Multiplique cada PP por 0,2 / prior declarado e normalize. Para cada hipótese, a soma de (indicador − PP) dividida pela raiz da soma de PP(1 − PP) tem de ficar entre ±3,09 (alfa de 1%, Bonferroni para cinco testes). Com 1 milhão de regiões, a versão certa ficou com |z| de no máximo 0,47.
- **V5.** Igual à V4, sem equilibrar e só para H4. Pouco eficiente, porque H4 é 0,36% da mistura. Regiões por aproximação normal.
- **V6.** Conte as variantes que entram no cálculo: 247 em vez de 388 no erro (e). Vale por construção; não foi simulada.
- **V7.** Em regiões com associação e efeito sorteado do prior, a média de 1/BF na causal é 1. Resultado no traço 1: certa 1,001; (b) 0,242; (c) 0,439. Prefira 1/BF a BF: sob H0 a média do BF também é 1, mas a variância é infinita quando r > 1/2.

## Limites

- O alarme falso da V4 parecia subir para 9% com 24.000 regiões na primeira tentativa. Era efeito de reamostrar uma reserva de só 60.000. Refiz com 1 milhão de regiões novas em blocos disjuntos, e os números acima da V4 e da V7 vêm daí.
- Os tamanhos valem para este painel, n₂ = 4.000 e estes erros. Erros menores pedem mais regiões.
- V3 não pega erro no W, e V7 não pega erro de prior nem de variantes perdidas.
