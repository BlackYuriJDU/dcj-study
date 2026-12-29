# Simulação de métodos: relatório das fases 1 e 2

Simulação de métodos, com dados 100% sintéticos. Nada aqui diz se alguma colocalização publicada neste repositório é verdadeira, nem fala de doença, de gene ou de paciente.
Plano congelado antes de simular: [`PLANO.md`](PLANO.md). Esclarecimentos posteriores: [`ADENDOS.md`](ADENDOS.md). Escrito com assistência de IA (Claude, Anthropic); não revisado por geneticista estatístico.

## Em resumo

1. **O código está coerente com a teoria e com o R.** Quando os efeitos vêm do próprio prior, o PP.H4 do `coloc.abf` é calibrado em todas as faixas com precisão para julgar. As 155 regiões conferidas no R (coloc 5.2.3, susieR 0.14.2) batem.
2. **O critério de falsa colocalização falhou nos dois métodos.** Com duas causais distintas e r² perto de 0,5 entre elas, PP.H4 > 0,9 aparece em até 12,7% das regiões (`coloc.abf`) e 6,8% (`coloc.susie`). O limite era 5%.
   Com r² perto de 0,95 chega a 97,7% e 93,2%: nessa situação PP.H4 alto não separa "mesma causal" de "duas causais em LD alto".
3. **Três verificações simuladas pegam os cinco erros plantados**, mas o alarme falso não foi confirmado: 1 em 100 na versão certa, e o plano só aceitava 0.
   A suíte de testes de então não pegava um dos cinco, o descarte das variantes com alelos trocados.
   Depois, a conferência cega propôs uma verificação que pega os cinco sozinha, com 500 regiões, e ela funcionou no código do repositório. Hoje ela está em `tests/test_bateria_simulada.py`, com 1.000 regiões.
4. **LD de painel (fase 2): 503 pessoas bastam aqui, 100 não.** Com 100 pessoas e eQTL forte, o SuSiE inventa um segundo sinal em 57,2% das regiões, e o total de regiões com PP.H4 > 0,8 quase não muda. É o caso otimista, com painel da mesma população.
5. **n errado (fase 2) quase não muda a resposta.** No pior caso, 1,4% das regiões mudam de classe (PP.H4 > 0,8). O limite era 5%. Amostras de eQTL com centenas de pessoas não foram testadas.

## O que rodou

| Bloco | Tamanho | Tempo (4 núcleos) |
|---|---|---|
| `coloc.abf` na grade de λ | 322 células × 2.000 regiões, 3 valores de p12 | 1 min 48 s |
| `coloc.abf` sob o prior | 1 milhão de regiões | 2 min 22 s |
| SuSiE-RSS + `coloc.susie` | 31 células × 650 regiões, nenhum erro de ajuste | 31 min 34 s |
| Erros plantados: desvio | 19 células × 1.000, mais 600 regiões com SuSiE | 1 min 46 s |
| Erros plantados: detecção e confirmação | 160 mil regiões por estrato, depois 160 mil novas nos estratos usados | 18 min 21 s |
| Conferências da fase 1 (biblioteca sem atalho, R) | 62 e 155 regiões | menos de 1 min |
| S3: LD de painel | 6 células × 650 regiões × 4 matrizes | 38 min |
| S4: n errado | 6 células × 650 regiões, 4 conjuntos de n no SuSiE e 6 no `coloc.abf` | 19 min |
| Conferências da fase 2 (biblioteca sem atalho, R) | 48 e 252 comparações, em 12 e 36 regiões | 1 min |

Nenhuma célula ficou incompleta e nenhum número de repetições mudou. A fase 1 levou 57 min.

λ é o z esperado na variante causal (λ₁ no GWAS, λ₂ no eQTL) e n₂ é o tamanho do eQTL. H3 = causais distintas; H4 = a mesma causal. IC de 95%, Clopper-Pearson.

## S2. Calibração

### Causais distintas (H3): falsa colocalização

**Critério 1 não cumprido nos dois métodos.** Ele exigia o limite superior do IC ≤ 5% em todas as células com r² 0, 0,2 e 0,5.

- `coloc.abf`, p12 = 10⁻⁵: 33 de 150 células falham, todas com r² 0,5. Em 28 delas a própria estimativa passa de 5%; nas outras 5 só o IC passa.
- `coloc.susie`, p12 = 5×10⁻⁶: 2 de 15 falham, as duas com r² 0,5 e λ (6; 6): 6,8% (IC 5,0 a 9,0) com n₂ = 2.156 e 4,0% (2,6 a 5,8) com n₂ = 4.000. Na segunda só o IC passa de 5%.
- Com r² 0 e 0,2, todas as células passam: no máximo 1,2% no `coloc.abf` e 0,2% no `coloc.susie`. Sem sinal ou com sinal num traço só (H0, H1, H2), PP.H4 > 0,8 aparece em no máximo 0,2% das regiões do `coloc.abf`.

Menor e maior P(PP.H4 > 0,9) entre as células do `coloc.abf` (50 por faixa de r²):

| r² entre as causais | p12 = 10⁻⁵ | p12 = 5×10⁻⁶ | p12 = 10⁻⁶ |
|---|---|---|---|
| 0 | 0,0 a 0,1% | 0,0 a 0,1% | 0,0 a 0,0% |
| 0,2 | 0,0 a 1,2% | 0,0 a 0,9% | 0,0 a 0,1% |
| 0,5 | 0,4 a 12,7% | 0,2 a 7,7% | 0,0 a 0,9% |
| 0,8 (fora do critério) | 1,7 a 66,0% | 1,0 a 49,5% | 0,0 a 6,7% |
| 0,95 (fora do critério) | 3,2 a 97,7% | 2,1 a 94,1% | 0,1 a 28,7% |

As taxas de r² 0,8 e 0,95 são limite do método, não erro de código: os dois sinais são quase o mesmo vetor, e o p12 padrão favorece a explicação com uma causal só.
Com p12 = 10⁻⁶ o critério seria cumprido, com perda de poder (abaixo).

![Colocalização falsa por r²](figuras/falsa_colocalizacao.png)

### Mesma causal (H4): poder

Poder adequado (critério 2: limite inferior do IC de P(PP.H4 > 0,8) ≥ 80%) no `coloc.abf`: 18 de 50 células com p12 = 10⁻⁵, 16 com 5×10⁻⁶ e 8 com 10⁻⁶. Com 10⁻⁵ são exatamente as células com os dois λ ≥ 5.
Com λ (4; 4), n₂ = 2.156 e p12 = 10⁻⁵, uma causal comum só passa de 0,8 em 42,6% das regiões. **PP.H4 baixo com sinal fraco não é evidência de causais distintas.**

![Poder do coloc.abf](figuras/poder_abf.png)

### Os dois métodos nos mesmos dados

Com o mesmo p12 (5×10⁻⁶), a diferença em P(PP.H4 > 0,8) é relevante (critério 4) em 10 das 31 células, e em todas o `coloc.susie` dá menos. Isso reduz os acertos e os erros juntos:

| λ₁; λ₂; n₂ | Mesma causal: abf | Mesma causal: susie | r² 0,8: abf | r² 0,8: susie |
|---|---|---|---|---|
| 4; 4; 2.156 | 32,2% | 14,2% | 20,2% | 9,7% |
| 6; 6; 2.156 | 96,0% | 84,9% | 67,2% | 62,0% |
| 8; 8; 2.156 | 99,1% | 98,9% | 39,5% | 39,7% |
| 6; 6; 4.000 | 96,6% | 87,2% | 67,7% | 62,0% |
| 5,78; 14,43; 4.000 | 97,4% | 90,8% | 39,7% | 37,5% |

O motivo provável é que o `coloc.susie` só responde quando os dois traços têm conjunto credível, o que com λ (4; 4) acontece em 15,7% das regiões H4. Com p12 = 10⁻⁶ nenhuma célula difere de forma relevante.
O SuSiE não inventou segundo sinal: dois ou mais conjuntos em no máximo 0,6% das regiões de qualquer célula. Isso vale com o LD verdadeiro; o LD de painel está em S3.
O conjunto credível contém a causal em 90,7% a 99,5% das vezes. As menores coberturas são de λ₂ = 4, só entre as regiões em que algum conjunto passou.

### Efeitos sorteados do próprio prior (controle positivo)

**Critério 3 cumprido.** Com o p12 do cálculo igual ao da mistura, a maior diferença entre PP.H4 médio e fração realmente H4, nas faixas com precisão para julgar, foi 0,040 (limite 0,05). Contando as inconclusivas, chega a 0,061. Das 60 faixas (3 valores de p12, 2 de n₂), 34 têm precisão para julgar; **26 são inconclusivas**, quase todas no meio da escala.

**Com o p12 errado deixa de valer.** Cálculo com 10⁻⁵ e mistura com 10⁻⁶: quando o PP.H4 médio é 0,97 a 0,98, só 82,5% (n₂ = 2.156) e 83,1% (n₂ = 4.000) das regiões têm causal comum. No meio da escala a diferença chega a 0,52.

![Calibração sob o prior](figuras/calibracao_prior.png)

## S1. Erros plantados

Cada erro foi reposto em memória numa cópia do código real; `pipeline/` não foi tocado. "Menor n" é o menor número de regiões por estrato em que a verificação pega o erro com alarme falso aceitável, sem olhar a versão certa.

| Erro | Efeito no PP.H4 com λ (8; 8): mediana em H4; em H3 com r² 0,8 | Pega sozinha (menor n) | Suíte atual (extra) |
|---|---|---|---|
| a: H4 com p1·p2·p12 | −0,99; −0,79 | V5 (25), V2 (100), V3 (200), V7 (400) | 56 testes falham |
| b: √r no lugar de √(1−r) | 0,00; 0,00 | V1 (25), V4 (50), V7 (400) | 47 |
| c: W = 0,0016 nos dois traços | 0,00; +0,12 | V1 (100), V7 (400), V2 (1.600) | 41 |
| d: p12 = 10⁻⁵ no `coloc.susie` | +0,01; +0,07 | V3 (1.600) | 4 |
| e: descarta alelos trocados | 0,00; +0,03 | V6 (50) | **0** |

- **Sinal forte esconde erro.** Com λ (8; 8) e a mesma causal, o erro (b) não muda o PP.H4 em mais de 0,01 em nenhuma de 1.000 regiões. Conferir um PP.H4 publicado de um locus forte não prova que a fórmula está certa.
- **(e) aumenta a falsa colocalização.** No `coloc.susie`, causais distintas com r² 0,8 passam de 0,8 em 68,7% das regiões contra 56,0% na versão certa (λ 6; 6) e em 54,7% contra 38,0% (λ 8; 8), com 150 regiões cada.
- **(d) não é um erro que tenha ocorrido no código.** É a confusão entre os dois p12 padrão registrada em `verificacao/README.md` (pasta 04); não está em `CORRECOES.md`.

**Menor bateria entre V1–V7: V1 + V3 + V6, 1.600 regiões por estrato (9.600 no total).** Quem obriga a tantas regiões é (d), que só V3 vê. Dos 889 subconjuntos avaliados, 26 passam.
Em regiões novas, a bateria pegou os cinco erros em 100 de 100 vezes. A versão certa reprovou **1 vez em 100** (IC até 5,4%, limite 5%), então o critério de alarme falso **não foi confirmado**.
Com 100 baterias o plano só aceitava zero alarmes, o que exige sorte mesmo de uma bateria bem construída (o α nominal somado é 0,6%). Não rodei baterias extras depois de ver isso; seria escolher o tamanho pelo resultado.

![Detecção por verificação](figuras/deteccao_erros.png)

### Extra, depois da conferência cega: uma verificação pega os cinco

A conferência cega propôs uma verificação que não estava no plano, aqui V8: sortear H0 a H4 com 20% cada, com efeitos do próprio prior, corrigir cada PP pelo prior declarado e testar se a soma bate com a verdade em cada hipótese.
Registrei a regra em `ADENDOS.md` e só então a rodei no código do repositório com os erros plantados (`scripts/extra_v8.py`).

| Regiões | Baterias | a | b | c | d | e | Alarme falso (pior das duas versões certas) |
|---|---|---|---|---|---|---|---|
| 200 | 400 | 100,0% | 100,0% | 74,8% | 61,5% | 54,0% | 1,0% |
| 400 | 400 | 100,0% | 100,0% | 98,3% | 97,3% | 93,0% | 0,3% |
| 500 | 320 | 100,0% | 100,0% | 99,7% | 99,4% | 97,8% | 0,6% |
| 800 | 200 | 100,0% | 100,0% | 100,0% | 100,0% | 100,0% | 0,5% |

**Com 500, 800 e 1.000 regiões, a V8 sozinha cumpre os dois critérios do plano** (detecção e alarme falso). Com 1.600 o alarme falso foi 1 em 100, que não confirma nem descarta o limite, o mesmo problema da bateria acima.
Isso não muda o resultado de S1: a V8 foi escolhida depois de ver a proposta e não teve confirmação em regiões separadas. Mas mostra que a nossa "menor bateria" era só a menor entre as sete que imaginei. O erro mais caro para a V8 é (e), não (d).

### Extra, fora do plano: a suíte de testes pegava esses erros?

Rodei `tests/` contra cada erro, em cópias fora do repositório (`scripts/extra_suite.py`; sem os testes desta simulação e sem o que confere a contagem de testes nos READMEs). Quatro eram pegos. **O erro (e) não era**: nenhum teste passava pela inversão de alelos de `no_painel`, corrigida em 23/12/2026. Os números publicados já estavam certos; faltava a proteção.

**A lacuna foi fechada** por [`tests/test_bateria_simulada.py`](../../tests/test_bateria_simulada.py): dois testes instantâneos, (d) e (e), e a V8 com 1.000 regiões e semente fixa (cerca de 2 s). A versão certa passa e os cinco erros reprovam.
A primeira proposta, com V1 + V3 + V6, fica em [`proposta_testes/bateria_minima.py`](proposta_testes/bateria_minima.py) como registro.
O primeiro rascunho dessa proposta não pegava (c), porque o gerador lia W da mesma biblioteca com erro e os dois erravam juntos. Os geradores agora têm o W próprio.

## S3. LD de painel

O SuSiE recebeu os mesmos z com quatro matrizes de LD: a verdadeira e a de painéis simulados com 100, 503 e 2.000 pessoas. São 6 células de 650 regiões, com n₂ = 4.000. Cada matriz é julgada em 12 combinações de célula e traço.

**O painel de 503 pessoas, tamanho usado neste repositório, passa nas 12. O de 100 falha.**

| Painel | Falham no falso segundo sinal | Falham na cobertura | λ (6; 6), eQTL | λ (8; 8), eQTL | λ₂ = 14,43, eQTL | Conjuntos com a causal, λ₂ = 14,43 |
|---|---|---|---|---|---|---|
| LD verdadeiro | 0 | 0 | 0,0 e 0,2% | 0,2 e 0,2% | 0,2 e 0,0% | 98,0 e 98,8% |
| 2.000 | 0 | 0 | 0,0 e 0,2% | 0,3 e 0,0% | 0,8 e 0,3% | 97,4 e 98,5% |
| 503 | 0 | 0 | 0,2 e 0,3% | 0,5 e 0,3% | 2,2 e 2,6% | 95,5 e 96,0% |
| 100 | 7 | 8 | 3,2 e 4,2% | 7,7 e 9,5% | 57,2 e 54,9% | 39,2 e 41,5% |

As colunas de λ dão a fração de regiões com falso segundo sinal (dois ou mais conjuntos, ou falha de ajuste) com a mesma causal e com causais distintas, nessa ordem. O limite superior do IC tinha de ficar em até 5%.

- **O painel de 503 passa com pouca folga no eQTL forte.** Com λ₂ = 14,43 o IC do falso segundo sinal vai até 4,2%. Sinais mais fortes não foram testados.
- **O erro cresce com o sinal e com o painel pequeno**, como o adendo previa (erro perto de λ/√n do painel).
- **O total de regiões com PP.H4 > 0,8 quase não muda.** Nenhuma diferença contra o LD verdadeiro é relevante; a maior é de 1,4 ponto, com 100 pessoas. O painel pequeno estraga os conjuntos credíveis sem dar aviso nesse total.
- **Região a região, muda mais.** Com 100 pessoas, até 33 de 650 regiões trocam de classe (5,1%, eQTL forte e mesma causal), e em 5% das regiões dessa célula o PP.H4 muda cerca de 0,22 ou mais. As trocas nos dois sentidos quase se cancelam no total. Com 503 pessoas são no máximo 9 de 650 (1,4%).
- **O diagnóstico de discordância não resolve.** Nas 14 combinações em que dá para comparar, a chance de `estimar_s_rss` ser maior numa região com falso segundo sinal do que numa sem fica entre 0,47 e 0,68 (0,5 é acaso). Com 503 pessoas, as duas comparações dão 0,50 e 0,47.
- Houve uma única falha em 31.200 ajustes, com 100 pessoas.

**Este é o caso otimista:** o painel vem da mesma distribuição do estudo. Ancestralidade diferente, variantes raras e genótipos reais ficaram de fora. O resultado não é evidência a favor de nenhuma colocalização publicada.

![Efeito do tamanho do painel](figuras/painel_ld.png)

## S4. n errado

Os mesmos dados foram analisados com o n certo e com um n errado por vez. A pergunta é em quantas regiões a classe (PP.H4 > 0,8) muda. São 6 células de 650 regiões, com o LD verdadeiro; λ (4; 4) é um extra declarado antes de rodar.

**O efeito não é relevante em nenhuma das 42 comparações.** Todos os limites superiores do IC ficam abaixo de 5%.

| Método | n errado | Pior caso com λ 6 e 8 | Pior caso com λ 4 (extra) |
|---|---|---|---|
| `coloc.susie` | GWAS: efetivo (12.618) no lugar do total (17.679) | 0,0% | 0,0% |
| `coloc.susie` | eQTL: metade (2.000) | 0,2% | 0,0% |
| `coloc.susie` | eQTL: dobro (8.000) | 0,0% | 0,0% |
| `coloc.abf`, EP reconstruído | GWAS: efetivo, com φ real | 0,3% | 0,6% |
| `coloc.abf`, EP reconstruído | GWAS: total, com φ = 0,5 | 0,2% | 0,8% |
| `coloc.abf`, EP reconstruído | eQTL: metade (2.000) | 0,6% | 0,9% |
| `coloc.abf`, EP reconstruído | eQTL: dobro (8.000) | 0,6% | 1,4% |

- **Com β e erro-padrão publicados, o `coloc.abf` nem recebe o n.** O n só entra quando o erro-padrão é reconstruído a partir de z e da frequência.
- **O tamanho da mudança também é pequeno:** em cada comparação, 95% das regiões mudam menos de 0,06 no PP.H4.
- **Há exceções isoladas.** Em 4 regiões, o n do eQTL fez um conjunto credível aparecer ou sumir, e o PP.H4 do `coloc.susie` mudou em até 0,94.
- **O controle deu certo.** O n efetivo com φ = 0,5, que por álgebra é o uso correto, dá exatamente o mesmo PP.H4.

**Alcance:** o n verdadeiro do eQTL foi sempre 4.000, analisado como 2.000 ou 8.000. Estudos com centenas de pessoas, em que o n pode pesar mais, não foram testados. O n diferente de variante para variante, comum em meta-análise, também não.

![Efeito do n errado](figuras/n_errado.png)

## Conferências

- **R, fase 1:** 155 de 155 regiões com o mesmo número de conjuntos e |Δ PP| ≤ 10⁻⁶ (maior: 3×10⁻⁹).
- **R, fase 2:** 252 de 252 comparações pelo mesmo critério, em 36 regiões analisadas com várias matrizes ou vários n (72 em S3, 72 do SuSiE em S4 e 108 do `coloc.abf`; maior: 5×10⁻⁹).
- **Atalho em NumPy:** 62 de 62 regiões da fase 1 e 48 de 48 comparações da fase 2, refeitas com a biblioteca sem alteração, dão os mesmos conjuntos (maior |Δ|: 4×10⁻⁹).
- **Conferência cega da fase 1:** rodada em 28/12/2026 no Claude Science, com código próprio e sem ver os nossos números. As 133 comparações ficaram dentro da tolerância fixada antes ([`CONCORDANCIA.md`](../../verificacao/CONCORDANCIA.md), pasta 11). Também é IA, da mesma empresa: testa a reprodução dos números, não a escolha das perguntas. A fase 2 não foi conferida às cegas.

## O que isto não permite concluir

- Se uma colocalização real com PP.H4 alto é verdadeira. Isso depende do LD entre as causais possíveis e do p12 verdadeiro, e nenhum dos dois é observado.
- A taxa de falsa colocalização "em geral". Ela depende de λ, r² e p12; aqui há uma região e um LD. As células não são ponderadas por quão comuns são.
- Que um painel de 503 pessoas basta em dados reais. O painel simulado vem da mesma população do estudo.
- Como os métodos se saem com dois sinais por traço, ancestralidade misturada, amostra em comum, eQTL pequeno ou causal fora das variantes analisadas.

O gerador supõe z gaussiano, então os resultados do SuSiE são otimistas.

## O que proponho

1. Ressalvas nos textos: o plano pedia propor uma se o critério 1 falhasse. O manuscrito principal (§4.6 e limitações), a nota STX6 e o artigo do sulfatídeo já dizem que LD alto e p12 pesam no PP.H4. Não vi falta nesses três; os outros textos não foram conferidos um a um.
2. Fase 2: nenhuma ressalva nova é obrigatória pelo plano, porque o painel de 503 passou e o n errado mudou a classe em no máximo 9 de 650 regiões, abaixo do limite de 5%. Sugiro não ler PP.H4 alto como prova de que os conjuntos credíveis estão certos quando o painel é pequeno.

Nenhum número publicado muda por causa destas duas fases. Não apareceu erro em `pipeline/lib/`, por isso não há `ACHADOS_PIPELINE.md`.
