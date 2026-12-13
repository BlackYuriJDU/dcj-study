# 02 · SuSiE-RSS, coloc.susie e poder para um 2º sinal (STX6 × KIAA1614)

LD de referência: correlação das dosagens de 503 europeus do 1000G. Ficaram 388 das 390 variantes; faltam 181023605 C>T e 181042659 G>T. As frequências batem com a coluna `maf` (diferença máxima de 0,03). Note que `maf` é a frequência do alelo menor, não do `alt`.

## Prompt 1 · fine-mapping (`p1_conjuntos_crediveis_susie.csv`, `p1_diagnostico_LD_lambda_kriging.csv`)

Parâmetros: SuSiE-RSS com L = 10, cobertura de 95% e pureza mínima |r| ≥ 0,5.

- **n da meta-eQTL:** usei 2.156, o da metadata. O n implícito pelos erros-padrão é maior (cerca de 4.000 para STX6 e 3.300 para KIAA1614). Isso é compatível com expressão normalizada (sdY < 1) e com GTEx DLPFC e GTEx cerebelo, que vêm dos mesmos doadores e entram como se fossem independentes. O número de conjuntos credíveis não mudou com n = 1.000 nem com n = 4.000.
- **GWAS:** 1 conjunto credível com 22 variantes e pureza mínima de 0,98. A variante de maior posterior é 180961245 G>A (PIP 0,06; p = 7,5e-9).
- **STX6:** 1 conjunto credível com 18 variantes e pureza mínima de 0,99. A variante de maior posterior é 180951692 A>G (PIP 0,11; p = 3,4e-47).
- **KIAA1614:** 4 conjuntos credíveis. Um deles (L2) tem uma única variante, 180903558, com PIP de 0,96, mas com z marginal de 1,0 (p = 0,31).
- **Lambda (estimate_s_rss):** 0,004 no GWAS, 0,095 no STX6 e 0,061 no KIAA1614. A meta-eQTL inclui coortes não europeias, o que explica o valor maior. O diagnóstico de kriging não marcou nenhuma variante (logLR > 2 e |z| > 2), então não há sinal de alelo trocado.
- **Possível artefato:** o L2 do KIAA1614 provavelmente é artefato do LD de referência. Ele existe só para cancelar o efeito do sinal L1 (r = −0,50 com o L1, que tem z = 9,3). Se o LD real da amostra do eQTL for mais fraco, esse "segundo sinal" desaparece.

## Prompt 2 · colocalização (`p2_coloc_susie_e_abf_robustez.csv`)

| Par | p12 = 5e-6 | 1e-5 | 1e-6 |
|---|---|---|---|
| GWAS × STX6 (coloc.susie, um único par) | H4 0,960 | 0,980 | 0,827 |
| GWAS × STX6 (coloc.abf) | H4 0,960 | 0,980 | 0,828 |
| GWAS × KIAA1614 (4 pares coloc.susie) | H3 0,91–1,00; H4 ≤ 0,01 | idem | idem |

Robustez: os resultados não mudam ao tirar as 59 variantes palindrômicas, ao usar só as variantes com n_datasets = 5, nem com n_eQTL = 1.000. O coloc.abf não depende do N quando se dão beta e varbeta.

**Conclusão:** nestes dados, o gene que compartilha a variante causal com o risco de sCJD é a **STX6** (e não a KIAA1614). O resultado não identifica a variante causal: o conjunto credível tem cerca de 20 variantes. Também não prova causalidade nem que o cérebro seja o tecido relevante, e depende de um LD europeu aplicado a uma meta-eQTL mista.

## Prompt 3 · poder para um 2º sinal (`p3_poder_segundo_sinal.csv`, `p3_simulacoes_individuais.csv`)

Desenho da simulação:
- **Modelo:** z ~ N(R·λ, R), com λ_líder = −5,78 (o z observado) e um 2º sinal sorteado entre as 305 variantes com r² < 0,2 com o líder, com sinal ±.
- **Repetições:** 200 por cenário.
- **SuSiE-RSS:** n = 17.679.
- **Detecção:** um conjunto credível que contenha a variante simulada e não contenha o líder.
- **"R bootstrap":** o ajuste usa o LD de uma reamostragem das 503 pessoas.

| z marginal do 2º | poder (R do painel) | IC 95% | poder (R bootstrap) | IC 95% |
|---|---|---|---|---|
| 3 | 0,19 | 0,14–0,25 | 0,15 | 0,10–0,21 |
| 4 | 0,38 | 0,31–0,45 | 0,40 | 0,33–0,47 |
| 5 | 0,60 | 0,53–0,67 | 0,65 | 0,57–0,71 |
| 6 | 0,84 | 0,78–0,89 | 0,82 | 0,75–0,87 |
| falso 2º sinal (só 1 sinal) | 0,000 | 0,00–0,02 | 0,005 | 0,00–0,03 |

**Conclusão:** só a partir de z ≈ 6 o 2º sinal é detectado com folga (cerca de 80%). Com z entre 4 e 5, ele passa despercebido na metade das vezes ou mais. A taxa de falsos 2os sinais é baixa, mas o bootstrap das mesmas 503 pessoas subestima a diferença real entre o painel e a amostra do GWAS, então a taxa real tende a ser maior.

Limites: o conjunto credível do líder conteve a variante líder em cerca de 85–93% das simulações (coluna `lead_encontrado`).

---

_Nota do repositório (dezembro de 2026): a tabela de poder acima usa uma regra de detecção que não exige o líder no ajuste. Com a regra estrita, o poder com o LD do painel é 18,5%, 33,5%, 55,5% e 74,5% para z = 3, 4, 5 e 6. Ver `verificacao/README.md` e `verificacao/CONCORDANCIA.md`. O texto acima foi mantido como devolvido._
