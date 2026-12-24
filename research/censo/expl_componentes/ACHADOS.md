# Achados — exploração 1 do Trilho B (registro local)

Este é o registro local, como nos PRs de dataset. A consolidação em `ACHADOS_NAO_PRE_ESPECIFICADOS.md` e em `IMPACTO.md` fica para o PR de síntese. Rótulo de todos: `hipotese`. Impacto: `achado_exploratorio`. Estado: `candidato`.

## D2-E1-1 — No bulk, o componente down não se separa do proxy neuronal nem da complexidade

- **Fonte:** `resultados/resultados.json` → `B.q2`, `B.q3`. Entradas: `GSE214373/dados/GSE214373_raw_counts.csv.gz` (sha256 conferido pelo script desta exploração, emenda B).
- **O que diz:**
  - Spearman entre o componente down e o proxy de neurônio: ρ = 0,974. Entre o down e a complexidade: ρ = 0,701.
  - O coeficiente de grupo no down cai de −1,466 para −0,201 com o proxy de neurônio e para −0,427 com a complexidade.
- **Alcance:** o sinal down do PR 2 pode refletir, ao menos em parte, o proxy de marcadores neuronais e o número de genes detectados. O ajuste pelo proxy neuronal pode remover o próprio efeito da doença (sobreajuste).
- **Teste:** `test_q2_q3_bulk`.

## D2-E1-2 — Nos núcleos, o escore não depende de um doador só; o proxy neuronal não explica sozinho o componente down, mas a diferença do down não é detectada após o ajuste pela complexidade nem ao retirar 51446, 52935 ou 56943

- **Fonte:** `resultados/resultados.json` → `S.q1`, `S.q2`, `S.q3`. Entrada: `GSE214374/dados/GSE214374_pseudobulk_contagens.tsv.gz`.
- **O que diz:**
  - Sem 53846, o escore fica em +0,586 [0,034; 1,138]. Deixando qualquer doador de fora, o limite inferior do IC fica entre 0,032 e 0,231.
  - Com o proxy de neurônio, o coeficiente do down fica em −0,348 [−0,608; −0,089]; com a complexidade, em −0,366 [−0,913; 0,181].
  - O componente down sozinho é menos estável: o IC passa a incluir 0 ao retirar 51446, 52935 ou 56943.
  - MDE (emenda C): 1,325 DP na diferença do escore; 1,527 DP residual no coeficiente do down ajustado pela complexidade.
- **Alcance:** a concordância do PR 3b não depende só de 53846, mas a margem é estreita. Este achado não reclassifica o primário.
- **Teste:** `test_q1_regra_de_leitura`, `test_q1_down_s_instavel`, `test_q2_q3_snrna`, `test_emenda_c_mde`.

## D2-E1-3 — 56093 é o doador que mais muda a concordância dos componentes entre os ensaios (D2-3)

- **Fonte:** `resultados/resultados.json` → `q4`.
- **O que diz:** nos 14 doadores em comum, a correlação de Pearson entre bulk e núcleos vai, sem 56093, de −0,148 para 0,544 no componente up e de 0,473 para 0,868 no down. O escore (extensão não pré-especificada, emenda D) vai de 0,937 para 0,952. Retirando cada doador (extensão não pré-especificada, emenda C), nenhum outro doador aumenta as correlações dos componentes em mais de 0,027; retirar 53846 baixa a do down em 0,217.
- **IC (emenda D):** os IC com e sem 56093 se sobrepõem; a mudança é descrição, não teste.
- **Alcance:** é coerente com o D1-2 do PR 2, a biblioteca atípica de 56093. Não mostra que essa amostra deva ser excluída.
- **Teste:** `test_q4_ensaios`, `test_q4_56093_o_que_mais_muda`.
