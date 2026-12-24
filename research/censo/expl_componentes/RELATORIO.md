# Exploração 1 do Trilho B — de onde vem o sinal dos componentes up e down

Plano: [`PLANO.md`](PLANO.md) (sha256 `5d0fb1c85f21bbabe621baff24b51954d7e3c0774cc66d34a7d721d08c6c6c8c`, commit `4cfeb1a`, antes de qualquer cálculo). Rótulo de tudo: `hipotese`.

## Desvio declarado

### Desvio 1 (2026-12-15) — plano commitado e publicado, mas não mesclado antes da análise

O prompt mestre do censo pede, no Trilho B, um plano "pré-registrado e mesclado antes de qualquer análise". Aqui o plano foi commitado e enviado ao GitHub sozinho (`4cfeb1a`, primeiro commit do ramo `censo/expl-componentes`), e o script só veio depois (`9a0054f`), mas o plano **não** foi mesclado na `main` antes da análise.

- A ordem fica provada pelo histórico do ramo publicado. A `main` não guarda essa prova.
- O plano não mudou depois do commit: o sha256 é conferido pelo script e pelo teste.
- Refazer a análise depois de mesclar o plano não desfaria a exposição aos resultados, por isso não foi refeita.
- A decisão de aceitar este desvio fica com o mantenedor, junto com o merge (exceção E4).
- O desvio foi percebido e declarado **depois** dos resultados, ao reler a regra do Trilho B.

## Emendas

### Emenda A (2026-12-15) — MQO sem o MDE

Feita antes de ver qualquer resultado da Q2 ou da Q3. A primeira execução parou dentro de `ols_grupo` (script do PR 2): a função sempre calcula o MDE do coeficiente, e esse cálculo falha (`brentq` recebe NaN em 6 DP). A falha depende só do desenho. Com X = [1, grupo], ela ocorre nos dois conjuntos (5 × 9 e 10 × 10), conferido sem a resposta. O MDE do coeficiente não é saída deste plano.

Mudança: a Q2 e a Q3 usam `mqo_grupo`, uma função local com as mesmas fórmulas de `ols_grupo` (coeficiente, IC 95% por t com gl = n − p, p bilateral), sem o MDE. O teste confere que `mqo_grupo` e `ols_grupo` dão o mesmo coeficiente, IC e p no desenho da S2 do PR 3b (escore ~ grupo + sexo + idade), em que `ols_grupo` funciona. O script do PR 2 não foi alterado.

Até esta emenda já tinham rodado sem erro, mas sem nenhum valor impresso ou gravado: a conferência de reprodução (componentes e escores dos PRs 2 e 3b) e a Q1 do conjunto B.

Nota: a frase sobre o teste foi editada depois dos resultados, só para nomear o desenho usado (S2 do PR 3b). Nenhuma decisão mudou.

### Emenda B (2026-12-15, depois dos resultados) — sha256 das matrizes de contagem

O plano diz que os sha256 das entradas são os "que os scripts dos PRs 2 e 3b já conferem". A revisão independente mostrou que esses scripts não conferem o sha256 das matrizes de contagem (`GSE214373_raw_counts.csv.gz` e `GSE214374_pseudobulk_contagens.tsv.gz`). O script passa a conferir as duas: a primeira pelo valor do `GSE214373/dados/MANIFESTO.tsv`, a segunda pelo arquivo versionado na `main` em `f81c3d4`. É só uma verificação de entrada; nenhum número muda.

### Emenda C (2026-12-15, depois dos resultados e da segunda revisão independente) — MDE, limites superiores e Q4 por doador

A segunda revisão §4 apontou três lacunas, corrigidas aqui sem mudar nenhum número já escrito:

1. **MDE.** O protocolo (§3.6) pede o MDE de todo resultado, e o relatório não o trazia. O script passa a gravar:
   - na Q1, o MDE da diferença de Welch em d de Cohen (poder 80%, α 0,05 bilateral), pela função `mde` do PR 2, com o n real e com um doador a menos;
   - na Q2 e na Q3, o MDE do coeficiente de grupo do MQO em DP residual, antes e depois do ajuste, por `mde_coef`. Esta função usa a mesma fórmula de `mde_coef_ols` do PR 2, mas a busca começa com limite superior de 1 DP e dobra até o poder passar de 80%. O limite fixo de 6 DP era o ponto em que a função do PR 2 recebia NaN (emenda A). Portanto a frase "O MDE do coeficiente não é saída deste plano", na emenda A, deixa de valer.
2. **Limites superiores na Q1.** O script passa a gravar também a faixa dos limites superiores do IC ao deixar um doador de fora, que é o lado informativo para um efeito negativo.
3. **Q4 retirando cada doador.** Esta análise **não está no plano**, que pede só "com todos os 14 e sem 56093". Ela foi feita depois dos resultados e da primeira revisão e, até esta emenda, existia só no teste. Agora é declarada como extensão não pré-especificada, e o script grava a mudança do Pearson ao retirar cada doador (`q4.<componente>.retira_um_delta_pearson`).

### Emenda D (2026-12-17, depois dos resultados e da terceira revisão independente) — escore na Q4 e IC das correlações

A terceira revisão §4 apontou duas lacunas, corrigidas sem mudar nenhum número já escrito:

1. **Escore na Q4.** O plano pede na Q4 o cálculo só para os componentes up e down; cita o r = 0,937 do escore apenas como contexto (PR 3b). A linha `escore` da tabela da Q4 **não está no plano**, e o valor sem 56093 é novo. Ela já estava no script desde `9a0054f`, antes de qualquer resultado, mas não tinha sido declarada. Fica declarada aqui como extensão não pré-especificada, só descritiva.
2. **IC e MDE das correlações.** As correlações da Q2, da Q3 e da Q4 não tinham IC nem MDE. O script passa a gravar o IC 95% por Fisher z, com EP = sqrt(1/(n − 3)) para Pearson e sqrt(1,06/(n − 3)) para Spearman (Fieller, Hartley e Pearson, 1957). Grava também o MDE, o |r| detectável com poder de 80% e α 0,05 bilateral, pelo mesmo EP. A tabela está em "Correlações: IC 95% e MDE".

## Execução

`.venv/bin/python -I research/censo/expl_componentes/scripts/analise.py`. O script lê só arquivos versionados e grava `resultados/resultados.json`. Ele foi rodado pela primeira vez depois do commit `9a0054f` (script e emenda A). A emenda B acrescentou só conferências de sha256, e o `resultados.json` ficou byte-idêntico. A emenda C acrescentou campos novos (MDE, limites superiores, Q4 por doador), e todos os valores que já existiam ficaram iguais. A emenda D também só acrescentou campos (IC e MDE das correlações).

O teste `tests/test_censo_expl_componentes.py` recalcula tudo e confere os números deste relatório.

**Reprodução, condição de parada do plano.** Os componentes up e down e o escore de cada doador reproduzem os gravados nos `resultados.json` dos PRs 2 e 3b (tolerância 1e-9). Não houve parada.

B = GSE214373 (bulk; 5 sCJD × 9 controles). S = GSE214374 (pseudobulk de snRNA-seq; 10 × 10 post-mortem). Diferenças em z, sCJD − controle. IC 95% de Welch na Q1; IC 95% do MQO na Q2 e na Q3. Os p-valores são descritivos.

## Q1 — um doador só

| Conjunto | Medida | Todos | Sem 53846 | Deixando 1 de fora: diferença | Deixando 1 de fora: limite inferior do IC | Deixando 1 de fora: limite superior do IC |
|---|---|---|---|---|---|---|
| B | escore | +0,857 [−0,044; 1,759] | +0,566 [−0,047; 1,180] | 0,566 a 1,049 | −0,451 a 0,054 | 1,180 a 2,169 |
| B | up | −0,608 [−2,360; 1,143] | −0,784 [−3,267; 1,698] | −0,877 a 0,011 | −3,267 a −0,509 | 0,531 a 1,894 |
| B | down | −1,466 [−2,807; −0,125] | −1,351 [−3,269; 0,568] | −1,685 a −1,038 | −3,490 a −1,952 | −0,190 a 0,568 |
| S | escore | +0,720 [0,137; 1,303] | +0,586 [0,034; 1,138] | 0,586 a 0,824 | 0,032 a 0,231 | 1,138 a 1,417 |
| S | up | +0,165 [−0,197; 0,527] | +0,223 [−0,145; 0,590] | 0,075 a 0,240 | −0,255 a −0,098 | 0,400 a 0,590 |
| S | down | −0,555 [−1,062; −0,049] | −0,363 [−0,660; −0,067] | −0,617 a −0,363 | −1,162 a −0,660 | −0,116 a 0,044 |

**Leitura pela regra do plano (só S):** a concordância do PR 3b não depende só de 53846. Sem ele, o IC do escore vai de 0,034 a 1,138 e não inclui 0. O mesmo vale ao retirar qualquer outro doador: o menor limite inferior do IC é 0,032. A margem é estreita. 53846 é o doador que mais move a diferença do escore nos dois conjuntos; em S, retirar 52935 move quase o mesmo.

O componente down sozinho é menos estável em S. Seu IC exclui 0 com todos os doadores e sem 53846, mas passa a incluir 0 ao retirar 51446, 52935 ou 56943 (limites superiores 0,018; 0,044; 0,024). O plano pedia só o limite inferior; para um efeito negativo, o lado que informa é o superior (coluna acrescentada pela emenda C). Em B, só descritivo, o IC do down passa a incluir 0 ao retirar 53846, 54466, 54580 ou 56720.

**MDE (emenda C).** Com poder de 80% e α 0,05 bilateral, o MDE da diferença é de 1,703 DP em B (5 × 9) e 1,325 DP em S (10 × 10). Com um doador a menos, sobe para 1,850 DP em B (sem um sCJD) e 1,366 DP em S.

## Q2 — complexidade de biblioteca

Complexidade = número de genes com contagem > 0 na coluna do doador.

| Conjunto | Spearman (down × complexidade) | Coeficiente de grupo no down, sem ajuste | Com ajuste pela complexidade | Depois / antes |
|---|---|---|---|---|
| B | ρ = 0,701 (p = 0,005; n = 14) | −1,466 [−2,283; −0,648] | −0,427 [−1,284; 0,430] | 0,29 |
| S | ρ = 0,677 (p = 0,001; n = 20) | −0,555 [−1,045; −0,065] | −0,366 [−0,913; 0,181] | 0,66 |

**Leitura pela regra do plano:**
- **B:** o componente down não se separa da complexidade nestes dados. O coeficiente cai a menos da metade.
- **S:** a complexidade não explica sozinha o componente down. O coeficiente fica em 0,66 do original, mas o IC passa a incluir 0.

Nenhuma das duas leituras é causal. Com 14 e 20 doadores, o poder é baixo. O MDE do coeficiente de grupo (emenda C), em DP residual, é de 1,703 sem ajuste e 2,530 com a complexidade em B; em S, 1,325 e 1,527.

## Q3 — composição (proxies por marcadores)

Os 5 marcadores de neurônio, micróglia e oligodendrócito foram mapeados nos dois conjuntos. Em astrócito, ALDH1L1 está na assinatura congelada e saiu, pela regra do plano; ficaram 4 marcadores. Nenhum tipo ficou com menos de 3.

| Conjunto | Spearman down × neurônio | × astrócito | × micróglia | × oligodendrócito |
|---|---|---|---|---|
| B | ρ = 0,974 (p < 0,001) | −0,103 (p = 0,725) | 0,345 (p = 0,227) | 0,446 (p = 0,110) |
| S | ρ = 0,472 (p = 0,036) | −0,495 (p = 0,027) | 0,023 (p = 0,925) | 0,212 (p = 0,369) |

| Conjunto | Coeficiente de grupo no down, sem ajuste | Com ajuste pelo proxy de neurônio | Depois / antes |
|---|---|---|---|
| B | −1,466 [−2,283; −0,648] | −0,201 [−0,499; 0,097] | 0,14 |
| S | −0,555 [−1,045; −0,065] | −0,348 [−0,608; −0,089] | 0,63 |

**Leitura pela regra do plano:**
- **B:** o componente down não se separa do proxy de neurônio nestes dados. No bulk, o down e o proxy de neurônio quase coincidem na ordenação dos doadores (ρ = 0,974).
- **S:** o proxy de neurônio não explica sozinho o componente down. O coeficiente fica em 0,63 do original e o IC continua excluindo 0.

Com 14 e 20 doadores, o poder para detectar mudança no coeficiente é baixo, como na Q2. O MDE do coeficiente de grupo com o proxy de neurônio (emenda C), em DP residual, é de 2,433 em B e 1,368 em S.

**Ressalva do plano:** perda neuronal faz parte da doença. Ajustar pelo proxy de neurônio pode remover o próprio efeito da doença, e por isso este resultado não diz se o componente down "é" composição.

## Q4 — os dois ensaios nos 14 doadores em comum (D2-3)

| Medida | Pearson, todos | Pearson, sem 56093 | Spearman, todos | Spearman, sem 56093 |
|---|---|---|---|---|
| up | −0,148 | 0,544 | 0,262 | 0,462 |
| down | 0,473 | 0,868 | 0,631 | 0,698 |
| escore (extensão, emenda D) | 0,937 | 0,952 | 0,886 | 0,918 |

Extensão não pré-especificada (emenda C), só descritiva: 56093 é o doador cuja retirada mais muda a correlação de Pearson, +0,691 no up e +0,395 no down. Nenhum outro doador aumenta qualquer das duas em mais de 0,027. Alguns a reduzem: retirar 53846 baixa a do down em 0,217, e retirar 67104 baixa a do up em 0,126.

Com os 14 doadores, a concordância entre ensaios é bem maior no escore do que em cada componente. Sem 56093, a correlação de Pearson do up sobe de −0,148 para 0,544, e a do down sobe de 0,473 para 0,868. A amostra bulk de 56093 é a que tem 62,3% das contagens em 3 loci (D1-2 do PR 2).

## Correlações: IC 95% e MDE (emenda D)

IC 95% por Fisher z; MDE = |r| detectável com poder de 80% e α 0,05 bilateral, com o n real.

| Correlação | Conjunto | n | r ou ρ [IC 95%] | MDE |
|---|---|---|---|---|
| Q2: Spearman down × complexidade | B | 14 | 0,701 [0,255; 0,901] | 0,701 |
| Q2: Spearman down × complexidade | S | 20 | 0,677 [0,322; 0,865] | 0,604 |
| Q3: Spearman down × neurônio | B | 14 | 0,974 [0,914; 0,992] | 0,701 |
| Q3: Spearman down × astrócito | B | 14 | −0,103 [−0,612; 0,466] | 0,701 |
| Q3: Spearman down × micróglia | B | 14 | 0,345 [−0,244; 0,748] | 0,701 |
| Q3: Spearman down × oligodendrócito | B | 14 | 0,446 [−0,128; 0,796] | 0,701 |
| Q3: Spearman down × neurônio | S | 20 | 0,472 [0,023; 0,763] | 0,604 |
| Q3: Spearman down × astrócito | S | 20 | −0,495 [−0,775; −0,053] | 0,604 |
| Q3: Spearman down × micróglia | S | 20 | 0,023 [−0,436; 0,471] | 0,604 |
| Q3: Spearman down × oligodendrócito | S | 20 | 0,212 [−0,267; 0,607] | 0,604 |
| Q4: Pearson bulk × núcleos, up, todos | B × S | 14 | −0,148 [−0,629; 0,416] | 0,688 |
| Q4: Spearman bulk × núcleos, up, todos | B × S | 14 | 0,262 [−0,328; 0,705] | 0,701 |
| Q4: Pearson bulk × núcleos, up, sem 56093 | B × S | 13 | 0,544 [−0,011; 0,842] | 0,709 |
| Q4: Spearman bulk × núcleos, up, sem 56093 | B × S | 13 | 0,462 [−0,138; 0,814] | 0,722 |
| Q4: Pearson bulk × núcleos, down, todos | B × S | 14 | 0,473 [−0,076; 0,802] | 0,688 |
| Q4: Spearman bulk × núcleos, down, todos | B × S | 14 | 0,631 [0,133; 0,874] | 0,701 |
| Q4: Pearson bulk × núcleos, down, sem 56093 | B × S | 13 | 0,868 [0,609; 0,960] | 0,709 |
| Q4: Spearman bulk × núcleos, down, sem 56093 | B × S | 13 | 0,698 [0,221; 0,905] | 0,722 |
| Q4: Pearson bulk × núcleos, escore, todos | B × S | 14 | 0,937 [0,807; 0,980] | 0,688 |
| Q4: Spearman bulk × núcleos, escore, todos | B × S | 14 | 0,886 [0,660; 0,965] | 0,701 |
| Q4: Pearson bulk × núcleos, escore, sem 56093 | B × S | 13 | 0,952 [0,843; 0,986] | 0,709 |
| Q4: Spearman bulk × núcleos, escore, sem 56093 | B × S | 13 | 0,918 [0,733; 0,976] | 0,722 |

Os IC são largos. Na Q4, os IC com e sem 56093 se sobrepõem em todos os componentes; a mudança ao retirar 56093 é descrição, não teste.

## O que isto sugere (hipótese, não confirmação)

1. **No bulk (GSE214373),** pela regra do plano (razão ≤ 0,5), o componente down não se separa do proxy de marcadores neuronais nem do número de genes detectados. O sinal do PR 2 pode refletir, ao menos em parte, essas duas grandezas.
2. **Nos núcleos (GSE214374),** o componente down está menos ligado ao proxy de neurônio do que no bulk (ρ = 0,472 contra 0,974). Com a complexidade, as estimativas são próximas nos dois conjuntos (ρ = 0,677 [0,322; 0,865] contra 0,701 [0,255; 0,901]), e os IC se sobrepõem.
   - A diferença entre grupos continua com o IC excluindo 0 depois do ajuste pelo proxy de neurônio.
   - Depois do ajuste pela complexidade, a diferença não é detectada: o IC inclui 0 (MDE do coeficiente = 1,527 DP residual).
   - O IC também passa a incluir 0 ao retirar 51446, 52935 ou 56943.
   - O escore inteiro (up − down) mantém o IC acima de 0 com qualquer doador retirado.
3. **Entre ensaios,** o doador 56093 é o que mais muda a concordância dos componentes. Os escores (extensão, emenda D) concordam com ou sem ele.

**O que isto não diz:**
- Não diz que a assinatura mede perda neuronal, nem que a doença atua pelos genes down.
- Não reclassifica os primários dos PRs 2 e 3b.
- Não mostra que algum doador deva ser excluído.

## Limites

- n pequeno: 5 × 9 em B e 10 × 10 em S.
- Os proxies de composição são médias de cinco marcadores canônicos (quatro em astrócito), não deconvolução. A complexidade é só o número de genes detectados.
- **Covariáveis ausentes dos modelos:** idade, PMI e sexo. Em S, idade e grupo quase se separam (AUC 0,91, PR 3b), e nenhum modelo daqui ajusta por idade.
- **Plataforma e tecido:** B é RNA-seq de tecido (córtex frontal); S é snRNA-seq Parse Evercode do mesmo córtex, em pseudobulk por doador. A assinatura vem de outra série (GSE124571): o mesmo tipo de tecido (córtex frontal), outros doadores e outra plataforma (microarranjo WG-DASL, GPL14951).
- Os dois conjuntos compartilham 14 doadores e não são independentes.
