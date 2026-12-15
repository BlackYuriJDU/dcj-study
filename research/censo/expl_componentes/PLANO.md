# Plano — exploração 1 do Trilho B: de onde vem o sinal dos componentes up e down

Escrito em 2026-12-15, **antes de qualquer cálculo novo**. Este é o primeiro commit do ramo `censo/expl-componentes` e não terá nenhum código de análise junto. Mudanças depois dele entram só como emenda datada no `RELATORIO.md`, feita antes de ver o resultado afetado.

| Campo | Valor |
|---|---|
| Trilho | B, nível D2 (PROTOCOLO §5). Vaga 1 de 3 |
| Origem | D2-1 do PR 2 (`GSE214373/ACHADOS.md`) e D2-1 e D2-3 do PR 3b (`GSE214374/ACHADOS.md`). As duas ideias tratam da mesma pergunta e por isso ficam num PR só |
| Rótulo de tudo | `hipotese` / impacto `achado_exploratorio`. Nada aqui confirma ou refuta o primário dos PRs 2 e 3b, que ficam como estão |
| Unidade | Doador |
| Entradas | Só arquivos versionados: contagens brutas do GSE214373 e pseudobulk do GSE214374, com os sha256 que os scripts dos PRs 2 e 3b já conferem; assinatura congelada do PR 1; `gene_info` do PR 2; manifesto do GSE214374. Nenhum download |
| Funções | Mapeamento, `log2(CPM+1)`, z por gene, escore, Welch, permutação e MQO **importados sem alteração** dos scripts dos PRs 2 e 3b, com sha256 fixado |

## exposicao_previa

O auditor já viu, nos PRs 2 e 3b:

1. Primário do PR 2 não detectado (Δ = +0,857, IC [−0,044; 1,759]); do PR 3b "concorda" (Δ = +0,720, IC [0,137; 1,303]).
2. Nos dois, o sinal vem sobretudo do componente down. No PR 3b o down responde por +0,555 dos +0,720.
3. Componentes por doador já publicados nos `resultados.json`: o down de 53846 no snRNA-seq é −2,004; o escore bulk de 53846 é o maior do PR 2 (1,716), e essa amostra tem a menor correlação mediana com as demais (D1-2 do PR 2). O up de 56093 vale −2,870 no bulk e +0,328 no snRNA-seq.
4. A complexidade de biblioteca é menor nos sCJD no PR 2 (D1-2) e no PR 3b (D1-3).

**Não foram calculados** até este commit: nenhum leave-one-out, nenhuma correlação entre componente e complexidade, nenhum marcador de tipo celular, nenhuma correlação entre ensaios por componente.

## Definições fixadas agora

- **Conjuntos.** B = GSE214373 (bulk; 5 sCJD × 9 controles). S = GSE214374 (pseudobulk de snRNA-seq; 10 × 10 post-mortem; biópsias fora). Comum = os 14 doadores dos dois.
- **Componentes por doador.** `up` = média dos z dos genes up; `down` = média dos z dos genes down; escore = up − down. Calculados exatamente como nos PRs 2 e 3b (z sobre os doadores do próprio conjunto). Antes de qualquer análise, o script confere que reproduz os componentes e os escores gravados nos `resultados.json` dos PRs 2 e 3b, com tolerância 1e-9. Se não reproduzir, para.
- **Complexidade.** Número de genes com contagem > 0 na coluna do doador, na mesma matriz usada pelo escore (contagens brutas em B, pseudobulk em S).
- **Marcadores de tipo celular** (escolhidos agora; cinco genes canônicos por tipo):
  - neurônio: SNAP25, SYT1, RBFOX3, SLC17A7, GAD1;
  - astrócito: GFAP, AQP4, SLC1A2, ALDH1L1, GJA1;
  - micróglia: P2RY12, CX3CR1, CSF1R, C1QA, AIF1;
  - oligodendrócito: MBP, PLP1, MOG, MOBP, MAG.

  Mesmo mapeamento de genes dos PRs 2 e 3b. Marcador que esteja na assinatura congelada ou que não for mapeado sai da lista; a saída fica registrada. Proxy de um tipo = média dos z (sobre os doadores do conjunto) de `log2(CPM+1)` dos seus marcadores. Um tipo com menos de 3 marcadores restantes não é calculado.

## Perguntas e saídas (todas fixadas agora)

**Q1 — um doador só.** Em B e em S, a diferença sCJD − controle do escore e de cada componente, com IC 95% de Welch:
- (a) com todos os doadores;
- (b) sem 53846;
- (c) deixando de fora cada doador, um por vez, com o intervalo das diferenças e dos limites inferiores do IC.

Regra de leitura, fixada agora, só para S, onde o primário "concorda": se o IC sem 53846 incluir 0, o texto diz "a concordância do PR 3b depende de 53846". Se não incluir, diz "a concordância do PR 3b não depende só de 53846". Em B, só descrição.

**Q2 — complexidade.** Em B e em S:
- correlação de Spearman entre o componente down e a complexidade, sobre todos os doadores do conjunto;
- MQO `down ~ grupo + complexidade padronizada`. Saída: o coeficiente de grupo antes e depois do ajuste, com IC 95%.

Regra de leitura: se o coeficiente de grupo cair à metade ou menos com o ajuste, o texto diz "o componente down não se separa da complexidade nestes dados". Caso contrário, diz "a complexidade não explica sozinha o componente down". Nenhuma das duas frases é causal.

**Q3 — composição.** Em B e em S:
- correlação de Spearman entre o componente down e cada proxy de tipo celular;
- MQO `down ~ grupo + proxy de neurônio`, com a mesma saída e a mesma regra de leitura da Q2.

Ressalva escrita agora: perda neuronal faz parte da doença. Ajustar pelo proxy de neurônio pode remover o próprio efeito da doença (sobreajuste), e por isso o resultado não diz se o componente down "é" composição.

**Q4 — os dois ensaios nos 14 doadores em comum** (D2-3). Correlação de Pearson e de Spearman entre B e S:
- para o componente up e para o componente down, separadamente;
- com todos os 14 e sem 56093.

A pergunta é se a concordância entre ensaios (r = 0,937 no escore, PR 3b) vem dos dois componentes ou só de um. Descrição apenas.

## Estatística

- Nenhum teste aqui é confirmatório. Os p-valores são descritivos e não há família BH. Todo resultado leva estimativa, IC 95% quando houver e o n real.
- Com 5 × 9 e 10 × 10 doadores, a Q2 e a Q3 têm poder baixo. O relatório diz isso ao lado de cada número.
- Sem causalidade, mediação ou leitura clínica.

## Paradas

- O script não reproduz os componentes ou os escores dos PRs 2 e 3b: parar e registrar.
- Algum sha256 de entrada não confere: parar.
- Nenhum tipo celular fica com 3 ou mais marcadores em algum conjunto: Q3 vira "não avaliável" nesse conjunto, sem substituir marcadores.

## Saídas

- `research/censo/expl_componentes/scripts/analise.py`
- `resultados/resultados.json`
- `RELATORIO.md` (com emendas, se houver)
- `ACHADOS.md` (registro local; a consolidação na raiz fica para o PR de síntese)
- `tests/test_censo_expl_componentes.py`, que recalcula as saídas a partir dos arquivos versionados
- Gate: `python3 -I research/censo/scripts/gate_censo.py --acc expl_componentes`
