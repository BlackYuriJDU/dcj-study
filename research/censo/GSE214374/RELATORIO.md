# Relatório — GSE214374 (Censo PR 3b, snRNA-seq por pseudobulk de doador)

Plano: [`planos/GSE214374.md`](../planos/GSE214374.md), sha256 `a22484c13260e74d7d8689a09ac95645519b23c21c6d16f5030202b69bf71359`, congelado no PR 3a antes de qualquer download dos dados de expressão. O sha256 confere com `PLANO.md` e é conferido por teste. Assinatura: [`GSE124571/resultados/assinatura_congelada.tsv`](../GSE124571/resultados/assinatura_congelada.tsv), sha256 `bb76a1918c78a80ecf5d9c7b7c19ffdec6cbc0841a426aae3e6d718fb5105104`, sem reseleção.

**Rótulo: `extensao`.** Não é replicação independente: 14 dos 20 doadores post-mortem são os mesmos do PR 2 (GSE214373).

**Ordem dos commits (pré-registro).** Os commits deste PR foram feitos nesta ordem:
1. `99e2dbc`: só as emendas A–G, antes do download.
2. `9e58ad4`: o download do tar (sha256 `2bba34dd…`), o pseudobulk por doador e o script de análise, com as paradas, **antes de calcular qualquer escore**.
3. Os resultados abaixo, calculados por esse script sem alteração.

Reprodução:
1. `.venv/bin/python -I research/censo/GSE214374/scripts/pseudobulk.py <tar>`. Precisa do tar de 69 MB, que não é versionado.
2. `.venv/bin/python -I research/censo/GSE214374/scripts/analise.py`. Só lê arquivos versionados.
3. `.venv/bin/python -I research/censo/GSE214374/scripts/atlas.py`.

Teste: `tests/test_censo_GSE214374.py`. Números em `resultados/resultados.json`; escore por doador em `resultados/escores_por_doador.tsv`; mapeamento gene a gene em `resultados/genes_mapeados.tsv`.

## Resumo

| Resultado | Rótulo | Estimativa (sCJD − controle, escore em z) | IC 95% | p / q | Leitura |
|---|---|---|---|---|---|
| **Primário: escore da assinatura (110 genes), 10 × 10 post-mortem** | `extensao` | +0,720 (d = 1,19) | [0,137; 1,303] | p = 0,0190 (Welch); p = 0,0148 (permutação exata) | **Concorda com a assinatura** pela regra do plano (escore maior em sCJD e IC excluindo 0); MDE = 1,325 DP |
| Sub-escore endossomo (família BH) | `extensao` | +0,406 | [−0,257; 1,069] | q = 0,2140 | Não detectado; MDE = 1,325 DP |
| Sub-escore lisossomo (família BH) | `extensao` | +1,420 | [0,674; 2,166] | q = 0,0029 | Detectado após BH; MDE = 1,325 DP |
| Sub-escore exossomo extracelular (família BH) | `extensao` | +0,702 | [0,104; 1,301] | q = 0,0371 | Detectado após BH; MDE = 1,325 DP |
| Sensibilidade 1: só genes up | `descritivo` | +0,165 | [−0,197; 0,527] | p = 0,3495 | Não detectado |
| Sensibilidade 2: MQO grupo + sexo + idade | `descritivo` | +0,501 | [−0,316; 1,318] | p = 0,2119 | Não detectado; MDE = 1,839 DP residual |

**Como ler o primário.** A regra de decisão do plano foi atendida. Isso **não** é replicação independente da assinatura:
- 14 dos 20 doadores post-mortem são os mesmos do PR 2. Nos 14, o escore daqui correlaciona r = 0,937 com o do PR 2.
- Com ajuste por sexo e idade (sensibilidade 2), o coeficiente do grupo cai para +0,501, com IC que inclui 0. Idade e grupo quase se separam (AUC 0,91, Emenda D), e o modelo não consegue separar um efeito do outro. Isso foi escrito antes do download.
- A maior parte da diferença vem do componente down (17 genes). A média dos z down é 0,555 menor em sCJD, e isso responde por +0,555 dos +0,720. O componente up responde pelos +0,165 restantes (sensibilidade 1 e "Componentes" abaixo).
- A quantidade de material e a complexidade das bibliotecas acompanham o grupo (QC).

Nada disso é causal, mecanístico ou clínico.

## Desenho e unidade

- **Ligação núcleo → doador:** pela coluna `sample` dos metadados por núcleo, a 1ª opção da regra 2 do plano. Para os 26 doadores, o tar traz três arquivos por doador: metadados por núcleo, `DGE.mtx` (núcleos × genes, contagens inteiras) e `genes.csv`. Em todos os 44.717 núcleos, `sample` é igual ao doador do nome do arquivo. O poço da 1ª rodada não foi usado para ligar (ver "Desvios e notas", item 1). A estrutura está em `resultados/estrutura_tar.json`.
- **Unidade = doador.** O pseudobulk soma as contagens de todos os núcleos do doador, nas 6 sub-bibliotecas, sem filtro novo (regra 3). A soma foi feita por duas rotas independentes, que dão o mesmo resultado: leitura própria do Matrix Market com numpy e `scipy.io.mmread`. Em todos os núcleos, a soma por núcleo é igual ao `tscp_count` do depositante. Os 61.552 genes e os 26 doadores estão em `dados/GSE214374_pseudobulk_contagens.tsv.gz`, versionado (1,06 MB).
- **Contagens inteiras:** a regra 4 (média no lugar da soma) não foi acionada.
- **Primário:** 10 sCJD × 10 controles post-mortem. Biópsias (3 × 3) só no descritivo.
- **Sexo:** o manifesto dá sCJD 4 M / 6 F e controles 5 M / 5 F. O sexo inferido por expressão (XIST × média de 7 genes do Y) concorda com o declarado em 25 dos 26 doadores. A exceção é 56943 (sCJD, declarado M); ver QC e o achado D1-2.
- Atlas: [`ATLAS.tsv`](ATLAS.tsv), no schema de `ATLAS_METADADOS.tsv`, uma linha por doador. Dados e sha256: [`dados/MANIFESTO.tsv`](dados/MANIFESTO.tsv).

## Mapeamento da assinatura

A matriz usa ENSG sem versão, então vale a rota ENSG do `GSE214373/MAPEAMENTO.md`, com as funções do PR 2.
- A assinatura tem 111 genes (94 up, 17 down). **Usados: 110 (93 up, 17 down).**
- **1 ausente**, excluído sem substituto: `FLJ20489`. É o mesmo do PR 2. Falta 0,9% da assinatura, abaixo da parada de 20%.
- 10 genes foram localizados por sinônimo único, como no PR 2.
- Nenhum gene tem variância zero nos 20 doadores post-mortem. Nenhum componente ficou vazio, então a parada da emenda F5 não foi acionada.
- Por termo, entre os usados: endossomo 14 (9 up, 5 down); lisossomo 20 (17 up, 3 down); exossomo extracelular 90 (79 up, 11 down).

## Desfecho primário

Escore = média dos z dos genes up − média dos z dos genes down. O z vem do log2(CPM + 1) do pseudobulk, por gene, sobre os 20 doadores post-mortem. A direção é a congelada no PR 1.

- Δ = +0,720; IC 95% [0,137; 1,303]; t = 2,653; gl = 13,89; p = 0,0190 (Welch bilateral).
- Permutação exata (C(20,10) = 184.756 rearranjos, diferença de médias, estatística fixada no plano): p = 0,0148. Com \|t de Welch\| como estatística (descritivo, Emenda A), também dá p = 0,0148.
- d = 1,19 (DP combinado = 0,607).
- **MDE** (poder 80%, α = 0,05, 10 × 10, `TTestIndPower`) = **1,325 DP** (0,804 em unidades de escore), como previsto no plano (≈ 1,32). O d observado fica abaixo do MDE. A detecção não diz que o efeito verdadeiro é grande, e a estimativa é imprecisa (IC de 0,14 a 1,30).
- **Regra de decisão do plano: atendida.** O escore é maior em sCJD e o IC 95% de Welch exclui 0.
- TOST (Emenda E: Welch, margens ±0,8 × DP combinado = ±0,486): p = 0,799, **não passou**. Não muda nada aqui, porque o primário foi detectado.
- Escores por doador: sCJD de −0,570 a 1,568 (53846 1,568; 52935 1,542; 56943 0,806; 51446 0,621; 56720 0,248; 56093 0,067; 54580 −0,178; 54466 −0,241; 52695 −0,261; 52470 −0,570). Controles de −1,023 a 0,294.

## Família pré-declarada (BH em 3 testes)

| Sub-assinatura | Genes (up/down) | Δ | IC 95% | p | q (BH) | d | MDE |
|---|---|---|---|---|---|---|---|
| endossomo | 14 (9/5) | +0,406 | [−0,257; 1,069] | 0,2140 | 0,2140 | 0,58 | 1,325 DP |
| lisossomo | 20 (17/3) | +1,420 | [0,674; 2,166] | 0,0010 | 0,0029 | 1,81 | 1,325 DP |
| exossomo extracelular | 90 (79/11) | +0,702 | [0,104; 1,301] | 0,0248 | 0,0371 | 1,13 | 1,325 DP |

Lisossomo e exossomo extracelular passam de q < 0,05; endossomo não (não detectado; MDE = 1,325 DP). O MDE é o mesmo nos três termos porque o n é o mesmo (10 × 10). Os genes se sobrepõem entre os termos, então os três testes não são independentes. O exossomo extracelular tem 90 dos 110 genes usados e repete quase todo o primário. As mesmas ressalvas do primário valem aqui: idade, PMI e material não ajustados.

## Sensibilidades (as do plano)

1. **Só genes up** (`descritivo`): Δ = +0,165; IC 95% [−0,197; 0,527]; p = 0,3495; d = 0,43; MDE = 1,325 DP. Não detectado. O primário é a diferença dos dois componentes. Assim, a média dos z dos 17 genes down fica 0,555 menor em sCJD, e a maior parte da diferença do primário vem desse componente.
2. **MQO escore ~ grupo + sexo + idade** (`descritivo`; idade e sexo do manifesto; PMI fora do modelo, como manda o plano): coeficiente do grupo +0,501; IC 95% [−0,316; 1,318]; p = 0,2119; gl = 16. O MDE do coeficiente com este desenho é 1,839 DP residual (t não central; depende só do desenho). Com o DP residual estimado (0,626), dá 1,151 em unidades de escore. Não detectado. O MDE é maior que o do primário porque idade e grupo são quase colineares (Emenda D).
3. **Composição: não realizada.** O depositante não fornece rótulo de tipo celular por núcleo. As 13 colunas dos metadados por núcleo estão em `resultados/estrutura_tar.json`. O plano proíbe anotar aqui.

**Componentes por doador** (descritivo, `resultados.json` → `componentes_por_doador`). O componente down de 53846 vale −2,004. Nos outros sCJD ele vai de −0,645 a 0,279, e nos controles de −0,264 a 0,693. Isso é aritmética do próprio escore, não um teste novo, e nenhum doador foi excluído. O doador 56093, cujo componente up era −2,870 no bulk do PR 2, tem aqui +0,328.

## Descritivo (sem teste, sem FDR)

- **Biópsias** (z com a média e o DP dos 20 post-mortem, Emenda F4):
  - sCJD: 12499 0,465; 16602 1,167; 21843 −0,722;
  - controles: 67459 −0,068; 67460 −0,134; 67461 1,781.

  Com 3 × 3 e escores que se sobrepõem, nada se lê daqui.
- **Concordância entre ensaios** (núcleo × tecido total, nos 14 doadores em comum com o PR 2): Pearson r = 0,937. O escore por doador quase se repete entre os dois ensaios nos mesmos cérebros. Por isso este PR não é evidência independente do PR 2.
- **Núcleos por doador e por sub-biblioteca:** estão em `resultados/nucleos_por_doador.tsv`. São 44.717 núcleos. A sub-biblioteca s6 tem de 7 a 172 núcleos por doador; as demais, de 99 a 846.

## QC (descritivo)

- **Material e complexidade alinhados com o grupo** (achado D1-3). Os post-mortem sCJD ocupam 2 poços da 1ª rodada cada um, e os controles, 1. Os sCJD têm:
  - **mais núcleos:** mediana de 1.704,5 contra 1.252,5;
  - **menos contagens:** mediana de 683.642 contra 955.926,5;
  - **menos genes detectados:** mediana de 21.352,5 contra 23.241,5.

  Os dois doadores sCJD com menos contagens são 56943 (178.597) e 53846 (320.844). No PR 2, a amostra 53846 também era a de menor correlação com as demais.
- **Sexo de 56943** (achado D1-2): o doador é declarado M, mas tem XIST 5,33 e genes do Y 3,51 log2(CPM + 1). É o único doador com os dois sinais: XIST acima do maior valor dos outros homens (3,51) e Y acima do maior valor das mulheres (2,70). Os dois valores são intermediários: o XIST fica abaixo do menor das mulheres (5,48), e o Y abaixo do menor dos outros homens (4,05). Nos outros homens, Y − XIST vai de +1,46 a +3,23; nas mulheres, de −3,43 a −9,18. Nenhuma exclusão foi pré-especificada, e o doador fica no primário.
- **Poços:** o `Well location` do manifesto diverge do `bc1_well` dos metadados por núcleo em 23 dos 26 doadores (achado D1-1). A ligação usa `sample`, então nada muda na análise.

## O que concorda

- **O primário pela regra do plano:** escore maior em sCJD post-mortem, com IC 95% de Welch excluindo 0.
- Duas das três sub-assinaturas, lisossomo e exossomo extracelular, também passam após BH.
- O sexo declarado concorda com a expressão em 25 dos 26 doadores.

## O que não se conclui

- **Replicação independente:** não há. Os doadores se repetem com o PR 2, e o escore se repete entre os ensaios (r = 0,937).
- **Efeito do grupo separado da idade, do PMI ou da quantidade de material:** o ajuste por idade não detecta. O PMI quase separa os grupos e não foi ajustado. O número de poços (2 contra 1) e a complexidade acompanham o grupo.
- **Direção do componente up:** não detectada (sensibilidade 1).
- **Mecanismo, causalidade ou uso clínico:** nada disso.

## O que não dá para avaliar

- **Composição celular:** não há rótulo do depositante (sensibilidade 3 não realizada).
- **O papel de 56943:** se a mistura de sinais de sexo vem de mistura de amostras, contaminação ambiente ou erro de metadado. Responder exige uma análise por núcleo, fora do plano (D2-2).
- **A parte do primário que vem de um único doador:** o componente down de 53846 sozinho não foi isolado por teste (D2-1).

## Emendas ao plano, datadas e commitadas antes do download (2026-12-15)

O plano `planos/GSE214374.md` (sha256 `a22484c…71359`) não foi alterado. As emendas abaixo seguem a lista fechada de `TRIAGEM_FINAL.md` ("Emendas previstas para o PR 3b"), que vem da revisão independente do PR 3a, da reversão da Emenda 1 do PR 2 e da revisão do CodeRabbit no PR 2. Elas completam ou esclarecem o plano e não mudam o desfecho primário, a família, as sensibilidades nem a regra de decisão. Foram escritas e commitadas antes de baixar `GSE214374_processed_data_files.tar.gz`.

### Emenda A — exposição prévia (completa o item 1 do plano)

Além do que o plano lista, o auditor viu no PR 2:

- Permutação exata: p = 0,0195 com a diferença de médias e p = 0,0370 com |t| de Welch (descritivo).
- Família BH: Δ de +0,81 a +1,05, com q = 0,0748 nos três termos.
- Sensibilidade ponderada: Δ = +0,601. Ajuste grupo + sexo: +0,791, IC 95% [−0,012; 1,594].
- Componentes por doador: no doador 56093, o componente up vale −2,870.
- QC na matriz normalizada do depositante (DESeq2): o mesmo escore dá d = 2,00, contra 1,44 nos dados brutos (`GSE214373/RELATORIO.md`, QC). Isso pesa aqui porque a regra 4 do plano usa os valores do depositante como alternativa.
- **O mesmo modelo da sensibilidade 2 deste plano** (escore ~ grupo + sexo + idade), nos 14 doadores em comum: coeficiente +0,964, IC 95% [−0,171; 2,099], p = 0,0876, gl = 10. Está no commit `1d56992` do PR #44; a emenda que o produziu foi revertida, e o commit só existe no branch `censo/02-GSE214373`. A sensibilidade 2 daqui foi escrita com esse resultado já visto.

O plano fixa a diferença de médias como estatística da permutação. Essa escolha foi feita depois de ver, no PR 2, que ela dava p menor que |t| de Welch. A permutação fica ao lado da análise e não entra na regra de decisão, que usa o IC de Welch. Por isso a decisão não depende dessa escolha. O p com |t| de Welch também será reportado, como descritivo.

O item 1 do plano diz que "os genes up vão no sentido oposto". A versão final do PR 2 diz menos que isso: o componente up não é detectado em nenhum sentido, e a estimativa negativa é puxada pelo doador 56093. Vale a leitura do PR 2 final.

### Emenda B — o manifesto e a Emenda 1 do PR 2 (item 2 do plano)

O item 2 cita "PR 2, Emenda 1". Essa emenda foi revertida por decisão do mantenedor (2026-12-15), e o manifesto não ficou no PR 2. Ele entra versionado aqui, em `dados/`, com o mesmo sha256 lido no PR 3a (`b7be35a9…0dfb3c`).

### Emenda C — a sensibilidade 2 difere da sensibilidade 3 do PR 2

No PR 2, o ajuste foi só por sexo, porque a idade não estava naquela série. Aqui, a idade faz parte dos metadados da própria série, no manifesto, e o plano do PR 2 já pedia "idade, sexo, região" quando houvesse metadado. A região não entra no modelo porque é constante.

O PMI fica fora do modelo, como o plano manda. A emenda só registra os motivos:

- O manifesto dá o PMI em dias para os sCJD (2–12 d) e em horas para os controles (26–168 h). Converter as unidades supõe uma precisão que o dado não tem.
- O PMI quase separa os grupos (abaixo).

### Emenda D — o que não se conclui (confundimento conhecido antes do download)

Nos 10 × 10 post-mortem do manifesto:

- **Idade:** sCJD de 57 a 77 anos (média 70,4); controles de 69 a 103 (média 83,7). AUC = 0,91, com controles mais velhos.
- **PMI:** sCJD de 2 a 12 dias (48 a 288 h); controles de 26 a 168 h. Em horas, os grupos se sobrepõem em parte (48 a 168 h). AUC = 0,81, com sCJD mais alto.
- **Poços (`Well location`, que o plano lê como 1ª rodada de barcode; ver Emenda F1):** 23 nos sCJD, de 2 a 3 por doador; 13 nos controles, de 1 a 2 por doador. O número de núcleos por doador pode acompanhar o grupo.

Nenhum resultado do primário separa o efeito do grupo do efeito da idade, do PMI ou da quantidade de material. A sensibilidade 2 ajusta a idade, mas com a AUC de 0,91 o IC do coeficiente do grupo vai ser largo. Isso fica escrito antes de ver o resultado.

### Emenda E — redação do TOST (mesma correção feita no PR 2 após a revisão do CodeRabbit)

O plano diz que, com MDE > Δ, "o TOST não é atingível". A frase descreve poder, não impossibilidade: com MDE > Δ o TOST tem pouco poder, mas pode passar, por exemplo se a variância de um grupo for pequena. A variante fica fixada aqui: TOST de Welch, com margens de ±0,8 × DP combinado, como no PR 2. O p é calculado e reportado, e o relatório diz se o TOST passou ou não.

A proibição de "nulo forte" do plano continua valendo, mesmo que o TOST passe. Se o TOST passar, o relatório registra isso com o p e as margens, e a leitura continua "não detectado; MDE = x".

### Emenda F — esclarecimentos das regras de leitura

1. **"1ª rodada".** Dizer que cada doador ocupa poços próprios da 1ª rodada de barcode é uma inferência a partir da coluna `Well location` do manifesto e do desenho Parse Evercode. A ordem da regra 2 vale: se os metadados por núcleo trouxerem a amostra, a ligação usa essa coluna, e o poço só entra se ela não existir.
2. **Regra 4 (matriz sem contagens inteiras).** "O resto segue igual" quer dizer: a média por doador substitui a soma, e depois o vetor do doador é reescalado para somar 10^6 (CPM). A expressão é log2(CPM + 1), e o z e o escore seguem a mesma regra.
3. **Símbolo em vez de ENSG.** Se a matriz trouxer símbolo de gene em vez de ID Ensembl, o caminho é: símbolo da assinatura → GeneID, pelas regras de símbolo exato ou sinônimo único do `GSE214373/MAPEAMENTO.md` → símbolo oficial do NCBI desse GeneID → igualdade exata com o nome da linha da matriz. Gene sem correspondência fica ausente, sem substituto, e é listado.
4. **Biópsias (descritivo).** O z das biópsias usa a média e o DP dos 20 doadores post-mortem, sem nova padronização. Assim, o escore das biópsias fica na mesma escala, e as 6 biópsias não mudam o z dos 20.
5. **Componente vazio (revisão do CodeRabbit no PR 3a).** Se, depois do mapeamento e da exclusão por variância zero, o componente up ou o down ficar vazio no escore primário ou em qualquer sub-assinatura da família, a análise para e o mantenedor é consultado, como na regra dos 20%. Na assinatura congelada, as três sub-assinaturas têm os dois componentes: endossomo 9 up / 5 down, lisossomo 18 / 3, exossomo extracelular 79 / 11. O caso escapa da regra dos 20%: perder os 17 genes down é perder 15,3% dos 111. A sensibilidade 1 (só genes up) exige só o componente up. A exclusão por variância zero só roda depois que os valores são abertos. Por isso esta parada, como a dos 20%, pode disparar depois de ver os dados. Se disparar, a decisão do mantenedor entra aqui como desvio datado, e o primário, a família e as sensibilidades não mudam.

### Emenda G — sha256 dos artefatos do PR 2 que o plano lê

- `GSE214373/MAPEAMENTO.md`: `4e116c3f19cec07c03c291c7003ba2d584e8105655ca0cd0f6a3787366dfa2c0`. Depois do congelamento do plano, ele só ganhou uma nota datada; as regras não mudaram.
- `GSE214373/resultados/escores_por_doador.tsv`: `d78658debf25a62f7215a30ef5e3b97ae3a93ca50907f3c1b21d3fb6add2dded`.
- `GSE214373/dados/Homo_sapiens.gene_info.gz`: `73d224eae9c0179d579e8592da38458bac8fee97445628719f82f6b85424ad15`. Esse já está no plano; não é emenda.

O teste deste PR confere os três.


## Desvios e notas depois do download (2026-12-15)

As emendas A–G acima ficaram como foram commitadas. O que segue foi escrito depois do download e não muda o primário, a família, as sensibilidades nem a regra de decisão.

1. **Poços: a Emenda D usou o manifesto, e os metadados por núcleo dizem outra coisa.**
   - A Emenda D contou os poços pelo `Well location` do manifesto: 23 nos sCJD e 13 nos controles.
   - Os metadados por núcleo (`bc1_well`) divergem do manifesto em 23 dos 26 doadores; só as 3 biópsias sCJD batem.
   - Pelos núcleos, cada post-mortem sCJD ocupa 2 poços e cada controle, 1: são 20 contra 10. Cada biópsia ocupa 3.
   - O alinhamento entre material e grupo é, portanto, mais nítido do que a Emenda D dizia.
   - A ligação usa a coluna `sample` (regra 2, 1ª opção), e o poço não entra em nenhum cálculo do primário. É o achado D1-1.
2. **Funções do PR 2.** O mapeamento, o escore, Welch, a permutação por diferença de médias, o MDE e o MQO vêm do `GSE214373/scripts/analise.py`, importado sem alteração. O sha256 dele, `0f463af0…`, é conferido pelo script e pelo teste. O único código estatístico novo é a permutação com \|t de Welch\|, só descritiva (Emenda A). Ela é vetorizada e conferida contra o `scipy` no teste.
3. **Zeros explícitos.** Cada `DGE.mtx` grava uma entrada com valor 0 no último núcleo. Isso não muda nenhuma soma. A contagem de genes por núcleo foi conferida sem esses zeros (`resultados/nucleos_por_doador.tsv`).
4. **Sensibilidade 3 não realizada.** Não há rótulo de tipo celular. Isso segue o plano e está registrado acima.
5. **Software.** scipy, statsmodels e numpy vêm do `.venv`, com as versões de `requirements.txt`; nenhum pacote novo. O teste confere Welch, MDE, permutação e BH por uma segunda implementação, `GSE124571/scripts/estat.py`, só lida.

6. **Revisões citadas nas emendas.** A "revisão independente do PR 3a" citada no bloco das emendas foi feita por um subagente de IA em contexto limpo, não por uma pessoa. O mesmo vale para a revisão deste PR. IA conferindo IA não é revisão humana (issue #5).
## Limites

- **Assinatura derivada de uma única série** (GSE124571, 10 × 10, critério recomputado no PR 1, não o do artigo). **90 dos 111 genes vêm do termo GO "exossomo extracelular"**, uma anotação muito ampla. O escore não mede "tráfego vesicular" em sentido estrito.
- **Mesmos cérebros do PR 2** em 14 dos 20 doadores post-mortem. O resultado daqui e o do PR 2 não se somam.
- **Controles com patologia:** segundo o texto da série, os controles post-mortem têm "low-level AD pathology or pathological ageing" (Queen Square Brain Bank). O contraste é sCJD contra esses controles, não contra cérebro sem patologia. O PR 2 declarava o mesmo.
- **Ensaio diferente:** snRNA-seq de núcleos (Parse Evercode WT) em vez de RNA-seq de tecido total. O pseudobulk de núcleos perde o RNA citoplasmático e pesa cada tipo celular pela quantidade de núcleos capturados.
- n = 10 × 10: MDE de 1,3 DP; a estimativa é imprecisa.
- **Idade e PMI quase separam os grupos** (AUC 0,91 e 0,81). O PMI está em unidades diferentes por grupo e não foi ajustado. A quantidade de material (poços, núcleos) e a complexidade acompanham o grupo.
- **Nada aqui é causal, mecanístico ou clínico.** O escore não é marcador, não indica mediação e não orienta diagnóstico nem tratamento.
