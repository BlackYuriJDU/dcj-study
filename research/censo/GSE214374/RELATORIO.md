# Relatório — GSE214374 (Censo PR 3b, snRNA-seq por pseudobulk de doador)

Plano: [`planos/GSE214374.md`](../planos/GSE214374.md), sha256 `a22484c13260e74d7d8689a09ac95645519b23c21c6d16f5030202b69bf71359`, congelado no PR 3a antes de qualquer download dos dados de expressão. O sha256 confere com `PLANO.md` e é conferido por teste. Assinatura: [`GSE124571/resultados/assinatura_congelada.tsv`](../GSE124571/resultados/assinatura_congelada.tsv), sha256 `bb76a1918c78a80ecf5d9c7b7c19ffdec6cbc0841a426aae3e6d718fb5105104`, sem reseleção.

**Rótulo: `extensao`.** Não é replicação independente: 14 dos 20 doadores post-mortem são os mesmos do PR 2 (GSE214373).

**Estado deste relatório:** só as emendas ao plano. Elas foram escritas e commitadas antes de baixar `GSE214374_processed_data_files.tar.gz`. Até aqui, a única leitura da série foi a dos metadados versionados em `dados/` (manifesto de amostras e series matrix, com sha256 em `dados/MANIFESTO.tsv`). Nenhum valor de expressão foi aberto. Os resultados entram nos commits seguintes deste PR.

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


## Resultados

Pendentes: o download vem depois do commit destas emendas.
