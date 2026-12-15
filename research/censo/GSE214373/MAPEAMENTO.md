# Regra de mapeamento e normalização — GSE214373 (fixada antes de qualquer escore)

Escrita e commitada **antes** de abrir os valores de qualquer gene da assinatura e antes de calcular qualquer escore. Até este commit só foram lidos: os cabeçalhos dos dois CSV, as duas primeiras linhas de cada um, a lista de IDs de linha (para ver o formato) e os metadados da série (series matrix e MINiML).

O plano (`planos/GSE214373.md`) fixa a normalização (log2(CPM + 1) das contagens) e proíbe substitutos para genes ausentes, mas não diz como ligar o símbolo da assinatura ao ID Ensembl da matriz. Este arquivo fecha essa lacuna. É um desvio declarado no `RELATORIO.md`.

## Amostras

1. A coluna da matriz é o prefixo numérico do `Sample_title` do GEO (`53846_sCJD` → coluna `53846`). O vínculo é por nome, nunca por posição: a ordem das colunas no CSV não é a ordem dos GSM.
2. Grupo = `condition` do GEO (`sCJD` ou `control`). Sexo = `Sex` do GEO.

## Matriz

1. Entrada do primário: `GSE214373_raw_counts.csv.gz` (contagens brutas). A matriz normalizada do depositante (DESeq2) entra só no QC.
2. O ID da linha perde o sufixo de versão (`ENSG00000000003.15` → `ENSG00000000003`). Linhas que repetem o mesmo ENSG depois disso (por exemplo `_PAR_Y`) têm as contagens somadas.
3. Tamanho de biblioteca = soma das contagens brutas de **todas** as linhas da matriz, por amostra.
4. Expressão = log2(CPM + 1), CPM = contagem / tamanho de biblioteca × 10⁶.
5. Nenhum filtro de expressão.

## Símbolo → Ensembl

Fonte: `Homo_sapiens.gene_info.gz` do NCBI Gene (sha256 no `dados/MANIFESTO.tsv`).

1. Busca o símbolo da assinatura na coluna `Symbol` (tax_id 9606), igualdade exata.
2. Se não houver, busca em `Synonyms`; aceita só se **um único** GeneID tiver esse sinônimo. Isso localiza o mesmo gene com nome antigo; não é substituto. Cada uso é listado.
3. GeneID → todos os `Ensembl:ENSG…` de `dbXrefs`. Os que estiverem na matriz têm as contagens brutas somadas antes do CPM.
4. Sem ENSG na matriz (ou sem GeneID) → gene **ausente**: listado e excluído. Nenhum outro gene entra no lugar.
5. Gene presente com variância zero nos 14 doadores (z indefinido) → excluído e listado.

## Escore

Como no plano: z por gene sobre os 14 doadores (média e DP amostral, ddof = 1, do log2(CPM + 1)); escore = média dos z dos genes `up` − média dos z dos genes `down`. A direção é a da coluna `direcao` da assinatura congelada (GSE124571), nunca a observada aqui.

Sensibilidade 2 do plano ("média ponderada pelo inverso da variância do gene nos controles"): peso do gene = 1 / variância amostral (ddof = 1) do seu log2(CPM + 1) nos 9 controles; escore = média ponderada dos z `up` − média ponderada dos z `down`.

Sensibilidade 3: o GEO traz sexo, não traz idade; a região é a mesma para os 14. Ajuste = regressão linear (MQO) escore ~ grupo + sexo; reporta o coeficiente do grupo com IC 95%.

## Nota datada (2026-12-15, revisão independente por IA; não altera nenhuma regra acima)

A frase "o GEO traz sexo, não traz idade" vale para esta série (GSE214373). O GEO publica idade e PMI por doador no manifesto da subsérie irmã GSE214374. Por decisão do mantenedor, esse arquivo fica fora deste PR (`RELATORIO.md`, Emenda 1, revertida). A sensibilidade 3 continua sendo escore ~ grupo + sexo.
