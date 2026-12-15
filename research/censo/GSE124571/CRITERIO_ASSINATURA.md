# Critério da assinatura de tráfego vesicular — fixado antes do cálculo por sonda

Escrito e commitado em 2026-12-15, **antes** de qualquer teste por sonda ou por gene em GSE124571 (o único valor calculado até aqui é nenhum; só cabeçalhos e metadados foram inspecionados).

## Por que este arquivo existe (desvio declarado)

O plano (`planos/GSE124571.md`, "Congelamento da assinatura") prefere a tabela suplementar do artigo e, na falta dela, a recomputação "com o critério do artigo". Situação verificada em 2026-12-15:

- O artigo (PMID 30446946, doi:10.1007/s12035-018-1421-1) **não tem PMC ID** (consulta de metadados no PubMed): sem texto completo nem suplementar acessíveis desta sessão; `www.ebi.ac.uk` e o site da editora não estão na rede permitida.
- O resumo diz "333 highly differentially expressed genes (hDEGs)", **sem o critério** (limiar de p/q, fold change, método).

Logo, o critério do artigo **não é recuperável**. A assinatura é recomputada com o critério abaixo, fixado agora. Ele não será ajustado para reproduzir a contagem 333 nem por nenhum resultado posterior.

## Critério (fixo)

1. **Amostras**: os 20 doadores (10 sCJD, 10 controles); a réplica técnica GSM3536990 fica fora.
2. **Valores**: `log2` da matriz de série (normalização por quantis do BeadStudio, escala linear no GEO).
3. **Sondas**: todas as da matriz com `Symbol` não vazio na tabela de plataforma GPL14951 (da família SOFT da série). Sem filtro de detecção.
4. **Teste por sonda**: Welch bilateral (sCJD − controle), BH sobre todas as sondas do item 3.
5. **Passa** se `q < 0,05` **e** `|Δlog2| ≥ log2(1,5)`.
6. **Gene**: entra se ao menos uma sonda passa; direção = sinal da sonda que passa com menor p. Gene com sondas que passam em direções opostas é excluído e listado.
7. **GO CC**: gene entra na assinatura se a coluna `Ontology_Component` de alguma sonda dele contém `goid 5768` (endossomo), `goid 5764` (lisossomo) ou `goid 70062` (exossomo extracelular). Anotação direta do fabricante, sem propagação pela hierarquia do GO.
8. **Universo**: genes (Symbol) com ao menos uma sonda no item 3; registra-se também o subuniverso anotado a algum dos três termos.
9. **Saída**: `assinatura_trafego_vesicular.tsv` (caminho do plano) com `gene`, `direcao` (`up`/`down`), `termos_go`, `delta_log2`, `q_min`; cópia idêntica em `resultados/assinatura_congelada.tsv`; sha256 registrado no relatório e conferido por teste.
10. **Se a assinatura tiver menos de 5 genes**, ela é congelada assim mesmo e o relatório registra `teto_de_evidencia` para o PR 2.

A contagem de genes que passam o item 5 é **descritiva** e não é comparável aos 333 do artigo (critério diferente).
