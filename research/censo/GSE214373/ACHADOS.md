# Achados não pré-especificados — GSE214373 (Trilho B, registro local)

Registro local por zero-conflito (PROTOCOLO §5, §8). A consolidação em `ACHADOS_NAO_PRE_ESPECIFICADOS.md` e `IMPACTO.md` fica para o PR de consolidação. Nenhum destes achados entra no primário nem altera a leitura dele.

## D1-1 — O texto do desenho da série não descreve as amostras desta subsérie

- **Tipo:** `incoerencia_dado`. **Estado:** `candidato` (confirmado no arquivo; falta segunda rota independente para chegar a `verificado`).
- **Fonte:** `dados/GSE214373_series_matrix.txt.gz` (sha256 `9a5a879f4b48b0e4bc31c12a19e4966a158b704a5a1c05989c94ff75dbdccab8`), linhas `!Series_overall_design` e `!Sample_characteristics_ch1`.
- **O que diz:** o `overall_design` descreve 10 sCJD + 10 controles post-mortem, pareados por sexo (M 4 sCJD / 5 controles; F 6 / 5), com idades médias de 70,4 e 83,7 anos, mais 3 + 3 biópsias. A tabela de amostras desta subsérie traz **5 sCJD (1 M / 4 F) + 9 controles (5 M / 4 F)**, todos `Brain, Frontal Cortex`. Nenhuma combinação dos números do texto dá 5 / 9 nem essa distribuição de sexo.
- **Alcance:** o texto do desenho não serve para descrever esta subsérie, em particular a idade por grupo.
- **Segunda rota (Emenda 1, 2026-12-15):** o manifesto de amostras da subsérie irmã GSE214374 (`dados/GSE214374_sample_manifest.csv.gz`, sha256 `b7be35a9d0b0528ee193516f38e419bdbf636b6f72668efdc932c6344e0dfb3c`; só metadados) lista 26 doadores: 10 sCJD post-mortem (4 M / 6 F), 10 controles post-mortem (5 M / 5 F), 3 biópsias sCJD e 3 biópsias controle. Os números batem com o texto do `overall_design`. Os 14 doadores desta série são um subconjunto desses 26, com o mesmo grupo e o mesmo sexo. Leitura: o texto descreve o desenho do snRNA-seq (GSE214374) e foi repetido nesta subsérie de bulk RNA-seq. Assim, a incoerência é de documentação, não de dado. Nenhum dado de expressão de GSE214374 foi baixado.
- **Teste:** `test_d1_desenho_texto_vs_amostras` e `test_d1_manifesto_214374_explica_o_desenho`.

## D1-2 — Complexidade de biblioteca desigual entre os grupos

- **Tipo:** `incoerencia_dado` (qualidade da biblioteca alinhada com o grupo). **Estado:** `candidato`. A segunda rota foi parcial: a matriz normalizada do depositante mostra a mesma amostra atípica. Falta uma fonte fora deste depósito.
- **Fonte:** `dados/GSE214373_raw_counts.csv.gz` (sha256 `b9ad74df2099d27701fdb3cfdc9f6615fa6010c0c48805901fe3d8cae04a1b76`) e `dados/GSE214373_normalized_counts.csv.gz` (sha256 `83206eefa17213ace565bb6d7381daa268a616d0b1739ac9a08ee589b1eac0a3`). Números em `resultados/resultados.json` → `qc.complexidade`.
- **O que diz:**
  - Genes com contagem > 0: sCJD 21.771–37.725 (mediana 34.201); controles 33.169–44.707 (mediana 42.489).
  - A amostra **56093** (sCJD) tem 62,3% das contagens em 3 loci (ENSG00000281181, ENSG00000280614, ENSG00000280800; nos demais, 7–28%). A razão soma bruta / soma DESeq2 é 0,052, contra 0,54–2,35 nas outras 13. O fator de tamanho do DESeq2 dessa amostra está, portanto, cerca de 10 a 46 vezes fora das demais.
  - A amostra **53846** (sCJD) tem a menor correlação mediana com os demais doadores (0,647; nos outros, 0,74–0,94). É também o maior escore da assinatura (1,716).
- **Alcance:** qualidade e composição da biblioteca estão em parte alinhadas com o grupo, e o escore da assinatura não pode ser separado disso com os metadados do GEO (sem RIN e sem lote). Este achado não diz que alguma amostra deva ser excluída: nenhuma exclusão foi pré-especificada, e nenhuma foi feita.
- **Teste:** `test_d1_complexidade_biblioteca`.

## D1-4 — Idade e PMI quase separam os grupos

- **Tipo:** limitação de desenho (não é `incoerencia_dado`); entra no `teto_de_evidencia` (TE-1). **Estado:** `candidato`.
- **Fonte:** `dados/GSE214374_sample_manifest.csv.gz` (sha256 acima); números em `resultados/resultados.json` → `covariaveis_manifesto`.
- **O que diz:** sCJD com 67–77 anos e controles com 69–103; PMI de 96–240 h nos sCJD e de 26–168 h nos controles.
- **Alcance:** com 5 × 9 doadores, o escore não separa grupo, idade e PMI. Não diz que a idade ou o PMI expliquem o escore; isso não foi testado.
- **Teste:** `test_emenda1_covariaveis_do_manifesto`.

## D1-3 — Descrição do formato da matriz

- **Tipo:** `incoerencia_dado` (menor). **Estado:** `candidato`.
- **Fonte:** `!Sample_data_processing` da series matrix: "row names are ENSEMBL transcripts". As 61.906 linhas de `GSE214373_raw_counts.csv.gz` são IDs de **gene** (`ENSG…` com versão, inclusive sufixos `_PAR_Y`), não de transcrito (`ENST…`).
- **Alcance:** a análise trata as linhas como genes (`MAPEAMENTO.md`). Não muda nenhum número.
- **Teste:** `test_d1_ids_sao_genes`.

## TE-1 — Teto de evidência (para `IMPACTO.md` na consolidação)

- **Tipo:** `teto_de_evidencia`. **Estado:** `candidato`.
- **O que diz:** com 5 × 9 doadores, o MDE é 1,703 DP, maior que a margem de equivalência do plano (Δ = 0,8 DP). Não detectar o primário não permite dizer "nulo forte" nem "não replica". O plano manda registrar isto em `IMPACTO.md`; pelo protocolo §8, o registro fica aqui até o PR de consolidação (desvio 5 do `RELATORIO.md`).
- **Teste:** `test_primario_recalculado` (`tost_atingivel` falso).

## D2 (só registrada, não testada)

- **D2-1:** o sinal positivo do escore primário vem dos 17 genes down da assinatura, que ficam mais baixos em sCJD. Os 93 genes up vão, em média, no sentido oposto (sensibilidade 1). Hipótese a examinar só em PR de exploração próprio, com plano escrito antes: se o componente down acompanha a complexidade de biblioteca (D1-2) ou a composição celular, em vez da condição. Nada foi testado aqui.
