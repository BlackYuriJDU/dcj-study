# Achados não pré-especificados — GSE214374 (Trilho B, registro local)

Registro local, por zero-conflito (PROTOCOLO §5 e §8). A consolidação em `ACHADOS_NAO_PRE_ESPECIFICADOS.md` e `IMPACTO.md` fica para o PR de consolidação. Nenhum destes achados entra no primário nem muda a leitura dele.

## D1-1 — O `Well location` do manifesto não bate com os poços dos núcleos

- **Tipo:** `incoerencia_dado`. **Estado:** `candidato`. As duas fontes são do mesmo depósito; falta uma rota fora dele.
- **Fontes:**
  - `dados/GSE214374_sample_manifest.csv.gz` (sha256 `b7be35a9…0dfb3c`), coluna `Well location`;
  - os metadados por núcleo do tar processado (sha256 `2bba34dd…`), coluna `bc1_well`, resumidos em `resultados/nucleos_por_doador.tsv` (`pocos_bc1_nucleos` e `well_location_manifesto`).
- **O que diz:**
  - Os poços divergem em 23 dos 26 doadores. Só as 3 biópsias sCJD (A1–A9) batem.
  - Pelos núcleos, a placa segue esta ordem: biópsias sCJD (A1–A9), biópsias controle (A10–B6), post-mortem sCJD (B7–D2) e post-mortem controles (D3–D12).
  - Cada post-mortem sCJD ocupa 2 poços e cada controle, 1. São 20 contra 10.
  - O manifesto lista os doadores em outra ordem, com 3 poços para 51446, 52470 e 52695, e 2 para 67094, 67096 e 67097.
- **Alcance:**
  - A Emenda D contou os poços pelo manifesto (23 contra 13). A contagem pelos núcleos é 20 contra 10.
  - A ligação núcleo → doador usa `sample`, não o poço, então nenhum número do primário depende do poço.
  - Quem usar o manifesto para ligar núcleo a doador, pelo poço, troca doadores.
- **Teste:** `test_d1_pocos_manifesto_vs_nucleos`.

## D1-2 — Sexo declarado de 56943 × expressão

- **Tipo:** `incoerencia_dado`. **Estado:** `candidato`.
- **Fonte:** o pseudobulk versionado (`dados/GSE214374_pseudobulk_contagens.tsv.gz`) e `resultados.json` → `qc.sexo`.
- **O que diz:**
  - 56943 (sCJD post-mortem) é declarado M no manifesto.
  - No pseudobulk, XIST = 5,33 e a média de 7 genes do Y = 3,51, em log2(CPM + 1). É o único doador com os dois sinais: XIST acima do maior valor dos outros homens (3,51) e Y acima do maior valor das mulheres (2,70). Os dois valores são intermediários: o XIST fica abaixo do menor das mulheres (5,48), e o Y abaixo do menor dos outros homens (4,05).
  - Nos outros 12 homens, Y − XIST vai de +1,46 a +3,23. Nas 13 mulheres, vai de −3,43 a −9,18.
  - 56943 é também o doador com menos contagens (178.597).
- **Alcance:** pode haver núcleos de mais de um doador, contaminação ambiente ou erro de metadado. Não foi avaliado. O doador fica no primário, porque nenhuma exclusão foi pré-especificada.
- **Teste:** `test_d1_sexo_56943`.

## D1-3 — Quantidade de material e complexidade alinhadas com o grupo

- **Tipo:** `teto_de_evidencia`. É qualidade e material alinhados com o grupo, não contradição entre fontes. **Estado:** `candidato`.
- **Fonte:** `resultados/nucleos_por_doador.tsv` e `resultados.json` → `qc`.
- **O que diz** (post-mortem, sCJD contra controles):
  - poços da 1ª rodada: 2 contra 1 por doador;
  - núcleos: mediana de 1.704,5 contra 1.252,5;
  - contagens totais: mediana de 683.642 contra 955.926,5;
  - genes detectados: mediana de 21.352,5 contra 23.241,5.
- **Alcance:**
  - Junto com idade (AUC 0,91) e PMI (AUC 0,81), isso impede separar o efeito do grupo do efeito do material e da qualidade.
  - É o mesmo padrão do D1-2 do PR 2, que usou outro ensaio nos mesmos cérebros.
- **Teste:** `test_d1_material_e_complexidade`.

## TE-1 — Teto de evidência (para `IMPACTO.md` na consolidação)

- **Tipo:** `teto_de_evidencia`. **Estado:** `candidato`.
- **O que diz:**
  - O primário foi detectado: Δ = +0,720, IC [0,137; 1,303].
  - Com ajuste por sexo e idade (sensibilidade 2), o coeficiente do grupo é +0,501, com IC [−0,316; 1,318].
  - O MDE do coeficiente é 1,839 DP residual, contra 1,325 DP no primário.
  - Com este desenho, o grupo não se separa da idade.
- **Teste:** `test_sensibilidade2_e_mde`.

## D2 (só registradas, não testadas)

- **D2-1:** a maior parte da diferença do primário vem do componente down: a média dos z down é 0,555 menor em sCJD, o que responde por +0,555 dos +0,720. O componente down de 53846 vale −2,004, e nos outros doadores fica entre −0,645 e 0,693. Hipótese para um PR de exploração próprio, com plano escrito antes: se o componente down acompanha um único doador, a complexidade de biblioteca (D1-3) ou a composição celular. Nada foi testado aqui. É a mesma pergunta do D2-1 do PR 2.
- **D2-2:** checar, por núcleo, a mistura de sinais de sexo de 56943 (D1-2). Precisa do tar, que não é versionado.
- **D2-3:** o componente up de 56093 era −2,870 no bulk do PR 2 e aqui é +0,328. O valor extremo do PR 2 pode ser próprio daquela biblioteca (D1-2 do PR 2). Não foi testado.
