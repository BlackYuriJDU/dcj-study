# Achados não pré-especificados (Trilho B)

Regras: `PROTOCOLO.md` §5. D1 = anomalia de dado barata, confirmável na hora; D2 = hipótese maior, só em PR próprio. Vagas de PR de exploração usadas: **0 de 3**.

Nos PRs de dataset o registro fica em `research/censo/<ACC>/ACHADOS.md` e é consolidado aqui depois do merge.

| ID | Nível | PR de origem | Achado | Rótulo | IMPACTO | Estado |
|---|---|---|---|---|---|---|
| A1 | D1 | PR 1 (GSE124571) | GSE90977 é *Mus musculus*, não sCJD humana | `incoerencia_dado` | IMP-001 | verificado (PR 4; sujeito à exceção E3) |
| A2 | D1 | PR 1 (GSE124571) | CTRL_3 × CTRL_4 mais correlacionados que a réplica técnica com a original | `incoerencia_dado` | IMP-003 | candidato |
| D1-1 | D1 | PR 2 (GSE214373) | O `overall_design` descreve outro desenho (o do snRNA-seq de GSE214374) | `incoerencia_dado` | IMP-004 | candidato |
| D1-2 | D1 | PR 2 (GSE214373) | Complexidade de biblioteca alinhada com o grupo | `teto_de_evidencia` | IMP-005 | candidato |
| D1-3 | D1 | PR 2 (GSE214373) | "ENSEMBL transcripts" no metadado; as linhas são genes | `incoerencia_dado` | IMP-006 | candidato |
| D1-1 | D1 | PR 3b (GSE214374) | `Well location` do manifesto × `bc1_well` dos núcleos: 23 de 26 divergem | `incoerencia_dado` | IMP-009 | candidato |
| D1-2 | D1 | PR 3b (GSE214374) | Sexo de 56943: XIST e Y intermediários | `incoerencia_dado` | IMP-010 | candidato |
| D1-3 | D1 | PR 3b (GSE214374) | Poços, núcleos e complexidade alinhados com o grupo | `teto_de_evidencia` | IMP-011 | candidato |
| D2-1 | D2 | PR 2 e PR 3b | O sinal do primário vem sobretudo do componente down (17 genes); em GSE214374, o doador 53846 sozinho tem componente down de −2,004 | `hipotese` | — | só registrado; não testado |
| D2-2 | D2 | PR 3b (GSE214374) | Checar por núcleo a mistura de sinais de sexo de 56943 | `hipotese` | (IMP-010) | só registrado; não testado (a revisão independente do PR 3b viu XIST e Y por poço: exposição prévia) |
| D2-3 | D2 | PR 3b (GSE214374) | O componente up de 56093 era −2,870 no bulk (PR 2) e é +0,328 no snRNA-seq | `hipotese` | — | só registrado; não testado |

Os D2 só podem ser examinados em PR de exploração próprio (`censo/expl-<slug>`), com plano escrito e mesclado antes, rótulo `hipotese` e a mesma verificação independente. Abrir um deles depende de pergunta ao mantenedor (prompt mestre, exceção E4). Nenhum foi aberto até o PR 4.
