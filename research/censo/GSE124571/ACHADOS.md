# Achados não pré-especificados — PR 1 (GSE124571)

Registro local do Trilho B (PROTOCOLO §5). A consolidação em `ACHADOS_NAO_PRE_ESPECIFICADOS.md` e `IMPACTO.md` fica para o PR de consolidação, depois do merge. Este PR não edita esses arquivos.

## A1 — GSE90977 é *Mus musculus* (verificação de espécie; segunda rota para IMP-001)

| Campo | Valor |
|---|---|
| Classe | D1 (anomalia de dado) |
| Tipo de impacto | `incoerencia_dado` |
| Estado sugerido | candidato a `verificado`; a decisão cabe ao PR de consolidação |
| Fonte 1 | `dados/GSE90977_family.soft.gz`, sha256 `b2fe43a34e20688a48f9aa64850530eea065ff682156ad2dc24f91c2cb932857`: `!Series_platform_taxid = 10090`, `!Series_sample_taxid = 10090`, `!Platform_organism = Mus musculus`, 16 de 16 `!Sample_organism_ch1 = Mus musculus`, plataforma GPL13112 |
| Fonte 2 (rota independente: outro formato e outro arquivo do GEO) | `dados/GSE90977_family.xml.tgz` (MINiML), sha256 `870f60304b7b8a768335b370e9ba3ed611683b3f7bd8cf42703d450811455471`: 17 de 17 `<Organism taxid="10090">Mus musculus` (16 amostras + plataforma) |
| Teste | `tests/test_censo_GSE124571.py::test_gse90977_especie_mus_musculus` (lê os dois arquivos versionados) |
| Alcance | O título da série diz "Altered Ca+2 homeostasis induces Calpain-Cathepsin axis activation **in sCJD**", mas todas as amostras são de camundongo (Con120/180, MM120/180, 4 réplicas cada; RNA-seq). O achado diz que **GSE90977 não é dado de sCJD humana** e, pelo protocolo, é classe C (`fora_de_escopo_especie`). Não diz nada sobre a qualidade do estudo nem sobre o artigo associado. |

## A2 — CTRL_3 × CTRL_4 mais correlacionados que o par réplica técnica × original

| Campo | Valor |
|---|---|
| Classe | D1 (anomalia de dado), **não confirmada** |
| Tipo de impacto | `incoerencia_dado` (candidato) |
| Estado sugerido | `candidato` |
| Fonte | `dados/GSE124571_series_matrix.txt.gz`, sha256 `b8fa4e0d3547a9cab27ccdde72cba3cf1833b53d06f694e91f57e29935092b6d`; r de Pearson em log2 sobre 24.525 sondas |
| Observação | r(CTRL_3 = GSM3536972, CTRL_4 = GSM3536973) = 0,99582 > r(sCJD_2, réplica) = 0,99550. É a maior correlação entre amostras distintas da série. |
| Rodada 1 | Os pares mais correlacionados são, em geral, de numeração adjacente (CTRL_3×4, CTRL_5×6 = 0,9910, CTRL_1×2 = 0,9869). |
| Rodada 2 | O sexo inferido (genes do Y) não separa CTRL_3 de CTRL_4 (ambos F). Mas CTRL_1 (M) e CTRL_2 (F) também são o vizinho mais próximo um do outro: a correlação alta entre números adjacentes ocorre entre indivíduos comprovadamente distintos. |
| Leitura | A forma mais simples é estrutura de processamento (ordem, chip ou lote), e não duplicata. O dado público não tem identificador de chip nem de lote para decidir. Duas rodadas usadas; não se explora mais neste PR. |
| Teste | `tests/test_censo_GSE124571.py::test_achado_a2_correlacao_ctrl3_ctrl4` |
| Alcance | Não afirma que CTRL_3 e CTRL_4 sejam o mesmo doador. Afirma que a série tem estrutura de correlação por ordem de amostra que o metadado não explica, o que reforça o limite "lote não avaliável" do relatório. Se o par fosse um único doador, o n de controles cairia para 9; esse cenário não foi analisado porque não é sensibilidade do plano. |

## D2 — hipóteses maiores

Nenhuma registrada. A predominância de genes super-expressos na assinatura (94 de 111) é coerente com o resumo do artigo e é descritiva; não abre hipótese nova.
