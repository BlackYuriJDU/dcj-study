# Triagem final dos condicionais (PR 3a)

Decisão, só com metadados públicos, sobre os dois acessos condicionais do censo: plano pré-registrado ou "não avaliável". Data das consultas: 2026-12-15. Nenhum dado de análise foi baixado neste PR.

| ID | Decisão | Motivo | Fonte (rota 1) | Fonte (rota 2) |
|---|---|---|---|---|
| GSE214374 | **plano pré-registrado** ([`planos/GSE214374.md`](planos/GSE214374.md)) | 26 doadores identificáveis pelo manifesto (10 + 10 post-mortem; 3 + 3 biópsias); dado processado de 66 MB, abaixo do limite; acesso aberto. Condição de parada no plano: se a matriz processada não permitir ligar núcleo a doador, a série vira "não avaliável (unidade)" | `GSE214374_sample_manifest.csv.gz`, sha256 `b7be35a9d0b0528ee193516f38e419bdbf636b6f72668efdc932c6344e0dfb3c` (lido nesta triagem; entra versionado, com este sha256, no PR do GSE214374, por decisão do mantenedor de 2026-12-15) | `GSE214374_series_matrix.txt.gz`, sha256 `f48286ed99afc00c9ea23c972edbc0f2b3ca37615f049aff010278043f48299f` (6 GSM, Parse Evercode snRNA-seq, NextSeq 500, *Homo sapiens*); listagem do FTP `suppl/` (2 arquivos: 66 MB e 563 bytes) |
| PXD050656 | **não avaliável: fora de escopo (espécie)** | É proteômica de líquor de **ovelha** (*Ovis aries*, scrapie natural: controles sadios, pré-clínicos e clínicos), não de sCJD humana. O `CATALOGO.json` o lista como *Homo sapiens*, classe B, `pendente_verificacao`. A correção do catálogo fica para o PR 4 (zero-conflito) | PubMed PMID 39520708 (doi:10.1080/01652176.2024.2424837; o artigo que o catálogo local associa ao acesso, linha 7, PMC11552261): MeSH "Sheep", "Scrapie"; o resumo diz "cerebrospinal fluid proteome in an animal prion disease: preclinical and clinical sheep affected with natural scrapie, and healthy sheep" | Texto do artigo no bucket aberto do PMC (`PMC11552261.1.xml`, sha256 `9885bc16a0fbb571a19cfdbe097d6c2aa02e3c11a6aefbfe18451550e73f6c69`), na declaração de disponibilidade de dados: "The mass spectrometry proteomics data have been deposited to the ProteomeXchange Consortium via the PRIDE partner repository with the dataset identifier PXD050656". Nos métodos: ovelhas Rasa Aragonesa (12 sadias; 18 com scrapie, das quais 5 pré-clínicas) |

## Lacunas declaradas

- A página do PRIDE (`www.ebi.ac.uk`) não foi consultada: o host não está liberado na rede da sessão. A espécie do PXD050656 vem do artigo que declara o depósito (duas rotas acima), não do registro do repositório. Para `verificado` no `IMPACTO.md`, falta consultar o PRIDE ou o ProteomeCentral.
- O artigo do GSE214374 (Dimitriadis et al.) não está no PubMed; nenhuma alegação publicada da série foi lida. O plano testa a assinatura do próprio censo.

## Divergências entre o plano congelado e o PR 2 final (o plano não é editado)

O plano `planos/GSE214374.md` foi congelado antes das últimas mudanças do PR 2. Duas passagens da `exposicao_previa` ficaram desatualizadas:

- O item 1 diz que "os genes up vão no sentido oposto". O PR 2 final diz menos: o componente up não é detectado em nenhum sentido (IC inclui 0), e a estimativa negativa é puxada por um doador (56093).
- O item 2 cita "PR 2, Emenda 1". Essa emenda foi revertida por decisão do mantenedor (2026-12-15), e o manifesto de GSE214374 não ficou no PR 2.

Pela regra do protocolo, o plano não muda. As duas correções entram como emendas datadas no `RELATORIO.md` do PR 3b, commitadas antes do download, junto com os outros pontos da revisão independente deste PR. Nenhuma delas muda o primário, a família, as sensibilidades ou a regra de decisão.

## Para o PR 4 (consolidação)

- `CATALOGO.json`: PXD050656 → espécie *Ovis aries*, classe C, status `fora_de_escopo_especie`; GSE214374 → status `plano_pre_registrado`.
- `IMPACTO.md`: candidato `incoerencia_dado` + `correcao_interna` para o PXD050656 (mesmo tipo do IMP-001, GSE90977).
- `CATALOGO.json`, GSE214374: classe e `n_verificado` revistos conforme o PR 3b (26 doadores em 6 bibliotecas, se a ligação núcleo → doador funcionar; senão, "não avaliável (unidade)"). A regra de `scripts/verifica_catalogo.py` (linha 64, "6 bibliotecas") muda junto.
- `ATLAS_METADADOS.tsv`, linha 7 (GSE214374, `grupo:a_confirmar`): grupos e doadores conforme o manifesto, com o sha256 acima.
- `TRIAGEM.md`, linhas 9 (GSE214374, "doadores e condição a confirmar") e 11 (PXD050656, "composição não confirmada"): trocar pelas decisões desta triagem.
