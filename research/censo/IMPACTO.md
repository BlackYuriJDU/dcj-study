# Registro de impacto

Taxonomia e exigências de `verificado`: `PROTOCOLO.md` §6. Um item só muda de estado com as quatro exigências cumpridas e citadas na própria linha.

| ID | Tipo | Estado | Achado | Fonte (arquivo:linha / hash) | Teste que reproduz | Segunda rota | Alcance |
|---|---|---|---|---|---|---|---|
| IMP-001 | incoerencia_dado + correcao_interna | **candidato** | GSE90977 listado como humano de sCJD no catálogo local, mas é camundongo (*Mus musculus*, 16 amostras) no GEO oficial | `research/catalogo_datasets_prionicas_CJD.md:18` (linha 8 do catálogo: "Transcriptômico (RNA-seq cérebro sCJD)"); também `research/datasets_publicos.md:19` | `tests/test_censo_catalogo.py::test_gse90977_fora_do_escopo_humano` (confere que `CATALOGO.json` o marca como *Mus musculus*/classe C; **não** reconsulta o GEO) | Parcial: o resumo do PMID 28449707 (artigo citado pelo catálogo) descreve um modelo de camundongo humanizado de sCJD além de tecido humano; isso é compatível, mas não prova a espécie da série GEO | Diz: GSE90977 não entra no censo como sCJD humana. Não diz nada sobre o artigo, que usa tecido humano além do modelo. Falta para `verificado`: GEO MINiML/SOFT de GSE90977 rebaixado com sha256 (`atualiza_catalogo.py --rede`) |
