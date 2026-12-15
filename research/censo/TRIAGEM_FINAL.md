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

Pela regra do protocolo, o plano não muda. As correções entram como emendas datadas no `RELATORIO.md` do PR 3b, commitadas antes do download.

## Emendas previstas para o PR 3b (lista fechada)

As emendas do PR 3b ficam restritas a esta lista. O revisor do PR 3b confere duas coisas: que nenhuma emenda sai dela e que o commit das emendas vem antes do commit do download. Nenhuma muda o primário, a família, as sensibilidades ou a regra de decisão.

1. **Exposição prévia completa.** Além do item 1 do plano, o auditor viu no PR 2:
   - permutação exata: p = 0,0195 (diferença de médias) e p = 0,0370 (|t| de Welch);
   - família BH: Δ de +0,81 a +1,05, com q = 0,0748;
   - sensibilidade ponderada: +0,601; ajuste grupo + sexo: +0,791;
   - componente up do doador 56093: −2,870;
   - QC na matriz normalizada do depositante (DESeq2): o mesmo escore dá d = 2,00, contra 1,44 nos dados brutos (`GSE214373/RELATORIO.md`, QC). Isso pesa aqui porque a regra 4 deste plano usa os valores do depositante como alternativa;
   - o ajuste grupo + sexo + idade nos 14 doadores em comum. É o mesmo modelo da sensibilidade 2 deste plano, com coeficiente +0,964, IC 95% [−0,171; 2,099], p = 0,0876 e gl = 10. Está no commit `1d56992`, que só existe no branch `censo/02-GSE214373` e no PR #44, porque o PR 2 entrou por squash e depois reverteu essa emenda.

   A estatística da permutação foi fixada no plano depois de ver o PR 2.
2. **Divergência 1** (componente up), acima.
3. **Divergência 2** (Emenda 1 do PR 2 revertida). O manifesto de GSE214374 entra versionado no PR 3b, com o sha256 `b7be35a9…0dfb3c`, e um teste recalcula os números que o plano e esta triagem tiram dele:
   - 26 doadores (10 + 10 + 3 + 3);
   - 14 em comum com o PR 2 (5 sCJD e 9 controles);
   - idades médias de 70,4 e 83,7.
4. **O que não se conclui (confundimento conhecido antes do download).** Os números abaixo valem para os 10 × 10 doadores post-mortem, sem as biópsias.
   - Idade: sCJD de 57 a 77 anos, controles de 69 a 103.
   - PMI: em dias nos sCJD (48 a 288 h) e em horas nos controles (26 a 168 h). Em horas, os dois grupos se sobrepõem em parte.
   - Poços da 1ª rodada: 23 nos sCJD, 13 nos controles.
   - Por que o PMI não entra no modelo.
5. **TOST.** O texto segue o do PR 2: o TOST não passou ou passou, e tem pouco poder; nunca "não atingível". A variante fica fixada: Welch, com margens de ±0,8 × DP combinado. A proibição de "nulo forte" do plano continua valendo, mesmo que o TOST passe.
6. **Regras de leitura.**
   - A "1ª rodada" é uma inferência a partir de `Well location`.
   - Regra 4: a média por doador substitui a soma, e o vetor é reescalado para CPM.
   - O z das biópsias usa a média e o DP dos 20 doadores post-mortem.
   - Se a matriz trouxer símbolo em vez de ENSG, o caminho é: símbolo da assinatura → GeneID, pelas regras de símbolo exato ou sinônimo único do `GSE214373/MAPEAMENTO.md` → símbolo oficial do NCBI desse GeneID → igualdade exata com o nome da linha da matriz. Gene sem correspondência fica ausente, sem substituto.
   - Componente vazio: se, depois do mapeamento e da exclusão por variância zero, o componente up ou o down ficar vazio no escore primário ou em qualquer sub-assinatura da família, parar e perguntar, como na regra dos 20%. As três sub-assinaturas têm os dois componentes na assinatura congelada. O caso escapa da regra dos 20%: perder os 17 genes down é perder 15,3% dos 111. A sensibilidade 1 (só genes up) exige só o componente up. (Revisão do CodeRabbit no PR 3a.)
7. **sha256 fixados dos artefatos do PR 2 que o plano lê:**
   - `GSE214373/MAPEAMENTO.md`: `4e116c3f19cec07c03c291c7003ba2d584e8105655ca0cd0f6a3787366dfa2c0`. As regras não mudaram desde o congelamento; só entrou uma nota datada.
   - `GSE214373/resultados/escores_por_doador.tsv`: `d78658debf25a62f7215a30ef5e3b97ae3a93ca50907f3c1b21d3fb6add2dded`.

## Para o PR 4 (consolidação)

- `CATALOGO.json`: PXD050656 → espécie *Ovis aries*, classe C, status `fora_de_escopo_especie`. GSE214374 → status conforme o resultado do PR 3b, que vem antes do PR 4: analisado, ou "não avaliável (unidade)".
- `IMPACTO.md`: candidato `incoerencia_dado` + `correcao_interna` para o PXD050656 (mesmo tipo do IMP-001, GSE90977).
- `CATALOGO.json`, GSE214374: classe e `n_verificado` revistos conforme o PR 3b (26 doadores em 6 bibliotecas, se a ligação núcleo → doador funcionar; senão, "não avaliável (unidade)"). A regra de `scripts/verifica_catalogo.py` (linha 64, "6 bibliotecas") muda junto.
- `ATLAS_METADADOS.tsv`, linha 7 (GSE214374, `grupo:a_confirmar`): grupos e doadores conforme o manifesto, com o sha256 acima.
- `TRIAGEM.md`, linhas 9 (GSE214374, "doadores e condição a confirmar") e 11 (PXD050656, "composição não confirmada"): trocar pelas decisões desta triagem.
- `README.md` do censo, linha 44: a contagem de classes ("A 6 / B 11 / C 9") muda com o PXD050656 em C.
- `scripts/verifica_catalogo.py` (`CORRECOES`, linhas 50–66): regra para o PXD050656, com um teste análogo a `test_gse90977_fora_do_escopo_humano` (`tests/test_censo_catalogo.py`). O perfil `consolidacao` do gate exclui `scripts/`, então o PR 4 precisa declarar o perfil que usa para mudar esse arquivo.

## Para um PR de fundação futuro (fora do caminho do censo)

- Criar um perfil de gate só para planos (`planos/`, `PLANO.md`, `TRIAGEM_FINAL.md` e o teste do catálogo). Hoje o `--perfil fundacao` aceita qualquer arquivo em `research/censo/`.
- Harmonizar a frase de `PLANO.md` "plano novo entra em PR de consolidação" com a prática deste PR, um PR só de planos.
- Fazer o teste exigir que o conjunto `planos/*.md` seja igual ao conjunto registrado em `PLANO.md`. Hoje só os planos já registrados são conferidos.
