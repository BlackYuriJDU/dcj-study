# CHANGELOG — memória entre sessões

> Este arquivo não é um diário. É o **contexto que uma sessão nova não tem**.
>
> Regra: cada entrada declara **o que mudou**, **quais arquivos** e **qual comando
> de aceite** prova que o número ainda vale. Sem comando de aceite, a entrada não
> entra. O aceite é externo à conversa — roda sem mim, sem contexto, sem confiança.
>
> Verificação completa: `node pipeline/acceptance/run.mjs`
> Registry: `pipeline/acceptance/registry.json`

---

## 2027-01-02 — Plano da Camada B: replicar o pQTL de GAL3ST1, público antes do dado

- `research/pqtl_replicacao/`: pré-registro da replicação do pQTL de GAL3ST1 no Fenland
  (n = 10.708, acesso liberado em 2/1) e no deCODE (n = 35.559, servidor em manutenção até 4/1).
  **Só plano**: nenhum arquivo das duas coortes foi aberto, e o plano entra na `main` antes disso,
  que é exatamente o que o braço anterior não fez (`CORRECOES.md`).
- Duas correções de desenho em relação ao braço anterior, e uma que o braço anterior não tinha:
  o estado da colocalização e o limite do efeito viraram **saídas separadas**, com a margem de
  equivalência de ±0,05 DP fixada aqui e o limite vindo do intervalo observado, não do poder; o
  AGES ficou **fora da meta**, porque ele e o deCODE são os dois islandeses e o texto completo de
  Gudjonsson 2022 não diz se há participantes em comum; e a regra de escala exige ler os métodos de
  cada coorte antes de somar beta (no AGES, o texto traz Box-Cox e nada sobre padronização; a do
  Fenland está no material suplementar, ainda não lido; a do deCODE não foi conferida).
- Precisão esperada, calculada antes de abrir qualquer arquivo
  (`research/pqtl_replicacao/scripts/poder.py`): erro-padrão de 0,00715 DP na meta primária
  (Fenland + deCODE, n = 46.267), menor efeito detectável de 0,0450 DP a 5×10⁻⁸ e meia-largura do
  IC 95% de 0,0140 DP, contra 0,0412 no AGES sozinho.
- Contagem do núcleo: 682 → 694 testes, 43 → 44 módulos (`tests/test_pqtl_replicacao.py`).

- Comando de aceite: `python3 -m pytest tests/test_pqtl_replicacao.py -q -rs`

## 2026-12-31 — Programa de pesquisa, e o revisor automático na main

- `research/programa/`: ordem de trabalho do que vem depois da camada de proteína. Três camadas
  imediatas (sintaxina-6 no líquor de pacientes, replicação do pQTL em amostras maiores, a
  discordância célula-animal) e três subidas de meses (dossiê de alvo da sintaxina-6, julgamento do
  eixo sulfatídeo, atlas aberto da história natural da sCJD com simulador de ensaio). **Não é
  pré-registro:** cada braço ainda congela e publica o seu plano antes de ler o dado.
- `research/programa/ARTE_PREVIA.md`: o portão de arte prévia que o programa exige, **rodado antes do
  merge**, com o que foi buscado, em que índice, o que foi lido em texto completo, as citações literais
  e o estado de cegueira braço a braço. Ele corrigiu cinco afirmações deste PR (`CORRECOES.md`).
- **Segunda passada do portão, com outras redações e outro índice** (`ARTE_PREVIA.md` §5): achou um
  segundo camundongo de sintaxina-6 (Hill e col. 2026, Acta Neuropathol 151:44,
  doi:10.1007/s00401-026-03009-2), em que a mesma deleção **muda** o curso de uma tauopatia, o que dá
  escopo à frase "age na instalação, não no curso"; o primeiro GWAS de sCJD em população chinesa (A R e
  col. 2026, doi:10.1002/alz.71999), que reporta p = 0,58 nos nossos dois loci; um preprint com
  randomização mendeliana de STX6 para sCJD a partir de líquor (doi:10.64898/2026.02.12.26345733, **só
  o resumo**); e a S11 Fig de Hummerich 2024, uma grade de poder que existe mas nunca foi apontada para
  STX6 nem GAL3ST1.
- **Camada D, com a conta pronta:** os `p = 0,58` do GWAS chinês **não são falha de replicação**. Com
  143 casos e 301 controles, no limiar de replicação de um locus declarado de antemão (α 0,05), a
  coorte veria com 80% de poder apenas OR ≥ 1,50 (STX6) e ≥ 1,54 (GAL3ST1); contra os efeitos europeus
  de 1,16 e 1,18 o poder é de 18% e 19%. Controle positivo: a mesma rotina reproduz o MDE de
  descoberta que o próprio artigo publica (2,469 contra 2,40, erro de 2,9%).
- **INV da Camada A rodado antes de congelar o plano:** os anexos de Bentivenga 2026 trazem as 797
  proteínas em todas as 7 comparações (5.579 linhas), nada filtrado por FDR, com log2FC bruto e beta
  ajustado por idade e sexo. A sintaxina-6 está num painel só, então o caveat da réplica não se aplica
  a ela, e o painel traz a **sintaxina-16** como controle de especificidade da mesma família SNARE.
  Nenhuma célula de log2FC, beta, P ou Q foi lida.
- **Revisão fria independente deste PR**, por subagente sem o contexto do trabalho e com a tarefa de
  refutar as seis alegações de manchete: confirmou quatro, refutou parcialmente uma e qualificou outra.
  Os oito erros que ela achou estão corrigidos no mesmo PR (`CORRECOES.md`), inclusive um referente
  invertido na ponte de escala (apagar o gene dá OR 0,33, não 3,0), uma citação errada no `FONTES.tsv`
  e quatro testes que passavam com o número errado.
- **Peça nova encontrada na literatura:** Mammana 2025 — citação convencional Bentivenga 2026,
  doi:10.1186/s40478-025-02168-9 — mediu 797 proteínas no líquor de 126 pacientes de sCJD e 42
  controles, e a sintaxina-6 está no painel. Só a presença foi conferida, e por **fonte independente
  que não mede sCJD** (Mravinacová 2020, doi:10.3390/ijms21249425); a busca literal por `STX6`,
  `Syntaxin` e `syntaxin` no texto completo não retorna nada. Nenhum valor dela foi lido e nenhum anexo
  `.xlsx` foi aberto, para o plano poder ser publicado antes.
- **Resultado de reprodução, já nesta entrada:** refazendo a tabela 1 de Hill 2025
  (doi:10.1007/s00401-025-02946-8) por **oito rotas**, a taxa de ataque agregada é 27/51 em Stx6+/+
  contra 19/56 em Stx6-/-, razão de chances de Mantel-Haenszel 3,0, e o p do genótipo **vai de 0,042 a
  0,085** conforme o método, sempre na mesma direção. A OR de 2,19 que o artigo mostra na linha
  "Combined" é a **bruta**, sem ajuste por dose, enquanto o P = 0,0500 dele vem de uma logística com
  genótipo e dose; ajustar por dose afasta a estimativa do nulo e alarga o intervalo até incluir 1
  (0,996 a 9,009). O intervalo publicado não se reproduz por Wald, perfil nem exato condicional, e o
  artigo não declara o método: fica como não reproduzido. No mesmo artigo, o tempo de incubação não
  muda (139 dias contra 140,5), que é o lado animal da predição da subida 1, com estimativa. Não entra
  no `FINDINGS.md`: é insumo de plano, não achado do projeto.
- **GWAS de duração e idade de início da sCJD (GCST90435377 e GCST90435378)** só tinham sido usados
  no agregado do genoma, em `research/inflacao_gwas_rota2/`. Os nossos loci nunca foram olhados neles
  **por nós** — mas Hummerich 2024, que depositou os arquivos, já diz em texto que STX6 e GAL3ST1 não
  modificam os fenótipos clínicos, sem estimativa, intervalo, MDE ou equivalência. A subida 1 passa a
  medir esse limite em vez de reivindicar ineditismo (`CORRECOES.md`, 31/12/2026).
- **Acesso externo conferido na fonte, não suposto:** Fenland no Synapse exige conta e autoassinatura
  (sem certificação nem perfil validado), o arquivo da sintaxina-6 do UK Biobank PPP não tem restrição
  nenhuma, e o deCODE é aceite de termos na página, com o servidor de download em manutenção anunciada
  até 2027-01-04.
- PR #104 mergeado: revisor automático de PR. **Precisa do segredo `OPENCODE_API_KEY`**, senão falha
  em todo PR novo.
- Aceite: `python -m pytest tests/test_programa.py -q` e `python3 -I research/programa/scripts/poder.py`.
  As oito rotas do camundongo saem do script só com a biblioteca padrão e são reconferidas no teste por
  `statsmodels` e `scipy` (segunda rota).

## 2026-12-29 — Camada de proteína dos três loci: sintaxina-6 no líquor colocaliza, GAL3ST1 fica indeciso

- `research/proteina_gal3st1/`: braço novo, com `PRE_REGISTRO.md` congelado por sha256 e commitado antes de ler qualquer dado de locus (commit `63d0590`), mas só publicado no mesmo push dos resultados. Colocalização do risco de sCJD com o nível medido da proteína do próprio gene, em oito arquivos públicos de sumário completo (líquor e soro de GAL3ST1, STX6 e PRNP, mais plasma afro-americano e soro de Shetland para GAL3ST1).
- **Resultado novo:** o alelo de risco no STX6 anda com mais sintaxina-6 no líquor (+0,121 DP, IC 95% +0,076 a +0,167, z +5,23, p = 1,7×10⁻⁷) e risco e proteína compartilham um sinal (PP.H4 0,980; 0,827 em p12 = 10⁻⁶; `coloc.susie` 0,979, um conjunto crível por traço). Concorda em direção com Küçükali 2025, em cérebro (PP.H4 0,9917 em ROSMAP DLPFC, no depósito dele).
- **Pergunta primária (GAL3ST1): indeterminada.** Sem sinal cis nos dois arquivos grandes (\|z\| máximo 3,56 e 2,84); PP.H4 0,028 no líquor e 0,023 no soro, com a massa em PP.H1. O soro levaria um efeito de 0,12 DP a \|z\| ≥ 4 com 99% de probabilidade (77% a 5×10⁻⁸); abaixo de 0,05 DP nada é excluído. Pela letra do plano essa janela sairia da análise, porque a conferência de build falhou: o resultado é por regra emendada (`EMENDAS.md`, item 8). Os quatro arquivos são de aptâmero, então "o missense não muda a quantidade" e "o aptâmero não acompanha a proteína" não se separam aqui.
- `preprint/sulfatideo/manuscript.md`: a seção 3.7 dizia que a camada de proteína seguia sem teste. Deixou de dizer: traz o teste, a sensibilidade, o controle positivo e o limite; §5 ganha a limitação 12, §7 passa a declarar três planos e o que não foi seguido neles, e entram seis referências, 17 a 21 e 24 (Western 2024 é a 17); as antigas 17, 18 e 19 viram 22, 23 e 25. Nenhum número da versão 2 muda. A versão 3 ainda não foi depositada.
- `FINDINGS.md` (duas linhas novas), `site/achados.json` (texto nas duas línguas, revisado), `research/README.md`, `CHANGELOG.md`.
- Conferido duas vezes: `pipeline/lib/coloc_abf.py` e `coloc` 5.2.3 em R batem até a quarta casa nos oito conjuntos; `susieR` 0.14.2 confirma um sinal só no par do líquor de STX6.
- Releitura antes da segunda revisão: pareamento pela cadeia oficial do Ensembl no lugar da tolerância de 2 pb (nenhum veredito muda) e cinco frases corrigidas, uma delas a que usava pQTL em trans de VTN e CFH como controle do aptâmero do GAL3ST1 (`CORRECOES.md`, `EMENDAS.md` item 7).
- Segunda revisão independente, por outra sessão: os números foram refeitos com código próprio e bateram; oito afirmações do texto caíram e estão em `CORRECOES.md` (terceira leva). As principais: o plano não era público antes dos resultados, "os quatro GWAS públicos" não são todos (faltavam deCODE e Fenland), e a amostra de líquor não é de pessoas saudáveis.
- Aceite: `python -m pytest tests/test_proteina_gal3st1.py tests/test_sulfatideo_cerebro.py tests/test_site_dados.py -q`.

## 2026-12-29 — Dados do site gerados da pesquisa

- `site/`: `achados.json` traz o texto de cada linha do `FINDINGS.md` para leigos, em inglês e português; `gera_dados.py` junta esses textos com os números do repositório; o CI grava o resultado na branch `site-dados` depois dos testes verdes na `main`. Nenhum número publicado muda.
- `tests/test_site_dados.py`: uma linha do `FINDINGS.md` nova ou alterada barra o PR até o texto do site ser revisto (`site/README.md`).
- `FINDINGS.md`: a linha do teto dos SNPs comuns dizia "same" no relatório, mas as linhas novas da inflação entraram no meio e o atalho passou a apontar para a pasta errada; agora traz o link de `research/teto_herdabilidade/`.
- Falta o site passar a ler esses dados e o autor cadastrar o segredo `VERCEL_DEPLOY_HOOK`; sem ele, o CI só grava os dados.
- Aceite: `python -m pytest tests/test_site_dados.py -q` e `python3 -I site/gera_dados.py`.

## 2026-12-29 — Apêndice de Jones 2020 lido e comparado com a herdabilidade e a inflação

- `research/inflacao_gwas/APENDICE_JONES2020.md`: leitura do apêndice, que não abria por captcha. Nenhuma conclusão cai. Ele não informa intercepto; só 8,6% dos controles usaram o array dos casos; com a composição por país, o teste fica mais contrário à genética sozinha.
- A escala observada do h² de 0,26 passa a ser chamada de inferência (`CORRECOES.md`). Emendas novas nas três pastas; `FINDINGS.md`, `OPEN_QUESTIONS.md` e os três READMEs acompanham. Nenhum número anterior muda.
- Aceite: `python -m pytest tests/test_apendice_jones2020.py -q`.

## 2026-12-29 — A inflação do GWAS da sCJD: técnica ou genética em LD baixo?

- `research/inflacao_gwas/`: teste nas direções (autovetores) do LD, só com dados públicos. A genética sozinha exigiria h² de 4,4 na escala observada (máximo 2,68), se a correção do LD estiver certa. Veredito formal "indeterminado": duas sensibilidades exigidas pelo plano não repetiram o principal, e uma parte genética não está excluída.
- `research/inflacao_gwas_rota2/`: segunda análise da mesma pergunta, em paralelo e com outra calibração: inflação de 1,046 (IC95% 1,018 a 1,074), também "indeterminado".
- Revisão conjunta (emendas 3 e 4): de onde vem a força do teste (`scripts/cortes.py`), o h² de 0,18 dos autores e a conferência do sinal trocado em GCST90435377 e GCST90435378 (`scripts/confere_sinal.py`).
- PRNP, GAL3ST1 e STX6 seguem abaixo de 5×10⁻⁸ corrigidos; p < 10⁻⁵ cai de 213 para 145 variantes.
- Atualiza `research/teto_herdabilidade/RELATORIO.md` (nota datada, números intactos), `FINDINGS.md`, `OPEN_QUESTIONS.md` (item 10), `CORRECOES.md` e `research/README.md`. Nenhum número anterior muda.
- Aceite: `python -m pytest tests/test_inflacao_gwas.py tests/test_inflacao_gwas_rota2.py -q`.

## 2026-12-28 — Herdabilidade da sCJD: intercepto, escala e teto dos SNPs comuns

- `research/teto_herdabilidade/`: LDSC próprio (igual ao pacote oficial) e modelo LDAK-Thin no GCST90001389. O h² publicado (0,26) só sai com intercepto fixo em 1; livre, é 0,041 (ep 0,040). A causa da inflação fica em aberto.
- O teto com genética comum perfeita: 195 mil participantes no caso mais favorável do plano (5 anos, 1% do topo). O veredito depende do desenho: 97 mil com 10 anos. Trata a ressalva "não limitam" de `research/teto_prevencao/`, que recebeu a atualização nas duas línguas.
- Revisão (emenda 3, `scripts/revisao.py`): condições do veredito, IC dos 80%, escala de suscetibilidade dos três loci e o h² de 0,18 que os autores obtiveram com LDSC (Hummerich 2024, tabela S6), que não bate com o nosso e fica em aberto.
- `FINDINGS.md`, `OPEN_QUESTIONS.md` (item 10), `research/README.md` e os três READMEs. Nenhum número anterior muda.
- Aceite: `python -m pytest tests/test_teto_herdabilidade.py -q`.

## 2026-12-29 — Artigo do sulfatídeo, versões 2 e 3

- **Versão 2** (que estava só na branch): entra `Correspondence: arthur@lithofoundation.org`, que a
  seção 3.2.2 do guia do PCI Genomics exige. Publicada no Zenodo em 28/12, 10.5281/zenodo.25705923.
- **Versão 3**: entra o item 7 da seção 5, sobre o que o PP.H4 não separa quando as duas variantes
  candidatas estão em LD alto, com as frases correspondentes no resumo e na seção 3.1, e a referência
  17 (o artigo da simulação de métodos, que o PR #97 trouxe para a main). As referências 17 e 18
  trocaram de lugar, porque a ordem é a de citação. Nenhum resultado ou número muda.
- O r² de 0,92 entre rs2267158 (30.950.360) e rs2267161 (30.953.295) foi recalculado das dosagens dos
  503 genomas europeus em `research/sulfatideo_gal3st1/dados/ld_1000g_eur_gal3st1.tsv.gz`: r² 0,9176.
  As taxas de falsa colocalização vêm da Tabela 1 e da tabela de células de
  `research/simulacao_metodos/RELATORIO.md`.
- **Correção do item 7, no mesmo dia e antes do depósito.** A revisão do PR #103 apontou três erros na
  primeira redação, confirmados nas fontes: o denominador das taxas (regiões dentro da célula, não
  células), o prior que falta na célula âncora (os 39,7% e 37,5% são de p12 = 5×10⁻⁶; com o p12 = 10⁻⁵
  do texto principal a mesma célula dá 52,0% e 47,5%) e a frase que afirmava limitar a taxa deste
  locus, que o artigo da simulação proíbe levar para outros dados. Detalhes em `CORRECOES.md` e em
  `preprint/sulfatideo/REVISAO.md`. Nenhum resultado muda, e nenhum DOI traz o texto errado.
- O teste do item deixou de comparar frases fixas:
  `tests/test_sulfatideo_cerebro.py::test_ressalva_de_ld_alto_do_item_7` recalcula o r² do painel e lê
  as taxas de `research/simulacao_metodos/resultados/resumo.json`.
- **Correção da seção 3.7, também antes do depósito.** "No *GAL3ST1* protein QTL is available" é
  falso: o GWAS da proteína GAL3ST1 no soro (Gudjonsson 2022, GWAS Catalog GCST90090264, 5.353
  islandeses, GRCh37) é público. A camada segue sem teste aqui, e o depósito de Küçükali 2025 não
  traz proteína de GAL3ST1. A frase errada está nas versões 1 e 2, que já estão no Zenodo; a 3
  corrige. Entra a referência 16 e a numeração seguinte anda uma casa.
- PDF refeito (md5 8b588f1bf830eb9b914d76ddb5becca2). A versão 3 vai ao Zenodo com as duas correções.
- Aceite: `python -m pytest tests/test_sulfatideo.py tests/test_sulfatideo_cerebro.py tests/test_textos.py tests/test_metadados_citacao.py -q` e `make corpus`.

## 2026-12-28 — Simulação de métodos, fases 1 e 2 (branch `sim/validacao-metodos`)

- `research/simulacao_metodos/`: `coloc.abf` e `coloc.susie` em dados 100% sintéticos, com plano congelado por sha256 antes de simular. Fala do método, não da doença. Os detalhes da fase 2 foram congelados antes de rodá-la.
- Nenhum número publicado muda e `pipeline/` não foi tocado. Resultados e critérios que falharam: `RELATORIO.md` da pasta.
- `verificacao/11-simulacao-metodos/`: conferência cega da fase 1 rodada em 28/12; 133 de 133 valores dentro da tolerância. Ela propôs uma verificação melhor que a nossa bateria (V8, `scripts/extra_v8.py`), adotada em `tests/test_bateria_simulada.py`. A fase 2 não foi conferida às cegas. `tests/test_metadados_citacao.py` passa a contar só pacotes com arquivo de resultado.
- Artigo (`artigo/manuscrito.md`): autoria única, sem financiamento e sem conflitos, confirmados pelo autor em 29/12. Segue como rascunho sem revisão humana.
- Lacuna achada: nenhum teste cobria a inversão de alelos de `no_painel` (correção de 23/12). Fechada pela entrada seguinte.
- Aceite: `python -m pytest tests/test_simulacao_metodos.py tests/test_metadados_citacao.py -q` e `make corpus`.

## 2026-12-28 — Testes contra erros já corrigidos

- `tests/test_bateria_simulada.py`: a inversão de alelos de `no_painel` (`CORRECOES.md`, 23/12), que nenhum teste cobria; os p12 padrão dos dois métodos; e a calibração em desenho equilibrado, com 1.000 regiões 100% sintéticas e semente fixa, proposta pela conferência cega da simulação de métodos. Só testes: nenhum número muda.
- Aceite: `python -m pytest tests/test_bateria_simulada.py -q`.

## 2026-12-28 — Artigo STX6 × mieloides, versão 2: a segunda sonda do microarray

- O Fairfax mede STX6 com duas sondas e só uma tinha sido usada, sem aviso (`CORRECOES.md`). Plano G (`research/onda2_stx6/nota/PLANO_G.md`), scripts `g_*`, dados em
  `research/onda2_stx6/dados_sonda2/` e resultados em `nota/sonda2/resultados/`. Com a segunda sonda, o LPS 2 h não passa a regra de robustez e o IFNγ 24 h passa.
- `preprint/stx6_mieloide/`: versão 2, com aviso no topo, §3.8 e Tabela 2; resumo, métodos, discussão e conclusão dizem que o resultado depende da sonda. Nenhum número da versão 1 muda.
- `FINDINGS.md`, `REVIEW.md`, os três READMEs, `research/onda2_stx6/RELATORIO.md` (§5d) e `NOTA.md` dizem o mesmo.
- Zenodo: versão 2 em 10.5281/zenodo.25705655, no lugar da 1 (25619566), que continua acessível. O PDF é o versionado aqui
  (md5 fb706fafd982e38d377ab8355f395a83): mudar o texto pede outra versão lá.
- Aceite: `python -m pytest tests/test_manuscrito_stx6.py tests/test_textos.py -q` e `make corpus`.

## 2026-12-25 — Preprint principal, revisão 2: dois erros corrigidos e registro do Zenodo trocado

- `preprint/manuscrito_preprint.md` e PDF: o líder do GAL3ST1 não está no promotor (§4.2) e os n do GTEx no §4.6 são 175 e 209 (`CORRECOES.md`). Nenhum resultado muda. Cabeçalho com "revision 2" e aviso no topo.
- O preprint no Zenodo ganha uma versão nova, 10.5281/zenodo.25620677, no lugar da de 13/12/2026 (25161606), que trazia 90,5%. O PDF é o versionado aqui
  (md5 5c2fd3382ecf4b9e4e8807e483b61ede): mudar o texto pede outra versão lá.
- `tests/test_textos.py`: o teste que travava o n errado lê agora o relatório de conferência; entra o da posição do GAL3ST1.
- Aceite: `python -m pytest tests/test_textos.py tests/test_metadados_citacao.py -q` e `make corpus`.

## 2026-12-25 — v0.5.4 publicada: DOI de versão e registro do artigo do sulfatídeo

- A release v0.5.4 saiu no GitHub (commit c57bf6e) e o Zenodo a arquivou com o DOI de versão 10.5281/zenodo.25620067 (lido na API do Zenodo). O DOI-conceito não muda.
- `CITATION.cff`, os três READMEs e a referência 17 do artigo do sulfatídeo citam o DOI de versão. No artigo, depois da v0.5.4, também entrou a lista de siglas, e a declaração de IA passou a dizer que três referências (conjuntos de dados) foram conferidas no Zenodo.
- O artigo do sulfatídeo vai para o Zenodo como preprint, 10.5281/zenodo.25620074 (CC BY 4.0), com o PDF versionado aqui (md5 fbb3db5f7715475411b50e90a1314056): mudar o texto pede uma versão nova lá.
- Aceite: `python -m pytest tests/test_metadados_citacao.py tests/test_sulfatideo_cerebro.py -q` e `make corpus`.

## 2026-12-25 — v0.5.4: artigo do sulfatídeo versão 1, nota STX6 publicada e afiliação

- Artigo do sulfatídeo (`preprint/sulfatideo/`): Figura 1, seção 2.6 (tamanho de amostra), declarações do PCI Genomics, referências na ordem de citação e PDF com linhas numeradas
  (`make pdf-sulfatideo`). Entra `research/sulfatideo_cerebro/dados/genes_gal3st1_b37.tsv` (Ensembl GRCh37). Nenhum resultado muda.
- Nota STX6 × mieloides publicada no Zenodo como preprint (10.5281/zenodo.25619566, CC BY 4.0). Antes de publicar: origem dos eQTL corrigida e seção 3.7 (`CORRECOES.md`).
  O PDF versionado é igual ao do Zenodo (md5 3ccce62f9de6b9f9c03d24cd0b76be7e): mudar o texto pede uma versão nova lá.
- Afiliação volta a "Independent Researcher, Brazil" em todos os textos (`CORRECOES.md`).
- `CORRECOES.md`: a entrada do sulfatídeo de 24/12 dizia que nada daquilo estava numa versão publicada; os valores do cérebro e a frase do chr17 estavam na v0.5.3.
- `gera_preprint_pdf.py`: expoentes e subscritos de verdade, itens de lista separados, títulos presos ao texto e `--linhas`.
- Versão e data da v0.5.4 em `CITATION.cff`, `.zenodo.json` e no manuscrito. O registro do preprint principal no Zenodo (25161606) ainda traz o valor errado de 90,5%; trocar depende do autor.
- Aceite: `python -m pytest tests/test_sulfatideo_cerebro.py tests/test_manuscrito_stx6.py tests/test_metadados_citacao.py -q` e `make corpus`.

## 2026-12-24 — Sulfatídeo: conferência cega 10, imagem conferida na fonte e artigo v0.2

- Entram `research/sulfatideo_cerebro/` e `preprint/sulfatideo/` (branch `prereg-pleiotropia-neuro`). Os recortes dos seis GWAS de imagem foram baixados de novo e versionados; os 56 PP e os 32 z reproduzem.
- `coloc.susie` nas janelas de imagem (emenda 5, regra de leitura publicada antes de rodar): confirma GAL3ST1 e derruba a leitura de FADS1/2.
- Conferência cega 10 registrada (`verificacao/10-sulfatideo-gal3st1/`, 193 comparações). Achou um erro de escala no teste do cérebro (`CORRECOES.md`). A contagem de conferências passa a nove nos READMEs, `REVIEW.md` e `FINDINGS.md`.
- Artigo do sulfatídeo v0.2: título, resumo, seção 3.6 e discussão rebaixados. Não enviado a lugar nenhum.
- `REVIEW.md` e o formulário de revisão passam a cobrir também o resultado do GAL3ST1 (perguntas 7 a 10).
- `CHANGELOG`: a entrada da afiliação (abaixo) não dizia que a contagem de testes do núcleo subiu de 485 para 486 (READMEs, guias de desenvolvedores e `tests/test_docs_i18n.py`).
- Aceite: `python -m pytest tests/test_sulfatideo.py tests/test_sulfatideo_cerebro.py tests/test_metadados_citacao.py -q`, `python3 -I verificacao/scripts/concordancia.py` e `make corpus`.

## 2026-12-24 — Afiliação do autor igual em todos os textos

- Litho Foundation, Brazil, no preprint (PDF regerado), `CITATION.cff`, `.zenodo.json`, READMEs e `REVIEW.md` (`CORRECOES.md`). Vale para a próxima release; a v0.5.3 não muda.
- Guias para leigos: "cerca de 2.009 amostras", porque o número é estimado.
- Aceite: `python -m pytest tests/test_metadados_citacao.py tests/test_docs_i18n.py -q` e `make corpus`.

## 2026-12-24 — v0.5.3 publicada: DOI de versão na citação

- A release v0.5.3 saiu no GitHub (commit 4c1bd75) e o Zenodo a arquivou com o DOI de versão 10.5281/zenodo.25589164 (lido na API do Zenodo). O DOI-conceito não muda.
- `CITATION.cff` e os três READMEs: o DOI de versão passa da v0.5.2 para a v0.5.3. A nota STX6 × mieloides continua citando a v0.5.2, que é a versão usada nela.
- `CORRECOES.md`: registra que a versão corrigida saiu.
- Aceite: `python -m pytest tests/test_metadados_citacao.py tests/test_consistencia_docs.py -q` e `make corpus`.

## 2026-12-23 — v0.5.3 pronta para publicar

- Versão e data em `CITATION.cff`, `.zenodo.json` e no cabeçalho do manuscrito; nota de correção e §8 do preprint citam a v0.5.3; PDF regerado. Nenhum resultado muda em relação à `main`.
- A release leva para o Zenodo as correções feitas depois da v0.5.2 (STX6 98,1%, GAL3ST1 em duas variantes comuns, GTEx v8). **Falta o autor criar a release no GitHub**; o DOI de versão só existe depois disso.
- Se a release sair em outro dia, mudar a data nos três arquivos, rodar `make pdf`, `python pipeline/scripts/rehash_evidence.py --write` e `node corpus/validation/make_release.mjs`, nessa ordem (os testes e `make corpus` forçam a coerência).
- READMEs, `FINDINGS.md` e `REVIEW.md`: são oito conferências cegas, e uma delas achou um erro (`CORRECOES.md`).
- Aceite: `python -m pytest tests/test_metadados_citacao.py -q` e `make corpus`.

## 2026-12-23 — teto da prevenção: a tradução em inglês recebe as correções da portuguesa

- `research/teto_prevencao/RELATORIO.en.md`: faltavam a correção da frequência (MAF), a linha do alelo de risco conferido e a nota sobre Bishop 2009. Nenhum número muda.
- `tests/test_teto_prevencao.py`: cada linha da tabela, nas duas línguas, é conferida com o `teto.json`; as duas versões têm de trazer as mesmas correções datadas.
- Aceite: `python -m pytest tests/test_teto_prevencao.py -q`.

## 2026-12-23 — comparação com a análise pública ssri-m (versão reduzida do #55) e regra para escolher temas (do #50)

- `research/comparacao_ssri_m/`: a lista de 2560 genes do ssri-m no GSE124571 vem de limma sem log2 e com a réplica técnica GSM3536990 contada como 11º caso. No critério do censo, 858 passam.
  Do repositório dele entram só gene, `logFC` e a anotação de amostras (MIT, commit 303a2d8); as tabelas estruturais de PRNP do #55 ficaram fora.
- `research/README.md`: cinco linhas a escrever antes de baixar dados (consequência, efeito plausível contra o detectável, novidade, destino, limite de rodadas).
- Aceite: `python -m pytest tests/test_comparacao_ssri_m.py -q`.

## 2026-12-23 — GAL3ST1 e sulfatídeo; pleiotropia (nulo)

- `research/sulfatideo_gal3st1/`: o sinal de risco no GAL3ST1 é o mesmo do sulfatídeo do sangue (PP.H4 0,999). Pré-registro de 21/12 (a54175e) no histórico; emenda 3 declara o desvio da poda,
  roda o `coloc.susie` que faltava e corrige erros do texto e um sinal trocado no cérebro. A MR fora do locus é exploratória: depende de dois instrumentos.
- `research/pleiotropia_neuro/`: nenhum locus compartilhado acima do nulo por permutação em seis doenças.
- `verificacao/10-sulfatideo-gal3st1/`: pacote cego pronto, ainda não rodado.
- Aceite: `python -m pytest tests/test_sulfatideo.py -q`; com R, `Rscript research/sulfatideo_gal3st1/scripts/coloc_susie.R` e `git diff --exit-code`.

## 2026-12-23 — fila de PRs: #42, #80 e #82 integrados

- #42: `research/poder_preclinico/` (casos de sCJD com sangue guardado perto do início). O pacote de conferência passou de 08 para 09, porque o 08 já era dos tipos celulares.
- #82: manuscrito STX6 mieloide com o escopo da conferência 07 e as variantes da sonda; PDF refeito.
- #80: `research/README.md` e `make help`. O índice ganhou as pastas criadas depois dele (onda 3, comparação com Küçükali, poder pré-clínico).
- Aceite: `make test && make corpus && python3 -I verificacao/scripts/concordancia.py`.

## 2026-12-23 — preprint corrigido e comparação gene a gene com Küçükali 2025

- `preprint/manuscrito_preprint.md` e o PDF: massa do STX6 98,1% (era 90,5%), GAL3ST1 em duas variantes comuns, GTEx v8 e 2.009 amostras (dizia v10 e 2.156). Nota de correção no topo.
  A versão no Zenodo (v0.5.2) continua com os valores antigos: publicar a próxima é passo do autor.
- `research/comparacao_kucukali_2025/`: PP.H4 por gene do depósito do artigo. O KIAA1614 chega a 0,978 num tecido (Mayo), ressalva agora no FINDINGS e no preprint.
- Aceite: `python -m pytest tests/test_textos.py tests/test_numeros_publicos.py tests/test_comparacao_kucukali.py -q`.

## 2026-12-23 — revisão da onda 3 e trava dos números publicados

- `tests/test_numeros_publicos.py`: todo número do resumo do preprint e da tabela dos três READMEs é comparado, em ordem, com o ledger e os relatórios. Antes, trocar um p-valor
  no preprint e rodar `rehash_evidence.py --write` passava em tudo.
- Onda 3: o eQTL do repouso perde a frase "é real". Com efeitos aleatórios, a média dos seis estudos de RNA-seq não está estabelecida (`pos_plano_efeitos_aleatorios.tsv`).
- `pipeline/acceptance/run.mjs` usa o Python do `.venv` quando ele existe.
- Aceite: `python -m pytest tests/test_numeros_publicos.py tests/test_onda3_r8.py tests/test_comparacao_kucukali.py -q`.

## 2026-12-23 — comparação com os números de Küçükali 2025

- `research/comparacao_kucukali_2025/`: os 11 valores pontuais publicados batem com os nossos, inclusive o fine-mapping corrigido hoje. O GTEx frontal só entra na faixa publicada com o arquivo v10.
- Aceite: `python -m pytest tests/test_comparacao_kucukali.py -q`.

## 2026-12-23 — sensibilidade do PP.H4 ao desvio-padrão da expressão

- `research/onda3_stx6_r8/resultados/pos_plano_sdy.tsv` e uma linha no relatório da onda 2: o ABF supunha desvio-padrão 1 sem declarar a sensibilidade. Nenhum veredito muda.
- Aceite: `python -m pytest tests/test_onda3_r8.py -q`.

## 2026-12-23 — o ledger confere o valor com a evidência e a fonte

- `corpus/validation/validate.mjs`: número diferente da evidência, ou ausente da linha citada, derruba o `make corpus`.
- Figura de Manhattan refeita; Welch, top-20 do QC e destino de `finemap_stx6.py` corrigidos (`CORRECOES.md`). Nenhum número publicado muda.
- Aceite: `python -m pytest tests/test_corpus_gates.py tests/test_stats_core.py tests/test_reprodutibilidade.py -q` e `make corpus`.

## 2026-12-23 — frequência do GWAS é MAF; frase falsa sobre o λ

- Relatório de conferência do GWAS, teto da prevenção (cenário novo, RR 2,03) e relatório do λ corrigidos (`CORRECOES.md`). Nenhuma conclusão muda.
- Aceite: `python -m pytest tests/test_teto_prevencao.py tests/test_confere_n_qtl_gwas.py -q` e `make corpus`.

## 2026-12-23 — fine-mapping: STX6 98,1% e GAL3ST1 no painel

- `pipeline/scripts/finemap_ld.py`: busca sempre as posições dos parceiros de LD e testa todos os rsIDs do líder. STX6 passa de 90,5% para 98,1%; GAL3ST1, de 0% para 100%.
  Relatórios ALL e EUR regerados; READMEs, guias e corpus atualizados; o preprint fica para a próxima versão (`CORRECOES.md`).
- Aceite: `python -m pytest tests/test_finemap_ld.py -q` e `make corpus`.

## 2026-12-23 — onda 3: STX6 mieloide com o eQTL Catalogue r8 e vizinhos do PRNP

- `research/onda3_stx6_r8/` (issues #75 e #71): três testes confirmatórios com plano commitado antes dos dados, em MacroMap e Nassiri 2025. O sentido
  replica com LPS por 6 h; a colocalização fica sem resposta; o eQTL do repouso aparece fora do Fairfax, com heterogeneidade alta. `scripts/parquet_r8.py` lê janelas do r8 (parquet sem índice):
  os blocos **não** vêm sempre em ordem, então nunca parar no primeiro acerto.
- `research/onda3_prnp_vizinhos/` (issue #77): rs17327121 também baixa SLC23A2, RASSF2 e PRND; a razão de Wald da onda 2 perde a leitura de "efeito de PRNP".
- `research/onda3_codon129_contagens/` (issue #76): contagens de Bishop 2009 no lugar dos riscos modelados; o teto de prevenção se mantém.
- `CORRECOES.md`: os caches rotulados "r8" são do release anterior. Nenhuma classe muda com o r8.
- Aceite: `python -m pytest tests/test_onda3_r8.py tests/test_onda3_codon129.py -q`.
## 2026-12-21 — índice de `research/`, `make help` e CodeRabbit no CONTRIBUTING

- `research/README.md` (novo): uma linha por análise (pergunta, por onde começar,
  conferência cega) e uma tabela das notas de literatura. Não cita número: os
  números ficam nos relatórios, onde os testes os conferem.
- `Makefile`: alvo `help`, que passa a ser o padrão. `make` sem alvo agora
  mostra os alvos em vez de criar o `.venv`; `make install` não muda.
- `CONTRIBUTING.md`: o CodeRabbit não comenta em todo PR (em PRs de fork ele só
  posta um resumo); o texto dizia que comentava. Nenhum número mudou.
- Aceite: `make help && make test && make corpus`.

## 2026-12-16 — selos no topo dos três READMEs

- `README.md`, `README.pt-BR.md`, `README.es.md`: o selo de licença antigo virou uma
  linha de selos no estilo rótulo/valor: Python 3.13 (versão do CI e do
  `requirements.txt`), R 4.5 com coloc e susieR (workflow `oraculo-r.yml`),
  Linux · GitHub Actions, licença MIT, genética estatística, só dados públicos e
  reprodutível (ligado ao guia de desenvolvedores). Cada selo liga a um arquivo
  do repositório que o comprova. Nenhum número mudou.
- Aceite: `python -m pytest tests/test_docs_i18n.py tests/test_consistencia_docs.py -q`
  (links relativos dos READMEs existem; selo do DOI presente).

## 2026-12-16 — nota STX6 × mieloides: DOI do Zenodo da release v0.5.2

- `preprint/stx6_mieloide/manuscript.md`: disponibilidade de dados cita a release usada,
  v0.5.2, com o DOI de versão 10.5281/zenodo.25290687 (lido na página do registro no
  Zenodo, snapshot do commit 74047c4). PDF regerado (7 páginas).
- `CITATION.cff`: DOI de versão passa de v0.5.1 para v0.5.2 (o DOI-conceito não muda).
- `pipeline/scripts/gera_preprint_pdf.py`: o destino do link é guardado antes de
  `sanear()`, então ênfase e troca de caracteres não alteram a URL; `'` escapado no href.
- Aceite: `python -m pytest tests/test_manuscrito_stx6.py tests/test_metadados_citacao.py -q`
  e `make pdf-stx6`.

## 2026-12-15 — nota STX6 × mieloides: Discussão do autor e PDF para o medRxiv

- `preprint/stx6_mieloide/manuscript.md`: Discussão, "Next test" e Conclusão do resumo
  trocadas pela leitura do autor (escrita em português e traduzida, sem mudar o sentido);
  saíram a linha de rascunho e a checklist do autor; "Use of AI" diz de onde vem a
  interpretação. Nenhum número dos Resultados mudou.
- `pipeline/scripts/gera_preprint_pdf.py`: aceita `ENTRADA.md SAIDA.pdf`; trata ⁺,
  links Markdown e larguras de coluna das tabelas; título do PDF vem do `# `.
  Novo alvo `make pdf-stx6` → `preprint/stx6_mieloide/manuscript.pdf`.
- Aceite: `python -m pytest tests/test_manuscrito_stx6.py -q` (9 testes) e `make pdf-stx6`.

## 2026-12-13 — issue #10 (colocalização com múltiplos sinais)

- Poder para um 2º sinal no GWAS (prompt 3 do pacote cego 03 do Claude
  Science): `poder_segundo_sinal_stx6.py` (`make poder-susie`, ~10 min) →
  `relatorio_poder_segundo_sinal_stx6.md` + `poder_segundo_sinal_stx6_simulacoes.tsv`.
  200 simulações por cenário, z ~ N(Rλ, R), 2º sinal em variante com r² < 0,2
  com a líder. Desfecho principal (após revisão do CodeRabbit): conjunto da
  líder E outro conjunto com a variante simulada; 25 / 63 / 112 / 141 de 200
  para z marginal 3/4/5/6 (LD do painel; bootstrap 37 / 71 / 112 / 136);
  falsos 2º sinais 1/200 e 0/200. "Variante recuperada" (contagem antiga, sem
  exigir a líder) fica como coluna à parte. O Claude Science, às cegas em R,
  recontado com o mesmo desfecho: 37 / 67 / 111 / 149; IC 95% se sobrepõem. Prompts 1 e 2 do pacote bateram com o gabarito em tudo.
  Manuscrito §4.6 e limitações, guias de cientistas. Aceite:
  `pytest tests/test_susie_rss.py -k poder` (TSV → relatório; sementes
  reprodutíveis; IC exato × scipy).

- `pipeline/lib/susie_rss.py`: SuSiE-RSS (IBSS sobre estatísticas suficientes,
  como `susieR::susie_rss` 0.14.2 pelo caminho de `coloc::runsusie`),
  `coloc.susie` (coloc 5.2.3; reusa `coloc_abf.combinar`) e o diagnóstico
  z × LD do susieR (`estimate_s_rss`, `kriging_rss`), em biblioteca padrão.
- `obter_ld_1000g.py` (`make dados-ld`) → `pipeline/data/ld_1000g_eur_stx6.tsv.gz`:
  dosagens de 503 europeus do 1000 Genomes phase 3 (GRCh37) para 388 das 390
  variantes harmonizadas (2 sem registro no painel). O LD é de REFERÊNCIA.
- `coloc_susie_stx6.py` → `relatorio_coloc_susie_stx6.md`: STX6 tem 1 sinal no
  GWAS e 1 no eQTL, conjuntos sobrepostos, `coloc.susie` H4 = 0,9598
  (p12 = 5e-6; 0,9795 com p12 = 1e-5, igual ao coloc.abf). KIAA1614 tem 4
  sinais de eQTL (um sem efeito marginal, p = 0,31) e nenhum colocaliza com o
  GWAS (maior H4 = 0,0101 com p12 = 5e-6, 0,0200 com 1e-5; H3 ≥ 0,908). λ = 0,0037 (GWAS), 0,0953 (eQTL STX6),
  0,0614 (eQTL KIAA1614); nenhuma variante suspeita de troca de alelo.
  Sensibilidades (sem palindrômicas, só k = 5, n do eQTL = 1.000) não mudam
  as conclusões.
- Oráculo R: `coloc_susie_R.R` roda susieR 0.14.2 + coloc 5.2.3 reais;
  `confere_coloc_susie_R.py` confere sinais, conjuntos, PIP, lbf, V, ELBO e
  PP.H0–H4 (|Δ| ≤ 1e-6; observado ≤ 1,3e-7) e o diagnóstico (logLR ≤ 0,05,
  mesmas suspeitas). Saídas versionadas em `pipeline/data/*_coloc_susie_R_output.tsv`;
  o workflow `oraculo-r.yml` passa a rodá-las.
- Manuscrito: §3.5 (método), §4.6 (parágrafo novo), resumo, discussão,
  limitações (LD de referência pode criar ou esconder sinais), referências
  13–15 (Wallace 2021; Zou 2022; 1000 Genomes 2015, conferidas no PubMed).
  Guias de cientistas nas três línguas. Hash do manuscrito atualizado no corpus.
- Aceite: `pytest tests/test_susie_rss.py` (19 testes; inclui o relatório
  versionado × script) e o job `coloc-r` do `oraculo-r.yml`.

## 2026-12-09 — issue #13 (KIAA1614 × STX6)

- `fontes_qtl.py` recebe o gene como parâmetro (STX6 continua o padrão; caches e
  hashes de STX6 inalterados). `obter_eqtl_gene.py` + workflow `eqtl-gene.yml`
  baixam os eQTL de KIAA1614 (ENSG00000135835, conferido no Open Targets por
  busca e por consulta direta) nos mesmos cinco conjuntos, mesma janela e mesmo
  formato; caches e `proveniencia_qtl_kiaa1614.tsv` vêm do run 48436752845. Dois
  runs independentes deram o mesmo SHA-256 para CommonMind e ROSMAP, e o mesmo
  workflow conferiu os caches de STX6 idênticos ao remoto.
- `coloc_kiaa1614.py` → `relatorio_coloc_kiaa1614.md`: na meta, KIAA1614 tem
  PP.H3 = 0,9997 e PP.H4 = 4×10⁻⁶ (STX6, mesmas 390 variantes: PP.H4 = 0,9796).
  O eQTL mais forte de KIAA1614 (rs12144934, p = 1,9×10⁻²⁰) não tem sinal no
  GWAS (p = 0,85); os conjuntos críveis de 95% não têm variante em comum. Só o
  GTEx_v10 DLPFC sozinho dá PP.H4 = 0,81. Um segundo eQTL de KIAA1614 escondido
  pelo modelo de uma variante causal não fica excluído: o gene-alvo continua em
  aberto (issue #10). Parágrafo novo no §4.6 do manuscrito e nas três docs de
  cientistas.
- O oráculo R (`oraculo-r.yml`) passa a rodar também a entrada de KIAA1614, e
  `confere_oraculo_r.py` confere PP.H3 e PP.H4 do resumo do R (≤ 1e-6), não só
  o SNP.PP.H4.
- Os caches de KIAA1614 têm exatamente as mesmas variantes que os de STX6
  (testado), por isso a entrada versionada de STX6 reproduz o relatório sem o
  GWAS completo.
- Aceite: `pytest tests/test_coloc_kiaa1614.py tests/test_obter_eqtl_gene.py` e
  o job `coloc-r` do workflow `oraculo-r.yml`.

## 2026-12-09 — release v0.5.1

- Versão em `CITATION.cff` e `.zenodo.json` passa a v0.5.1 (PRs #17, #18 e
  #19: figuras no PDF, oráculo R no CI, sensibilidade sem palindrômicas,
  sobreposição de doadores do GTEx e GWAS chinês). DOI de versão da v0.5.1:
  10.5281/zenodo.24989976 (conceito: 10.5281/zenodo.22164909).
- `ancestralidade_eas.py` entra em `make relatorios-offline` e no conjunto
  esperado de `test_makefile_tem_alvo_que_regenera_todos_os_relatorios`.
- Disponibilidade dos dados do GWAS chinês: a declaração do artigo (PMC13774030)
  informa depósito no Genome Variation Map, GVP000095; acesso e conteúdo ainda
  não conferidos.
- Aceite: `python -m pytest tests/ -q` e `make -n relatorios | grep ancestralidade_eas`.

## 2026-12-09 — issues #14 (GWAS chinês) e #15 (doadores do GTEx)

- **#15:** `harmoniza.rho_nulo` estima a correlação dos z entre GTEx_v10
  DLPFC e cerebelo nas variantes nulas (ρ = 0,260; 305 variantes) e
  `harmoniza.meta_gls_par` faz a meta por GLS com esse ρ. Nova seção em
  `relatorio_coloc_meta_stx6.md`: PP.H4 0,9796 (independentes), 0,9796 (GLS),
  0,9795 (sem cerebelo), 0,9796 (sem DLPFC); com p12 = 10⁻⁶, 0,8268–0,8277.
  A cota "todos os doadores em comum com correlação de expressão 1" (ρ =
  0,991) dá 0,5973, mas com peso negativo no cerebelo em 520 variantes:
  fica como diagnóstico do cenário descartado, não como correção. Frase nova
  nas limitações do manuscrito; docs de cientistas atualizadas.
- **#15, segunda revisão do CodeRabbit:** as linhas viram análise de
  sensibilidade, não correção: o ρ = 0,26 vem de variantes escolhidas pelos
  próprios z e pode estar enviesado. A meta por GLS é refeita numa grade de ρ
  (0,26; 0,5; 0,9; 0,97; 0,99; 0,991): PP.H4 ≥ 0,979 até ρ = 0,97 e 0,5973 em
  ρ = 0,99. Pesos negativos passam a ser contados nas 390 variantes casadas
  (antes: 520 em todas as variantes da meta). Se ρ não puder ser estimado, a
  análise principal segue e a sensibilidade fica marcada como indisponível.
- **#14:** `ancestralidade_eas.py` gera `relatorio_gwas_chines.md` com o que o
  GWAS chinês (A R et al., Alzheimer's & Dementia 2026, doi:10.1002/alz.71999)
  reporta para PRNP, STX6 e GAL3ST1 (p = 0,078, 0,58, 0,58) e o poder da
  amostra (143/301) para os efeitos europeus: 0,15 a 0,22, com OR com sinal
  e frequências do alelo de efeito supostas (STX6 nas duas orientações da
  MAF europeia; GAL3ST1 de 0,2 a 0,8). A declaração de disponibilidade do
  artigo (PMC13774030) informa depósito no Genome Variation Map, GVP000095;
  acesso e conteúdo ainda não conferidos. Revisão do CodeRabbit no PR #19: a primeira versão
  usava |beta| (OR invertido em relação ao mostrado) e dizia que p = 0,58 era
  o resultado "mais provável"; os dois erros foram corrigidos, e as docs
  passaram a ter os números de ρ, do PP.H4 corrigido (0,9795 a 0,9796; antes
  arredondado para "0,980") e do poder conferidos contra o cálculo.
- **Segunda rota:** ρ, os PP.H4 e os poderes foram calculados antes por
  implementação independente (NumPy/SciPy) e são os valores de referência
  dos testes novos.
- **Aceite:** `make test` → 299 passed; `make corpus` → OK.

---

## 2026-12-09 — issues #11 (palindrômicas) e #12 (oráculo R no CI)

- **O que mudou:** (1) `coloc_meta_stx6.py` refaz a colocalização sem as 59
  variantes palindrômicas (A/T, C/G), nos priors padrão e com p12 = 10⁻⁶; nova
  seção em `relatorio_coloc_meta_stx6.md`: PP.H4 0,9796 → 0,9807 (padrão) e
  0,8277 → 0,8355 (p12 = 10⁻⁶), com 331 variantes; a linha "ainda não há
  análise sem as palindrômicas" sai das docs de cientistas; (2) workflow
  `oraculo-r.yml` (manual, semanal e em PRs que tocam a colocalização) instala
  R 4.5 + `coloc` 5.2.3 por conda-forge, roda `coloc_crosscheck_R.R` e
  `confere_oraculo_r.py`, que falha sem `input_md5`, com alelo divergente,
  variante faltando ou |Δ SNP.PP.H4| > 1e-12; a saída do R vira artefato. O
  job `consistencia` não depende de R.
- **Segunda rota:** os quatro PP.H4 da tabela de palindrômicas foram
  calculados antes por uma implementação independente (NumPy/SciPy, fora do
  repo) e entram como valores de referência no teste.
- **Arquivos:** `pipeline/scripts/{coloc_meta_stx6,confere_oraculo_r}.py`,
  `.github/workflows/oraculo-r.yml`, `pipeline/reports/relatorio_coloc_meta_stx6.md`,
  `tests/{test_coloc_pipeline,test_coloc_abf}.py`, `docs/*/cient*.md`,
  `docs/en/scientists.md`, `corpus/**`, `README*.md`.
- **Aceite:** `make test` → 279 passed; `make corpus` → OK; o workflow
  `oraculo-r.yml` verde no PR.
- **Oráculo R executado (2026-12-09):** o primeiro run do `oraculo-r.yml`
  (run 48230435377; R 4.5.3, `coloc` 5.2.3 do conda-forge) rodou o
  `coloc_crosscheck_R.R` novo, e a conferência estrita passou: diferença
  máxima por variante 1,83e-15, `input_md5=fadce8ef…`. A saída nova (com MD5 e
  alelos) passa a ser a versionada; o teste do formato antigo foi invertido
  (`test_saida_r_versionada_passa_no_modo_estrito`) e
  `relatorio_validacao_coloc_R.md` regerado. Fecha o pendente A3 da auditoria
  da v0.5.0.
- **Revisão do #17 (CodeRabbit):** as imagens do manuscrito usam caminhos
  relativos ao próprio manuscrito (`../pipeline/reports/figuras/…`), que um
  leitor de Markdown resolve; `gera_preprint_pdf.py` e o teste resolvem do
  mesmo lugar. O teste do PDF conta só as imagens que não são máscara de
  transparência (`/SMask`) e exige exatamente 3.

---

## 2026-12-09 — figuras no preprint (verificação independente da v0.5.0)

- **O que mudou:** (1) o PDF do preprint passa a embutir as figuras 1–3 com
  legenda (`gera_preprint_pdf.py` lê `![legenda](caminho)` do Markdown); até a
  v0.5.0 o PDF não tinha nenhuma figura; (2) rótulos e títulos das figuras em
  inglês, sem "(real)"; (3) a linha tracejada dos volcanos fica no maior p com
  FDR < 0,05, e não em p = 0,05 nominal, que deixava pontos cinza acima dela;
  (4) título da §4.2 passa de "Independent replication" para "Reproduction …
  in the same summary statistics", alinhado ao vocabulário de 2026-12-03.
- **Verificação independente que motivou a entrada** (fora do repo, outra
  implementação): PP.H4 = 0,979605 (diferença por variante ≤ 3,7e-14 contra a
  saída do `coloc.abf`); GSE160208 742 estimáveis / 441 com q < 0,05, MYD88 q
  3,11e-05, CSF1 q 5,63e-05; 12/12 referências conferidas no Crossref. Não
  refeitos: λ do GWAS completo e a execução do `coloc_crosscheck_R.R` novo.
- **Arquivos:** `pipeline/scripts/{gera_figuras,gera_preprint_pdf}.py`,
  `pipeline/reports/figuras/*.png`, `preprint/manuscrito_preprint.{md,pdf}`,
  `tests/test_figuras_preprint.py`, `corpus/evidence/evidence.jsonl`,
  `corpus/releases/corpus-v0.1.json`, `README*.md`, `docs/**`.
- **Aceite:** `make test` → 272 passed; `make corpus` → OK; o PDF tem as 3
  figuras (`test_pdf_embute_as_figuras`).
- **Não é:** release. A tag `v0.5.0` continua apontando para `e63e6a8`; a
  v0.5.1 depende de autorização.

---

## 2026-12-08 — issue #6: nove achados prioritários triados

- **O que mudou:** (1) `coloc_abf.log_abf` calcula log(1−r) como log V − log(W+V)
  (antes perdia dígitos e quebrava com EP ≪ √W) e recusa β/EP não finitos;
  (2) mediana com n par = média dos dois do meio (`gwas_fonte.mediana_ordenada`,
  usada por `lambda_gc` e pelo QC) — λ do GWAS completo muda na 8ª casa, 1,0587
  publicado não muda; (3) caches de eQTL/sQTL conferidos pelo SHA-256 antes de
  ler e antes de gravar o download; `registra_proveniencia_qtl.py --remoto` sem
  rede falha; (4) `obter_gwas.py` trata HTTP 416 (parcial completo) mandando o
  arquivo para o MD5; (5) `validate.mjs` procura chave privada em qualquer
  arquivo do corpus; `make_release.mjs` anula `approved_by/approved_at` quando o
  conteúdo muda; (6) crosscheck com o R confere input_md5 e alelos por variante
  e recusa posição repetida; o `.R` grava esses campos (não executado aqui, sem
  R); (7) `gse160208:claim:005` corrigido: MYD88 (q 3.11e-05) e CSF1
  (q 5.63e-05) têm FDR<1e-4 — o claim antigo dizia o contrário; (8) licença do
  subconjunto do miRTarBase registrada como não confirmada (mantido por decisão
  do autor até a conferência dos termos).
- **Já resolvido antes:** `registra_proveniencia_qtl.py:75` (cache ausente não
  é regravado como vazio) — o código atual já recusa `--escrever`.
- **Arquivos:** `pipeline/lib/{coloc_abf,gwas_fonte,fontes_qtl}.py`,
  `pipeline/scripts/{qc_gwas_gcst90001389,obter_gwas,registra_proveniencia_qtl,crosscheck_coloc_R}.py`,
  `pipeline/scripts/coloc_crosscheck_R.R`, `corpus/validation/{validate,make_release}.mjs`,
  `corpus/**`, `pipeline/reports/relatorio_{qc_gwas_gcst90001389,validacao_coloc_R}.md`,
  `pipeline/data/README.md`, `tests/**`, `README*.md`, `docs/**`.
- **Aceite:** `make test` → 268 passed, 0 skipped; `make corpus` → OK;
  `registra_proveniencia_qtl.py --remoto` → 10/10 idênticos ao eQTL Catalogue;
  `obter_gwas.py` com `.part` completo → 416 → MD5 confere.

## 2026-12-08 — metadados de citação v0.5.0, numeração do manuscrito e fine-mapping

- **O que mudou:** (1) seções de Resultados renumeradas (§4.5 seguia para §4.7;
  agora §4.6 é a colocalização STX6), com referências cruzadas nos READMEs e nota
  em `CORRECOES.md`; (2) `CITATION.cff` passa a `v0.5.0` e ao DOI-conceito
  10.5281/zenodo.22164909 (deixa o DOI da v0.4, 23173672); (3) `.zenodo.json`
  criado — com ele presente o Zenodo ignora o `CITATION.cff` ao arquivar a
  release; (4) `tests/test_metadados_citacao.py` impede que título, versão,
  autores, licença e data divirjam entre `CITATION.cff`, `.zenodo.json` e o
  cabeçalho do manuscrito; (5) Métodos e Limitações deixam de dizer que
  SuSiE/FINEMAP exigem genótipos: SuSiE-RSS e FINEMAP aceitam estatísticas-resumo
  com matriz de LD, e o limite real é a falta de LD da própria amostra;
  (6) data do manuscrito = data prevista da release (2026-12-08; se a release
  sair em outra data, mudar nos três arquivos — o teste força a coerência);
  (7) hash do manuscrito atualizado no ledger e manifesto regerado.
- **Nota:** a contagem "196" da entrada de 2026-12-07 está correta para aquele
  commit (`be5eb76`: 196 coletados) e foi mantida.
- **Arquivos:** `preprint/manuscrito_preprint.md`, `README*.md`, `docs/**`,
  `CITATION.cff`, `.zenodo.json`, `CORRECOES.md`, `tests/test_metadados_citacao.py`,
  `tests/test_consistencia_docs.py`, `corpus/evidence/evidence.jsonl`,
  `corpus/releases/corpus-v0.1.json`.
- **Aceite:** `make test` → 251 passed, 0 skipped; `make corpus` → validate OK,
  manifesto em dia. O PDF ainda não foi regenerado (fica para o pré-voo da
  release, `make pdf`).

## 2026-12-07 — v0.5 reconciliada, corpus ingerido e repo enxuto

- **O que mudou:** (1) a v0.5 do PR #1 (correção do STX6) foi reconciliada com o
  corpus local; a conclusão vigente é PP.H4 = 0.9796 na meta de 5 coortes
  (0.8277 com p12 = 1e-6), não mais H4 ≈ 0; (2) o corpus foi atualizado para os
  números v0.5 (441/742, 89/865, λ = 1.0587) e a colocalização entrou como
  `dcj-gwas:claim:007`; (3) materiais fora do escopo de pesquisa saíram do
  repo; (4) o dump de 24 MB do miRTarBase virou o subconjunto de 19 KB dos 5
  miRNAs do estudo (`obter_mirtarbase.py`), e os 10 `.tbi` órfãos saíram;
  (5) material privado foi movido para fora do repo; (6) o PDF v0.5 foi
  regenerado.
- **Arquivos:** `preprint/manuscrito_preprint.pdf`, `corpus/**`,
  `pipeline/data/mirtarbase_MTI_hsa5.csv`, `pipeline/scripts/obter_mirtarbase.py`,
  `pipeline/scripts/gera_figuras.py`, `pipeline/scripts/analise_integrada_cerebro_sangue.py`,
  `pipeline/acceptance/registry.json`, `tests/**`, `README*.md`, `Makefile`,
  `.gitignore`, `.gitattributes`.
- **Aceite:** `python -m pytest tests -q -rs` → 194 passed, 2 skipped (GNU make
  ausente no Windows; CI Linux roda os 196); `node corpus/validation/validate.mjs`
  → EXIT=0; `node corpus/validation/make_release.mjs --check` → EXIT=0;
  `node pipeline/acceptance/run.mjs` → 5/5; `python pipeline/scripts/gera_preprint_pdf.py`
  → PDF com título `dcj-study preprint v0.5`.
- **Tamanho:** 44,10 MB rastreados → **2,91 MB** (149 arquivos); o GWAS de
  197 MB continua fora do git, baixado por `obter_gwas.py` com MD5.
- **Não é:** coorte nova, replicação independente, mediação ou descoberta nova.
  O resultado do STX6 reproduz Jones 2020 e Küçükali 2025; é colocalização, não
  mediação.

## 2026-11-03 — Revisão de literatura 2026: rótulos, ensaios e evidência externa de pós-GWAS

- **O que mudou:** (1) rótulos de `cad5-ko` e `crispra-2026` corrigidos: as duas telas medem PrP/PrPC (superfície; abundância), não propagação nem fenótipo priônico; (2) `findings/prion-integrated.md` deixou de afirmar que nenhuma colocalização foi executada: o `pipeline/` rodou colocalização do STX6 (resultado dependente de prior), ainda **não ingerida** no corpus; (3) nova evidência externa, abstract-only e não recalculada, de duas análises pós-GWAS (STX6, PDIA4) e do nocaute de *Stx6* em camundongo: snapshot `corpus/evidence/external/stx6-multiomics.json`, 5 linhas de evidência e `prion-integrated:claim:002` (sem número novo); (4) `research/estado_da_arte_dcj.md`: ION717 reaberto (n=85 no registro), efavirenz recrutando desde 14/04/2026, nova linha ALN-6457; (5) docstring de `analise_gse160208.py` alinhada ao código (Welch + BH-FDR, nenhuma lógica alterada); (6) licença NC do CRISPRa confirmada por 3 fontes, depósito dos dados não localizado.
- **Arquivos:** `corpus/{studies,findings,claims,evidence,releases}/**`, `research/{estado_da_arte_dcj,atualizacao_literatura_2026-11-03,mega_pesquisa_prion_integrated_2026-11-03}.md`, `pipeline/scripts/analise_gse160208.py` (só docstring), `CHANGELOG.md`.
- **Aceite:** `node corpus/validation/validate.mjs` → EXIT=0; `node corpus/validation/make_release.mjs --check` → EXIT=0; `python -m pytest tests -q` → 37 passed.
- **Atenção:** `node pipeline/acceptance/run.mjs` falha em `nfl-mde-evidence` neste ambiente Windows porque o check `nfl-mde-repro` regrava `relatorio_mde_nfl_slope.md` com CRLF (hash diferente do LF versionado). A falha é anterior a esta entrada e não foi corrigida aqui; rodar esse suite também regrava `pipeline/data/mde_nfl_slope.json` e `alphagenome_loci_plan.json`.
- **Não é:** colocalização nova, fine-mapping novo, nem extração dos 531 hits do CRISPRa.

## 2026-11-01 — GWAS: tabela 1/10, reprodução no mesmo sumstats e sanitização

- **O que mudou:** a tabela de n por estrato do preprint publicava exatamente 2× a amostra sistemática de 1/10 (631.449 de 6.314.492); corrigida para 162.618 / 266.332 / 164.460 / 38.039, com a amostragem declarada. O claim `dcj-gwas:claim:006` passou de `contested` para `supported`. O GWAS deixou de ser descrito como "independent replication" e passou a "reproduction in the same summary statistics with an independent pipeline" (preprint §4.2, CITATION, evidência, claims/findings). GSE160208 reenquadrado como reprodução independente no mesmo dataset. Documentação alinhada ao mesmo vocabulário. Corpus sanitizado (token do caso → `biology-lead`/`dcj-study`); `.gitattributes` LF; PDF regenerado.
- **DOI:** mantidos os papéis distintos — `22164909` (concept, badges dos READMEs) e `23173672` (version, CITATION); `22164910` segue barrado pelo gate. Nenhuma mudança de identificador.
- **Arquivos:** `preprint/manuscrito_preprint.md`, `preprint/manuscrito_preprint.pdf`, `CITATION.cff`, `corpus/{claims,evidence,findings,numbers,studies,validation,releases}/**`, `.gitattributes, `CHANGELOG.md`.
- **Aceite:** `node corpus/validation/validate.mjs` → EXIT=0; `node corpus/validation/make_release.mjs --check` → EXIT=0; `python pipeline/scripts/register_nfl_mde.py --verify` → EXIT=0; `python -m pytest tests -q` → 37 passed, EXIT=0.
- **Não é:** replicação independente em outra coorte; o slope de NfL segue não publicado.

## 2026-10-28 — `provenance-ledger` extraído como skill reutilizável (A)

- **O que mudou:** o validador fail-closed do corpus foi portado para uma skill
  genérica, independente de príon, em `~/.agents/skills/provenance-ledger/`.
  Config-driven via `ledger.config.json`; 10 checks; 12 fixtures de auto-teste.
  Paridade comportamental verificada contra o validador original no corpus real:
  mesmo veredicto, 10 checks, 0 erros.
- **Arquivos:** `~/.agents/skills/provenance-ledger/**`
- **Aceite:** `node ~/.agents/skills/provenance-ledger/tests/selftest.mjs` → 12/12
- **Não é:** o `evidence-ledger` (prosa). Este é a camada executável.

## 2026-10-28 — `nfl-mde`: lacuna do slope de NfL fechada sem inventar número (B)

- **O que mudou:**
  1. *Millesi 2024, Sci Transl Med* **não existe** — PubMed, autor × CJD/príon/
     neurofilamento = 0 resultados. Encerrada como referência fantasma.
  2. O longitudinal de Thompson 2018 (6 pacientes, 16 amostras, 49–685 dias)
     está publicado **só como Figura 4**: sem slope, sem valores por paciente.
     A lacuna é tipográfica, não de acesso.
  3. O MDE antigo (`2,80·σ·√(2/n)`) **pressupunha ρ=0,50** sem declarar.
     Sensibilidade nova: n/braço para −30% de NfL = **10 a 91** (ρ 0,90→0,00),
     com **46** em ρ=0,50 — onde a conta antiga reproduz exatamente 1,614.
- **Arquivos:** `pipeline/scripts/mde_nfl_slope.py`,
  `pipeline/reports/relatorio_mde_nfl_slope.md`,
  `pipeline/scripts/register_nfl_mde.py`, `corpus/studies/nfl-mde.md`,
  `corpus/claims/nfl-mde.md`, `corpus/findings/nfl-mde.md`,
  `pipeline/reports/relatorio_biomarcadores_nfl_tau.md` (§4 corrigido),
  registro interno (P4 fechado)
- **Aceite:** `node pipeline/acceptance/run.mjs nfl-mde-repro nfl-mde-evidence`
  → relatório se reescreve byte-idêntico; 8 registros conferem linha e hash.
- **Limite que segue:** o slope real de NfL em sCJD continua não publicado.

## 2026-10-28 — `alphagenome`: harness pronto, execução bloqueada (C)

- **O que mudou:** plano dos três loci com liftover GRCh37→GRCh38 verificado por
  Ensembl REST e alelo de referência conferido **nas duas montagens**:
  PRNP chr20:4,691,661 C>T · STX6 chr1:180,992,109 G>A (rs11586493) ·
  GAL3ST1 chr22:30,554,373 T>C. Script ponta a ponta escrito.
  **Duplo check:** o delta de STX6 (+30.864 bp) é idêntico ao offset validado
  pelo projeto em 2026-10-04 contra o Ensembl, por caminho independente.
- **Arquivos:** `pipeline/scripts/alphagenome_loci.py`,
  `pipeline/data/alphagenome_loci_plan.json`
- **Aceite:** `node pipeline/acceptance/run.mjs alphagenome-plan` → exit 0 (dry-run)
- **Bloqueio declarado — de plataforma, não de credencial:** a chave foi fornecida
  em 2026-10-28 e **não pôde ser usada**. `pip install alphagenome` falha em
  `metadata-generation-failed` (tenta compilar do fonte), `grpcio` não tem wheel
  para Windows ARM64 + Python 3.14, e não há WSL nesta máquina. O transporte é
  gRPC em `gdmscience.googleapis.com:443` com header `x-goog-api-key`
  (lido de `models/v1/dna_client.py:create()` na wheel 0.10.0) — ou seja, exige
  jax/grpcio, ambos indisponíveis aqui.
  **Nenhum score de AlphaGenome existe neste repositório.** Caminhos viáveis:
  Colab (mesmo `--run`), WSL2, ou outra máquina Linux. A chave não foi gravada
  em arquivo algum: o repo é público.

## 2026-10-28 — alvo de aceite determinístico adotado (D)

- **O que mudou:** `pipeline/acceptance/` — um registry de checks e um runner.
  Cinco alvos: validador do corpus, drift do manifesto de release,
  reprodutibilidade do relatório de MDE (hash byte-a-byte), integridade dos
  8 registros de evidência e o plano de AlphaGenome.
- **Arquivos:** `pipeline/acceptance/registry.json`,
  `pipeline/acceptance/run.mjs`, `corpus/validation/make_release.mjs`
- **Aceite:** `node pipeline/acceptance/run.mjs` → 5/5

---

## Como adicionar uma entrada

1. Rode o trabalho e produza o número.
2. Registre o check em `pipeline/acceptance/registry.json` (comando + artefato + hash).
3. Rode o check. **Se não passar, não escreva a entrada.**
4. Escreva a entrada: o que mudou, arquivos, comando de aceite, e o limite que sobra.

## Como uma sessão nova começa

1. `node pipeline/acceptance/run.mjs` — se falha, o corpus não está aceito.
2. Leia as entradas abaixo de hoje para cima até achar a última linha de base.
3. Não reabra item encerrado sem evidência nova (ex.: "Millesi").
