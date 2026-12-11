# DCJ Study — Execução da onda 1 do plano v2.1

**Data:** 11/12/2026 · **Base:** plano v2.1 (`../plano_proximo_passo_v2_2026-12-11.md` + seção 0.1 do artifact "Plano do DCJ Study") · **Repositório lido:** `BlackYuriJDU/dcj-study`, commit `c7715b3` (só leitura; nada foi enviado ao GitHub).
**Status:** revisado por dois críticos independentes (§6); todas as correções aplicadas.

## 0. Resumo

| Hipótese | Tipo | Resultado |
|---|---|---|
| P0/H1: direção do STX6 em sCJD × PSP | verificação / correção | **Concordante nos 3 GWAS de PSP conferíveis.** O haplótipo raro do STX6 aumenta o risco de sCJD e de PSP. O sinal −1 do Open Targets para Höglinger 2011 e Farrell 2024 vem de alelo de efeito trocado nos registros só de "top hits" |
| H2: alelos de risco de STX6 e GAL3ST1 deslocam a substância branca na mesma direção | hipótese pré-declarada | **Não sustentada.** O STX6 não colocaliza com FA, MD nem ICVF; de difusão, só com o modo de anisotropia (MO) em 2 tratos, em registros PICS. O teste de substância branca fica quase vazio. Nas famílias de traços que os dois loci compartilham (contraste cinza/branca, intensidade T1, volume, MO), os sinais médios são **opostos** (0/4 famílias; p = 0,125), mas só o contraste tem traços idênticos nos dois loci |
| H2 (parte): padrão do GAL3ST1 | observação | O alelo de risco do GAL3ST1 associa-se a menor FA e ICVF, maiores difusividades e maior sulfatídeo plasmático (duas fontes: Open Targets e curadorias BIG40 no GWAS Catalog) |
| H3: assinatura de metilação no sangue | reprodução + reanálise | **Reproduzida** com pré-processamento independente dos IDATs (35/38 CpGs com p < 0,05/38 e 38/38 com p < 0,05, todos no sinal do artigo). O CpG líder (**AIM2**) tem gradiente monótono com a gravidade clínica (MRC) dentro dos casos, robusto a ajuste celular, chip, códon 129 e permutação. A especificidade diagnóstica do AIM2 não pode ser decidida com estes dados |

A §5 separa reprodução, extensão, hipótese e possível achado.

## 1. Ferramentas

- **Claude Science e seus plugins (Human genetics, Gene regulation, Omics datasets, Pathways): não disponíveis nesta sessão.** `ListPlugins` mostra apenas clinical-trial-forecast (que roda dentro do Claude Science), bioRxiv, BioRender, bio-research, Data e marketing de ciências da vida; `SearchSkills` não acha skills de genética. Usei os equivalentes disponíveis:
  - **Open Targets Platform** (conector MCP, GraphQL): conjuntos críveis, loci, colocalizações GWAS–GWAS.
  - **Ensembl REST**: frequências 1000G/gnomAD e **genótipos faseados** do 1000G EUR (503 pessoas).
  - **GWAS Catalog API v2** (www.ebi.ac.uk): segunda fonte de alelos (usada pelo revisor).
  - **PubMed** (texto completo PMC) e **Consensus**: artigos primários e busca de originalidade.
  - **GEO** (FTP): IDATs do GSE156994 (2,04 GB) e series matrix.
  - Python local (pandas 3, statsmodels, scipy), leitor de IDAT do `methylprep` 1.7.1 e referência celular EpiDISH (`centDHSbloodDMC.m`).
  - Dois subagentes revisores céticos (genética estatística; epigenética), com dupla checagem.
- **Bloqueados pela rede desta sessão (não contornei):** `ftp.ebi.ac.uk` (sumários completos do GWAS Catalog), `open.win.ox.ac.uk` (BIG40), `zenodo.org`, `synapse.org`, `cran`/`bioconductor`, `dss.niagads.org`. Por isso H2 usa as colocalizações já calculadas pelo Open Targets, e não os sumários BIG40 brutos.

## 2. P0/H1 — alelos e direção no STX6

**Método.** Fase dos alelos com genótipos faseados do 1000G EUR (Ensembl `variation/human/<rs>?genotypes=1`), cruzada com o arquivo da sCJD versionado no repo (β orientado pelo ALT em `harmoniza.casar_com_gwas`) e com a tabela/texto de cada GWAS de PSP. Script: `scripts/p0_fase_haplotipos_stx6.py`; saídas: `dados/p0_haplotipos_stx6.txt`, `dados/p0_tabela_alelos.tsv`, `dados/ensembl/`.

**Resultado.**
- Dois haplótipos dominam (98,1% dos cromossomos EUR): **A-G-T-G-C** (0,563) e **G-A-C-A-T** (0,419), na ordem rs11586493, rs3747957, rs1044595, rs1411478, rs10753232. Os alelos raros andam juntos (fase observada, não inferida por frequência).
- **sCJD:** rs11586493-A (comum) tem β = −0,149 e rs10753232-T (raro) tem β = +0,142 → **haplótipo raro de risco**; ele também aumenta a expressão de STX6 (meta-eQTL do repo: β = +0,30 para o T). Bate com Jones 2020 e com a curadoria do GWAS Catalog (rs3747957-A, OR 1,15).
- **PSP:**
  - Höglinger 2011, Tabela 2: rs1411478 com frequência do alelo menor 0,50 em casos e 0,42 em controles no Estágio 1 (OR do alelo maior 0,73; análise conjunta 0,79). Alelo de risco = A, raro.
  - Farrell 2024: o texto dá C como risco (raro); o Catalog grava "T", mas com frequência 0,4064, que é a do C.
  - Wang 2024: T com β = +0,31, raro.
  - **Três de três concordantes.** Chen 2018 não foi conferido (sem β no Open Targets).
- **Erro de anotação confirmado:**
  - O Open Targets usa β = +0,239 = ln(1/0,79) para o G (comum) do rs1411478. O Catalog grava o alelo de Höglinger como "?" com frequência 0,58 (a do alelo maior), e o OR protetor do maior virou efeito de risco do alelo alternativo.
  - No Farrell, β = +0,298 foi dado ao T (comum).
  - Os dois registros não têm sumário completo; daí o sinal −1.
  - O campo `leadEffectAlleleFrequency` da própria sCJD no Open Targets (0,42 para o A) mostra a MAF (frequência do G); o A tem 0,57 no EUR. O β não é afetado.
- **rsIDs:** líder por p = rs11586493 (b37 180.961.245; b38 180.992.109), em fase completa com rs3747957 no EUR (sem recombinantes em 1.006 cromossomos).

**Classificação:** verificação + correção de banco de dados. Não é descoberta biológica. Um relato ao GWAS Catalog/Open Targets fica para quando o Arthur aprovar.

## 3. H2 — convergência em mielina/substância branca

**Previsão pré-declarada (plano v2.1, §3):** "os alelos de risco dos **dois** loci independentes deslocam as mesmas métricas de substância branca na **mesma** direção." Refutação: direções opostas, ou taxa de colocalização igual à taxa de base.

**Método.** Colocalizações GWAS–GWAS do Open Targets dos três conjuntos críveis da sCJD (121 no STX6, 203 no GAL3ST1, 2 no PRNP; `dados/ot_coloc_scjd.tsv`). O campo `betaRatioSignAverage` foi traduzido para "o alelo de risco da sCJD aumenta (+1) ou diminui (−1) o traço". Conferência da convenção:
- Contas com β das variantes do próprio conjunto crível. No STX6, o A protetor tem +0,092 no contraste do precuneus, então o alelo de risco diminui o contraste. No GAL3ST1, o T protetor tem −0,078, então o alelo de risco aumenta o contraste.
- Segunda fonte, independente do Open Targets: curadorias BIG40 no GWAS Catalog (revisor). rs1411478-G (comum) +0,098 no contraste; rs1044595-T +0,094; rs10753232-T (raro) −0,093; rs2267161-T −0,078, com +ICVF/+FA/−MD. **Todas concordam.**

Script: `scripts/h2_sinais_imagem.py`; saídas `dados/h2_*.tsv`.

**Resultado 1 — direção.** Traços de imagem do UK Biobank (BIG40, Smith 2021; Fu 2024):

| Família de traço | STX6: sinal do alelo de risco | GAL3ST1: sinal do alelo de risco |
|---|---|---|
| Contraste de intensidade cinza/branca | − em 50/50 | + em 27/27 |
| Volumes (subcortical/global) | − em 18/18 | + em 4/4 |
| dMRI modo de anisotropia (MO; registros PICS) | + em 2/2 | − em 2/2 |
| Intensidade T1 de estruturas (aseg, ex.: accumbens) | + em 3/3 | − em 2/2 |
| FA, ICVF, ISOVF | nenhuma colocalização | − (FA 14/14, ICVF 46/46, ISOVF 1/1) |
| MD, L1, L2, L3 (difusividades) | nenhuma colocalização | + em 58/58 |
| Espessura cortical | − em 7/7 | nenhuma |
| Área cortical | nenhuma | nenhuma |

- **A hipótese não se sustenta:** o STX6 não toca FA, MD nem ICVF, as métricas clássicas de substância branca; só o MO, em 2 tratos. Não há o que convergir ali.
- **Famílias compartilhadas:** nas quatro, o sinal médio dos dois loci é oposto (0/4; binomial p = 0,125). A comparação é entre médias de família, e os traços de cada locus dentro da família não são os mesmos. Só no contraste cinza/branca há traços com nome idêntico nos dois loci: 24, todos opostos (`dados/h2_tracos_compartilhados.tsv`), e eles formam uma única família correlacionada, não 24 observações. No volume, no MO e na intensidade T1 não há traço idêntico.
- **Correção depois da revisão do CodeRabbit:** a família "área" pegava qualquer traço cujo nome contivesse "area". Dois deles ("aseg … intensity Accumbens-area") medem intensidade e um ("aseg Left-Accumbens-area") é volume. Agora as intensidades do aseg formam a família intensidade T1 (3 traços do STX6 e 2 do GAL3ST1, que antes caíam em "outro"), e as estruturas do aseg contam como volume (mais 4 traços do STX6 e 1 do GAL3ST1). Nenhuma direção mudou; a contagem passou de 0/3 (p = 0,25) para 0/4 (p = 0,125).
- **Cuidado de interpretação:** contraste cinza/branca não é um medidor direto de mielina da substância branca. No próprio GAL3ST1, o alelo de risco reduz FA/ICVF e aumenta o contraste, o que um modelo de "menos mielina" não prevê; o contraste deve refletir mielina intracortical ou a normalização da intensidade T1. O STX6 também colocaliza com métricas de controle de qualidade do T1 e com ferro no caudado. Por isso, sinais opostos no contraste **não refutam** biologia de mielina em comum; só mostram que o teste previsto não tem base nesses dados.

**Resultado 2 — os loci tocam coisas diferentes.** O GAL3ST1 tem padrão coerente de microestrutura da substância branca. O alelo de risco (C, comum) associa-se a **menor FA e ICVF e maiores difusividades** e a **maior sulfatídeo plasmático** (18/18 colocalizações com Cadby, todas +1). O STX6 tem padrão cortical e de volume. A v2 do plano dizia que o STX6 colocalizava com "microestrutura da substância branca por DTI"; isso só se confirma para o MO em 2 tratos (cápsula interna anterior esquerda e pedúnculo cerebral direito, registros PICS), não para FA, MD ou ICVF.

**Resultado 3 — enriquecimento (só descritivo).**
- Credible sets com ≥20 colocalizações com BIG40/Fu: sCJD 2/3; Alzheimer 4/83; Parkinson 1/25; ELA 0/13; Crohn 1/104 (`dados/h2_taxa_base_ot.tsv`).
- Com ≥1 colocalização: sCJD 2/3 vs 19/225.
- **Não reporto p como inferência:**
  - o limiar foi escolhido depois de ver os dados;
  - a contagem soma traços correlacionados e favorece haplótipos longos (o STX6 tem 22 variantes com probabilidade quase uniforme);
  - o MAPT aparece duas vezes no comparador;
  - não houve pareamento por frequência, poder ou eQTL cerebral.
- O controle certo está na §7.

**Classificação:** hipótese principal da v2.1 **não sustentada** (resultado negativo, com a ressalva acima). O padrão do GAL3ST1 é uma observação de dados públicos. O enriquecimento é descritivo.

**Literatura (originalidade):** PubMed "GAL3ST1 white matter" traz só um estudo em camundongo: a depleção de sulfatídeo em adulto leva a degeneração axonal com mielina relativamente preservada (Dustin et al., *Glia* 2023, doi:10.1002/glia.24423). Consensus não trouxe trabalho que compare a direção dos alelos de risco da sCJD em imagem. Não encontrar não prova que não exista; o próprio BIG40 lista esses loci.

## 4. H3 — metilação no sangue (GSE156994)

**Dados.** 219 amostras 450K (114 sCJD, 105 controles), IDATs brutos do GEO, planilha com idade, sexo, códon 129 e escala MRC (20 = sem incapacidade, 0 = moribundo; presente em 81 casos). O artigo (Dabin et al., *Acta Neuropathol* 2020, doi:10.1007/s00401-020-02224-9) usou ChAMP + BMIQ + ComBat (chip e posição) + correção celular (RefBase/Houseman). **A series matrix do GEO já vem corrigida para célula.**

**Pré-processamento independente** (`scripts/h3_preprocessa_idat_minimo.py`).
- O `methylprep` 1.7.1 quebra com pandas 3 (`DataFrame.append` em vários pontos do pipeline); usei só o leitor de IDAT dele. A tentativa com o pipeline completo foi retirada do repositório.
- M/U pelo manifesto GPL13534 v1.1 do próprio tar do GEO.
- Fundo pelo percentil 5 das intensidades fora da banda; viés de corante pelas sondas de normalização.
- β = M/(M+U+100). Sem BMIQ nem ComBat; chip entra como efeito fixo.
- Células: EpiDISH RPC (Huber) com a referência de 7 tipos (333/333 CpGs), com intercepto descartado antes de normalizar, como o `DoRPC` do EpiDISH. A primeira versão não tinha o intercepto (apontado pelo CodeRabbit); os números abaixo são os da versão corrigida.
- **Checagens do revisor:**
  - correlação por amostra com os betas dos autores, mediana 0,996;
  - por CpG, 0,76 (0,70 nos 38);
  - distribuição bimodal esperada.
- **Sexo:** pelo cromossomo X, 4 amostras têm sexo anotado discordante (1 caso e 3 controles; duas delas no mesmo chip, possível troca). Os rótulos dessas amostras não são publicados aqui; o script os identifica a partir dos dados públicos. Excluí-las não muda os resultados dos três CpGs testados (os dois do AIM2 e o do FKBP5), nem no contraste caso-controle nem na inclinação com o MRC (`dados/h3_sensibilidade_sexo.txt`). Não repeti a sensibilidade nos outros 35 CpGs.

**Células.** Neutrófilos maiores na sCJD (mediana 0,80 vs 0,69; p = 3×10⁻¹²), linfócitos menores. A direção se mantém com NNLS e com só sondas tipo I. Os níveis absolutos não são calibrados (308/333 sondas tipo II sem BMIQ), então não comparo contagens com as do artigo.

**Resultado 1 — reprodução.** Com β independentes, chip fixo, idade, sexo e 6 frações celulares: **35/38 CpGs passam p < 0,05/38 e 38/38 passam p < 0,05**, todos com o sinal do artigo. Dois ficam logo acima do limiar de Bonferroni (cg09048334, p = 0,0018; cg20285559, p = 0,0014); antes da correção do intercepto eram 37/38. AIM2 cg10636246: Δβ = −0,047 (artigo −0,041). FKBP5 cg03546163: −0,077 (artigo −0,054). A assinatura **não é artefato do pipeline dos autores**.

**Resultado 2 — gravidade no AIM2.**
- **Gradiente monótono** (betas dos autores, cg10636246):

  | MRC 0–2 | MRC 3–5 | MRC 6–9 | MRC 10–20 | Controles |
  |---|---|---|---|---|
  | 0,201 | 0,208 | 0,229 | 0,237 | 0,254 |

- **Inclinação dentro dos casos:** +0,0035 de β por ponto de MRC (β independentes com ajuste celular; p = 3×10⁻⁵). A linearidade não é rejeitada: spline cúbico natural com 3 graus de liberdade contra a reta, p = 0,83 (`scripts/h3_robustez.py`, `dados/h3_robustez.txt`); 0,91 na especificação do revisor.
- **A inclinação resiste a:**
  - permutação de Freedman–Lane, que permuta os resíduos do modelo sem o MRC e mantém a relação do MRC com idade, sexo e células (0 de 2.000 permutações com t tão grande; p = 0,0005, o menor valor possível com 2.000; `scripts/h3_robustez.py`);
  - ajuste celular por RPC (meu) e por NNLS ou neutrófilos em spline (revisor);
  - chip (p = 0,0018; calculado só pelo revisor);
  - códon 129 (p = 0,0003; calculado só pelo revisor);
  - exclusão das amostras com sexo discordante.
- O segundo CpG do AIM2 (cg17515347) segue o mesmo padrão (+0,0064 por ponto de MRC, p = 9×10⁻⁵). Entre os 38 CpGs, o AIM2 é o mais dependente da gravidade nos dois pipelines.
- **Casos leves (MRC ≥ 10, n = 20)** têm efeito atenuado: Δ = −0,0145 vs controles, cerca de 36% do efeito total; IC90 de −0,034 a +0,005. **A equivalência com os controles não está demonstrada**, e o resultado depende do corte (MRC ≥ 8: p = 0,049).
- **Modelo conjunto "caso + gravidade":** o termo "caso" vai a zero no cg10636246 e inverte no cg17515347. Mas caso e gravidade têm r = 0,87, e esse termo é extrapolado para MRC 20, onde só há 1 caso. Não serve como prova de que "não é diagnóstico".
- **FKBP5:** sem inclinação clara com MRC (p = 0,16 com ajuste celular).
- **Nos 38 CpGs:** o sinal "mais grave" coincide com o sinal caso-controle em 21/38, o que é acaso. A dependência da gravidade é específica do AIM2. Quanto do resto sobra depois de ajustar pela gravidade depende do pipeline: 10/38 sob Bonferroni nos betas dos autores, 2/38 nos independentes. Como os 38 foram escolhidos nos mesmos dados, o viés de seleção pesa nos dois.
- **Os 33 casos sem MRC** são uma subcoorte à parte (27 também sem códon 129, números de série iniciais, associados ao chip, p = 0,018). Não foram usados como apoio.

**Leitura.**
- O AIM2, o CpG principal do artigo e o que replicou por pirossequenciamento, é um **marcador de estágio/gravidade dentro da sCJD**.
- Este conjunto não decide se ele é específico de prion ou de doença grave em geral; essa pergunta precisa de coorte de doença grave não priônica.
- A afirmação de especificidade do artigo (sinal ausente em CJD iatrogênica, MRC médio 10,3, n = 18, e em doença priônica hereditária, MRC 17,0, n = 11) tem três explicações alternativas, nenhuma descartável:
  - para o AIM2, **a gravidade explica**, pelo gradiente acima, quase todo o nulo na doença hereditária e parte do nulo na iatrogênica;
  - **a idade:** esses grupos têm cerca de 46 anos, contra 78 nos controles;
  - **o poder:** os n são muito pequenos.
- Isso vale para o AIM2. Os outros sítios do painel de especificidade (FKBP5, METTL9, UHRF1) não foram avaliados assim.

**Limites.**
- Não há tempo entre coleta e óbito, nem granulócitos imaturos, nos dados.
- Só 20 casos leves.
- Nesta onda não houve coorte externa: o classificador congelado em Cushing (E-MTAB-10092) e COVID grave (GSE168739) continua pendente.

**Classificação:** reprodução independente (nível 1) + extensão (nível 2). O artigo já relatou a correlação AIM2 × MRC (reproduzo p = 0,0013). O que é novo é o gradiente com controles, a robustez a ajuste celular independente e a consequência para a leitura de especificidade.

## 5. O que é o quê

| Item | Categoria |
|---|---|
| Fase dos haplótipos do STX6; direção concordante sCJD × PSP | verificação |
| Alelos trocados no Open Targets/GWAS Catalog (Höglinger, Farrell; EAF da sCJD) | correção de banco de dados |
| STX6 sem colocalização com FA, MD ou ICVF; sinais médios opostos nas famílias compartilhadas | resultado negativo de hipótese pré-declarada (teste quase vazio) |
| GAL3ST1: risco ↔ menor FA/ICVF, maior difusividade, maior sulfatídeo | observação em dados públicos, duas fontes |
| Enriquecimento de imagem nos loci da sCJD | descritivo |
| 35/38 CpGs (38/38 com p < 0,05) com pipeline independente | reprodução |
| AIM2 com gradiente de gravidade robusto | extensão; especificidade não testável aqui |
| 4 amostras com sexo anotado discordante no GSE156994 | nota de qualidade do dado público |

## 6. Revisão crítica independente

Dois subagentes revisaram em paralelo, sem acesso ao raciocínio um do outro, e rodaram código próprio.

**Genética estatística.**
- Mantém: a fase, "raro = risco" e o erro de rótulo do Open Targets.
- Corrigido:
  - citação incompleta da Tabela 2 de Höglinger (OR conjunto 0,79 e mecanismo do erro);
  - frase errada sobre a EAF da sCJD;
  - conferência circular da convenção de sinal (trocada pelas curadorias BIG40 do Catalog);
  - erro de classificação no script (tratos `DTI autoptx` caíam em "outro", que entrava no teste por família);
  - "24/24" usado como força de evidência;
  - p ≈ 0,003 do enriquecimento, rebaixado a descritivo.
- Acrescentado: a ressalva de que o contraste cinza/branca não indica a direção da mielina.

**Epigenética.**
- Mantém: a reprodução (37/38 na época; 35/38 depois da correção do intercepto), o mapeamento M/U e o gradiente do AIM2.
- Corrigido:
  - "leves ficam no nível dos controles", que virou efeito atenuado sem equivalência demonstrada;
  - "não o diagnóstico", que virou especificidade não testável aqui;
  - a comparação de contagens de granulócitos com o artigo;
  - rótulos de sinal e de amostra na tabela;
  - "resto da assinatura não explicado pela gravidade", que depende do pipeline;
  - "especificidade confundida", que virou "gravidade não descartável", ao lado de idade e poder.
- Achado novo do revisor: 4 amostras com sexo discordante (sensibilidade feita, sem mudança).

## 7. Próximo teste de maior valor

1. **H3, decisivo:** aplicar o AIM2 e um classificador congelado dos 38 CpGs (treinado só no GSE156994) a uma coorte pública de **doença grave não priônica**: COVID-19 grave (GSE168739, GEO, EPIC, acessível pela rede liberada; os 38 CpGs precisam ser checados na EPIC) e, se o acesso abrir, Cushing (E-MTAB-10092). Desfecho primário: taxa de falso-positivo. Se o AIM2 cair em doença grave não priônica, ele é marcador de gravidade; se não cair, a especificidade ganha força.
2. **H2, taxa de base pareada** no Open Targets: amostrar conjuntos críveis de GWAS com sumário completo, registrar frequência do líder, tamanho do conjunto, −log10 p e colocalização com eQTL cerebral, e modelar P(≥1 colocalização BIG40) por regressão logística, deduplicando MAPT e HLA.
3. **H1:** nota curta de correção no manuscrito; relato ao GWAS Catalog/Open Targets só com o sim do Arthur.
