# dcj-study — reanálise independente de dados públicos da DCJ

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.22164909.svg)](https://doi.org/10.5281/zenodo.22164909)
[![CI](https://github.com/BlackYuriJDU/dcj-study/actions/workflows/ci.yml/badge.svg)](https://github.com/BlackYuriJDU/dcj-study/actions/workflows/ci.yml)
[![Python: 3.13](https://img.shields.io/static/v1?label=Python&message=3.13&color=007ec6&labelColor=555)](requirements.txt)
[![R: 4.5 · coloc · susieR](https://img.shields.io/static/v1?label=R&message=4.5%20%C2%B7%20coloc%20%C2%B7%20susieR&color=276dc3&labelColor=555)](.github/workflows/oraculo-r.yml)
[![Plataforma: Linux · GitHub Actions](https://img.shields.io/static/v1?label=Plataforma&message=Linux%20%C2%B7%20GitHub%20Actions&color=fe7d37&labelColor=555)](.github/workflows/ci.yml)
[![Licença: MIT](https://img.shields.io/static/v1?label=Licen%C3%A7a&message=MIT&color=4c1&labelColor=555)](LICENSE)
[![Bioinformática: Genética estatística](https://img.shields.io/static/v1?label=Bioinform%C3%A1tica&message=Gen%C3%A9tica%20estat%C3%ADstica&color=4c1&labelColor=555)](docs/pt-BR/cientistas.md)
[![Dados: só públicos](https://img.shields.io/static/v1?label=Dados&message=s%C3%B3%20p%C3%BAblicos&color=4c1&labelColor=555)](docs/pt-BR/cientistas.md)
[![Reprodutível: Sim](https://img.shields.io/static/v1?label=Reprodut%C3%ADvel&message=Sim&color=4c1&labelColor=555)](docs/pt-BR/desenvolvedores.md)

[English](README.md) · **Português (Brasil)** · [Español](README.es.md)

> **A doença de Creutzfeldt-Jakob esporádica (DCJ esporádica, sCJD)** é uma doença cerebral rara e fatal. Este repositório confere do zero, de forma aberta, três conjuntos de dados públicos sobre ela: o maior estudo genético (GWAS GCST90001389), um estudo de expressão no cérebro (GSE160208) e um de microRNA no sangue (GSE140069). Só dados públicos e anonimizados; nenhum paciente novo.

**Autor:** Arthur Araújo da Silva · pesquisador independente · Brasil · [GitHub](https://github.com/BlackYuriJDU) · [ORCID](https://orcid.org/0009-0002-6850-5120)

> **Situação.** Rascunho de preprint v0.5, sem revisão por pares. A correção da colocalização de STX6 (§4.6) foi verificada por três implementações; falta a revisão de um geneticista estatístico ([issue #5](https://github.com/BlackYuriJDU/dcj-study/issues/5)).

> **Uso de IA.** A maior parte do código e do texto foi escrita com ajuda de IA (Claude, da Anthropic), sob a direção do autor. Os resultados são conferidos contra R, SciPy e statsmodels nos testes, e dez análises foram refeitas às cegas por um segundo sistema de IA ([`verificacao/`](verificacao/)). Isso confere a reprodutibilidade; não substitui revisão humana.

**Comece por aqui:** [Achados em uma página](FINDINGS.md) (em inglês) · [Guia para revisores](REVIEW.md) (em inglês) · [Perguntas abertas](OPEN_QUESTIONS.md) · [Como contribuir](CONTRIBUTING.md)

---

## Escolha seu caminho

| Você é… | Leia | O que encontra |
|---|---|---|
| Curioso, sem formação em ciência | [Guia do convidado](docs/pt-BR/convidados.md) | A história em palavras simples, sem jargão |
| Cientista ou revisor | [Guia científico](docs/pt-BR/cientistas.md) | Dados, métodos, priors, sensibilidade, limites |
| Desenvolvedor ou engenheiro | [Guia do desenvolvedor](docs/pt-BR/desenvolvedores.md) | O pipeline em forma de código: arquitetura, testes, gates |

Os mesmos três guias existem em [English](docs/en/) e [Español](docs/es/).

## Resultado em 30 segundos

| Resultado | Valor |
|---|---|
| Variantes do GWAS analisadas | 6.314.492 (0 malformadas) |
| Loci publicados reproduzidos | 3/3 — PRNP (p = 1,62×10⁻¹⁵), GAL3ST1 (6,18×10⁻¹⁰), STX6 (7,51×10⁻⁹) |
| Inflação genômica (λGC) | 1,0587; gradiente entre estratos de MAF 0,0156 |
| Fine-mapping de STX6 (massa do cluster líder, r² ≥ 0,8) | 98,1% (painéis ALL e EUR) |
| Colocalização STX6 × eQTL cerebral (5 coortes; 2.009 amostras) | **PP.H4 = 0,98** com os priors padrão do `coloc`; 0,83 com p12 = 1e-6 |
| Expressão cerebral (GSE160208) | 441 de 742 genes estimáveis com FDR < 0,05 |
| miRNA no sangue (GSE140069) | 89 → 1 significativo após ajuste por idade, sexo e RIN |
| Testes | 770 do núcleo (testes do censo em `research/censo/` contados à parte), nenhum pulado no CI |

**Colocalização não é mediação.** PP.H4 = 0,98 sustenta uma variante causal compartilhada entre o risco de DCJ e a expressão de STX6, sob um modelo de uma variante causal. Não mostra que a expressão de STX6 causa a doença, e reproduz — não descobre — o que Jones et al. (2020) e Küçükali et al. (2025) já publicaram.

## A correção de novembro de 2026

A v0.4 afirmava que o sinal de STX6 **não** colocalizava com a expressão de STX6 no cérebro (H3 ≈ 0,995). Estava errado, e o erro era do nosso próprio código: o termo H4 era multiplicado por p1·p2·p12 em vez de p12. Corrigido e conferido variante a variante contra o `coloc.abf` 5.2.3 do R, o resultado é PP.H4 = 0,98. Cada número que mudou está listado, antes e depois, em [`CORRECOES.md`](CORRECOES.md). O repositório mantém o erro registrado de propósito.

## Onda 2 (dezembro de 2026, exploratória)

Análises novas depois da v0.5, ainda fora do preprint. Cada uma foi refeita às cegas por uma segunda análise independente, que reproduziu os números, menos estas partes da linha de STX6, cujas conferências cegas ainda estão pendentes: a grade de 24 configurações do SuSiE e as simulações de poder dos conjuntos do Fairfax e do Nedelec, e tudo o que foi feito com a segunda sonda. A checagem da sonda e a replicação no Kim-Hellmuth foram refeitas às cegas e bateram ([`verificacao/07`](verificacao/07-stx6-kim-hellmuth/)).

| Pergunta | Resposta | Relatório |
|---|---|---|
| O sinal do PRNP vai além do códon 129? | Sem segundo sinal detectável: o locus inteiro se ajusta a um efeito só genotípico do códon 129 (segundo SNP livre, p empírico 0,78) | [`research/onda2_prnp`](research/onda2_prnp/RELATORIO.md) |
| A colocalização com eQTL de PRNP em tecidos periféricos indica mediação pela expressão? | Não: ali o eQTL de PRNP é o próprio haplótipo do códon 129; no cérebro o códon 129 não é eQTL de PRNP | idem |
| Mais expressão de PRNP no cerebelo (variante independente do 129) aumenta o risco? | Sem evidência de aumento: OR 0,93 a 0,94 por DP, p 0,07 a 0,11 condicional ao 129. Hipótese, não achado. A variante também baixa genes vizinhos (SLC23A2, RASSF2, PRND), então o OR não pode ser lido como efeito da expressão de PRNP ([relatório](research/onda3_prnp_vizinhos/RELATORIO.md)) | idem |
| O sinal de risco em STX6 colocaliza com a expressão de STX6 em células mieloides? | Em repouso, não (7 conjuntos, PP.H4 ≤ 0,14). O coloc de um sinal sugeria que sim em monócitos e macrófagos **estimulados** (dois estudos), com o alelo de risco **diminuindo** STX6, o oposto do cérebro. Admitindo vários sinais por traço (SuSiE), só os monócitos com LPS (um estudo) continuam colocalizando (PP.H4 0,96). Isso se mantém nas 24 configurações do SuSiE testadas ([nota](research/onda2_stx6/nota/NOTA.md)), mas depende da sonda do microarray: com a segunda sonda de STX6, o LPS 2 h não passa em 6 das 24 e o IFNγ 24 h passa em todas. Num estudo independente de monócitos (Kim-Hellmuth 2017, n 134), o alelo de risco também reduz STX6 após LPS (z −2,64; os arquivos não dizem a codificação do alelo, e a versão dos mesmos dados no eQTL Catalogue confirma o sentido), mas a colocalização fica sem resposta ali (sem conjunto credível; poder 0,43, fixado antes de ler os dados). A análise condicional sugere um eQTL de resposta transitório: tirado o sinal do repouso, o efeito do líder não é detectado em repouso, é claro após 2 h de LPS e menor (indistinguível de zero) em 24 h (pós-hoc; o teste sem condicionar, com regra fixada antes, é inconclusivo, e a segunda sonda não o sustenta). Com plano fixado antes dos dados, o sentido replica em macrófagos de iPSC com LPS por 6 h (n 188, z −3,74), mas a colocalização fica de novo sem resposta (PP.H4 0,77) ([relatório](research/onda3_stx6_r8/RELATORIO.md)) | [`research/onda2_stx6`](research/onda2_stx6/RELATORIO.md) |

A análise das células estimuladas foi escolhida depois de ver o Open Targets, então é exploratória; colocalização não é mediação.


## A genética consegue escolher quem proteger? (dezembro de 2026, ainda sem conferência cega)

Um cálculo de viabilidade, não um achado biológico. Com os loci comuns conhecidos (códon 129 do PRNP, STX6, GAL3ST1), o 1% de maior risco genético tem só cerca de 2 vezes o risco médio de sCJD (3 vezes no cenário mais generoso; AUC 0,63). Um ensaio de prevenção de 5 anos recrutado por genótipo precisaria de mais de um milhão de participantes, mesmo que a intervenção cortasse o risco pela metade. Dentro dos loci modelados, a prevenção na sCJD depende, portanto, de um biomarcador pré-clínico ou de uma intervenção muito segura. Estes loci não limitam o efeito de SNPs comuns ainda não descobertos; uma análise posterior limita. Mesmo um escore perfeito com todos os SNPs comuns deixaria cerca de 195 mil participantes nesse ensaio de 5 anos, na mais favorável das quatro estimativas planejadas (97 mil com 10 anos, sem descontar mortes por outras causas). Na mesma análise, só recuperamos a herdabilidade por SNP publicada (0,26) supondo ausência de confundimento: com o intercepto do LD score livre, ela é 0,04 (ep 0,04). O LDSC dos próprios autores dá 0,18, sem informar o intercepto, e os dados públicos não resolvem a diferença. Que o 0,26 está na escala observada é inferência nossa: o artigo original não diz ([relatório](research/teto_herdabilidade/RELATORIO.md), sem conferência cega). Relatório: [`research/teto_prevencao`](research/teto_prevencao/RELATORIO.md) (em [inglês](research/teto_prevencao/RELATORIO.en.md)).

## Os biobancos já guardam sangue de casos de sCJD pouco antes do início? (dezembro de 2026, com conferência cega)

Um cálculo de viabilidade com regra fixada antes ([plano](research/poder_preclinico/PLANO.md)). UK Biobank e China Kadoorie Biobank juntos (cerca de 1 milhão de pessoas com sangue guardado) devem ter só cerca de 6 casos de sCJD com amostra colhida até 2 anos antes do início (cerca de 17 até 5 anos), mesmo com suposições generosas. A previsão do modelo para o UK Biobank (43 óbitos por sCJD até agosto de 2024) bate com os 52 óbitos por qualquer forma de CJD que o biobanco lista. A janela de 2 anos fica bem abaixo do limite fixado de 20 casos (a de 5 anos fica no limite: 21 no pior caso): pela regra, esta análise sai destes dois biobancos e passa a ser colaboração num consórcio de vários. É uma contagem de casos, não um cálculo de poder para um biomarcador específico, e a janela útil no sangue é desconhecida. Uma reimplementação cega independente reproduziu todos os números ([`verificacao/09-poder-preclinico`](verificacao/09-poder-preclinico/)); ela também apontou que, se um sinal no sangue aparecesse 10 anos antes do início, os dois biobancos teriam cerca de 40,7 casos e a conclusão deixaria de valer. Um grupo da UCL já estuda os óbitos por sCJD do UK Biobank. Relatório: [`research/poder_preclinico`](research/poder_preclinico/RELATORIO.md).

## Como reproduzir

Python 3.12+ e cerca de 1 GB de disco.

```bash
git clone https://github.com/BlackYuriJDU/dcj-study.git && cd dcj-study
make install                 # .venv + requirements.txt com versões fixadas
make test                    # 770 testes + testes do censo; o CI falha se algum for pulado
make dados-gwas              # baixa o GWAS (188 MB) e confere o MD5
make relatorios-offline      # análises de cérebro e sangue, sem rede
make relatorios-gwas         # controle de qualidade do GWAS e colocalização
```

Os detalhes, inclusive as etapas que dependem de rede, estão no [guia do desenvolvedor](docs/pt-BR/desenvolvedores.md).

## O que este projeto demonstra

Para quem avalia o trabalho, não só a biologia:

- **Reprodutibilidade como contrato.** Cada número central é recalculado por um teste; um livro-razão de evidências que falha fechado (`corpus/`) liga cada afirmação a um arquivo, uma linha e um SHA-256.
- **Estatística a partir dos princípios.** O núcleo estatístico (`pipeline/lib/`) é Python só com biblioteca padrão, conferido contra o `coloc` do R, SciPy e statsmodels.
- **Autocorreção pública.** Uma conclusão publicada errada foi encontrada, corrigida, reverificada e documentada, em vez de trocada em silêncio.
- **Escopo honesto.** Cada resultado diz o que não mostra.

## Mapa do repositório

| Caminho | Conteúdo |
|---|---|
| `preprint/` | Manuscrito (v0.5, em inglês) e PDF |
| `pipeline/lib/` | Núcleo estatístico: colocalização, harmonização, OLS, acesso a GWAS/eQTL |
| `pipeline/scripts/` | Scripts de análise, QC, figuras e PDF |
| `pipeline/reports/` | Relatórios com todos os números intermediários, e figuras |
| `pipeline/data/` | Dados derivados pequenos, proveniência e checksums |
| `tests/` | Testes que recalculam os resultados centrais |
| `corpus/` | Livro-razão de evidências: estudos, afirmações, evidências, números, manifesto |
| `docs/` | Os três guias de leitura, em três idiomas |
| `research/` | Estado da arte, notas de literatura e análises da onda 2 (`onda2_*`) |
| `auditoria/` | Dossiê da auditoria de novembro de 2026 |
| `CORRECOES.md` | Correções v0.4 → v0.5 com valores de antes e depois |

## Dados

- **GWAS:** GCST90001389 (GWAS Catalog; 4.110 casos / 13.569 controles; 6.314.492 variantes; GRCh37). MD5 `071790d80ccae0b41adabc7e0eefbf53`.
- **Expressão cerebral:** GSE160208 (GEO; 47 amostras; painel NanoString de 800 genes).
- **miRNA no sangue:** GSE140069 (GEO; 57 casos, 48 controles).
- **eQTL:** eQTL Catalogue release 8 (GTEx DLPFC/cerebelo — arquivos do release 7, GTEx v8; ver `relatorio_conferencia_n_qtl_gwas.md` —, CommonMind, ROSMAP, BrainSeq), SHA-256 em `pipeline/data/proveniencia_qtl.tsv`.
- **LD:** 1000 Genomes fase 3, via Ensembl REST.

## Citação, licença, ética

- **Cite** pelo [`CITATION.cff`](CITATION.cff). O DOI-conceito [10.5281/zenodo.22164909](https://doi.org/10.5281/zenodo.22164909) sempre aponta para a versão mais recente; o DOI de versão da v0.5.4 é [10.5281/zenodo.25620067](https://doi.org/10.5281/zenodo.25620067).
- **Licença:** MIT para código e documentação ([`LICENSE`](LICENSE)).
- **Ética:** pesquisa computacional apenas com dados públicos e anonimizados. Nada aqui é conselho médico; para decisões médicas, procure um neurologista. No Brasil, a DCJ é doença de notificação compulsória.

## Contato

[Issues](https://github.com/BlackYuriJDU/dcj-study/issues) · [GitHub](https://github.com/BlackYuriJDU)
