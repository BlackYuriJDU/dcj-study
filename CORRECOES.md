# Correções de novembro de 2026

Registro do que mudou no repositório em resposta à auditoria de 2026-11
(`auditoria/DOSSIE_AUDITORIA_DCJ_STUDY.md`). Cada item traz o identificador do
dossiê, o que estava errado, o valor antes e depois, e o teste ou comando que
comprova. Base: commit `e0765256` (preprint v0.4). Resultado: preprint v0.5.

## O que muda para quem leu a v0.4

**A v0.4 afirmava que o sinal de STX6 no GWAS de sCJD não podia ser atribuído a
uma variante causal compartilhada com o eQTL cerebral de STX6 (H3 ≈ 0,995). A
afirmação estava errada e vinha de um erro de fórmula no nosso código.** Com a
fórmula correta e os mesmos dados, a probabilidade a posteriori de variante
compartilhada é 0,98 com os priors padrão do `coloc` (0,83 com p12 = 10⁻⁶).

O que o repositório afirma agora: suporte a uma variante causal compartilhada
entre risco de sCJD e expressão de STX6 no cérebro, sob o pressuposto de um
único sinal causal por traço, com a sensibilidade a p12 declarada. O que ele
**não** afirma: mediação. Colocalização não mostra que a expressão de STX6
esteja no caminho causal entre a variante e a doença. E o resultado não é novo:
reproduz o que Jones et al. (2020) e o estudo multiômico de 2025 já publicaram.

Nenhuma outra conclusão do projeto se inverte. As demais correções mudam
números, universos de teste, redação e infraestrutura.

## Números que mudaram

| Resultado | Antes (v0.4) | Depois (v0.5) | Achado |
|---|---|---|---|
| STX6, meta-eQTL × GWAS: PP.H4 | 4,6×10⁻⁷ | **0,9796** | G1 |
| idem: PP.H3 | 0,994997 | 0,0204 | G1 |
| idem: PP.H2 | 0,005002 | 7,0×10⁻⁶ | G1, G3, G4 |
| PP.H4 com p12 = 5×10⁻⁶ / 10⁻⁶ | não reportado | 0,9600 / 0,8277 | G7 |
| cenário p1 = p2 = 10⁻⁶, p12 = 10⁻⁷ | H3 = 0,665 ("conservador") | H4 = 0,9998; não é conservador nem usado como evidência | G7 |
| GTEx DLPFC sozinho: PP.H4 | 0,000 | 0,7015 | G1 |
| GTEx cerebelo sozinho: PP.H4 | 0,000 | 0,5672 | G1 |
| sQTL, 6 testes em genes vizinhos: maior PP.H4 | ≈ 0 em todos | 0,60 (0,13 com p12 = 10⁻⁶); demais ≤ 0,19 | G10 |
| Prior de efeito W | 0,0016 nos dois traços | 0,04 (GWAS) e 0,0225 (eQTL) | G4 |
| n GTEx DLPFC / cerebelo | 285 / 272 | 268 / 263 | G8 |
| Total de amostras da meta-eQTL | ~2.182 | 2.156 | G8 |
| Meta-eQTL em chr1:180.975.614 (β) | −0,1853 (alelos G>T e G>C somados) | −0,1807 (só G>C, cinco conjuntos) | G6 |
| Variantes com Q de Cochran p<0,05 / I²>50% | 37 / 52 (dossiê) | 36 / 51 | G6 |
| Menor p do eQTL-meta na região | 6,60×10⁻⁴⁷ em 180.949.780 (manuscrito) | 3,44×10⁻⁴⁷ em 180.951.692 | novo (N3) |
| λGC no relatório de QC | 1,0588 | 1,0587 (mesma constante do outro relatório) | D3 |
| Hits p<5×10⁻⁸ por locus | "30 dos 41 em PRNP" | 16 PRNP, 23 STX6, 2 GAL3ST1 | novo (N1) |
| miRNA, Welch sem ajuste, FDR<0,05 | 84 (BH sobre 939) | **89** (BH sobre 865 estimáveis); 84 no universo antigo | M2 |
| miRNA, idem ∩ detectáveis | 69 | 73; 69 no universo antigo | M2 |
| miRNA, modelo ajustado | 1 | 1 (nos dois universos) | M1, M2 |
| p dos 74 miRNAs constantes no modelo ajustado | 0,0203 (ruído numérico) | sem p: não estimável | M1 |
| Idade sozinha / RIN / grupo / grupo+idade / grupo+RIN / grupo+sexo / completo | 113 / 91 / 88 / 4 / 26 / 85 / 1 | 121 / 93 / 92 / 4 / 28 / 94 / 1 (universo antigo ao lado) | M2 |
| "A idade explica ~97% do colapso" | afirmado | retirado | M4 |
| Cérebro, FDR<0,05 | 437 (314↑/123↓), BH sobre 800 | **441** (315↑/126↓), BH sobre 742 estimáveis; 437 no universo antigo | E2 |
| "447 significativos" (validação cruzada) | citado | não reproduzido; o valor para 742 genes é 441 | E2 |
| 184 DEGs do artigo | "réplica exata" | 184 com magnitude antes do FDR; 183 com FDR no universo inteiro (CCL4 na fronteira) | E1 |
| Sangue × cérebro, miR-16-5p: esperado / p | 18,8 / 1,00 | 5,5 / 0,50 | I1 |
| idem, miR-93-5p | 6,3 / 0,98 | 2,5 / 0,51 | I1 |
| idem, let-7i-5p | 4,3 / 0,996 | 1,3 / 0,81 | I1 |
| Alvos validados (miR-16-5p / miR-93-5p) | 48 / 16 (com 1 de rato e 1 de camundongo) | 47 / 15 | I2 |
| Testes no FDR da integração | 5 (dois com p = 1 sem alvo) | 3 | I3 |
| Checagem do offset no Ensembl | 9/9 pontos | 41/41 pontos (reexecutada) | — |
| Suíte de testes | 37 | 196 | T1, T2 |

Reproduzidos sem mudança, com o GWAS real: 6.314.492 variantes, 0 linhas
malformadas, 41 hits p<5×10⁻⁸, lead de STX6 chr1:180.961.245 (p = 7,51×10⁻⁹),
massa de fine-mapping do STX6 de 90,5% (painéis ALL e EUR), 35 clusters no
clumping, concordância de direção 348/390 (89%), 390 variantes casadas.

## Por achado

### Genética e colocalização

**G1 — Fórmula de H4 (corrigido).** O termo de H4 era `p1·p2·p12·Σ`; o correto
é `p12·Σ`. Implementação única em `pipeline/lib/coloc_abf.py`, em espaço
logarítmico, conforme `coloc::combine.abf`. As cópias em `coloc_stx6_eqtl.py`,
`coloc_meta_stx6.py`, `coloc_sqtl_stx6.py` e `coloc_crosscheck_R.R` foram
removidas. Comprovação: `tests/test_coloc_abf.py` (enumeração explícita das
configurações causais; com a fórmula antiga, 19 dos 36 testes falham).

**G2 — "Validação" sem independência (corrigido).** A parte (A) do script R
copiava a fórmula errada. Foi removida; o script agora só roda o `coloc.abf`
real. Dois oráculos versionados: a saída de 2026-08-29 sobre a entrada da v0.4
(`tests/fixtures/`) e a saída de 2026-11-11 (R 4.5.3, coloc 5.2.3) sobre a
entrada atual (`pipeline/data/stx6_crosscheck_colocR_output.tsv`). Diferença
máxima por variante: 1,6×10⁻¹⁵ nos dois. `relatorio_validacao_coloc_R.md` foi
reescrito e diz o que aconteceu. Comprovação:
`python pipeline/scripts/crosscheck_coloc_R.py --so-oraculo`;
`test_oraculo_snp_pp_h4_bate_com_coloc_r`;
`test_segundo_oraculo_coloc_r_sobre_a_entrada_atual`.

**G3 — Fator de Bayes de Wakefield (corrigido).** `√r` → `√(1−r)`. Uma função
única (`coloc_abf.log_abf`) serve à colocalização e ao fine-mapping
(`finemap_ld.py` já tinha a forma certa; a massa de 90,5% não muda).
Efeito isolado no H4 da entrada da v0.4: 0,978809 → 0,978676.

**G4 — Prior de efeito W (corrigido).** `0,04²` → variância 0,04 para o GWAS
caso-controle e 0,0225·sdY² para o eQTL, como no `coloc`. sdY = 1 (expressão
normalizada); a estimativa de sdY a partir dos dados fica entre 0,67 e 1,00 por
conjunto e está no relatório. Sensibilidade a W (0,0016 a 0,1): H4 de 0,9787 a
0,9796. A causa exata do `0,04²` no histórico do arquivo não foi investigada.

**G5 — Hipóteses mal descritas (corrigido).** H2 é "associação só com o traço
2", não "duas variantes distintas". As descrições estão em
`coloc_abf.HIPOTESES`; "H2+H3+H4" saiu de scripts, relatórios e manuscrito; o
rótulo `H4/(H3+H4)` agora é a conta `H4/(H3+H4)` (`coloc_abf.h4_condicional`).

**G6 — Harmonização por posição (corrigido).** `pipeline/lib/harmoniza.py`:
chave (posição, REF, ALT), indels aparados, linhas repetidas por rsID
deduplicadas, meta só de alelos idênticos, GWAS casado pelos dois alelos com
inversão de sinal, descartes contados. Com a lógica antiga, 18 das 651 posições
da meta misturavam alelos (reproduzido em
`test_logica_antiga_misturava_18_posicoes`). Agora: 674 variantes em 650
posições; 390 casadas com o GWAS (as mesmas posições); 0 inversões de sinal, 0
incompatíveis, 0 só na fita complementar. O H4 não muda (0,979605).

**G7 — Sensibilidade a priors (corrigido).** Os scripts emitem a tabela de
sensibilidade a p12 com p1 e p2 fixos e a tabela de sensibilidade a W. O
cenário antes chamado "conservador" fica registrado com a explicação de que a
razão p12/(p1·p2) sobe de 10³ para 10⁵ e favorece H4.

**G8 — Tamanhos amostrais do GTEx (corrigido).** 285/272 → 268/263 (metadata
r8 do eQTL Catalogue, commit `7a5b65b`). Os scripts leem os n de
`pipeline/data/proveniencia_qtl.tsv`. Os n não entram no fator de Bayes.

**G9 — Interpretação (corrigido).** Relatórios, §4.7 do manuscrito e READMEs
dizem: suporte a variante compartilhada sob o modelo de um sinal causal por
traço; sensibilidade a p12; robustez numérica; limites (LD não modelado,
doadores compartilhados entre os tecidos do GTEx, tecido); não é mediação; não
é resultado novo. O diagnóstico "quanto vem do prior" foi recalculado: razão
H4/H3 a priori ≈ 2,57 com 390 variantes equivalentes; a posteriori ≈ 48.

**G10 — sQTL (corrigido).** Recalculado com a implementação única; o limiar
"Bonferroni" sobre PP.H4 foi retirado. Continua valendo: nenhum cluster de
sQTL do próprio STX6 nos cinco conjuntos. Dos seis testes em genes vizinhos, o
maior PP.H4 é 0,60 (KIAA1614, GTEx cerebelo), com 21% de concordância de
direção e sem repetição nos outros conjuntos; não é tratado como
colocalização. Corrigida também a chave de cluster, que nunca era normalizada
(o identificador tem quatro campos, e o código esperava cinco).

### miRNA de sangue (GSE140069)

**M1 — OLS instável (corrigido).** `pipeline/lib/ols.py`: QR de Householder;
resposta constante, posto deficiente, falta de graus de liberdade e ajuste
perfeito viram "não estimável", sem p. Defeito reproduzido: com o solver
antigo, os 74 miRNAs constantes recebiam p = 0,0203 com float do Python e
≈ 9×10⁻⁶ com `numpy.float64` neste ambiente. Comprovação: `tests/test_ols.py`;
`test_ols_ajustado_bate_com_statsmodels` (os 865 testes).

**M2 — Universo do BH (corrigido).** Universo declarado = testes estimáveis
(865). As contagens do universo antigo (939) aparecem ao lado em todos os
relatórios. O resultado ajustado é 1 nos dois.

**M3 — Codificações frágeis (corrigido).** Grupo e sexo são validados contra
as categorias esperadas; idade e RIN têm de ser numéricos; identificadores
repetidos no FDR são erro; planilha e series matrix têm de concordar no grupo.
Comprovação: `test_categorias_inesperadas_levantam_erro`.

**M4 — "A idade explica ~97%" (corrigido).** Retirado do relatório de idade e
do manuscrito. O texto agora dá as contagens por modelo e diz que uma razão
entre contagens de significativos não é fração atribuível.

**M5 — miR-500a-3p (verificado e descrito).** Acima do piso em 27 de 57 casos e
em 46 de 48 controles: o β de −7,9 mede a taxa de detecção. Dito no relatório
e no manuscrito.

### Expressão cerebral (GSE160208)

**E1 — "Réplica exata" (corrigido).** A ordem dos filtros e o universo são
parâmetros de `analise_gse160208.py`. O texto diz o que foi reproduzido: a
contagem de 184, com o filtro de magnitude antes do FDR.

**E2 — 437 × 447 e genes degenerados (corrigido).** 58 genes sem variância no
córtex frontal são marcados como não estimáveis. 441 no universo de 742; 437
no de 800. O "447" não foi reproduzido em nenhuma configuração.

**E3 — Docstring (corrigido).**

### Integração sangue × cérebro

**I1 a I5 (corrigidos).** K restrito ao painel testável; espécie do gene-alvo
humana; miRNAs sem alvo fora do teste e do FDR; leitura com `csv`; "controle
negativo" sem teste e leitura de mecanismo retirados; poder declarado.
As âncoras do dossiê (cálculo antigo e "correto" com N = 800) são reproduzidas
em `tests/test_integracao.py`. O resultado continua nulo.

### Reprodutibilidade e engenharia

**R1 — GWAS (corrigido).** `pipeline/scripts/obter_gwas.py` baixa do GWAS
Catalog, retoma se a conexão cair e confere o MD5
(`071790d80ccae0b41adabc7e0eefbf53`). Os scripts que leem o arquivo passam por
`gwas_fonte.exigir_gwas()`, que explica como obtê-lo.

**R2 — Dependências (corrigido).** `requirements.txt` com versões fixadas,
única fonte, usada pelo `make install` e pelo CI.

**R3 — Makefile (corrigido).** `clean` não apaga dados versionados (teste:
`test_make_clean_nao_apaga_nada_versionado`); instalação em `.venv`; alvos
`dados-gwas`, `relatorios-offline`, `relatorios-gwas`, `relatorios-rede`,
`relatorios`.

**R4 — Proveniência do eQTL (corrigido).** `pipeline/data/proveniencia_qtl.tsv`
registra release, commit da metadata, janela, data e SHA-256 de cada cache.
Em 2026-11-10 os nove caches eram idênticos, byte a byte, ao que o eQTL
Catalogue servia para a mesma janela. Se a r8 é final ou prévia não foi
apurado; o registro de checksums cobre os dois casos.

**R5 — Arquivos soltos (corrigido).** Dez índices `.tbi` removidos da raiz.

**R6 — Regeneração do zero (feito; ver `auditoria/PROGRESSO.md`).** Clone limpo
em outro diretório, `make install`, `make test`, `make dados-gwas`,
`make relatorios`. O teste
`test_relatorio_versionado_e_o_que_o_script_gera` roda os scripts offline e
exige que a saída seja igual ao relatório versionado.

### Testes

**T1 (corrigido).** O teste que exigia "0.9950" foi substituído por testes que
calculam. **T2 (corrigido).** Colocalização, hipergeométrico, regressão
ajustada e contagens de expressão têm testes que recalculam contra referência
independente. **T3 (corrigido).** Os testes acoplados a "97%", "v0.4" e "v3"
foram substituídos por `tests/test_textos.py`, que recalcula cada número antes
de procurá-lo no texto. Os guardas de privacidade e de integridade de citação
não foram tocados.

### Documentação e manuscrito

**D1 (corrigido).** As promessas de "tudo reproduzível com a biblioteca
padrão" foram trocadas pela descrição das dependências e do dado não
versionado. **D2 (corrigido).** Manuscrito v0.5 com nota de correção no início;
PDF regenerado. **D3 (corrigido).** λGC = 1,0587 nos dois relatórios.

## Pendências, com o motivo

- **Identidade gene a gene com a lista S1b e q-valores do Qlucore (seção 2.4
  do dossiê).** O suplemento do artigo não está no repositório; a comparação
  de 2026-08-24 não foi refeita.
- **R6, parte que depende de terceiros.** `finemap_ld.py` e
  `valida_offset_grch38_grch37.py` dependem do Ensembl REST e do NCBI
  E-utilities no momento da execução; não há cópia versionada dessas respostas.
- **Revisão científica do §4.7.** O texto está coerente com os números; não foi
  lido por alguém de genética estatística.
- **Verificação por revisor independente.** O revisor de contexto novo previsto
  no plano foi interrompido duas vezes por limite de uso da conta e não
  concluiu. A conferência final foi feita pelo próprio autor da correção, a
  partir de um clone limpo (18 mutações, todas pegas pela suíte; recálculo com
  código separado; `coloc.abf` real). É uma verificação mais fraca que a de um
  terceiro; ver `auditoria/PROGRESSO.md`, onda 7.
- **Versão publicada.** O registro no Zenodo e o site publicado continuam com a
  conclusão da v0.4 até uma nova versão ser depositada.

## Problemas novos encontrados durante a correção

- **N1 (corrigido).** Trechos de relatórios tinham sido escritos à mão depois
  de gerados (seção 3b do QC, "reconciliação" e "perda neuronal" do GSE160208):
  regenerar os apagava. Passaram para os scripts. Um deles estava errado
  ("30 dos 41 hits em PRNP").
- **N2 (corrigido).** `gera_figuras_v2.py` tinha os valores do gráfico de
  floresta dos miRNAs digitados à mão, e eles não correspondiam aos dados
  (d bruto de miR-16-5p: −0,17 na figura, −1,04 nos dados). Passou a calcular.
- **N3 (corrigido).** O manuscrito atribuía o menor p do eQTL-meta a
  chr1:180.949.780 (6,60×10⁻⁴⁷); o menor é 3,44×10⁻⁴⁷, em chr1:180.951.692.
- **N4 (corrigido).** A tabela de λ por estrato do manuscrito trazia n em
  dobro em relação ao relatório.
- **N5 (corrigido no que cita resultados).** A documentação antiga ainda
  mostrava "60 miRNAs significantes" (número da v1), "réplica exata" e a
  leitura "o sangue reflete a periferia". Atualizado em português e inglês.
- **N6 (corrigido em 2026-12-03; ver a última seção).** A referência 2 do manuscrito tem título e terceiro
  autor diferentes dos que o próprio repositório registra para o mesmo DOI
  (`validacao_cruzada_gse160208_artigo_original.md`). Precisa de conferência na
  fonte.
- **N7 (não tratado).** `README.en.md` ainda lista no mapa do repositório
  arquivos que não são versionados.
- **N8 (não tratado).** `valida_offset_grch38_grch37.py` ainda casa variantes
  só pela posição; a conclusão dele (offset constante) não depende disso.

## Revisão independente e referências (2026-12-03)

Uma revisão independente feita por agente de IA, em sessão de contexto novo (não é a revisão
humana de genética estatística, que continua pendente), recalculou o §4.7 por uma terceira
implementação a partir de `pipeline/data/stx6_crosscheck_input.tsv` e reproduziu todos os números
(PP.H4 0,979605; diferença máxima por variante para o `coloc.abf` de 1,55×10⁻¹⁵). A conferência da
lista de referências no PubMed achou os erros abaixo, corrigidos no manuscrito. Nenhum número
nem conclusão muda.

| Item | Antes | Depois | Fonte |
|---|---|---|---|
| Título | "…refines the STX6 signal" | "…reproduces the colocalization of the STX6 signal with brain STX6 expression" | o §4.7 diz que o resultado reproduz [1,4] |
| Ref. 2 | título "Neuropathological markers of brain microRNAs…"; 3º autor Suteika G | título e autores do registro (3º autor Broholm H) | PMID 33375642 |
| Ref. 3 | autores Fromm C, Schindler M | Thompson AGB, Mok TH | PMID 32769986 |
| Ref. 4 | PMID 39865673 (é um artigo de química do *J Am Chem Soc*) | PMID 39865733 | PubMed; Amass |
| Ref. 5 | "Minikel EV, Prusiner SB. Analysis of Guizhou Prion Disease…", doi …aad4584: não localizada no PubMed e não citada no texto | Giambartolomei et al. 2014, o método do §3.5 e do §4.7, que era citado só pelo nome | PMID 24830394 |
| Ref. 6 | título "Approximate Bayes factors…", 33(2), doi 10.1002/gepi.20207 (DOI de outro artigo) | "Bayes factors for genome-wide association studies: comparison with P-values", 33(1), doi 10.1002/gepi.20359; agora citada no §3.3 | PMID 18642345 |
| Ref. 8 | Zhang Y; "…multiple causal variants" | Zhang W, Lu T, Sladek R; "…multiple causal signals" | PMID 38688586 |
| Ref. 9 | Wingo TR, Damoiseaux R, Sittler A; "…Alzheimer disease" | Wingo AP, Liu Y, Gerasimov ES; "…Alzheimer's disease pathogenesis". A Discussão agora diz que, nesse estudo, a evidência de causalidade do STX6 foi conflitante entre COLOC e SMR/HEIDI | PMID 33510477 |
| Ref. 10 | "Prion Alliance / Cure Alzheimer's Fund (cureffi.org)", sem obra nem identificador | Minikel EV, Vallabh SM, et al., *Sci Transl Med* 2016 (o precedente citado na Introdução) | PMID 26791950 |
| Ref. 11 (nova) | — | eQTL Catalogue (Kerimov et al. 2021), citado no §3.5 | PMID 34493866 |
| Ref. 12 (nova) | — | GTEx Consortium 2020, citado no §3.5 | PMID 32913098 |
| Resumo e Introdução | "…identified PRNP, STX6 and GAL3ST1 … in 4,110 cases and 13,569 controls" | o N passa a ser atribuído à fase de descoberta depositada (GCST90001389); a identificação dos loci usou também a replicação | API do GWAS Catalog (GCST90001389) |

**PDF:** `preprint/manuscrito_preprint.pdf` não foi regenerado nesta mudança. Rodar `make pdf`
antes do release.

## Renumeração das seções de Resultados (2026-12-08)

O manuscrito saltava de §4.5 para §4.7. As seções foram renumeradas sem mudança de conteúdo:
§4.7 → §4.6 (colocalização STX6), §4.8 → §4.7 (splicing), §4.9 → §4.8 (clumping cego),
§4.10 → §4.9 (ética e escopo). Referências cruzadas no manuscrito e nos três READMEs foram
atualizadas. As menções a "§4.7" acima e em `auditoria/` referem-se à numeração antiga e foram
mantidas como registro.

## n estimado dos dois conjuntos do GTEx e consistência interna do GWAS (2026-12-13)

Conferência planejada como C1 na onda 2. Script, testes e números:
`pipeline/scripts/confere_n_qtl_e_gwas.py`, `tests/test_confere_n_qtl_gwas.py`,
[`relatorio_conferencia_n_qtl_gwas.md`](pipeline/reports/relatorio_conferencia_n_qtl_gwas.md).

**G8 revisto.** A MAF publicada pelo eQTL Catalogue é k/(2n). Nos caches do GTEx DLPFC
(QTD000176) e cerebelo (QTD000166) ela só fecha com n = 175 e 209 (estimativa pela granularidade; são exatamente os
tamanhos publicados do **GTEx v8**),
embora a metadata r8 rotule os conjuntos como GTEx_v10 com 268 e 263. Nos outros três conjuntos o
n da metadata fecha exatamente (controle positivo). O erro foi nosso, não do eQTL Catalogue: o r8
mantém os IDs de conjunto do GTEx v8 para o v10, e as sumstats r8 do GTEx ainda não estavam no FTP
(issue #58 de eQTL-Catalogue/eQTL-Catalogue-resources); os arquivos que baixamos são os do release 7.
A coluna `n_amostras` da proveniência continua registrando a metadata r8; o número de amostras que
de fato gerou os arquivos é o do release 7.

| Resultado | Antes | Depois |
|---|---|---|
| Amostras da meta cerebral do STX6 | 2.156 (metadata) | **~2.009** estimadas pela MAF dos arquivos (2.156 pela metadata) |
| PP.H4 principal (sdY = 1) | 0,9796 | 0,9796 (n não entra no fator de Bayes) |
| sdY estimado, GTEx DLPFC / cerebelo | 0,81 / 1,00 | 0,65 / 0,89 com os n estimados |
| Cenário GLS extremo (todos os doadores em comum): ρ máximo e PP.H4 | 0,991; 0,597 | 0,915; 0,979 com os n estimados |

O relatório da meta mantém o n da metadata no cenário GLS, porque ele dá o pior caso, e passa a
citar os n estimados. O manuscrito v0.5.1 diz "GTEx v10 … n=268 … n=263" e "2,156 samples": **corrigido
no manuscrito do repositório em 23/12/2026** para GTEx v8 (n = 175 e 209) e 2,009 (o PDF publicado não
é reescrito). O corpus de evidências mantém 2.156 como "pela metadata".

**GWAS GCST90001389 (o arquivo depositado).** Duas inconsistências do próprio arquivo, sem efeito
nas análises do repositório, que usam só β e EP:

- sinal(β) ≠ sinal(log OR) em 1.193.436 variantes (18,9%), mas em nenhuma das 213 com p < 10⁻⁵;
  β/EP reproduz o p_value (mediana |Δz| ≈ 3×10⁻⁶), OR/IC não (mediana |Δz| ≈ 0,38). β/EP/p e
  OR/IC vêm de modelos diferentes.
- `effect_allele_frequency` está no outro alelo em 47 das 388 variantes da janela do STX6
  casadas com o 1000G EUR (e em 276 no locus PRNP). O teste de sinal por LD com o líder não
  acha incoerência nas 23 delas que passam no filtro (|r| ≥ 0,3 e |z| ≥ 2; as outras 24 não são
  testadas). O teste é relativo ao líder e não prova
  a orientação absoluta nem a causa da troca. A MAF não muda com a troca, então λ por faixa de MAF não é afetado; a
  colocalização usa só β e EP.

## Apêndice A do dossiê e primeira passada do fine-mapping (2026-12-15)

Dois itens remanescentes da triagem da issue #6, sem mudança de número publicado:

- **Apêndice A do dossiê.** O script de verificação rápida das âncoras de colocalização
  (`auditoria/DOSSIE_AUDITORIA_DCJ_STUDY.md`) mandava rodar `verifica_ancoras_coloc.py`, que não
  existe como arquivo, e, salvo à mão, quebrava no passo do oráculo (`KeyError: 'PP4_colocR'`):
  a saída do `coloc.abf` real ganhou uma linha `#` de versões no commit `52c0637`. O apêndice agora
  diz para salvar o bloco antes de rodar; o script ignora linhas `#`, casa variantes por `pos_b37`
  e imprime a diferença com dois algarismos (1.1e-16, antes 1.1102230246251565e-16). As seis
  linhas de PP.H2–H4 não mudaram. `tests/test_dossie_apendice_a.py` extrai o bloco do dossiê, roda-o
  e exige a saída esperada.
- **`make relatorios-rede`.** A primeira passada de `finemap_ld.py` herdava `LD_POP` do shell; com
  `LD_POP` exportado em EUR, as duas passadas rodavam em EUR e os relatórios de ALL não eram
  regenerados. A primeira passada agora fixa `LD_POP=1000GENOMES:phase_3:ALL`, que já era o padrão
  do script.

## Poder nos tipos celulares do STX6: z = 6, não z ≥ 6 (2026-12-19)

Revisão do CodeRabbit no PR #64, sem mudança de número:

- **`research/onda2_stx6_tipos_celulares/RELATORIO.md` (PR #63) e `FINDINGS.md`.** O texto dizia que um eQTL
  com "z ≥ 6" seria achado em 88–92% das vezes. Os 88–92% são da simulação com z = 6; com z = 8 o poder é
  99,5–100% (`q4_poder.tsv`). O texto agora dá os dois pontos.
- **Mesma frase.** "Os dados excluem um efeito do tamanho do de oligodendrócitos" comparava tamanhos de efeito
  entre tipos, o que o `PLANO.md` proíbe (escalas de normalização diferentes). A simulação é na escala de z, que
  depende também do n de cada tipo. O texto agora fala em z comparável ao de oligodendrócitos.
- `tests/test_tipos_celulares_stx6.py` confere os dois pontos de poder e recusa as duas formulações antigas.

## O "release 8" do eQTL Catalogue era o anterior; e a razão de Wald do PRNP não vale como efeito de PRNP (2026-12-23)

Sem mudança de número publicado; muda o rótulo de uma fonte e a leitura de um resultado.

- **R4 e G8 revistos: a pasta.** `pipeline/data/proveniencia_qtl.tsv` diz "release: r8", e os textos repetem. Os arquivos vieram de
  `eQTL/sumstats/`, a pasta anterior. O release 8 está em `eQTL/r8/sumstats/`, em parquet, com datas de 09 a 12/2026. Em 13/12 isso foi percebido só
  para o GTEx. Dos 13 conjuntos de STX6 comparados, 12 têm valores diferentes no r8; só o CommonMind (QTD000075) é idêntico. Os de sQTL não foram
  comparados. Exemplo: Fairfax LPS 2 h no líder do GWAS tem β 0,359 (EP 0,064) no cache e 0,302 (0,055) no r8.
- **Efeito nos resultados: nenhuma classe muda.** Com o r8 de verdade, STX6 na meta cerebral dá PP.H4 0,979 (publicado: 0,980) e KIAA1614 dá PP.H3 1,000. No
  Fairfax, LPS 2 h continua com PP.H4 0,96 e o repouso com PP.H3 1,00
  ([`research/onda3_stx6_r8/`](research/onda3_stx6_r8/RELATORIO.md), S6). Os números publicados continuam os dos arquivos antigos, cujos SHA-256 estão
  certos. O cabeçalho da proveniência e os textos que dizem "release 8" ficam para um PR próprio, com os hashes de evidência.
- **Razão de Wald do PRNP (`research/onda2_prnp/`).** O relatório avisava que o efeito do rs17327121 em genes vizinhos não tinha sido checado. Foi: a
  variante também baixa SLC23A2, RASSF2 e PRND, com a mesma variante no topo
  ([`research/onda3_prnp_vizinhos/`](research/onda3_prnp_vizinhos/RELATORIO.md)). O OR de 0,93 a 0,94 por DP **não** pode ser lido como efeito
  da expressão de PRNP. `FINDINGS.md`, READMEs e o relatório passam a dizer isso.
- `tests/test_onda3_r8.py` recalcula os z a partir dos caches e confere tabelas e números dos textos.

## Fine-mapping: STX6 é 98,1%, não 90,5%; e o líder do GAL3ST1 está no 1000G (2026-12-23)

Dois erros de `pipeline/scripts/finemap_ld.py`, presentes desde agosto de 2026 e publicados no preprint (DOI). Foram achados numa auditoria interna do código
e confirmados por uma rota independente (Wakefield reescrito e LD calculado dos genótipos do 1000G EUR versionados aqui).

| Resultado | Antes | Depois | Causa |
|---|---|---|---|
| Massa do STX6 no cluster do líder, r² ≥ 0,8 (ALL e EUR) | 90,5% | **98,1%** | As posições dos parceiros de LD só eram buscadas quando a âncora não era o líder. As variantes além das 20 primeiras ficavam sem r² e contavam como "fora do painel" |
| Massa do GAL3ST1, r² ≥ 0,8 (ALL e EUR) | 0,0% ("lead ausente do 1000G", "haplótipo provavelmente de baixa frequência") | **100,0%**, em duas variantes comuns | O script testava só o primeiro rsID que o dbSNP devolve. O do painel é o terceiro, rs2267158 (frequência do alelo C 0,34 nos europeus) |
| Massa do PRNP | 58,9% (ALL), 80,9% (EUR) | sem mudança | — |

- **Confirmação externa.** Küçükali 2025, já citado pelo projeto, publica os mesmos valores com outro programa: 22 variantes no conjunto credível do STX6 e, no GAL3ST1, rs2267158 com 57,8% e
  rs2267161 com 42,2% (`research/comparacao_kucukali_2025/`). Ter comparado antes teria evitado o segundo erro.
- **O que muda na leitura.** O STX6 fica mais concentrado num só bloco do que dizíamos. A ressalva sobre replicar o GAL3ST1 por imputação cai: o sinal é bem marcado por variantes
  comuns. Colocalização, QC e clumping não usam estes números.
- **Por que passou.** O teste exigia a string "90.5%" e travava o valor errado. `tests/test_finemap_ld.py` agora **recalcula** a massa do STX6 por outra rota.
- **Feito em 23/12/2026:** o manuscrito (§3.5, §4.3, resumo e discussão) e o PDF do repositório dizem 98,1% e descrevem as duas variantes do GAL3ST1, com nota de correção no
  topo. A versão publicada (v0.5.2, no Zenodo) não é reescrita e continua com o valor errado até o autor publicar a próxima.
  A v0.5.3 leva essas correções e foi publicada em 24/12/2026 (doi:10.5281/zenodo.25589164).
- A linha da tabela de novembro "massa de fine-mapping do STX6 de 90,5% … sem mudança", acima, fica como registro do que se pensava.

## A coluna de frequência do GWAS é a MAF, e uma frase falsa sobre o λ (2026-12-23)

- **`effect_allele_frequency` do GCST90001389.** Dizíamos que ela vinha "trocada" em 47 variantes do STX6 e 276 do PRNP. Não é troca: nos 6.314.492 registros nenhum valor
  passa de 0,5, então a coluna é a MAF. As conferências cegas 04 e 05 já diziam isso e não tínhamos incorporado. Colocalização, fine-mapping e λ por faixa de MAF não mudam.
- **Teto da prevenção.** O alelo de risco do GAL3ST1 é o comum (T), e o cálculo usou a frequência do raro. Com a certa, o RR médio no 1% de maior risco vai de 2,07 a 2,03 e o
  ensaio, de 1,68 a 1,71 milhão de pessoas. A conclusão não muda. O cenário principal fica como publicado; a correção entrou como cenário próprio.
  A tradução em inglês do relatório ficou sem essa correção até o fim do mesmo dia; agora um teste compara as duas versões com o `teto.json` e entre si.
- **λ.** `relatorio_lambda_gc.md` dizia "declaramos correção por genomic control nas inferências primárias". Essa correção nunca existiu no código. A frase foi trocada; nenhum
  número muda.

## Defeitos de código sem efeito em número publicado (2026-12-23)

- **Ledger.** `make corpus` aceitava um valor em `numbers.json` diferente da evidência que ele cita. Agora o valor tem de estar na evidência e na linha citada da fonte; os 92
  números de hoje passam, dois deles declarados como derivados.
- **Figura de Manhattan.** O eixo x misturava os cromossomos, porque o arquivo vem ordenado por p. A figura versionada foi refeita; nenhum texto a citava.
- **Welch.** As três cópias davam p a uma linha constante por erro de arredondamento. Nos dados reais nenhuma linha caiu nisso.
- **QC do GWAS.** A tabela das 20 menores só saía certa com o arquivo ordenado por p, que é o caso do depositado.
- **`finemap_stx6.py`** gravava por cima do relatório de `finemap_ld.py`. Agora tem arquivo próprio.
- **Testes que não testavam.** `pytest.approx` tem tolerância absoluta de 1e-12 por padrão, então um p-valor menor que isso passava contra qualquer outro também menor. Era o caso do
  p = 7,60×10⁻⁴⁷ do eQTL do STX6 e podia ocorrer em outras comparações de p-valor. Com `abs=0` todas continuam passando: os números estavam certos, a conferência é que não valia.
- **Número publicado sem trava.** Trocar um p-valor no preprint e rodar `rehash_evidence.py --write` passava em `make corpus` e em `make test`. `tests/test_numeros_publicos.py` agora
  compara cada número do resumo do preprint e das tabelas dos READMEs com o ledger e os relatórios. O resto do corpo do preprint ainda não tem essa trava.

## Duas frases da onda 3 e da comparação com Küçükali, corrigidas no mesmo dia (2026-12-23)

Achadas pela dupla checagem interna, antes de chegarem à `main`. Nenhum número estava errado.

- **"O eQTL do repouso é real".** A meta dos seis estudos de RNA-seq usou efeito fixo, com I² de 77%. Com efeitos aleatórios o IC vai de −0,62 a −0,01 SD, e com a correção de
  Hartung-Knapp inclui zero (−0,72 a +0,08). O efeito aparece em três estudos, não no maior. O texto passa a dizer isso; o teste pré-registrado (T3, Nassiri) não muda.
- **"12 dos 13 números batem".** A faixa publicada para 10 regiões do cérebro contava duas vezes. São 11 valores pontuais, todos batem; a faixa fica à parte. O GTEx frontal, que
  estava fora dela (70,2%), entra com o arquivo do GTEx v10 (97,8%): faltava poder no arquivo antigo.

## Tipos celulares do STX6: variantes com alelos trocados fora do coloc.susie (2026-12-23)

Achado da conferência cega 08 (`verificacao/08-stx6-tipos-celulares/`), corrigido no mesmo dia:

- **O que estava errado.** `research/onda2_stx6_tipos_celulares/scripts/coloc_tipos_celulares.py` e `q4_poder.py`
  (PR #63) só passavam ao SuSiE as variantes cuja chave (posição, REF, ALT) aparecia igual no painel de LD. No Bryois
  o ALT é o alelo testado, não o da referência: em 107 das 295 variantes ele é o REF do painel. Essas 107 ficavam
  fora do coloc.susie e da simulação de poder. O coloc.abf usava as 295 e não muda.
- **Antes e depois.** coloc.susie em oligodendrócitos: PP.H4 0,996 → **0,957** (a conferência deu 0,9566; os conjuntos
  credíveis têm 22 variantes no GWAS e 21 no eQTL nos dois lados). Nenhum outro tipo ganha conjunto credível de eQTL, e
  nenhuma classe muda; n = 100 dá o mesmo. Poder nos tipos negativos: 0–0,07 → **0–0,12** no |z| observado,
  0,885–0,92 → **0,905–0,935** em z = 6, 0,99–1,0 em z = 8. `RELATORIO.md`, `FINDINGS.md` e as tabelas foram refeitos.
- **Correção.** As variantes com alelos trocados entram com a dosagem do painel e os dois z com o sinal invertido
  (`no_painel()` em `coloc_tipos_celulares.py`).
- **Alcance.** Nenhum outro script tem o problema: nos 28 arquivos de eQTL de STX6 e nos 5 de KIAA1614 do eQTL
  Catalogue, nos 55 caches r8 de `research/onda3_stx6_r8/dados/` e nas entradas de `pipeline/scripts/coloc_susie_stx6.py`, nenhuma variante tem os alelos trocados em
  relação ao painel. O valor 0,996 não está no preprint nem em versão depositada no Zenodo; só em `FINDINGS.md` e no
  relatório da pasta, desde o PR #63 (18/12/2026).
- `tests/test_tipos_celulares_stx6.py` confere os novos números e recusa o 0,996; `verificacao/scripts/concordancia.py`
  compara os 14 pares da conferência 08.

## Quantas conferências cegas, e se todas bateram (2026-12-23)

- `FINDINGS.md`, `REVIEW.md` e `README.md` diziam "cinco análises" refeitas às cegas; `README.pt-BR.md` e `README.es.md`, "quatro". São **oito** (01 a 05 e 07 a 09).
- `FINDINGS.md` dizia que todos os valores bateram. A conferência 08 achou um erro nosso (seção acima); os valores batem depois da correção. O texto passa a dizer isso.
- `tests/test_metadados_citacao.py` conta as pastas com resultado e confere o número nos seis textos.
- Os guias para leigos diziam "2.009 pessoas" na meta-análise do cérebro. São **2.009 amostras**: os dois tecidos do GTEx têm doadores em comum, então as pessoas são menos. O número é
  uma estimativa feita a partir dos arquivos (`pipeline/reports/relatorio_conferencia_n_qtl_gwas.md`). O texto dos três guias foi trocado em 23/12/2026; o preprint sempre disse amostras.

## Afiliação do autor (2026-12-24)

- O preprint, o `CITATION.cff`, o `.zenodo.json`, os READMEs e o `REVIEW.md` diziam "Independent Researcher"; a nota STX6 × mieloides dizia "Litho Foundation". A afiliação é
  **Litho Foundation, Brazil**, por decisão do autor, e agora é a mesma em todos (`tests/test_metadados_citacao.py`). O arquivo da v0.5.3 no Zenodo saiu com a afiliação anterior.
- **25/12/2026: volta para "Independent Researcher, Brazil"** em todos os textos, também por decisão do autor. "Litho Foundation" continua na nota STX6 × mieloides
  das v0.5.2 e v0.5.3 arquivadas no Zenodo e em cinco e-mails enviados a possíveis revisores em 25/12/2026. Nenhum dos dois é reescrito.

## Nota STX6 × mieloides: de onde vêm os eQTL (2026-12-25)

- A nota dizia que os eQTL vinham do "eQTL Catalogue release 8". **Errado:** os arquivos usados vieram da pasta `sumstats/`, anterior ao release 8. O repositório já
  registrava isso para os dados, e a nota ficou para trás; as v0.5.2 e v0.5.3 arquivadas trazem a frase errada. **Agora:** a nota diz a origem certa, e a seção 3.7 nova repete os
  resultados principais com o release 8 (Fairfax com LPS por 2 h, PP.H4 0,96; em repouso, PP.H3 1,00: a mesma leitura). Nenhum número das seções anteriores muda. A interpretação e as conclusões do autor não mudam; duas limitações, dentro da discussão, passam a citar o release 8.
- A versão corrigida é a que está no Zenodo como preprint, doi:10.5281/zenodo.25619566. Teste: `tests/test_manuscrito_stx6.py`.

## Preprint principal: promotor do GAL3ST1 e n do GTEx no §4.6 (2026-12-25)

Dois erros que continuavam no manuscrito, inclusive no da v0.5.4 arquivada, achados na leitura feita antes de trocar o registro do Zenodo. Nenhum muda um resultado.

- **§4.2, tabela.** A anotação do líder do GAL3ST1 dizia "promoter/5′ region". **Errado:** rs2267158 fica 262 pb depois da ponta 3′ do gene, que está na fita negativa (Ensembl GRCh37).
  O erro já estava corrigido nos textos do sulfatídeo, e o preprint ficou para trás.
- **§4.6.** Os dois tecidos do GTEx apareciam com n = 268 e 263. **Certo:** 175 e 209, como o próprio §3.5 já dizia. Os n não entram no fator de Bayes.
- **Por que passou.** O teste exigia a frase com 268 e travava o valor errado. Agora ele lê os n do relatório de conferência e calcula a distância ao gene (`tests/test_textos.py`).
- **Zenodo.** O registro do preprint (v0.5 de 13/12/2026, doi:10.5281/zenodo.25161606) trazia ainda os 90,5% e o GAL3ST1 "ausente do 1000G". A revisão 2, doi:10.5281/zenodo.25620677,
  leva todas as correções. A versão antiga continua acessível lá, com o aviso de que há uma mais nova.

## Sulfatídeo: escala do teste no cérebro e o que se dizia de FADS1/2 (2026-12-24)

**O que estava na v0.5.3 arquivada** (corrigido em 25/12/2026; esta entrada dizia que nada disso estava numa versão publicada, e era falso): os valores do cérebro
(primeiro item) e a frase sobre a orientação do instrumento do chr17 (último item), em `research/sulfatideo_gal3st1/RELATORIO.md`. Os itens de imagem (FADS1/2, UGT8 e
palindrômicas) entraram depois da v0.5.3, e o artigo ainda era rascunho.

- **Cérebro (`research/sulfatideo_gal3st1/`).** O coloc com o sulfatídeo cerebral usava o beta do arquivo com um prior em desvios-padrão, mas um desvio-padrão
  desse traço vale cerca de 0,22 na escala do arquivo. **Antes:** PP.H1 0,96 e PP.H4 0,0061. **Depois:** PP.H1 0,89 e PP.H4 0,025. O teste continua indeciso.
  Achado pela conferência cega 10 (`verificacao/10-sulfatideo-gal3st1/`); recalculado em `reanalise.json` e em `tests/test_sulfatideo.py`.
- **FADS1/2 na imagem (`research/sulfatideo_cerebro/`).** O relatório, o `FINDINGS.md` e o título do rascunho diziam que o nível de sulfatídeo "não prevê a direção na substância branca".
  Com `coloc.susie`, cinco dos seis traços não têm conjunto crível ali e o sexto tem outro sinal (PP.H3 0,994). **Agora:** o padrão de GAL3ST1 não se confirma em FADS1/2.
- **UGT8 na imagem.** "Mais de um sinal em cada traço" vinha de um traço só. **Agora:** indício de um pico em UGT8 que não é o do sulfatídeo, sem conjunto crível.
- **Desvio do plano não declarado.** As palindrômicas com frequência entre 0,42 e 0,58 deviam sair das janelas de imagem e não saíam. Agora saem; nenhuma probabilidade muda mais de 0,012.
- **Orientação do instrumento do chr17.** O relatório e o rascunho diziam que ela não podia ser conferida. Pela frequência não pode; pela LD pode, e está certa (81 de 81 vizinhas concordam).
- Testes: `tests/test_sulfatideo.py` e `tests/test_sulfatideo_cerebro.py`.

## Nota STX6 × mieloides: a segunda sonda do microarray (2026-12-28)

- **O que faltava.** O microarray do Fairfax mede STX6 com duas sondas. A nota, o relatório e a versão 1 do artigo (doi:10.5281/zenodo.25619566) usam só a
  ILMN_2157951, a única que o Open Targets 26.12 traz para este sinal, e não diziam que existe a ILMN_1777915.
- **Como foi achado.** Numa conferência dos nossos dados contra as fontes públicas, em 28/12/2026, depois de publicada a versão 1.
- **O que muda.** Com a segunda sonda, o LPS 2 h não passa a regra de robustez (PP.H4 0,73–0,96, sem conjunto credível em 6 de 24 configurações; poder 0,45).
  O IFNγ 24 h, que não passava, passa (0,82–0,98). O teste pós-hoc de resposta ao LPS não se sustenta (p BH 0,064; era 0,011 com a primeira).
- **O que não muda.** Nenhum número da versão 1. O sentido do efeito é o mesmo com as duas sondas, e em repouso o eQTL continua sendo de outra variante.
- **O que não é cego.** O plano (`research/onda2_stx6/nota/PLANO_G.md`) foi para o git antes do coloc.susie com a segunda sonda, mas depois de ver o coloc ABF dela (0,97 no LPS 2 h).
- A versão 2 do artigo diz isso no resumo, nos métodos, na discussão e na conclusão: doi:10.5281/zenodo.25705655. Teste: `tests/test_manuscrito_stx6.py`.

## Inflação do GWAS da sCJD: "só com dados individuais" era forte demais (2026-12-29)

- **O que estava escrito.** `research/teto_herdabilidade/RELATORIO.md` dizia que a causa da inflação "não é identificável" com o sumário público, e o item 10 do `OPEN_QUESTIONS.md`, que separar as duas explicações exigia dados individuais.
- **O que muda.** O sumário público testa herdabilidade em LD baixo contra inflação plana (`research/inflacao_gwas/`). Duas análises pesam contra a genética comum como causa única; as duas dão "indeterminado" pela regra, e uma parte genética não está excluída. O tamanho dela e a causa técnica continuam exigindo dados individuais.
- **O que não muda.** Nenhum número publicado.
- **Erro próprio, declarado.** O plano novo exigia que todas as sensibilidades repetissem o principal, sem medir antes o poder delas. Uma (MAF ≥ 20%) quase não tem poder. A regra não foi trocada depois do resultado (emenda 2).
- **Corrigido na revisão conjunta (emendas 3 e 4).** A emenda 2 dizia que as duas sensibilidades falharam por falta de poder; a de autovalor ≥ 0,1 falhou por indicar genética além da inflação. Na rota 2, a calibração não usa "os mesmos casos" (há 819 novos), os 44% do lado dos controles têm 23% como referência, e não 0%, e Lee 2018 estava citado ao contrário no plano.
- **Simulação do relatório anterior.** A arquitetura ∝ 1/LD foi simulada com SNPs causais só entre os do HapMap3, e bastava h² observada de 0,37 para imitar o intercepto. Com causais entre 10 milhões de SNPs, precisa de 1,8 (rota 2). Os números daquela simulação continuam certos para o que ela simulou.
- **Arquivos de terceiros.** GCST90435377 e GCST90435378 trazem o beta do alelo menor, e não do `effect_allele`. Nenhum relatório anterior do repositório os usa.
- Testes: `tests/test_inflacao_gwas.py`, `tests/test_inflacao_gwas_rota2.py`.

## Apêndice de Jones 2020: a escala do 0,26 era inferência, e não fato (2026-12-29)

- **O que estava escrito.** `research/teto_herdabilidade/RELATORIO.md` afirmava que o h² publicado de 0,26 "está na escala observada", sem ter lido o apêndice.
- **O que o apêndice diz.** O SumHer recebeu prevalência de 0,0002 e proporção de casos de 0,232, a entrada da conversão à escala de suscetibilidade.
- **O que muda.** A escala passa a ser chamada de inferência. O arquivo público só é compatível com a observada (χ² médio de 1,08, contra 1,20 a 1,22 na outra leitura), mas só os autores podem confirmar.
- **"404 finlandeses".** O plano da rota 2 repetiu o texto dos autores; o painel do SumHer é de 404 europeus **não** finlandeses. O plano está congelado; a correção está na emenda 5.
- **O que não muda.** Nenhum número, nenhum veredito. A leitura completa está em `research/inflacao_gwas/APENDICE_JONES2020.md`. Teste: `tests/test_apendice_jones2020.py`.
## Ressalva de LD alto do artigo do sulfatídeo: três erros corrigidos antes do depósito (2026-12-29)

- **O que estava errado.** O item 7 da seção 5, que entrou na main pelo PR #103, trazia as taxas de falsa colocalização da simulação de métodos de três
  formas erradas: como porcentagem de células, quando a Tabela 1 dá o maior valor *entre* células e dentro de cada uma a taxa é de regiões; sem o prior
  das taxas da célula âncora, que são de p12 = 5×10⁻⁶ nos dois métodos e não do p12 = 10⁻⁵ citado antes delas; e com "brackets the error rate here",
  que afirma um limite, embora o próprio artigo da simulação diga que suas taxas não devem ser levadas para outros dados.
- **Como foi achado.** Pela revisão automática do PR #103, conferida nas fontes (`research/simulacao_metodos/artigo/manuscrito.md`, `RELATORIO.md` e
  `resultados/resumo.json`) antes de qualquer mudança.
- **O que muda.** Com o p12 = 10⁻⁵ do texto principal, a célula âncora dá 52,0% no `coloc.abf` e 47,5% no `coloc.susie`, e não os 39,7% e 37,5% publicados
  no PR #103, que são de p12 = 5×10⁻⁶: a ressalva fica mais forte. O item passa a dizer que a simulação mostra a ambiguidade e não estima nem limita a
  taxa deste locus.
- **O que não muda.** Nenhum resultado do artigo. A versão 3 ainda não tinha sido depositada, então nenhum DOI traz o texto errado.
- Teste: `tests/test_sulfatideo_cerebro.py::test_ressalva_de_ld_alto_do_item_7`, que recalcula o r² do painel e lê as taxas do `resumo.json` em vez de
  comparar frases fixas.

## Artigo do sulfatídeo: a proteína do GAL3ST1 tem GWAS público (2026-12-29)

- **O que estava errado.** A seção 3.7 diz "No *GAL3ST1* protein QTL is available, so that layer is untested". A primeira metade é falsa, e está assim
  nas versões 1 (doi:10.5281/zenodo.25620074) e 2 (doi:10.5281/zenodo.25705923), já publicadas.
- **O que é verdade.** O GWAS da proteína GAL3ST1 no soro é público: Gudjonsson 2022, Nat Commun 13:480 (doi:10.1038/s41467-021-27850-z, PMID 35078996),
  GWAS Catalog GCST90090264, 5.353 islandeses do AGES-Reykjavik, GRCh37, medida por aptâmero (SOMAmer).
- **Como foi achado.** Outra sessão do projeto apontou o dado ao planejar o próximo passo; conferido aqui no arquivo de metadados do próprio catálogo, no
  FTP do EBI, e no texto do artigo em PMC.
- **O que muda.** Só a frase. A camada da proteína continua sem teste neste trabalho, e o depósito de Küçükali 2025 continua sem proteína de GAL3ST1
  (as únicas linhas de pQTL ali são STX6 e PRNP). A versão 3 diz isso e acrescenta que, nessa plataforma, um sinal cis cuja líder troca aminoácido pode ser
  do aptâmero e não do nível da proteína, como os próprios autores observam.
- **O que não muda.** Nenhum resultado, número ou conclusão do artigo.
- Teste: `tests/test_sulfatideo_cerebro.py::test_referencias_em_ordem_e_declaracoes_do_pci`, que agora prende a frase nova e confere, no depósito, que só
  STX6 e PRNP têm pQTL.

# Correções de dezembro de 2026

## Dois números errados no relatório da camada de proteína (29/12/2026)

Os dois saíram na primeira versão de `research/proteina_gal3st1/RELATORIO.md`, commit `9cfaf16`, e
foram achados pela revisão independente descrita em `research/proteina_gal3st1/EMENDAS.md`, item 6.
Nenhum dos dois muda veredito de hipótese.

1. **"Nos nulos, mexer no prior não muda nada (PP.H4 ≤ 0,06 em todos)."** Errado, e contradito pela
   tabela do próprio relatório duas páginas antes: no soro de STX6 o PP.H4 é **0,248** no prior
   padrão (0,141 e 0,032 nos dois mais conservadores) e no plasma afro-americano é 0,097. A frase só
   valeria no prior mais conservador. O relatório agora dá os três valores de cada um. Nenhum deles
   chega perto de 0,8 em prior nenhum, que era o ponto que a frase queria fazer e fazia mal.

2. **"Os seis estudos de fluido não têm associação curada no GWAS Catalog (zero em todos)."** Errado:
   dois têm. O GAL3ST1 em soro (GCST90090264) tem duas associações em trans (rs528298-A em CFH,
   p = 3×10⁻¹⁴; rs704-G em VTN/SARM1, p = 1×10⁻²⁵) e o STX6 em soro (GCST90086509) tem uma
   (rs74480769-G em C7, p = 3×10⁻¹²). Consultei `/gwas/rest/api/v2/studies/<ACC>/associations`, que
   responde zero para todos os estudos, em vez de `/gwas/api/v2/studies/<ACC>/associations`, que é o
   que responde. O erro tirava do relatório um controle que existe e que **favorece** a leitura dele:
   o aptâmero do GAL3ST1 em soro tem pQTL em trans com significância genômica, então mede algo
   herdável. Para os outros quatro arquivos, os três de líquor entre eles, o controle segue
   indisponível. *(A parte que diz "favorece" e a do endpoint estão erradas: ver a seção seguinte.)*

Protegido por `tests/test_proteina_gal3st1.py::test_prior_nos_nulos_no_relatorio` e
`::test_associacoes_curadas_no_relatorio`.

## A mesma camada de proteína, segunda leva: um controle que não vale e quatro frases erradas (29/12/2026)

Achados na minha releitura, antes de pedir a segunda revisão. Estavam no commit `ededdd7`, na branch e
no PR #109, os dois públicos. Nenhum muda veredito de hipótese; o primeiro muda o que se pode dizer do
nulo do GAL3ST1.

1. **"O aptâmero do GAL3ST1 em soro tem pQTL em trans, então mede algo herdável, o que enfraquece a
   leitura de ensaio ruim." Retirado.** As duas associações (rs704 em VTN, rs528298 em CFH) caem em
   pontos pleiotrópicos do SomaScan. No próprio estudo de soro o rs704 se associa a 595 proteínas
   (Gudjonsson 2022, doi 10.1038/s41467-021-27850-z), e Pietzner 2021 (doi 10.1126/science.abj1541)
   lista as duas regiões entre oito com 59 a 1.539 proteínas cada e avisa que trans-pQTL assim podem
   interferir na técnica de medida. Não dizem nada sobre o aptâmero acompanhar o GAL3ST1. As duas
   leituras do nulo seguem abertas, como o artigo já dizia.
2. **"Nenhum dos quatro chega perto de |z| 4" e, no `FINDINGS.md`, "no cis protein signal in any of
   four cohorts (largest |z| 3.56)".** Falso: o arquivo de Shetland chega a 4,23, na tabela do mesmo
   relatório. É numa variante sem efeito de risco e não passa Bonferroni na janela, mas tinha de estar
   dito.
3. **"Nos outros seis fica abaixo de 0,06."** São sete nulos e dois estavam nomeados: cinco.
4. **O endpoint do catálogo.** Escrevi, na seção acima, que `/gwas/rest/api/v2/studies/<ACC>/associations`
   "responde zero para todos os estudos". Ele responde **HTTP 404**, e o meu código leu 404 como zero.
   `scripts/consulta_catalogo.py` agora aborta em qualquer resposta que não seja 200.
5. **"É por isso que a sintaxina-6 não aparece no texto deles."** Eu não tenho como saber o motivo.
   Ficou só o fato: no arquivo de Western 2024, nenhuma das 5.178 variantes a até 1 Mb do TSS chega a
   5×10⁻⁸.

O pareamento com tolerância de 2 pb, também trocado, está em `EMENDAS.md`, item 7. Com ele o PP.H4 do
GAL3ST1 no soro passa de 0,0235 para 0,0234, e o arredondado de 0,024 para **0,023** no relatório, no
artigo, no `FINDINGS.md` e no site. Protegido por
`tests/test_proteina_gal3st1.py::test_associacoes_curadas_no_relatorio`,
`::test_nenhum_nulo_e_descrito_alem_da_tabela`, `::test_regiao_cis_da_fonte` e
`::test_coordenadas_vem_da_cadeia_oficial`.

## Terceira leva: o que a segunda revisão independente derrubou (29/12/2026)

Outra sessão revisou o commit `c63d93f` com a tarefa de refutá-lo. Refez liftover, pareamento e coloc com
código próprio e chegou aos mesmos posteriores. Conferi cada achado dela antes de aceitar. Nenhum veredito
muda. Mudam estas afirmações, todas publicadas na branch e no PR #109:

1. **"Três pré-registros foram escritos e publicados em commits públicos antes de os dados serem lidos"**
   (artigo, §7; versão mais fraca no relatório, no `CHANGELOG.md` e no PR). Falso para a camada de
   proteína: o plano foi commitado localmente às 16:24 UTC e só ficou público às 18:31, no mesmo push dos
   resultados. O download dos arquivos tinha começado dois minutos antes do commit. Para os outros dois
   planos a frase vale: conferi os horários de push no GitHub.
2. **P1 e P2 "confirmados como escritos".** O plano mandava tirar da análise a janela cuja conferência de
   build falhasse, e ela falhou no GAL3ST1 (a primária) e no PRNP. Corrigi a coordenada em vez de excluir, e
   não disse que isso trocava a regra. Agora está em `EMENDAS.md`, item 8, no relatório e no artigo.
3. **"Os quatro GWAS públicos da proteína GAL3ST1 são todos de aptâmero"** (artigo, `FINDINGS.md`, site,
   `OPEN_QUESTIONS.md`, `BUSCA.md`). Não são quatro. São os quatro com sumário completo **no GWAS Catalog**.
   O deCODE (35.559 pessoas) entrega o dele por formulário, e o Fenland (10.708), que o plano dizia não ter
   sumário completo, tem no Synapse. Todos são de aptâmero SomaScan, então a dúvida sobre o aptâmero fica.
   Nenhum dos dois foi analisado.
4. **"3.506 pessoas sem doença priônica"** (site e `OPEN_QUESTIONS.md`). O artigo de origem não diz isso.
   Diz 1.243 controles cognitivamente normais, 1.021 casos de Alzheimer e 1.242 pessoas com outras doenças
   neurodegenerativas: 65% não são controles.
5. **"Mesma escala (normal inversa de postos)"** ao comparar proteína e sulfatídeo (relatório). São todos
   em desvios-padrão, com transformações diferentes: log10 com escore z no líquor, Box-Cox no soro.
6. **P4 incompleto.** O plano prometia o efeito na líder conjunta de cada par e nas duas candidatas do
   GAL3ST1. Faltavam rs2267161 e a líder conjunta do soro de STX6 (rs1044595). Entraram.
7. **O resumo do artigo chamava a camada de proteína de "flat"**, quando a §3.7 diz indeterminado, e não
   dizia que o sinal do STX6 fica abaixo do limiar da própria fonte. O artigo também não listava os oito
   arquivos na §2.1, dava W = 0,2² para todos os traços quantitativos (aqui foi 0,15²) e punha este braço
   na release v0.5.4, que não o tem.
8. **`CHANGELOG.md`:** Western 2024 entrou como referência 17, não 20.

Protegido por `tests/test_proteina_gal3st1.py::test_ordem_do_plano_e_regra_emendada`,
`::test_outros_gwas_da_proteina`, `::test_composicao_da_amostra_de_liquor`, `::test_p4_completo_e_sdy`,
`::test_resumo_do_artigo_e_site_dizem_a_direcao` e `::test_sensibilidade_ao_prior_de_efeito`.
## Oito erros do próprio PR do programa, achados por revisão fria antes do merge (31/12/2026)

Um subagente sem o contexto do trabalho recebeu as seis alegações de manchete do PR, com o plano, os
scripts e os caminhos, e a tarefa de **refutá-las**. Ele recalculou tudo com código próprio
(numpy/scipy/statsmodels, sem usar `poder.py`), reconferiu as citações palavra por palavra e baixou
todas as tabelas suplementares de Hummerich 2024. Confirmou quatro alegações, refutou parcialmente uma
e qualificou outra. O que ele achou está corrigido aqui, no mesmo PR, antes de qualquer merge.

1. **Referente invertido na ponte de escala.** `PROGRAMA.md` dizia *"apagar o gene inteiro no
   camundongo dá razão de chances 3,0"*. Em todo o resto do repositório a razão é WT ÷ KO, isto é, a
   chance de adoecer de **quem tem** o gene. Apagar o gene dá **1 ÷ 3,0 = 0,33**. O erro estava
   exatamente na frase cuja função é comparar magnitudes entre espécies. Corrigido com uma tabela que
   escreve a unidade de cada número antes da comparação (teste
   `test_a_ponte_de_escala_declara_a_unidade_de_cada_numero`).

2. **Intervalo escolhido sem dizer que foi escolhido.** *"O intervalo da estimativa ajustada por dose
   contém 1"* é verdade por Mantel-Haenszel/Robins-Breslow-Greenland (0,996–9,009) e **falso** pela
   logística com a dose como fator (1,003–9,050), que é a rota do próprio artigo. As duas rotas agora
   aparecem na mesma frase.

3. **Confundimento atribuído onde há aritmética.** *"Duas coisas que a tabela publicada mostra sem
   dizer"* sugeria ocultação. O vão entre a razão de chances bruta (2,19) e a estratificada (3,0) é da
   ordem do que a **não-colapsabilidade** da razão de chances produz sozinha: `poder.py` mostra que uma
   razão condicional constante de 3,0 nestas margens produz uma colapsada de 2,13, com zero
   confundimento. Acrescentado ao texto e ao JSON.

4. **Acusação forte demais contra Hill 2025.** Chamar a frase da dose letal de autocontraditória não se
   sustenta: pelo antecedente mais próximo do "respectively" existe uma leitura consistente, que é a
   que o repositório já usava. Ambiguidade declarada, acusação retirada.

5. **Citação errada na tabela de fontes, contradizendo o próprio PR.** `dados/FONTES.tsv` trazia
   *"Mammana A et al., Acta Neuropathol Commun 2025;13:213"* enquanto o `ARTE_PREVIA.md` trazia a
   citação certa. O Crossref do doi `10.1186/s40478-025-02168-9` dá **Bentivenga GM, Mammana A,
   Gogishvili D e col., Acta Neuropathol Commun 2026;14(1):14**, online 2025-12-15. Corrigido, e o
   `FONTES.tsv` entrou no `sha256_entradas.txt`, de onde estava fora.

6. **Linha de cegueira falsa sobre o próprio repositório.** O `ARTE_PREVIA.md` dizia, da Camada A,
   *"nenhum valor de sintaxina-6, em nenhuma comparação"*. O repositório **tem** sintaxina-6 em líquor:
   +0,1214 DP por alelo de risco, PP.H4 0,9795, em `research/proteina_gal3st1/`. São doadores sem
   príon e efeito de genótipo, não de doença — o escopo da alegação estava certo, a sentença não. A
   célula agora diz "cego quanto ao estado de doença" e declara essa exposição prévia, inclusive que a
   direção prevista da Camada A é a mesma daquele +0,121.

7. **Hummerich 2024 tem análise de poder, e o portão não a tinha visto.** A frase imediatamente
   anterior à citação-chave descreve uma grade de poder × tamanho de efeito × MAF a n = 3.773 (S11
   Fig), aplicada ao rs1799990 e a três líderes sugestivos, **nunca a STX6 nem a GAL3ST1**. A
   afirmação de §2.1 continua verdadeira na letra, mas dizer que o limite "não existe em lugar nenhum"
   era forte demais: a máquina existe, apontada para outros loci. Registrado em `ARTE_PREVIA.md` §5.5.

8. **Quatro testes passavam com o número errado.** `ic_publicado_reproduzido` e `ld50.a_conferir` eram
   literais escritos à mão, nunca calculados; `faixa_de_p == (min, max)` reafirmava a definição da
   própria chave; e um teste afirmava que o P = 0,0500 publicado era reproduzido pela rota da **dose
   linear** (0,050037), quando o artigo declara dose **como fator** (0,0493). Além disso o
   qui-quadrado de Mantel-Haenszel e o intervalo de Robins-Breslow-Greenland — o número-manchete do
   braço — não tinham segunda rota. Todos refeitos: o intervalo publicado passou a ser **calculado**
   contra três rotas nos dois limites, o Mantel-Haenszel é conferido contra
   `statsmodels.stats.StratifiedTable`, o intervalo exato condicional contra a hipergeométrica
   não-central do scipy, e cada p tem de estar na linha que nomeia a sua própria rota.

Também ajustado o que o revisor apontou como imprecisão de redação, não como erro: "seis rotas" virou
**oito** (era o número de linhas da tabela desde o começo), a faixa de p passou a declarar-se
**bilateral** com o unilateral em campo separado, o p de Mantel-Haenszel ganhou a mesma precisão das
outras rotas (0,0854, não 0,085) e o limite inferior 0,9998 deixou de ser impresso como `1.0`.

## O programa de pesquisa afirmava novidade onde havia negativo publicado (31/12/2026)

Achados pelo portão de arte prévia do próprio programa
([`research/programa/ARTE_PREVIA.md`](research/programa/ARTE_PREVIA.md)), rodado **antes** do merge do
PR #110 e **antes** de qualquer plano congelado. Nenhum número publicado muda, porque o programa não
afirma resultado sobre a sCJD; o que muda é o que ele diz que é inédito.

1. **"Os nossos loci nunca foram olhados neles"**, sobre os GWAS de duração e idade de início
   (GCST90435377 e GCST90435378). Verdadeiro sobre este repositório, enganoso sobre a literatura:
   Hummerich 2024, o artigo que depositou esses arquivos, escreve nos resultados que *"there was no
   evidence that the sCJD genetic susceptibility genes, STX6 or GAL3ST1 ... modify clinical
   phenotypes"* e, na discussão, que *"no evidence that SNPs at the STX6 or GAL3ST1 loci have any
   effect on clinical phenotypes in lead SNP association, gene-based or pathway analyses"*. O que está
   publicado é um negativo **narrativo**: sem estimativa, sem intervalo, sem efeito mínimo detectável e
   sem teste de equivalência. A Subida 1 passa a ser medir esse limite, não achar o buraco, e a
   predição deixa de ser "nenhum efeito" para ser "efeito contido numa margem declarada antes".

2. **A razão de chances de 2,19 da tabela 1 de Hill 2025 estava sendo lida como se fosse a estimativa
   ajustada do artigo.** É a **bruta**: sai de 27·37 ÷ 24·19 e ignora a dose, enquanto o P = 0,0500 que
   o artigo reporta vem, pelos próprios métodos dele, de uma logística com genótipo e dose. Ajustar por
   dose afasta a estimativa do nulo (3,01 pela logística com dose como fator, 3,0 por Mantel-Haenszel); o
   intervalo da estimativa ajustada **contém 1 por Mantel-Haenszel/Robins-Breslow-Greenland
   (0,996–9,009) e exclui 1 pela logística (1,003–9,050)** — dizer só a primeira metade era escolher o
   estimador que sustenta a tese, e está corrigido (item 6 abaixo). O p do genótipo atravessa 0,05 conforme a rota:
   vai de 0,042 a 0,085 em oito rotas. O intervalo publicado (1,01–4,56) não se reproduz por Wald,
   perfil de verossimilhança nem exato condicional, e o artigo não declara o método dele: fica
   registrado como **não reproduzido**, não como erro.

3. **A pendência da dose letal mediana não era pendência de leitura, e sim ambiguidade do artigo.** A
   frase tem dois antecedentes possíveis para o "respectively": pelo mais próximo
   (*"reduced in Stx6−/− … relative to Stx6+/+"*) 5,82 é do Stx6−/−, que é a leitura coerente com a
   direção da taxa de ataque; pelo mais distante, 5,82 seria do Stx6+/+ e contradiria a própria oração.
   **Pelo uso normal do inglês há uma leitura consistente, então o artigo não é autocontraditório** —
   a primeira redação desta correção dizia que era, e isso também está corrigido (item 6 abaixo). A diferença é 0,79 log10 por Spearman-Kärber e cerca de 0,5 por Reed e Muench; o
   programa só citava a primeira.

4. **Citação errada de autoria.** O artigo do líquor é de Bentivenga GM, Mammana A, Gogishvili D e col.
   (Acta Neuropathol Commun 2026;14:14, online em 15/12/2025), com os três primeiros de contribuição
   igual. O programa o chama de "Mammana 2025", o que é defensável por co-primeira autoria, mas a
   citação convencional é Bentivenga. Declarado no próprio texto.

5. **Os bloqueios da Camada B estavam supostos, não conferidos.** Na API pública do Synapse, o Fenland
   (syn51824537) exige apenas conta e **autoassinatura** dos termos — sem certificação e sem perfil
   validado — e o arquivo da sintaxina-6 do UK Biobank PPP (syn51471422) **não tem restrição de acesso
   nenhuma**, nem ele nem a pasta. O deCODE não pede formulário institucional: é aceite de termos na
   própria página, e o servidor de download está em manutenção anunciada até 2027-01-04.

Protegido por `tests/test_programa.py::test_o_portao_de_arte_previa_existe_e_cita_as_fontes`,
`::test_o_programa_nao_se_diz_mais_inedito_onde_ha_negativo_publicado`,
`::test_a_or_publicada_da_linha_combinada_e_a_bruta`, `::test_intervalos_da_or_bruta_por_tres_rotas`,
`::test_logistica_genotipo_mais_dose_bate_com_statsmodels`, `::test_exato_condicional_e_fisher`,
`::test_a_faixa_de_p_esta_na_tabela_do_programa`, `::test_ic_da_or_estratificada_contem_o_nulo`,
`::test_o_curso_da_doenca_no_camundongo_entra_com_numero` e
`::test_bloqueios_da_camada_b_conferidos_na_fonte`.

## Do quinquagésimo quarto erro em diante: a exposição que o plano negava, e guardas que não mordiam (01/01/2027)

Achados antes do merge do PR #111: o 54 por auditoria do registro da sessão que baixou os anexos; os
erros E1 a E8 (55 a 58 e 74 a 77) pelo CodeRabbit no commit `9bf3199`; os 59 a 73 plantando mutações nos
próprios guardas; os 78 a 80 pelo CodeRabbit em `aba4012`; os 81 a 88, 89 a 93, 94 e 95, e 97 a 105 pelo
revisor de modelos, em `d9415a3`, `07d5995`, `1475487`, `983a0a7` e `c182d0a`; o 96 ao reler as
frases que o conserto do 95 obrigou a aprovar; os 106 a 122 por um revisor sem contexto, em `54d26f8`. **Os 108 a
122 estão abertos.**

### 54. O plano dizia que nenhuma célula de desfecho tinha sido lida. Doze tinham

Em 31/12/2026, às 06:02 UTC, um script de rascunho nunca versionado (`inv_estrutura.py`), cujo
docstring prometia não imprimir célula numérica, imprimiu as seis primeiras linhas do MOESM4. Três são
de dado: **4E-BP1, 5'-NT e AARSD1**, em `CJD vs CTRL`, a comparação primária, com log2FC, beta, P e Q.
A primeira redação do plano foi commitada cerca de onze horas depois, e ela e as onze seguintes
declaravam, no §2, não ter lido "nenhuma célula de log2FC, beta, P ou Q, de nenhuma proteína".

- **Onde a afirmação falsa estava:** `PRE_REGISTRO.md`, `CONGELAMENTO.md`, a descrição do PR #111 e,
  **já na `main`**, `ARTE_PREVIA.md` (§3 e §5.1) e `CHANGELOG.md`. Um teste (`test_programa.py`) exigia
  a frase falsa. A entrada "Seis erros do PR da Camada A", mais abaixo neste arquivo, também a repete;
  fica como foi escrita, com a correção aqui.
- **O que não foi exposto:** a sintaxina-6, a sintaxina-16, NEFL, MAPT e ENO2, e nenhuma das outras
  seis comparações. Nenhum número do plano depende dos 12 valores: `poder.py` só recebe tamanhos de
  grupo. Não dá para provar que não influenciaram os limiares escolhidos por juízo depois deles.
- **O que a auditoria não cobre:** o registro interno de um subagente daquela sessão. A auditoria leu a
  saída com os decimais mascarados, mas os sinais de log2FC e beta das três proteínas ficaram visíveis.
- **O que muda:** o braço deixa de se declarar cego e passa a declarar **exposição parcial**, decisão do
  responsável pelo projeto em 01/01/2027. A correção veio antes de qualquer valor da sintaxina-6 ou dos
  controles ser lido, e **não** antes de qualquer dado de desfecho.
- **A lição:** a ordem dos commits não prova cegueira, porque o que vazou nunca entrou num commit.
- **Junto, na mesma seção do `ARTE_PREVIA.md`:** o anexo 7 tem **80** proteínas, e não 82; o 82 contava o
  título e o cabeçalho da planilha.

Protegido por `tests/test_liquor_stx6.py::test_a_exposicao_parcial_esta_declarada_em_todas_as_copias`.
Décima terceira redação congelada, sha256 `6e0090ea31f3f4ba4e08e071409ae63bdd7bfe41e0034edaa8b69d5f7b11b131`.

### 55. (E1) O guarda do TOST não distinguia a regra certa da errada

`test_nenhuma_copia_ensina_o_tost_sem_valor_absoluto` apagava os parênteses antes de casar o texto, e
`abs(t_obs + t_crit) < limiar` (errada: aprova efeito grande na direção contrária) virava a mesma string
que `abs(t_obs) + t_crit < limiar` (certa). Plantada com `abs(` no `poder.json`, no docstring do
`poder.py` ou no §10 do plano, a regra errada passava verde; com barras (`|t_obs + t_crit|`), era pega. Era a quinta versão do guarda por grafia, e cada uma fechou um furo abrindo
outro.

Agora nenhuma grafia é comparada com grafia. Cada comparação, no código e na prosa, vira árvore (`ast`) e
é avaliada numa grade de `t_obs` que contém a fronteira: o que se confere é a tabela-verdade, e fórmula
ilegível reprova em vez de ser pulada. As duas decisões de `poder.py` são conferidas ainda por
comportamento contra `statsmodels.stats.weightstats.ttost_ind`, em amostras com os mesmos graus de
liberdade, e na igualdade exata, que separa `<` de `<=`. Nove regras erradas ficam plantadas como teste
permanente, em três grafias cada, e três grafias equivalentes têm de passar.

### 56. (E2) As duas pontas do IC90 estavam trocadas na tabela que diz de onde cada número vem

`PROSA_LIGADA` declarava `1,49` como `(-10 - t_crit) * fator(0)`, que vale −2,08, e `2,08` como
`(-10 + t_crit) * fator(0)`, que vale −1,49. O plano estava certo; a tabela de origens, não, e nada a
conferia porque a origem era uma frase. Agora todo número calculável da prosa traz a **expressão**, e é
ela que o teste avalia (15 números; antes, 4). Um segundo teste recalcula ponta a ponta, e na ordem,
cada IC90 escrito entre colchetes no plano e no `poder.py`.

### 57. (E6) Uma origem grosseira validava um número mais preciso

`numeros_sem_origem.py` aceitava qualquer valor a menos de `5e-4` do escrito: `0,4454 DP` passava com a
origem `0,445`. Agora a comparação é entre **grafias**, na precisão em que o número foi escrito, e os
valores conhecidos não são mais arredondados antes. Com a régua certa, o plano continua sem órfão.

### 58. (E7) A citação do braço de proteína aceitava o intervalo invertido

O guarda do erro 53 só perguntava se as quatro strings existiam no artefato e no plano, e
`IC +0,1668 a +0,0759` contém as mesmas quatro. Agora beta, limites e PP.H4 vêm dos campos nomeados de
`resumo.json` (`liquor_STX6`), a frase inteira é casada na ordem, e o intervalo invertido, o ponto
trocado por um limite, o campo trocado e o sinal trocado ficam plantados como mutações permanentes.

### 59 a 73. Guardas que passavam com um erro plausível dentro

`research/liquor_stx6/scripts/mutacoes.py` planta, numa cópia do repositório, um ou mais erros plausíveis
por guarda e roda só o guarda que devia pegá-los. Na primeira rodada, 15 das 67 mutações passaram verdes,
em 12 guardas (erros 59 a 70); uma segunda leva de 13, plantada depois dos consertos, achou
mais nove furos (71 a 73). Nenhum corresponde a um erro que estivesse publicado: são furos de proteção. A tabela
completa está em [`research/liquor_stx6/MUTACOES.md`](research/liquor_stx6/MUTACOES.md), com o que a suíte
de antes desta sessão deixava passar.

- **59. Lista no artefato** (`test_as_duas_copias_concordam_sobre_o_artefato`). O §2 podia dizer que a
  lista dos 797 **está** no artefato, porque bastava uma frase certa em outro lugar.
- **60. Número da redação** (`test_o_plano_nao_declara_o_proprio_numero_de_redacao`). "A 13ª redação",
  em algarismo, escapava: só o ordinal por extenso era proibido. Agora o número sai da contagem de linhas
  do `CONGELAMENTO.md`, e o ordinal por extenso tem de concordar com ela.
- **61. Tabela do MDE** (`test_o_mde_bate_com_a_t_nao_central_do_scipy`). As colunas uni e bilateral do
  Bonferroni podiam trocar de lugar numa linha. Agora a linha inteira é casada.
- **62. Poder pela t** (`test_o_poder_bate_por_simulacao_e_o_texto_cita_o_numero_impresso`). Trocar a t
  não central pela normal cabia na tolerância da simulação. Agora o `nct` do scipy confere na precisão
  publicada.
- **63. Poder sob `R2g`** (`test_a_inflacao_desconhecida_esta_declarada_no_plano`). Só o 71,9% era
  conferido; 44,2% e 63,9% podiam trocar de linha, e a frase do `poder.json` tinha cinco números escritos
  à mão. Agora a linha é casada e a frase é montada pelo código.
- **64. Invariância do TOST** (`test_o_veredito_de_equivalencia_e_invariante_ao_fator_desconhecido`). O
  teste multiplicava e dividia pelo mesmo fator dentro dele mesmo, então passava com qualquer margem.
  Agora compara o IC90 e a margem do script, em DP, com o veredito invariante, para seis valores de `R2g`.
- **65. Estado positivo no código** (`test_o_veredito_positivo_exige_as_tres_condicoes_do_plano`). O corte
  de percentil 90 podia cair para 80, e o controle positivo **não conferido** podia valer como aprovado.
- **66. Estado positivo no plano** (`test_o_veredito_tem_tres_estados_e_uma_regra_de_parada`). O §10 podia
  trazer percentil 80 sem reprovar: só os nomes dos estados eram conferidos, não as condições.
- **67. Linguagem causal** (`test_um_desfecho_primario_com_direcao_e_alfa_declarados`). "Demonstra
  causalidade" passava: a lista tinha três verbos. Tem onze agora, e continua sendo uma lista; frase causal
  escrita de outro jeito depende de leitura humana.
- **68. Controles positivos** (`test_os_controles_estao_declarados_antes`). O UniProt de NEFL e MAPT podia
  trocar entre si, e o critério podia virar "duas das três".
- **69. Causa da falha do controle** (`test_nenhuma_copia_atribui_causa_a_falha_do_controle_positivo`). A
  atribuição voltava com outras palavras ("porque a extração está errada").
- **70. Selo dos ensaios** (`test_uma_troca_de_ensaio_muda_o_selo`). Um selo de conjunto, cego a ensaio
  duplicado, passava. O docstring também dava o motivo errado para usar lista.
- **71. Cláusulas de decisão** (sete furos). A comparação primária, o papel do log2FC, a cota de `|d|`, a
  margem, o que um "passa" autoriza e a ordem de leitura podiam dizer o contrário com as mesmas palavras, e a
  faixa de `t_obs` do §5 podia vir invertida. As frases que decidem algo na execução são agora exigidas
  inteiras (`test_as_clausulas_de_decisao_do_plano_estao_inteiras`), e a faixa é recalculada.
- **72. Declaração de exposição** (o guarda do próprio erro 54). Uma cópia podia deixar de declarar as 12
  células com palavras que a lista de negações não previa. Agora cada cópia tem de afirmar.
- **73. Fontes** (`test_as_fontes_tem_sha256_e_nada_grande_versionado`). Chave, arquivo, URL e sha256 de
  cada anexo não eram ligados entre si: o de um podia estar na linha de outro.

### 74. (E3) A `ESCADA.md` apagava a superdeclaração do plano que resumia

Dizia que a cegueira estava "intacta" e que "nenhum `.xlsx` de desfecho" tinha sido aberto. O próprio plano
já declarava a leitura das 80 proteínas do MOESM7, e o erro 54 mostrou que o MOESM4, a tabela de desfecho,
também foi aberto. O §2 repete agora o limite exato, e o guarda do erro 54 passa a cobrir o arquivo.

### 75. (E4) "Não é unidade válida" era falso

A `ESCADA.md` dizia que o desvio-padrão "não é unidade válida de uma grandeza cuja média menos um desvio
encosta no zero". Uma exponencial tem exatamente essa propriedade e um desvio-padrão perfeitamente válido. A
conclusão (não ancorar a escala num DP só) fica, com o argumento que a sustenta: o DP varia entre coortes.

### 76. (E5) Uma tabela de medidas sem código versionado

O §4 da `ESCADA.md` trazia desvios-padrão, IQR, medianas e razões por coorte medidos por scripts que ficaram
no rascunho de uma sessão, além de uma nota de mérito sem origem para cada achado. A regra do `CLAUDE.md`
("cada número em texto tem de ser recalculado por código e protegido por teste") vale também em
`research/programa/`. Os números saíram; fica a conclusão qualitativa, marcada "a recalcular no início do
PR E". Saíram também, pelo mesmo motivo, a contagem de publicações do atlas e o tamanho de um arquivo.

### 77. (E8) Um caminho que só existia num contêiner

O "como retomar" da `ESCADA.md` mandava entrar em `/home/user/dcj-study`. Agora manda entrar no próprio
checkout.

### 78. O guarda novo do TOST (erro 55) não lia o que liga as duas caudas

Conferia que as duas caudas estavam escritas, mas não se por "e" ou por "ou":
`(t_obs + t_crit < limiar) or (t_obs - t_crit > -limiar)` passava, e aceita `t_obs = −10` como equivalência.
O guarda anterior pegava essa grafia, então foi um furo que eu abri ao fechar outro. Achado pelo CodeRabbit.
Agora equivalência exige conjunção e exclusão exige disjunção.

### 79. O resumo do congelamento ainda declarava de menos

O `CONGELAMENTO.md` dizia que, fora as 12 células, "o resto do que foi lido é estrutura", omitindo a lista de
candidatas do MOESM7, que o próprio plano chama de informação derivada dos resultados. E dizia que a ordem
dos commits "prova que o plano é anterior à análise": ela prova só a ordem do que foi versionado. Achado
pelo CodeRabbit.

### 80. A coluna "antes" da tabela de mutações errava de dois jeitos

Casava os resultados pela posição: reordenar a lista trocaria os rótulos sem nada falhar. E marcava como
"não se aplica" três linhas que dava para medir, com uma legenda que não explicava por quê. Agora cada
resultado leva a identidade da mutação, e as três são medidas. Achado pelo CodeRabbit.

### 81. Duas cópias públicas do mesmo desenho com números diferentes

O `PROGRAMA.md` ainda publicava os efeitos mínimos e o poder pela aproximação **normal** (0,44 e 0,86 DP no
primário; 1,06 nos subtipos; poder 0,52 para 0,3 DP), que o erro dos quantis já tinha derrubado no plano
(0,445, 0,885 e 1,113; 51%). `tests/test_programa.py` exigia os valores velhos, então as duas suítes ficavam
verdes juntas. Agora o programa **lê** o artefato do plano, e o teste confere pela t não central. Achado de
severidade alta do revisor de modelos, apontado pelos dois.

### 82. "797 proteínas" fora do plano

O plano já distinguia 797 **ensaios** de 796 **proteínas** (a NPPB tem dois). O `PROGRAMA.md`, a
`ARTE_PREVIA.md`, o artefato do programa e o `CHANGELOG.md` continuavam chamando ensaio de proteína. Achado
do revisor de modelos.

### 83. O guarda contra transcrever desfecho liberava "P = 0,05"

O teste que impede o §2 de repetir um valor visto por acidente apagava `0,05` antes de procurar, e só
procurava decimais de duas casas. "Uma célula tinha P = 0,05" ou "beta 1,2" passava. Agora só um conjunto
literal de números pode aparecer ali, e a direção escrita em palavra também reprova. Achado do revisor de
modelos.

### 84. Anexo ausente virava confirmação

Se o `FONTES.tsv` perdesse o painel e o diferencial, `estrutura.py` comparava `None` com `None` e gravava que
os dois conjuntos coincidem. Agora a falta de um anexo interrompe. O artefato publicado não muda: os três
anexos estavam lá e o teste confere as contagens. Achado do revisor de modelos.

### 85. Uma entrada deste arquivo confundia dois limiares

A entrada "Não procede: a regra de exclusão em DP" dava 2,4968 (o do TOST invariante) como limiar da
exclusão em DP, que é 2,4976. A correção está anotada lá, sem apagar o texto. Achado do revisor de modelos.

### 86. "Quatro rotas" e cinco na lista

O Passo 2 da `ESCADA.md` anunciava quatro rotas e enumerava cinco (bruta, logística, Mantel-Haenszel, exato
condicional e Firth). Achado do revisor de modelos.

### 87. "Nenhum valor dela foi lido", sem dizer de quem

No `PROGRAMA.md` a frase se referia à sintaxina-6, mas lia-se como "da tabela", que é falso desde o erro 54; e
um teste a exigia, com o comentário "Camada A continua cega". A frase agora nomeia a proteína. Achado do
revisor de modelos.

### 88. A coluna "antes" não conferia se a suíte antiga passava sem erro

`mutacoes.py --antes` atribuía cada reprovação ao erro plantado sem confirmar que a suíte de `d3bccf7` passava
sem ele. Ela passa (eu tinha conferido à mão, fora do script); agora o script confere e se recusa a seguir
se não passar. Apontado no resumo do revisor de modelos.

### 89. O varredor do TOST pulava a regra escrita pela metade

O guarda que lê as fórmulas do plano só olhava comparações com `t_obs` **e** `t_crit`. `|t_obs| < 2,4968`, que
declararia equivalência para `t_obs = 2`, passava desde que a regra certa estivesse em outro lugar; também
`||t_obs + t_crit|| < 2,4968` e `|t| + t_crit < 2,4968`. As cópias estavam certas; o furo era no guarda. Agora
toda comparação com um dos dois nomes é lida, ou reprova. Achado do revisor de modelos em `07d5995`, um
de severidade alta e um baixa.

### 90. Duas garantias do INV com exceção não dita

(a) O sha256 de cada anexo era conferido por `assert`, que `python -O` apaga: um anexo trocado geraria um
artefato com cara de certo. (b) A primeira coluna da planilha era projetada como identificador sem passar
pela lista de colunas permitidas. Nos três anexos ela é de identificação, e o INV publicado foi rodado sem
`-O`, então o artefato não muda; mas a garantia estava escrita sem a exceção. Agora as duas situações
interrompem. Achados do revisor de modelos em `07d5995`.

### 91. Duas cópias da exposição omitiam a lista do MOESM7

O plano, o `CONGELAMENTO.md` e a `ESCADA.md` declaram que a identificação das 80 proteínas candidatas do
MOESM7 foi lida de propósito, e que a ausência da sintaxina-6 ali é informação derivada dos resultados. A
`ARTE_PREVIA.md` citava a lista só como estrutura, e o `PROGRAMA.md` não a citava: a mesma omissão do erro
79, em outras duas cópias. O teste agora exige a declaração nas cinco. Junto, a `ARTE_PREVIA.md` ainda trazia
"nenhum valor dela foi lido", a frase do erro 87, a respeito da sintaxina-16; agora a nomeia. Achado do
revisor de modelos em `07d5995`; o `PROGRAMA.md` apareceu ao estender o guarda. A primeira versão do guarda
passava com a declaração apagada, e a tabela de mutações a pegou antes do push.

### 92. A tabela de mutações escondia o erro plantado

Na linha do sha256 o erro é um espaço duplicado, que o gerador apagava: "trecho certo" e "erro plantado" saíam
iguais. Agora o espaço repetido aparece como "␣", o corte das linhas longas é feito em volta da diferença, e o
gerador se recusa a escrever duas células iguais. Achado do revisor de modelos em `07d5995`.

### 93. Dois registros desta revisão estavam imprecisos

A introdução deste bloco dava como achados pelo próprio autor os erros 78 a 88, que são dos revisores; e a linha
do erro 87 no `REVISAO.md` não dizia que a frase era a do `PROGRAMA.md`. Os dois foram corrigidos no lugar, e
esta entrada guarda o que diziam. Achados do revisor de modelos em `07d5995`.

### 94. O varredor do TOST ainda pulava fórmula com operador desconhecido

O conserto do erro 89 não fechou a classe: `(t_obs + t_crit) × fator(0) < 0,445` e `max(t_obs, 0) < 2,4968`
quebravam a leitura antes do sinal e passavam. Em vez de ensinar mais dois símbolos ao varredor, a conta agora é
fechada pelo outro lado: todo sinal de comparação perto de `t_obs` ou `t_crit` tem de ter sido lido, ou o
guarda reprova. Limite que continua: regra escrita só em palavras não é fórmula, e contra ela o que protege o
plano é o sha256. Achado dos dois modelos em `1475487`, severidade alta.

### 95. O guarda da exposição era uma lista de grafias proibidas

"O braço continua cego", "a cegueira permanece intacta", "nenhuma célula de desfecho foi vista" e "o log2FC cai"
passavam: a cada revisão faltava uma grafia (erros 54, 72, 83, 87 e 91). O guarda foi invertido. Toda frase das
cinco cópias que fale de cegueira, ou de ver, ler ou abrir algo, e o parágrafo do acidente inteiro, têm de estar,
palavra por palavra, em `research/liquor_stx6/dados/frases_de_exposicao.json`; frase nova ou sumida reprova até
alguém reler e aprovar. Achado dos dois modelos em `1475487`. A tabela de mutações pegou um furo na primeira
versão do conserto, antes do push: "Não foram abertos;", de sujeito oculto.

### 96. Três frases antigas ainda diziam que os anexos não tinham sido abertos

Achadas ao reler, para aprovar, cada frase da lista do erro 95. A `ARTE_PREVIA.md` dizia "**Não lido:** os anexos
`.xlsx` de Mammana 2025" e, no cabeçalho, "rodado antes de qualquer dado de análise ser lido"; o `CHANGELOG.md`,
que "nenhum anexo `.xlsx` foi aberto". Foram escritas às 05:58 UTC de 31/12/2026 (`b4d7fca`) e valiam; às 06:02 os
anexos foram abertos, e ninguém voltou a elas. Pior: a segunda passada (§5), commitada às 06:23 (`ec80384`),
entrou sob o mesmo cabeçalho. As três foram corrigidas com a data, e estavam na `main` desde o PR #110.

### 97. "Nenhuma cópia atribui causa" só olhava o plano

O teste com esse nome lia apenas o `PRE_REGISTRO.md`. Agora lê as cinco cópias; nenhuma trazia a atribuição.
Achado do revisor de modelos em `983a0a7`.

### 98. A lista aprovada do erro 95 ainda dependia de um vocabulário

"Nenhuma célula de desfecho foi extraída" passava, porque "extraída" não estava entre os verbos que levavam uma
frase à lista. Acrescentar o verbo só adiaria o próximo. A garantia agora é a mesma do plano: um sha256 por
cópia, em `dados/frases_de_exposicao.json`. Qualquer mudança em uma das cinco reprova até alguém reler contra o
§2 e rodar `scripts/exposicao.py --aprova`. O preço é esse passo a mais a cada edição; e o selo prova que o
texto é o aprovado, não que quem aprovou leu com atenção. Achado do revisor de modelos em `983a0a7`.

### 99. A coluna "antes" aceitava qualquer pasta

`mutacoes.py --antes DIR` media a pasta que recebesse, e a tabela dizia `d3bccf7` do mesmo jeito. As medições
publicadas vieram mesmo desse commit, com uma linha de cache acrescentada para ir mais rápido, que não estava
dita. Agora o script extrai o commit do git sozinho e declara essa linha. Achado do revisor de modelos em
`983a0a7`.

### 100. O varredor do TOST jogava fora parte da fórmula

`|t_obs| + t_crit < limiar_tost(0,05, 2, 164)`, que é o limiar **bilateral**, era lida como a regra congelada,
porque os argumentos eram apagados. Testando variantes, a falha era maior: `… < limiar / 2`, `… < 2,4968 ÷ 2` e
`√|t_obs| + …` também passavam, porque o que sobrava da fórmula era descartado. De 11 formas erradas, 8
passavam. Agora só duas chamadas com argumento são aceitas, e qualquer sobra que não seja pontuação reprova.
Nenhuma cópia trazia regra errada. Achado do revisor de modelos em `c182d0a`.

### 101. A atribuição causal era procurada por seis conectivos

"A falha deve-se à extração" e "a extração errada explica a parada" passavam. Agora o guarda fecha pelo objeto:
nas cinco cópias, só as três frases aprovadas do plano podem falar da extração ou do sinal do beta. Achado do
revisor de modelos em `c182d0a`.

### 102. O selo da exposição não alcançava o `CHANGELOG.md`

O erro 96 achou ali uma das frases falsas, e o selo do erro 98 cobria só as cinco cópias. Agora cobre também as
entradas do `CHANGELOG.md` que falam deste dado. Não cobre o arquivo inteiro, que muda em todo PR: uma entrada
que não cite a camada, o artigo, os anexos nem o desfecho fica de fora. Achado do revisor de modelos em `c182d0a`.

### 103. "Impossível publicar um número solto" era promessa demais

O guarda da prosa só via decimal com vírgula: "o efeito foi 2" e "p = 0.04" entravam sem origem, e um decimal já
declarado podia ser repetido com outro papel. Agora todo número da prosa está num inventário com a contagem
(`dados/numeros_da_prosa.json`), e o comentário diz o que isso vale: pega número novo ou repetido, não diz se
está certo. Achado do revisor de modelos em `c182d0a`.

### 104. Um comando com caminho que não existe

A `ESCADA.md` mandava rodar `liquor_stx6/scripts/exposicao.py --aprova`, que falha a partir da raiz. Corrigido, e
um teste confere que todo comando escrito nas cópias aponta para um arquivo que existe. Achado do revisor de
modelos em `c182d0a`.

### 105. O registro da revisão omitia a primeira rodada

O `REVISAO.md` listava o CodeRabbit só em `aba4012`, e deixava fora a rodada em `9bf3199`, que achou os oito erros
E1 a E8. Entrou na tabela. Achado do revisor de modelos em `c182d0a`.

### 106. A parada do controle positivo não parava com um booleano do numpy

`veredito()` testava `controle_positivo is False`. Com `np.False_`, que é o que `(beta > 0).all()` devolve, a
função ignorava a reprovação e lia o desfecho: `t_obs = −2` saía "efeito na direcao contraria". Sem controle
nenhum ela também lia, contra o §8. Agora `np.False_` para o braço e qualquer coisa que não seja verdadeiro ou
falso levanta. O plano não mudou; o código é que não o cumpria. Achado do revisor sem contexto em `54d26f8`.

### 107. Cinco contas erradas passavam pelos testes do veredito

Os testes usavam `t_obs` longe dos cortes. Trocar o `t` unilateral pelo bilateral nos estados positivo e contrário,
usar IC95 ou IC80 na margem fixa, ou elevar a inflação ao quadrado em `d_de_p` não reprovava nada que testasse a
conta. As contas publicadas estavam certas. Agora cada decisão é testada a 0,001 do corte, calculado pelo scipy, e
`d_de_p` por igualdade. Achado do revisor sem contexto em `54d26f8`.

### 108. "Equivalência excluída, com certeza" promete demais

A desigualdade do §5 prova que o TOST contra 0,445 DP não passa para nenhum `R2g`. Não prova que o efeito seja
grande: com efeito verdadeiro zero ela dispara em 40,0% das vezes. A revisão anterior já tinha apontado a palavra,
e eu a mantive porque o §5 a define; estava errado. O certo é "não demonstrável".
**Aberto:** o conserto muda o plano, e fica para a 14ª redação.

### 109. O §2 não diz que as 12 células informam o painel inteiro

Com a correção de Benjamini-Hochberg, um par (P, Q) limita a fração das 797 com q < 0,05. Em 2.000 simulações
com dados sintéticos, o limite valeu em todas. Três pares foram vistos antes de a regra dos 30% ser escolhida, e o
§2 não diz isso. Nenhuma conta foi feita com os pares vistos.
**Aberto:** o conserto muda o plano, e fica para a 14ª redação.

### 110. A regra dos 30% não tem estado no veredito

O §8 manda ler só o percentil se mais de 30% do painel tiver q < 0,05. O §10 e o código ignoram isso: `t_obs = 0,5`
com percentil 92 sai "limite estreito" nos dois casos.
**Aberto:** o conserto muda o plano, e fica para a 14ª redação.

### 111. O percentil só filtra a direção prevista

`t_obs = 5` com percentil 89 sai "indeterminado", e a diferença demonstrada some. `t_obs = −2` com percentil 60 sai
"efeito na direção contrária", mesmo que o painel todo tenha caído.
**Aberto:** o conserto muda o plano, e fica para a 14ª redação.

### 112. O controle da sintaxina-16 não define "subir"

Com o mesmo efeito verdadeiro de 0,3 DP nas duas e independência, "a 6 sobe e a 16 não" ocorre em 25% das vezes.
Chamar isso de especificidade é comparar significâncias, não efeitos.
**Aberto:** o conserto muda o plano, e fica para a 14ª redação.

### 113. O controle positivo tem ordem, parada e percentil ambíguos

O §11 manda ler os controles antes da distribuição, mas o critério é o decil dos 797. Os §8 e §10 dizem que o braço
para e também que se investiga, sem dizer se ele volta. E no posto 80 o percentil é 90,09 ou 89,96, conforme a
definição, que não está escrita.
**Aberto:** o conserto muda o plano, e fica para a 14ª redação.

### 114. A frase obrigatória do §6 pode sair falsa

"Um nulo aqui não exclui 0,2 ou 0,3 DP", qualquer que seja o resultado. Com `t_obs = −1` o IC90 vai até 0,117 DP e
exclui os dois na direção prevista.
**Aberto:** o conserto muda o plano, e fica para a 14ª redação.

### 115. O intervalo do desfecho primário não tem regra

O §1 promete "de quanto, com intervalo", e nenhuma seção fixa nível, unidade ou fórmula. Em NPX ele é executável:
o erro-padrão é `|beta| / t_obs`.
**Aberto:** o conserto muda o plano, e fica para a 14ª redação.

### 116. O §5 diz que falta o erro-padrão, e o que falta é outra coisa

O erro-padrão em NPX sai de beta e P. O que não é publicado é o desvio-padrão residual, ou o `R2g`.
**Aberto:** o conserto muda o plano, e fica para a 14ª redação.

### 117. O §2 se contradiz sobre o que pode vir da exposição

Diz que nenhum número do plano vem das 12 células e, logo depois, que não dá para provar isso para 90% e 30%. Também
não diz se a sintaxina-16 e os controles positivos estavam entre as 80 proteínas lidas do MOESM7.
**Aberto:** o conserto muda o plano, e fica para a 14ª redação.

### 118. Premissas do P publicado que o plano não declara

Que o P é bilateral e do modelo ajustado, que cada comparação tem modelo próprio (164 graus de liberdade) e que as
variâncias são iguais.
**Aberto:** o conserto muda o plano, e fica para a 14ª redação.

### 119. "Indeterminado é o desfecho mais provável" não tem conta

Com efeito verdadeiro zero e controle aprovado, "limite estreito" ocorre em 59,9% das vezes.
**Aberto:** o conserto muda o plano, e fica para a 14ª redação.

### 120. Os casos são 42 por subtipo por desenho

O contraste primário é a média de uma mistura montada pelo estudo, não a da população com sCJD, e isso não está dito.
**Aberto:** o conserto muda o plano, e fica para a 14ª redação.

### 121. Secundários sem regra

Falta dizer o que fazer se o log2FC bruto discordar do beta, e qual o papel e a correção das outras 6 comparações.
**Aberto:** o conserto muda o plano, e fica para a 14ª redação.

### 122. O começo da faixa do §5 está arredondado para o lado errado

Em 0,843 a desigualdade ainda não vale: o corte é 0,84336. O certo é 0,844.
**Aberto:** o conserto muda o plano, e fica para a 14ª redação.

## Quinquagésimo primeiro ao quinquagésimo terceiro erro: a varredura da prosa (01/01/2027)

O revisor de três modelos não revisou as redações 10 e 11 — cota do Go em 82%, declarado no próprio
comentário dele. Em vez de esperar, fiz a varredura que o erro 50 mostrou faltar: **todo número
decimal da prosa do plano conferido contra o código e o artefato**. São 55; onze não tinham origem,
dois por falso-positivo da varredura (sinal tipográfico e produto em vez de soma), e três eram reais.

### 51. "Mais de 0,02 DP" era falso

O §6 dizia que a aproximação normal "subestima o MDE em mais de 0,02 DP" na cauda de Bonferroni. A
diferença real é **0,0191 DP** (0,833 pela normal contra 0,852 pelo t), que é **menos** de 0,02.
Sobreafirmação por arredondamento para cima, do tipo que ninguém confere porque parece aproximação
inocente. Agora o plano traz os três números e o teste recalcula a diferença.

### 52. O `−8,35` do §10 vinha de cabeça

Confere (`−10 + 1,6542 = −8,3458`), mas nenhum teste olhava para ele. Travado.

### 53. A citação cruzada estava travada no braço de origem, não aqui

O plano cita quatro números do braço de proteína — `+0,1214 DP` por alelo, IC `+0,0759` a `+0,1668`,
PP.H4 `0,9795`. Eles estão protegidos por `tests/test_proteina_gal3st1.py`, **lá**. Aqui eram prosa:
se aquele braço recalculasse, este texto ficaria desatualizado em silêncio. É o erro 50 atravessando
diretórios. Agora um teste lê `proteina_gal3st1/resultados/resumo.json` e exige que os quatro ainda
existam lá **e** apareçam aqui.

### O que a varredura ensina

Os guardas que eu vinha escrevendo protegiam os números que eu *sabia* que existiam. A varredura
pergunta o contrário: quais números estão publicados sem que nada olhe para eles. Era a pergunta certa
— achou um erro de conteúdo em dez minutos, depois de onze rodadas de revisão não o acharem. Ela fica
como rotina deste braço, e o mesmo vale para qualquer relatório futuro: **a lista de números sem
origem é um artefato, não um passo manual.**

> **Cumprido no mesmo PR.** A varredura virou
> `research/liquor_stx6/scripts/numeros_sem_origem.py`, com saída em
> `resultados/numeros_sem_origem.json` — 58 decimais, 9 isenções **declaradas com o motivo de cada
> uma** (níveis de significância, medianas publicadas por Mammana 2025, versão de software), zero sem
> origem. O teste exige zero órfãos e, mais importante, **exige que a varredura morda**: planta um
> número positivo, um negativo e um percentual e reprova se ela não os achar. Uma varredura que
> devolve zero por estar quebrada é pior que nenhuma. A primeira versão dela, aliás, pulava números
> com sinal negativo pelo lookbehind — o mesmo buraco do erro 41, agora na ferramenta que existe para
> achar buracos.

Décima segunda redação congelada, sha256 `e5e5992bcdbb74a6df6bce6475fa4214b294f681f01a65d008d71e82ebc6df06`.

## Quinquagésimo erro: o exemplo contradizia os próprios números (01/01/2027)

O erro 43 reescreveu a glosa da regra de exclusão e acrescentou um exemplo: "com `t_obs = 2` o IC90 é
[0,062; 0,651] DP … e mesmo assim o intervalo cobre o zero". **0,062 é maior que zero.** O IC90 não
cobre o zero, e os números que eu mesmo imprimi mostravam isso. A frase contradizia a própria tabela —
dentro do parágrafo escrito para corrigir uma frase que contradizia a própria tabela. Repeti a mesma
afirmação falsa no `CONGELAMENTO.md` e na resposta pública ao revisor.

A tese continua certa e continua importante: excluir equivalência não é demonstrar efeito. Errei o
`t_obs`. A faixa onde as duas coisas convivem é estreita e agora está calculada:

- exclui equivalência: `t_obs ≥ 0,8434` (é onde `(t_obs + t_crit)·fator(0)` alcança 0,445)
- cobre o zero: `t_obs < 1,6542` (é `t_crit`)

`t_obs = 1,5` está na faixa: IC90 [−0,027; 0,562] DP, exclui equivalência **e** cobre o zero.
`t_obs = 2` saiu dela. Corrigido nas duas cópias, com a faixa declarada.

**A causa, que é a que importa.** O exemplo estava em prosa e não era calculado por código — a única
regra do repositório que vale para todo número publicado (`docs/en/developers.md`). Eu conferi a
*regra* por código e escrevi o *exemplo* de cabeça. Agora o par `t_obs → IC90` é recalculado a partir
de `poder.py` e casado no texto por teste, que reprova se qualquer uma das pontas mudar, e que checa
antes que o exemplo ainda ilustre o caso (`sup ≥ 0,445 > inf` e `inf < 0`).

Este é o segundo erro da série achado **dentro da correção de outro erro** (o primeiro foi o 26). A
lição é a mesma das onze rodadas e mais apertada: a prosa que explica um número é um número.

Décima primeira redação congelada, sha256 `5bd61b8d3bc401133d3a64683e6db22166cd5c3ecc03defb6bda8ece7c700b66`.

## Quadragésimo terceiro ao quadragésimo nono erro: a desigualdade prova a ponta (01/01/2027)

Sete achados do CodeRabbit sobre a 9ª redação. Um é de conteúdo, três são guardas que eu tinha
fechado **pela metade** na rodada anterior, e um é sobreafirmação minha numa entrada antiga.

### 43. A glosa da regra de exclusão era falsa

O §5 escrevia `(t_obs + t_crit)·fator(0) ≥ +0,445` com a glosa "(o IC90 inteiro acima da margem)".
A desigualdade é **certa** e a glosa é **falsa**: ela prova que *uma ponta* do IC90 cruza a margem,
e isso basta, porque o TOST exige o intervalo inteiro dentro de (−0,445, +0,445). Conferido: com
`t_obs = 2` o IC90 é [0,062; 0,651] DP — a ponta superior passa de 0,445, logo equivalência está
excluída, **e mesmo assim o intervalo cobre o zero**. Excluir equivalência não é demonstrar efeito, e
a glosa dizia o contrário da tabela que ela própria explicava. Reescrita com a distinção explícita.

### 44 a 46. Três guardas fechados pela metade na rodada anterior

- **O varredor e os parênteses comuns.** Fechei a grafia de pipes escapados e deixei
  `(t_obs + t_crit) < limiar_tost` passar, porque o `)` separa o `t_crit` do `<`. Agora os parênteses
  de agrupamento somem antes de casar (`abs(` é preservado), e as seis grafias foram reconferidas.
- **"não TEM apenas X".** O erro 42 tratou "apenas/só/somente" como afirmativos, mas o lookahead
  olhava só a palavra logo depois do "não": com verbo no meio, "não tem apenas valor diagnóstico"
  voltava a ser engolida. A proibição agora vale em toda a janela, e o autoteste injeta as seis
  construções.
- **O MDE e a sua linha de `R2g`.** O erro 40 passou a exigir o MDE no texto, mas por presença: trocar
  0,469 e 0,497 entre as linhas de `R2g = 0,10` e `0,20` deixava as duas presentes e a suíte verde.
  Agora casa a **linha inteira**, `R2g`, inflação e MDE juntos.

É a quarta rodada seguida em que um guarda meu fecha uma grafia e deixa a vizinha aberta. A regra do
erro 34 — injetar noutra forma do mesmo erro — só serve se a outra forma for procurada de verdade, e
eu vinha injetando a forma que já sabia pega.

### 47. A soma verbal conferia as parcelas e não o resultado

A âncora parava no `=`, então trocar "= 797 linhas" por "= 999 linhas" passava, porque a segunda soma
continua certa. Agora a asserção inclui o resultado.

### 48. Pipes nus dentro de tabela markdown

A explicação da 8ª redação no `CONGELAMENTO.md` traz `|d|` sem escapar, dentro de célula de tabela:
o renderizador conta 5 colunas onde há 3 e **corta o resto da explicação**, justamente as correções da
exclusão e da parada. Escapado. O mesmo pipe que derrubou o varredor no erro 41, agora no renderizador.

### 49. Sobreafirmação na entrada 22, corrigida por dentro

A entrada 22 dizia que `veredito` "devolve 'indeterminado' enquanto não forem fornecidos" percentil e
controle positivo. Vale só no ramo positivo: sem as duas entradas, `veredito(0, 126, 42)` devolve
"limite estreito", que é o estado correto ali. O portão nunca foi geral, e dizer que era descrevia a
função como mais restritiva do que ela é. Corrigido dentro da entrada 22, sem apagar a redação
original. O erro 37 tinha corrigido a *outra* ponta disso — a parada do §8, essa sim geral.

Décima redação congelada, sha256 `77c52892301279c526955600b22d73385c2f752c3e0d40fe2faa72ca7d43fe36`.

## Trigésimo quinto ao quadragésimo segundo erro: o poder era cota superior (01/01/2027)

Oito achados sobre a 8ª redação, agora com três modelos. **Três mudam o que o braço pode afirmar**, e
esses vêm primeiro.

### 35. A tabela de poder é cota SUPERIOR, e estava publicada como valor exato

O artefato declarava que `R2g` desconhecido torna os valores "cota inferior de |d| e do MDE" — e a
tabela de poder **vai na direção oposta**, porque a não-centralidade é `d / (fator(0) · inflação(R2g))`
e **cai** com `R2g`. Quem estendesse a frase "cota inferior" à tabela concluiria o oposto do
verdadeiro. Conferido:

| efeito verdadeiro | poder R2g = 0 | poder R2g = 0,20 |
|---|---|---|
| 0,3 DP | 0,513 | **0,442** |
| 0,4 DP | 0,723 | **0,639** |
| 0,445 DP | 0,800 | **0,719** |

Ou seja: **com covariável desbalanceada o desenho não vê 0,445 DP a 80%.** Os 0,445 DP são o MDE do
melhor caso. Isso agora está no plano, no `poder.json` (com a tabela completa) e travado por teste que
exige o poder cair com `R2g` e o valor em 0,445 ficar abaixo de 0,80.

### 36. A exclusão em DP do plano tinha uma cauda só, divergindo do código

O §5 dava só `(t_obs + t_crit)·fator(0) ≥ 0,445`. Com `t_obs = −10` isso é −1,487, que não passa, e o
plano mandaria escrever "equivalência não excluída" para um IC90 de [−2,08; −1,49] DP, fora da margem
por qualquer `R2g`. O código já fazia certo (`superior >= margem or inferior <= -margem`). É a mesma
regra de uma cauda que derrubou as redações 3 e 4, **aqui no operador `≥`, onde o varredor do TOST não
olhava porque procurava `<`**. Corrigido nas três cópias, e o varredor passa a cobrir a forma de
exclusão.

### 37. A parada do §8 não precedia os outros três estados

§8 congela que, se o controle positivo falhar, o braço para e *nada mais é interpretado*. O portão
estava só dentro do ramo positivo: com o controle reprovado e `t_obs = 0` a função devolvia "limite
estreito" — que o §7 autoriza ler como "o efeito é menor que o detectável" — e com `t_obs = −2`
devolvia "efeito na direcao contraria". Espelho do erro 22. Agora a parada tem **estado próprio**
("parado pelo controle positivo") e precede a tabela inteira: "indeterminado" seria uma leitura do
dado, e o ponto é que leitura nenhuma acontece.

### 38 a 40. Três guardas que conferiam presença, não associação

O teste do poder procurava o percentual **solto** — e "30%" já aparece no §8 e no §10 por outro
motivo, então trocar entre si os percentuais de 0,2 e 0,6 DP passava. O mesmo com os pares P→DP
(0,352 e 0,464 trocados de rótulo passavam) e com a coluna de MDE por `R2g`, que nunca era conferida
no texto. Os três agora casam o **par junto**, e os dois primeiros viraram **tabela** no plano, em vez
de prosa — forma uniforme é o que torna a associação verificável.

### 41. O varredor do TOST e a grafia que o próprio plano usa

A 2ª tentativa fechou `t_critico` e `abs(t_obs + t_crit)` e deixou passar **três**, entre elas a que o
§10 realmente escreve: em tabela markdown o pipe vai escapado (`\|t_obs\|`), e então
`\|t_obs + t_crit\|` — módulo da **soma** — escapava dos dois padrões. Eu tinha acabado de adotar
"injetar noutra grafia" (erro 34) e **não apliquei à grafia do próprio plano**. Agora normaliza antes
de casar, aceita `<` e `≤`, pega a ordem invertida e cobre a forma de exclusão. Conferido nas oito
grafias: três certas passam, cinco erradas reprovam.

### 42. "não apenas X" afirma X

A retirada genérica de negações tinha janela de duas palavras depois de "não", então
"não apenas prova causalidade" era removida inteira e a afirmação sumia — uma afirmação **mais forte**
que a proibida. O autoteste injetava só `não {afirmação}`, nunca `não apenas {afirmação}`: a mesma
violação do erro 34. Agora "apenas", "só" e "somente" são tratados como afirmativos, e o autoteste
injeta as três construções para as oito afirmações.

### O que esta rodada ensina

Os erros 38 a 42 são todos a mesma coisa: **o guarda conferia que o número existe, não que ele está no
lugar certo.** Presença é barata de testar e não prova nada; associação é o que importa. E a cura dos
dois primeiros — virar tabela — é a mesma que encolhe a superfície do plano, que é o problema de
fundo destas nove rodadas: número em prosa é cópia que diverge.

Nona redação congelada, sha256 `79cb89375cca5c2ec65d88c25b6df7f8bfe9d0b97c9eff0a82cbda2ae823ca40`.

## Trigésimo primeiro ao trigésimo quarto erro: a unidade, e guardas que prometiam mais (01/01/2027)

### 31. 797 é contagem de ensaios, não de proteínas

O artefato congela `linhas_de_dado == 797`, `identificadores_distintos == 797` e
`genes_com_mais_de_um_ensaio == {"NPPB": 2}`. Os dois primeiros serem iguais **prova** que o
identificador é do ensaio, não do gene: logo são **797 ensaios e 796 proteínas distintas**, porque a
NPPB ocupa duas linhas. O campo chamava-se `proteinas_no_painel` com valor 797, e o §2 dizia
"797 distintas". Nenhum número derivado muda — Bonferroni, percentil e as 5.579 linhas contam
ensaios, e o universo de 797 testes está certo — mas a unidade biológica estava errada em uma
proteína, que é exatamente a classe de erro que este repositório existe para não cometer. O script
agora emite `ensaios_no_painel` (797) e `proteinas_distintas_no_painel` (796), separados.

### 32. O varredor do TOST casava só a grafia literal, e deixava passar a regra disfarçada

Duas brechas, a segunda grave. (a) `t_obs + t_critico` — a grafia natural, já que a função do script
se chama `_t_critico` — não casava, porque o padrão exigia `t_crit` colado ao `<`. (b)
`abs(t_obs + t_crit) < limiar` escapava pelo *lookbehind* `abs(`, e **essa é a regra errada
disfarçada**: módulo da **soma**, não de `t_obs`, aprova `t_obs ≈ −2·t_crit` — efeito grande na
direção contrária — como "limite estreito". É a reincidência que derrubou as redações 3 e 4,
escapando pelo guarda criado para impedi-la. Conferido: das seis grafias possíveis, as quatro erradas
(incluindo `|t_obs + t_crit|`) reprovam e as duas certas passam.

### 33. A guarda da aritmética proibia a soma errada só em símbolos

O erro 24 foi em **prosa**: "770 ensaios de painel único mais 31 fatias extras dá os 828". Essa frase
não contém a string `770 + 31`, então o guarda que eu escrevi para fechá-lo deixava passar
exatamente o jeito como o erro aconteceu. Agora qualquer `770` fora do passo declarado reprova,
simbólico ou verbal.

### 34. "Por forma e não envelhece" era uma forma só

A proibição de o plano declarar a própria redação cobria `Esta é a X redação` e nada mais:
"redação atual: a oitava", "Segunda redação, congelada em…" e "na sétima redação este § mudou"
passavam. As duas injeções com que eu a aceitei usaram a mesma construção — **o guarda nunca foi
furado noutra forma**, contra a regra que eu mesmo adotei na 6ª redação. A entrada 30 está corrigida
acima.

A 2ª tentativa listava verbos de relato à mão e reprovava um relato legítimo ("a regra da 3ª redação,
**aceitaria** efeito grande na direção oposta"), porque `aceitaria` não estava na lista — o mesmo
vício de listar. A 3ª é **derivada**: o plano não pode nomear o ordinal que o `CONGELAMENTO` declara
vigente (lido do arquivo, então não envelhece), nem se identificar como uma redação, nem dizer qual
está congelada; relatar o que uma redação **anterior** fez continua livre, que é como os erros ficam
registrados. Conferido: as quatro auto-declarações reprovam e as oito menções históricas do plano
passam.

### O fio que liga 32, 33 e 34

Os três são guardas meus, escritos para fechar um erro, que fechavam **a grafia daquele erro** e não a
classe. Fechar uma grafia é o que dá a sensação de ter resolvido. A regra da 6ª redação — furar o
guarda antes de aceitá-lo — não basta se a injeção usa a mesma grafia que o guarda casa: **a injeção
tem de ser de outra forma do mesmo erro**. É essa a regra daqui em diante.

Oitava redação congelada, sha256 `c8be7bca7a9816af5cdbc70c4a5f92a7958b00fdb6664125115248cabced8af1`.

## Vigésimo sétimo ao trigésimo erro: a descrição do PR, e três guardas frouxos (01/01/2027)

Sete achados sobre a 7ª redação. O padrão mudou: **três são sobre a descrição do PR, que nenhum teste
cobre, e três são asserções frouxas escritas nesta mesma sessão enquanto eu corrigia outras coisas.**

### 27. A descrição do PR ensinava o TOST de uma cauda, publicamente

O corpo do #111 dizia, desde a 2ª redação: *"o veredito vira `t_obs + t_crit < 2,4968`"* — sem o
módulo. Com `t_obs = −10` isso dá −8,35 < 2,50 e aprovaria como "limite estreito" um efeito de cerca
de −1,8 DP, inteiramente fora da margem. É **o defeito que derrubou as redações 3 e 4 do plano**, e que
sobreviveu na descrição porque ela é a única cópia pública destas regras **fora da superfície que os
testes alcançam**. Reescrita, com a nota do que dizia antes.

A lição estrutural: sete redações do plano e o corpo do PR parado na segunda. Sempre que o plano for
recongelado, a descrição tem de ser reescrita junto — e isso nenhum `make test` pega, porque o texto
não está no repositório.

### 28. A descrição chamava o plano de "segunda redação" e mostrava o Bonferroni sem lado

A tabela de commits contava uma rodada de revisão onde o `CONGELAMENTO.md` registra sete, e a coluna
"com Bonferroni 797" trazia 0,885 DP (bilateral) sem declarar o lado, enquanto o §4 declara o primário
unilateral — exatamente o erro que o plano registra como corrigido na redação anterior. Ambas
reescritas, agora com as duas colunas rotuladas.

### 29. Uma asserção que se reduzia a si mesma

`assert baixo < -0.445 < alto or -0.445 < alto` é `(A and B) or B`, que reduz a `B`. Um IC inteiramente
acima da margem (−0,065 a −0,006) passava. Conferido: a forma correta devolve `False` nesse caso.

### 30. Dois guardas que aceitavam o que diziam impedir

- **A guarda da direção contrária** exigia `"diz que o efeito está fora da margem"` no plano, frase que
  casa tanto com a negação quanto com a afirmação. Eu a tinha afrouxado assim nesta sessão, porque o
  itálico (`isto *não* diz...`) separava o "não" e quebrava o casamento. A correção certa era **tirar a
  ênfase antes de casar**, não largar a negação. Conferido por injeção: trocando `*não* diz` por `diz`
  no plano, o guarda reprova.
- **A retirada de negações** cobria 2 das 8 afirmações proibidas, por lista à mão. Agora é por forma
  (`não` + até duas palavras + a afirmação), e o teste confere **as oito** nos dois sentidos dentro de
  si mesmo, a cada execução: negar passa, afirmar nu reprova.

E a guarda que proibia o plano de declarar a própria redação enumerava da primeira à quinta, à mão,
enquanto o plano já está na sétima: escrever "Esta é a sétima redação" passava livre. Agora a proibição
é por forma e não envelhece com a contagem.

> **Correção desta entrada (mesmo dia):** "por forma" era generoso — a forma era **uma só**,
> `Esta é a X redação`, e as duas injeções usaram essa mesma construção, então o guarda nunca foi
> furado noutra. Ver o erro 34.

### O que estes quatro têm em comum

Nenhum é erro de estatística. Todos são **o guarda aceitando o caso que ele existe para barrar** — três
deles escritos nesta sessão, dois enquanto eu corrigia exatamente essa patologia. A regra "furar o
guarda antes de aceitá-lo", adotada na 6ª redação, foi aplicada aos guardas novos daquela rodada e não
aos que eu mexi de passagem. Agora vale para qualquer linha de teste que eu toque.

## Vigésimo quinto e vigésimo sexto erro, e um achado que não procedeu (01/01/2027)

O revisor do repositório (kimi-k3.1-pro + glm-5.3) achou seis coisas na 5ª redação. Três já tinham
caído em `fc38d3e`. Duas procedem. **Uma não procede, e fica registrada porque conferir e recusar é
parte do método.**

### 25. O título do §10 dizia "três estados"

A tabela do §10 lista quatro, o texto diz "os quatro estados são impressos por `veredito()`", o §5 diz
"é por isso que §10 tem quatro estados, e não três", e o `poder.json` traz quatro. Só o título ficou
para trás — e é o resíduo exato da redação que caiu **porque** três estados apagavam o efeito na
direção contrária. Quem citasse o título contradiria a regra congelada.

### 26. A guarda de negação reprovava um plano corretamente negado

O teste exige que cada palavra perigosa apareça junto de uma negação, e proíbe as afirmações
correspondentes. Mas `"não prova causalidade"` — **uma das formas que a própria mensagem de falha
recomenda** — contém `"prova causalidade"`, que a lista de proibições rejeita; e `"não é uso
diagnóstico"` contém `"uso diagnóstico"`. Um plano negado do jeito que o teste ensina deixaria o CI
vermelho, e a correção sugerida pela mensagem seria reescrever a negação, não o conteúdo. Agora as
negações aceitas são retiradas do texto antes de procurar afirmações.

> **Correção desta entrada (mesmo dia):** ela dizia "conferido por injeção nos dois sentidos", o que
> era verdade para **duas** das oito afirmações proibidas. As outras seis — negar com "não confirma
> causalidade", "não estabelece causalidade", "não valida um biomarcador", "não é um biomarcador",
> "não serve para diagnóstico", "não tem valor diagnóstico" — continuavam reprovando um plano correto,
> porque a retirada era por lista à mão. Ver o erro 30.

### Não procede: a regra de exclusão em DP (§6) não mistura unidades

O achado de severidade alta dizia que falta o fator `sqrt(1/n1+1/n2)` e que a condição dispara até
para o nulo perfeito, calculando `(0 + 1,6545) · 1 = 1,65 ≥ 0,445`. O texto **já traz** esse fator,
escrito `fator(0)`, que vale 0,178174; o revisor substituiu por 1. Com o fator real, `t_obs = 0` dá
**0,2947**, que não exclui nada — coerente com o "limite estreito" que o §10 dá ao mesmo dado. Não há
contradição entre os parágrafos. A correção sugerida pelo revisor,
`(t_obs + t_crit) · sqrt(1/n1+1/n2) · fator(0)`, contaria o fator **duas vezes** (daria 0,0525). A
segunda metade da sugestão dele, porém, concorda com o texto: o limiar de exclusão é
`t_obs + t_crit ≥ 2,4968`, e `0,445 / fator(0) = 2,4976`.

> **Correção desta entrada (erro 85):** são **dois** limiares, e aqui um passou pelo outro. 2,4968 é o do
> TOST invariante; o da exclusão contra a margem fixa publicada, 0,445 DP, é 2,4976. Diferem em 0,0008 porque
> 0,445 é 0,4449 arredondado. A conclusão da entrada não muda: o texto não mistura unidades.

Sétima redação congelada, sha256 `0462d544f0ecb1da7182de384f0adbb38abe112fcfac195b61c923fe00eaf9ea`.

## Vigésimo ao vigésimo quarto erro da Camada A: os guardas também tinham buraco (01/01/2027)

Cinco achados do CodeRabbit sobre a 5ª redação, todos confirmados por código. **Dois deles são falhas
dos guardas que a 5ª redação acrescentou justamente para impedir essa classe de erro** — o que obriga a
corrigir a afirmação que fiz ali ("a defesa deixou de ser atenção"). Deixou em parte; metade dos guardas
era atenção disfarçada de teste.

### 20. O varredor de cópias buscava a frase, não a fórmula

`test_nenhuma_copia_ensina_o_tost_sem_valor_absoluto` procurava `"o veredito vira t_obs + t_crit"` e
passou verde sobre um docstring de `limiar_tost` que dizia *"equivalência passa a ser
`t_obs + t_crit < limiar_tost`"*: a mesma regra errada, outra redação. Agora o teste casa a **fórmula**
por expressão regular — qualquer `t_obs + t_crit <` sem valor absoluto reprova, venha com a palavra que
vier — e exige a forma certa presente, para não passar por ausência.

### 21. O teste de cegueira só olhava o JSON devolvido

Um `print(r[4])` antes da projeção exporia o valor de desfecho sem reprovar nada. O guarda passou a ler
`capsys` (saída padrão e erro padrão) além do JSON. **Conferido por injeção:** com um `print` plantado
no script, o teste falha; com o arquivo restaurado, passa. O guarda não foi afirmado, foi testado.

### 22. `veredito()` prometia mais que o plano congelado

§10 exige três condições para o estado positivo — p unilateral < 0,05 **e** percentil ≥ 90 entre as 797
**e** controle positivo passando. O código exigia só a primeira: com `t_obs = 3` e percentil 55 devolvia
"efeito na direcao prevista" onde a tabela manda "indeterminado". A função passou a receber `percentil`
e `controle_positivo`, e **recusa o estado positivo enquanto não forem fornecidos** — é o código
recusando prometer o que o plano não autoriza.

> **Correção interna desta entrada (01/01/2027).** A redação original dizia que a função "devolve
> 'indeterminado' enquanto não forem fornecidos", e isso vale só no ramo positivo: sem as duas
> entradas, `veredito(0, 126, 42)` devolve "limite estreito", que é o estado correto ali. O portão
> nunca foi geral, e dizer que era descrevia a função como mais restritiva do que ela é. O erro 37
> corrigiu a *outra* ponta disso — a parada do §8, essa sim geral.

### 23. "Fora da margem" era forte demais

O §10 dizia que o estado "efeito na direção contrária" põe o efeito fora da margem. Não põe: com
`t_obs = −2` o IC90 é [−0,651; −0,062] DP, que ainda **cruza** a margem. TOST que não passa é ausência
de demonstração, não demonstração de ausência — a mesma distinção que o §7 já fazia para o outro lado, e
que o §10 tinha perdido. Corrigido, e travado por
`test_a_direcao_contraria_nao_afirma_efeito_fora_da_margem`.

### 24. A aritmética escrita dizia 770 + 31, que dá 801

O teste calculava `797 + 31 = 828`, certo, e a prosa ao lado escrevia "770 ensaios de painel único mais
31 fatias extras dá os 828" — 801. **Teste certo, texto errado, lado a lado**, na mesma redação em que
eu escrevi que esse era o modo de falha a vencer. Agora o plano traz os dois passos separados
(770 + 27 = 797 linhas; 797 + 31 = 828 ensaios) e um teste exige as duas frases.

### E a atribuição causal, que saiu de um lugar e ficou no outro

A 5ª redação removeu a atribuição "o erro está na extração ou no sinal" do §8 e deixou a **mesma frase**
no critério do controle positivo, 12 linhas abaixo. Terceira ocorrência da divergência de cópia na mesma
sessão. `test_nenhuma_copia_atribui_causa_a_falha_do_controle_positivo` fecha.

### A lição corrigida

Vinte e quatro erros em seis redações, **nenhum depois de ler dado**. A lição da 5ª redação estava certa
no diagnóstico e ingênua na cura: não basta escrever um guarda, é preciso **furar o guarda de propósito
e ver o teste reprovar**. Dos quatro guardas da 5ª redação, dois passavam sobre o erro que deveriam
pegar. Os desta redação foram injetados antes de serem aceitos.

Sexta redação congelada, sha256 `bdfff7092b4dc5ac9d93fad9e1d7e0e794443ec9a0caff574a048401ffa89a74`.

## Décimo segundo ao décimo nono erro da Camada A: a mesma correção, em cópias esquecidas (01/01/2027)

Oito achados do revisor do repositório sobre a **correção anterior**, todos confirmados por código. O
padrão é um só e vale mais que a lista: **o número certo numa cópia e o errado na outra.** Três dos
oito são exatamente isso, e o portão do sha256 não pega nenhum, porque o sha muda de qualquer jeito.

### 12. A cauda única sobreviveu na função escrita para corrigi-la

`equivalencia_a_margem_fixa` nasceu no mesmo commit que consertou `equivalencia_invariante` — e
repetiu o erro. `cota = (t_obs + t_crit)·fator` é distância **com sinal**, não módulo, então
`t_obs = −10` devolvia `"indeterminada"` para um IC90 de [−2,08; −1,49] DP, fora da margem por qualquer
`R2g`. O docstring prometia `"excluida"` nesse caso. Corrigido com as duas condições; travado por
`test_a_margem_fixa_exclui_nos_dois_lados`, que exercita `t_obs` negativo — o teste anterior só usava
valores não negativos, que é como o erro passou verde.

### 13. O artefato oficial ainda ensinava a regra de uma cauda

No `poder.json`, `regra_executavel` trazia `abs(t_obs) + t_crit` e o campo vizinho
`por_que_invariante` ainda dizia *"o veredito vira t_obs + t_crit < limiar_tost"*. Quem consumisse a
explicação em vez da regra reproduziria o erro. Agora `test_nenhuma_copia_ensina_o_tost_sem_valor_absoluto`
varre os quatro arquivos onde a regra aparece e falha se qualquer um trouxer a versão de uma cauda.

### 14. O plano se dizia "segunda redação" enquanto o congelamento tabelava quatro

A prova de proveniência que esta camada vende estava, ela própria, subdeclarando o histórico — e o §5
do mesmo documento já falava em "3ª redação". **A correção é estrutural, não textual:** o plano deixou
de guardar cópia desse número. Ele mora só em `CONGELAMENTO.md`, e
`test_o_plano_nao_declara_o_proprio_numero_de_redacao` proíbe que volte.

### 15 e 16. A coluna do Bonferroni trocava de lado sem declarar

§4 declara o primário **unilateral**, mas o MDE "com Bonferroni 797" era calculado bilateral. Quem
reproduzisse com α = 0,05/797 numa cauda obteria **0,852 DP** e não os 0,885 congelados, e acharia que
errou. Agora a tabela traz as **duas** colunas rotuladas (0,852 unilateral, 0,885 bilateral), com a
nota de que nenhuma é o teste primário.

### 17. `CONGELAMENTO` e §2 discordavam sobre o que o artefato contém

Um dizia que as colunas de identificação dos 797 estão em `estrutura.json`; o outro, corrigido na 4ª
redação, dizia que não estão. Uma das duas era necessariamente falsa, e as duas estavam seladas.
`test_as_duas_copias_concordam_sobre_o_artefato` confere contra o artefato, não contra o texto.

### 18. "27 proteínas repetidas" contra "a NPPB é a única com dois ensaios"

Este **não era erro**, era ambiguidade — e resolvê-lo rendeu uma reprodução independente dos métodos.
As 27 têm **uma** linha cada, com o campo de painel listando vários painéis; a NPPB é a única com
**duas linhas**. A conta fecha na vírgula: 9 painéis, 770 ensaios de painel único, 27 proteínas
multi-painel gerando 31 fatias extras, 797 linhas, e 797 + 31 = **828** — o número dos métodos,
recalculado da tabela. Virou `test_a_aritmetica_dos_828_ensaios_fecha`.

### 19. A falha do controle positivo vinha com atribuição causal indevida

O plano mandava parar o braço *e* dizia onde estava o erro ("extração ou sinal"). Mas um NEFL com beta
positivo, q < 0,05 e percentil 89 falha o critério sem que extração, sinal ou biologia estejam errados,
porque q e percentil dependem também de poder, detectabilidade e da distribuição das outras 796. A
parada continua conservadora; a atribuição saiu.

### A lição, que vale mais que os oito

Dezenove erros em cinco redações, e **nenhum depois de ler dado**. Mas a curva não está caindo pela
razão que eu gostaria: cada redação corrige a afirmação onde ela foi apontada e deixa a cópia vizinha
intacta. A defesa não é mais atenção — é **não duplicar**. Desta redação em diante, número publicado em
prosa tem de ter um teste que o compare com a fonte, e afirmação que aparece em dois arquivos tem de ter
um teste que compare os dois. Quatro dos testes novos são exatamente isso, e não checam ciência nenhuma:
checam que as cópias não divergiram.

Quinta redação congelada, sha256 `349c62fd4bf5c9049642f49b1a07b49b1d12f0a82cf2082800e228e59674aef4`.

## Oitavo ao décimo primeiro erro da Camada A: o TOST tinha só uma cauda (01/01/2027)

Achados pelo revisor automático do repositório (dois modelos, concordando entre si) depois de
corrigidos os sete anteriores, e confirmados por código antes de aceitos. O oitavo é o mais grave dos
onze, e não é sobre unidade: é sobre **direção**.

### 8. A regra de equivalência só tinha a cauda superior

**O que estava congelado.** `|t_obs| + t_crit < limiar`, mas sem o valor absoluto: `t_obs + t_crit < limiar`.

**Por que está errado.** Equivalência exige que o IC90 caiba dentro de (−Δ, +Δ), o que são **duas**
condições, uma por cauda. O fator desconhecido cancela nas duas, e juntas elas dão o valor absoluto. Só
com a superior, `t_obs = −10` dá `−8,35 < 2,50` e **declara equivalência** para um IC90 de
[−2,08; −1,49] DP, inteiramente fora da margem.

**Por que importa mais que os outros sete.** A hipótese primária é direcional — mais sintaxina-6 em
doentes. Uma **queda** grande é justamente o desfecho contrário interessante, aquele que falsificaria a
ponte de escala da Subida 1, e a regra o teria reportado como **"nulo forte"**. Era o erro capaz de
transformar a refutação da própria tese num falso apoio a ela.

**O que protege.** `test_a_regra_de_equivalencia_tem_as_duas_caudas` reconstrói os contraexemplos
(`t_obs` = −2, −3, −10), exige que a regra antiga os aprovasse e que a nova os recuse, confere o IC90
correspondente e trava a simetria `f(+t) == f(−t)`.

### 9. Três estados de veredito não bastam

Consequência do oitavo. Um efeito grande no sentido contrário não é "efeito detectado" (o p unilateral
na direção prevista não passa) nem "limite estreito" (o IC não cabe na margem): com três estados cairia
em "indeterminado", que o **subdeclara**. O §10 passou a ter quatro, com **"efeito na direção
contrária"** próprio, impressos por `veredito()` e travados por
`test_o_veredito_tem_quatro_estados_e_separa_a_direcao_contraria`.

### 10. Exposição não declarada: a lista dos 80 candidatos mais promissores

O anexo MOESM7 se intitula *"…of most promising biomarker candidates"*. Os 80 foram escolhidos **pelos
resultados do próprio artigo**, e o §3 usava o conteúdo ("a sintaxina-6 não está nela") antes do
congelamento, sem que o §2 declarasse essa leitura. Saber que a sintaxina-6 está ausente de uma lista
derivada dos resultados é informação de desfecho em baixa resolução, e **enviesa contra a direção
prevista**. Declarado agora no §2, onde a regra é superdeclarar. Não muda número nenhum; muda a
honestidade do rótulo, e é contra o braço, não a favor.

### 11. O §2 prometia no artefato uma lista que o artefato não tem

O §2 dizia que a lista dos 797 ensaios com UniProt, gene e painel está em `resultados/estrutura.json`.
Não está: o artefato guarda os agregados, o selo do conjunto e o metadado de 5 proteínas. Um auditor
que seguisse o §2 não acharia o que ele prometia. Corrigido: o §2 passa a dizer que da lista o artefato
guarda o **selo**, e que a conferência é recalculá-lo a partir do anexo.

### Resíduo da sétima correção, apontado por um revisor e confirmado

O §10 ainda trazia *"TOST rejeita Δ = 0,445 DP: o efeito, se existe, é menor que isso"* — exatamente a
frase que a sétima correção proibiu no §7, deixada para trás na mesma edição que a proibiu. Corrigido
junto. Registro porque a lição é específica: **corrigir uma afirmação em duas seções e esquecer a
terceira** é o modo de falha mais provável deste repositório, e o portão do congelamento não o pega,
porque o sha muda de qualquer jeito.

### O que não procedeu

Um dos seis achados sugeria que o teste de negação fosse mantido como estava. O teste **era** fraco:
`assert proibido in CORRIDO` aprova tanto "não é causalidade" quanto "confirma causalidade". Reescrito
para exigir uma forma de negação e **proibir** oito formas de afirmação.

Quarta redação congelada, sha256 `4e24deece68bcdd09f1aca7cba0dd6c91670e9ff2317163e351dc10ebff635a3`.

## Sétimo erro da Camada A: a margem de equivalência em duas unidades (01/01/2027)

Achado por um **segundo** revisor automático, depois de corrigidos os seis anteriores, e confirmado
por código antes de aceito. É o mesmo tipo de erro que os outros: unidade.

**O que estava escrito.** O §7 declarava `Δ = 0,445 DP`, um número fixo em desvios-padrão. O §5
afirmava, duas seções antes, que o veredito de equivalência é **invariante** ao fator desconhecido
`fator(R2g)`, porque efeito e margem o carregam e ele cancela.

**Por que as duas coisas não podem ser verdadeiras juntas.** O que cancela é `limiar_tost · fator(R2g)`,
e esse produto **cresce** com `R2g`: 0,445 DP em `R2g = 0`, 0,497 DP em `R2g = 0,20`, 0,574 DP em
`R2g = 0,40`. Ou seja, a margem que a regra invariante usa não é 0,445 DP, é um número desconhecido
maior ou igual a isso. Passar no teste invariante **não** demonstrava o que o §7 prometia.

**Direção do erro: anti-conservador de novo.** A 0,20 a regra invariante é 11,8% mais permissiva que a
margem declarada. Verificado com um contraexemplo explícito: `t_obs = 0,8326` passa na regra
invariante (`t_obs + t_crit = 2,4868 < 2,4968`) e, com `R2g = 0,20`, deixa o IC em 0,4954 DP — acima
da margem que o plano prometia excluir.

**O que mudou.** Três coisas, e a terceira é a que importa:

1. A margem passou a ser declarada em unidades do desenho — "o MDE a 80% de poder", que em DP vale
   `0,445 · inflação(R2g)` — e não como o número fixo 0,445 DP.
2. O §7 passou a dizer explicitamente o que um "passa" autoriza escrever no relatório e o que não.
3. **Equivalência contra margem fixa em DP foi declarada não executável** com o que o artigo publica,
   porque exigiria `R2g` ou o erro-padrão do coeficiente, e nenhum dos dois é publicado. Como
   `fator(R2g) ≥ fator(0)`, só uma direção é afirmável em DP: a **exclusão**. `equivalencia_a_margem_fixa`
   devolve `excluida` ou `indeterminada`, nunca `equivalente`.

**O que protege.** `test_a_margem_invariante_nao_e_a_margem_fixa_em_dp` exige que a margem cresça com
`R2g` e reconstrói o contraexemplo; `test_o_veredito_em_dp_so_exclui_nunca_demonstra` exige que os dois
estados ocorram e que nenhum terceiro apareça. Terceira redação congelada, sha256
`bce8ab359c67d148f8a7d87dabdf3a6ed94e3029a23f462c0ca509f70c202c4a`.

**Nota sobre o mesmo revisor.** No mesmo comentário ele afirmou que um desnível de 4 anos de idade
entre os grupos dobrava o efeito verdadeiro (0,122474 contra 0,061237). Isso **não** procede: um fator
exatamente 2 é assinatura de codificação de contraste, não de inflação por covariável, e exigiria
`R2g = 0,75`. Conferido contra um OLS real: 4 anos dão `R2g ≈ 0,03` e inflação de 1,5%. A conferência
confirmou, porém, que a fórmula da correção anterior é **exata** e não aproximada — `√((1/n₁+1/n₂)/(1−R2g))`
bate com `√([(XᵀX)⁻¹]gg)` até 1,35e-15 —, e isso virou
`test_o_fator_ajustado_bate_com_a_matriz_de_desenho` em vez de nota de rodapé. Registrado aqui porque
achado descartado também é achado.

## Seis erros do PR da Camada A, achados por revisão automática antes do merge (01/01/2027)

O plano da Camada A (`research/liquor_stx6/PRE_REGISTRO.md`) foi congelado, empurrado
e revisado antes de ir para a `main`. O revisor automático do CI achou seis
problemas, **todos reais**, e dois deles eram afirmações do próprio plano que o
código não sustentava. Nenhum valor de desfecho tinha sido lido quando a correção
foi feita, e nenhum foi lido para fazê-la: o que muda são as contas de desenho e as
declarações. Por isso a correção entra como **nova redação congelada**, não como
emenda — o plano ainda não estava na `main`.

**1. A garantia de cegueira não existia.** O plano dizia, em §2, que "a cegueira é
propriedade do código, não da minha disciplina". Mas `estrutura.py` lia a planilha
inteira para uma lista de listas — log2FC, beta, P e Q inclusive — e usava
`RECUSADAS` só para *relatar* quais colunas de desfecho existiam. Nada falhava se
alguém imprimisse uma delas; o teste só procurava a string `RECUSADAS` no fonte.
**Agora:** depois do cabeçalho, cada linha de dado é projetada só para as colunas de
identificação, numa `Linha` onde pedir uma coluna de desfecho pelo nome levanta
`CegueiraViolada`. O teste virou comportamental: roda a rotina sobre uma planilha com
a mesma forma e sentinelas nas quatro colunas de valor, e falha se o sentinela
aparecer na saída. O plano passou a declarar também o que o código **não** garante
(nada impede alguém de editar o próprio script).

**2. O erro-padrão estava no modelo errado, e o erro era anti-conservador.** O plano
escrevia `SE = s · sqrt(1/n1 + 1/n2)`, que é o erro-padrão do contraste **sem
ajuste**. O beta primário vem de um modelo com idade e sexo, onde
`SE = s · sqrt([(XᵀX)⁻¹]gg) = s · sqrt((1/n1 + 1/n2)/(1 − R2g))`, com `R2g` o R² de
regredir o indicador de grupo sobre idade e sexo. Como `R2g` não é publicado e
`1/sqrt(1 − R2g) ≥ 1`, a fórmula antiga **subestimava** `|d|` e o MDE. **Agora:** os
dois são declarados como **cota inferior**, com a tabela de inflação (R2g 0,05 →
1,026; 0,10 → 1,054; 0,20 → 1,118, levando o MDE do primário de 0,445 a 0,497 DP).
Achado que sobreviveu à correção e que salva o braço: **o veredito de equivalência é
invariante** ao fator, porque efeito e margem o carregam e ele cancela — o TOST vira
`t_obs + t_crit < 2,4968`, e isso está testado.

**3. Os quantis eram da normal, não da t.** Os graus de liberdade do modelo eram
calculados e nunca usados, e o teste conferia contra `scipy.stats.norm`, ou seja,
contra a mesma aproximação. **Agora:** quantis da t e poder pela t não central, pela
representação integral `E_V[Φ(ncp − t·sqrt(V/ν))]`, porque `scipy.stats.nct` devolve
NaN na cauda inferior com não-centralidade alta — justamente o termo bilateral do caso
Bonferroni. O teste confere contra o `nct` onde ele é finito (bate em 10 casas) e por
simulação onde não é. Números que mudaram: MDE do primário 0,443 → **0,445**;
Bonferroni 797 no primário 0,863 → **0,885**; nos subtipos 1,057 → **1,113**; poder
para 0,3 DP 52% → **51%**.

**4. O texto contradizia o número impresso duas linhas acima.** A "frase obrigatória"
do §6 afirmava poder abaixo de 50% para 0,3 DP, com 52% (agora 51%) na tabela logo
acima. Estava selada como obrigatória em todo relatório futuro. O teste que a
sustentava usava o limiar `< 0,55`, que aprovava o texto errado. **Agora:** a frase
cita o percentual impresso, e o teste exige essa citação e proíbe a redação antiga.

**5. A suíte consertava o artefato versionado antes de conferi-lo.** A fixture rodava
`poder.py` sobre `resultados/poder.json` e só então lia o arquivo: um JSON versionado
errado passaria na suíte e continuaria errado para quem o consultasse sem rodar os
testes. **Agora:** `poder.py` aceita um caminho de saída, a fixture gera num diretório
temporário e **compara** com o arquivo versionado sem sobrescrevê-lo.

**6. O INV conferia contagem, não conjunto.** `linhas_por_comparacao` contava 797 por
comparação, mas uma comparação com um ensaio ausente e outro duplicado manteria a
contagem — inclusive uma sem a linha da sintaxina-6 — e o conjunto global continuaria
797, porque o ensaio existe nas outras seis. O INV congelava "nada é filtrado" sem ter
verificado. **Agora:** selo sha256 da lista ordenada de identificadores por comparação,
e o teste exige que os 7 selos sejam iguais entre si e iguais ao do anexo do painel.
Resultado: são (`6d229e9429d9…`), então a afirmação passou de contagem a conjunto
conferido.

Conferem: `tests/test_liquor_stx6.py`, em especial
`::test_nenhum_valor_de_desfecho_sai_na_estrutura`,
`::test_pedir_uma_coluna_de_desfecho_levanta`,
`::test_a_conversao_de_npx_para_dp_e_cota_inferior`,
`::test_o_veredito_de_equivalencia_e_invariante_ao_fator_desconhecido`,
`::test_os_quantis_sao_da_t_e_nao_da_normal`,
`::test_o_mde_de_bonferroni_bate_por_simulacao`,
`::test_o_poder_bate_por_simulacao_e_o_texto_cita_o_numero_impresso`,
`::test_o_conjunto_de_ensaios_e_conferido_por_selo_e_nao_por_contagem` e
`::test_uma_troca_de_ensaio_muda_o_selo`.
