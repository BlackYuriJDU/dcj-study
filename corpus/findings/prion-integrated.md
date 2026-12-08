# prion-integrated — finding

## Pergunta

Quais alvos priônicos sobrevivem à interseção entre genética humana (GWAS) e perturbação funcional (CRISPRa/KO), com evidência rastreável e licença compatível?

## O que está estabelecido

- Os três loci publicados são reproduzidos no QC do mesmo sumstats (`dcj-gwas:claim:001`; `dcj-gwas:replication:3of3` = 3).
- A colocalização do STX6 com o eQTL cerebral é suportada: `dcj-gwas:coloc:meta_h4` = 0.9796 (5 coortes; 2.156 amostras; 0.8277 com p12 = 1e-6), com o `coloc.abf` real concordando a 1.83e-15 (`dcj-gwas:claim:007`). É uma variante causal compartilhada sob o modelo de um sinal por traço; **não é mediação** e não é descoberta nova.
- O painel de expressão mostra upregulação neuroinflamatória/microglial, com TLR2 e C1QA no top 10, e downregulação de genes neuronais (`gse160208:claim:002`). É expressão (correlação), não causalidade.
- No miRNA, o núcleo direcional do artigo é reproduzido, mas apenas miR-93-5p sobrevive ao FDR no universo filtrado (`gse140069:claim:003`; `gse140069:mir93:q_filtered` = 0.048). É um sinal frágil, não um biomarcador pronto.
- A tela de perda de função em CAD5 validou 23 reguladores core da expressão de PrP de superfície, 15/21 deles na via do âncora GPI (`cad5-ko:claim:001`). É biologia de célula, não genética de risco.

## O que está sugerido

- A direção GWAS × expressão é compatível; a colocalização do STX6 foi recalculada na v0.5: **PP.H4 = 0.9796** na meta de 5 coortes (2.156 amostras), 0.8277 com p12 = 1e-6, e o `coloc.abf` real concorda a 1.83e-15 (`dcj-gwas:claim:007`; `dcj-gwas:coloc:meta_h4` = 0.9796). O resultado **está ingerido no corpus** e sustenta uma variante causal compartilhada sob o modelo de um sinal por traço. Não é mediação, não é descoberta nova, e cobre só o STX6 (não PRNP nem GAL3ST1). A divisão H3/H4 depende de p12; o GTEx sozinho é inconclusivo; a colocalização não mostra que a expressão esteja no caminho causal.
- STX6 tem massa posterior concentrada em um cluster de LD (`dcj-gwas:claim:002`; `dcj-gwas:finemap:STX6_posterior` = 90.5), o que não é probabilidade causal nem colocalização.
- A interseção GWAS × perturbação foi calculada em B2 e é **nominal**: 1 gene (PRNP), justamente o readout da tela de CAD5. Não é priorização útil (`prion-integrated:claim:001`).
- A convergência transferível é de **via**, não de gene: âncora GPI (15/21 dos positivos core), N-glicosilação e proteostase de ER (HSPA5/BiP). Isso descreve como a célula regula PrP de superfície, não o que causa DCJ.

## O que não está sustentado

- MYD88/CSF1 com FDR<1e-4 (`gse160208:claim:005`): o relatório do painel dirigido não documenta os genes nem o limiar. Isso não prova ausência no dataset completo.
- “PRNP estável” (`gse160208:claim:003`; `gse160208:gene:PRNP` = -0.42, sem FDR no recorte).
- STX6 90,5% como probabilidade causal: é massa posterior de um cluster de LD, não probabilidade causal (`dcj-gwas:claim:002`). A colocalização (`dcj-gwas:claim:007`; PP.H4 = 0.98) é evidência separada e **não é mediação**.
- miRNA como biomarcador clínico pronto (`gse140069:claim:005`).
- A tabela de n por estrato de MAF do preprint e a do relatório de lambda descrevem a mesma amostra sistemática de 1 em 10 (631,449 variantes) e coincidem após a correção de 2026-11-01 (`dcj-gwas:claim:006`).

## Interseção nominal (B2)

- Entradas: 3 loci GWAS reproduzidos no mesmo sumstats (PRNP, GAL3ST1, STX6) × 8 genes core do `cad5-ko` nomeados na prosa (+15 GPI não nomeados) × 0 símbolos do `crispra-2026`.
- Método: match exato de símbolo, case-insensitive, sem expansão de sinônimos nem de via.
- Resultado: **1 gene — PRNP** (`prion-integrated:intersection:gene_count` = 1). O match é **tautológico**: a tela mede PrP de superfície, então nocautear Prnp reduz o readout por construção. É controle positivo, não convergência independente.
- `crispra-2026` contribui **0 símbolos** (`prion-integrated:intersection:crispra_symbols` = 0) por gate CC BY-NC.
- `gse160208` só tem o top-10 no corpus; a interseção com os 23 core não é exaustiva.
- Conclusão: **a interseção gênica não produz alvo**. O produto útil de B2 é o limite de via (GPI/N-glicano/HSPA5) e a lista de 8 genes nomeados, não um ranking.

## Evidência externa de pós-GWAS (não recalculada)

> Tipo: **NOVO**, externo, nível abstract-only (PubMed/Consensus, consulta de 2026-11-03). Snapshot: `corpus/evidence/external/stx6-multiomics.json`. Nada abaixo foi recalculado aqui e nenhum número novo entrou em `numbers.json`.

- Duas análises pós-GWAS publicadas reutilizam as mesmas estatísticas de sumário do GWAS de sCJD, com QTLs diferentes: Küçükali et al. (Brain, 2025; TWAS/PWAS e colocalização bayesiana) e Jiang et al. (Neurobiol Dis, 2024; MR e colocalização com expressão, metilação e pQTL). Ambas nomeiam **STX6** e **PDIA4** (`prion-integrated:external:kucukali_stx6`, `prion-integrated:external:kucukali_pdia4`, `prion-integrated:external:jiang_targets`). Não são replicações independentes, porque partem do mesmo GWAS (`prion-integrated:claim:002`).
- Küçükali também aponta MANF proteico como protetor (`prion-integrated:external:kucukali_manf`); Jiang acrescenta XYLT2, FUCA2 e KIAA1614 entre os candidatos de maior evidência.
- Em camundongos, o nocaute de *Stx6* alonga a incubação de forma modesta, sem mudar perda neuronal nem deposição de PrP (`prion-integrated:external:jones2023_stx6_ko`). Um preprint anterior do mesmo grupo relata que alterar STX6 em um modelo celular de neuroblastoma não modificou a propagação (lido só no abstract; não registrado como evidência). Leitura: STX6 é **hipótese**, não alvo validado.
- **[INFERIDO] hipótese de via, não interseção gênica:** HSPA5/BiP (core do `cad5-ko`) e PDIA4/MANF (pós-GWAS) tocam o mesmo eixo de proteostase e estresse do retículo endoplasmático. Isso levanta uma pergunta (a resposta a proteínas mal dobradas modula PrP de superfície e risco de sCJD?); não a responde. A interseção nominal de B2 continua sendo 1 gene (PRNP), tautológico.
- Pendente: comparar nominalmente os genes priorizados por essas análises com a lista completa do `cad5-ko` quando o suplemento puder ser extraído (B3); hoje só 8 dos 23 core são nomeados.

## Lacunas para a integração

1. **Fine-mapping conjunto (C) pendente:** o fine-mapping atual é ABF/cluster, sem SuSiE/FINEMAP, e não identifica a variante causal (`dcj-gwas:claim:002`).
2. **`crispra-2026`:** metadados e números extraídos; a lista de 531 hits **não** é extraível sob CC BY-NC 4.0 + `open_access=false`. Depende de licença própria do depósito de dados.
3. **`cad5-ko`:** 8 dos 23 core nomeados e registrados; os 15 genes GPI e o efeito quantitativo do HM03 estão no suplemento, não extraído.
4. **pQTL:** não há pQTL priônico dedicado no catálogo; painéis pQTL gerais não substituem um mapa específico.
5. **GSE160208:** sem covariáveis individuais de idade/PMI no recorte; a expressão não permite ajuste completo.
6. **GSE140069:** a assinatura é frágil sob ajuste; não serve como âncora de integração.
7. **Interseção nominal:** calculada e registrada; não há score composto, enriquecimento nem teste de sobreposição — e o único match é tautológico.

## Licenças e gates

- `crispra-2026`: CC-BY-NC 4.0 — metadata-only; sem payload.
- `cad5-ko`: artigo CC BY 4.0; suplemento pendente — metadata-only até confirmação.
- `dcj-gwas`, `gse160208`, `gse140069`: dados públicos; verificar os termos das fontes antes de redistribuir.
- Nenhum dado de paciente; nenhum payload restrito.

## Evidência (claims)

- `dcj-gwas:claim:001` — os três loci publicados são reproduzidos no mesmo sumstats.
- `dcj-gwas:claim:002` — STX6 é bloco haplotípico coeso; rs3747957 presente; sem modelo conjunto.
- `gse160208:claim:002` — upregulação neuroinflamatória/microglial e downregulação neuronal.
- `gse160208:claim:003` — PRNP não pode ser chamado de “estável” sem FDR.
- `gse160208:claim:005` — MYD88/CSF1 com FDR<1e-4 não é sustentado pelo relatório.
- `gse140069:claim:003` — núcleo direcional reproduzido; só miR-93-5p sobrevive ao FDR no universo filtrado.
- `gse140069:claim:005` — assinatura frágil sob ajuste padrão.
- `dcj-gwas:claim:006` - n por estrato do preprint e do relatório coincidem (amostra de 1 em 10).
- `dcj-gwas:claim:007` - STX6 colocaliza com o eQTL cerebral (PP.H4 = 0.98; 0.83 com p12 = 1e-6); não é mediação e não é novo.
- `cad5-ko:claim:001` — 23 core, 15/21 na via do âncora GPI.
- `crispra-2026:claim:001` — escala e validação do preprint.
- `prion-integrated:claim:001` — interseção nominal de 1 gene, tautológica.

## Números citados

| number_id | valor | evidence_id |
|---|---|---|
| `dcj-gwas:replication:3of3` | 3 | `dcj-gwas:replication:3of3` |
| `dcj-gwas:coloc:meta_h4` | 0.9796 | `dcj-gwas:coloc:meta_h4` |
| `dcj-gwas:coloc:meta_n` | 390 | `dcj-gwas:coloc:meta_n` |
| `dcj-gwas:finemap:STX6_posterior` | 90.5 | `dcj-gwas:finemap:STX6_posterior` |
| `gse160208:gene:PRNP` | -0.42 | `gse160208:gene:PRNP` |
| `gse140069:mir93:q_filtered` | 0.048 | `gse140069:mir93:q_filtered` |
| `cad5-ko:core:gpi_positive` | `15/21` | `cad5-ko:core:gpi_positive` |
| `prion-integrated:intersection:gene_count` | `1` | `prion-integrated:intersection:gene_count` |
| `prion-integrated:intersection:crispra_symbols` | `0` | `prion-integrated:intersection:crispra_symbols` |

## Limites e licença

- Este finding registra uma **interseção nominal**, não uma integração plena: não há score composto, e o único match (PRNP) é tautológico.
- Números de outros estudos são citados pelo `number_id` de origem (`cites` no card); nenhum número novo foi criado.
- Replica estatística e expressão não são validação experimental; nada aqui é conselho clínico.
- Sem dados de paciente; sem payload restrito.

## Próximo passo

- Concluir C (fine-mapping conjunto) antes de tratar qualquer locus como alvo prioritário.
- B2 concluído: `crispra-2026` e `cad5-ko` extraídos como metadata-only, com licença e citação; interseção nominal registrada.
- Abrir B3: decidir se vale verificar a licença do depósito de dados do `crispra-2026` (muda 0 → 531 símbolos) e se vale pedir o suplemento do `cad5-ko` (completa os 15 GPI).
- Não chamar a interseção de validação experimental.
