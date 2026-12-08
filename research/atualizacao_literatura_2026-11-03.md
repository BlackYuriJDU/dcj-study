# Atualização de literatura — DCJ/príons · 2026 (consulta em 2026-11-03)

> Complementa `estado_da_arte_dcj.md` (cobertura 2024–2025). Protocolo: busca multi-fonte (PubMed, ClinicalTrials.gov, Consensus), com limitação declarada abaixo.
> **Limitação declarada**: leituras são **só abstract/metadados**, exceto o paper PMID 42589231 (texto completo parcial, seção 5) e os registros de ensaios. Fontes: PubMed, ClinicalTrials.gov e Consensus (2ª rodada). bioRxiv não tem busca por palavra-chave no conector, então preprints entraram só via Consensus. Europe PMC/OpenAlex não consultados.

## Sub-questões e buscas
| # | Sub-questão | Fonte | Query (resumo) |
|---|---|---|---|
| 1 | Redução de PrP / terapias em estudo | ClinicalTrials.gov | condition: prion disease OR Creutzfeldt-Jakob; status ativos (11 resultados) |
| 2 | Segurança/mecanismo de ASOs | PubMed | (CJD OR prion) AND (antisense OR PRNP lowering OR siRNA OR therapy), ≥2025 |
| 3 | Diagnóstico e biomarcadores | PubMed | CJD AND (RT-QuIC OR biomarker OR neurofilament OR blood), ≥2025 |
| 4 | Ômicas/genética/neuroinflamação em sCJD | PubMed | sCJD AND (transcriptome OR GWAS OR microRNA OR neuroinflammation), ≥2025 |

A busca 2 foi ampla demais ("therapy"): 5.903 resultados, maioria irrelevante; só os itens listados abaixo foram retidos.

## 1. Ensaios de redução do alvo PrP (ClinicalTrials.gov, acesso 2026-11-03)
| NCT | Intervenção | Fase | Status | n | Obs. |
|---|---|---|---|---|---|
| NCT06153966 | ION717 (ASO, Ionis) | 1/2a | Ativo, sem recrutar | 85 | conclusão primária prevista 2027-04 no registro. n=85 no registro; os 56 do estado da arte são os matriculados em 2024 nos Regimes 1–2 (o texto de abertura do estado da arte já registrava a reabertura de mar/2026; só o resumo estava desatualizado, corrigido em 03/11/2026) |
| NCT07444580 | PrP-siRNA (Broad) | 1 | Recrutando desde 2026-05 | 45 | inclui sintomáticos e pré-sintomáticos de risco genético |
| **NCT07832370** | **ALN-6457 (Regeneron)** | 1/2 | Ainda não recrutando; início previsto 2026-10-23 | 60 | **novo — não consta no estado da arte anterior** |
| NCT07482085 | Efavirenz (Xuanwu, Pequim) | 3 | Recrutando desde 2026-04 | 246 | randomizado, placebo |

Observacionais relevantes: PROSPECT (NCT07732608, n=2000, risco genético, desde 2026-08), OBSERVE/MGH (NCT05124392), coorte pré-clínica de CJD genética em Tel Aviv (NCT05746715), CLIME-CJD (NCT07589283). Nenhum tem resultado de eficácia publicado nos registros consultados.

## 2. Segurança de ASOs
- **PMID 42856037** (Nucleic Acid Ther, 2026-10, só abstract): em camundongos infectados em estágio tardio, alguns ASOs gapmer intratecais causam toxicidade subaguda fatal, **dependente do composto e do estágio**, não prevista por testes em animais sãos; assinatura transcriptômica com queda de genes astrocitários. Conclusão dos autores: interação ASO × doença em doses altas, não exacerbação da doença. *Implicação*: é um dado de camundongo; não se extrapola a ION717 sem dados humanos.

## 3. Diagnóstico e biomarcadores
- **RT-QuIC quantitativo** (PMID 42968878, BMJ Neurol Open, 2026-10): 584 sCJD vs 226 não-CJD, centro único retrospectivo; probabilidade de poço positivo 0,841 vs 0,025; distribuição sem diferença por códon 129. Propõe controle de qualidade intralaboratorial e probabilidade posterior de doença.
- **EP-QuIC** (PMID 42925382, 2026-10): variante com ThermoMixer, positividade em cérebro de sCJD em 2–6 h; "100% sensibilidade e especificidade" no LCR — **amostra pequena e não informada no abstract; não generalizar**.
- **NfL/p-tau217 plasmático** (PMID 42441927, Neurology 2026-07, Classe II): n=278 (204 príons, 33 DA); p-tau217 e p-tau181 **não** distinguem príon de DA (AUC 0,61/0,55); NfL/p-tau217 AUC 0,996 (validação independente 0,986, n=67). Risco: diagnosticar DA por um único p-tau217 pode classificar errado um príon.
- **PrP em plasma/LCR** (PMID 42699553, Brain Commun 2026-08): n=136 plasmas/84 LCR; PrP plasmática reduzida em sCJD (p=0,043), E200K e D178N; relevante como readout farmacodinâmico para terapias de redução de PrP. Efeito em sCJD é fraco; os próprios autores chamam de "puzzling".
- Relatos de caso (sem peso para generalização, n=1): variante Heidenhain com RT-QuIC precoce (41894154), sCJD com fenótipo OMAS-Plus (42768708), sCJD inicialmente diagnosticada como AVC (42964044), DCJ iatrogênica por dura-máter com placas (41762037), VPSPr em proteinopatia complexa (42953028).

## 4. Ômicas, mecanismo e neuroinflamação
- **PMID 42589231** (Int J Mol Sci, 2026-07): análise cross-ômica comparativa de **4 datasets públicos de sCJD** (mRNA, miRNA, metilação). Sobreposição gênica limitada; **sem sobreposição de conjuntos GO-BP sob FDR**; só sinais exploratórios em limiar nominal. **Muito próximo do escopo do dcj-study** (GSE160208/GSE140069) — verificar se usa os mesmos datasets e comparar conclusões antes de citar originalidade.
- **PMID 41945998** (Redox Biol, 2026-04): ferroptose (queda de GPX4, peroxidação lipídica) em cérebro de sCJD, modelo ME7 e células; usa GSE124571. Associação, não causalidade comprovada em humanos.
- **PMID 41623402** (BMJ Neurol Open, 2026-01): PET 18F-DPA-714 mostra neuroinflamação precoce e ampla — **relato de caso (n=1)**; coerente com a assinatura inflamatória de GSE160208, mas não a confirma.

## 5. Aprofundamento (2ª rodada: Consensus, texto completo, detalhes de registro)
**Consensus (busca semântica, só abstracts):**
- **siRNA divalente 2439-s4** (Gentile et al., Nucleic Acids Res 2026; preprint bioRxiv anterior): em camundongos transgênicos com PRNP humano, 348 µg reduziu PrP cerebral a 17% residual em 30 dias; toxicologia GLP sem achados limitantes; FDA liberou IND. Compatível com o ensaio do Broad (NCT07444580), mas **o vínculo entre a molécula e o ensaio não é afirmado nos abstracts lidos — confirmar**. Dado pré-clínico.
- **Base editing in vivo** (An et al., Nat Med 2025): ~50–63% de redução de PrP e +52% de sobrevida em camundongos com PRNP humano; sem edições off-target relevantes detectadas nos modelos. Camundongo.
- **Zinc-finger repressors** (Chou et al., bioRxiv 2025, **preprint, não revisado**): repressão de PRNP em 35 regiões cerebrais de macaco com dose IV única.
- **Small molecule de splicing (CP3, derivado de risdiplam)** (Liu et al., bioRxiv 2026, **preprint**): ~70% de redução de PrP em células; em camundongos só em coadministração com PTC258.
- Revisões narrativas 2026 (Zhu et al., Front Neurosci; Dimopoulos et al., Neuroscience; Nikolić et al., Expert Opin Drug Discov) concordam: **sem eficácia clínica demonstrada**; gargalos são diagnóstico precoce, entrega e biomarcadores (PrP e NfL em LCR).
- Segunda busca do Consensus (genética/transcriptoma de sCJD) falhou por rate limit; **não refeita**.

**Registro de ensaios (detalhe):**
- **ION717 (NCT06153966):** o registro atual lista n=85 e um **"Regimen 3" aberto** além dos Regimes 1–2 cegos; isso explica plausivelmente a diferença com o n=56 (inferência minha, não declarada no registro). Atenção: a nota de 26/08 do repo fala em "~20 vagas" no Regimen 3, o que somado a 56 não dá 85; a diferença não está explicada. Desfecho primário: eventos adversos até a semana 33; PrP no LCR é secundário. Conclusão primária 2027-04, término 2030-08. 13 centros (EUA, Austrália, Canadá, França, Alemanha, Israel, Itália, Japão, Espanha); **nenhum no Brasil/América Latina**. Sem resultados publicados.
- **ALN-6457 (NCT07832370):** aberto, inclui **sCJD e DCJ genética**, IMC <35; **NfL plasmático é desfecho primário** (junto com eventos adversos), PrP no LCR secundário, sobrevida em 52 semanas secundária. Sem locais listados ainda.

**Paper cross-ômico (PMID 42589231, texto completo em PMC13465255; li as seções de mRNA e miRNA, não li metilação, rede nem discussão):**
- Datasets usados: GSE124571 e GSE214373 (mRNA, cérebro/córtex frontal pós-morte), **GSE140069 (miRNA)** e GSE156994 (metilação).
- **Sobreposição com o dcj-study:** apenas GSE140069. **GSE160208, o dataset principal do projeto, não aparece** no paper. Logo o paper não duplica a análise de mRNA do projeto, mas sim a de miRNA.
- Resultados: mRNA com 398 sondas significativas por FDR no descoberta e 152 IDs no validação; sobreposição nominal de 68 super e 89 sub-expressos. miRNA: viés forte de sub-expressão (descoberta 87/89, validação 120/130 nominais); 41 miRNAs sub-expressos compartilhados.
- **Cautela de leitura:** o abstract (FDR-controlado) e o texto tratam a convergência como exploratória. A coluna de miRNA do paper usa GSE140069 como "descoberta e validação internas", provavelmente por divisão da própria coorte — confirmar no texto. Direção ↓ concorda com o que o projeto reporta para GSE140069 (84 sig. brutos → 1 após ajuste por idade/sexo/RIN); **o paper não menciona ajuste por RIN no que li**, o que merece comparação.

## Contradições / pontos de atenção
| A diz | B diz | Avaliação |
|---|---|---|
| Estado da arte do projeto: ION717 com 56 pacientes | Registro atual: n=85 com Regimen 3 aberto | Provável expansão do desenho; histórico de versões do NCT ainda não consultado |
| EP-QuIC: 100%/100% no LCR | RT-QuIC: θ+ de 0,84 por poço em sCJD | Métricas diferentes (amostra vs poço); não comparáveis |
| p-tau217 elevado sugere DA | p-tau217 também sobe em príons | Resolvido pelo estudo Classe II; usar NfL/p-tau217 |

## Lacunas
- Nenhum resultado de eficácia de redução de PrP em humanos.
- Sem leitura de texto completo; sem segunda fonte independente nem preprints (bioRxiv/medRxiv) ainda.
- Pouca coisa de GWAS/genética de risco de sCJD retornada; sub-questão não esgotada.

## Ações sugeridas ao projeto
1. (Aplicado em 03/11/2026) ALN-6457 e n=85 do ION717 acrescentados em `estado_da_arte_dcj.md`. `verificacao_ensaios_ion717_prism_2026-08-26.md` já estava consistente e não foi alterado.
2. Terminar a leitura de PMID 42589231 (metilação, discussão) e comparar o miRNA com `corpus/claims/gse140069.md`, em especial o ajuste por RIN.
3. Conferir se NfL/p-tau217 (42441927) se liga à claim `nfl-mde`.

## Bibliografia (PMID · DOI)
42856037 · 10.1177/21593337261494829 | 42968878 · 10.1136/bmjno-2026-001863 | 42925382 · 10.1007/s10096-026-05706-y | 42441927 · 10.1212/WNL.0000000000214712 | 42699553 · 10.1093/braincomms/fcag321 | 42589231 · 10.3390/ijms27156560 | 41945998 · 10.1016/j.redox.2026.104155 | 41623402 · 10.1136/bmjno-2025-001465 | 41894154 · 10.1080/19336896.2026.2645322 | 42768708 · 10.1080/19336896.2026.2729488 | 42964044 · 10.3389/fncel.2026.1938627 | 41762037 · 10.1080/19336896.2026.2635298 | 42953028 · 10.3389/fnins.2026.1950078
Ensaios: NCT06153966, NCT07444580, NCT07832370, NCT07482085, NCT07732608, NCT05124392, NCT05746715, NCT07589283 (ClinicalTrials.gov, acesso 2026-11-03).
