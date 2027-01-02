# `research/` — analyses beyond the preprint

**English** · [Português](#português)

Each folder below is one analysis, with its own scripts, data and report. Almost all reports are in Portuguese; the summaries in the main [`README.md`](../README.md) and [`FINDINGS.md`](../FINDINGS.md) are in English. A translation of any report is a welcome contribution ([`CONTRIBUTING.md`](../CONTRIBUTING.md)).

This page only points to the reports. It quotes no result: the numbers live in each report, where tests check them.

What comes next, and why each arm is worth it: [`programa/PROGRAMA.md`](programa/PROGRAMA.md). It is a work order, not a pre-registration; each arm still freezes its own plan before the data.

## Analyses

| Folder | Question | Start with | Blind re-run |
|---|---|---|---|
| [`onda2_prnp/`](onda2_prnp/) | Is the PRNP signal anything beyond codon 129? | [`RELATORIO.md`](onda2_prnp/RELATORIO.md) | [`verificacao/01`](../verificacao/01-prnp/) |
| [`onda2_stx6/`](onda2_stx6/) | Does the STX6 risk signal colocalize with STX6 expression in resting or stimulated myeloid cells? | [`RELATORIO.md`](onda2_stx6/RELATORIO.md); short note in [`nota/`](onda2_stx6/nota/) | [`verificacao/02`](../verificacao/02-stx6/), [`04`](../verificacao/04-stx6-susie-estimulados/), [`05`](../verificacao/05-stx6-fairfax-condicional/), [`07`](../verificacao/07-stx6-kim-hellmuth/); see the main README for parts still pending |
| [`onda2_stx6_tipos_celulares/`](onda2_stx6_tipos_celulares/) | In which brain cell types does the STX6 signal colocalize? | [`PLANO.md`](onda2_stx6_tipos_celulares/PLANO.md) (fixed before the data), then [`RELATORIO.md`](onda2_stx6_tipos_celulares/RELATORIO.md) | [`verificacao/08`](../verificacao/08-stx6-tipos-celulares/) |
| [`onda3_stx6_r8/`](onda3_stx6_r8/) | Does the myeloid STX6 result hold in other cells and studies (eQTL Catalogue release 8)? | [`PLANO.md`](onda3_stx6_r8/PLANO.md) (fixed before the data), then [`RELATORIO.md`](onda3_stx6_r8/RELATORIO.md) | Not yet |
| [`onda3_prnp_vizinhos/`](onda3_prnp_vizinhos/) | Is the cerebellar PRNP eQTL specific to PRNP? | [`RELATORIO.md`](onda3_prnp_vizinhos/RELATORIO.md) | Not yet |
| [`onda3_codon129_contagens/`](onda3_codon129_contagens/) | Do published codon 129 genotype counts give the same risk concentration? | [`RELATORIO.md`](onda3_codon129_contagens/RELATORIO.md) | Not yet |
| [`comparacao_kucukali_2025/`](comparacao_kucukali_2025/) | Do our fine-mapping and colocalization values match those published by Küçükali 2025? | [`RELATORIO.md`](comparacao_kucukali_2025/RELATORIO.md) | — |
| [`teto_prevencao/`](teto_prevencao/) | Can the known risk loci pick who to protect in a prevention trial? | [`RELATORIO.md`](teto_prevencao/RELATORIO.md) ([English](teto_prevencao/RELATORIO.en.md)) | Not yet |
| [`teto_herdabilidade/`](teto_herdabilidade/) | How much could all common SNPs together predict, and does the published heritability hold? | [`PLANO.md`](teto_herdabilidade/PLANO.md) (fixed before the calculation), then [`RELATORIO.md`](teto_herdabilidade/RELATORIO.md) and [`EMENDAS.md`](teto_herdabilidade/EMENDAS.md) | Not yet |
| [`inflacao_gwas/`](inflacao_gwas/) | Is the inflation of the sCJD GWAS technical, or heritability in low-LD SNPs? | [`PLANO.md`](inflacao_gwas/PLANO.md) (fixed before the result), then [`RELATORIO.md`](inflacao_gwas/RELATORIO.md), [`EMENDAS.md`](inflacao_gwas/EMENDAS.md) and the check against the source paper's appendix, [`APENDICE_JONES2020.md`](inflacao_gwas/APENDICE_JONES2020.md) | Not yet |
| [`inflacao_gwas_rota2/`](inflacao_gwas_rota2/) | Same question, second analysis run in parallel with another calibration | [`PLANO.md`](inflacao_gwas_rota2/PLANO.md) (fixed before the main test), then [`RELATORIO.md`](inflacao_gwas_rota2/RELATORIO.md) and [`EMENDAS.md`](inflacao_gwas_rota2/EMENDAS.md) | Not yet |
| [`poder_preclinico/`](poder_preclinico/) | Do biobanks already hold blood from sCJD cases shortly before onset? | [`PLANO.md`](poder_preclinico/PLANO.md) (fixed before the calculation), then [`RELATORIO.md`](poder_preclinico/RELATORIO.md) | [`verificacao/09`](../verificacao/09-poder-preclinico/) |
| [`sulfatideo_gal3st1/`](sulfatideo_gal3st1/) | Is the GAL3ST1 risk signal the same signal that moves blood sulfatide? | [`PRE_REGISTRO.md`](sulfatideo_gal3st1/PRE_REGISTRO.md), then [`RELATORIO.md`](sulfatideo_gal3st1/RELATORIO.md) and [`EMENDAS.md`](sulfatideo_gal3st1/EMENDAS.md) | [`verificacao/10`](../verificacao/10-sulfatideo-gal3st1/): prepared, not yet run |
| [`pleiotropia_neuro/`](pleiotropia_neuro/) | Does sCJD share risk loci with six other neurodegenerative diseases? (null result) | [`PRE_REGISTRO.md`](pleiotropia_neuro/PRE_REGISTRO.md), then [`RELATORIO.md`](pleiotropia_neuro/RELATORIO.md) | Not yet |
| [`comparacao_ssri_m/`](comparacao_ssri_m/) | Why does another public analysis of GSE124571 list more genes than the census? | [`RELATORIO.md`](comparacao_ssri_m/RELATORIO.md) | — |
| [`censo/`](censo/) | Public sCJD census: inventory, triage and pre-registered reanalysis of public datasets | [`README.md`](censo/README.md), [`PROTOCOLO.md`](censo/PROTOCOLO.md) | Its own protocol and gate |
| [`execucao_onda1_v2.1/`](execucao_onda1_v2.1/) | Wave 1 of the v2.1 plan: STX6 risk direction in sCJD and PSP, and whether the STX6 and GAL3ST1 risk alleles shift brain white matter | [`README.md`](execucao_onda1_v2.1/README.md), then [`RELATORIO.md`](execucao_onda1_v2.1/RELATORIO.md) | — |
| [`teste_covid_aim2/`](teste_covid_aim2/) | Is the sCJD blood methylation signature specific to prion disease? | [`PRE_REGISTRO.md`](teste_covid_aim2/PRE_REGISTRO.md), then [`RELATORIO_COVID.md`](teste_covid_aim2/RELATORIO_COVID.md) | — |
| [`mapa_especificidade/`](mapa_especificidade/) | Specificity map of the same methylation signature across other conditions | [`README.md`](mapa_especificidade/README.md), then [`RELATORIO_MAPA.md`](mapa_especificidade/RELATORIO_MAPA.md) | — |
| [`simulacao_metodos/`](simulacao_metodos/) | With known truth and fully synthetic data, when do our colocalization tools err, and which checks catch the errors we made before? (methods simulation, not a result about sCJD) | [`PLANO.md`](simulacao_metodos/PLANO.md) (fixed before simulating), then [`RELATORIO.md`](simulacao_metodos/RELATORIO.md) ([English](simulacao_metodos/RELATORIO.en.md)) | [`verificacao/11`](../verificacao/11-simulacao-metodos/): prepared, not yet run |
| [`proteina_gal3st1/`](proteina_gal3st1/) | Does the risk signal at each of the three loci share a causal variant with the measured level of that locus's own protein, in cerebrospinal fluid and serum? | [`PRE_REGISTRO.md`](proteina_gal3st1/PRE_REGISTRO.md) (frozen by SHA-256 before the regional data were read, made public with the results), then [`RELATORIO.md`](proteina_gal3st1/RELATORIO.md) and [`EMENDAS.md`](proteina_gal3st1/EMENDAS.md) | Not yet |
| [`pqtl_replicacao/`](pqtl_replicacao/) | Does the GAL3ST1 protein result hold in larger cohorts? (Camada B of the programme; plan only, no cohort file opened yet) | [`PRE_REGISTRO.md`](pqtl_replicacao/PRE_REGISTRO.md), frozen by SHA-256 and **made public before the data**, and [`CONGELAMENTO.md`](pqtl_replicacao/CONGELAMENTO.md) | Not yet |
| [`taxa_base_imagem/`](taxa_base_imagem/) | Paired base rate for colocalization with brain-imaging traits | [`README.md`](taxa_base_imagem/README.md), then [`RELATORIO_TAXA_BASE.md`](taxa_base_imagem/RELATORIO_TAXA_BASE.md) | — |

Folders with a `PRE_REGISTRO.md` or `PLANO.md` fixed the question and the decision rule before the analysis; the SHA-256 next to some of them lets anyone check that the plan was not edited afterwards. Folders without one say in the report which parts are exploratory.

## Literature and dataset notes

These files are background reading, not analyses. They were written at the dates in their names or headers and are not kept up to date.

| File | Contents |
|---|---|
| [`estado_da_arte_dcj.md`](estado_da_arte_dcj.md) | State of the art on CJD (2024–2025 coverage) |
| [`atualizacao_literatura_2026-11-03.md`](atualizacao_literatura_2026-11-03.md) | Literature update, November 2026 |
| [`mega_pesquisa_prion_integrated_2026-11-03.md`](mega_pesquisa_prion_integrated_2026-11-03.md) | Wider literature search, November 2026 |
| [`catalogo_datasets_prionicas_CJD.md`](catalogo_datasets_prionicas_CJD.md) | Catalogue of public datasets on human prion diseases |
| [`datasets_publicos.md`](datasets_publicos.md) | GEO view of the same datasets (the catalogue above is the complete one) |

## Adding a new analysis

Write five lines before downloading any data:

1. The question, and what each possible answer would change.
2. The plausible effect from the literature against the smallest effect the sample can detect. If the second is more than 1.5 times the first, do not run it; a one-page feasibility note is enough.
3. What has already been published, with the search recorded.
4. The destination: exploratory, or meant for a publication.
5. At most two rounds of follow-up after the result.

Open an issue first with the question, the data and the rule that will decide the answer, before looking at the result. Then create a folder here with `scripts/`, the data or the script that downloads it with checksums, and a report that labels each result as reproduction, extension or hypothesis ([`FINDINGS.md`](../FINDINGS.md)). Every number in the report needs a test in [`tests/`](../tests/).

## Português

O que vem a seguir, e por que cada braço vale a pena: [`programa/PROGRAMA.md`](programa/PROGRAMA.md). É ordem de trabalho, não pré-registro; cada braço ainda congela o seu plano antes dos dados.

Cada pasta acima é uma análise, com scripts, dados e relatório próprios; quase todos os relatórios estão em português. Esta página só aponta para eles e não cita resultado: os números ficam nos relatórios, onde os testes os conferem. Os arquivos da segunda tabela são notas de literatura e de datasets, escritas nas datas indicadas e não atualizadas. Para propor uma análise nova, abra antes uma issue com a pergunta, os dados e a regra que vai decidir a resposta. Escreva também, antes de baixar dados: o que cada resposta mudaria; o efeito plausível contra o menor efeito detectável (se este passar de 1,5 vez aquele, não rode); o que já foi publicado; o destino, exploratório ou publicação; e no máximo duas rodadas de qualificação depois do resultado.
