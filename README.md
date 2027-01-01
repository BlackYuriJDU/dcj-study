# dcj-study — independent reanalysis of public sCJD data

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.22164909.svg)](https://doi.org/10.5281/zenodo.22164909)
[![CI](https://github.com/BlackYuriJDU/dcj-study/actions/workflows/ci.yml/badge.svg)](https://github.com/BlackYuriJDU/dcj-study/actions/workflows/ci.yml)
[![Python: 3.13](https://img.shields.io/static/v1?label=Python&message=3.13&color=007ec6&labelColor=555)](requirements.txt)
[![R: 4.5 · coloc · susieR](https://img.shields.io/static/v1?label=R&message=4.5%20%C2%B7%20coloc%20%C2%B7%20susieR&color=276dc3&labelColor=555)](.github/workflows/oraculo-r.yml)
[![Platform: Linux · GitHub Actions](https://img.shields.io/static/v1?label=Platform&message=Linux%20%C2%B7%20GitHub%20Actions&color=fe7d37&labelColor=555)](.github/workflows/ci.yml)
[![License: MIT](https://img.shields.io/static/v1?label=License&message=MIT&color=4c1&labelColor=555)](LICENSE)
[![Bioinformatics: Statistical genetics](https://img.shields.io/static/v1?label=Bioinformatics&message=Statistical%20genetics&color=4c1&labelColor=555)](docs/en/scientists.md)
[![Data: public only](https://img.shields.io/static/v1?label=Data&message=public%20only&color=4c1&labelColor=555)](docs/en/scientists.md)
[![Reproducible: Yes](https://img.shields.io/static/v1?label=Reproducible&message=Yes&color=4c1&labelColor=555)](docs/en/developers.md)

**English** · [Português (Brasil)](README.pt-BR.md) · [Español](README.es.md)

> **Sporadic Creutzfeldt–Jakob disease (sCJD)** is a rare, fatal brain disease. This repository re-checks, from scratch and in the open, three public datasets about it: the largest genetic study (GWAS GCST90001389), a brain expression study (GSE160208) and a blood microRNA study (GSE140069). Public, anonymised data only; no new patients.

**Author:** Arthur Araújo da Silva · Independent Researcher · Brazil · [GitHub](https://github.com/BlackYuriJDU) · [ORCID](https://orcid.org/0009-0002-6850-5120)

> **Status.** Preprint draft v0.5, not peer-reviewed. The STX6 colocalization correction (§4.6) was verified by three implementations; review by a statistical geneticist is still pending ([issue #5](https://github.com/BlackYuriJDU/dcj-study/issues/5)).

> **Use of AI.** Most code and text were written with AI assistance (Claude, Anthropic) under the author's direction. Results are checked against R, SciPy and statsmodels in the test suite, and ten analyses were re-implemented blind by a second AI system ([`verificacao/`](verificacao/)). That is a reproducibility check, not human review.

**Start here:** [Findings at a glance](FINDINGS.md) · [Reviewer guide](REVIEW.md) · [Open questions](OPEN_QUESTIONS.md) · [How to contribute](CONTRIBUTING.md)

---

## Choose your path

| You are… | Read this | What you get |
|---|---|---|
| A curious visitor, no science background | [Guest guide](docs/en/guests.md) | The story in plain words, no jargon |
| A scientist or reviewer | [Scientific guide](docs/en/scientists.md) | Data, methods, priors, sensitivity, limits |
| A developer or engineer | [Developer guide](docs/en/developers.md) | The pipeline as code: architecture, tests, gates |

The same three guides exist in [Português](docs/pt-BR/) and [Español](docs/es/).

## Result in 30 seconds

| Result | Value |
|---|---|
| GWAS variants analysed | 6,314,492 (0 malformed) |
| Published loci reproduced | 3/3 — PRNP (p = 1.62×10⁻¹⁵), GAL3ST1 (6.18×10⁻¹⁰), STX6 (7.51×10⁻⁹) |
| Genomic inflation (λGC) | 1.0587; MAF-stratum gradient 0.0156 |
| STX6 fine-mapping (lead-cluster mass, r² ≥ 0.8) | 98.1% (ALL and EUR panels) |
| STX6 × brain eQTL colocalization (5 cohorts; 2,009 samples) | **PP.H4 = 0.98** with default `coloc` priors; 0.83 with p12 = 1e-6 |
| Brain expression (GSE160208) | 441 of 742 estimable genes at FDR < 0.05 |
| Blood miRNA (GSE140069) | 89 → 1 significant after adjustment for age, sex and RIN |
| Tests | 718 core (census tests in `research/censo/` counted apart), none skipped in CI |

**Colocalization is not mediation.** PP.H4 = 0.98 supports one causal variant shared by sCJD risk and STX6 expression, under a single-causal-variant model. It does not show that STX6 expression causes the disease, and it reproduces — it does not discover — what Jones et al. (2020) and Küçükali et al. (2025) published.

## The November 2026 correction

v0.4 said the STX6 signal did **not** colocalize with brain STX6 expression (H3 ≈ 0.995). That was wrong, and the error was in our own code: the H4 term was multiplied by p1·p2·p12 instead of p12. Fixed and checked variant by variant against R `coloc.abf` 5.2.3, the answer is PP.H4 = 0.98. Every number that changed is listed, before and after, in [`CORRECOES.md`](CORRECOES.md). The repository keeps the error on record on purpose.

## Wave 2 (December 2026, exploratory)

New analyses after v0.5, not yet in the preprint. Each one was re-run blind by an independent second analysis, which reproduced the numbers, except these parts of the STX6 row, whose blind re-runs are still pending: the 24-setting SuSiE grid and the power simulations for the Fairfax and Nedelec datasets, and everything done with the second probe. The probe check and the Kim-Hellmuth replication were re-run blind and matched ([`verificacao/07`](verificacao/07-stx6-kim-hellmuth/)).

| Question | Answer | Report |
|---|---|---|
| Is the PRNP signal anything beyond codon 129? | No detectable second signal: the whole locus fits a genotype-only codon-129 model (second free SNP, empirical p = 0.78) | [`research/onda2_prnp`](research/onda2_prnp/RELATORIO.md) |
| Does the PRNP–eQTL colocalization in peripheral tissues mean expression mediates risk? | No: there the PRNP eQTL is the codon-129 haplotype itself; codon 129 is not a PRNP eQTL in brain | same |
| Does more cerebellar PRNP expression (variant independent of codon 129) raise risk? | No evidence of an increase: OR 0.93–0.94 per SD, p 0.07–0.11 after conditioning on codon 129. Hypothesis, not a finding. The variant also lowers neighbouring genes (SLC23A2, RASSF2, PRND), so the OR cannot be read as an effect of PRNP expression ([report](research/onda3_prnp_vizinhos/RELATORIO.md)) | same |
| Does the STX6 risk signal colocalize with STX6 expression in myeloid cells? | Not at rest (7 datasets, PP.H4 ≤ 0.14). Single-signal coloc suggested yes in **stimulated** monocytes and macrophages (two studies), with the risk allele **lowering** STX6, the opposite of brain. Allowing several signals per trait (SuSiE), only LPS-stimulated monocytes (one study) still colocalize (PP.H4 0.96), in all 24 SuSiE settings tested ([note](research/onda2_stx6/nota/NOTA.md)). That depends on the microarray probe: with the second STX6 probe, LPS 2 h does not pass in 6 of the 24 settings and IFNγ 24 h passes in all. In an independent monocyte study (Kim-Hellmuth 2017, n 134) the risk allele also lowers STX6 after LPS (z −2.64; the files do not state the allele coding, and the eQTL Catalogue version of the same data confirms the direction), but colocalization is unresolved there (no credible set; power 0.43, fixed before reading the data). Conditional analysis suggests a transient response eQTL: once the resting signal is removed, no effect of the lead is detected at rest, there is a clear effect after 2 h of LPS, and a smaller one (not distinguishable from zero) at 24 h (post hoc; the unconditioned test with a rule fixed in advance is inconclusive, and the second probe does not support it). With a plan fixed before the data, the direction replicates in iPSC macrophages after 6 h of LPS (n 188, z −3.74), but colocalization is again unresolved (PP.H4 0.77) ([report](research/onda3_stx6_r8/RELATORIO.md)) | [`research/onda2_stx6`](research/onda2_stx6/RELATORIO.md) |

The stimulated-cell analysis was chosen after seeing Open Targets, so it is exploratory; colocalization is not mediation.

## Can genetics pick who to protect? (December 2026, not yet blind-checked)

A feasibility calculation, not a biological finding. With the known common loci (PRNP codon 129, STX6, GAL3ST1), the 1% of people at highest genetic risk have only about 2 times the average risk of sCJD (3 times in the most generous scenario; AUC 0.63). A 5-year prevention trial recruited by genotype would need more than a million participants even if the intervention halved risk. Within the modeled loci, prevention in sCJD therefore depends on a preclinical biomarker or a very safe intervention. These loci do not bound the effect of common SNPs not yet discovered; a follow-up does. Even a perfect score from every common SNP would leave about 195,000 participants in that 5-year trial under the most favourable of its four planned estimates (97,000 over 10 years, ignoring deaths from other causes). In the same analysis we recover the published SNP heritability (0.26) only by assuming no confounding: with a free LD score intercept it is 0.04 (SE 0.04). The authors' own LDSC run gives 0.18 without stating the intercept, and public data cannot settle the difference. That 0.26 is on the observed scale is our inference: the source paper does not state it ([report](research/teto_herdabilidade/RELATORIO.md), in Portuguese, not blind-checked). Report: [`research/teto_prevencao`](research/teto_prevencao/RELATORIO.en.md) (in [Portuguese](research/teto_prevencao/RELATORIO.md)).

## Do biobanks already hold blood from sCJD cases shortly before onset? (December 2026, blind-checked)

A feasibility calculation fixed in advance ([plan](research/poder_preclinico/PLANO.md)). UK Biobank and China Kadoorie Biobank together (about 1 million people with stored blood) are expected to hold only about 6 sCJD cases sampled within 2 years before onset (about 17 within 5 years), using generous assumptions. The model's prediction for UK Biobank (43 sCJD deaths by August 2024) matches the 52 deaths from any form of CJD that the biobank lists. The 2-year window is well below the pre-set threshold of 20 cases (the 5-year window is borderline: 21 in the worst case), so under that rule this analysis moves from these two biobanks to collaboration in a multi-biobank consortium. This counts cases; it is not a power calculation for any specific biomarker, and the useful window in blood is unknown. An independent blind re-implementation matched every number ([`verificacao/09-poder-preclinico`](verificacao/09-poder-preclinico/)); it also pointed out that if a blood signal appeared 10 years before onset, the two biobanks would hold about 40.7 cases and the conclusion would no longer hold. A group at UCL already studies the UK Biobank sCJD deaths. Report: [`research/poder_preclinico`](research/poder_preclinico/RELATORIO.md) (in Portuguese).

## Reproduce it

Python 3.12+ and about 1 GB of disk.

```bash
git clone https://github.com/BlackYuriJDU/dcj-study.git && cd dcj-study
make install                 # .venv + pinned requirements.txt
make test                    # 718 tests + census tests; CI fails if any is skipped
make dados-gwas              # downloads the GWAS (188 MB) and checks its MD5
make relatorios-offline      # brain + blood analyses, no network needed
make relatorios-gwas         # GWAS QC and colocalization
```

Details, including the network-dependent steps, are in the [developer guide](docs/en/developers.md).

## What this project demonstrates

For anyone evaluating the work, not only the biology:

- **Reproducibility as a contract.** Every headline number is recomputed by a test; a fail-closed evidence ledger (`corpus/`) ties each claim to a file, a line and a SHA-256.
- **Statistics from first principles.** The statistical core (`pipeline/lib/`) is standard-library Python, cross-checked against R `coloc`, SciPy and statsmodels.
- **Public self-correction.** A wrong published conclusion was found, fixed, re-verified and documented instead of quietly replaced.
- **Honest scope.** Every result states what it does not show.

## Repository map

| Path | Contents |
|---|---|
| `preprint/` | Manuscript (v0.5, English) and PDF |
| `pipeline/lib/` | Statistical core: colocalization, harmonisation, OLS, GWAS/eQTL access |
| `pipeline/scripts/` | Analysis, QC, figure and PDF scripts |
| `pipeline/reports/` | Reports with every intermediate number, and figures |
| `pipeline/data/` | Small derived data, provenance and checksums |
| `tests/` | Tests that recompute the headline results |
| `corpus/` | Evidence ledger: studies, claims, evidence, numbers, release manifest |
| `docs/` | The three reader guides, in three languages |
| `research/` | State of the art, literature notes and wave 2 analyses (`onda2_*`) |
| `auditoria/` | Dossier of the November 2026 audit |
| `CORRECOES.md` | v0.4 → v0.5 corrections with before/after values |

## Data

- **GWAS:** GCST90001389 (GWAS Catalog; 4,110 cases / 13,569 controls; 6,314,492 variants; GRCh37). MD5 `071790d80ccae0b41adabc7e0eefbf53`.
- **Brain expression:** GSE160208 (GEO; 47 samples; 800-gene NanoString panel).
- **Blood miRNA:** GSE140069 (GEO; 57 cases, 48 controls).
- **eQTL:** eQTL Catalogue release 8 (GTEx DLPFC/cerebellum — release-7 GTEx v8 files, see `relatorio_conferencia_n_qtl_gwas.md` —, CommonMind, ROSMAP, BrainSeq), SHA-256 in `pipeline/data/proveniencia_qtl.tsv`.
- **LD:** 1000 Genomes phase 3, via Ensembl REST.

## Citation, licence, ethics

- **Cite** via [`CITATION.cff`](CITATION.cff). The concept DOI [10.5281/zenodo.22164909](https://doi.org/10.5281/zenodo.22164909) always resolves to the latest version; the version DOI of v0.5.4 is [10.5281/zenodo.25620067](https://doi.org/10.5281/zenodo.25620067).
- **Licence:** MIT for code and documentation ([`LICENSE`](LICENSE)).
- **Ethics:** computational research on public, anonymised data only. Nothing here is medical advice; for medical decisions, see a neurologist.

## Contact

[Issues](https://github.com/BlackYuriJDU/dcj-study/issues) · [GitHub](https://github.com/BlackYuriJDU)
