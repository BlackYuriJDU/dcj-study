# dcj-study — independent reanalysis of public sCJD data

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.22164909.svg)](https://doi.org/10.5281/zenodo.22164909)
[![CI](https://github.com/BlackYuriJDU/dcj-study/actions/workflows/ci.yml/badge.svg)](https://github.com/BlackYuriJDU/dcj-study/actions/workflows/ci.yml)
[![License: MIT](https://img.shields.io/badge/license-MIT-blue.svg)](LICENSE)

> **Sporadic Creutzfeldt–Jakob disease (sCJD).** An auditable reanalysis of the public GWAS GCST90001389, brain expression GSE160208 and blood miRNA GSE140069. Public, anonymised data only; no new patients.

**Independent researcher:** Arthur Araújo da Silva · Brazil · [GitHub](https://github.com/BlackYuriJDU)

> **Review pending.** The §4.7 correction (STX6 colocalization) was verified by three implementations, but human review by a statistical geneticist is still pending.

---

## What this repository is — and is not

| It is | It is not |
|---|---|
| An independent verification of already-deposited public data | A study with patients, new samples or identifiable data |
| Code, reports and tests that recompute every headline number | Clinical advice, diagnosis or a treatment recommendation |
| A reproduction of published findings, with declared limits | A novel discovery or a peer-reviewed paper |
| A public record of a correction of our own error | A claim of causality or mediation |

## Result in 30 seconds

| Result | Value |
|---|---|
| GWAS variants analysed | 6,314,492 (0 malformed) |
| Published loci reproduced | 3/3 — PRNP (p = 1.62×10⁻¹⁵), GAL3ST1 (6.18×10⁻¹⁰), STX6 (7.51×10⁻⁹) |
| Genomic inflation (λGC) | 1.0587; MAF-stratum gradient 0.0156 |
| STX6 fine-mapping (lead-cluster mass, r² ≥ 0.8) | 90.5% (ALL and EUR panels) |
| STX6 × brain eQTL colocalization (5 cohorts; 2,156 samples) | **PP.H4 = 0.98** with default `coloc` priors; 0.83 with p12 = 1e-6 |
| Brain expression (GSE160208) | 441 of 742 estimable genes at FDR < 0.05 |
| Blood miRNA (GSE140069) | 89 → 1 significant after adjustment for age, sex and RIN |
| Tests | 195, none skipped in CI; every headline result has a reproducibility test, with an independent reference where declared |

> **Read with:** [`preprint/manuscrito_preprint.md`](preprint/manuscrito_preprint.md) (v0.5) and [`CORRECOES.md`](CORRECOES.md), which lists every number that changed from v0.4 to v0.5.

## The November 2026 correction

v0.4 stated that the STX6 signal did **not** colocalize with the brain STX6 eQTL (H3 ≈ 0.995). That statement was wrong and came from a formula error in our own code. Corrected and checked variant by variant against `coloc.abf` 5.2.3, the analysis gives **PP.H4 = 0.98** (0.83 with p12 = 10⁻⁶), under a single-causal-variant model. This **reproduces** work already published by Jones et al. (2020) and Küçükali et al. (2025); it is not mediation and not novel. The full record is in [`CORRECOES.md`](CORRECOES.md).

**Colocalization is not mediation.** The result supports a shared causal variant under a model; it does not show that STX6 expression lies on the causal path to disease.

## Reproduce it

Requirements: Python 3.12+ and ~1 GB of free space.

```bash
git clone https://github.com/BlackYuriJDU/dcj-study.git
cd dcj-study
python3 -m venv .venv
source .venv/bin/activate          # Windows: .venv\Scripts\activate
pip install -r requirements.txt

python -m pytest tests/ -q -rs     # full suite; no test may be skipped
make dados-gwas                    # downloads the GWAS (188 MB) and checks its MD5
python pipeline/scripts/qc_gwas_gcst90001389.py
python pipeline/scripts/analise_gse160208.py
python pipeline/scripts/analise_gse140069.py
python pipeline/scripts/gera_figuras.py
```

The statistical core (`pipeline/lib/`) uses the standard library only. The packages in `requirements.txt` are needed to read the spreadsheet, draw figures/build the PDF, query the eQTL Catalogue and run the tests. The full GWAS is not versioned; the script downloads it and verifies the MD5.

## Repository map

| Path | Contents |
|---|---|
| `preprint/` | English manuscript (v0.5) and PDF |
| `pipeline/lib/` | Statistical core: colocalization, harmonisation, OLS, GWAS/eQTL access |
| `pipeline/scripts/` | Analysis, QC, figure and PDF scripts |
| `pipeline/reports/` | Reports with every intermediate number and figures |
| `pipeline/data/` | Small derived data, provenance and checksums (see `pipeline/data/README.md`) |
| `tests/` | Tests that recompute the headline results |
| `corpus/` | Evidence layer: studies, claims, evidence, numbers and release manifest |
| `research/` | State of the art, dataset catalogue and literature review |
| `auditoria/` | Dossier and progress of the November 2026 audit |
| `CORRECOES.md` | v0.4 → v0.5 corrections, with before/after values |
| `CITATION.cff` | Citation metadata |
| `LICENSE` | Code and documentation licence |

## Data and availability

- **GWAS:** GCST90001389 (GWAS Catalog; 6,314,492 variants, GRCh37). Downloaded by `pipeline/scripts/obter_gwas.py`; MD5 `071790d80ccae0b41adabc7e0eefbf53`.
- **Brain expression:** GSE160208 (GEO; 47 samples, 800-gene NanoString panel).
- **Blood miRNA:** GSE140069 (GEO; 57 cases, 48 controls).
- **eQTL:** eQTL Catalogue release 8 (GTEx v10 DLPFC/cerebellum, CommonMind, ROSMAP, BrainSeq), with SHA-256 in `pipeline/data/proveniencia_qtl.tsv`.
- **LD:** 1000 Genomes phase 3, via Ensembl REST.
- No controlled or identifiable data. No new patients.

## Citation and licence

- **Citation:** use [`CITATION.cff`](CITATION.cff). The current DOI is the clean record `10.5281/zenodo.23173672` (v0.4); v0.5 will receive a new DOI on release. **Do not cite** the older record from before the privacy cleanup (see `CORRECOES.md`).
- **Licence:** MIT for code and documentation (`LICENSE`). Text and reports may be reused with attribution.

## Limitations

- Summary statistics only: no joint fine-mapping with genotypes; inference is at the haplotype level.
- Colocalization assumes at most one causal variant per trait and does not model LD; PP.H4 is sensitive to p12.
- The eQTL data are adult bulk tissue (DLPFC/cerebellum), which approximates — but does not reproduce — the tissue affected in sCJD.
- Single-author study, not peer-reviewed as of this README.
- No clinical claim. For medical decisions, consult a neurologist.

## Scope and ethics

This repository publishes **computational research on sCJD only**, using public, anonymised data. It contains no patient data or clinical material. Informational content is not a substitute for medical evaluation. In Brazil, CJD is a notifiable disease.

## Contact

- Issues: <https://github.com/BlackYuriJDU/dcj-study/issues>
- GitHub: <https://github.com/BlackYuriJDU>
- ORCID: to be added
