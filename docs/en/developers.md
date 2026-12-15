# Developer guide

**English** · [Português](../pt-BR/desenvolvedores.md) · [Español](../es/desarrolladores.md) · [← back to README](../../README.md) · other guides: [scientists](scientists.md), [guests](guests.md)

This guide translates the science into code: what runs, in what order, how each number is protected, and where to start reading. Code and file names are in Portuguese; this page maps them.

## 1. The project as a system

```text
public data (GWAS Catalog, GEO, eQTL Catalogue, Ensembl REST)
        │  download + checksum (MD5 / SHA-256)
        ▼
pipeline/lib/        pure functions, standard library only
        │  imported by
        ▼
pipeline/scripts/    one script per analysis → writes a Markdown report
        │
        ▼
pipeline/reports/    every intermediate number, human-readable
        │  quoted by
        ▼
preprint/ · README · corpus/   text that cites numbers
        ▲
        │  checked by
tests/ (pytest) + corpus/validation/*.mjs (Node)  ── run in CI on every push
```

The design rule: **a number in prose must be recomputable by code, and a test must fail if they drift apart.**

## 2. Glossary: science → code

| Concept | Code |
|---|---|
| Wakefield approximate Bayes factor | `log_abf(beta, se, w)` in `pipeline/lib/coloc_abf.py` |
| Colocalization posteriors H0…H4 | `combinar(l1, l2, p1, p2, p12)` / `coloc(traco1, traco2, ...)` |
| Default priors | `PRIORS_PADRAO = (1e-4, 1e-4, 1e-5)` |
| Prior sensitivity | `sensibilidade_p12(...)`, `sensibilidade_w(...)` |
| Credible set | `conjunto_credivel(snp_pp, cobertura=0.95)` |
| Allele harmonisation | `casar_com_gwas(...)` in `pipeline/lib/harmoniza.py` |
| Ordinary least squares | `pipeline/lib/ols.py` |
| GWAS / eQTL access with checksums | `pipeline/lib/gwas_fonte.py`, `pipeline/lib/fontes_qtl.py` |

The heart of the colocalization, in full (all in log space to avoid overflow):

```python
def log_abf(beta, se, w):                 # Wakefield (2009)
    v = se * se
    r = w / (w + v)
    z = beta / se
    return 0.5 * (math.log1p(-r) + r * z * z)

def combinar(l1, l2, p1, p2, p12):        # = coloc:::combine.abf
    soma = [a + b for a, b in zip(l1, l2)]
    ls1, ls2, ls12 = logsum(l1), logsum(l2), logsum(soma)
    lh = [0.0,
          math.log(p1) + ls1,
          math.log(p2) + ls2,
          math.log(p1) + math.log(p2) + logdiff(ls1 + ls2, ls12),
          math.log(p12) + ls12]           # p12, NOT p1·p2·p12 (the v0.4 bug)
    den = logsum(lh)
    return [math.exp(x - den) for x in lh]
```

There is exactly one implementation; a test fails if any script defines its own copy.

## 3. Run it

```bash
make install            # python3 -m venv .venv && pip install -r requirements.txt
make test               # pytest tests/ -q -rs  (387 tests + census tests)
make dados-gwas         # obter_gwas.py: 188 MB download, MD5 check
make relatorios-offline # versioned data only, no network
make relatorios-gwas    # needs the GWAS file, no network
make relatorios-rede    # needs the GWAS and network (Ensembl REST, NCBI)
make corpus             # evidence-ledger checks (Node)
make aceite             # external acceptance checks (pipeline/acceptance/registry.json)
```

| Target | Network | Writes |
|---|---|---|
| `relatorios-offline` | no | GSE160208, GSE140069 and brain–blood reports, figures |
| `relatorios-gwas` | no | QC, blind clumping, colocalization (single cohort, meta, sQTL), figures |
| `relatorios-rede` | yes | fine-mapping (ALL and EUR), genome-build offset check, R cross-check |

Pinned dependencies (`requirements.txt`): openpyxl, matplotlib, reportlab, pysam, pytest, numpy, scipy, statsmodels. The statistical core needs none of them; SciPy and statsmodels are reference implementations used by the tests.

## 4. How numbers are protected

1. **Unit tests** check the maths three ways: synthetic cases against explicit enumeration of every causal configuration, an oracle fixture holding the per-variant `SNP.PP.H4` that R `coloc.abf` 5.2.3 returned for the 390 STX6 variants, and numeric anchors from the November 2026 audit.
2. **Reproducibility tests** rerun analyses and compare with the reports.
3. **Text tests** (`tests/test_textos.py`, `tests/test_consistencia_docs.py`) read the manuscript, the READMEs and `CITATION.cff` and fail if a headline number, a DOI or a required caveat disappears — or if a withdrawn claim comes back.
4. **Evidence ledger** (`corpus/`): each claim points to evidence records (`corpus/evidence/evidence.jsonl`) with file, line and SHA-256. `node corpus/validation/validate.mjs` fails closed on any mismatch; `make_release.mjs --check` fails on drift from the release manifest.
5. **CI** (`.github/workflows/ci.yml`, Python 3.13): installs pinned requirements, runs pytest, runs both Node gates, and fails if any test is skipped.
6. **Public sCJD census** (`research/censo/`): each dataset pull request may touch only `research/censo/<ACC>/` and `tests/test_censo_<ACC>.py`; `python3 -I research/censo/scripts/gate_censo.py --acc <ACC>` runs the whole suite with no skips, the corpus validators, the catalogue check and the allowlist. Plans are frozen by SHA-256 in `research/censo/PLANO.md`. The census tests are counted apart from the 387 core tests. See [`research/censo/README.md`](../../research/censo/README.md).

## 5. Repository layout

| Path | Role |
|---|---|
| `pipeline/lib/` | Core library (`coloc_abf`, `harmoniza`, `ols`, `stats_core`, `gwas_fonte`, `fontes_qtl`) |
| `pipeline/scripts/` | Entry points: `qc_gwas_*`, `clumping_descoberta`, `coloc_*`, `finemap_*`, `analise_*`, `gera_figuras*`, `gera_preprint_pdf` |
| `pipeline/reports/` | Generated Markdown reports and `figuras/` |
| `pipeline/data/` | Small derived data, provenance tables, checksums |
| `pipeline/acceptance/` | Deterministic acceptance checks any session can rerun |
| `tests/` | 11 pytest modules |
| `corpus/` | Studies, claims, findings, evidence, `numbers.json`, release manifest, validators |

## 6. Contributing

- Branch from `main`; keep `make test` and `make corpus` green; no skipped tests.
- A change that alters a reported number must update the report, the text that cites it and the evidence hash in the same pull request (`python pipeline/scripts/rehash_evidence.py` for a dry run, `--write` to apply; it refuses to rehash a line that no longer contains its value).
- Open findings from automated review are triaged in [issue #6](https://github.com/BlackYuriJDU/dcj-study/issues/6).
