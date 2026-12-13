# Scientific guide

**English** · [Português](../pt-BR/cientistas.md) · [Español](../es/cientificos.md) · [← back to README](../../README.md) · other guides: [developers](developers.md), [guests](guests.md)

This guide summarises the design, the methods and the limits of the reanalysis. The authoritative text is the manuscript, [`preprint/manuscrito_preprint.md`](../../preprint/manuscrito_preprint.md) (v0.5); every number below is recomputed by a test in [`tests/`](../../tests/).

## 1. Question and scope

Can the deposited summary statistics of the largest sCJD GWAS, and two companion expression datasets, be verified end to end by a party outside the consortium, with every inferential step reimplemented and checked against a reference implementation?

This is an **audit and reproduction**, not a discovery study. The STX6 expression–risk relationship was established by Jones et al. (2020) and Küçükali et al. (2025); we make no claim of novelty.

## 2. Data

| Dataset | Source | Design | Notes |
|---|---|---|---|
| GWAS GCST90001389 | GWAS Catalog | 4,110 sCJD cases / 13,569 controls; 6,314,492 variants; GRCh37 | Discovery-stage summary statistics; MD5 `071790d80ccae0b41adabc7e0eefbf53` |
| GSE160208 | GEO | 47 brain samples; NanoString 800-gene panel | Regional neuroinflammation panel |
| GSE140069 | GEO | 57 cases, 48 controls; whole-blood miRNA | Age, sex and RIN available as covariates |
| Brain eQTL | eQTL Catalogue release 8 | GTEx (DLPFC, cerebellum; r8 metadata says v10, but the files currently on the FTP are the release-7 GTEx v8 ones, 175 and 209 donors), CommonMind, ROSMAP, BrainSeq; 2,009 samples | SHA-256 per file in `pipeline/data/proveniencia_qtl.tsv` |
| LD reference | 1000 Genomes phase 3: Ensembl REST (ALL and EUR panels) and phase 3 VCF (503 EUR, GRCh37) | 390 variants of the STX6 locus (388 in the VCF panel) | Ensembl REST: clustering for cluster-level credible mass. EUR VCF: LD matrix for multi-signal fine-mapping (SuSiE-RSS + `coloc.susie`) |

## 3. Methods

**GWAS QC.** Record-level parsing (0 malformed records), allele normalisation, genome-wide significance screening, global λGC and λGC stratified by minor-allele-frequency bin.

**Blind locus discovery.** Genome-wide scan at p < 1e-5 followed by greedy distance clumping (±500 kb around each lead), with no locus hints; known loci are checked only afterwards. This tests pipeline sensitivity rather than confirming known loci circularly.

**Fine-mapping (approximation).** Per-variant Wakefield approximate Bayes factors with prior variance W = 0.04 on log(OR); regional posteriors πᵢ ∝ ABFᵢ. Because genotypes are unavailable, we report **cluster-level credible mass**: posterior mass in the set of variants with r² ≥ 0.8 to the regional lead, under 1000G ALL and EUR LD.

**Colocalization.** `coloc.abf` model (Giambartolomei et al. 2014), reimplemented in [`pipeline/lib/coloc_abf.py`](../../pipeline/lib/coloc_abf.py) and checked variant by variant against R `coloc` 5.2.3.

- Priors: p1 = p2 = 1e-4, p12 = 1e-5 (package defaults).
- Effect priors: W = 0.2² for the case-control GWAS; W = (0.15·sdY)² for the quantitative eQTL, sdY = 1.
- Harmonisation on position **and** both alleles; variants that would match only on the complementary strand are excluded and counted. Palindromic (A/T, C/G) variants are kept and counted (59 of the 390 matched), assuming both sources report the forward strand.
- eQTL: fixed-effect inverse-variance meta-analysis across the five cohorts, restricted to variants present in at least three datasets; 390 variants matched the GWAS on both alleles.

**Expression analyses.** GSE160208: per-gene Welch t-test in frontal cortex, Benjamini–Hochberg FDR over the declared set of estimable genes. GSE140069: group-only model versus models adjusted for age, sex and RNA integrity (RIN), with a variance-inflation check.

## 4. Results

| Analysis | Result |
|---|---|
| Loci | PRNP chr20:4,672,307 (p = 1.62×10⁻¹⁵); GAL3ST1 chr22:30,950,360 (p = 6.18×10⁻¹⁰); STX6 chr1:180,961,245 (p = 7.51×10⁻⁹) |
| Index variant | rs3747957 recovered at its published value (p = 9.74×10⁻⁹, β = −0.148) |
| Inflation | λGC = 1.0587; range across MAF strata 0.0156 |
| Blind clumping | 3/3 known loci rediscovered without hints |
| STX6 fine-mapping | 90.5% of regional mass in the r² ≥ 0.8 lead cluster (ALL and EUR) |
| STX6 eQTL | Lead variant p = 7.60×10⁻⁴⁷ in the meta-analysis; 89% direction concordance |
| Colocalization | PP.H4 = 0.9796, PP.H3 = 0.0204 (n = 390 variants) |
| sQTL | No significant cis-sQTL for STX6 in any cohort — a bound on what is detectable, not evidence of absence |
| GSE160208 | 441 of 742 estimable genes at FDR < 0.05 |
| GSE140069 | 89 FDR-significant miRNAs unadjusted → 1 after age, sex and RIN; age alone: 92 → 4 |

### Sensitivity of PP.H4 to p12

p12 is the only prior that separates H4 from H3.

| p12 (p1 = p2 = 1e-4) | p12/(p1·p2) | PP.H3 | PP.H4 |
|---|---|---|---|
| 1e-5 (default) | 1000 | 0.0204 | 0.9796 |
| 5e-6 | 500 | 0.0400 | 0.9600 |
| 1e-6 | 100 | 0.1723 | 0.8277 |

The region is in near-perfect LD. If all 390 variants were exchangeable, the prior H4/H3 ratio would be ≈ 2.6; the posterior ratio is ≈ 48. Part of the separation comes from the prior; the data amplify it about 19-fold.

## 5. Interpretation

- **Colocalization is not mediation.** PP.H4 supports a shared causal variant under a single-causal-variant model. It does not place STX6 expression on the causal path.
- **The target gene is not settled by this analysis.** In Open Targets Platform (data release 26.12), the same GWAS credible set also colocalizes with brain eQTLs for the neighbouring gene KIAA1614 (H4 ≈ 0.97), and locus-to-gene scores favour STX6 (0.47) over KIAA1614 (0.15). A shared variant with one gene's expression does not exclude another. With the same pipeline, datasets and priors as STX6, the KIAA1614 meta-eQTL points to a different variant (H3 = 0.9997, H4 = 4×10⁻⁶); only GTEx v10 DLPFC alone gives H4 = 0.81. Allowing several signals per trait (SuSiE-RSS + `coloc.susie`, 1000G EUR reference LD; `relatorio_coloc_susie_stx6.md`), the KIAA1614 eQTL has four credible sets and none colocalizes with the GWAS (highest H4 = 0.0101 with p12 = 5×10⁻⁶, the `coloc.susie` default; 0.0200 with p12 = 10⁻⁵), while STX6 keeps one signal per trait and H4 = 0.96 (0.98 with p12 = 10⁻⁵). The data point to STX6, not KIAA1614; reference LD can create or hide signals, and only in-sample LD would settle the question.
- The GSE140069 drop from 89 to 1 means the unadjusted signal is largely confounded by age; it does not measure a proportion of the effect attributable to age.

## 6. The v0.4 → v0.5 correction

v0.4 reported H3 ≈ 0.995 (no colocalization). Two copies of the same wrong combination multiplied the H4 term by p1·p2·p12 instead of p12 (a factor of 10⁻⁸ with default priors); the ABF also used √r instead of √(1−r), and the effect prior was misstated. Corrected, the result is PP.H4 = 0.98. Before/after values for every affected number are in [`CORRECOES.md`](../../CORRECOES.md); the R cross-check is in [`pipeline/reports/relatorio_validacao_coloc_R.md`](../../pipeline/reports/relatorio_validacao_coloc_R.md).

## 7. Limitations

- Summary statistics only. Multi-signal fine-mapping (SuSiE-RSS) uses reference LD (503 Europeans from 1000G), not in-sample LD; discordance between z-scores and LD can create or hide signals (λ = 0.004 for the GWAS, 0.095 for the STX6 meta-eQTL). Finding one GWAS signal does not exclude a weak second one: in simulation (noise added around an expected marginal z of 3, 4, 5 and 6; the counts are not conditional on observed z), SuSiE-RSS finds the second signal next to the lead's in 25, 63, 112 and 141 of 200 runs (`relatorio_poder_segundo_sinal_stx6.md`; a blind check in R gave 37, 67, 111 and 149).
- `coloc.abf` assumes at most one causal variant per trait; `coloc.susie` (issue #10) relaxes this and gives H4 = 0.96 for STX6, but depends on reference LD.
- Without the 59 palindromic variants, PP.H4 is 0.981 (0.836 with p12 = 10⁻⁶): the result does not depend on them (`relatorio_coloc_meta_stx6.md`).
- The two GTEx tissues share donors. The discrete grid tested independence, estimated ρ = 0.26, 0.50, 0.90, 0.97 and the 0.99 stress test, as well as single-tissue analyses. At the tested points through 0.97, PP.H4 remains at or above 0.979; with a single GTEx tissue it is 0.9795–0.9796; at ρ = 0.99 it falls to 0.5973. The grid does not establish results for every intermediate value or a continuous threshold between 0.97 and 0.99. The estimated ρ = 0.26 comes from a subset of null variants selected by their own z-scores and may be biased; treat it as a sensitivity scenario, not a definitive estimate of the actual error correlation (`relatorio_coloc_meta_stx6.md`).
- Adult bulk tissue (DLPFC, cerebellum) approximates, but is not, the tissue affected in sCJD.
- European-ancestry GWAS. The 2026 Chinese sCJD GWAS (143 cases, 301 controls; Alzheimer's & Dementia, doi:10.1002/alz.71999) is far smaller and reported suggestive loci only, so a cross-ancestry replication is not yet adequately powered: power for the European STX6 and GAL3ST1 effects is 0.15 to 0.22 (two-sided, α = 0.05, with assumed allele frequencies, since East Asian frequencies are not available), and the paper reports p = 0.58 at both (`relatorio_gwas_chines.md`).
- Single author; not peer-reviewed.

## 8. Open review items

Tracked in [issue #5](https://github.com/BlackYuriJDU/dcj-study/issues/5): choice of priors, donor overlap in the meta-analysis, the constant GRCh38→GRCh37 offset (−30,864 bp, validated in `relatorio_validacao_offset_genomico.md`), `coloc.susie`, wording, and an optional CI job running R `coloc` 5.2.3. Comments from statistical geneticists are welcome as issues.

## Key references

1. Jones E, Hummerich H, Viré E, et al. Identification of novel risk loci and causal insights for sporadic Creutzfeldt–Jakob disease. *Lancet Neurol* 2020. doi:10.1016/S1474-4422(20)30273-8
2. Küçükali F, Hill E, Watzeels T, et al. Multiomic analyses direct hypotheses for Creutzfeldt–Jakob disease risk genes. *Brain* 2025. doi:10.1093/brain/awaf032
3. Giambartolomei C, Vukcevic D, Schadt EE, et al. Bayesian test for colocalisation between pairs of genetic association studies using summary statistics. *PLoS Genet* 2014. doi:10.1371/journal.pgen.1004383
4. Wakefield J. Bayes factors for genome-wide association studies: comparison with P-values. *Genet Epidemiol* 2009.

The full list is in the manuscript.
