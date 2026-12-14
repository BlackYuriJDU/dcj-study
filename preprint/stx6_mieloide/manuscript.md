# The sporadic Creutzfeldt–Jakob disease risk signal at *STX6* colocalizes with *STX6* expression in LPS-stimulated monocytes, in the opposite direction to brain: a stress-tested summary-statistic reanalysis

**Arthur Araújo da Silva**: Independent Researcher, Brazil. ORCID [0009-0002-6850-5120](https://orcid.org/0009-0002-6850-5120)

*Draft for medRxiv (Genetic and Genomic Medicine). Version 0.1, 14 December 2026. Not submitted.*

> **Before submission (author's checklist, delete from the posted version).** (1) openRxiv asks for an
> organizational affiliation that it can contact; "Independent Researcher" may not be accepted. (2) The
> discussion and conclusions must be the author's own reading: openRxiv may decline preprints with
> "entirely AI-generated discussion/conclusions". (3) Human review by a statistical geneticist is still
> pending (repository issue #5). (4) Every number below is checked against the result files by
> `tests/test_manuscrito_stx6.py`.

## Abstract

**Background.** The *STX6* locus is one of three replicated genetic risk loci for sporadic Creutzfeldt–Jakob
disease (sCJD). The risk haplotype raises *STX6* expression in brain. Public resources also report colocalization
of the risk signal with *STX6* expression quantitative trait loci (eQTL) in stimulated monocytes and macrophages,
but this has not been described or tested.

**Methods.** We reanalysed the sCJD genome-wide association study (GWAS) summary statistics (GCST90001389;
4,110 cases, 13,569 controls) against *STX6* eQTL summary statistics from 19 datasets in the eQTL Catalogue
(3 brain, 8 resting myeloid, 8 stimulated myeloid). We used multi-signal colocalization (SuSiE-RSS with
coloc.susie) with a 1000 Genomes European linkage disequilibrium (LD) reference, a 24-setting sensitivity grid,
summary-statistic conditional analysis, a power simulation and stimulus × genotype contrasts. The analysis plan
was committed before these analyses were run. We checked the microarray probe for common variants and tested
replication in an independent monocyte study (Kim-Hellmuth et al., 2017) under a second plan committed
before the data were read.

**Results.** The sCJD signal did not colocalize with *STX6* expression in any resting myeloid dataset. In
monocytes stimulated with lipopolysaccharide (LPS) for 2 h (Fairfax et al., 2014; n = 256), it colocalized in all
24 settings (posterior probability of a shared variant, PP.H4, 0.82–0.98), with simulated power of 0.84. In
these cells the risk allele lowered *STX6* expression (z = −5.58), whereas it raised expression in brain
(z = +6.54 to +10.00). Colocalization in other stimulated datasets was not supported or could not be
resolved. The probe has no common variant in its 50-nucleotide target. In the independent study (n = 134),
the risk allele lowered *STX6* after 90 min of LPS (z = −2.64, p = 0.008). However, no credible set was
found, and colocalization was therefore unresolved; the power we estimated before reading the data was 0.43.
Whether the effect depends on the stimulus was inconclusive under the pre-specified test. A post hoc
conditional test suggested a larger effect after 2 h of LPS than at rest (0.36 SD; Benjamini–Hochberg
p = 0.011).

**Conclusions.** The sCJD risk variant at *STX6* is probably the variant that lowers *STX6* expression in
LPS-stimulated monocytes. This rests on one study, with the direction reproduced in a second. Colocalization
does not show that monocyte *STX6* expression is involved in disease.

## 1. Introduction

Sporadic CJD is the most common human prion disease. A GWAS of European-ancestry cases identified risk loci
at *PRNP*, *STX6* and *GAL3ST1* (Jones et al., 2020). At *STX6*, which encodes the SNARE protein syntaxin-6,
risk variants were associated with higher expression of the main transcripts in brain regions relevant to the
disease (Jones et al., 2020). Single-nucleus work later placed the brain eQTL in oligodendrocytes
(Küçükali et al., 2025). In cell models, syntaxin-6 knockdown altered how prions are handled, raising
cell-associated infectivity and lowering its release (Hill et al., 2025).

The Open Targets Platform (release 26.12) lists colocalization of the sCJD *STX6* credible set with *STX6*
eQTL in stimulated monocytes and macrophages, with effects in the opposite direction to brain. As far as we
found, no paper describes this result or tests whether it survives checks for multiple causal variants,
LD-reference mismatch, power and probe artefacts. We therefore make no claim that the observation is new.
What we add is a written analysis with fixed decision rules and attempts to refute the result.

## 2. Methods

**Data.** GWAS: GCST90001389 (GRCh37), window chr1:180.90–181.10 Mb. The lead variant was rs11586493
(chr1:180,961,245; p = 7.5 × 10⁻⁹), and its risk allele was G. eQTL: *STX6* (ENSG00000135823) summary
statistics from eQTL Catalogue release 8 (Kerimov et al., 2021), as listed in Table 1. Fairfax monocytes were
assayed on Illumina HT-12 microarrays (probe ILMN_2157951); the other studies used RNA-seq. Brain datasets
were CommonMind, ROSMAP and BrainSeq (dorsolateral prefrontal cortex). Variants were matched on position and
both alleles, and restricted to variants genotyped in the 503 European individuals of 1000 Genomes phase 3
(1000 Genomes Project Consortium, 2015), which served as the LD reference.

**Colocalization.** We used SuSiE-RSS (Zou et al., 2022) with coloc.susie (Wallace, 2021) and priors
p₁ = p₂ = 10⁻⁴ and p₁₂ = 5 × 10⁻⁶. Our Python implementation matches susieR 0.14.2 and coloc 5.2.3 to within
1.3 × 10⁻⁷. We also ran single-variant coloc.abf (Giambartolomei et al., 2014) as a secondary analysis.

**Pre-specified plan.** The plan (repository file `research/onda2_stx6/nota/PLANO.md`) fixed four analyses
before they were run:
- (A) a sensitivity grid: L ∈ {5, 10}, credible-set coverage ∈ {0.95, 0.99}, minimum purity ∈ {0.5, 0} and
  p₁₂ ∈ {10⁻⁵, 5 × 10⁻⁶, 10⁻⁶}. A result was "robust" if PP.H4 ≥ 0.8 in all 24 settings.
- (B) conditional analysis of the eQTL at the GWAS lead, given the eQTL lead (Yang et al., 2012).
- (C) a power simulation. It drew 200 replicates of z ~ N(λR[:, c], R), with c sampled from the GWAS credible
  set and λ set to the observed eQTL z at the GWAS lead. Power was the fraction of replicates with
  PP.H4 ≥ 0.8.
- (D) stimulus × genotype contrasts at the GWAS lead, z = (b₁ − b₀)/√(se₁² + se₀²), with a fixed rule of
  |z| ≥ 3.

The stimulated datasets were chosen after seeing Open Targets, so the stimulated arm is exploratory. The plan
was not a blind pre-registration: it was committed three minutes after a parallel analysis had published
unconditioned Fairfax contrasts.

**Post hoc conditional test.** In a separate analysis (repository report §5c), all four Fairfax conditions were
conditioned on a common set of two other *STX6* eQTL signals (chr1:180,994,590 and 181,012,797). Betas were
standardized, and stimulus − rest contrasts were corrected with Benjamini–Hochberg. This conditioning set was
chosen after seeing the data.

**Probe check.** We took the probe sequence from GEO GPL10558 and located it by exact match in the GRCh37
sequence. We then listed the known variants in its footprint with their 1000 Genomes phase 3 frequencies
(Ensembl GRCh37 REST).

**Independent replication.** Kim-Hellmuth et al. (2017) report eQTL in CD14⁺ monocytes from 134 German men,
assayed on Illumina HT-12 v4 (the same probe) at rest and after 90 min and 6 h of LPS. We used the FastQTL
nominal results from ArrayExpress E-MTAB-5631. A second plan (`PLANO_F.md`) fixed the following before the
data were read:
- the primary test: coloc.susie with the defaults above, where PP.H4 ≥ 0.8 counts as replication;
- the predicted direction: negative for the risk allele after LPS;
- an allele-orientation check against the Fairfax data;
- the prior power: 0.43, from the Fairfax LPS 2 h set rescaled to n = 134.

The orientation check failed, as the plan allowed. We then determined allele coding by the LD-consistency
statistic λ (estimate_s_rss), which does not use the GWAS or the direction of the effect. Reading the
slopes as effects of the minor allele in the reference panel lowered λ from 0.31–0.88 to 0.03–0.24 (rest,
LPS 90 min, LPS 6 h). Flipping only the variants with allele frequency 0.4–0.6 made λ worse again.

## 3. Results

### 3.1 No colocalization at rest; robust colocalization after LPS in one study

Table 1 summarizes the grid. None of the eight resting myeloid datasets colocalized: across all settings,
PP.H4 was at most 0.10, or no eQTL credible set was found. In resting Fairfax monocytes, the *STX6* eQTL was
a different variant (coloc.susie PP.H3 = 1.00). In Fairfax monocytes after 2 h of LPS, PP.H4 was
0.82–0.98 across all 24 settings, the same range as the three brain datasets (0.82–0.98). The eQTL credible
set contained the GWAS lead, and the eQTL lead (chr1:180,949,628) was in near-perfect LD with it (r = 0.998).
In simulation, SuSiE recovered a shared variant in 0.84 of replicates (95% CI 0.78–0.88).

**Table 1.** Colocalization of the sCJD *STX6* signal with *STX6* eQTL across the 24-setting grid
(coloc.susie). z is the eQTL z-score at the GWAS lead, oriented to the risk allele.

| Dataset | n | z at GWAS lead | PP.H4 range | Settings without a credible set | Class (plan) |
|---|---|---|---|---|---|
| Brain, CommonMind / ROSMAP / BrainSeq | 586 / 560 / 479 | +7.21 / +10.00 / +6.54 | 0.82–0.98 | 0/24 | robust |
| 8 resting myeloid datasets | 84–560 | −3.76 to +0.76 | ≤ 0.10 | 0–24/24 | no answer or null |
| Fairfax monocytes, LPS 2 h | 256 | −5.58 | 0.82–0.98 | 0/24 | **robust** |
| Fairfax monocytes, IFNγ 24 h | 370 | −6.57 | 0.002–0.91 | 0/24 | fragile |
| Fairfax monocytes, LPS 24 h | 325 | −1.71 | 0.01–0.10 | 12/24 | no answer |
| Nedelec macrophages, *Listeria* | 163 | −4.39 | 0.30–0.81 | 12/24 | no answer |
| Nedelec macrophages, *Salmonella* | 167 | −5.87 | 0.02–0.42 | 0/24 | fragile |
| Quach monocytes, LPS 6 h | 184 | −2.03 | 0.01–0.12 | 12/24 | no answer |
| Alasoo macrophages, IFNγ / *Salmonella* | 84 | −2.41 / −2.11 | ≤ 0.21 | 12/24 | no answer |

### 3.2 Other stimulated datasets do not replicate the colocalization

Under single-variant coloc.abf, the earlier analysis had reported colocalization in four stimulated datasets
from two studies. The multi-signal analysis does not support that.
- **Fairfax IFNγ 24 h.** The eQTL has at least two signals. Conditioned on the eQTL lead (r = 0.40 with the
  GWAS lead), the GWAS lead keeps z = −4.21. The high PP.H4 without a purity filter came from a diffuse credible
  set (43 variants, purity 0.14). With a power of 0.99 for a single shared variant, the null result counts
  against a single shared signal, but a shared signal alongside others remains possible.
- **Nedelec *Salmonella*.** Conditional estimates changed sign depending on the conditioning set. This is a
  sign that the European reference LD does not fit this mixed-ancestry sample, so we classify the result as
  indeterminate.
- **Nedelec *Listeria*.** Power was 0.43, so the null result is not informative.

### 3.3 Opposite direction to brain

In every stimulated dataset, the risk allele G was associated with lower *STX6* expression (z −1.71 to −6.57).
In brain it was associated with higher expression (Table 1). Opposite eQTL directions between tissues are
common and do not by themselves indicate distinct mechanisms.

### 3.4 Probe artefact excluded

ILMN_2157951 maps uniquely to chr1:180,942,365–180,942,414 (GRCh37, minus strand, *STX6* 3′ UTR). Its
footprint contains 16 known variants. None has a minor allele frequency of 0.01 or more in 1000 Genomes;
the only one genotyped there has a frequency of 0.0002. A variant affecting probe hybridization therefore
cannot explain the Fairfax result.

### 3.5 Independent study: same direction, colocalization unresolved

In Kim-Hellmuth monocytes after 90 min of LPS, the risk allele was associated with lower *STX6* expression
(z = −2.64, p = 0.008), as predicted. It was −2.97 at 6 h and −1.61 at rest. The strongest eQTL variant
after 90 min of LPS (chr1:180,956,985) was in perfect LD with the GWAS lead in the reference panel (r = 1.000).
However, SuSiE found no eQTL credible set, so coloc.susie could not be evaluated and the pre-specified
verdict is "no answer". At 6 h, SuSiE rejected the fit because of z-score and LD inconsistency (λ = 0.24).
Effects were weaker than the Fairfax-based expectation. At the GWAS lead after LPS, the z expected for
n = 134 was −4.04 and the observed z was −2.64. The resting eQTL lead (chr1:180,994,590) gave z = −1.68
against −7.15 in Fairfax rest, which is z ≈ −4.0 when rescaled to n = 134. The contrast between 90 min of
LPS and rest did not pass the fixed rule (z = −1.27).

### 3.6 Stimulus dependence: inconclusive by the fixed rule, suggestive post hoc

No stimulus − rest contrast reached |z| ≥ 3 without conditioning. The strongest were Fairfax IFNγ (z = −2.80)
and Fairfax LPS 2 h (z = −2.16). The threshold of 3 is stricter than a Bonferroni correction for 8 tests
(2.73); under exact Bonferroni, the IFNγ contrast would give p = 0.040. In the post hoc conditional test, only
the LPS 2 h − rest contrast passed: 0.36 SD, Benjamini–Hochberg p = 0.011. The IFNγ contrast did not
(p = 0.11). This test depends on removing the resting signal with reference LD and on a conditioning set
chosen after seeing the data.

## 4. Discussion

*[Author to write or substantially revise this section. The points below are the analysis's own reading,
for the author to accept, change or reject.]*

1. The best-supported statement is narrow. In one study, the sCJD risk variant at *STX6* probably shares a
   causal variant with an *STX6* eQTL in LPS-stimulated monocytes. The allele that raises risk lowers
   expression in those cells. The result holds across 24 colocalization settings, power is adequate, and a
   probe artefact is excluded.
2. The independent study reproduces the direction but not the fine-mapping. With n = 134 and a power of 0.43
   decided before the data were read, an unresolved credible set neither confirms nor refutes the
   colocalization.
3. Claims about a "response eQTL" are weaker. They rest on a post hoc conditional test in one study, and the
   test that was fixed in advance is inconclusive.
4. Colocalization is not mediation, and nothing here shows that peripheral monocytes matter for sCJD.
   Raised brain *STX6* (Jones et al., 2020; Küçükali et al., 2025) and lowered stimulated-monocyte *STX6* could
   reflect one regulatory variant acting differently across cell states.

**Limitations.**
- All analyses use summary statistics and a 1000 Genomes European LD reference, not in-sample LD. The
  simulation assumes that sample LD equals reference LD.
- Fairfax and Kim-Hellmuth are microarray studies with one probe.
- The stimulated datasets were chosen after seeing Open Targets.
- Conditions within a study share donors.
- Allele coding in the replication data was inferred, not documented.
- The literature search (PubMed, OpenAlex; 14 December 2026) was not systematic, and supplements of
  Fairfax et al. (2014) and Nedelec et al. (2016) were not read.

**Next test.** A larger LPS-stimulated monocyte eQTL study with full summary statistics, or in-sample LD for
the existing ones, would decide the colocalization in a second cohort.

## Declarations

**Ethics.** This study used only publicly available summary statistics and no individual-level data. No
ethical approval was required.

**Funding.** None.

**Competing interests.** None declared.

**Data and code availability.** All inputs are public: GWAS Catalog GCST90001389, eQTL Catalogue release 8,
ArrayExpress E-MTAB-5631, 1000 Genomes phase 3 and GEO GPL10558. Code, intermediate files and results are in
https://github.com/BlackYuriJDU/dcj-study (`research/onda2_stx6/`); every number in this manuscript is checked
against those files by an automated test. *[Add the Zenodo DOI of the release used.]*

**Use of AI.** Code, analyses and text were developed with AI assistance (Claude, Anthropic) under the
author's direction. The author is responsible for the content. Analyses were checked as follows:
- a pure-Python SuSiE-RSS and coloc implementation was compared with the R packages;
- the main analyses were re-run blind by a second AI system from prompts without the answer key, and matched
  to three decimals;
- a separate adversarial review agent checked the code and results, and its findings are listed in the
  repository;
- independent human review by a statistical geneticist is pending.

## References

DOIs checked against OpenAlex on 14 December 2026 (12 of 12 exact matches).

1000 Genomes Project Consortium (2015). A global reference for human genetic variation. *Nature*. doi:10.1038/nature15393

Fairfax BP, et al. (2014). Innate immune activity conditions the effect of regulatory variants upon monocyte gene expression. *Science*. doi:10.1126/science.1246949

Giambartolomei C, et al. (2014). Bayesian test for colocalisation between pairs of genetic association studies using summary statistics. *PLoS Genet*. doi:10.1371/journal.pgen.1004383

Hill E, et al. (2025). Intracellular trafficking SNARE protein, syntaxin-6, modifies prion cellular phenotypes and risk of disease development in vivo. *Acta Neuropathol*. doi:10.1007/s00401-025-02946-8

Jones E, et al. (2020). Identification of novel risk loci and causal insights for sporadic Creutzfeldt-Jakob disease: a genome-wide association study. *Lancet Neurol* 19:840–848. doi:10.1016/S1474-4422(20)30273-8

Kerimov N, et al. (2021). A compendium of uniformly processed human gene expression and splicing quantitative trait loci. *Nat Genet*. doi:10.1038/s41588-021-00924-w

Kim-Hellmuth S, et al. (2017). Genetic regulatory effects modified by immune activation contribute to autoimmune disease associations. *Nat Commun*. doi:10.1038/s41467-017-00366-1

Küçükali F, et al. (2025). Multiomic analyses direct hypotheses for Creutzfeldt-Jakob disease risk genes. *Brain*. doi:10.1093/brain/awaf032

Nédélec Y, et al. (2016). Genetic ancestry and natural selection drive population differences in immune responses to pathogens. *Cell*. doi:10.1016/j.cell.2016.09.025

Wallace C (2021). A more accurate method for colocalisation analysis allowing for multiple causal variants. *PLoS Genet*. doi:10.1371/journal.pgen.1009440

Yang J, et al. (2012). Conditional and joint multiple-SNP analysis of GWAS summary statistics identifies additional variants influencing complex traits. *Nat Genet*. doi:10.1038/ng.2213

Zou Y, et al. (2022). Fine-mapping from summary data with the "Sum of Single Effects" model. *PLoS Genet*. doi:10.1371/journal.pgen.1010299
