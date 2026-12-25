# Independent reanalysis of the largest sporadic Creutzfeldt–Jakob disease genome-wide association study confirms all published loci and reproduces the colocalization of the STX6 signal with brain STX6 expression

**Arthur Araújo da Silva** — Independent Researcher, Brazil — ORCID [0009-0002-6850-5120](https://orcid.org/0009-0002-6850-5120)
*Preprint draft v0.5 — 2026-12-25 — revision 2 — target: bioRxiv*

> **Review pending.** The §4.6 correction (STX6 colocalization) was verified by three implementations, but human review by a statistical geneticist is still pending.

> **Use of AI.** Most code and text were written with AI assistance (Claude, Anthropic) under the author's direction. How the results were checked is described in §9.

*Independent data-organization initiative. This work uses only publicly deposited, anonymized
datasets; it involves no patient-identifiable data and makes no clinical claim.*

> **Correction notice (revision 2, 2026-12-25).** This revision replaces the v0.5 PDF deposited on Zenodo on
> 2026-12-13 (doi:10.5281/zenodo.25161606). It brings the v0.5.3 corrections below and the multi-signal
> colocalization of §4.6. It also corrects two statements that were still wrong in the manuscript of release
> v0.5.4: §4.2 placed the GAL3ST1 lead variant at the promoter, when it lies 262 bp past the 3′ end of the gene,
> and §4.6 gave the two GTEx tissues n = 268 and 263 instead of 175 and 209. Neither of these two changes a result.

> **Correction notice (v0.5.4).** No number in this manuscript changes from v0.5.3; the corrections below still
> apply to v0.5.2 and earlier.

> **Correction notice (v0.5.3).** Released versions up to v0.5.2 reported 90.5% of the STX6 posterior mass
> in the lead cluster and stated that the GAL3ST1 lead variant is absent from 1000 Genomes and probably
> on a lower-frequency haplotype. Both came from errors in our LD lookup. The correct values are 98.1%,
> and a GAL3ST1 signal carried by two common variants (rs2267158, rs2267161). They also described the two
> GTEx datasets as GTEx v10 (n = 268 and 263; 2,156 samples in total). The files we used are GTEx v8
> (n = 175 and 209; about 2,009 samples in total). Colocalization is unaffected by either error. See
> `CORRECOES.md`.

> **Correction notice (v0.5, replaces v0.4).** Version 0.4 of this preprint stated that the STX6
> GWAS signal and the brain STX6 eQTL could not be attributed to a shared causal variant (H₃ ≈ 0.995,
> "H₄ unidentifiable"). **That statement was wrong, and it came from an error in our own code.**
> In the colocalization routine the H₄ term was multiplied by p₁·p₂·p₁₂ instead of p₁₂, which
> suppresses H₄ by a factor of 10⁸ under the default priors. Two further errors sat in the same
> function: √r in place of √(1−r) in the Wakefield Bayes factor, and a prior variance of 0.04²
> labelled as the `coloc` default (the default is 0.04 for case–control traits). The "validation
> against R" reported in v0.4 compared two copies of the same wrong equation; the reference
> `coloc.abf` output, which v0.4 explained away as "prior dependence", was the correct result.
> With the corrected implementation, verified variant by variant against `coloc.abf` 5.2.3, the
> same data give a posterior probability of **0.98** for a shared causal variant (0.83 with
> p₁₂ = 10⁻⁶). Other changes in v0.5:
> - GTEx sample sizes follow the eQTL Catalogue release-8 metadata (268 and 263; 2,156 samples in
>   total, not ~2,182); variants are harmonised by full identity (position, REF, ALT).
> - Tests that cannot be estimated (74 miRNAs and 58 genes with no variance) no longer receive a
>   p-value and are excluded from the FDR universe, which is now declared for every count. Headline
>   counts change from 84 to 89 (blood miRNAs, unadjusted) and from 437 to 441 (brain genes); the
>   v0.4 counts are reported alongside. The adjusted blood result is unchanged (1 miRNA).
> - The statement that age "accounts for ~97%" of the blood-miRNA collapse is withdrawn: a ratio
>   of counts of significant tests is not an attributable fraction.
> - "Exact replication" of the brain DEG count is replaced by what was actually reproduced: the
>   published count, under a stated order of filters.
> - The blood × brain target-enrichment test used the wrong universe; recomputed, it is still null.
> - Claims of a dependency-free, R-validated statistical core are replaced by a description of the
>   actual dependencies and of the reference tests now in place.
> - The reference list was checked against PubMed after an independent review (2026-12-03): a
>   reference that could not be located was replaced, two identifiers that pointed to other
>   articles were corrected, the authors or titles of four references were fixed, the
>   colocalization method (Giambartolomei et al. 2014), the eQTL Catalogue and GTEx are now cited,
>   and the title says "reproduces" instead of "refines". No number or conclusion changes.
>
> A complete list with before/after values is in `CORRECOES.md` in the repository.

---

## Abstract

**Background.** Sporadic Creutzfeldt–Jakob disease (sCJD) is the most common human prion disease.
The largest sCJD genome-wide association study (GWAS) identified PRNP, STX6 and GAL3ST1 at
genome-wide significance; the summary statistics of its discovery stage (4,110 cases and 13,569
controls) are public and
have since been used by other groups for multi-omic risk-gene prioritization and for colocalization
method development. We report an audit conducted independently of those analyses.

**Methods.** We reanalysed the deposited summary statistics (GCST90001389; 6,314,492 variants,
GRCh37) end to end, implementing the inferential statistics from first principles and checking
them against reference implementations (the R package `coloc`, SciPy, statsmodels):
genomic-control inflation, genome-wide significance screening, Wakefield approximate Bayes
factors, linkage-disequilibrium clustering against 1000 Genomes phase 3, stratified inflation by
minor-allele-frequency bin, and colocalization with brain expression QTLs. We additionally reanalysed two
companion expression datasets (GSE160208 brain; GSE140069 whole blood).

**Results.** We independently reproduced **all three published loci** — PRNP chr20:4,672,307
(p = 1.62×10⁻¹⁵), GAL3ST1 chr22:30,950,360 (p = 6.18×10⁻¹⁰), STX6 chr1:180,961,245
(p = 7.51×10⁻⁹) — recovered the published STX6 index variant rs3747957 at its exact reported value
(p = 9.74×10⁻⁹, β = −0.148), and found no malformed records; global λ = 1.0587, varying by only
0.0156 across allele-frequency strata. Fine-mapping shows the STX6 signal is one cohesive
haplotype block carrying 98.1% of regional posterior mass. A blind clumping scan rediscovered the
three known loci without locus hints (3/3), indicating pipeline sensitivity rather than circular
confirmation. A five-cohort brain eQTL meta-analysis (2,009 samples) makes the STX6 lead variant
a genome-wide significant eQTL (p = 7.60×10⁻⁴⁷) with 89% direction concordance, and
approximate-Bayes-factor colocalization gives a posterior probability of 0.98 for a causal variant
shared between sCJD risk and STX6 expression under the default `coloc` priors (0.83 with
p₁₂ = 10⁻⁶) assuming one causal variant per trait, and 0.96 when several causal signals per trait are allowed (SuSiE-RSS with `coloc.susie`, reference LD). This reproduces the expression–disease
relationship previously established with larger multi-omic designs; colocalization is not
evidence of mediation. No significant cis-sQTL was detected for STX6 in any cohort; because only
clusters with a significant signal are available, this bounds what we can detect rather than
establishing absence. In GSE140069, the number of FDR-significant blood microRNAs falls from 89
unadjusted (84 FDR-significant miRNAs when the 74 non-estimable ones are counted as tests, as in
v0.4) to 1 after adjustment for age, sex and RNA integrity; adding age alone to the group-only
model reduces the count from 92 to 4.

**Conclusions.** Public prion-disease summary statistics support rigorous independent
verification by non-consortium parties. This study confirms the published loci and their local LD
structure, quantifies the ceiling of summary-statistics-only fine-mapping, reproduces the
published colocalization of the STX6 signal with brain STX6 expression, and shows how strongly a
blood-based biomarker signature depends on covariate adjustment. All code and reports are openly
available.

---

## 1. Introduction

Human prion diseases are fatal neurodegenerative conditions caused by misfolding of the cellular
prion protein (PrP^Sc). Sporadic CJD (sCJD) accounts for ~85% of cases. Beyond the PRNP codon 129
modifier, host genetic modifiers were established by the largest sCJD genome-wide association study
to date [1], which identified PRNP, STX6 and GAL3ST1 at genome-wide significance; its discovery stage
comprised 4,110 cases and 13,569 controls.

That study's summary statistics are publicly deposited (GCST90001389), and they have already been
analysed by other groups: the multi-omic risk-gene study [4] integrated them with eQTL, pQTL, SMR
and colocalization, and the deposited statistics have served as test data for colocalization
method development [8]. We make no novelty claim for accessing these data. What remains useful is
an audit conducted *independently of both* — one that verifies the deposition on its own terms,
stress-tests the published conclusions with a separately implemented statistical core, and
quantifies — with numbers a reader can reproduce — how much of the reported signal survives
standard covariate adjustment in the companion biomarker datasets.

Independent reanalysis serves three purposes the original analysis cannot: (i) it verifies that
public deposition is complete and internally consistent; (ii) it stress-tests conclusions with
methods chosen independently of the original pipeline; (iii) it lowers the barrier for
citizen-science participation in rare-disease research, following the precedent of Minikel &
Vallabh [10].

Here we report a fully independent, from-scratch reanalysis of GCST90001389 and two companion
expression datasets (GSE160208 brain tissue; GSE140069 whole blood), executed without access to
individual-level genotypes and with all inferential statistics implemented from first principles.
Where our results reproduce published findings we say so and attribute them; where they add
something, we state precisely what is new and what is not.

## 2. Data

| Resource | Accession | Content |
|---|---|---|
| sCJD GWAS sumstats | GCST90001389 | 6,314,492 variants, GRCh37, β/SE/p/MAF (deposited as `effect_allele_frequency`; no value exceeds 0.5) |
| Brain expression | GSE160208 | 47 samples (27 CJD / 20 controls), NanoString 800 genes |
| Blood microRNA | GSE140069 | 57 sCJD / 48 controls, 939 miRNAs |
| LD reference | 1000 Genomes phase 3 (ALL) | via Ensembl REST `ld` endpoint |

Integrity: the GWAS file is verified against the MD5 published by the GWAS Catalog (`pipeline/scripts/obter_gwas.py`); the eQTL extracts carry SHA-256 checksums and release provenance (`pipeline/data/proveniencia_qtl.tsv`).

## 3. Methods

### 3.1 GWAS quality control
Streaming parse of the compressed sumstats (single pass, constant memory). Malformed-line count, allele-frequency sanity, χ² statistic per variant as (β/SE)², genomic-control factor λ = median(χ²)/0.454936 computed globally and within pre-registered MAF strata (<0.05; 0.05–0.25; 0.25–0.45; ≥0.45). Genome-wide threshold p < 5×10⁻⁸.

### 3.2 Locus annotation
GRCh37 gene coordinates retrieved live from Ensembl REST (never from memory) for PRNP, STX6, GAL3ST1 windows (±50 kb around lead).

### 3.3 Approximate-Bayes-factor fine-mapping
Per-variant Wakefield ABF [6] with prior variance W = 0.04 on log(OR): ABF_i = √(SE²/(SE²+W))·exp(χ²ᵢW/(2(SE²+W))). Regional posteriors πᵢ ∝ ABFᵢ. Because neither individual genotypes nor in-sample LD are available, we report **cluster-level credible mass**: variants are grouped by pairwise r² ≥ 0.80 with the regional lead using Ensembl REST LD (1000G phase 3 ALL); posterior mass of the lead cluster versus remainder quantifies whether the signal is one haplotype block or dispersed. This is explicitly an approximation. Joint multi-signal models such as SuSiE-RSS and FINEMAP accept summary statistics together with an LD matrix, but the deposited GWAS provides no in-sample LD. SuSiE-RSS was therefore run only with reference LD (1000 Genomes EUR) and only for the STX6/KIAA1614 colocalization (§3.5), where LD mismatch can create or hide signals and is diagnosed; FINEMAP was not run.

### 3.4 Expression analyses
GSE160208: Welch t-tests on log₂-transformed normalized intensities, frontal-cortex-only contrasts, Benjamini–Hochberg FDR. The original authors' criteria (p < 0.05, q ≤ 0.06, |log₂FC| > 1) are applied with the order of the filters as an explicit parameter (FDR over the whole test universe followed by the magnitude filter, or magnitude filter first), alongside our FDR < 0.05 criterion. GSE140069: log₂(x+1) transform; primary model = OLS log₂ ~ group + sex + age + RIN, fitted by QR decomposition (covariates from the series matrix; the original publication adjusted age); sensitivity analyses unadjusted and detection-filtered. Effect sizes as Cohen's d. In both datasets a feature with no variance is not estimable: it receives no p-value and is excluded from the FDR universe, which is stated with every count (counts over all measured features, as used in v0.4, are given alongside). Group and sex categories and numeric covariates are validated on input. The t distribution, Welch test, BH procedure and least-squares fit are checked in the test suite against SciPy, statsmodels and NumPy.

### 3.5 Colocalization with brain eQTLs
For the STX6 region (chr1:180.9–181.1 Mb GRCh37), we tested whether the GWAS signal and STX6 expression quantitative trait loci (eQTLs) share a causal variant, using approximate-Bayes-factor colocalization (Giambartolomei et al. 2014 [5]) as implemented in the R package `coloc` (`approx.bf.estimates`, `combine.abf`), which we reimplemented in log space. Effect-size priors follow `coloc`: prior variance 0.04 (SD 0.2) for the case–control GWAS and 0.0225 (SD 0.15·sdY with sdY = 1) for the eQTL, whose expression phenotype is normalised before mapping (the sdY implied by the summary statistics is 0.67–1.00 across cohorts). Per-variant hypothesis priors are p₁ = p₂ = 10⁻⁴ and p₁₂ = 10⁻⁵, with sensitivity to p₁₂ (5×10⁻⁶ and 10⁻⁶ at fixed p₁ and p₂) and to the effect prior. eQTL summary statistics were retrieved as remote tabix region queries (pysam/htslib) from the eQTL Catalogue [11], which uniformly reprocessed GTEx (GTEx project: [12]) and independent brain cohorts: CommonMind DLPFC (n=586), ROSMAP DLPFC (n=560), BrainSeq DLPFC (n=479), GTEx v8 frontal cortex (n=175) and GTEx v8 cerebellum (n=209). The release-8 metadata labels the two GTEx datasets as GTEx v10 (n=268 and 263), but the files served under those identifiers were still those of release 7, that is, GTEx v8; the sample sizes given here are the ones implied by the allele-frequency granularity of the files (`relatorio_conferencia_n_qtl_gwas.md`). Sample sizes do not enter the Bayes factors, which are computed from β and SE. The extracts are versioned with checksums and were confirmed byte-identical to the live release on 2026-11-10. eQTL coordinates (GRCh38) were converted to GRCh37 by subtracting a single constant offset (−30,864 bp) determined from the STX6 gene boundaries. **We verified this offset against the Ensembl assembly-mapping service**, sampling points across the full STX6 span in GRCh37: the returned GRCh38 coordinate is exactly +30,864 bp at every point sampled, and every eQTL variant that pairs with a GWAS variant under the constant also pairs under the service's own mapping. A constant offset is exact only where no assembly-level indel intervenes, so this verification bounds rather than eliminates the concern — a reimplementation should still prefer a chain-file liftOver — but for the STX6 window it holds empirically, and the colocalization result does not depend on the approximation. Variants were harmonised by full identity (position, REF, ALT; indels trimmed; rows repeated per rsID collapsed), with the eQTL ALT allele as effect allele; the GWAS was matched on both alleles, inverting its sign where its effect allele is the eQTL REF (among the 390 matched variants: 0 sign inversions needed, 0 incompatible alleles, 0 matches on the complementary strand only). Because no single cohort is individually powered, we performed a fixed-effect inverse-variance-weighted meta-eQTL across the five cohorts (2,009 brain samples; variants present in at least three cohorts; only identical alleles combined), yielding a meta-eQTL signal at the GWAS lead variant of p = 7.60×10⁻⁴⁷. Sensitivity analyses: DerSimonian–Laird random effects, leave-one-cohort-out, exclusion of both GTEx tissues (which share donors) and single-cohort analyses. Implementation check: per-variant posteriors (SNP.PP.H4) from our code agree with `coloc.abf` (coloc 5.2.3, R 4.5.3) to within 2×10⁻¹⁵ on all 390 variants, the summary posteriors agree, and synthetic cases are checked against explicit enumeration of the causal configurations. LD-panel sensitivity: re-running the fine-mapping with the population-matched 1000 Genomes EUR panel leaves the STX6 lead-cluster posterior unchanged (98.1% at r²≥0.8), improves PRNP tagging (58.9% → 80.9%), and leaves GAL3ST1 at 100% (two common variants, r² = 0.80 in ALL and 0.93 in EUR). Splicing scan: leafcutter sQTL summary statistics for the same five cohorts (eQTL Catalogue r8 `cc` files, which contain only intron clusters with a significant cis signal; cluster identity given by genomic coordinates) were harmonised to the GWAS in the same way and tested by colocalization per cohort×cluster; clusters were attributed to genes by the catalogue's gene_id column (STX6 = ENSG00000135823, GRCh37 chr1:180,941,861–180,992,047, verified via Ensembl REST lookup). Multiple causal signals (issue #10): on the same harmonised variants we ran SuSiE-RSS [14] on each trait (L = 10, n = 17,679 for the GWAS and 2,156, the metadata total, for the meta-eQTL, residual variance fixed at 1, prior variance of each effect estimated) and `coloc.susie` [13] on every pair of credible sets (p₁ = p₂ = 10⁻⁴, p₁₂ = 5×10⁻⁶, the `coloc.susie` default). The GWAS deposits no in-sample LD, so LD is the Pearson correlation of allele dosages in the 503 European individuals of 1000 Genomes phase 3 [15] (GRCh37, matched on both alleles; 388 of the 390 variants genotyped). Discordance between the z-scores and this reference LD was measured with the susieR diagnostics (λ from `estimate_s_rss`; `kriging_rss`). Our standard-library implementation reproduces susieR 0.14.2 and coloc 5.2.3 (credible sets identical; per-variant log Bayes factors, PIPs and pairwise posteriors within 2×10⁻⁷).

### 3.6 Blind whole-genome clumping (discovery sensitivity)
To demonstrate that our pipeline would find the known loci rather than merely confirm them, we scanned all 6,314,492 variants blind (threshold p < 10⁻⁵) and applied greedy distance clumping (±500 kb; lead = smallest p within cluster), with no locus annotation used until after cluster definition. Known loci were matched post hoc.

## 4. Results

### 4.1 Sumstats integrity and inflation
Zero malformed records among 6,314,492 lines. Global λ_GC = 1.0587 over all variants (liminal, acceptable). Stratified λ, computed on a systematic one-in-ten sample of variants:

| MAF stratum | n (sampled) | λ |
|---|---|---|
| <0.05 | 162,618 | 1.0617 |
| 0.05–0.25 | 266,332 | 1.0579 |
| 0.25–0.45 | 164,460 | 1.0547 |
| ≥0.45 | 38,039 | 1.0703 |

Gradient 0.0156 — inconsistent with major residual population stratification, which preferentially inflates common variants.

### 4.2 Reproduction of all three loci in the same summary statistics
| Locus | Our best hit (GRCh37) | p | β | Annotation |
|---|---|---|---|---|
| PRNP | chr20:4,672,307 C>T | 1.62×10⁻¹⁵ | −0.219 | PRNP region; rs60704301/rs2093390/rs4254562 |
| GAL3ST1 | chr22:30,950,360 T>C | 6.18×10⁻¹⁰ | −0.169 | 262 bp past the 3′ end of GAL3ST1 (reverse strand) |
| STX6 | chr1:180,961,245 G>A | 7.51×10⁻⁹ | −0.149 | intragenic STX6 (Ensembl 180,941,861–180,992,047) |

All 41 genome-wide-significant variants fall within these three regions (16 at PRNP, 2 at GAL3ST1, 23 at STX6); none elsewhere. A blind whole-genome clumping scan (Section 3.6) independently rediscovers all three loci as the top three clusters, confirming pipeline sensitivity rather than circular confirmation.

### 4.3 Cluster-level fine-mapping
- **PRNP**: 337 regional variants; anchor rs60704301 (merged → rs2093390). Posterior mass 100% within r²≥0.50 of the anchor in **both LD panels** (58.9% at r²≥0.80 with the ALL panel; **80.9%** with the population-matched EUR panel); codon-129 variant rs1799990 appears among proxy rsIDs. The entire signal is one haplotype structure around the prion-protein gene.
- **STX6**: 162 variants; anchor = lead rs11586493; 20/20 top variants panel-covered, max r² = 1.00; **98.1%** of mass in the r²≥0.80 lead cluster — a single cohesive block that includes rs3747957 (r² = 0.99); **identical (98.1%) under the EUR panel**. The 95% credible set has 22 variants, as in the FINEMAP analysis of the same GWAS [4].
- **GAL3ST1**: 322 variants; anchor = lead rs2267158 (C allele frequency 0.34 in 1000G EUR). **100%** of mass is on two common variants in strong LD, rs2267158 (57.8%) and the missense variant rs2267161 (42.2%), r² = 0.80 (ALL) and 0.93 (EUR), matching the published fine-mapping [4]. Summary statistics cannot separate the two.

### 4.4 Independent recovery of the STX6 index variant from the deposited statistics
The index variant at STX6 is **rs3747957** (chr1:180,953,853 GRCh37). This variant was reported by
the original consortium [1] — it appears in the abstract of that paper, in Table 1, in the
independent replication cohort (1,098 cases / 498,016 controls), in their eCAVIAR fine-mapping and
PAINTOR functional annotation, and was linked there to a GTEx putamen eQTL (p = 2.3×10⁻¹³). It was
subsequently carried forward as the STX6 anchor by an independent multi-omic study [4]. **Neither
of those findings is claimed as novel here.**

What this reanalysis contributes is an *independent reconstruction from the deposited summary
statistics alone*. Recovering rs3747957 directly from the sumstats — with no access to individual
genotypes and no reference to either source paper's tables — returns p = 9.74×10⁻⁹ and
β = −0.148, matching the published values to the reported precision, with the same effect
direction as our lead variant (β = −0.149); it ranks 11th of 162 regional variants by p-value.
The value of this recovery is not the association itself but the LD architecture it permits us to
quantify: rs3747957 sits at r² = 0.99 from our lead, inside a single cluster carrying 98.1% of
regional posterior mass (§4.3). Reconstructing that block structure from deposited statistics —
rather than from the original authors' fine-mapping output — is what allows an independent party
to confirm that the STX6 signal is one cohesive haplotype rather than a set of independent
false positives, and to quantify how much of the regional posterior mass any given analysis
method leaves unattributed.

### 4.5 Expression signatures: the brain count is reproduced under a stated filter order; the blood signature is fragile under covariate adjustment
Brain GSE160208: 58 of the 800 panel genes have no variance in frontal cortex and are not estimable; 441 of the 742 estimable genes are FDR < 0.05 (315 up, 126 down; 437 when the FDR is computed over all 800 genes, as in v0.4). Under the original authors' criteria (p < 0.05, q ≤ 0.06, |log₂FC| > 1) the count depends on the order of the filters: it is 184, the published count, when the magnitude filter is applied before the FDR, and 183 when the FDR is computed over the whole test universe (CCL4 is the borderline gene). We therefore report this as reproducing the published count under a stated filter order; an earlier comparison with the authors' supplementary gene list (August 2026, not repeated for this version) found the same top-ranked genes in each direction. The authors' q-values were not reproduced, and this is not an exact replication of their procedure. Blood GSE140069: 74 of the 939 miRNAs are constant across all samples and are not estimable. Among the 865 estimable miRNAs, unadjusted log₂-Welch yields 89 FDR-significant miRNAs (12↑/77↓; 84, 10↑/74↓, in the v0.4 universe of 939); OLS adjusting age+sex+RIN leaves **1** (hsa-miR-500a-3p) in either universe. That survivor is a detected/not-detected effect: the miRNA is above the detection floor in 27 of 57 cases and 46 of 48 controls, so its coefficient of −7.9 log₂ units reflects the detection rate rather than a several-hundred-fold change in abundance. The four discovery miRNAs retain direction and nominal significance (p = 7×10⁻⁴–4×10⁻²) but only hsa-miR-93-5p survives FDR within the detection-filtered universe (q = 0.048). Cases were on average 12.8 years older than controls (66.4 vs 53.6, Cohen's d = 1.07) with lower RNA integrity (RIN 5.59 vs 6.50, d = −0.71) — a textbook confounding structure that the original paper partially addressed (age via Partek GSA). We also fitted each covariate separately (OLS, 865 estimable miRNAs): the group-only model gives 92 FDR-significant miRNAs; adding age alone leaves 4, RNA integrity alone 28, sex alone 94, and all three 1 (v0.4 universe: 88, 4, 26, 85 and 1). All variance-inflation factors are below 1.4, so the coefficients are separately estimable. These are counts of tests crossing a threshold under different models. They show that the unadjusted signal does not survive adjustment for age and that RNA integrity alone already removes most of it; they are not additive, and they do not measure a proportion of the effect attributable to age. The corresponding attribution in v0.4 is withdrawn. Age-restricted analyses within age-overlapping strata (50–70 years, residual gap +2.7 years) leave 5–7 miRNAs, but are underpowered at 22–29 controls per stratum and bound rather than resolve any residual effect. Finally, an exploratory cross-compartment test (not performed by either original study) asks whether experimentally validated human targets of the four discovery blood miRNAs and of hsa-miR-500a-3p are over-represented among the up-regulated brain genes. With each miRNA's targets restricted to genes on the testable panel (N = 742, of which 315 are up-regulated), three miRNAs are testable: they have 13, 6 and 3 targets on the panel, of which 6, 3 and 1 are up-regulated (hypergeometric p = 0.50, 0.51 and 0.81); the other two have no validated target on the panel and cannot be tested. With so few targets and 42% of the panel up-regulated, the test has little power, and the null result neither supports nor argues against a relationship between the blood miRNAs and the cerebral transcriptional programme. (Version 0.4 ran this test with all genome-wide targets against N = 800, which gave incorrect expected counts and p-values.)


Figures 1–3 show the two expression analyses of this section.

![**Figure 1.** Frontal-cortex expression in GSE160208 (14 sCJD, 10 controls; NanoString 800-gene panel). Each point is one of the 742 estimable genes (Welch t-test on log₂ normalized intensities). Colour marks Benjamini–Hochberg FDR < 0.05 (red, higher in sCJD; blue, lower; 441 genes); the dashed line is the largest p-value with FDR < 0.05. Labels: the four most significant genes in each direction.](../pipeline/reports/figuras/volcano_gse160208.png)

![**Figure 2.** Whole-blood microRNAs in GSE140069 (57 sCJD, 48 controls). Each point is one of the 865 estimable miRNAs (OLS of log₂(x+1) on group, age, sex and RIN). Colour marks FDR < 0.05: only hsa-miR-500a-3p, whose coefficient reflects its detection rate rather than its abundance (see text). Labels: the six most significant miRNAs.](../pipeline/reports/figuras/volcano_gse140069.png)

![**Figure 3.** The 25 genes with the largest absolute difference in mean log₂ expression between sCJD and control frontal cortex (GSE160208), as per-gene z-scores across the 24 samples (10 controls, left; 14 sCJD, right). Genes are chosen by effect size, not by significance.](../pipeline/reports/figuras/heatmap_top_genes.png)

### 4.6 Colocalization: support for a causal variant shared by the STX6 GWAS signal and the brain STX6 eQTL
Colocalization within a single GTEx tissue is power-limited (largest eQTL |z| = 3.8 in either
tissue; concordant effect direction at 78–81% of variants). The five-cohort meta-eQTL is more
informative: it makes the lead GWAS variant a **genome-wide significant STX6 eQTL
(p = 7.60×10⁻⁴⁷; z = −14.4; five cohorts, I² = 48%)** with **89% effect-direction concordance**
across 390 harmonised variants (348/390). The lead GWAS variant is not the strongest eQTL in the
block: the smallest meta-eQTL p-value is at chr1:180,951,692 (p = 3.44×10⁻⁴⁷), and thirteen
further variants, the GWAS lead among them, have p-values within a factor of three of it.

Under the default `coloc` priors (p₁ = p₂ = 10⁻⁴, p₁₂ = 10⁻⁵) the posterior probabilities are
H₀ ≈ H₁ ≈ 0, H₂ = 7×10⁻⁶, **H₃ = 0.020 and H₄ = 0.980**. H₁ and H₂ are association with only one
of the two traits; H₃ is association with both through distinct causal variants; H₄ is association
with both through one shared causal variant. The analysis therefore supports a shared causal
variant, under the model's assumption of at most one causal variant per trait in the region.
Three qualifications belong with that number.

*Sensitivity to p₁₂.* p₁₂ is the only prior that separates H₄ from H₃. With p₁ = p₂ = 10⁻⁴, H₄ is
0.980 at p₁₂ = 10⁻⁵, 0.960 at 5×10⁻⁶ and 0.828 at 10⁻⁶. (The scenario p₁ = p₂ = 10⁻⁶, p₁₂ = 10⁻⁷,
which v0.4 called "conservative", raises the ratio p₁₂/(p₁p₂) from 10³ to 10⁵ and therefore
favours H₄; it gives 0.9998 and is not used as evidence.)

*Numerical robustness.* H₄ stays at 0.979–0.980 for effect-prior variances from 0.0016 to 0.1;
is 0.975 with DerSimonian–Laird random effects (Cochran's Q has p < 0.05 at 36 of the 390
variants, and I² > 50% at 51); 0.979–0.980 leaving out any one cohort; and 0.979 without both GTEx
tissues. CommonMind, ROSMAP and BrainSeq each give 0.978–0.979 on their own. The two GTEx tissues,
which share donors and are not independent cohorts, give 0.70 (frontal cortex, n = 175) and 0.57
(cerebellum, n = 209) on their own, with most of the remaining mass on H₁ (H₃ ≈ 0.05): a power
limitation of small single-tissue eQTL samples, not support for distinct variants.

*How much comes from the prior.* The associated variants form a block in near-perfect LD. If all
390 variants were statistically equivalent, the prior alone would give H₄/H₃ =
p₁₂/(p₁p₂(n−1)) ≈ 2.6; the observed posterior ratio is ≈ 48. Part of the separation between H₃ and
H₄ therefore comes from the prior, and the data sharpen it about 19-fold. Conditional on H₄, the
95% credible set for the shared variant contains 17 variants; the variant with the highest
posterior (chr1:180,951,692; 0.105) is not the GWAS lead (0.063).

*What this analysis does not show.* Colocalization tests for a shared causal variant. It does not
test mediation, and it does not show that STX6 expression lies on the causal path between the
variant and disease. The main analysis assumes a single causal variant per trait and does not model LD (the multi-signal analysis below does, with reference LD), and it uses
adult DLPFC and cerebellum, which only approximate the tissues and cell types affected in sCJD.
The result reproduces work already reported independently [1,4], which linked the STX6 risk locus
to STX6 expression using larger designs that include protein-level QTLs; we make no claim of
novelty.

*Neighbouring gene KIAA1614.* Open Targets Platform (data release 26.12) also reports
colocalization of this GWAS credible set with brain eQTLs for the neighbouring gene KIAA1614
(H₄ ≈ 0.97 in several GTEx v10 brain regions). We repeated the analysis for KIAA1614 with the same
five eQTL datasets, window, harmonization and priors (`relatorio_coloc_kiaa1614.md`). The KIAA1614
meta-eQTL points to a different variant: H₃ = 0.9997 and H₄ = 4×10⁻⁶, on the same 390 variants
that give H₄ = 0.9796 for STX6. Its strongest eQTL (chr1:180,901,122, rs12144934; p = 1.9×10⁻²⁰)
carries no GWAS signal (p = 0.85), and the 95% credible sets of the two genes share no variant.
GTEx v8 frontal cortex alone gives H₄ = 0.81 for KIAA1614, closer to the Open Targets result; the three
larger DLPFC cohorts pull the meta-analysis towards the main KIAA1614 eQTL. The full results deposited
with the multi-omic study [4] show the same split between datasets: H₄ for KIAA1614 is 0.98 in Mayo
temporal cortex and 0.85 in GTEx v8 cortex, but below 0.001 in ROSMAP. This does not exclude
KIAA1614. Under the single-causal-variant model, a weaker secondary KIAA1614 eQTL coinciding with
the GWAS signal would be masked (the KIAA1614 meta-eQTL z at the GWAS lead is −4.49, which partial
LD with the main eQTL could also produce). The multi-signal analysis below separates these signals.

*Several causal signals per trait (`relatorio_coloc_susie_stx6.md`).* Allowing up to ten causal
signals per trait (SuSiE-RSS with 1000 Genomes EUR reference LD; §3.5), the GWAS has one credible
set (22 variants, containing the lead) and the STX6 meta-eQTL one (18 variants, also containing the
GWAS lead); `coloc.susie` gives H₄ = 0.96 for that pair (p₁₂ = 5×10⁻⁶; 0.98 with p₁₂ = 10⁻⁵, the
same as the single-variant analysis). The KIAA1614 meta-eQTL has four credible sets, none of which
shares a variant with the GWAS set, and no pair colocalizes (highest H₄ = 0.0101 with p₁₂ = 5×10⁻⁶ and 0.020 with p₁₂ = 10⁻⁵; H₃ ≥ 0.91); one of the four
has no marginal association and may be an artefact of reference LD. Excluding palindromic variants,
restricting to variants present in all five cohorts or lowering the eQTL sample size to 1,000 leaves
these conclusions unchanged. The z-scores fit the reference LD closely for the GWAS (λ = 0.004) and
less closely for the meta-eQTL (λ = 0.095 for STX6), and no variant is flagged as a likely allele
switch. Reference LD can create or hide signals: a weak secondary GWAS signal could go undetected.
In 200 simulations per scenario with a second GWAS signal at a variant with r² < 0.2 to the lead
(`relatorio_poder_segundo_sinal_stx6.md`), SuSiE-RSS found it as a second credible set next to the
lead's in 25, 63, 112 and 141 of 200 runs for expected marginal z of 3, 4, 5 and 6 (one spurious
second signal in 200 single-signal runs); a blind independent run in R (its per-simulation table is versioned) gave 37, 67, 111 and 149. The
single GWAS signal therefore does not exclude a secondary signal of marginal z up to about 6. In addition, the meta-eQTL, which combines cohorts with different variant coverage, does not have a single
sample size. Within these limits, the data point to STX6 rather than KIAA1614 as the gene whose
brain expression shares the GWAS signal; this is colocalization, not mediation.

*Implementation check.* Per-variant posteriors from our implementation match the R package
`coloc.abf` (coloc 5.2.3) to within 2×10⁻¹⁵ on all 390 variants, and the summary posteriors match
(H₄ = 0.9796, H₃ = 0.0204). Version 0.4 reported H₃ = 0.995 from an erroneous formula; see the
correction notice at the top of this document.

### 4.7 Splicing: no significant cis-sQTL for STX6 detected in any of the five brain cohorts
The eQTL Catalogue release 8 provides leafcutter splicing-QTL summary statistics for the same five
brain cohorts. We scanned every significant intron-cluster whose cis window intersects the STX6
region, harmonised variants to the GWAS and ran the colocalization per cohort × cluster
(6 tests in total). **No significant cis-sQTL cluster for STX6 was detected in any of the five
cohorts** (0/5), in contrast to the strong expression QTL at the same lead variant
(p = 7.60×10⁻⁴⁷). The six tests concern intron clusters of neighbouring genes (KIAA1614, QSOX1
and ENSG00000230124), not of STX6. None reaches PP.H₄ > 0.8. The highest is 0.60, for a KIAA1614
cluster in GTEx cerebellum; it falls to 0.13 with p₁₂ = 10⁻⁶, has concordant effect direction at
only 21% of variants, and is not reproduced in the three other cohorts that carry the same
cluster (0.19, 0.05 and below 0.001). We do not interpret it as colocalization. (Version 0.4
reported all six as PP.H₄ ≈ 0, an artefact of the formula error, and applied a Bonferroni
threshold to posterior probabilities, which is not meaningful.)

The strength of this negative result is limited by the data available to it, and we do not claim
otherwise. The `cc` files contain only clusters with a significant cis signal: a cluster without
one is **invisible to this scan**, so a true but weak or underpowered sQTL
would produce the same output as a genuinely absent one. Absence of evidence in
significance-filtered files is not evidence of absence. The defensible statement is therefore
narrower than "splicing does not operate here": *among the clusters with a significant signal in
these five cohorts, we detected no splicing signal at STX6 to interpret.* A claim about the
relative importance of expression versus splicing at this locus would require either unfiltered
sQTL statistics or a cohort with adequate power for splicing effects.

### 4.8 Blind clumping rediscovers all published loci
The blind scan produced 35 independent clusters; the top three are exactly PRNP (chr20:4,672,307;
p = 1.62×10⁻¹⁵), GAL3ST1 (chr22:30,950,360; p = 6.18×10⁻¹⁰) and STX6 (chr1:180,961,245;
p = 7.51×10⁻⁹) — **3/3 known loci rediscovered without any locus hint**, in correct significance
rank. The strongest residual cluster (chr16:15,539,902, near BMERB1; p = 5.73×10⁻⁸) sits just below
the genome-wide threshold. **This is not a new locus**: the signal was recorded as subthreshold by
the original consortium [1] and the same variant was functionally prioritized by the independent
multi-omic analysis [4]. We re-observe it because an unbiased scan recovers it in the residual,
which is a useful check on the analysis rather than a discovery; it still requires independent
replication in a cohort with adequate power.

### 4.9 Ethics and scope
No individual-level human data were generated or obtained beyond public deposits; no patient-identifiable information was processed. This work is a verification contribution and makes no clinical claims.

## 5. Discussion

Our results deliver the three things an independent reanalysis can uniquely provide. First, **verification**: every number in the deposited sumstats parsed cleanly, all 41 genome-wide-significant variants sit exactly where the original consortium reported them, and genomic inflation is liminal and uniform across allele-frequency strata — the public record of the largest sCJD GWAS is trustworthy, and we publish the checksums and code to let anyone re-verify this in minutes.

Second, **an independent reproduction of the STX6 expression association, and of its
colocalization, using a different eQTL resource**. That genetically increased STX6 expression and
protein abundance in brain raise risk of sCJD is established work [4], which integrated eQTL and
pQTL data with SMR and colocalization across 43 authors; the same direction of association has
also been reported for Alzheimer disease protein abundance, where the evidence on causality was
conflicting between COLOC and SMR/HEIDI [9]. We do not claim this as a
discovery. What we add is a reconstruction from a different source: a five-cohort brain meta-eQTL
built from eQTL Catalogue data (2,009 samples), which makes the GWAS lead variant a
genome-wide significant STX6 eQTL (p = 7.60×10⁻⁴⁷) with concordant effect direction in 89% of
regional variants, and an approximate-Bayes-factor colocalization that gives a posterior
probability of 0.98 for a shared causal variant under the default priors — 0.83 with a ten-fold
smaller p₁₂, and stable to the effect prior, the meta-analysis model and the cohort set (§4.6).
This is corroboration of the published signal from an independent eQTL resource, not a new
mechanistic claim: colocalization supports a shared variant under a single-causal-variant model
and under a multi-signal model with reference LD (H₄ = 0.96), and is not evidence of mediation. Version 0.4 of this preprint reached the opposite reading
because of an error in our own colocalization formula (see the correction notice); we record
that plainly, because a reader of v0.4 would have been misled.

Third, **an independent reconstruction of the STX6 haplotype block from deposited statistics
alone**. Using only the summary statistics and no access to the original authors' fine-mapping
output, we recover rs3747957 [1,4] at its published p = 9.74×10⁻⁹ and effect direction, and show it
lies at r² = 0.99 from our own lead inside a single cluster carrying 98.1% of regional posterior
mass (§4.3, §4.4). This is a verification result rather than a discovery: the association and the
index variant were both already published [1,4]. What it establishes is that the deposited
statistics are complete and internally consistent enough to reproduce a published locus and its
local LD structure from scratch. It assigns almost all regional posterior mass (98.1%) to one
cluster, but it cannot say which of the variants in that cluster matters.

Fourth, **a cautionary quantification for biomarker research**. In the blood microRNA data for sCJD (Nat Commun 2020), the number of FDR-significant miRNAs falls from 89 without covariate adjustment (84 in the v0.4 test universe) to 1 after adjustment for age, sex and RNA integrity. Adding each covariate separately to the group-only model (92 significant) leaves 4 with age, 28 with RNA integrity and 94 with sex. Cases were 12.8 years older than controls (d = 1.07), so age and disease status are partly confounded by design. The counts show that the unadjusted signature does not survive adjustment for age; a comparison of counts across models is not an estimate of how much of the effect age explains, and we no longer state one. Directionality and nominal significance of the four discovery miRNAs survive — consistent with a genuine but weaker-than-presented signal. We stress this is not an accusation: the original authors adjusted age themselves; our contribution is making the divergence between unadjusted and adjusted analyses explicit and reproducible for future biomarker pipelines.

Methodologically, the statistical core of this project (Bayes factors, colocalization, the t distribution, Welch's test, Benjamini–Hochberg and least squares) is written in standard-library Python, which keeps it small and inspectable. The project as a whole is not dependency-free: it needs openpyxl to read one dataset, matplotlib and reportlab for figures and the PDF, pysam/htslib for remote eQTL queries, and NumPy, SciPy and statsmodels as test references, all pinned in `requirements.txt`; the GWAS file is not versioned and is fetched by script with an MD5 check. The lesson of the present correction is that a from-scratch core is only as reliable as the references it is tested against: the v0.4 colocalization passed a "validation" that compared two copies of the same wrong formula. The test suite now checks each central result against an independent reference (`coloc.abf` output, SciPy, statsmodels) or against explicit enumeration. With that safeguard, the approach still lowers the entry barrier for researchers in resource-limited settings, including in countries like Brazil where sCJD surveillance exists but prion-genetics capacity is thin.

Finally, our cluster-level credible analysis shows the STX6 signal is one cohesive LD block whose posterior mass concentrates on the lead haplotype rather than dispersing across independent false positives. Formal joint fine-mapping with individual genotypes remains the gold standard; we offer ours as the honest ceiling achievable from summary statistics alone.

## 6. Limitations
- Summary statistics without in-sample LD: joint fine-mapping (SuSiE-RSS, `coloc.susie`) uses 1000 Genomes EUR reference LD, whose discordance with the z-scores can create or hide signals (λ = 0.004 for the GWAS, 0.095 for the STX6 meta-eQTL), and has limited power for a weak second GWAS signal (112 of 200 simulated signals of marginal z = 5 detected); the single-variant fine-mapping is cluster-level only.
- Expression datasets lack individual-level covariates for GSE160208 (no age/PMI metadata).
- Our OLS implementation cannot reproduce Partek's gene-specific variance correction; differences in Section 4.5 may partly reflect estimator choice.
- The main colocalization (`coloc.abf`) assumes at most one causal variant per trait in the region and does not model LD; allowing several signals per trait (`coloc.susie`, reference LD) gives H₄ = 0.96 for STX6 and no colocalizing signal for KIAA1614. The H₄ posterior is sensitive to p₁₂ (0.98 with the default 10⁻⁵; 0.83 with 10⁻⁶), and within a block in near-perfect LD part of the H₃/H₄ separation comes from the prior. A high H₄ supports a shared causal variant; it is not evidence of mediation.
- The two GTEx tissues share donors and are not independent cohorts; on their own they give H₄ of 0.70 and 0.57. In the tested discrete sensitivity scenarios (independence, estimated ρ = 0.26, 0.50, 0.90 and 0.97), H₄ remains at or above 0.979; with a single GTEx tissue it is 0.9795–0.9796. In the ρ = 0.99 stress test, H₄ falls to 0.5973. The estimated ρ uses the selected |z| < 2 subset and may be biased. These grid points do not establish the result for every intermediate correlation or a continuous threshold between 0.97 and 0.99; they are sensitivity analyses, not an estimate of the actual error correlation. The check against `coloc.abf` validates the implementation, not the model.
- This version corrects an error that reversed the colocalization conclusion of v0.4. No statistical geneticist has reviewed the corrected §4.6.
- Brain eQTL cohorts (DLPFC/cerebellum, adult) only approximate the affected tissue and cell types in sCJD; cell-type-specific (e.g. microglial) eQTL may differ.
- Single-author independent initiative; peer review pending (bioRxiv DOI upon submission).

## 7. Data availability
**GWAS summary statistics.** GCST90001389 (6,314,492 variants, GRCh37; GWAS Catalog, EMBL-EBI).
**Expression datasets.** GSE160208 (brain, NanoString 800-gene panel) and GSE140069 (whole blood
small-RNA-seq), both from the NCBI Gene Expression Omnibus.
**LD reference.** 1000 Genomes Project Phase 3, accessed via the Ensembl REST `ld` endpoint (cluster-level fine-mapping) and as genotypes of the 503 European individuals from the project's FTP release (SuSiE-RSS; versioned extract `pipeline/data/ld_1000g_eur_stx6.tsv.gz`).

## 8. Code availability
All analysis code, reports containing every intermediate number, figure-generation scripts and
input checksums are version-controlled at https://github.com/BlackYuriJDU/dcj-study
(release `v0.5.4`; every release is archived on Zenodo, doi:10.5281/zenodo.22164909; the corrections described in this version
are recorded in `CORRECOES.md`). The inferential statistics — approximate Bayes factors and
colocalization, the t distribution, Benjamini–Hochberg FDR, Welch's test, ordinary least squares
— are implemented from first principles in standard-library Python and checked in the test suite
against independent references: `coloc.abf` 5.2.3 output for colocalization (§4.6), susieR 0.14.2 and `coloc.susie` output for multi-signal colocalization, and SciPy,
statsmodels and NumPy for the rest. External libraries: openpyxl (tabular input), matplotlib
(figures), reportlab (PDF), pysam/htslib (remote tabix access to eQTL summary statistics), and
NumPy, SciPy and statsmodels (tests). Versions are pinned in `requirements.txt`. The GWAS
summary-statistics file is not versioned: `pipeline/scripts/obter_gwas.py` downloads it from the
GWAS Catalog and verifies its MD5. `make relatorios` regenerates the analysis reports from the
committed scripts; the steps that need the GWAS file or network access (Ensembl, NCBI) are
separate targets.

## 9. Use of AI tools
AI-assisted tools (Claude, Anthropic) were used for code development, documentation and
editing. The author reviewed and verified all code, analyses and text and takes full
responsibility for the content. Because AI assistance was extensive, the results were checked
in three ways that do not depend on the same code: (i) the statistical core is tested against
reference implementations (R `coloc` 5.2.3, SciPy, statsmodels) in a test suite that runs on
every change; (ii) the per-variant colocalization posteriors were compared with R `coloc.abf`
directly (§4.6); (iii) later analyses were re-implemented blind by a second AI system from the
data and the questions alone, with answer keys written beforehand (repository folder
`verificacao/`). These checks test reproducibility, not judgement: no human reviewer with
statistical-genetics training has assessed this work yet.

## 10. References
1. Jones E, Hummerich H, Viré E, et al. Identification of novel risk loci and causal insights for
   sporadic Creutzfeldt–Jakob disease: a genome-wide association study. *Lancet Neurol*
   2020;19(10):840–848. doi:10.1016/S1474-4422(20)30273-8 (PMID 32949544; PMCID PMC8220892).
2. Areškevičiūtė A, Litman T, Broholm H, et al. Regional differences in neuroinflammation-associated gene
   expression in the brain of sporadic Creutzfeldt–Jakob disease patients. *Int J Mol Sci*
   2020;22(1):140.
   doi:10.3390/ijms22010140 (PMID 33375642).
3. Norsworthy PJ, Thompson AGB, Mok TH, et al. A blood miRNA signature associates with sporadic
   Creutzfeldt–Jakob disease diagnosis. *Nat Commun* 2020;11:3960.
   doi:10.1038/s41467-020-17655-x (PMID 32769986).
4. Küçükali F, Hill E, Watzeels T, et al. Multiomic analyses direct hypotheses for Creutzfeldt–
   Jakob disease risk genes. *Brain* 2025;148(9):3350–3363. doi:10.1093/brain/awaf032
   (PMID 39865733; PMCID PMC12404779).
5. Giambartolomei C, Vukcevic D, Schadt EE, et al. Bayesian test for colocalisation between
   pairs of genetic association studies using summary statistics. *PLoS Genet* 2014;10(5):e1004383.
   doi:10.1371/journal.pgen.1004383 (PMID 24830394).
6. Wakefield J. Bayes factors for genome-wide association studies: comparison with P-values.
   *Genet Epidemiol* 2009;33(1):79–86. doi:10.1002/gepi.20359 (PMID 18642345).
7. Benjamini Y, Hochberg Y. Controlling the false discovery rate: a practical and powerful
   approach to multiple testing. *J R Stat Soc Series B* 1995;57(1):289–300.
   doi:10.1111/j.2517-6161.1995.tb02031.x.
8. Zhang W, Lu T, Sladek R, et al. SharePro: an accurate and efficient genetic colocalization
   method accounting for multiple causal signals. *Bioinformatics* 2024;40(5):btae295.
   doi:10.1093/bioinformatics/btae295 (PMID 38688586).
9. Wingo AP, Liu Y, Gerasimov ES, et al. Integrating human brain proteomes with genome-wide
   association data implicates new proteins in Alzheimer's disease pathogenesis. *Nat Genet*
   2021;53(2):143–146. doi:10.1038/s41588-020-00773-z (PMID 33510477).
10. Minikel EV, Vallabh SM, Lek M, et al. Quantifying prion disease penetrance using large
    population control cohorts. *Sci Transl Med* 2016;8(322):322ra9.
    doi:10.1126/scitranslmed.aad5169 (PMID 26791950).
11. Kerimov N, Hayhurst JD, Peikova K, et al. A compendium of uniformly processed human gene
    expression and splicing quantitative trait loci. *Nat Genet* 2021;53(9):1290–1299.
    doi:10.1038/s41588-021-00924-w (PMID 34493866).
12. GTEx Consortium. The GTEx Consortium atlas of genetic regulatory effects across human
    tissues. *Science* 2020;369(6509):1318–1330. doi:10.1126/science.aaz1776 (PMID 32913098).
13. Wallace C. A more accurate method for colocalisation analysis allowing for multiple causal
    variants. *PLoS Genet* 2021;17(9):e1009440. doi:10.1371/journal.pgen.1009440 (PMID 34587156).
14. Zou Y, Carbonetto P, Wang G, Stephens M. Fine-mapping from summary data with the "Sum of Single
    Effects" model. *PLoS Genet* 2022;18(7):e1010299. doi:10.1371/journal.pgen.1010299 (PMID 35853082).
15. 1000 Genomes Project Consortium. A global reference for human genetic variation. *Nature*
    2015;526(7571):68–74. doi:10.1038/nature15393 (PMID 26432245).

---
*Figures 1–3 are generated by `pipeline/scripts/gera_figuras.py` into `pipeline/reports/figuras/`. Fine-mapping numbers from relatorio_finemap_loci.md v2 and
relatorio_lambda_gc.md. Colocalization checked against `coloc.abf` 5.2.3; the other inferential
statistics are checked against SciPy and statsmodels in the test suite.*
