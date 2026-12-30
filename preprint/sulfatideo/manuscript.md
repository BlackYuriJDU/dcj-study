# The sporadic Creutzfeldt–Jakob disease risk signal at *GAL3ST1* is shared with circulating sulfatide and with white-matter microstructure

**Arthur Araújo da Silva**: Independent Researcher, Brazil. ORCID [0009-0002-6850-5120](https://orcid.org/0009-0002-6850-5120)
Correspondence: arthur@lithofoundation.org

*Preprint, version 3, 2026-12-29. Not peer-reviewed. Licence: CC BY 4.0. Changes from [version 2](https://doi.org/10.5281/zenodo.25705923): a limitation on linkage disequilibrium between the two leading variants (§5), with matching sentences in the abstract and §3.1; and §3.7, which in versions 1 and 2 said that no *GAL3ST1* protein QTL was available, now reports a test of that layer in cerebrospinal fluid and serum, with a new colocalization at *STX6*, the calibration locus; §5 carries its limits and §7 says how its plan was, and was not, followed. Eight references were added. No result or number from version 2 changed.*

> **Independent data-organization initiative.** This work uses only publicly deposited, anonymized
> summary statistics. It involves no patient-identifiable data and makes no clinical claim.

> **Review pending.** No one with formal training in statistical genetics has reviewed this work.

> **Use of AI.** Most of the code and text were written with AI assistance (Claude, Anthropic)
> under the author's direction (§8). A second AI system re-did the blood colocalization and the Mendelian
> randomization without seeing our numbers. Section 7 states what was pre-specified, what was
> changed and what was decided after seeing data.

## Abstract

**Background.** *GAL3ST1*, which encodes the only enzyme that sulfates galactosylceramide to make
sulfatide, is one of three replicated risk loci for sporadic Creutzfeldt–Jakob disease (sCJD) [1].
The index variant rs2267161 is a common missense change (p.Val29Met) and has published
associations with blood sulfatide species [2]. What has not been tested is whether the risk signal
and a measured sulfatide signal are the *same* signal, whether the association is specific to
sulfatide among glycosphingolipids and to *GAL3ST1* among risk loci, and whether the signal reaches
any brain phenotype.

**Methods.** We colocalized the sCJD GWAS (GCST90001389; 4,110 cases, 13,569 controls [1]) with
circulating sulfatide and six sulfatide species from a serum lipidomic GWAS (n = 6,057 [3]), with
three neutral hexosylceramides as lipid controls, with one brain sulfatide species (n = 1,016 [4]),
and with six white-matter microstructure GWAS from UK Biobank (n ≈ 20,859 [5]), using approximate
Bayes factor colocalization [6,7] with sensitivity to the shared-variant prior. We tested
specificity at the *PRNP* and *STX6* risk loci and at *FADS1/2*, a lipid locus that also raises
sulfatide. We ran two-sample Mendelian randomization with circulating sulfatide as exposure,
excluding the *GAL3ST1* region, and we examined cell-type eQTLs for *GAL3ST1* and *UGT8* in eight
brain cell types [8]. Both analyses were pre-registered and the pre-registrations were published in
a public commit before the data were read; one hypothesis is declared post hoc (§7).

**Results.** The sCJD risk signal and circulating total sulfatide are compatible with a single
shared causal variant (PP.H4 0.999; 0.990 at p12 = 10⁻⁶), although two distinct variants in high
linkage disequilibrium cannot be excluded (§5), with rs2267158 the lead variant in both
traits and the risk allele raising sulfatide. Five of six sulfatide species behave the same way
(PP.H4 0.9986–0.999); d18:1/24:1 without hydroxylation does not (0.027). The three
hexosylceramides do not colocalize (0.0092–0.0095), nor does sulfatide with *PRNP* (0.017) or
*STX6* (0.021). Conditioning on the lead leaves no secondary risk signal, and the pre-registered
multi-signal analysis gives the same answer (PP.H4 0.9991). Mendelian randomization outside the
locus points the same way but is fragile and exploratory (inverse-variance weighted 0.240, SE 0.077,
p = 0.0020, seven instruments; Egger intercept 0.018, SE 0.048): dropping the instrument 57 kb
upstream of *UGT8*, the enzyme immediately upstream in the pathway, takes it to p = 0.056, and
dropping that one and the instrument on chromosome 17 to p = 0.34. In the living brain, the *GAL3ST1* signal
is shared with white-matter microstructure in all six imaging traits (PP.H4 0.999 against both
sulfatide and risk; at least 0.998 when several signals per trait are allowed); the sulfatide-raising allele lowers the intra-cellular volume fraction (ICVF,
z −7.7 to −9.3) and raises mean diffusivity (z +5.8, +6.1). We could not confirm that pattern at the
other sulfatide loci: at *UGT8* the imaging signs agree but no imaging signal can be resolved, and at
*FADS1/2* they are reversed, weakly, with no imaging signal shared with sulfatide. Of
eight brain cell types, *GAL3ST1* and *UGT8* are tested only in oligodendrocytes and OPCs/COPs, and
no eQTL colocalizes with risk, as expected for a missense mechanism [2]. The protein layer, which earlier
versions of this article left untested, is indeterminate: there is no cis signal for *GAL3ST1* protein in
cerebrospinal fluid or serum (PP.H4 0.028 and 0.023), and the serum file had probability 0.99 of
reaching |z| ≥ 4 for an effect of 0.12 SD, but the assay itself could not be checked for this protein.
At *STX6*, the locus used to calibrate that panel, the sCJD risk allele goes with more syntaxin-6 in the
same cerebrospinal fluid (+0.121 SD, z +5.23, p = 1.7 × 10⁻⁷) and the two signals colocalize (PP.H4 0.980);
that protein association does not reach the 5 × 10⁻⁸ its source study required.

**Conclusion.** At *GAL3ST1* one genetic signal is shared by sCJD risk, circulating sulfatide and
white-matter microstructure in healthy adults. Colocalization is not mediation. Whether raising
sulfatide by other routes does the same to white matter or to risk is not established, and the direct
brain-sulfatide test remains indeterminate.

## 1. Introduction

Three loci are replicated risk factors for sCJD: *PRNP*, *STX6* and *GAL3ST1* [1,9]. *PRNP* acts
through the prion protein itself; for *STX6* there is now substantial evidence that risk acts
through raised expression in oligodendrocytes [2]. For *GAL3ST1* the proposed mechanism is the
enzyme's product: galactose-3-O-sulfotransferase 1 is the only enzyme that sulfates
galactosylceramide to make sulfatide, a major myelin lipid, and the index variant is a common
missense change rather than an expression-changing one [2].

Published work has already reported that this variant is associated with blood sulfatide levels,
with the risk allele raising them [2, citing 3]. An association of the same variant with two traits
is weaker evidence than it looks: two distinct causal variants in linkage disequilibrium produce
the same pattern. What has not been reported is a formal test that the two signals are one, nor
whether the association is specific to sulfatide among related glycosphingolipids and to *GAL3ST1*
among the risk loci, nor whether the signal reaches a brain phenotype measured in people.

We report those tests. We also report a secondary analysis, pre-registered and null, of pleiotropy
between sCJD and six other neurodegenerative diseases.

## 2. Methods

### 2.1 Data

| Trait | Accession | Source | Build | n |
|---|---|---|---|---|
| sCJD risk | GCST90001389 | Jones et al. 2020 [1] | GRCh37 | 4,110 / 13,569 |
| Total circulating sulfatide | GCST90025214 | Cadby et al. 2022 [3] | GRCh37 | 6,057 |
| Sulfatide d18:1/16:0, 16:0(OH), 24:0, 24:0(OH), 24:1, 24:1(OH) | GCST90025134–39 | [3] | GRCh37 | 6,057 |
| Mono-, di-, trihexosylceramide | GCST90025203, 193, 217 | [3] | GRCh37 | 6,057 |
| Brain sulfatide d18:1/24:1 | GCST90318542 | Wang et al. 2024 [4] | GRCh38 | 1,016 |
| ICVF: ProbtrackX fma; TBSS genu, body of corpus callosum, posterior limb of internal capsule R | GCST90004385, 90004329, 90004330, 90004345 | Smith et al. 2021 [5] | GRCh38 (harmonised) | 20,859 |
| MD: TBSS cingulum hippocampus R; ProbtrackX fmi | GCST90004063, 90004230 | [5] | GRCh38 (harmonised) | 20,860 |
| Cell-type cis-eQTL, 8 brain cell types | Zenodo 6104982 [10] | Bryois et al. 2022 [8] | GRCh37 | ≈192 donors |
| Protein in cerebrospinal fluid (§3.7): *GAL3ST1*, syntaxin-6, prion protein | GCST90427447, 90421275, 90426756 | Western et al. 2024 | GRCh38 (harmonised) | 3,506 |
| Protein in serum (§3.7): *GAL3ST1*, *STX6*, *PRNP* | GCST90090264, 90086509, 90089487 | Gudjonsson et al. 2022 | GRCh38 (harmonised) | 5,353; 5,346; 5,351 |
| *GAL3ST1* protein, direction only (§3.7) | GCST90238999, 90444010 | Surapaneni et al. 2022; Kuliesius et al. 2025 | GRCh38 (harmonised) | 466; 200 |

*Abbreviations.* eQTL, expression quantitative trait locus; FDR, false-discovery rate; fma and fmi, forceps major and
minor; GWAS, genome-wide association study; ICVF, intra-cellular volume fraction; LD, linkage disequilibrium; MD, mean
diffusivity; OPCs/COPs, oligodendrocyte precursor cells and committed oligodendrocyte precursors; PP.H0 to PP.H4,
posterior probabilities that neither trait has a signal in the window (H0), only the first (H1), only the second (H2), both with
different causal variants (H3), or both with the same one (H4); PSP, progressive supranuclear palsy; SE, standard error; TBSS,
tract-based spatial statistics; TWAS, transcriptome-wide association study.

The lipidomic traits are rank-based inverse-normal transformed residuals [3], so their effect sizes
are per standard deviation. The brain sulfatide trait is not on that scale (its implied standard
deviation is about 0.22), so for it we rebuilt the effects from z, allele frequency and n. File
checksums are in the repository (§6); for the imaging files, of which only the four windows were read
over the network, they are the MD5 values published by the EBI.

Two practical points cost us time and are worth stating for anyone reusing these files. First, the
GWAS Catalog harmonised files carry GRCh38 coordinates even when the file name says GRCh37; we
recovered GRCh37 positions by merging with the non-harmonised file on chromosome, alleles, p and
beta, and verified the result on named variants. Second, the column order of harmonised files is
not constant across accessions, so our reader maps columns by header name.

### 2.2 Colocalization

Approximate Bayes factor colocalization [6,7] with prior variance W = 0.2² on the log-odds and on
the standardized quantitative traits, per-variant priors p1 = p2 = 10⁻⁴ and p12 = 10⁻⁵, and
sensitivity at p12 = 10⁻⁶ reported for every pair. The plan for the protein layer (§3.7) fixed 0.15² for
the protein traits instead; with 0.2² their PP.H4 is 0.022 and 0.018 at *GAL3ST1* (cerebrospinal fluid and
serum) and 0.980 at *STX6* in cerebrospinal fluid. Windows: *GAL3ST1* chr22:30,700,000–31,200,000;
*UGT8* chr4:115,200,000–115,750,000; *FADS1/2* chr11:61,350,000–61,850,000; *PRNP*
chr20:4,400,000–4,950,000 (GRCh37). Alleles were oriented to the sCJD effect allele, strand flips
handled. In the imaging windows, palindromic variants with minor allele frequency 0.42–0.58 were dropped,
as pre-registered; in the blood windows they were kept, which cannot change a Bayes factor that
depends on z². We report PP.H0 to
PP.H4 and the z-score of each trait at the lead, so that a low PP.H4 can be read as indeterminate
rather than negative. For more than one causal signal we used two routes. At *GAL3ST1* the
pre-registered `coloc.susie` [11], on credible sets from SuSiE-RSS [12], was run with reference linkage disequilibrium from the 503
European individuals of 1000 Genomes phase 3 [13] (susieR 0.14.2, coloc 5.2.3). We later ran the same
analysis on the *GAL3ST1*, *UGT8* and *FADS1/2* imaging windows, after seeing the single-signal
results, with the reading rules published beforehand (§7). We also used approximate conditional analysis
(z_cond = (z_j − r·z_lead)/√(1 − r²)) on allele-aligned dosages of the same panel, which tests one
secondary signal at a time. Neither route uses in-sample linkage disequilibrium, which the
deposited studies do not provide.

### 2.3 Mendelian randomization

Exposure: total circulating sulfatide. Instruments: the 712 variants with p < 5×10⁻⁸, of which 639
matched the sCJD GWAS by GRCh37 position; pruned in 1 Mb windows against the same European panel;
the region chr22:30,400,000–31,500,000 excluded. The pre-registration fixed r² < 0.001, which
leaves seven instruments; the first run used r² < 0.01, which leaves eight, and that undeclared
deviation is logged (§7). We report both. Estimators: per-instrument Wald ratio, inverse-variance
weighting, weighted median and MR-Egger [14], with Cochran's Q, leave-one-out and leave-two-out.
One instrument, chr17:37,400,025, is palindromic (C/G) and the exposure study publishes no allele
frequency; we checked its orientation against its non-palindromic neighbours in linkage
disequilibrium.

### 2.4 Cell-type expression

For each of the eight cell types in [8] we extracted every tested *GAL3ST1* and *UGT8* cis pair in
the two windows, with positions from the study's own GRCh37 SNP file, and derived standard errors
from p and beta as in our earlier work on *STX6*. Cell types in which a gene is not tested are
cell types in which it did not pass the study's expression filter.

### 2.5 Secondary analysis: pleiotropy

Conditional and conjunctional false-discovery rate between sCJD and Alzheimer's disease,
Parkinson's disease, amyotrophic lateral sclerosis, dementia with Lewy bodies, progressive
supranuclear palsy and multiple system atrophy, with adult height as a negative control, 100
iterations of random LD pruning, 100 block permutations per trait as the null, and colocalization
of every candidate. Thresholds and excluded regions were fixed in the pre-registration.

### 2.6 Sample sizes and how results are read

We chose no sample size: each is that of the public study. What a test can resolve is read from its
posterior probabilities, with thresholds fixed in the pre-registration: PP.H4 ≥ 0.8 is a shared variant and PP.H3 ≥ 0.8
is two different variants. When PP.H1 dominates, the second trait shows no signal, which is informative only if
the study could have seen one. The hexosylceramides meet that condition: they were measured in the same 6,057 people, with the
same standard error at the lead (0.02) as total sulfatide. The brain sulfatide study (n = 1,016) meets it only in part. In
standard-deviation units its standard error at rs2267161 is 0.047, so an effect as large as the one on total
blood sulfatide (0.21) would give |z| ≈ 4.5, while one as small as that on the same species in blood
(0.026) would give |z| ≈ 0.6 and be missed. We did this calculation after seeing the data.

## 3. Results

### 3.1 Risk and circulating sulfatide are one signal

In the *GAL3ST1* window, 1,529 variants pair between the two studies. The posterior probability of
a single shared causal variant is 0.999 (0.990 at p12 = 10⁻⁶), with PP.H3 0.001. Because the two
leading variants are in high linkage disequilibrium, this value does not by itself exclude two
distinct causal variants, one per trait (§5). The lead variant
is rs2267158 in both traits (z −6.19 for risk, −10.5 for sulfatide on the same allele), and the
risk allele is the sulfatide-raising allele (Figure 1). The pre-registered multi-signal analysis agrees: the
risk trait has one credible set, holding only rs2267158 and rs2267161, while circulating sulfatide
has two; the first is the same pair, pairing with risk at PP.H4 0.9991 (0.9915 at p12 = 10⁻⁶), and
the second, 236 kb away, is not shared (PP.H3 0.93, PP.H4 0.0015). By Open Targets, rs2267158 lies 262 bp from *GAL3ST1*;
the next protein-coding genes are *SEC14L6* at 7.6 kb, *PES1* at 22.3 kb, *SEC14L4* at 48.7 kb and
*TCN2* at 52.8 kb. Proximity is not gene assignment, and *TCN2* has been nominated at this locus as
a single-cohort TWAS hit [2].

![**Figure 1.** The *GAL3ST1* window in four traits. Each point is a variant; colour is its r² with rs2267158 (diamond) in 503 European individuals of 1000 Genomes; the 12 variants absent from that panel are grey. The same two variants, rs2267158 and rs2267161, lead sCJD risk (a), circulating total sulfatide (b) and white-matter ICVF (c), and are not associated with monohexosylceramide (d). The second sulfatide signal is marked in b. The dashed line is p = 5 × 10⁻⁸. P-values are as published in a, b and d, and computed from z in c. Bottom: protein-coding genes (Ensembl, GRCh37; two unnamed gene models are omitted).](figure1_gal3st1.png)

### 3.2 Specificity

Five of the six sulfatide species colocalize with risk with PP.H4 0.9986–0.999 and concordant
direction: d18:1/16:0, d18:1/16:0(OH), d18:1/24:0, d18:1/24:0(OH) and d18:1/24:1(OH). In two of
these the trait lead is rs2267161 rather than rs2267158; the two variants are in high linkage
disequilibrium (r = 0.958 in the European panel). The
exception is d18:1/24:1 without hydroxylation (PP.H4 0.027; trait z −1.6 at the lead), so
hydroxylation alone does not separate the species: d18:1/24:0 without hydroxylation colocalizes and
d18:1/24:1 does not.

The three neutral glycosphingolipids do not colocalize: monohexosylceramide PP.H4 0.0095 (trait z
−0.28 at the lead), dihexosylceramide 0.0093 (−0.08), trihexosylceramide 0.0092 (−0.00).
Monohexosylceramide includes galactosylceramide, the substrate that GAL3ST1 sulfates; the locus
moves the sulfated product without a detectable effect on the substrate pool.

Circulating sulfatide does not colocalize with the other two sCJD risk signals: PP.H4 0.017 at
*PRNP* (1,580 pairs) and 0.021 at *STX6* (984 pairs).

### 3.3 One causal signal in the risk trait

Conditioning on rs2267158 leaves a maximum |z| of 3.02 across 1,516 variants in the risk trait, so
there is no secondary risk signal in the window. The sulfatide trait retains a weak independent
signal 236 kb away (rs1040422, conditional z 4.44, r = −0.02 with the lead), which has no risk
effect (p = 0.89); `coloc.susie` finds the same two sulfatide signals and shares only the first.
The single-causal-variant assumption therefore holds where it matters here. Post hoc, we compared
the Wald ratio of the two sulfatide signals: 0.83 (SE 0.14) at the lead against −0.04 (SE 0.32) at
the second signal, a difference of z = 2.51 (p = 0.012); with each signal adjusted for the other,
0.81 (SE 0.15) against −0.09 (SE 0.30), p = 0.008. The second signal is weak (p = 2.9×10⁻⁶,
below genome-wide significance) and sits in an intron of *OSBP2*, so it may act by another route;
as far as it goes, it points to the enzyme rather than to the blood level.

### 3.4 Mendelian randomization outside the locus: same direction, fragile

**This arm is exploratory.** It points the same way as the locus, and it rests on two instruments.

With the *GAL3ST1* region removed and the pre-registered pruning (r² < 0.001), seven instruments
give an inverse-variance-weighted estimate of 0.240 (SE 0.077; p = 0.0020), an odds ratio of 1.27
per standard deviation of circulating sulfatide; Cochran's Q is 8.82 (p = 0.18) and the MR-Egger
intercept 0.018 (SE 0.048). At r² < 0.01, which is what the first run used, eight instruments give
0.222 (SE 0.074; p = 0.0029), weighted median 0.269, Q 9.53 (p = 0.22, I² 27%), Egger intercept
0.010 (SE 0.045). The cis Wald ratio at *GAL3ST1*, from rs2267158, is larger (0.804, SE 0.130), as
expected for an instrument discovered in the outcome study itself.

What breaks it. Dropping the chromosome 4 instrument takes the estimate to p = 0.056 (0.070 at
r² < 0.01); dropping that one and the chromosome 17 instrument takes it to p = 0.34 (0.37), the worst of the
21 pairs; the other four pairs that include chromosome 4 give p from 0.016 to 0.11. Every
leave-one-out estimate stays positive (0.176 to 0.297), but two instruments carry the result. The chromosome 4
instrument, rs1460784, lies 56.9 kb upstream of *UGT8*, the galactosyltransferase that makes
GAL3ST1's substrate, and its sulfatide-lowering allele lowers risk (Wald ratio +0.392, SE 0.143,
p = 0.006). The chromosome 17 instrument, rs8076462, near *FBXL20*, points the same way (+0.658,
SE 0.243, p = 0.007). It is palindromic, but linkage disequilibrium supports its orientation: all 81
non-palindromic variants with r² ≥ 0.95 to it have Wald ratios of the same sign and size (0.62 to 0.71).

The two *APOE* instruments, which move circulating sulfatide strongly, have no effect on risk
(+0.004 and −0.000). That argues against generic lipoprotein confounding, and it argues just as
much against the idea that any change in blood sulfatide changes risk. The lipidomic study itself
flags *APOE* and *FADS* as regions where its adjusted estimates may be biased [3].

### 3.5 White-matter microstructure in the living brain

The one public brain sulfatide GWAS does not resolve the brain question: at n = 1,016 and for the
single species that does not colocalize in blood, PP.H1 is 0.89 and PP.H4 0.025. At the shared
variant the brain z is −0.87 on the risk-lowering allele, so the direction is concordant and far
from significant. In standard-deviation units the brain effect is −0.04 (95% CI −0.13 to 0.05). That leaves
out an effect as large as the one on total blood sulfatide (−0.21 for the same allele), but not one of the
size seen for the same species in blood (−0.026). The colocalization test is indeterminate, not negative.

We therefore used a brain phenotype with twenty times the sample. At *GAL3ST1*, all six imaging
traits colocalize with PP.H4 0.999 both against circulating sulfatide (0.989–0.990 at p12 = 10⁻⁶)
and against risk (0.987–0.991). With several signals allowed per trait, each imaging trait has a
credible set holding only rs2267158 and rs2267161, and that set pairs with the risk set at PP.H4
0.9989–0.9991 and with the main sulfatide set at 0.9984–0.9994. Two ICVF traits have a second, low-purity
set that is not shared with risk (PP.H4 at most 0.007), and the second sulfatide signal is not seen in
any imaging trait. At rs2267161, the variant fixed in the pre-registration, oriented to the sulfatide-raising allele, ICVF
falls (z −8.53, −7.69, −9.29, −8.26) and mean diffusivity rises (z +6.06, +5.81). The six traits
come from one cohort and from overlapping tracts; they are one correlated readout, with ICVF and MD
as two views of it, not six replications. This part reproduces, with our own code, the published
colocalizations of this credible set with brain imaging that are already visible in Open Targets.

### 3.6 The pattern is not confirmed at other sulfatide loci

If the exposure were the sulfatide level, every locus that raises it should move white matter the
same way. Neither of the other two sulfatide loci shows that clearly. At *UGT8*, all six signs match
the prediction (ICVF z −0.90 to −2.41, MD +0.91, +1.07), but colocalization does not support a shared
variant (PP.H4 0.005–0.077, PP.H1 0.50–0.96) and no imaging trait has a credible set in the window.
In five of the six traits the imaging peak is the same variant inside *UGT8* (chr4:115,534,729), not the
sulfatide lead (r = 0.26): |z| 3.55 to 3.76 for ICVF and 4.39 for MD in the forceps minor, 3.03 to 4.26
after conditioning on the lead. That hints at an imaging signal at *UGT8* other than the sulfatide one,
below genome-wide significance. This arm is suggestive only.

At *FADS1/2*, rs174577 raises sulfatide (z +6.5) and has no risk effect (z −0.57), and the imaging
signs are the opposite of the prediction (ICVF z +2.79 to +3.31, MD −1.91, −2.60). The single-signal
test gives a moderate PP.H4 with sulfatide in the corpus callosum (0.60 and 0.64), but the multi-signal
test does not support sharing: five of the six imaging traits have no credible set in the window, those
two included, and in the sixth, the internal capsule, the imaging signal is 90 kb from the sulfatide lead
and distinct from it (PP.H3 0.994, PP.H4 0.0001). We therefore read *FADS1/2* as a failure to
confirm the pattern, not as evidence that it reverses.

At *PRNP*, the largest risk locus, no imaging trait moves (all |z| ≤ 1.0), so the white-matter signal
is not a general feature of sCJD risk loci. Four loci in one imaging cohort cannot isolate a pathway, and
*FADS1/2* is strongly pleiotropic.

### 3.7 Cell types, and the protein layer

Of the eight brain cell types in [8], *GAL3ST1* and *UGT8* pass the expression filter only in
oligodendrocytes and OPCs/COPs; in the other six no cis pair is tested at all. An expression filter
is not a measurement of expression, but it is what the study's own pipeline says about where these
genes are detectable. No eQTL colocalizes: *GAL3ST1* against risk gives PP.H4 0.032 in
oligodendrocytes and 0.064 in OPCs/COPs with PP.H1 0.88–0.90, and the eQTL z at the risk lead is
−0.76 and −1.32. The same holds in the wider test against the deposit [15] of [2]: across its 13
expression datasets the risk signal does not colocalize with *GAL3ST1* expression anywhere
(maximum PP.H4 0.086, in oligodendrocytes), and of the 15 named protein-coding genes within 250 kb
of the lead, 14 were tested and none reaches 0.8 (the highest are *MTFP1* in microglia at 0.69 and
*RNF215* in frontal cortex at 0.53). This is what a missense mechanism predicts [2]. At *UGT8* the
largest eQTL |z| anywhere in the window is 2.6, so that test is uninformative.

The protein layer is now tested, under a plan of its own (§7). Contrary to what
versions 1 and 2 of this article said, a serum *GAL3ST1* protein GWAS is public (GCST90090264 [16]:
aptamer measurement in 5,353 of 5,368 elderly Icelanders), and so is one in cerebrospinal fluid
(GCST90427447 [17]: 6,361 proteins in 3,506 samples, 1,243 of them from cognitively normal
controls and 2,263 from people with Alzheimer's disease or another neurodegenerative disorder); the deposit of [2] carries no *GAL3ST1*
protein result either. Two small files, from 466 African Americans [18] and 200 Shetland islanders [19], can
only suggest a direction, and at the risk lead both intervals include zero. Two larger studies with the same assay are public
and were not analysed here: deCODE, in 35,559 Icelanders [20], whose full files are behind a request form and whose
table of significant associations lists 14 for this protein, all in trans; and Fenland, in 10,708 people [21], whose
full files are on Synapse (syn53002885) under terms the user must accept. Against risk both of the files we did analyse at useful size are indeterminate.
There is no cis protein signal in either file (largest |z| in the window 3.56 in CSF and 2.84 in
serum), PP.H4 is 0.028 and 0.023 with the posterior mass on PP.H1 (0.75 and 0.92), and at the risk
lead the effect per risk-raising allele is −0.031 SD (95% CI −0.081 to +0.019) in CSF and −0.023
(−0.061 to +0.015) in serum, while the same allele raises circulating sulfatide by 0.21 SD (another trait, cohort and
transformation). The
serum file would have reached |z| ≥ 4 for an effect of 0.10 SD with probability 0.86 and for one of
0.12 SD with 0.99 (0.36 and 0.77 at genome-wide significance), so effects of that size are unlikely;
what excludes 0.10 SD is the interval at the lead rather than the power, and below 0.05 SD nothing
is excluded. Two readings stay open that
these data cannot separate, because every *GAL3ST1* protein GWAS we found is an aptamer measurement:
the missense may leave the measured abundance unchanged, or the aptamer may not track this protein
in fluid, and its authors note that a cis signal whose lead is a protein-altering variant may
reflect aptamer binding rather than protein level [16]. The panel is not blind, however. At *STX6*, included in the plan
for calibration and not as a question of its own, the sCJD risk allele in the same CSF atlas goes with more syntaxin-6 (+0.121 SD, 95% CI +0.076 to
+0.167, z +5.23, p = 1.7 × 10⁻⁷), and there risk and protein colocalize (PP.H4 0.980, 0.827 at
p12 = 10⁻⁶; one credible set per trait by `coloc.susie`, both at the risk lead), which agrees in
direction with [2], where genetically raised syntaxin-6 in brain goes with risk (PP.H4 0.9917 in ROSMAP dorsolateral
prefrontal cortex, from its deposit [15]). This association is below the threshold its own source study used to call a
cis-pQTL (p < 5 × 10⁻⁸ within 1 Mb of the transcription start site [17]): it is p = 1.8 × 10⁻⁷, and
the smallest p among the 5,178 variants in that region of the same file is 1.4 × 10⁻⁷. It survives a Bonferroni correction within the window tested here, and it is what the
pre-registered calibration rule asked for, but it is not a genome-wide-significant pQTL. So the same
assay platform, in the same fluid and cohort, detects a cis protein effect of 0.12 SD at another sCJD
locus at this threshold; what it does not detect is one at *GAL3ST1*.

### 3.8 Secondary analysis: no pleiotropy with six neurodegenerative diseases

Conjunctional FDR candidates between sCJD and each of the six diseases do not exceed the
block-permutation null for any trait (empirical p 0.11–1.0); adult height, the negative control,
yields as many candidates; and no candidate reaches PP.H4 ≥ 0.8 (maximum 0.58). The positive
control, *STX6* with progressive supranuclear palsy, was not recovered either (conjFDR 0.69, PP.H4
0.28), because the only public PSP file has 446 cases. The analysis is therefore underpowered
rather than negative, and we report it as a null that should not be read as evidence of absence.

## 4. Discussion

The useful result is the conjunction. One signal at *GAL3ST1*, carrying rs2267158 and the missense
rs2267161, is compatible with being the single causal signal behind the sCJD risk signal, the circulating sulfatide signal and a
white-matter microstructure signal in about 20,900 healthy adults, while the same exposure does not
colocalize at the other two risk loci and the locus does not move the neutral glycosphingolipids
either side of the sulfation step. Independently of that locus, raising circulating sulfatide is
associated with higher risk, with no sign of directional pleiotropy, but that estimate rests on two
instruments and collapses without them, so it is a direction rather than a measurement.

The simplest mechanistic reading, in which the circulating level is the exposure, is not supported
beyond *GAL3ST1*. *FADS1/2* and *APOE* move sulfatide with no detectable effect on risk, nor does the second
sulfatide signal near *GAL3ST1*, and in white matter neither of the two other sulfatide loci we tested shares
a signal we can resolve. None of this refutes a role for sulfatide: *FADS1/2* changes acyl-chain
desaturation across every lipid class, so its effect on total sulfatide is not the same intervention as
changing flux through the sulfation step. That is a hypothesis, not a result. The one species that does
not follow the locus is monounsaturated and non-hydroxylated, which is where we would test it first.

A tension with the experimental literature deserves emphasis. In mice, adult-onset depletion of
sulfatide produces axonal degeneration with relative myelin sparing [22]. ICVF is an axonal-density
measure rather than a myelin measure, so the human readout is of the right kind; but the human
allele that *raises* sulfatide is the one associated with lower ICVF. Either the relationship is
non-monotonic, or the allele's effect in oligodendrocytes is not well summarized by the circulating
level. Nothing in our data settles this.

Finally, what this does not do. It does not close the brain question. White matter in healthy UK
Biobank participants is neither *GAL3ST1* expression in brain nor sCJD tissue, and the only direct
brain sulfatide test available remains indeterminate. It does not establish mediation: a shared
causal variant says nothing about which phenotype comes first, and the cis instrument measures the
enzyme rather than the lipid. And it makes no clinical claim of any kind.

## 5. Limitations

1. Colocalization is not mediation, and a shared causal variant does not order the phenotypes.
2. The exposure is measured in blood, the disease is in brain, and the one brain sulfatide test is
   indeterminate (§3.5).
3. The cis estimate at *GAL3ST1* is inflated by winner's curse: the instrument was discovered in
   the outcome study.
4. The genome-wide Mendelian randomization rests on two instruments: without the *UGT8* one
   p = 0.056, without that one and the chromosome 17 one p = 0.34. Several instruments lie at
   lipoprotein loci (*PCSK9*, *FADS1/2*, *APOE*), and we did not adjust for lipoprotein traits.
5. Sample overlap was not verified. The lipidomic study draws on Busselton, ADNI and AIBL; the sCJD
   controls come from seven countries including the United States, the source of ADNI.
6. Linkage disequilibrium comes from 503 European individuals, not from the study samples; pruning
   and the conditional analysis inherit that error, and the conditional analysis tests one secondary
   signal at a time.
7. **PP.H4 does not separate one shared variant from two close ones.** The two variants in the risk
   credible set, rs2267158 and rs2267161, are in high linkage disequilibrium: we recomputed
   r² = 0.92 between them in the same 503 European genomes used throughout. In a pre-specified
   simulation of these methods [23], in which each trait was given a causal variant of its own,
   PP.H4 still exceeded 0.9 in up to 66.0% of the 2,000 regions of a cell at r² near 0.8 and up to
   97.7% at r² near 0.95 (`coloc.abf`, p12 = 10⁻⁵, worst of 50 cells; up to 6.7% and 28.7% at
   p12 = 10⁻⁶), and in up to 46.5% and 93.2% of the 650 regions of a cell with `coloc.susie`
   (p12 = 5 × 10⁻⁶, worst of 5 cells). The cell of that simulation whose expected z of 5.78 and
   14.43 spans the signals here (z −6.19 for risk and −10.5 for sulfatide) is the closest to this
   locus: in it, with two distinct causal variants at r² 0.8 and the prior used here, PP.H4 passed
   0.8 in 52.0% of 650 regions with `coloc.abf` and 47.5% with `coloc.susie` (39.7% and 37.5% at
   p12 = 5 × 10⁻⁶). That simulation covers one region, the *STX6* one, and an idealized panel, and
   it states that its rates should not be carried over to other data: it shows that a high PP.H4 is
   compatible with two causal variants in high linkage disequilibrium, and it neither estimates nor
   bounds the error rate at this locus. The same caution applies to the sulfatide species and to the
   imaging traits that share this pair of variants. The data support one shared signal carried by
   the pair; a single shared causal variant is the simplest reading of it, not the only one.
8. The six imaging traits are one correlated readout from one cohort of healthy adults, and ICVF
   and MD are indirect measures.
9. At *UGT8* and *FADS1/2* the imaging signals are too weak to resolve, so those arms neither support
   nor refute the reading at *GAL3ST1*.
10. Colocalization priors are the field's defaults; sensitivity at p12 = 10⁻⁶ is reported throughout.
11. Everything here is European-ancestry, except one protein file from 466 African Americans that has no power (§3.7).
12. **The protein test in §3.7 is limited seven ways.** Every *GAL3ST1* protein GWAS we found is an
    aptamer measurement, so a null cannot be separated from an aptamer that does not track this
    protein; the positive control at *STX6* holds for the platform and the cohort, not for the
    *GAL3ST1* aptamer. Protein in cerebrospinal fluid or serum is not enzyme in brain, and *GAL3ST1*
    is a type II Golgi membrane protein whose soluble or released form is what an assay in fluid can
    reach — and syntaxin-6, a trans-Golgi-network SNARE, is intracellular in the same way, so that
    objection applies to the positive result with equal force. The *STX6* association is below the
    cis-pQTL threshold of its own source study, so what calibrates the panel is a sub-threshold
    signal. Sample overlap between the CSF cohorts, which include ADNI and DIAN, and the sCJD
    controls was not verified, and overlap pushes the posterior toward H4. Those CSF cohorts are
    65% people with Alzheimer's disease or another neurodegenerative disorder, so the *STX6* association is not a
    measurement in healthy people. PP.H4 does not say which variant is responsible: 22 others are at r² ≥ 0.95 with
    the *STX6* lead in the reference panel. And larger public data exist that we have not analysed: deCODE [20] and Fenland [21] for the three
    proteins, and an antibody-based (Olink) measurement of syntaxin-6, but not of *GAL3ST1* or the prion protein,
    in the UK Biobank [24].

## 6. Data, scripts, code, and supplementary information availability

**Data.** Every input is a public deposit, listed with its accession in §2.1: the GWAS are in the GWAS Catalog,
the cell-type eQTLs in Zenodo [10], and the expression and protein colocalizations of [2] in Zenodo [15]. The windows used are
versioned in our archive with their checksums, so every colocalization can be recomputed offline.

**Scripts and code.** All scripts, the pre-registrations, the amendment logs, the results and the per-analysis
reports are in release v0.5.4 of the project archive on Zenodo [25], in `research/sulfatideo_gal3st1/`,
`research/sulfatideo_cerebro/` and `research/pleiotropia_neuro/`. The protein layer of §3.7 was added after that
release and is not in it: it is in `research/proteina_gal3st1/` of the project repository
(https://github.com/BlackYuriJDU/dcj-study). The reports are in Portuguese; each lists the
commands that reproduce it. Automated tests recompute the colocalizations and the Mendelian randomization from the
versioned windows and compare the main numbers of this article with the results.

## 7. What was pre-specified, and what was not

Three analysis plans were written before the corresponding regional data were read, each with a SHA-256
record: one for the sulfatide analyses, one for the brain-imaging analyses and one for the protein layer
of §3.7. The first two were pushed to the project repository before their results (2026-12-21, 14:23 UTC against
15:40; 2026-12-23, 14:49 against 15:13). **The third was not.** It was committed locally on 2026-12-29 at 16:24 UTC,
two minutes after the download of the protein files had started and two minutes before the first regional
extract, and it became public at 18:31 in the same push as the results. That it came first rests on our own
log, not on a public timestamp. Within them:

- **Pre-specified and confirmed as written:** the colocalization of risk with sulfatide and species
  (H1), the lipid and locus negative controls (H5), the Mendelian randomization including the
  exclusion window (H6), the imaging panel and the predicted sign pattern (H8a, H8b), the cell-type
  analysis (H9) and the whole secondary pleiotropy analysis with its permutation null. In the
  protein arm, only the *STX6* window: its colocalizations and the calibration rule (P3), the direction per
  risk allele (P4) and the minimum detectable effect (P6).
- **Pre-specified, but reported under an amended rule:** everything in the protein arm at *GAL3ST1* (P1, the
  primary question, and P2) and at *PRNP*. The plan said that a window whose genome-build check failed would leave
  the analysis. The first run checked two anchors per window,
  not the three or more the plan asked for; of the two added later, one failed at *GAL3ST1* (by 2 bp) and one at *PRNP* (by 1 bp). By the letter both windows would
  be out and the primary question would have no answer. We corrected the coordinates instead, first with a 2 bp
  tolerance and then with the official Ensembl chain, after seeing the results of all eight files; no verdict
  differs between the three versions.
- **Pre-specified and answered as description, not as a test:** P5 of the protein arm, which compares
  the two candidate variants by posterior probability, including in the African-ancestry file where
  their linkage disequilibrium is lower (r² 0.76 against 0.93). The plan already declared it
  underpowered at 466 participants, and with no protein signal the comparison only mirrors the risk
  signal (0.51 against 0.49 there).
- **Declared post hoc at the time of pre-registration:** the *direction* of the sulfatide effect
  (H2). The marginal p-values of both traits in the region had already been published [2] and seen
  by the author, so the direction was a stated expectation, not a prediction.
- **Already described before this work:** the association of the index variant with blood
  sulfatides [2] and, as an Open Targets observation in this project's own earlier reports, the
  white-matter direction at this locus. §3.1 and §3.5 are in part reproductions.
- **Deviations from the pre-registration, declared late:** the pre-registration fixes the
  Mendelian-randomization pruning at r² < 0.001 and the first run used r² < 0.01. Both are now
  reported; the conclusion does not change. The pre-registered `coloc.susie` was first replaced by
  approximate conditional analysis because the environment had no R, and was then run as written. The
  imaging plan drops palindromic variants with minor allele frequency 0.42–0.58; the first run kept them.
  They are now dropped, and no posterior probability moves by more than 0.012.
- **Plain errors found on review and corrected:** an allele-orientation bug in the conditional
  analysis; a column-order bug in the imaging reader; a sign error in the stored brain
  colocalization output (z +0.87 where the same input gives −0.87, which changes the reported
  direction but not PP.H4, since the Bayes factor uses z²); the statement that the lead variant sits
  at the *GAL3ST1* promoter, when rs2267158 lies just past the 3′ end of the gene, which is on the
  negative strand, and rs2267161 is the missense variant; and an attribution of the cis Wald ratio
  to rs2267161 where the computation used rs2267158. One value of the primary imaging test
  (rs1460784 in GCST90004385) was seen before the panel was run, while checking the file format.
  A later error, found by the blind re-analysis below: the brain sulfatide colocalization used effects
  that are not in standard-deviation units, which gave PP.H4 0.0061 instead of 0.025.
  All are logged in `EMENDAS.md` in each directory.
- **Run after seeing the single-signal results:** `coloc.susie` in the imaging windows. The reading rules
  were published in a commit before it was run. It confirmed *GAL3ST1* and did not support a shared
  signal at *FADS1/2*. An earlier draft of this article said, on the single-signal results alone, that
  the sulfatide level "does not predict" the white-matter direction; that claim was withdrawn.
- **Downgraded after review:** the Mendelian randomization is reported as exploratory, because it
  depends on two instruments.
- **Decided after seeing data:** the choice to interpret the *FADS1/2* result as a desaturation
  effect; the gene inventory of the *UGT8* window; the Wald ratios of the two sulfatide signals; and the
  comparison with the mouse depletion literature. In the protein arm: the window-size sensitivity, the
  power at reference effects beside the pre-registered minimum detectable effect, and the choice of
  0.12 SD as one of those reference effects, which is the effect seen at *STX6*. An allele-orientation
  bug in the protein arm's direction table was found and fixed before its report was written; the
  posteriors do not depend on orientation.

**Blind re-analysis.** A second AI system (Claude Science, Anthropic) received the blood and brain sulfatide
inputs and the questions, without our code, numbers or answer key, and wrote its own analysis. It reproduced
the colocalizations, credible sets, instruments and Mendelian-randomization estimates, found the brain-scale
error above and showed that the palindromic instrument could be checked. The imaging, cell-type and protein parts
have not been checked this way. This tests reproducibility; it is not human review.

A literature search on PubMed and OpenAlex on 2026-12-21 and 2026-12-23 found three works linking
*GAL3ST1* and sCJD (PMIDs 32565065, 32949544, 39865733) and none that colocalizes the risk signal
with a measured sulfatide trait, runs Mendelian randomization with sulfatide as exposure, or tests
the pathway against brain imaging. *UGT8* is not mentioned in [2]. Not finding something is not
proof that it does not exist.

## 8. Declarations

**Acknowledgements.** We thank the study participants and the authors who deposited the summary statistics used here.
They are not responsible for this analysis.

**Funding.** This work received no funding of any kind.

**Conflict of interest disclosure.** The author declares that they comply with the PCI rule of having no financial
conflicts of interest in relation to the content of the article. The author has no non-financial conflict of interest to
declare.

**Ethics.** This study used only published summary statistics and public reference genotypes. No participant was contacted
and no patient-level data were used, so no ethical approval was required.

**Use of AI.** Claude (Anthropic) wrote most of the code and drafted most of the text under the author's
direction; the author is responsible for the content. The checks were: automated tests that recompute the
numbers, comparison with the R packages `coloc` and `susieR`, the blind re-analysis described in §7, and a look-up of every
reference in PubMed, OpenAlex or Zenodo (25 December 2026). Figure 1 is a plot of the data drawn by a script in the archive;
no image was generated by AI. No human with training in statistical genetics has reviewed the work yet.

## 9. References

1. Jones E, Hummerich H, Viré E, et al. Identification of novel risk loci and causal insights for
   sporadic Creutzfeldt–Jakob disease: a genome-wide association study. *Lancet Neurol*
   2020;19(10):840–848. doi:10.1016/S1474-4422(20)30273-8 (PMID 32949544).
2. Küçükali F, Hill E, Watzeels T, et al. Multiomic analyses direct hypotheses for Creutzfeldt–Jakob
   disease risk genes. *Brain* 2025;148(9):3350–3363. doi:10.1093/brain/awaf032
   (PMID 39865733).
3. Cadby G, Giles C, Melton PE, et al. Comprehensive genetic analysis of the human lipidome
   identifies loci associated with lipid homeostasis with links to coronary artery disease.
   *Nat Commun* 2022;13:3124. doi:10.1038/s41467-022-30875-7 (PMID 35668104).
4. Wang C, Yang C, Western D, et al. Genetic architecture of cerebrospinal fluid and brain
   metabolite levels and the genetic colocalization of metabolites with human traits. *Nat Genet*
   2024;56(12):2685–2695. doi:10.1038/s41588-024-01973-7 (PMID 39528826).
5. Smith SM, Douaud G, Chen W, et al. An expanded set of genome-wide association studies of brain
   imaging phenotypes in UK Biobank. *Nat Neurosci* 2021;24(5):737–745. doi:10.1038/s41593-021-00826-4
   (PMID 33875891).
6. Giambartolomei C, Vukcevic D, Schadt EE, et al. Bayesian test for colocalisation between pairs
   of genetic association studies using summary statistics. *PLoS Genet* 2014;10(5):e1004383.
   doi:10.1371/journal.pgen.1004383 (PMID 24830394).
7. Wakefield J. Bayes factors for genome-wide association studies: comparison with P-values.
   *Genet Epidemiol* 2009;33(1):79–86. doi:10.1002/gepi.20359 (PMID 18642345).
8. Bryois J, Calini D, Macnair W, et al. Cell-type-specific cis-eQTLs in eight human brain cell
   types identify novel risk genes for psychiatric and neurological disorders. *Nat Neurosci*
   2022;25(8):1104–1112. doi:10.1038/s41593-022-01128-z (PMID 35915177).
9. Jones E, Mead S. Genetic risk factors for Creutzfeldt-Jakob disease. *Neurobiol Dis*
   2020;142:104973. doi:10.1016/j.nbd.2020.104973 (PMID 32565065).
10. Bryois J. Summary statistics of cell-type specific cis-eQTLs in eight brain cell-types [data set].
    *Zenodo* 2021. doi:10.5281/zenodo.6104982.
11. Wallace C. A more accurate method for colocalisation analysis allowing for multiple causal
    variants. *PLoS Genet* 2021;17(9):e1009440. doi:10.1371/journal.pgen.1009440 (PMID 34587156).
12. Zou Y, Carbonetto P, Wang G, Stephens M. Fine-mapping from summary data with the "Sum of Single
    Effects" model. *PLoS Genet* 2022;18(7):e1010299. doi:10.1371/journal.pgen.1010299
    (PMID 35853082).
13. 1000 Genomes Project Consortium. A global reference for human genetic variation. *Nature*
    2015;526(7571):68–74. doi:10.1038/nature15393 (PMID 26432245).
14. Bowden J, Davey Smith G, Burgess S. Mendelian randomization with invalid instruments: effect
    estimation and bias detection through Egger regression. *Int J Epidemiol*
    2015;44(2):512–525. doi:10.1093/ije/dyv080 (PMID 26050253).
15. Küçükali F, Sleegers K. e/pQTL-GWAS coloc and TWAS/PWAS results for sCJD GWAS [data set]. *Zenodo* 2025.
    doi:10.5281/zenodo.12507355.
16. Gudjonsson A, Gudmundsdottir V, Axelsson GT, et al. A genome-wide association study of serum
    proteins reveals shared loci with common diseases. *Nat Commun* 2022;13(1):480.
    doi:10.1038/s41467-021-27850-z (PMID 35078996). Serum *GAL3ST1*: GWAS Catalog GCST90090264.
17. Western D, Timsina J, Wang L, et al. Proteogenomic analysis of human cerebrospinal fluid identifies
    neurologically relevant regulation and implicates causal proteins for Alzheimer's disease. *Nat Genet*
    2024;56(12):2672–2684. doi:10.1038/s41588-024-01972-8 (PMID 39528825). CSF *GAL3ST1*: GWAS Catalog
    GCST90427447; CSF syntaxin-6: GCST90421275.
18. Surapaneni A, Schlosser P, Zhou L, et al. Identification of 969 protein quantitative trait loci in an
    African American population with kidney disease attributed to hypertension. *Kidney Int*
    2022;102(5):1167–1177. doi:10.1016/j.kint.2022.07.005 (PMID 35870639).
19. Kuliesius J, Timmers PRHJ, Navarro P, Klaric L, Wilson JF. Efficient candidate drug target discovery through
    proteogenomics in a Scottish cohort. *Commun Biol* 2025;8(1):1300. doi:10.1038/s42003-025-08738-w
    (PMID 40883583).
20. Ferkingstad E, Sulem P, Atlason BA, et al. Large-scale integration of the plasma proteome with genetics
    and disease. *Nat Genet* 2021;53(12):1712–1721. doi:10.1038/s41588-021-00978-w (PMID 34857953).
21. Pietzner M, Wheeler E, Carrasco-Zanini J, et al. Mapping the proteo-genomic convergence of human diseases.
    *Science* 2021;374(6569):eabj1541. doi:10.1126/science.abj1541 (PMID 34648354).
22. Dustin E, McQuiston AR, Honke K, et al. Adult-onset depletion of sulfatide leads to axonal
    degeneration with relative myelin sparing. *Glia* 2023;71(9):2285–2303.
    doi:10.1002/glia.24423 (PMID 37283058).
23. Araújo da Silva A. When does a high colocalization posterior mislead? A pre-specified simulation
    of `coloc.abf` and `coloc.susie` in one genomic region [draft, not peer-reviewed]. 2026. In the
    dcj-study repository, `research/simulacao_metodos/`.
24. Sun BB, Chiou J, Traylor M, et al. Plasma proteomic associations with genetics and health in the UK Biobank.
    *Nature* 2023;622(7982):329–338. doi:10.1038/s41586-023-06592-6 (PMID 37794186).
25. Araújo da Silva A. Independent verification of publicly deposited prion-disease datasets (dcj-study), release
    v0.5.4 [software and data]. *Zenodo* 2026. doi:10.5281/zenodo.25620067. The protein-layer arm is not in this release (§6).
