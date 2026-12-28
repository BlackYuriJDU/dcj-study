# The sporadic Creutzfeldt–Jakob disease risk signal at *STX6* colocalizes with an *STX6* eQTL in one LPS-stimulated monocyte dataset, with the opposite direction to brain: a stress-tested summary-statistic reanalysis

**Arthur Araújo da Silva**: Independent Researcher, Brazil. ORCID [0009-0002-6850-5120](https://orcid.org/0009-0002-6850-5120)

*Preprint, version 2, 2026-12-28. Not peer-reviewed. Licence: CC BY 4.0.*

**What changed since [version 1](https://doi.org/10.5281/zenodo.25619566) (2026-12-25).** The microarray measures *STX6* with two probes. Version 1
used one and did not say that there was another. Section 3.8 now reports the second probe. With it, the main result
(monocytes after 2 h of LPS) no longer passes our robustness rule, and the post hoc evidence for a response to LPS does
not hold up. The Abstract, Methods, Discussion and Conclusions now say so. No number from version 1 changes.

## Abstract

**Background.** The *STX6* locus is one of three replicated genetic risk loci for sporadic Creutzfeldt–Jakob
disease (sCJD). The risk haplotype is associated with higher *STX6* expression in brain. Public resources also report colocalization
of the risk signal with *STX6* expression quantitative trait loci (eQTL) in stimulated monocytes and macrophages,
but we found no paper that describes or tests it.

**Methods.** We reanalysed the sCJD genome-wide association study (GWAS) summary statistics (GCST90001389;
4,110 cases, 13,569 controls) against *STX6* eQTL summary statistics from 19 datasets in the eQTL Catalogue
(3 brain, 8 resting myeloid, 8 stimulated myeloid). We used multi-signal colocalization (SuSiE-RSS with
coloc.susie) with a 1000 Genomes European linkage disequilibrium (LD) reference, a 24-setting sensitivity grid,
summary-statistic conditional analysis, a power simulation and stimulus × genotype contrasts. The analysis plan
was committed before these analyses were run, but the stimulated datasets were chosen after seeing a public
colocalization resource, so the stimulated arm is exploratory. We checked the microarray probe for common variants and tested
replication in an independent monocyte study (Kim-Hellmuth et al., 2017) under a second plan committed
before the data were read. The microarray has two *STX6* probes: the main analyses use the one listed by the public
resource, and a later analysis, new in version 2, repeats them with the other.

**Results.** The sCJD signal did not colocalize with *STX6* expression in any resting myeloid dataset. In
monocytes stimulated with lipopolysaccharide (LPS) for 2 h (Fairfax et al., 2014; n = 256), it colocalized in all
24 settings (posterior probability of a shared variant, PP.H4, 0.82–0.98), with simulated power of 0.84. In
these cells the risk allele was associated with lower *STX6* expression (z = −5.58), whereas in brain it was
associated with higher expression (z = +6.54 to +10.00). Colocalization in other stimulated datasets was not supported or could not be
resolved. With the second probe, the same condition gave PP.H4 0.73–0.96 in 18 settings and no eQTL credible set
in the other 6, so it did not pass our robustness rule (simulated power 0.45). Monocytes stimulated with interferon-γ
(IFNγ) for 24 h passed it instead (0.82–0.98 in all 24), although they had not with the main probe. The direction was the same with both
probes. Neither probe has a common variant in its 50-nucleotide target. In the independent study (n = 134),
the risk allele was associated with lower *STX6* after 90 min of LPS (z = −2.64), as predicted, and also at rest
(z = −1.61). This direction depends on an allele coding we inferred after the pre-specified orientation check
failed. No credible set was found, so colocalization was unresolved; the power we estimated before reading the
data was 0.43, and the study reproduced known eQTL more weakly than expected.
Whether the effect depends on the stimulus was inconclusive under the pre-specified test. A post hoc
conditional test suggested a larger effect after 2 h of LPS than at rest (0.36 SD; Benjamini–Hochberg
p = 0.011), but the second probe did not support it (0.25 SD; p = 0.064). In a follow-up with a third study (stem-cell-derived macrophages, 6 h of LPS, RNA-seq; n = 188) and a new
plan committed before its data were read, the risk allele was again associated with lower *STX6* (z = −3.74), but
no credible set was found, so colocalization was again unresolved.

**Conclusions.** The sCJD signal at *STX6* and an *STX6* eQTL in stimulated monocytes may come from
the same variant, but the evidence depends on the microarray probe: after 2 h of LPS it is robust with one probe and
not with the other. It also comes from one dataset chosen after seeing a public resource, and
the second study supports only the direction, under an allele coding we inferred. These data do not show that monocyte *STX6* is involved in the
disease, nor do they rule it out.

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
statistics from the eQTL Catalogue (Kerimov et al., 2021), as listed in Table 1. The files came from the catalogue's
`sumstats/` folder, which precedes release 8; Section 3.7 repeats the key results with release 8. Fairfax monocytes were
assayed on Illumina HT-12 microarrays, which carry two *STX6* probes. The analyses use ILMN_2157951, the only one in
the Open Targets colocalizations with this risk signal (release 26.12), except in Section 3.8, which uses the other, ILMN_1777915. The other studies used RNA-seq. Brain datasets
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
sequence of the *STX6* locus (a 90-kb window; this is not a genome-wide cross-hybridization check). We then
listed the known variants in its footprint with their 1000 Genomes phase 3 frequencies (Ensembl GRCh37 REST).

**Independent replication.** Kim-Hellmuth et al. (2017) report eQTL in CD14⁺ monocytes from 134 German men,
assayed on Illumina HT-12 v4 (the same probe) at rest and after stimulation with LPS, MDP and 5′-ppp-dsRNA for
90 min and 6 h. We used the FastQTL nominal results for rest and the two LPS time points from ArrayExpress
E-MTAB-5631; each of the three phenotype files has 134 samples. Standard errors were derived from the slope and
the p-value. The full `nominal_lps90` file failed the gzip integrity check, but the *STX6* probe block was
complete and consistent with the other two files (same 4,377 variants in the same order). Variants were mapped
from rsID to position and alleles through the eQTL Catalogue files, because the reference panel stores no rsIDs;
the plan's literal rule matched no variants, and this change was made before any result was seen. A second plan (`PLANO_F.md`) fixed the following before the
data were read:
- the primary test: coloc.susie with the defaults above, where PP.H4 ≥ 0.8 counts as replication;
- the predicted direction: negative for the risk allele after LPS;
- an allele-orientation check against the Fairfax data;
- the prior power: 0.43, from the Fairfax LPS 2 h set rescaled to n = 134.

The orientation check failed under the assumption that slopes refer to the alternative allele, as the plan
allowed. We then inferred the allele coding after the fact, in two steps.
- **Relative coding.** The LD-consistency statistic λ (estimate_s_rss) does not use the GWAS. Reading the
  slopes as effects of the minor allele in the reference panel lowered λ from 0.31–0.88 to 0.03–0.24 (rest,
  LPS 90 min, LPS 6 h). Flipping only the variants with allele frequency 0.4–0.6, or only the 21 variants in
  near-perfect LD with the GWAS lead (allele frequency 0.57), made λ worse again.
- **Global sign.** λ cannot tell "per minor allele" from "per major allele", because it does not change when
  every z changes sign. Under the per-major reading, the replication result below would reverse. We chose
  per-minor because it is the usual PLINK convention, and because the resting data then correlate positively
  with an independent resting monocyte dataset that shares neither donors nor the GWAS lead signal (Quach,
  r = 0.57 over 267 variants). This choice is an inference, not documented coding.

**Second probe (new in version 2).** On 28 December 2026, a check of our data against the public sources showed that we had
left out ILMN_1777915 without saying so. A third plan (`PLANO_G.md`) was committed before any multi-signal result with this probe
was seen. It is not blind: single-variant coloc.abf had already been run (PP.H4 0.97 after 2 h of LPS). The plan keeps
the rules, thresholds and random seeds of the first one, keeps ILMN_2157951 as the main probe whatever the result, and
says that if the 2-h LPS result were not robust with the second probe, the Abstract and Conclusions would say that it
depends on the probe. The two probes were read in the same samples, so agreement between them is not replication. For
the 2-h LPS and IFNγ conditions, susieR and coloc gave the same PP.H4 as our implementation, to three decimals, in all 48 settings.

## 3. Results

### 3.1 No colocalization at rest; colocalization after LPS in one study, robust with the main probe

Table 1 summarizes the grid. None of the eight resting myeloid datasets colocalized: across all settings,
PP.H4 was at most 0.10, or no eQTL credible set was found. In resting Fairfax monocytes, the *STX6* eQTL was
a different variant (coloc.susie PP.H3 = 1.00). In Fairfax monocytes after 2 h of LPS, PP.H4 was
0.82–0.98 across all 24 settings, the same range as the three brain datasets (0.82–0.98). The eQTL credible
set contained the GWAS lead, and the eQTL lead (chr1:180,949,628) was in near-perfect LD with it (r = 0.998).
In simulation, SuSiE recovered a shared variant in 0.84 of replicates (95% CI 0.78–0.88).

**Table 1.** Colocalization of the sCJD *STX6* signal with *STX6* eQTL across the 24-setting grid
(coloc.susie). Fairfax rows use the main probe; Table 2 has the second. z is the eQTL z-score at the GWAS lead, oriented to the risk allele. Class follows the
pre-specified rule: "no answer" if any setting lacks a credible set; otherwise "robust" if PP.H4 ≥ 0.8 in all
24 settings and "fragile" if not. The plan's "fragile" also covers datasets that never colocalize; those are
marked "(null)".

| Dataset | n | z at GWAS lead | PP.H4 range | Settings without a credible set | Class (plan) |
|---|---|---|---|---|---|
| Brain, CommonMind / ROSMAP / BrainSeq | 586 / 560 / 479 | +7.21 / +10.00 / +6.54 | 0.82–0.98 | 0/24 | robust |
| 7 resting myeloid datasets | 84–560 | −1.89 to +0.76 | ≤ 0.10 | 12/24 or 24/24 | no answer |
| Fairfax monocytes, rest | 420 | −3.76 | 0.000 (PP.H3 1.00: another variant) | 0/24 | fragile (null) |
| Fairfax monocytes, LPS 2 h | 256 | −5.58 | 0.82–0.98 | 0/24 | **robust** |
| Fairfax monocytes, IFNγ 24 h | 370 | −6.57 | 0.002–0.91 | 0/24 | fragile |
| Fairfax monocytes, LPS 24 h | 325 | −1.71 | 0.01–0.10 | 12/24 | no answer |
| Nedelec macrophages, *Listeria* | 163 | −4.39 | 0.30–0.81 | 12/24 | no answer |
| Nedelec macrophages, *Salmonella* | 167 | −5.87 | 0.02–0.42 | 0/24 | fragile (null) |
| Quach monocytes, LPS 6 h | 184 | −2.03 | 0.01–0.12 | 12/24 | no answer |
| Alasoo macrophages, IFNγ / *Salmonella* | 84 | −2.41 / −2.11 | ≤ 0.21 | 12/24 | no answer |

### 3.2 Other stimulated datasets do not replicate the colocalization

Under single-variant coloc.abf, the earlier analysis had reported colocalization in four stimulated datasets
from two studies. The multi-signal analysis does not support that.
- **Fairfax IFNγ 24 h.** The eQTL has at least two signals. Conditioned on the eQTL lead (r = 0.40 with the
  GWAS lead), the GWAS lead keeps z = −4.21. The high PP.H4 without a purity filter came from a diffuse credible
  set (43 variants, purity 0.14). With a power of 0.99 for a single shared variant, the null result counts
  against a single shared signal, but a shared signal alongside others remains possible. With the second probe this
  condition colocalizes in all 24 settings (Section 3.8).
- **Nedelec *Salmonella*.** Conditional estimates changed sign depending on the conditioning set. This is a
  sign that the European reference LD does not fit this mixed-ancestry sample, so we classify the result as
  indeterminate.
- **Nedelec *Listeria*.** Power was 0.43, so the null result is not informative.

### 3.3 Opposite direction to brain

In every stimulated dataset, the risk allele G was associated with lower *STX6* expression (z −1.71 to −6.57).
In brain it was associated with higher expression (Table 1). Opposite eQTL directions between tissues are
common and do not by themselves indicate distinct mechanisms.

### 3.4 No common variant in the main probe

ILMN_2157951 maps to a single position in the *STX6* locus, chr1:180,942,365–180,942,414 (GRCh37, minus
strand, *STX6* 3′ UTR). Its footprint contains 16 known variants. Only one is genotyped in 1000 Genomes, with a
frequency of 0.0002; the other 15 are absent from it. None can tag the GWAS lead, whose allele frequency is
about 0.57, so a variant that disturbs probe hybridization is an unlikely explanation for the Fairfax result.
Because the probe sits in the 3′ UTR, an effect of the risk haplotype on 3′-UTR use or polyadenylation would
also appear as an eQTL on this probe; the check does not exclude that. Nor does it exclude a probe artefact
that is not a SNP, such as cross-hybridization.

### 3.5 Independent study: same direction, colocalization unresolved

With the inferred allele coding, Kim-Hellmuth monocytes after 90 min of LPS showed lower *STX6* expression for
the risk allele (z = −2.64, p = 0.008), as predicted. The plan predicted only the sign, so this two-sided
p-value is descriptive. It was −2.97 at 6 h and −1.61 at rest, so the direction is shared with resting cells
and does not show stimulus specificity. Conditioned on the resting eQTL lead, the 90-min z at the GWAS lead
stays at −2.44. Among the variants matched to the reference panel, the top variant after 90 min of LPS
(chr1:180,956,985) is a perfect proxy of the GWAS lead (r = 1.000).
However, SuSiE found no eQTL credible set, so coloc.susie could not be evaluated and the pre-specified
verdict is "no answer". At 6 h, SuSiE rejected the fit because of z-score and LD inconsistency (λ = 0.24).
Effects were weaker than the Fairfax-based expectation. At the GWAS lead after LPS, the z expected for
n = 134 was −4.04 and the observed z was −2.64. The resting eQTL lead (chr1:180,994,590) gave z = −1.68
against −7.15 in Fairfax rest, which is z ≈ −4.0 when rescaled to n = 134. This study therefore reproduces even
the strongest Fairfax eQTL weakly, for reasons we cannot tell apart (processing, covariates, population or
chance). Real power was probably well below the 0.43 we estimated: in that simulation, no eQTL credible set
was found in 0.56 of replicates. The null colocalization result in this study therefore carries almost no
information. The contrast between 90 min of LPS and rest did not pass the fixed rule (z = −1.27).

### 3.6 Stimulus dependence: inconclusive by the fixed rule, suggestive post hoc

No stimulus − rest contrast reached |z| ≥ 3 without conditioning. The strongest were Fairfax IFNγ (z = −2.80)
and Fairfax LPS 2 h (z = −2.16). The threshold of 3 is stricter than a Bonferroni correction for 8 tests
(2.73); under exact Bonferroni, the IFNγ contrast would give p = 0.040. In the post hoc conditional test, only
the LPS 2 h − rest contrast passed: 0.36 SD, Benjamini–Hochberg p = 0.011. The IFNγ contrast did not
(p = 0.11). This test depends on removing the resting signal with reference LD and on a conditioning set
chosen after seeing the data.

### 3.7 Follow-up with eQTL Catalogue release 8

After the analyses above, we found that our eQTL files preceded release 8 of the catalogue. We ran a follow-up on
release 8 under a new plan, committed before the new data were read (repository folder `research/onda3_stx6_r8/`).
- **Same data, newer files.** In Fairfax monocytes, coloc.susie still gives PP.H4 = 0.96 after 2 h of LPS
  (z = −5.54) and PP.H3 = 1.00 at rest.
- **A third study.** In macrophages derived from induced pluripotent stem cells and assayed by RNA-seq after 6 h of
  LPS (MacroMap; Panousis et al., 2025; n = 188), the risk allele was again associated with lower *STX6*
  (z = −3.74; −0.38 SD, 95% CI −0.58 to −0.18; one-sided Holm-corrected p = 1.8 × 10⁻⁴). No eQTL credible set was
  found, and single-variant PP.H4 was 0.77, below our threshold of 0.8, so colocalization is again unresolved. With
  half the Fairfax effect, the power to reach that threshold was 0.04.
- **Allele coding in Kim-Hellmuth.** Release 8 includes this study with documented alleles (n = 96). Its z-scores
  correlate with ours at 0.80 (LPS 90 min) and 0.83 (LPS 6 h) under the coding we inferred, against −0.33 and −0.20
  under the alternative. At rest the correlation is 0.78, just below the 0.8 our rule required.

The direction after LPS therefore no longer rests on one probe or on an inferred coding. A shared causal variant
outside the Fairfax data has still not been shown.

### 3.8 The second *STX6* probe: same direction, but the LPS result is not robust

ILMN_1777915 lies in the same 3′ UTR, 215 nucleotides from the main probe (chr1:180,942,630–180,942,679, GRCh37). Of the 22 known
variants in its footprint, none is genotyped in 1000 Genomes. Both probes share the 3′-UTR caveat of Section 3.4, so the
second one cannot settle it. Table 2 compares the two.

**Table 2.** The four Fairfax conditions with each probe: z at the GWAS lead (risk allele), PP.H4 range over the 24
settings, settings without an eQTL credible set, and class under the plan's rule, as in Table 1.

| Stimulus | z, main / second | PP.H4, main probe | PP.H4, second probe | Class, main → second |
|---|---|---|---|---|
| Rest | −3.76 / −3.64 | 0.000 (0/24) | 0.00–0.09 (0/24) | fragile (null) → fragile (null) |
| LPS 2 h | −5.58 / −4.27 | 0.82–0.98 (0/24) | 0.73–0.96 (6/24) | **robust → no answer** |
| IFNγ 24 h | −6.57 / −7.42 | 0.002–0.91 (0/24) | 0.82–0.98 (0/24) | **fragile → robust** |
| LPS 24 h | −1.71 / −2.75 | 0.01–0.10 (12/24) | 0.07–0.43 (12/24) | no answer → no answer |

- **LPS 2 h.** The effect is smaller. No credible set forms at 99% coverage with the purity filter. In the other 18
  settings the credible set contains the GWAS lead, and PP.H4 falls below 0.8 only with the most sceptical prior (p₁₂ = 10⁻⁶).
  In simulation, SuSiE recovered a shared variant of this size in only 0.45 of replicates (95% CI 0.38–0.51), so
  the missing answer is not evidence against a shared variant.
- **IFNγ 24 h.** The eQTL lead is a perfect proxy of the GWAS lead (r = 1.000), and power was 1.00. With the main probe,
  the same samples showed at least two signals and no robust result. We do not know why the probes differ, so we do
  not count this as a confirmation.
- **Stimulus dependence.** No stimulus − rest contrast reached |z| ≥ 3 (the strongest was IFNγ, z = −2.57). In the post hoc
  conditional test of Section 3.6, the LPS 2 h − rest contrast no longer passed (0.25 SD, Benjamini–Hochberg p = 0.064); the
  IFNγ contrast did (0.28 SD, p = 0.041).
- **Release 8 and other studies.** With default settings, PP.H4 in Fairfax was 0.95 after 2 h of LPS and 0.96 after IFNγ. In
  Kim-Hellmuth (n = 96), the risk allele was associated with lower *STX6* after 90 min of LPS (z = −1.60) and after 6 h
  (z = −2.66), as the plan predicted, and also at rest (z = −2.11). No credible set was found.

Three things hold with both probes: the risk allele goes with lower *STX6*, the resting eQTL points to a different variant, and one
stimulated condition colocalizes in all 24 settings. Which condition that is depends on the probe.

## 4. Discussion

In one dataset, monocytes stimulated with LPS for 2 h (Fairfax et al., 2014), the sCJD signal at *STX6* and an
*STX6* eQTL are much more likely to come from one shared variant than from two different ones: PP.H4 stayed
between 0.82 and 0.98 in all 24 settings, with simulated power of 0.84. Two signals appear to point to a single
source. This holds for the probe we chose first. With the second probe the same condition does not pass our rule and IFNγ does,
so these data do not tell us which stimulus carries the shared signal. How the dataset was chosen also weakens this
finding, although it does not invalidate it: we examined it
after a public colocalization resource had already reported a signal there. Like a player who paid for a hint,
we cannot present it as an independent discovery, and this is why the second study matters.

In these cells the risk allele was associated with lower *STX6* expression (z = −5.58), whereas in brain it was
associated with higher expression (z = +6.54 to +10.00). Our preferred reading is that the same variant acts
differently depending on the cell and its environment: the allele is the same, but the context changes the
outcome. A measurement explanation cannot be excluded, however. Brain expression was measured by RNA-seq,
whereas both monocyte studies used microarray probes in the *STX6* 3′ UTR.

The independent study (Kim-Hellmuth et al., 2017) supports only the direction. With the allele coding we
inferred, the risk allele was again associated with lower *STX6* after 90 min of LPS (z = −2.64), but also at
rest (z = −1.61). The analysis was sound, but the sample was small (n = 134), the allele coding was not
documented in the source, and the planned orientation check failed, so the coding had to be inferred.
Colocalization could not be evaluated, and the study reproduced known eQTL more weakly than expected, so its
null colocalization result carries almost no information.

The data do not show that the effect depends on the stimulus. The test fixed in advance was inconclusive: no
stimulus − rest contrast reached |z| ≥ 3, and in the second study the contrast between 90 min of LPS and rest
was z = −1.27. At the GWAS lead the risk allele was already associated with lower expression at rest (Fairfax
z = −3.76; Kim-Hellmuth z = −1.61). A post hoc conditional test suggested a larger effect after 2 h of LPS
(0.36 SD; Benjamini–Hochberg p = 0.011), but a test chosen after seeing the data needs confirmation in new data, and the
second probe in the same samples did not support it (p = 0.064).

Colocalization is not mediation, and these results do not show that monocyte *STX6* has a role in sCJD. The
strongest evidence remains in brain: the risk haplotype is associated with higher brain *STX6* (Jones et al.,
2020), the brain eQTL lies in oligodendrocytes (Küçükali et al., 2025), and syntaxin-6 changes how cells handle
prions (Hill et al., 2025). Still, we think blood cells are worth studying further: they are easy to sample, a
link has not been ruled out, and a future independent reanalysis with better data may show what these data
cannot.

**Limitations.**
- All analyses use summary statistics and a 1000 Genomes European LD reference, not in-sample LD. The
  simulation assumes that sample LD equals reference LD.
- The LPS 2 h result is robust with one of the two *STX6* probes and not with the other. We noticed the omission only
  after publishing version 1, and we had seen its single-variant result before fixing the plan for it.
- Fairfax and Kim-Hellmuth are microarray studies; the main analyses of both use the same probe, and both probes are in the 3′ UTR. The
  replication therefore cannot detect a probe artefact that is not a SNP, such as cross-hybridization. Only the
  RNA-seq datasets are free of it, and the one stimulated with LPS (Quach, LPS 6 h, n 184) gave no answer
  (Table 1). The RNA-seq macrophages of Section 3.7 repeat the direction, not the colocalization.
- The stimulated datasets were chosen after seeing Open Targets, and the grid covers 19 datasets with 24
  settings each, so the one robust result was in effect pre-selected.
- Conditions within a study share donors. Contrasts with ρ = 0 are conservative only if the correlation between
  the estimates is positive, which is expected but not observed.
- In Kim-Hellmuth, effects are on an unstandardized expression scale whose spread differs between conditions,
  so the raw stimulus − rest contrast mixes scales; standardized by an estimated expression SD it is z = −0.72.
- Allele coding in the replication data was inferred, not documented; release 8 supports it after LPS (Section 3.7).
- The literature search (PubMed, OpenAlex; 14 December 2026) was not systematic, and supplements of
  Fairfax et al. (2014) and Nedelec et al. (2016) were not read.

**Next test.** We would start by checking the measurement: quantifying *STX6* by RNA-seq in LPS-stimulated
monocytes would test whether the microarray result is a probe artefact. LD from the study's own samples, instead of the 1000 Genomes
reference, would make the colocalization more reliable. Ideally, one new and larger study, with RNA-seq,
genotypes of the same donors, documented allele coding and full summary statistics, would address all three at
once.

## Declarations

**Ethics.** This study used only publicly available summary statistics and no individual-level data. No
ethical approval was required.

**Reporting guideline.** Items of STREGA (an extension of STROBE for genetic association studies) that apply to
a summary-statistic reanalysis are addressed: data sources and genome builds (Methods), allele harmonization,
LD reference and sample sizes (Methods, Table 1), and handling of multiple testing (fixed rules, Bonferroni and
Benjamini–Hochberg where stated).

**Funding.** None.

**Competing interests.** None declared.

**Data and code availability.** All inputs are public: GWAS Catalog GCST90001389, eQTL Catalogue (release 8 for Section 3.7),
ArrayExpress E-MTAB-5631, 1000 Genomes phase 3 and GEO GPL10558. Code, intermediate files and results are in
https://github.com/BlackYuriJDU/dcj-study (`research/onda2_stx6/`). An automated test checks the main numbers in
this manuscript against those files. The release used for this manuscript (v0.5.2) is archived at Zenodo,
https://doi.org/10.5281/zenodo.25290687; the follow-up of Section 3.7 is in release v0.5.3,
https://doi.org/10.5281/zenodo.25589164. The second-probe analysis of Section 3.8 is later than both; it is in the same
repository at commit [de05e73](https://github.com/BlackYuriJDU/dcj-study/tree/de05e73d1d5850238837d278820e2b97759cd22f/research/onda2_stx6/nota) (`g_segunda_sonda.py`, results in `sonda2/`).

**Use of AI.** Code, analyses and text were developed with AI assistance (Claude, Anthropic) under the
author's direction. The author is responsible for the content. The Discussion and Conclusions state the author's own
interpretation, written in Portuguese and translated into English with AI assistance. The sentences about the second probe in those
sections, added in version 2, were drafted by the AI system from the rule fixed in the plan. Analyses were checked as follows:
- a pure-Python SuSiE-RSS and coloc implementation was compared with the R packages;
- the multi-signal colocalization of the stimulated datasets and the Fairfax conditional analysis were re-run
  blind by a second AI system from prompts without the answer key, and matched; so were the probe check and the
  Kim-Hellmuth replication, including allele coding. z at the lead and λ on all variants agree within 0.005, and
  so does coloc.abf H4 with the expression SD estimated, which the check computed on its 242-variant set and we on
  all 267. The check's main analysis drops the 24 variants of uncertain orientation and fixes the SD at 1; at LPS
  6 h it gives λ 0.002, coloc.abf H4 0.34 and no eQTL credible set. On all variants at LPS 6 h the eQTL SuSiE fit
  fails in both: ours returns nothing, while the check fell back to a fixed prior and reported 6 credible sets;
  with λ 0.24 we read neither as interpretable. The Kim-Hellmuth power was
  estimated again under a different simulation design (causal variant fixed at the lead rather than drawn from
  the GWAS credible set), so the two are separate scenarios, not a match: power 0.38 vs 0.43 for coloc.susie and
  0.59 vs 0.65 for coloc.abf, both well short of 0.8. The 24-setting sensitivity grid and the power simulations
  for the Fairfax and Nedelec datasets, and the analyses of Sections 3.7 and 3.8, have not been re-run blind;
- a separate adversarial review agent checked the code and results, and its findings are listed in the
  repository;
- independent human review by a statistical geneticist is pending.

## References

DOIs checked against OpenAlex on 14 December 2026 (Panousis et al.: 25 December 2026).

1000 Genomes Project Consortium (2015). A global reference for human genetic variation. *Nature*. doi:10.1038/nature15393

Fairfax BP, et al. (2014). Innate immune activity conditions the effect of regulatory variants upon monocyte gene expression. *Science*. doi:10.1126/science.1246949

Giambartolomei C, et al. (2014). Bayesian test for colocalisation between pairs of genetic association studies using summary statistics. *PLoS Genet*. doi:10.1371/journal.pgen.1004383

Hill E, et al. (2025). Intracellular trafficking SNARE protein, syntaxin-6, modifies prion cellular phenotypes and risk of disease development in vivo. *Acta Neuropathol*. doi:10.1007/s00401-025-02946-8

Jones E, et al. (2020). Identification of novel risk loci and causal insights for sporadic Creutzfeldt-Jakob disease: a genome-wide association study. *Lancet Neurol* 19:840–848. doi:10.1016/S1474-4422(20)30273-8

Kerimov N, et al. (2021). A compendium of uniformly processed human gene expression and splicing quantitative trait loci. *Nat Genet*. doi:10.1038/s41588-021-00924-w

Kim-Hellmuth S, et al. (2017). Genetic regulatory effects modified by immune activation contribute to autoimmune disease associations. *Nat Commun*. doi:10.1038/s41467-017-00366-1

Küçükali F, et al. (2025). Multiomic analyses direct hypotheses for Creutzfeldt-Jakob disease risk genes. *Brain*. doi:10.1093/brain/awaf032

Nédélec Y, et al. (2016). Genetic ancestry and natural selection drive population differences in immune responses to pathogens. *Cell*. doi:10.1016/j.cell.2016.09.025

Panousis NI, et al. (2025). Gene expression QTL mapping in stimulated iPSC-derived macrophages provides insights into common complex diseases. *Nat Commun* 16:7204. doi:10.1038/s41467-025-61670-9

Wallace C (2021). A more accurate method for colocalisation analysis allowing for multiple causal variants. *PLoS Genet*. doi:10.1371/journal.pgen.1009440

Yang J, et al. (2012). Conditional and joint multiple-SNP analysis of GWAS summary statistics identifies additional variants influencing complex traits. *Nat Genet*. doi:10.1038/ng.2213

Zou Y, et al. (2022). Fine-mapping from summary data with the "Sum of Single Effects" model. *PLoS Genet*. doi:10.1371/journal.pgen.1010299
