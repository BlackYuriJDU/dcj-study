> **Rascunho, não revisado por humano, não submeter.**
> *Draft, not reviewed by a human, not for submission.* Methods simulation on fully synthetic data. Nothing here is a claim about a disease, a gene or a patient.

# When does a high colocalization posterior mislead? A pre-specified simulation of `coloc.abf` and `coloc.susie` in one densely linked region

*Draft of 28 December 2026. Authorship to be confirmed by the repository owner.*

## Abstract

**Background.** Colocalization methods report the posterior probability that two traits share a causal variant (PP.H4). Published analyses usually rely on default priors, a reference panel for linkage disequilibrium (LD) and a nominal sample size. We measured how each of these affects PP.H4 when the truth is known.

**Methods.** We simulated z-scores for two traits over 388 variants with the LD of one real region. The analysis plan was frozen before simulating. We asked whether PP.H4 is calibrated, whether simulated checks detect five planted code errors, what a finite LD panel does to SuSiE, and what a wrong sample size does to both methods.

**Results.** @@RESUMO@@

**Conclusions.** @@CONCLUSAO@@

## 1. Introduction

Colocalization asks whether two association signals in the same region come from one causal variant. `coloc.abf` answers with approximate Bayes factors under the assumption of at most one causal variant per trait [1]. `coloc.susie` relaxes that assumption by comparing the credible sets that SuSiE finds in each trait [2–4].

Several weak points are known. The prior probability that a variant is causal for both traits (p12) can change the posterior substantially [5], and a mis-specified prior inflates false positives [6]. SuSiE on summary data needs LD that agrees with the z-scores [4]. One study advised against panels of the size of the 1000 Genomes Project for fine-mapping and showed that the panel should grow with the GWAS [7]. Meta-analyses add differences in sample size between variants [8].

These results do not say how far a given pipeline, in a given region, can be trusted. This study measures that for one pipeline and one region. It was set up because a formula error in an earlier version of the same pipeline had inverted the main colocalization result of a preprint, and the validation script of the time had copied the same formula. We therefore also ask which checks would have found such errors without a correct version to compare against.

## 2. Methods

The description covers aims, data-generating mechanism, methods and performance measures, as recommended for simulation studies [9]. The plan fixed the scenarios, repetitions, criteria and the reading of each outcome. Its SHA-256 hash is checked by a test. Later clarifications are dated in a separate file.

**Data-generating model.** R is the correlation matrix of 388 variants in 503 European-ancestry individuals of the 1000 Genomes Project [10] at chr1:180.9–181.1 Mb. For each trait, z ~ N(λ·R[·,c], R), where c is the causal variant and λ its expected z-score. The two traits are independent. Trait 1 mimics a case–control GWAS (4,110 cases, 13,569 controls [11]) and trait 2 an eQTL study (n₂ = 2,156 or 4,000).
H4 means one shared causal variant. H3 means two distinct ones, drawn with r² near 0, 0.2, 0.5, 0.8 or 0.95. Causal variants have minor allele frequency of at least 0.05 when λ is fixed.

**Methods compared.** `coloc.abf` with p1 = p2 = 10⁻⁴ and p12 = 10⁻⁵, and SuSiE-RSS (L = 10) followed by `coloc.susie` with p12 = 5×10⁻⁶. These are the package defaults. p12 = 10⁻⁶ is a sensitivity analysis. For `coloc.susie` we took the highest PP.H4 over pairs of credible sets, and a region without a set in either trait counted as not colocalized. Both are Python implementations checked against R.

**Calibration (S2).** `coloc.abf` ran on a grid of λ from 3 to 8 (2,000 regions per cell), and both methods on 31 cells of 650 regions. Criterion 1 required the upper 95% limit of P(PP.H4 > 0.9 | H3) to be at most 5% in every cell with r² up to 0.5.
As a positive control, 1,000,000 regions had effects drawn from the method's own prior. There PP.H4 must match the observed fraction of H4 regions (criterion 3: within 0.05).

**Planted errors (S1).** Five errors were re-introduced one at a time into an in-memory copy of the real code: (a) H4 multiplied by p1·p2·p12; (b) √r for √(1−r) in the Bayes factor; (c) a wrong prior variance; (d) the `coloc.abf` p12 used in `coloc.susie`; (e) variants with swapped alleles dropped instead of flipped. Seven checks used only the simulated truth and identities that any correct implementation satisfies.

**Panel LD (S3).** Each region was fitted with the true R and with sample correlation matrices from panels of 100, 503 and 2,000 draws of N(0, R). There were 650 regions in each of six cells: λ = (6; 6), (8; 8) and (5.78; 14.43), under H4 and under H3 with r² near 0.5, with n₂ = 4,000.
Coverage was adequate if the lower 95% limit was at least 90%, both per region and per credible set. False second signals (two or more sets, or a failed fit) were acceptable if the upper limit was at most 5%. Each of the 12 cell-by-trait combinations was judged.

**Wrong sample size (S4).** The same data were analysed with the right n and with one wrong n at a time: effective (12,618) for total (17,679) in the GWAS, and half or double the eQTL n. `coloc.abf` does not use n when effects and standard errors are given, so there the standard error was rebuilt from z, allele frequency and the wrong n. The effect was relevant if more than 5% of regions crossed PP.H4 = 0.8.

**Intervals and checks.** Proportions have exact Clopper–Pearson 95% intervals. Seeds are fixed per repetition. Samples of regions were re-run in R (coloc 5.2.3, susieR 0.14.2).

## 3. Results

@@RESULTADOS@@

## 4. Discussion

@@DISCUSSAO@@

## 5. Limitations

- **The results inherit the generator.** z-scores are exactly Gaussian, with one region, one LD matrix and one causal variant per trait, always among the analysed variants. Rates would differ elsewhere.
- **There is no ancestry structure.** Panels are drawn from the same distribution as the study, so S3 is an optimistic case. It leaves out discrete genotypes, rare variants missing from the panel, ancestry differences and per-variant sample sizes.
- **The "true" LD is itself an estimate** from 503 people. It is the truth only inside the simulation.
- **Rates depend on λ, r² and p12.** Cells are not weighted by how common they are, so no figure here is "the" false-colocalization rate.
- **There is no sample overlap and no second real signal.**
- **No independent replication yet.** A blind re-implementation package exists and has not been run.

Generalization is therefore limited. A PP.H4 from a real region cannot be corrected with these numbers.

## 6. Declarations

**Data and code.** Plan, addenda, scripts, tables and tests are in `research/simulacao_metodos/` of the dcj-study repository. The only real inputs are the versioned LD file and published sample sizes.

**Pre-specification.** The plan and the S3/S4 details were fixed before the corresponding simulations. The extra run of the repository's test suite against the planted errors was added after phase 1 results were known and is descriptive.

**Use of AI.** Claude (Anthropic) wrote the code and this draft under the direction of the repository owner. Automated tests recompute the numbers quoted here. References were looked up in PubMed and OpenAlex on 28 December 2026; most were read as abstracts only. No human has reviewed the draft.

**Funding and conflicts of interest.** To be completed by the author.

## References

1. Giambartolomei C, Vukcevic D, Schadt EE, et al. Bayesian test for colocalisation between pairs of genetic association studies using summary statistics. *PLoS Genet* 2014;10(5):e1004383. doi:10.1371/journal.pgen.1004383
2. Wallace C. A more accurate method for colocalisation analysis allowing for multiple causal variants. *PLoS Genet* 2021;17(9):e1009440. doi:10.1371/journal.pgen.1009440
3. Wang G, Sarkar A, Carbonetto P, Stephens M. A simple new approach to variable selection in regression, with application to genetic fine mapping. *J R Stat Soc Series B* 2020;82(5):1273–1300. doi:10.1111/rssb.12388
4. Zou Y, Carbonetto P, Wang G, Stephens M. Fine-mapping from summary data with the "Sum of Single Effects" model. *PLoS Genet* 2022;18(7):e1010299. doi:10.1371/journal.pgen.1010299
5. Wallace C. Eliciting priors and relaxing the single causal variant assumption in colocalisation analyses. *PLoS Genet* 2020;16(4):e1008720. doi:10.1371/journal.pgen.1008720. Correction: 2026;22(5):e1012155. doi:10.1371/journal.pgen.1012155
6. Hukku A, Pividori M, Luca F, et al. Probabilistic colocalization of genetic variants from complex and molecular traits: promise and limitations. *Am J Hum Genet* 2021;108(1):25–35. doi:10.1016/j.ajhg.2020.11.012
7. Benner C, Havulinna AS, Järvelin MR, et al. Prospects of fine-mapping trait-associated genomic regions by using summary statistics from genome-wide association studies. *Am J Hum Genet* 2017;101(4):539–551. doi:10.1016/j.ajhg.2017.08.012
8. Kanai M, Elzur R, Zhou W, et al. Meta-analysis fine-mapping is often miscalibrated at single-variant resolution. *Cell Genom* 2022;2(12):100210. doi:10.1016/j.xgen.2022.100210
9. Morris TP, White IR, Crowther MJ. Using simulation studies to evaluate statistical methods. *Stat Med* 2019;38(11):2074–2102. doi:10.1002/sim.8086
10. 1000 Genomes Project Consortium. A global reference for human genetic variation. *Nature* 2015;526(7571):68–74. doi:10.1038/nature15393
11. Jones E, Hummerich H, Viré E, et al. Identification of novel risk loci and causal insights for sporadic Creutzfeldt–Jakob disease: a genome-wide association study. *Lancet Neurol* 2020;19(10):840–848. doi:10.1016/S1474-4422(20)30273-8
