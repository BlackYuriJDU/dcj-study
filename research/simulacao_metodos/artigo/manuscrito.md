> **Rascunho, não revisado por humano, não submeter.**
> *Draft, not reviewed by a human, not for submission.* Methods simulation on fully synthetic data. Nothing here is a claim about a disease, a gene or a patient.

# When does a high colocalization posterior mislead? A pre-specified simulation of `coloc.abf` and `coloc.susie` in one genomic region

**Arthur Araújo da Silva**: Independent Researcher, Brazil. ORCID [0009-0002-6850-5120](https://orcid.org/0009-0002-6850-5120)

*Draft of 29 December 2026. Authorship, funding and conflicts of interest are copied from the author's sulfatide preprint and must be confirmed by the author before any submission.*

## Abstract

**Background.** Colocalization methods report the posterior probability that two traits share a causal variant (PP.H4). Published analyses usually rely on default priors, a reference panel for linkage disequilibrium (LD) and a nominal sample size. We measured how each of these affects PP.H4 when the truth is known.

**Methods.** We simulated z-scores for two traits over 388 variants with the LD of one real region. The analysis plan was frozen before simulating. We asked whether PP.H4 is calibrated, whether simulated checks detect five planted code errors, what a finite LD panel does to SuSiE, and what a wrong sample size does to both methods.

**Results.** With effects drawn from the method's own prior, `coloc.abf` was calibrated wherever precision allowed a judgement. With two distinct causal variants at r² near 0.5, PP.H4 exceeded 0.9 in up to 12.7% of regions for `coloc.abf` and 6.8% for `coloc.susie`, above the pre-specified 5% limit. At r² near 0.95 the figures were 97.7% and 93.2%. Three simulated checks caught all five planted errors, but their false-alarm criterion was not confirmed. A single calibration check, proposed by a blind re-implementation and tested afterwards, caught all five with 500 regions. A 503-person panel met every SuSiE criterion. A 100-person panel produced false second signals in 57.2% of regions with a strong eQTL, while the share of regions with PP.H4 > 0.8 hardly changed. A wrong sample size moved at most 1.4% of regions across PP.H4 = 0.8.

**Conclusions.** In this region, LD between candidate causal variants and the prior p12 decided whether a high PP.H4 could be trusted. Panels of 503 people and two-fold errors in sample size mattered little. The simulation covers one region and an idealized panel, so the rates should not be carried over to other data.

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
An eighth check, proposed later by the blind re-implementation, was run as a descriptive extra. It draws the five hypotheses with equal probability, rescales each posterior by its declared prior and tests whether the posteriors add up to the true counts (400 batteries of up to 400 regions, fewer batteries for larger sizes).

**Panel LD (S3).** Each region was fitted with the true R and with sample correlation matrices from panels of 100, 503 and 2,000 draws of N(0, R). There were 650 regions in each of six cells: λ = (6; 6), (8; 8) and (5.78; 14.43), under H4 and under H3 with r² near 0.5, with n₂ = 4,000.
Coverage was adequate if the lower 95% limit was at least 90%, both per region and per credible set. False second signals (two or more sets, or a failed fit) were acceptable if the upper limit was at most 5%. Each of the 12 cell-by-trait combinations was judged.

**Wrong sample size (S4).** The same data were analysed with the right n and with one wrong n at a time: effective (12,618) for total (17,679) in the GWAS, and half or double the eQTL n. `coloc.abf` does not use n when effects and standard errors are given, so there the standard error was rebuilt from z, allele frequency and the wrong n. The effect was relevant if more than 5% of regions crossed PP.H4 = 0.8.

**Intervals and checks.** Binomial proportions have exact Clopper–Pearson 95% intervals. Calibration bins are weighted, so their 95% intervals use the delta method (±1.96 standard errors). Seeds are fixed per repetition. Samples of regions were re-run in R (coloc 5.2.3, susieR 0.14.2).

## 3. Results

**Agreement with theory and with R.** With effects drawn from the method's prior, the largest gap between mean PP.H4 and the observed fraction of H4 regions, among the 34 of 60 bins precise enough to judge, was 0.040. The other 26 were inconclusive, with gaps up to 0.061. All 155 regions re-run in R in this part matched, with differences below 10⁻⁶.

**False colocalization (H3).** Criterion 1 failed for both methods, always at r² near 0.5: in 33 of 150 cells for `coloc.abf` and 2 of 15 for `coloc.susie` (Table 1). It would have been met with p12 = 10⁻⁶. At r² of 0.8 and 0.95, outside the criterion, both methods often reported a shared variant where there were two.

**Table 1.** Lowest and highest P(PP.H4 > 0.9) across cells with two distinct causal variants (%). `coloc.abf`: 50 cells per row, 2,000 regions each. `coloc.susie`: 5 cells per row, 650 regions each.

| r² between causal variants | `coloc.abf`, p12 = 10⁻⁵ | `coloc.abf`, p12 = 10⁻⁶ | `coloc.susie`, p12 = 5×10⁻⁶ |
|---|---|---|---|
| 0 | 0.0–0.1 | 0.0–0.0 | 0.0–0.0 |
| 0.2 | 0.0–1.2 | 0.0–0.1 | 0.0–0.2 |
| 0.5 | 0.4–12.7 | 0.0–0.9 | 0.6–6.8 |
| 0.8 (outside the criterion) | 1.7–66.0 | 0.0–6.7 | 6.8–46.5 |
| 0.95 (outside the criterion) | 3.2–97.7 | 0.1–28.7 | 15.1–93.2 |

**Power (H4).** `coloc.abf` had adequate power for PP.H4 > 0.8 (lower 95% limit of at least 80%) in 18 of 50 cells, exactly those with both λ ≥ 5. With λ = (4; 4) and n₂ = 2,156, a shared variant passed 0.8 in 42.6% of regions. With the same p12, P(PP.H4 > 0.8) differed relevantly between the methods in 10 of 31 cells, and `coloc.susie` was always the lower one.

**Wrong prior.** When the true p12 was ten times smaller than the one used, regions with mean PP.H4 of 0.97–0.98 shared a causal variant only 82.5–83.1% of the time.

**Planted errors (S1).** Among the seven planned checks, the smallest battery that caught all five errors had three checks and 1,600 regions per stratum: symmetry between null hypotheses and H1/H2 in `coloc.abf`, symmetry between H3 and H4 in `coloc.susie`, and coverage after allele matching. In fresh regions it caught each error in 100 of 100 runs. The false-alarm criterion was not confirmed: the correct code failed once in 100 (upper limit 5.4%, allowed 5%).
The eighth check, alone and with 500 regions, caught each error in at least 97.8% of 320 batteries, with 2 false alarms in 320. It was chosen after seeing the proposal, so this is not a confirmatory result.
Strong signals hid errors. With λ = (8; 8) and a shared variant, replacing √(1−r) by √r moved PP.H4 by no more than 0.01 in any of 1,000 regions. The repository's test suite at the time caught four of the five errors and missed the allele error; a test for it and the calibration check have since been added.

**Blind re-implementation.** A second AI system (Claude Science, Anthropic) repeated the calibration and planted-error parts with its own code, given only the questions and the LD file. All 133 compared values were within the tolerance fixed beforehand. The panel-LD and sample-size parts were not repeated.

**Panel LD (S3).** With the true LD, all 12 cell-by-trait combinations passed both criteria. The 503-person and 2,000-person panels also passed all 12. The 100-person panel failed 7 for false second signals and 8 for coverage (Table 2, Figure 1).
The share of regions with PP.H4 > 0.8 hardly moved: the largest difference from the true LD in P(PP.H4 > 0.8) was 1.4 points. Single regions moved more. With 100 people, up to 33 of 650 regions switched class, and in that cell 5% of regions changed by about 0.22 or more. With 503 people, at most 9 of 650 switched. The susieR estimate of LD mismatch (`estimate_s_rss`) separated regions with and without a false second signal poorly (probability of a higher value 0.47–0.68, where 0.5 is chance).

**Table 2.** Strong eQTL signal (λ₂ = 14.43), shared / distinct causal variants.

| LD used by SuSiE | False second signal, % | Credible sets containing the causal variant, % |
|---|---|---|
| True matrix | 0.2 / 0.0 | 98.0 / 98.8 |
| Panel, 2,000 people | 0.8 / 0.3 | 97.4 / 98.5 |
| Panel, 503 people | 2.2 / 2.6 | 95.5 / 96.0 |
| Panel, 100 people | 57.2 / 54.9 | 39.2 / 41.5 |

![Panel size and SuSiE](../figuras/painel_ld.png)
**Figure 1.** Methods simulation, eQTL trait, one shared causal variant. Labels in Portuguese; dashed lines are the pre-specified limits.

**Wrong sample size (S4).** No comparison reached the 5% limit. The largest share of regions crossing PP.H4 = 0.8 was 1.4%, for `coloc.abf` with a doubled eQTL n and λ = (4; 4), an extra cell declared before the run. For `coloc.susie` the largest was 0.2%. In every comparison, 95% of regions moved by less than 0.06.
Isolated exceptions exist: in 4 regions the wrong eQTL n made a credible set appear or vanish, and PP.H4 changed by up to 0.94. All 252 comparisons with R for S3 and S4, across 36 simulated regions, matched.

## 4. Discussion

**What limits PP.H4 here is LD and the prior.** Two distinct variants in high LD produce nearly the same z-score profile, and the default p12 favours the explanation with one variant. This agrees with earlier warnings about priors [5,6] and is a property of the model, not a code error. A smaller p12 lowers false colocalization and also lowers power, so it moves the trade-off without removing it. Reporting PP.H4 under more than one p12, with the LD between the lead variants of the two traits, would let readers judge this.

**A high PP.H4 does not validate the credible sets.** With the 100-person panel, most credible sets for the strong eQTL did not contain the causal variant, and the share of regions with a high PP.H4 looked normal. Our result for 503 people is more favourable than the advice in [7] to avoid panels of that size. The two are not in conflict: we drew the panel from the study's own distribution, tested expected z-scores only up to 14.43 and used one region. With the strong eQTL, the upper limit for false second signals was already 4.2% against a limit of 5%.

**Sample size mattered little in the range tested.** `coloc.abf` does not receive n when effects and standard errors are supplied. When n does enter, a two-fold error changed few classifications. This does not cover eQTL studies with a few hundred people or sample sizes that differ between variants, which are a known problem in meta-analysis [8].

**Checking code needs weak signals.** With a strong shared signal, a wrong Bayes factor still gave the right answer, so reproducing one well-known colocalization is a poor test of an implementation. Symmetry identities and a coverage check, which any correct implementation satisfies, found the errors without a reference version. One planted error, the wrong default p12, was visible to only one of our checks and set the size of the whole battery. The calibration check that came from the blind re-implementation did better with fewer regions, so our battery was the smallest only among the checks we had thought of.

## 5. Limitations

- **The results inherit the generator.** z-scores are exactly Gaussian, with one region, one LD matrix and one causal variant per trait, always among the analysed variants. Rates would differ elsewhere.
- **There is no ancestry structure.** Panels are drawn from the same distribution as the study, so S3 is an optimistic case. It leaves out discrete genotypes, rare variants missing from the panel, ancestry differences and per-variant sample sizes.
- **The "true" LD is itself an estimate** from 503 people. It is the truth only inside the simulation.
- **Rates depend on λ, r² and p12.** Cells are not weighted by how common they are, so no figure here is "the" false-colocalization rate.
- **There is no sample overlap and no second real signal.**
- **Many cells were judged without adjustment for multiplicity.** Criteria 1 and S3 require every cell to pass, so with many cells a single chance excess is enough to fail. The counts of failing cells are given for that reason.
- **The simulator and the pipeline share an origin.** Both were written with the same AI system. The R comparison covers the fits, not the choice of scenarios.
- **Independent replication is partial.** The blind re-implementation covers the calibration and planted-error parts, and it was done by an AI system from the same company that produced this work, not by an independent group.

Generalization is therefore limited. A PP.H4 from a real region cannot be corrected with these numbers.

## 6. Declarations

**Data and code.** Plan, addenda, scripts, tables and tests are in `research/simulacao_metodos/` of the dcj-study repository. The only real inputs are the versioned LD file and published sample sizes.

**Pre-specification.** The plan and the S3/S4 details were fixed before the corresponding simulations. The extra run of the repository's test suite against the planted errors was added after phase 1 results were known and is descriptive.

**Use of AI.** Claude (Anthropic) wrote the code and this draft under the direction of the repository owner. Claude Science (Anthropic) did the blind re-implementation. Automated tests recompute the numbers quoted here. References were looked up in PubMed and OpenAlex on 28 December 2026; they were read as abstracts or bibliographic records, not in full. Claude also did the critical reading of this draft, at the author's request. That is not human review, and no human has reviewed it.

**Funding.** This work received no funding of any kind.

**Conflict of interest disclosure.** The author declares no financial or non-financial conflict of interest in relation to the content of the article.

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
