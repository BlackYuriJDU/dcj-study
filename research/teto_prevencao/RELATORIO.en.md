# Genetic prevention ceiling in sCJD

**Type:** extension (feasibility calculation with public data). Not a biological discovery. We have not checked whether someone has already published this exact calculation; we claim no novelty.

**Question.** To prevent sCJD (with a vaccine, PrP reducer, or any other intervention), one needs to know **in whom** to intervene. In genetic disease this is easy: carriers of a *PRNP* mutation. In sporadic disease, the only individual clue today is genotype. With the known loci (*PRNP* codon 129, *STX6*, *GAL3ST1*), how much is risk concentrated in a small fraction of the population? Would a prevention trial recruited by genotype be feasible?

## Method (`scripts/teto_genetico.py`)

- Codon 129: genotypic risks from the shadow model already fitted to the GWAS ([`../onda2_prnp/RELATORIO.md`](../onda2_prnp/RELATORIO.md) §3.1): MM 2.62 and VV 3.10 versus MV = 1; frequencies from 1000G EUR (MM 45.5%, MV 43.9%, VV 10.5%).
- *STX6* (chr1:180,961,245, GRCh37) and *GAL3ST1* (chr22:30,950,360): lead SNP from GCST90001389 (file checked by MD5), |β| 0.149 and 0.169 per allele (OR 1.16 and 1.18, matching those published by Jones 2020, PMID 32949544), additive effect on log risk. The risk allele frequency is the EAF from the file; since the EAF is inverted for some of the SNPs (for the lead SNP of *STX6*, 0.42 for A in the GWAS versus 0.57 in 1000G EUR), one scenario uses 1 − EAF. **Correction of 2026-12-23:** the column is not inverted for some of the SNPs; it is the MAF throughout the file. The risk allele is G at *STX6* (the minor allele, 0.42: the value we used was right) and T at *GAL3ST1* (the major allele, 0.68: we used 0.32). The "risk allele checked" scenario fixes this.
- Loci on different chromosomes, Hardy-Weinberg, multiplicative model, exact enumeration of the 27 genotypes; relative risk normalized to mean 1 in the population.
- Lifetime risk of sCJD: 1 in 7,000 (range 1/5,000 to 1/10,000). Base: 5,212 deaths from prion disease in the US in 2003–2015 (Maddox 2020, PMID 31757870) out of about 32 million deaths in the period yields ≈1 in 6,200 for all prion diseases; 80–85% are sporadic. This is our approximation, not a published figure.
- Hypothetical trial: people aged 65 and older, 5 years of follow-up, intervention that cuts risk by half (HR 0.5, optimistic), α 0.05, 80% power, 1:1 allocation, events by Schoenfeld's formula (65 events). Incidence from age 65 onwards: 5.9 per million per year (all prion diseases, Maddox 2020) × 0.85.
- Sensitivities: risk allele orientation (1 − EAF); *STX6*/*GAL3ST1* betas shrunk by 25% (winner's curse); addition of the suggestive signal from chr16 (p 5.7×10⁻⁸, not published as a locus); "generous ceiling" with the log RR of codon 129 doubled plus chr16.
- Tests (`tests/test_teto_prevencao.py`): normalization, closed formula for 129, **independent Monte Carlo with 2 million people** (agrees within 1%), Schoenfeld events, AUC = 0.5 with no information.

## Result (`resultados/teto.txt`, `resultados/teto.json`)

| Scenario | AUC | Mean RR in top 1% risk | Lifetime risk in top 1% | Participants for 5-year trial in top 1% |
|---|---|---|---|---|
| Main (129 + *STX6* + *GAL3ST1*) | 0.63 | 2.1 | 1 in 3,400 | 1.7 million |
| Betas shrunk 25% | 0.63 | 1.9 | 1 in 3,600 | 1.8 million |
| Risk allele inverted (1 − EAF) | 0.63 | 2.0 | 1 in 3,500 | 1.8 million |
| Risk allele checked against 1000G (correction of 2026-12-23) | 0.63 | 2.0 | 1 in 3,400 | 1.7 million |
| Codon 129 only | 0.61 | 1.6 | 1 in 4,400 | 2.2 million |
| Generous ceiling (129 doubled + chr16) | 0.71 | 3.0 | 1 in 2,400 | 1.2 million |
| No selection (general population 65+) | 0.50 | 1 | 1 in 7,000 | 3.5 million |

In the top 10% of risk, mean RR is 1.8 (17.7% of cases); in the top 25%, 1.6 (39.7% of cases).

## Interpretation

1. Known common genetics concentrates sCJD risk very little: the top 1% highest risk has about 2 times the average risk, and even in the most generous scenario it reaches 3 times. The order of magnitude does not change in any sensitivity analysis.
2. A prevention trial recruited by genotype alone would need **over one million participants** followed for 5 years, even with 50% efficacy. This is not feasible today.
3. For comparison, in genetic disease there is a marker of imminent conversion: in 94 E200K carriers, all 11 who developed disease had positive RT-QuIC in CSF before onset, by a median of 2 years (Mok 2026, medRxiv, PMID 43060742, unrefereed preprint). We found no equivalent marker for sCJD.
4. **Strategic consequence.** Within the modeled scope (codon 129, *STX6*, *GAL3ST1*, and the suggestive chr16 signal), prevention in sCJD (including any "vaccine") is not feasible by genotype. These loci **do not bound** the effect of common SNPs yet to be discovered: if the GWAS expands and finds new loci, these numbers will change, and the variance explained today is what we have. Given the modeled scope, prevention depends on (a) a preclinical seeding biomarker in accessible tissue to define who is undergoing conversion, or (b) an intervention so safe and inexpensive that it justifies broad use. Until that exists, the realistic path for sCJD is early treatment for those with symptoms, making **diagnostic delay** a primary target.

5. **Qualification of 2026-12-28 (the ceiling that does not depend on known loci).** Item 4 holds for the modeled scope. [`../teto_herdabilidade/`](../teto_herdabilidade/RELATORIO.md) computed the bound that does not depend on which loci have been found: the three known loci explain 0.0173 of liability (91.5% of it from codon 129), and an additive score explaining 0.263 would already bring the same 5-year trial in the top 1% down to 100,000 participants (86,067 at 0.30). So **the infeasibility is not structural**: it depends on how much of liability common variation explains, which for sCJD is an unknown number. Even then, finding 86,067 people in the top 1% requires genotyping 8.6 million, so the bottleneck moves from risk concentration to population screening.

## Limitations

- Codon 129 risks come from a model fitted to z-scores from the same GWAS, not from published genotype counts; the "generous ceiling" scenario covers a much larger effect. **Update of 2026-12-23:** with the published counts of Bishop 2009 the conclusion holds ([`../onda3_codon129_contagens/`](../onda3_codon129_contagens/RELATORIO.md), in Portuguese).
- European ancestry only. Rare *PRNP* variants are not included (they define genetic disease, a different population).
- Lifetime risk and incidence are US approximations; we ignore competing mortality and fine age structure.
- The calculation covers only the modeled loci. Undiscovered common loci could concentrate risk further; nothing here excludes that, and the current GWAS (4,110 cases) has limited power for small effects.
- Multiplicative model without interaction is an assumption; strong interaction between loci would change the numbers, but there is no evidence of it in the published GWAS.

## Reproduce

```
make dados-gwas
.venv/bin/python -I research/teto_prevencao/scripts/teto_genetico.py \
  pipeline/data/GCST90001389_buildGRCh37.tsv.gz research/onda2_prnp/dados/sombra_resumo.json \
  research/teto_prevencao/resultados/teto      # writes teto.json and teto.txt
.venv/bin/python -m pytest tests/test_teto_prevencao.py -q
```
