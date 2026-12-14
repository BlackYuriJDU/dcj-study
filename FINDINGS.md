# Findings at a glance

One row per result, with what kind of result it is. **Reproduction** means a published result recovered from public data. **Extension** means a new analysis of public data that goes beyond the source papers. **Hypothesis** means an exploratory signal that needs an independent test. Nothing here has had human peer review yet ([issue #5](https://github.com/BlackYuriJDU/dcj-study/issues/5)).

Last updated 13 December 2026. The full numbers and caveats are in the linked reports, most of which are in Portuguese.

## sCJD genetics (GWAS GCST90001389)

| Result | Kind | Key number | Main caveat | Report · how to rerun |
|---|---|---|---|---|
| All three published loci (PRNP, GAL3ST1, STX6) are recovered from the deposited summary statistics | Reproduction | p = 1.6×10⁻¹⁵, 6.2×10⁻¹⁰, 7.5×10⁻⁹; λGC 1.059 | Same data as the original paper, so this is not a replication | [`relatorio_qc_gwas_gcst90001389.md`](pipeline/reports/relatorio_qc_gwas_gcst90001389.md) · `make dados-gwas relatorios-gwas` |
| The STX6 risk signal colocalizes with brain STX6 expression (5 cohorts, 2,009 samples) | Reproduction (of Jones 2020 and Küçükali 2025) | PP.H4 0.98 (0.96 at p12 = 5×10⁻⁶; 0.83 at 10⁻⁶) | Colocalization is not mediation. v0.4 reported the opposite because of a bug ([`CORRECOES.md`](CORRECOES.md)) | [`relatorio_coloc_meta_stx6.md`](pipeline/reports/relatorio_coloc_meta_stx6.md) · `make revisao` |
| The signal points to STX6, not the neighbouring KIAA1614 | Extension | KIAA1614 meta-eQTL: PP.H3 0.9997; coloc.susie largest H4 0.01 | Reference LD (1000G EUR), not in-sample LD | [`relatorio_coloc_kiaa1614.md`](pipeline/reports/relatorio_coloc_kiaa1614.md) · [`relatorio_coloc_susie_stx6.md`](pipeline/reports/relatorio_coloc_susie_stx6.md) |
| One signal per trait at STX6; a weak second GWAS signal could still be missed | Extension | Power to detect a second signal while keeping the lead: 34% at z = 4, 75% at z = 6 | Simulation with a 503-person reference panel; strict recount in [`verificacao/CONCORDANCIA.md`](verificacao/CONCORDANCIA.md) | [`verificacao/03-stx6-coloc-susie/`](verificacao/03-stx6-coloc-susie/) |
| The STX6 risk allele lowers STX6 in LPS-stimulated monocytes, where in brain it raises it | Extension; exploratory, one study | coloc.susie PP.H4 0.96 (Fairfax LPS 2 h); none in resting cells (≤ 0.14). Single-signal coloc also suggested Fairfax IFNγ 24 h (0.97) and Nedelec Listeria/Salmonella (0.87/0.64), but with several signals per trait Salmonella becomes H3 (a different variant), Listeria has no credible set, and IFNγ has two signals and is unresolved (it depends on the SuSiE purity filter; conditional analysis did not resolve it either). Conditional analysis (summary statistics + 1000G LD) suggests a transient LPS-response eQTL: at rest the lead has little effect of its own (z 1.6 after removing the resting signal) versus z 5.6 at LPS 2 h and 1.7 at LPS 24 h, a suggestive rather than established time pattern (with the same conditioning in all four conditions and standardized betas, LPS 2 h exceeds rest by 0.36 SD, BH-adjusted p 0.011 assuming zero covariance between conditions, 0.032 if it were −0.3; unconditioned, no contrast passes; post hoc, blind-checked in [`verificacao/05-stx6-fairfax-condicional/`](verificacao/05-stx6-fairfax-condicional/)). Blind-checked in [`verificacao/04-stx6-susie-estimulados/`](verificacao/04-stx6-susie-estimulados/) | The stimulated block was chosen after seeing Open Targets 26.12, which already shows these colocalizations. Not confirmatory, and not replicated in a second study | [`research/onda2_stx6/RELATORIO.md`](research/onda2_stx6/RELATORIO.md) · `make revisao` |
| The STX6 risk direction is the same in sCJD and progressive supranuclear palsy | Correction of a public annotation | Concordant in the 3 PSP GWAS that can be checked | The opposite sign in Open Targets comes from swapped effect alleles in top-hit-only records | [`research/execucao_onda1_v2.1/RELATORIO.md`](research/execucao_onda1_v2.1/RELATORIO.md) |
| The PRNP locus signal is compatible with codon 129 alone | Extension | Second free SNP: empirical p = 0.78 | Limited power from a 503-person panel | [`research/onda2_prnp/RELATORIO.md`](research/onda2_prnp/RELATORIO.md) |
| A cerebellar PRNP eQTL independent of codon 129 shows no risk increase | Hypothesis (exploratory, null-compatible) | OR 0.93–0.94 per SD of expression, p 0.07–0.11, conditional on codon 129 | Imputed variant; nominal only | [`research/onda2_prnp/RELATORIO.md`](research/onda2_prnp/RELATORIO.md) |
| STX6 and GAL3ST1 credible sets colocalize with brain-imaging GWAS more often than matched disease loci | Extension (pre-registered control of an earlier observation) | 2 of 3 observed vs 0.26 expected; P = 0.017 | The hypothesis came from the same data | [`research/taxa_base_imagem/`](research/taxa_base_imagem/) |

## Expression and blood signatures

| Result | Kind | Key number | Main caveat | Report |
|---|---|---|---|---|
| The brain differential-expression count (GSE160208) is reproduced under a stated filter order | Reproduction | 441 of 742 estimable genes at FDR < 0.05 | Depends on the filter order | [`relatorio_gse160208.md`](pipeline/reports/relatorio_gse160208.md) |
| The blood microRNA signature (GSE140069) collapses after adjustment for age, sex and RNA integrity | Reanalysis | 89 → 1 FDR-significant miRNAs | Small cohort | [`relatorio_gse140069.md`](pipeline/reports/relatorio_gse140069.md) |
| The blood DNA-methylation signature of sCJD is reproduced from raw IDATs | Reproduction | 35 of 38 CpGs at p < 0.05/38, all in the published direction | Same samples as the original paper | [`research/execucao_onda1_v2.1/RELATORIO.md`](research/execucao_onda1_v2.1/RELATORIO.md) |
| That methylation signature behaves like systemic inflammation, not a prion-specific marker | Extension (pre-registered) | The lead CpG (AIM2) also falls in COVID-19 (Δβ −0.037) and adult-onset Still's disease | Cross-file contrasts for sepsis, lymphoma and drug reaction are indeterminate | [`research/teste_covid_aim2/`](research/teste_covid_aim2/), [`research/mapa_especificidade/`](research/mapa_especificidade/) |

## Checks of the work itself

- The statistical core is tested against R `coloc` 5.2.3, SciPy and statsmodels (`make test`). The SuSiE-RSS code was checked separately against susieR 0.14.2 and coloc 5.2.3 (|Δ| ≤ 1.3×10⁻⁷, PR #28); that R oracle is not part of `make test`.
- Five analyses were re-implemented blind by a second AI system. All compared values matched within tolerance ([`verificacao/`](verificacao/)). This tests reproducibility. It is not human review.
- Every error found so far is kept on record in [`CORRECOES.md`](CORRECOES.md).
