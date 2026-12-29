# Methods simulation: phases 1 and 2 in short

Methods simulation on fully synthetic data. It describes the methods (`coloc.abf`, SuSiE-RSS, `coloc.susie`), not the disease, a gene or whether any published colocalization is true.
Plan frozen before simulating ([`PLANO.md`](PLANO.md)); full report in Portuguese ([`RELATORIO.md`](RELATORIO.md)). Written with AI assistance (Claude, Anthropic); not reviewed by a statistical geneticist.

- **Code agrees with theory and with R.** With effects drawn from the method's own prior, `coloc.abf` PP.H4 is calibrated in every bin precise enough to judge (largest gap among those bins 0.040; 26 of 60 bins were inconclusive). All 155 regions checked in R (coloc 5.2.3, susieR 0.14.2) match.
- **The false-colocalization criterion failed for both methods.** With two distinct causal variants at r² near 0.5, PP.H4 > 0.9 occurs in up to 12.7% of regions with `coloc.abf` (p12 = 1e-5; 33 of 150 cells fail) and 6.8% with `coloc.susie` (p12 = 5e-6; 2 of 15 fail). The limit was 5%.
  At r² near 0.95 the rates reach 97.7% and 93.2%: a high PP.H4 there does not separate one shared variant from two in high LD. With p12 = 1e-6 both pass, at a cost in power.
- **Weak signals give low power.** With expected z of 4 in both traits, a truly shared variant passes PP.H4 > 0.8 in 42.6% of regions (`coloc.abf`). A low PP.H4 is not evidence of distinct variants.
- **A wrong p12 breaks calibration.** If the true p12 is ten times smaller than the default, regions with mean PP.H4 of 0.97–0.98 share a causal variant 82.5–83.1% of the time.
- **Planted errors.** Three checks (V1, V3, V6; 1,600 regions per stratum) catch all five planted errors, 100 times out of 100 in fresh regions. The false-alarm criterion was **not** confirmed: 1 alarm in 100 on the correct code, where the plan allowed none.
- **A gap in the current test suite.** The suite catches four of the five; no test covers the allele flip in `no_painel` that was fixed on 23 December 2026. Published numbers are correct; the protection is missing. Tests are proposed in [`proposta_testes/`](proposta_testes/).
- **Panel LD (phase 2).** With an LD panel of 503 people, the size used in this repository, SuSiE passes all 12 checks. With 100 people it fails: with a strong eQTL signal it reports a false second signal in 57.2% of regions, while the share of regions with PP.H4 > 0.8 hardly changes (single regions can change: up to 33 of 650 switch class). This is the optimistic case, because the panel comes from the same population as the study.
- **Wrong sample size (phase 2).** Using the wrong n moves at most 1.4% of regions across PP.H4 = 0.8, below the 5% limit. The true eQTL n was always 4,000, analysed as 2,000 or 8,000; samples of a few hundred were not tested.

**Limits.** One region, one LD matrix, Gaussian z, one causal variant per trait, no ancestry structure, no sample overlap. A PP.H4 from real data cannot be corrected with these rates. The blind check ([`verificacao/11`](../../verificacao/11-simulacao-metodos/)) covers phase 1; it is prepared, not run.
