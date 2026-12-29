# Reviewer guide: two STX6 results and one GAL3ST1 result

Thank you for looking. Each result is meant to take 30 to 60 minutes. Partial reviews are just as welcome: answering one numbered question below, in two lines, already helps.

**Author.** Arthur Araújo da Silva, Independent Researcher, Brazil ([ORCID 0009-0002-6850-5120](https://orcid.org/0009-0002-6850-5120)). No funding.

**Use of AI.** Most code and text were written with AI assistance (Claude, Anthropic). The author directed the work and reviewed the outputs. Numbers are checked against R `coloc` 5.2.3, SciPy and statsmodels in the test suite (`make test`); the SuSiE-RSS code was checked once against susieR 0.14.2 outside that suite (PR #28); and ten analyses were re-implemented blind by a second AI system ([`verificacao/`](verificacao/)). No human with statistical-genetics training has reviewed this yet. That is why we are asking you.

## The three results

**1. Brain (reproduction).** The sCJD GWAS signal at STX6 (GCST90001389; 4,110 cases and 13,569 controls; lead chr1:180,961,245, p = 7.5×10⁻⁹) colocalizes with a fixed-effect meta-eQTL of STX6 in five brain datasets from the eQTL Catalogue r8 (CommonMind, ROSMAP and BrainSeq DLPFC; GTEx DLPFC and cerebellum; 2,009 samples. The r8 metadata says 2,156, but the GTEx files on the FTP under those dataset IDs are still the release-7 (GTEx v8) ones, computed on 175 and 209 donors, not 268 and 263; see [`relatorio_conferencia_n_qtl_gwas.md`](pipeline/reports/relatorio_conferencia_n_qtl_gwas.md)). PP.H4 is 0.980 with default priors, 0.960 with p12 = 5×10⁻⁶ and 0.828 with p12 = 10⁻⁶. The risk allele raises STX6 expression. This reproduces Jones et al. 2020 (*Lancet Neurol*) and Küçükali et al. 2025 (*Brain*). Details: preprint §4.6 and [`relatorio_coloc_meta_stx6.md`](pipeline/reports/relatorio_coloc_meta_stx6.md).

**2. Myeloid cells (extension, exploratory).** The same signal does not colocalize with STX6 eQTL in seven resting myeloid datasets (PP.H4 ≤ 0.14). It does colocalize in stimulated monocytes (Fairfax 2014: LPS 2 h, PP.H4 0.98; IFNγ 24 h, 0.97) and in infected macrophages (Nedelec 2016: Listeria 0.87; Salmonella 0.64). There, the risk allele **lowers** STX6 (eQTL z at the GWAS lead −4.4 to −6.6), whereas in brain it raises it (+3.1 to +10.0). The stimulated block was added after seeing Open Targets 26.12, so this is not confirmatory. These numbers are from single-signal coloc (ABF). With SuSiE-RSS and coloc.susie (several signals per trait, 1000G EUR reference LD), only Fairfax LPS 2 h still colocalizes (PP.H4 0.96); Nedelec Salmonella becomes H3 (a different variant drives the eQTL), Nedelec Listeria has no credible set, and Fairfax IFNγ has two eQTL signals and is unresolved: the pure credible set gives H3 0.99, but without the purity filter the set that includes the GWAS lead gives H4 0.77. So the two-study replication does not hold, and what remains is one study and one condition (§5b of the report). That condition also depends on the microarray probe: with the second STX6 probe, LPS 2 h gives PP.H4 0.73–0.96 and no credible set in 6 of 24 settings, while IFNγ 24 h passes in all 24 (0.82–0.98); see §3.8 of the [STX6 preprint, version 2](https://doi.org/10.5281/zenodo.25705655). Details: [`research/onda2_stx6/RELATORIO.md`](research/onda2_stx6/RELATORIO.md) (in Portuguese; the table in §3 is readable without it).

**3. GAL3ST1 and sulfatide (extension, [preprint](https://doi.org/10.5281/zenodo.25705923)).** The sCJD risk signal at GAL3ST1 is the same signal that raises circulating sulfatide (PP.H4 0.999 with default priors, 0.990 with p12 = 10⁻⁶; coloc.susie agrees) and the same one that marks white-matter microstructure in six UK Biobank imaging GWAS (PP.H4 0.999). That the risk allele is associated with blood sulfatide was already reported by Küçükali et al. 2025; the formal test that the signals are one, the lipid and locus controls and the link to imaging are what we add. Outside the locus, Mendelian randomization points the same way (0.240, SE 0.077, seven instruments) but rests on two instruments and is labelled exploratory. The one public brain sulfatide GWAS is too small to decide (PP.H4 0.025). Details: the draft [`preprint/sulfatideo/manuscript.md`](preprint/sulfatideo/manuscript.md), in English, which is version 3: it adds a limitation on the linkage disequilibrium between the two leading variants (§5) and is not yet on Zenodo.

## Reproduce in one command

Requires Python 3.12+, about 1 GB of disk, and access to the GWAS Catalog FTP (188 MB download, MD5-checked).

```bash
git clone https://github.com/BlackYuriJDU/dcj-study.git && cd dcj-study
make install
make revisao   # reruns results 1 and 2 and fails if any number differs from the committed one
```

Result 3 needs no download. After `make install`, `.venv/bin/python -m pytest tests/test_sulfatideo.py tests/test_sulfatideo_cerebro.py` recomputes the single-signal colocalizations and the Mendelian randomization from committed extracts. It does not rerun the coloc.susie step: it compares the committed R output with a Python version on smaller windows. To rerun that step in full (R with coloc 5.2.3 and susieR 0.14.2), use `Rscript research/sulfatideo_gal3st1/scripts/coloc_susie.R` and `Rscript research/sulfatideo_cerebro/scripts/coloc_susie_imagem.R gal3st1`; `git diff` should then show no change.

The eQTL extracts are committed under `pipeline/data/` and `research/onda2_stx6/dados*/`, with provenance and checksums. The colocalization code is [`pipeline/lib/coloc_abf.py`](pipeline/lib/coloc_abf.py) and [`pipeline/lib/harmoniza.py`](pipeline/lib/harmoniza.py), standard library only.

## Questions we would most like answered

1. **Priors.** Are p1 = p2 = 10⁻⁴ and p12 = 10⁻⁵, with effect-prior variance 0.04 (GWAS) and 0.0225 with sdY = 1 (eQTL), reasonable for this pair? Should the headline use p12 = 5×10⁻⁶ instead?
2. **Meta-eQTL.** Is a fixed-effect meta-analysis acceptable input for single-variant colocalization, given that GTEx DLPFC and cerebellum share donors? The standard errors imply n ≈ 4,000 rather than the 2,009 samples behind the files. I² is 48% at the lead, and random effects give PP.H4 0.975.
3. **Harmonization and build.** eQTL positions were moved from GRCh38 to GRCh37 with a constant offset (−30,864 bp), checked against Ensembl and against a UCSC-chain liftover. Variants are matched on position, REF and ALT. Is anything missing, such as strand-ambiguous SNPs or multi-allelic sites?
4. **Multiple signals.** SuSiE-RSS with 1000 Genomes EUR reference LD finds one signal per trait. coloc.susie gives PP.H4 0.96 at p12 = 5×10⁻⁶ ([PR #28](https://github.com/BlackYuriJDU/dcj-study/pull/28)). Is reference LD from 503 people adequate here, given λ = 0.095 for the meta-eQTL?
5. **Myeloid result.** Would you read the stimulated-cell colocalization with opposite direction as a response eQTL worth reporting? What would you need to see first, for example an interaction test or coloc.susie in the stimulated sets? Is this already known to you?
6. **Wording.** Is "colocalization is not mediation" stated clearly enough, and is the comparison with Jones 2020 and Küçükali 2025 fair?

On result 3 (GAL3ST1 and sulfatide):

7. **Same signal.** The lead is a missense variant with a near-perfect proxy, and the GWAS and lipid cohorts are of European ancestry, with 1000 Genomes EUR as reference LD. Is PP.H4 0.999 enough to say "one shared signal", or would you want something else first?
8. **Mendelian randomization.** Seven instruments, two of which carry the result, no adjustment for lipoprotein traits. Is it worth reporting as exploratory, or better left out?
9. **Lipid biology.** Total sulfatide and five of six species follow the locus; the monounsaturated, non-hydroxylated d18:1/24:1 does not. Is there a known reason, analytical or enzymatic?
10. **Imaging.** Is it fair to read six correlated white-matter traits from one cohort as a single brain readout, and is the wording cautious enough?

## How to send a review

Any of these works:

- open an issue with the [review template](https://github.com/BlackYuriJDU/dcj-study/issues/new?template=review.yml);
- comment on [issue #5](https://github.com/BlackYuriJDU/dcj-study/issues/5);
- reply by e-mail if you were contacted directly.

Reviews are acknowledged by name in the preprint if you want that, or anonymously if you prefer. Critical reviews are the most useful kind: every error found so far is kept on record in [`CORRECOES.md`](CORRECOES.md).
