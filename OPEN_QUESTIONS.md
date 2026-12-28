# Open questions: where help changes the science

[English](#english) · [Português](#português)

## English

This page lists the contributions that would most change what this study can claim. Each one comes from a gap the repository already states in its own reports. They are ordered roughly by impact. For small, self-contained tasks to get started, see the [`good first issue`](https://github.com/BlackYuriJDU/dcj-study/issues?q=is%3Aissue+is%3Aopen+label%3A%22good+first+issue%22) list instead; for how to set up and send a pull request, see [`CONTRIBUTING.md`](CONTRIBUTING.md).

Before you start on one, comment on its issue (or open one) so work is not duplicated. Two rules apply to every item:

- **Plan first for any new analysis.** Write down the question, the data, the test and what result would count as yes or no, and post it in an issue *before* looking at the result. This is how the repository separates confirmatory from exploratory work (see [`research/onda2_stx6_tipos_celulares/PLANO.md`](research/onda2_stx6_tipos_celulares/PLANO.md) for an example). The [analysis proposal](https://github.com/BlackYuriJDU/dcj-study/issues/new?template=analysis-proposal.yml) form asks for exactly this.
- **A null or contradicting result is a full contribution.** Every error found so far is kept in [`CORRECOES.md`](CORRECOES.md).

### For statistical geneticists

**1. Review the STX6 colocalization.** No human with statistical-genetics training has reviewed the central result yet. [`REVIEW.md`](REVIEW.md) is a 30–60 minute guide with six specific questions (priors, meta-eQTL with shared donors, harmonization, multiple signals, the myeloid result, wording). A review of one question is useful. Send it with the [review form](https://github.com/BlackYuriJDU/dcj-study/issues/new?template=review.yml) or on [issue #5](https://github.com/BlackYuriJDU/dcj-study/issues/5).

**2. Explain the resting Fairfax eQTL.** In resting Fairfax monocytes, STX6 expression has an eQTL driven by a different variant than the sCJD signal (PP.H3 = 1.00), while after LPS the signals colocalize. The report lists this as unexplained: is it a switch of causal variant with stimulation, or an LD artefact of the reference panel? Data and scripts: [`research/onda2_stx6/`](research/onda2_stx6/) (§5 and §5c of `RELATORIO.md`; conditional analysis in `nota/b_condicional.py`). Skills: fine-mapping, conditional analysis. Size: days. **Partly answered (23 December 2026):** the resting eQTL also appears in other studies, in another variant; it is not an LD artefact, and some RNA-seq studies show it without the microarray probe, but its size varies widely (near zero in the largest) ([`research/onda3_stx6_r8/`](research/onda3_stx6_r8/RELATORIO.md)). Whether stimulation switches the causal variant is still open and needs individual-level data.

### For anyone with a different toolchain (R, Python, another AI system)

**3. Run the blind checks that are still missing.** The README lists what has not been re-implemented independently: the 24-setting SuSiE sensitivity grid and the power simulations for the Fairfax and Nedelec datasets ([`research/onda2_stx6/nota/`](research/onda2_stx6/nota/): `a_grade_sensibilidade.py`, `c_simulacao_poder.py`), and the prevention-ceiling calculation ([`research/teto_prevencao/`](research/teto_prevencao/)). Follow the pattern in [`verificacao/README.md`](verificacao/README.md): work from the input data and the question only, without reading our code or numbers, then compare. Skills: R or Python, SuSiE/coloc for the first two. Size: an afternoon to a few days each.

### For people who know the prion literature or the eQTL resources

**4. Find an independent test of the LPS-monocyte result.** The finding that the STX6 risk allele lowers STX6 in LPS-stimulated monocytes holds in one study only (Fairfax 2014). In Kim-Hellmuth 2017 the direction agrees only if its slopes are per minor allele, which the files do not state (it would reverse under the opposite coding), and power was 0.43, so colocalization is unresolved. A useful contribution is to find public summary statistics from an independent stimulated-monocyte or macrophage eQTL study that is not already in the table of [`research/onda2_stx6/RELATORIO.md`](research/onda2_stx6/RELATORIO.md) §3, and to post a plan before looking at any result. Skills: knowing the eQTL datasets; no code needed to propose. Size: hours to propose, days to run. **Partly answered (23 December 2026):** the direction replicates in iPSC macrophages after 6 h of LPS, but colocalization is unresolved ([`research/onda3_stx6_r8/`](research/onda3_stx6_r8/RELATORIO.md)). Still missing: primary monocytes, 1.5 to 6 h of LPS, and a larger sample.

**5. Replace modelled codon-129 risks with published counts.** Two analyses use codon-129 genotype effects modelled from the GWAS z-scores, because the deposited GWAS has no results stratified by codon 129: the prion-locus shadow model ([`research/onda2_prnp/`](research/onda2_prnp/)) and the prevention ceiling ([`research/teto_prevencao/`](research/teto_prevencao/), first limitation). Published genotype counts (MM/MV/VV) in European sCJD cases and population controls, with their sources, would let both be rerun on observed data. Skills: literature search; careful extraction of tables. Size: hours to days. **Partly answered (23 December 2026):** counts from Bishop 2009 (UK, 309 cases, 970 controls) leave the prevention ceiling unchanged and agree with the shadow model ([`research/onda3_codon129_contagens/`](research/onda3_codon129_contagens/RELATORIO.md)). Still missing: counts from cases that are not part of the GWAS.

**6. Check other genes at the PRNP locus.** The cerebellar PRNP eQTL variant (rs17327121) was tested only against PRNP expression at gene level. Its effect on the neighbouring genes PRND, RASSF2 and SLC23A2, and on PRNP splicing or alternative transcription starts (sQTL, txrevise in the eQTL Catalogue), was not checked ([`research/onda2_prnp/RELATORIO.md`](research/onda2_prnp/RELATORIO.md) §5). Skills: eQTL Catalogue, Python. Size: days. **Answered for the neighbours (23 December 2026):** the variant also lowers SLC23A2, RASSF2 and PRND ([`research/onda3_prnp_vizinhos/`](research/onda3_prnp_vizinhos/RELATORIO.md)). Transcripts and splicing stay open: the files read have no PRNP trait for them.

**7. Check a claim against the literature.** Point out any row of [`FINDINGS.md`](FINDINGS.md) that published work contradicts, already reports, or qualifies. A comment with the reference is enough.

### For groups that hold the individual genotypes

**10. Find out what inflates the sCJD GWAS.** In the public file, 80% of the χ² excess does not follow LD ([`research/teto_herdabilidade/`](research/teto_herdabilidade/RELATORIO.md)). Two checks that need individual data would separate technical confounding from heritability in low-LD SNPs: a GWAS of one control set against another, and the LD score intercept by imputation quality. Skills: access to the data, GWAS quality control.

### For developers

**8. Triage the remaining automated review findings.** [Issue #6](https://github.com/BlackYuriJDU/dcj-study/issues/6) lists 26 findings from automated code review of the first pull request; the nine priority ones were fixed in #9, and some others have since been fixed in the code (for example, the median in `pipeline/lib/gwas_fonte.py` already averages the two middle values). For each remaining item, check the current code and either open a small pull request or comment why it no longer applies. Several touch the evidence gates (`corpus/validation/`) and the provenance scripts, which protect every published number. Skills: Python or JavaScript. Size: each item is small.

**9. Translate the reports reviewers need.** The two wave-2 reports that [`REVIEW.md`](REVIEW.md) points reviewers to are in Portuguese: [`research/onda2_stx6/RELATORIO.md`](research/onda2_stx6/RELATORIO.md) and [`research/onda2_prnp/RELATORIO.md`](research/onda2_prnp/RELATORIO.md). An English version next to each one (`RELATORIO.en.md`), with every number, table and caveat kept, lowers the barrier for item 1. Skills: Portuguese and English; some statistics vocabulary. Size: a few hours each.

## Português

Esta página lista as contribuições que mais mudariam o que o estudo pode afirmar. Cada uma vem de uma lacuna que os próprios relatórios do repositório já declaram. Para tarefas pequenas de começo, veja as issues [`good first issue`](https://github.com/BlackYuriJDU/dcj-study/issues?q=is%3Aissue+is%3Aopen+label%3A%22good+first+issue%22); para preparar e enviar um PR, veja o [`CONTRIBUTING.md`](CONTRIBUTING.md).

Antes de começar, comente na issue (ou abra uma). Toda análise nova começa por um plano escrito antes de ver o resultado (pergunta, dados, teste e o que conta como sim ou não), pelo formulário de [proposta de análise](https://github.com/BlackYuriJDU/dcj-study/issues/new?template=analysis-proposal.yml). Resultado nulo ou contrário também é contribuição completa.

1. **Revisar a colocalização do STX6** (genética estatística): o [`REVIEW.md`](REVIEW.md) tem seis perguntas; revisar uma já ajuda ([issue #5](https://github.com/BlackYuriJDU/dcj-study/issues/5)).
2. **Explicar o eQTL do Fairfax em repouso** (PP.H3 = 1,00, outra variante): troca de variante com o estímulo ou artefato de LD? ([`research/onda2_stx6/`](research/onda2_stx6/)). **Respondida em parte (23/12/2026):** o eQTL aparece em outros estudos, em outra variante, e não é artefato de LD, mas o tamanho varia muito entre eles ([`research/onda3_stx6_r8/`](research/onda3_stx6_r8/RELATORIO.md)); se o estímulo troca a variante, segue em aberto.
3. **Rodar às cegas as conferências que faltam**: grade de 24 cenários do SuSiE, simulações de poder do Fairfax e do Nedelec, e o teto de prevenção, no padrão de [`verificacao/`](verificacao/).
4. **Achar um teste independente do resultado em monócitos com LPS**: um estudo de eQTL estimulado que ainda não está na tabela do `RELATORIO.md` (§3), com plano antes. **Respondida em parte (23/12/2026):** o sentido replica em macrófagos de iPSC com LPS por 6 h; a colocalização, não ([`research/onda3_stx6_r8/`](research/onda3_stx6_r8/RELATORIO.md)). Falta monócito primário com LPS de 1,5 a 6 h e n maior.
5. **Trocar os riscos do códon 129 modelados por contagens publicadas** (MM/MV/VV em casos e controles europeus), para refazer [`research/onda2_prnp/`](research/onda2_prnp/) e [`research/teto_prevencao/`](research/teto_prevencao/). **Respondida em parte (23/12/2026):** com as contagens de Bishop 2009 o teto se mantém ([`research/onda3_codon129_contagens/`](research/onda3_codon129_contagens/RELATORIO.md)); faltam contagens de casos fora do GWAS.
6. **Conferir os outros genes do locus do PRNP** (PRND, RASSF2, SLC23A2) e splicing do PRNP para o rs17327121. **Vizinhos respondidos (23/12/2026):** a variante também baixa os três ([`research/onda3_prnp_vizinhos/`](research/onda3_prnp_vizinhos/RELATORIO.md)); transcritos e splicing seguem em aberto.
7. **Conferir uma afirmação do [`FINDINGS.md`](FINDINGS.md) contra a literatura.**
8. **Triar os achados restantes da [issue #6](https://github.com/BlackYuriJDU/dcj-study/issues/6)** contra o código atual.
9. **Traduzir para o inglês** os relatórios `research/onda2_stx6/RELATORIO.md` e `research/onda2_prnp/RELATORIO.md`.
10. **Descobrir o que infla o GWAS da sCJD** (para quem tem os genótipos): 80% do excesso de χ² não acompanha o LD ([`research/teto_herdabilidade/`](research/teto_herdabilidade/RELATORIO.md)). Um GWAS entre conjuntos de controles e o intercepto por qualidade de imputação separariam confundimento técnico de herdabilidade em LD baixo.
