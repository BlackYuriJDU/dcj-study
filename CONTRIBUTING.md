# Contributing to dcj-study

[English](#english) · [Português](#português)

## English

Thank you for your interest. This is an open reanalysis of public data on sporadic Creutzfeldt–Jakob disease. The most useful contributions are the ones that find mistakes.

### Ways to help

| You have… | Useful contribution |
|---|---|
| 30 minutes and statistical-genetics experience | Review one of the questions in [`REVIEW.md`](REVIEW.md) |
| 1–2 hours and Python | Add a test for an edge case in `pipeline/lib/` (for example harmonization of multi-allelic or palindromic sites) |
| Knowledge of prion biology | Point out a claim in [`FINDINGS.md`](FINDINGS.md) that the literature contradicts or already reports |
| Language skills | Translate a report from `research/` (most are in Portuguese) |
| A different toolchain (R, another language, another AI system) | Re-run a check from [`verificacao/`](verificacao/) blind and report the numbers |

Issues labelled `good first issue` are small and self-contained.

### Set up and run the tests

```bash
git clone https://github.com/BlackYuriJDU/dcj-study.git && cd dcj-study
make install      # creates .venv with the pinned requirements.txt
make test         # the whole suite; CI fails if any test is skipped
```

Python 3.12 or newer. The statistical core in `pipeline/lib/` uses only the standard library; NumPy, SciPy and statsmodels are used in the tests as reference oracles.

### Rules that keep the results trustworthy

1. **Do not change a published number without a record.** If a change alters any number in a report or in the preprint, add the before and after values to [`CORRECOES.md`](CORRECOES.md) in the same pull request.
2. **Published reports must stay reproducible.** Some scripts in `pipeline/scripts/` keep local copies of functions so that published reports reproduce byte for byte (see the header of `pipeline/lib/stats_core.py`). Do not replace those copies unless you show the reports are unchanged.
3. **Say what kind of result it is.** Reproduction, extension or hypothesis. Colocalization is not mediation, and absence of evidence is not evidence of absence.
4. **Public data only.** No individual-level or identifiable data enters this repository.
5. **When the documentation and the code disagree, trust the code**, and open an issue about the documentation.

### Pull requests

- One topic per pull request, with a short description of what changed, why, and how you checked it.
- Code and file names in this repository are mostly in Portuguese. You can write issues, comments and pull requests in English, Portuguese or Spanish.
- Automated review (CodeRabbit) comments on every pull request. A maintainer decides what to merge.
- If you used AI tools, say so in the pull request and say what you checked yourself.

### Code of conduct

Be kind and specific. Criticise results, not people.

## Português

Obrigado pelo interesse. Este é um reexame aberto de dados públicos sobre a doença de Creutzfeldt-Jakob esporádica. As contribuições mais úteis são as que encontram erros.

**Como ajudar:** revisar uma pergunta do [`REVIEW.md`](REVIEW.md); escrever um teste para um caso de borda em `pipeline/lib/`; apontar uma afirmação do [`FINDINGS.md`](FINDINGS.md) que a literatura contradiz ou já relata; traduzir um relatório de `research/`; refazer às cegas uma conferência de [`verificacao/`](verificacao/) com outras ferramentas.

**Para rodar:** `make install` e depois `make test` (Python 3.12 ou mais novo).

**Regras:**

1. Nenhum número publicado muda sem registro em [`CORRECOES.md`](CORRECOES.md).
2. Os relatórios publicados precisam continuar reproduzíveis byte a byte.
3. Diga se o resultado é reprodução, extensão ou hipótese.
4. Só dados públicos.
5. Quando a documentação e o código divergirem, confie no código e abra uma issue.

**Pull requests:** um assunto por PR, com o que mudou, por quê e como você conferiu. Se usou IA, diga e conte o que conferiu você mesmo. Issues e PRs podem ser em português, inglês ou espanhol.
