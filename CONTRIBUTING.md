# Contributing to dcj-study

[English](#english) · [Português](#português)

## English

Thank you for your interest. This is an open reanalysis of public data on sporadic Creutzfeldt–Jakob disease. The most useful contributions are the ones that find mistakes.

### Ways to help

| You have… | Useful contribution |
|---|---|
| 30 minutes and statistical-genetics experience | Review one of the questions in [`REVIEW.md`](REVIEW.md) |
| 1–2 hours and Python | Add a test for an edge case in `pipeline/lib/` (for example inputs the statistical core in `stats_core.py` does not yet guard against) |
| Knowledge of prion biology | Point out a claim in [`FINDINGS.md`](FINDINGS.md) that the literature contradicts or already reports |
| Language skills | Translate a report from `research/` (most are in Portuguese) |
| A different toolchain (R, another language, another AI system) | Re-run a check from [`verificacao/`](verificacao/) blind and report the numbers |

For contributions that change what the study can claim (blind re-runs, replications, literature checks, review), see [`OPEN_QUESTIONS.md`](OPEN_QUESTIONS.md).

Issues labelled [`good first issue`](https://github.com/BlackYuriJDU/dcj-study/issues?q=is%3Aissue+is%3Aopen+label%3A%22good+first+issue%22) are small and self-contained. Each one says which files to touch and how to check your change.

### Your first contribution, step by step

1. **Pick an issue.** Choose a [`good first issue`](https://github.com/BlackYuriJDU/dcj-study/issues?q=is%3Aissue+is%3Aopen+label%3A%22good+first+issue%22) and leave a comment saying you are working on it, so two people do not do the same thing. If something in it is unclear, ask there: questions are welcome.
2. **Get the code running.** Fork the repository on GitHub, clone your fork, then run `make install` and `make test` (see the next section). On a laptop the tests take a minute or two, and every test should pass with none skipped. If they do not pass on a fresh clone, that is a bug worth reporting.
3. **Make a branch and change one thing.** `git switch -c short-description`. Keep the change to the issue you picked.
4. **Check it.** Run `make test` again. If you added or removed a test, run `make contagem`: the READMEs and guides state how many tests the core suite has, a test checks that number, and `make contagem` rewrites it everywhere (review the `git diff`; only the number should change). If you touched any text that quotes a number, also run `make corpus` (needs Node.js). Good first issues do not need changes in `corpus/`. If yours does, say so in the pull request: an edit to a file listed in the release manifest makes `make corpus` fail with `hash mismatch`, and regenerating the manifest resets its approval, so the corpus owner (`biology-lead`, see [`corpus/README.md`](corpus/README.md)) regenerates and approves it.
5. **Open a pull request.** Write `Closes #<issue number>` in the description, then say what you changed, why, and how you checked it. CI runs the same tests and a maintainer replies. CodeRabbit (automated review) may also comment; on some pull requests it only posts a summary, and that is not a sign of a problem. On your first pull request, GitHub holds the CI run until a maintainer approves it, so the checks show "action required" for a while; that is normal and not something you need to fix. Small follow-up commits on the same branch are normal.

You do not need a background in genetics for most good first issues. Each issue says when it does.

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
- Automated review (CodeRabbit) comments on some pull requests. A maintainer reads every pull request and decides what to merge.
- If you used AI tools, say so in the pull request and say what you checked yourself.

### Code of conduct

Be kind and specific. Criticise results, not people.

## Português

Obrigado pelo interesse. Este é um reexame aberto de dados públicos sobre a doença de Creutzfeldt-Jakob esporádica. As contribuições mais úteis são as que encontram erros.

**Como ajudar:** as contribuições que mais mudam o estudo estão em [`OPEN_QUESTIONS.md`](OPEN_QUESTIONS.md). Também ajuda revisar uma pergunta do [`REVIEW.md`](REVIEW.md); escrever um teste para um caso de borda em `pipeline/lib/`; apontar uma afirmação do [`FINDINGS.md`](FINDINGS.md) que a literatura contradiz ou já relata; traduzir um relatório de `research/`; refazer às cegas uma conferência de [`verificacao/`](verificacao/) com outras ferramentas.

**Para rodar:** `make install` e depois `make test` (Python 3.12 ou mais novo).

**Primeira contribuição, passo a passo:** escolha uma issue com o rótulo [`good first issue`](https://github.com/BlackYuriJDU/dcj-study/issues?q=is%3Aissue+is%3Aopen+label%3A%22good+first+issue%22) e comente que vai trabalhar nela; faça um fork, clone e rode `make install` e `make test` (todos os testes devem passar, nenhum pulado); crie um branch e mude só o que a issue pede; rode `make test` de novo (se acrescentou ou removeu um teste, rode `make contagem`, que reescreve a contagem anunciada nos READMEs e guias; e `make corpus` se mexeu em texto que cita número; issues para iniciantes não pedem mudança em `corpus/`, e se a sua pedir, diga no PR: quem regenera e aprova o manifesto do corpus é o dono dele, `biology-lead`); abra o PR com `Closes #<número>`, dizendo o que mudou, por quê e como conferiu. No seu primeiro PR, o GitHub segura o CI até um mantenedor aprovar a execução, então os checks mostram "action required" por um tempo; isso é normal. Dúvidas podem ir na própria issue.

**Regras:**

1. Nenhum número publicado muda sem registro em [`CORRECOES.md`](CORRECOES.md).
2. Os relatórios publicados precisam continuar reproduzíveis byte a byte.
3. Diga se o resultado é reprodução, extensão ou hipótese.
4. Só dados públicos.
5. Quando a documentação e o código divergirem, confie no código e abra uma issue.

**Pull requests:** um assunto por PR, com o que mudou, por quê e como você conferiu. Se usou IA, diga e conte o que conferiu você mesmo. Issues e PRs podem ser em português, inglês ou espanhol.
