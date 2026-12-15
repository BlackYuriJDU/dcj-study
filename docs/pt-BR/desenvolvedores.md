# Guia do desenvolvedor

[English](../en/developers.md) · **Português** · [Español](../es/desarrolladores.md) · [← voltar ao README](../../README.pt-BR.md) · outros guias: [cientistas](cientistas.md), [convidados](convidados.md)

Este guia traduz a ciência para código: o que roda, em que ordem, como cada número é protegido e por onde começar a ler.

## 1. O projeto como sistema

```text
dados públicos (GWAS Catalog, GEO, eQTL Catalogue, Ensembl REST)
        │  download + checksum (MD5 / SHA-256)
        ▼
pipeline/lib/        funções puras, só biblioteca padrão
        │  importadas por
        ▼
pipeline/scripts/    um script por análise → grava um relatório Markdown
        │
        ▼
pipeline/reports/    todo número intermediário, legível por gente
        │  citados por
        ▼
preprint/ · README · corpus/   textos que citam números
        ▲
        │  conferidos por
tests/ (pytest) + corpus/validation/*.mjs (Node)  ── rodam no CI a cada push
```

A regra de projeto: **todo número escrito em texto precisa ser recalculável por código, e um teste precisa falhar se os dois se separarem.**

## 2. Glossário: ciência → código

| Conceito | Código |
|---|---|
| Fator de Bayes aproximado de Wakefield | `log_abf(beta, se, w)` em `pipeline/lib/coloc_abf.py` |
| Posteriores de colocalização H0…H4 | `combinar(l1, l2, p1, p2, p12)` / `coloc(traco1, traco2, ...)` |
| Priors padrão | `PRIORS_PADRAO = (1e-4, 1e-4, 1e-5)` |
| Sensibilidade aos priors | `sensibilidade_p12(...)`, `sensibilidade_w(...)` |
| Conjunto credível | `conjunto_credivel(snp_pp, cobertura=0.95)` |
| Harmonização de alelos | `casar_com_gwas(...)` em `pipeline/lib/harmoniza.py` |
| Mínimos quadrados ordinários | `pipeline/lib/ols.py` |
| Acesso a GWAS / eQTL com checksums | `pipeline/lib/gwas_fonte.py`, `pipeline/lib/fontes_qtl.py` |

O coração da colocalização, completo (tudo em escala log para não estourar):

```python
def log_abf(beta, se, w):                 # Wakefield (2009)
    v = se * se
    r = w / (w + v)
    z = beta / se
    return 0.5 * (math.log1p(-r) + r * z * z)

def combinar(l1, l2, p1, p2, p12):        # = coloc:::combine.abf
    soma = [a + b for a, b in zip(l1, l2)]
    ls1, ls2, ls12 = logsum(l1), logsum(l2), logsum(soma)
    lh = [0.0,
          math.log(p1) + ls1,
          math.log(p2) + ls2,
          math.log(p1) + math.log(p2) + logdiff(ls1 + ls2, ls12),
          math.log(p12) + ls12]           # p12, NÃO p1·p2·p12 (o bug da v0.4)
    den = logsum(lh)
    return [math.exp(x - den) for x in lh]
```

Existe exatamente uma implementação; um teste falha se algum script definir a sua própria cópia.

## 3. Como rodar

```bash
make install            # python3 -m venv .venv && pip install -r requirements.txt
make test               # pytest tests/ -q -rs  (384 testes + testes do censo)
make dados-gwas         # obter_gwas.py: download de 188 MB, conferência de MD5
make relatorios-offline # só dados versionados, sem rede
make relatorios-gwas    # precisa do arquivo do GWAS, sem rede
make relatorios-rede    # precisa do GWAS e de rede (Ensembl REST, NCBI)
make corpus             # checagens do livro-razão de evidências (Node)
make aceite             # checagens de aceitação externas (pipeline/acceptance/registry.json)
```

| Alvo | Rede | Gera |
|---|---|---|
| `relatorios-offline` | não | relatórios de GSE160208, GSE140069 e cérebro–sangue, figuras |
| `relatorios-gwas` | não | QC, clumping cego, colocalização (coorte única, meta, sQTL), figuras |
| `relatorios-rede` | sim | fine-mapping (ALL e EUR), checagem do deslocamento entre builds, conferência com o R |

Dependências fixadas (`requirements.txt`): openpyxl, matplotlib, reportlab, pysam, pytest, numpy, scipy, statsmodels. O núcleo estatístico não precisa de nenhuma; SciPy e statsmodels servem de implementação de referência nos testes.

## 4. Como os números são protegidos

1. **Testes unitários** conferem a matemática de três jeitos: casos sintéticos contra a enumeração explícita de todas as configurações causais, um oráculo com o `SNP.PP.H4` por variante que o `coloc.abf` 5.2.3 do R devolveu para as 390 variantes de STX6, e âncoras numéricas da auditoria de novembro de 2026.
2. **Testes de reprodutibilidade** rodam as análises de novo e comparam com os relatórios.
3. **Testes de texto** (`tests/test_textos.py`, `tests/test_consistencia_docs.py`) leem o manuscrito, os READMEs e o `CITATION.cff` e falham se um número central, um DOI ou uma ressalva obrigatória sumir — ou se uma afirmação retirada voltar.
4. **Livro-razão de evidências** (`corpus/`): cada afirmação aponta para registros de evidência (`corpus/evidence/evidence.jsonl`) com arquivo, linha e SHA-256. `node corpus/validation/validate.mjs` falha fechado em qualquer divergência; `make_release.mjs --check` falha se houver desvio do manifesto de release.
5. **CI** (`.github/workflows/ci.yml`, Python 3.13): instala as dependências fixadas, roda o pytest, roda os dois gates em Node e falha se algum teste for pulado.
6. **Censo Público da sCJD** (`research/censo/`): cada pull request de dataset só pode tocar `research/censo/<ACC>/` e `tests/test_censo_<ACC>.py`; `python3 -I research/censo/scripts/gate_censo.py --acc <ACC>` roda a suíte inteira sem pulos, os validadores do corpus, a conferência do catálogo e a allowlist. Os planos ficam congelados por SHA-256 em `research/censo/PLANO.md`. Os testes do censo contam à parte dos 384 testes do núcleo. Ver [`research/censo/README.md`](../../research/censo/README.md).

## 5. Estrutura do repositório

| Caminho | Papel |
|---|---|
| `pipeline/lib/` | Biblioteca central (`coloc_abf`, `harmoniza`, `ols`, `stats_core`, `gwas_fonte`, `fontes_qtl`) |
| `pipeline/scripts/` | Pontos de entrada: `qc_gwas_*`, `clumping_descoberta`, `coloc_*`, `finemap_*`, `analise_*`, `gera_figuras*`, `gera_preprint_pdf` |
| `pipeline/reports/` | Relatórios Markdown gerados e `figuras/` |
| `pipeline/data/` | Dados derivados pequenos, tabelas de proveniência, checksums |
| `pipeline/acceptance/` | Checagens de aceitação determinísticas que qualquer sessão pode refazer |
| `tests/` | 11 módulos de pytest |
| `corpus/` | Estudos, afirmações, achados, evidências, `numbers.json`, manifesto de release, validadores |

## 6. Como contribuir

- Crie um branch a partir de `main`; mantenha `make test` e `make corpus` verdes; nenhum teste pulado.
- Uma mudança que altera um número reportado precisa atualizar, no mesmo pull request, o relatório, o texto que o cita e o hash da evidência (`python pipeline/scripts/rehash_evidence.py` para simular, `--write` para gravar; ele se recusa a refazer o hash de uma linha que já não contém o valor).
- Achados abertos de revisão automática são triados na [issue #6](https://github.com/BlackYuriJDU/dcj-study/issues/6).
