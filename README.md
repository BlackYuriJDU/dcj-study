# dcj-study — reanálise independente de dados públicos da DCJ

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.22164909.svg)](https://doi.org/10.5281/zenodo.22164909)
[![CI](https://github.com/BlackYuriJDU/dcj-study/actions/workflows/ci.yml/badge.svg)](https://github.com/BlackYuriJDU/dcj-study/actions/workflows/ci.yml)
[![License: MIT](https://img.shields.io/badge/license-MIT-blue.svg)](LICENSE)

> **Doença de Creutzfeldt-Jakob esporádica (sCJD).** Reanálise auditável do GWAS público GCST90001389, da expressão cerebral GSE160208 e do miRNA sanguíneo GSE140069. Apenas dados públicos e anonimizados; nenhum paciente novo.

**Pesquisador independente:** Arthur Araújo da Silva · Brasil · [GitHub](https://github.com/BlackYuriJDU)

> **Revisão pendente.** A correção do §4.7 (colocalização STX6) foi verificada por três implementações, mas a revisão humana de genética estatística ainda está pendente.

---

## O que este repositório é — e o que não é

| É | Não é |
|---|---|
| Verificação independente de dados públicos já depositados | Estudo com pacientes, amostras novas ou dados identificáveis |
| Código, relatórios e testes que recalculam cada número central | Um conselho clínico, diagnóstico ou indicação de tratamento |
| Reprodução de achados já publicados, com limites declarados | Uma descoberta inédita ou uma revisão por pares |
| Um registro público de correção de um erro próprio | Uma alegação de causalidade ou de mediação |

## Resultado em 30 segundos

| Resultado | Valor |
|---|---|
| Variantes do GWAS analisadas | 6.314.492 (0 malformadas) |
| Loci publicados reproduzidos | 3/3 — PRNP (p = 1,62×10⁻¹⁵), GAL3ST1 (6,18×10⁻¹⁰), STX6 (7,51×10⁻⁹) |
| Inflação genômica (λGC) | 1,0587; gradiente entre faixas de MAF de 0,0156 |
| Fine-mapping do STX6 (massa no haplótipo líder, r² ≥ 0,8) | 90,5% (painéis ALL e EUR) |
| Colocalização STX6 × eQTL cerebral (5 coortes; 2.156 amostras) | **PP.H4 = 0,98** com priors padrão do `coloc`; 0,83 com p12 = 1×10⁻⁶ |
| Expressão cerebral (GSE160208) | 441 de 742 genes estimáveis com FDR < 0,05 |
| miRNA sanguíneo (GSE140069) | 89 → 1 significativo após ajuste por idade, sexo e RIN |
| Testes | 195, sem pulos no CI; cada resultado central tem teste de reprodutibilidade, com referência independente onde declarado |

> **Leia junto:** [`preprint/manuscrito_preprint.md`](preprint/manuscrito_preprint.md) (v0.5) e [`CORRECOES.md`](CORRECOES.md), que lista cada número que mudou da v0.4 para a v0.5.

## A correção de novembro de 2026

A v0.4 afirmava que o sinal de STX6 **não** colocalizava com o eQTL cerebral de STX6 (H3 ≈ 0,995). A afirmação estava errada e vinha de um erro de fórmula no nosso próprio código. Corrigida e conferida variante a variante contra o `coloc.abf` 5.2.3, a análise dá **PP.H4 = 0,98** (0,83 com p12 = 10⁻⁶), sob o modelo de uma variante causal por traço. Isso **reproduz** o que Jones et al. (2020) e Küçükali et al. (2025) já publicaram; não é mediação e não é novidade. O registro completo está em [`CORRECOES.md`](CORRECOES.md).

**Colocalização não é mediação.** O achado sustenta uma variante causal compartilhada sob um modelo; não mostra que a expressão de STX6 esteja no caminho causal da doença.

## Como reproduzir

Pré-requisitos: Python 3.12+ e ~1 GB de espaço livre.

```bash
git clone https://github.com/BlackYuriJDU/dcj-study.git
cd dcj-study
python3 -m venv .venv
source .venv/bin/activate          # Windows: .venv\Scripts\activate
pip install -r requirements.txt

python -m pytest tests/ -q -rs     # suíte completa; nenhum teste pode ser pulado
python pipeline/scripts/obter_gwas.py          # baixa o GWAS (188 MB) e confere o MD5
python pipeline/scripts/qc_gwas_gcst90001389.py
python pipeline/scripts/analise_gse160208.py
python pipeline/scripts/analise_gse140069.py
python pipeline/scripts/gera_figuras.py
```

O núcleo estatístico (`pipeline/lib/`) usa apenas a biblioteca padrão. Os pacotes de `requirements.txt` são necessários para ler a planilha, gerar figuras/PDF, consultar o eQTL Catalogue e rodar os testes. O GWAS completo não é versionado; o script baixa e confere o MD5.

## Mapa do repositório

| Caminho | Conteúdo |
|---|---|
| `preprint/` | Manuscrito em inglês (v0.5) e PDF |
| `pipeline/lib/` | Núcleo estatístico: colocalização, harmonização, OLS, acesso a GWAS/eQTL |
| `pipeline/scripts/` | Scripts de análise, QC, figuras e PDF |
| `pipeline/reports/` | Relatórios com números intermediários e figuras |
| `pipeline/data/` | Dados derivados pequenos, proveniência e checksums (ver `pipeline/data/README.md`) |
| `tests/` | Testes que recalculam os resultados centrais |
| `corpus/` | Camada de evidência: estudos, claims, evidência, números e manifesto de release |
| `research/` | Estado da arte, catálogo de datasets e revisão de literatura |
| `auditoria/` | Dossiê e progresso da auditoria de 2026-11 |
| `CORRECOES.md` | Correções da v0.4 → v0.5, com antes/depois |
| `CITATION.cff` | Metadados de citação |
| `LICENSE` | Licença do código e da documentação |

## Dados e disponibilidade

- **GWAS:** GCST90001389 (GWAS Catalog; 6.314.492 variantes, GRCh37). Baixado por `pipeline/scripts/obter_gwas.py` com MD5 `071790d80ccae0b41adabc7e0eefbf53`.
- **Expressão cerebral:** GSE160208 (GEO; 47 amostras, painel NanoString de 800 genes).
- **miRNA sanguíneo:** GSE140069 (GEO; 57 casos, 48 controles).
- **eQTL:** eQTL Catalogue release 8 (GTEx v10 DLPFC/cerebelo, CommonMind, ROSMAP, BrainSeq), com SHA-256 em `pipeline/data/proveniencia_qtl.tsv`.
- **LD:** 1000 Genomes phase 3, via Ensembl REST.
- Nenhum dado controlado ou identificável. Nenhum paciente novo.

## Citação e licença

- **Citação:** use [`CITATION.cff`](CITATION.cff). O DOI vigente é o do registro limpo `10.5281/zenodo.23173672` (v0.4); a versão v0.5 terá novo DOI após o release. **Não cite** o registro antigo anterior à limpeza de privacidade (ver `CORRECOES.md`).
- **Licença:** MIT para código e documentação (`LICENSE`). Textos e relatórios podem ser reutilizados com atribuição.

## Limitações

- Apenas estatísticas de resumo: sem fine-mapping conjunto com genótipos; a inferência é em nível de haplótipo.
- A colocalização assume no máximo uma variante causal por traço e não modela LD; PP.H4 é sensível a p12.
- O eQTL é de tecido adulto bulk (DLPFC/cerebelo), que aproxima — mas não reproduz — o tecido afetado na sCJD.
- Estudo de autor único, sem revisão por pares até a data deste README.
- Não há alegação clínica. Para decisões médicas, procure um neurologista.

## Escopo e ética

Este repositório publica apenas **pesquisa computacional sobre sCJD**, com dados públicos e anonimizados. Não contém dados de pacientes nem material clínico. Conteúdo informativo não substitui avaliação médica. No Brasil, a DCJ é de notificação compulsória.

## Contato

- Issues: <https://github.com/BlackYuriJDU/dcj-study/issues>
- GitHub: <https://github.com/BlackYuriJDU>
- ORCID: a adicionar
