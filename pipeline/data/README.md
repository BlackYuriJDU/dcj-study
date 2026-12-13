# pipeline/data — dados derivados e proveniência

> Regra do projeto: dado bruto grande não entra no git; dado derivado pequeno
> entra com fonte, licença e checksum. Nenhum dado de paciente.

## O que está versionado

| Arquivo | Origem | Licença / limite |
|---|---|---|
| `GSE160208_series_matrix.txt.gz` | GEO GSE160208 (cérebro, 47 amostras) | GEO público; verificar os termos da série antes de redistribuir |
| `GSE140069_series_matrix.txt.gz` | GEO GSE140069 (sangue, 57 vs 48) | GEO público; verificar os termos da série |
| `GSE140069_dados_processados.xlsx` | suplemento oficial dos autores do GSE140069 | GEO/suplemento; citar o artigo original |
| `eqtl_*_stx6.tsv`, `sqtl_*_stx6.tsv` | eQTL Catalogue release 8 (recorte regional de STX6) | dados abertos do eQTL Catalogue; release, commit e SHA-256 em `proveniencia_qtl.tsv` |
| `stx6_crosscheck_input.tsv`, `stx6_crosscheck_colocR_output.tsv` | derivados da meta-eQTL + `coloc.abf` (R 4.5.3, coloc 5.2.3) | derivados do projeto; ver `relatorio_validacao_coloc_R.md` |
| `ld_1000g_eur_stx6.tsv.gz` | dosagens (0/1/2) de 503 europeus do 1000 Genomes phase 3 (GRCh37) nas 388 variantes harmonizadas de STX6 que o painel tem; gerado por `obter_ld_1000g.py`; SHA-256 `d4352af2440841dc53f7d25111f2656ef9b4774d3a3d3430083342d370b46bec` | dados abertos do IGSR, sem restrição de uso; citar 1000 Genomes Project Consortium, Nature 2015 |
| `stx6_coloc_susie_R_output.tsv` | saída do susieR 0.14.2 + coloc 5.2.3 (R 4.5.3) para STX6 (`coloc_susie_R.R`); SHA-256 `10510c5cff84c077a6f2fbcdf9fd500e0d47a82337314a30a0bff63fb1f3c851`. O cabeçalho traz o MD5 da entrada e do LD que o R leu | derivado do projeto; conferido por `confere_coloc_susie_R.py` |
| `claude_science_p3_simulacoes.csv` | simulações individuais da conferência cega do Claude Science (prompt 3 do pacote 03; susieR em R, rodado por Arthur no app de desktop em 2026-12-13); SHA-256 `c6b2399dff6889469e5cb8d5f7f4bdb5bf9f455c26db6b8f6f052dca44fb39b6` | derivado do projeto; recontado em `tests/test_susie_rss.py` |
| `kiaa1614_coloc_susie_R_output.tsv` | idem para KIAA1614; SHA-256 `09147140a706ae7189c0bb7325766cf95447e6c7fa46029501aa3445e470fac3` | derivado do projeto; conferido por `confere_coloc_susie_R.py` |
| `proveniencia_qtl.tsv` | metadados de release, commit, janela, URL e SHA-256 dos caches | metadados do projeto |
| `mirtarbase_MTI_hsa5.csv` | subconjunto do miRTarBase 10.0 (5 miRNAs do estudo; miRNA humano; Functional MTI; qualquer espécie de alvo) | **não é o dump completo**; miRTarBase 10.0 (Huang et al., Nucleic Acids Res 2022); citação obrigatória. **Licença dos dados não confirmada** (2026-12-08): o site do miRTarBase não pôde ser consultado nesta verificação; o artigo de 2025 é CC BY-NC 4.0, o que não cobre o banco. Mantido provisoriamente porque a análise exploratória cérebro × sangue e 8 testes dependem dele; se os termos proibirem a redistribuição, sai do repo antes da release (issue #6) |
| `mde_nfl_slope.json` | saída de `mde_nfl_slope.py` | derivado do projeto |
| `alphagenome_loci_plan.json` | plano de coordenadas GRCh37/GRCh38; nenhum score | derivado do projeto; AlphaGenome não executado |

## O que NÃO está versionado

- `GCST90001389_buildGRCh37.tsv.gz` (197 MB): baixado por
  `pipeline/scripts/obter_gwas.py`, que confere o MD5
  `071790d80ccae0b41adabc7e0eefbf53`. Fonte: GWAS Catalog/GCST90001389.
- `offset_ensembl_cache.json`: cache descartável da checagem de offset.
- `*.part`: download em andamento.
- `*.tbi`: índices tabix baixados pelo htslib.

## Como regenerar

```bash
python pipeline/scripts/obter_gwas.py                 # GWAS + MD5
python pipeline/scripts/obter_mirtarbase.py --csv caminho/MTI.csv
python pipeline/scripts/registra_proveniencia_qtl.py  # confere SHA-256 dos caches
```

O dump completo do miRTarBase não é redistribuído: o repo guarda apenas o
subconjunto dos 5 miRNAs usado na análise de integração. O script
`obter_mirtarbase.py --check` confere o subconjunto contra o dump, quando ele
estiver disponível localmente.

## Regra de licença

Se a licença de uma fonte não estiver registrada, o dado entra como
**metadata-only** (ID, data e hash), nunca como payload. Foi por isso que o dump
de 24 MB do miRTarBase saiu do git em 2026-12-07.
