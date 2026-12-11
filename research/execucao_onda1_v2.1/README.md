# Execução da onda 1 do plano v2.1 — como reproduzir

Relatório: `RELATORIO.md`. Dados brutos grandes não ficam aqui (IDATs 2 GB, series matrix 470 MB).

```bash
# P0/H1 — fase dos haplótipos do STX6 (JSONs do Ensembl REST já salvos em dados/ensembl)
python -I scripts/p0_fase_haplotipos_stx6.py dados/ensembl

# H2 — sinais de imagem (dados/ot_coloc_scjd.tsv vem do conector Open Targets; JSON bruto em dados/ot_coloc_scjd_raw.json)
python -I scripts/h2_sinais_imagem.py dados/ot_coloc_scjd.tsv dados

# H3 — GSE156994
#   baixar: https://ftp.ncbi.nlm.nih.gov/geo/series/GSE156nnn/GSE156994/suppl/GSE156994_RAW.tar (+ matrix/GSE156994_series_matrix.txt.gz)
#   manifesto: GPL13534_HumanMethylation450_15017482_v.1.1.csv.gz dentro do tar; remover as 7 linhas de cabeçalho
#   e cortar as linhas de controle para 4 campos (ver RELATORIO.md §4)
#   referência celular: EpiDISH data/centDHSbloodDMC.m.rda (github.com/sjczheng/EpiDISH)
pip install methylprep rdata pyarrow statsmodels scipy
python -I scripts/h3_preprocessa_idat_minimo.py RAW_DIR manifest_450k_mp.csv gse156994_betas_min.parquet
python -I scripts/h3_metadados.py GSE156994_series_matrix.txt.gz GSE156994_sCJDvsCtrl_ChAMP_SampleSheet.csv.gz RAW_DIR dados/gse156994_metadados.tsv
python -I scripts/h3_analise.py gse156994_betas_min.parquet GSE156994_series_matrix.txt.gz dados/gse156994_metadados.tsv centDHSbloodDMC.m.rda dados
python -I scripts/h3_sensibilidade_sexo.py gse156994_betas_min.parquet manifest_450k_mp.csv dados/gse156994_metadados.tsv dados/h3_proporcoes_celulares.tsv dados/h3_sensibilidade_sexo.txt
```

Versões: Python 3.13, pandas 3.0.5, statsmodels 0.15.0, scipy 1.18.1, methylprep 1.7.1 (só o leitor de IDAT). Open Targets e Ensembl consultados em 2026-12-11.

Nota: os genótipos individuais do 1000G (Ensembl, `g_*.json`, `eur.json`) não são versionados; regenere com
`curl -H 'Content-Type: application/json' https://rest.ensembl.org/variation/human/<rs>?genotypes=1` e
`https://rest.ensembl.org/info/variation/populations/homo_sapiens/1000GENOMES:phase_3:EUR`.
