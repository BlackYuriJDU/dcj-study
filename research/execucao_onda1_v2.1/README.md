# Execução da onda 1 do plano v2.1 — como reproduzir

Relatório: `RELATORIO.md`. Dados brutos grandes não ficam aqui (IDATs 2 GB, series matrix 470 MB), nem os genótipos individuais do 1000G.

```bash
# 0. Ambiente (antes de qualquer script), a partir da raiz do repositório
cd research/execucao_onda1_v2.1
python -m venv .venv && . .venv/bin/activate
pip install -r requirements.txt

# P0/H1 — fase dos haplótipos do STX6 (genótipos faseados do 1000G fase 3 EUR, Ensembl REST)
mkdir -p /tmp/p0
curl -s -H 'Content-Type: application/json' \
  'https://rest.ensembl.org/info/variation/populations/homo_sapiens/1000GENOMES:phase_3:EUR' > /tmp/p0/eur.json
for rs in rs11586493 rs3747957 rs1044595 rs1411478 rs10753232; do
  curl -s -H 'Content-Type: application/json' "https://rest.ensembl.org/variation/human/$rs?genotypes=1" > /tmp/p0/g_$rs.json
  sleep 0.3
done
python -I scripts/p0_fase_haplotipos_stx6.py /tmp/p0          # saída igual a dados/p0_haplotipos_stx6.txt
# (dados/ensembl/rs*.json são os registros de frequência por população, usados na tabela de alelos do relatório)

# H2 — sinais de imagem (dados/ot_coloc_scjd.tsv vem do conector Open Targets; JSON bruto em dados/ot_coloc_scjd_raw.json)
python -I scripts/h2_sinais_imagem.py dados/ot_coloc_scjd.tsv dados

# H3 — GSE156994
#   baixar de https://ftp.ncbi.nlm.nih.gov/geo/series/GSE156nnn/GSE156994/: suppl/GSE156994_RAW.tar,
#   suppl/GSE156994_sCJDvsCtrl_ChAMP_SampleSheet.csv.gz e matrix/GSE156994_series_matrix.txt.gz
#   mkdir RAW_DIR && tar -xf GSE156994_RAW.tar -C RAW_DIR      # IDATs GSM*_Grn.idat.gz e GSM*_Red.idat.gz
#   manifesto: RAW_DIR/GPL13534_HumanMethylation450_15017482_v.1.1.csv.gz (veio no tar); remover as 7 linhas de
#   cabeçalho, cortar as linhas de controle para 4 campos (ver RELATORIO.md §4) e salvar como manifest_450k_mp.csv
#   referência celular: EpiDISH data/centDHSbloodDMC.m.rda (github.com/sjczheng/EpiDISH)
python -I scripts/h3_preprocessa_idat_minimo.py RAW_DIR manifest_450k_mp.csv gse156994_betas_min.parquet   # grava também gse156994_betas_min_qc.tsv
python -I scripts/h3_metadados.py GSE156994_series_matrix.txt.gz GSE156994_sCJDvsCtrl_ChAMP_SampleSheet.csv.gz RAW_DIR dados/gse156994_metadados.tsv
python -I scripts/h3_analise.py gse156994_betas_min.parquet GSE156994_series_matrix.txt.gz dados/gse156994_metadados.tsv centDHSbloodDMC.m.rda dados
python -I scripts/h3_sensibilidade_sexo.py gse156994_betas_min.parquet manifest_450k_mp.csv dados/gse156994_metadados.tsv dados/h3_proporcoes_celulares.tsv dados/h3_sensibilidade_sexo.txt
python -I scripts/h3_robustez.py gse156994_betas_min.parquet dados/gse156994_metadados.tsv dados/h3_proporcoes_celulares.tsv dados/h3_robustez.txt
```

Versões em `requirements.txt` (Python 3.13). Do `methylprep` só se usa o leitor de IDAT: o pipeline completo dele (`run_pipeline`) não roda com pandas 3, e a tentativa com ele foi retirada. Open Targets e Ensembl consultados em 2026-12-11.
