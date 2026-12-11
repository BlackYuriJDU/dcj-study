# Mapa de especificidade — como reproduzir

Relatório: `RELATORIO_MAPA.md` (pré-registro em `PRE_REGISTRO.md`, revisão crítica em `REVISAO_CRITICA.md`).
Usa o ambiente e os scripts do teste COVID (`../teste_covid_aim2/`, `requirements.txt` de lá) e os metadados e betas do GSE156994 da onda 1 (`../execucao_onda1_v2.1/`).

```bash
pip install -r ../teste_covid_aim2/requirements.txt
python -I ../teste_covid_aim2/scripts/gera_lista_cpgs.py ../teste_covid_aim2/dados/cpgs38.txt centDHSbloodDMC.m.rda lista.txt
printf 'cg10636246\ncg17515347\ncg03546163\ncg16867657\n' >> lista.txt     # AIM2, FKBP5 e ELOVL2 (substituto da idade)
G=https://ftp.ncbi.nlm.nih.gov/geo/series

# cabeçalhos das series matrix (metadados por amostra)
for g in GSE229738 GSE184047 GSE53740 GSE153712; do p=${g:0:$((${#g}-3))}nnn
  curl -s $G/$p/$g/matrix/${g}_series_matrix.txt.gz | gunzip | sed '/^!series_matrix_table_begin/q' > CAB/${g}_header.txt; done

# recortes (RECORTES/ também precisa dos sub_GSE179325/199591/174818.tsv do teste COVID)
curl -s $G/GSE184nnn/GSE184047/matrix/GSE184047_series_matrix.txt.gz | python -I scripts/extrai_cpgs_mapa.py - lista.txt RECORTES/sub_GSE184047.tsv
curl -s $G/GSE53nnn/GSE53740/matrix/GSE53740_series_matrix.txt.gz   | python -I scripts/extrai_cpgs_mapa.py - lista.txt RECORTES/sub_GSE53740.tsv
curl -s $G/GSE153nnn/GSE153712/suppl/GSE153712_normalized_average_betas.txt.gz | python -I scripts/extrai_transposta.py - lista.txt RECORTES/sub_GSE153712.tsv
curl -sO $G/GSE229nnn/GSE229738/suppl/GSE229738_illumina_methylation_Matrix_processed-adult_onset_still_s_disease_and_healthy_control.xls.gz
curl -sO $G/GSE229nnn/GSE229738/suppl/GSE229738_illumina_methylation_Matrix_processed-disease_control.xls.xlsx
python -I scripts/extrai_cpgs_mapa.py GSE229738_*still*.xls.gz lista.txt RECORTES/sub_GSE229738_aosd.tsv
python -I scripts/extrai_xlsx.py GSE229738_*disease_control.xls.xlsx lista.txt RECORTES/sub_GSE229738_dc.tsv

# análise (8 argumentos)
python -I scripts/mapa.py RECORTES CAB DIR_SERIES_COVID GSE156994_series_matrix.txt.gz gse156994_betas_min.parquet \
  ../execucao_onda1_v2.1/dados/gse156994_metadados.tsv centDHSbloodDMC.m.rda dados

# pós-hoc: entradas por variável de ambiente
export DCJ_META156=../execucao_onda1_v2.1/dados/gse156994_metadados.tsv DCJ_MATRIX156=GSE156994_series_matrix.txt.gz \
  DCJ_MIN_PARQUET=gse156994_betas_min.parquet DCJ_EPIDISH=centDHSbloodDMC.m.rda DCJ_MANIFESTO=manifest_450k_clean.csv \
  DCJ_CPGS38=../teste_covid_aim2/dados/cpgs38.txt DCJ_CABECALHOS=CAB DCJ_SAIDA_MAPA=dados DCJ_RECORTES=RECORTES
for f in scripts/posthoc_*.py; do python -I $f; done      # posthoc_numt.py consulta a API da UCSC (hg19, trilha numtS)
```

`manifest_450k_clean.csv` é o manifesto GPL13534 v1.1 sem as 7 linhas de cabeçalho (ver o README da onda 1).
O `dados/revisor_idat_numt.tsv` é a saída da análise de intensidades das IDATs feita pelo revisor; o script dele não está versionado.
