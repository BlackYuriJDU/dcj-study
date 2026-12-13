"""Metadados do GSE156994 a partir da series matrix + planilha ChAMP (chip e posição).
Uso: python h3_metadados.py SERIES_MATRIX_GZ SAMPLESHEET_GZ FILELIST_DIR_IDAT SAIDA_TSV"""
import sys, gzip, glob, os, re, pandas as pd
sm, ss, idat_dir, out = sys.argv[1:5]
meta = {}
with gzip.open(sm, 'rt') as f:
    for l in f:
        if l.startswith('!series_matrix_table_begin'): break
        if l.startswith('!Sample_title') or l.startswith('!Sample_geo_accession') or l.startswith('!Sample_characteristics_ch1'):
            k = l.split('\t')[0]; v = [x.strip().strip('"') for x in l.rstrip('\n').split('\t')[1:]]
            if k == '!Sample_characteristics_ch1':
                key = v[0].split(':')[0].strip(); meta[key] = [x.split(':', 1)[1].strip() for x in v]
            else: meta[k] = v
d = pd.DataFrame(meta).rename(columns={'!Sample_title': 'nome', '!Sample_geo_accession': 'gsm', 'sample_group': 'grupo', 'Sex': 'sexo', 'codon129 genotype': 'codon129', 'mrc scale': 'mrc', 'age': 'idade'})
chips = {}
for f in glob.glob(os.path.join(idat_dir, 'GSM*_Grn.idat.gz')):
    g, chip, pos = os.path.basename(f).split('_')[:3]; chips[g] = (chip, pos)
d['chip'] = d.gsm.map(lambda g: chips.get(g, (None, None))[0]); d['posicao'] = d.gsm.map(lambda g: chips.get(g, (None, None))[1])
d['idade'] = pd.to_numeric(d.idade, errors='coerce'); d['mrc'] = pd.to_numeric(d.mrc, errors='coerce')
d['caso'] = (d.grupo != 'CTRL').astype(int); d['feminino'] = (d.sexo.str.lower() == 'female').astype(int)
d.to_csv(out, sep='\t', index=False); print(d.grupo.value_counts()); print(d.head())
