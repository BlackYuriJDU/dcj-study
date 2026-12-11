"""Recorta de uma matriz de betas do GEO (texto gzip; series matrix ou arquivo suplementar tab/csv) só as linhas dos CpGs pedidos.
Descarta colunas de p de detecção. Aceita '-' como entrada (fluxo gzip pela entrada padrão).
Uso: python extrai_cpgs_mapa.py MATRIZ.gz|- LISTA_CPGS.txt SAIDA.tsv"""
import sys, gzip
src, lst, out = sys.argv[1:4]
want = set(l.strip() for l in open(lst) if l.strip())
f = gzip.open(sys.stdin.buffer if src == '-' else src, 'rt')
hdr = f.readline()
if hdr.startswith('!'):                      # series matrix: pula até a tabela
    for hdr in f:
        if hdr.startswith('!series_matrix_table_begin'):
            hdr = f.readline(); break
hdr = hdr.rstrip('\n'); sep = '\t' if '\t' in hdr else ','
h = [x.strip('"') for x in hdr.split(sep)]
keep = [i for i, x in enumerate(h) if i > 0 and 'pval' not in x.lower() and 'detection' not in x.lower()]
n = 0
with open(out, 'w') as o:
    o.write('ID\t' + '\t'.join(h[i] for i in keep) + '\n')
    for line in f:
        k = line.split(sep, 1)[0].strip('"')
        if k in want:
            v = line.rstrip('\n').split(sep)
            o.write(k + '\t' + '\t'.join(v[i].strip('"') for i in keep) + '\n'); n += 1
print(out, 'linhas', n, 'de', len(want), 'colunas', len(keep))
