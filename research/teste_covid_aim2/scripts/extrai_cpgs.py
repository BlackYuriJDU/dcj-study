"""Extrai de uma matriz de betas (GEO, texto tab/csv gzip) só as linhas dos CpGs pedidos; descarta colunas de p de detecção.
Uso: python extrai_cpgs.py MATRIZ.gz LISTA_CPGS.txt SAIDA.tsv"""
import sys, gzip
src, lst, out = sys.argv[1:4]
want = set(l.strip() for l in open(lst) if l.strip())
with gzip.open(src, 'rt') as f, open(out, 'w') as o:
    hdr = f.readline().rstrip('\n'); sep = '\t' if '\t' in hdr else ','
    h = [x.strip('"') for x in hdr.split(sep)]
    shift = 0 if h[0] in ('ID', 'ID_REF', '') else 1   # GSE174818: cabeçalho sem a coluna do ID
    keep = [i for i, x in enumerate(h) if not x.endswith('Detection_Pval') and not (i == 0 and shift == 0)]
    o.write('ID\t' + '\t'.join(h[i] for i in keep) + '\n')
    n = 0
    for line in f:
        k = line.split(sep, 1)[0].strip('"')
        if k in want:
            v = line.rstrip('\n').split(sep)
            o.write(k + '\t' + '\t'.join(v[i + shift] for i in keep) + '\n'); n += 1
print(out, 'linhas', n, 'de', len(want))
