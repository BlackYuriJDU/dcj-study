"""Recorta CpGs de uma matriz transposta (uma amostra por linha, CpGs nas colunas), como GSE153712_normalized_average_betas.
Lê gzip da entrada padrão ('-') ou de arquivo; grava com CpGs nas linhas e amostras nas colunas.
Uso: python extrai_transposta.py MATRIZ.gz|- LISTA_CPGS.txt SAIDA.tsv"""
import sys, gzip
src, lst, out = sys.argv[1:4]
want = set(l.strip() for l in open(lst) if l.strip())
f = gzip.open(sys.stdin.buffer if src == '-' else src, 'rt')
hdr = f.readline().rstrip('\n'); sep = '\t' if '\t' in hdr else ','
h = [x.strip('"') for x in hdr.split(sep)]
idx = [i for i, x in enumerate(h) if x in want]
off = 0
amostras, linhas = [], []
for line in f:
    v = line.rstrip('\n').split(sep)
    if not linhas: off = len(v) - len(h)   # cabeçalho sem a coluna do nome da amostra
    amostras.append(v[0].strip('"')); linhas.append([v[i + off] for i in idx])
with open(out, 'w') as o:
    o.write('ID\t' + '\t'.join(amostras) + '\n')
    for j, i in enumerate(idx):
        o.write(h[i] + '\t' + '\t'.join(r[j] for r in linhas) + '\n')
print(out, 'CpGs', len(idx), 'de', len(want), 'amostras', len(amostras), 'deslocamento', off)
