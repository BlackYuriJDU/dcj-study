"""Recorta linhas de CpGs de uma planilha .xlsx grande (GSE229738), lendo o XML em fluxo, sem carregar a planilha.
Uso: python extrai_xlsx.py PLANILHA.xlsx LISTA_CPGS.txt SAIDA.tsv"""
import sys, zipfile, re
import xml.etree.ElementTree as ET
src, lst, out = sys.argv[1:4]
want = set(l.strip() for l in open(lst) if l.strip())
NS = '{http://schemas.openxmlformats.org/spreadsheetml/2006/main}'
z = zipfile.ZipFile(src)
ss = []
for ev, el in ET.iterparse(z.open('xl/sharedStrings.xml')):
    if el.tag == NS + 'si':
        ss.append(''.join(t.text or '' for t in el.iter(NS + 't'))); el.clear()
def col(ref):
    n = 0
    for ch in re.match(r'[A-Z]+', ref).group(0): n = n * 26 + ord(ch) - 64
    return n - 1
hdr = None; n = 0
with open(out, 'w') as o:
    for ev, el in ET.iterparse(z.open('xl/worksheets/sheet1.xml')):
        if el.tag != NS + 'row': continue
        vals = {}
        for c in el.findall(NS + 'c'):
            v = c.find(NS + 'v')
            if v is None: continue
            x = ss[int(v.text)] if c.get('t') == 's' else v.text
            vals[col(c.get('r'))] = x
        el.clear()
        if not vals: continue
        m = max(vals) + 1; row = [vals.get(i, '') for i in range(m)]
        if hdr is None:
            hdr = row; keep = [i for i, x in enumerate(hdr) if i > 0 and 'pval' not in x.lower() and 'detection' not in x.lower()]
            o.write('ID\t' + '\t'.join(hdr[i] for i in keep) + '\n'); continue
        if row[0] in want:
            o.write(row[0] + '\t' + '\t'.join(row[i] if i < len(row) else '' for i in keep) + '\n'); n += 1
print(out, 'linhas', n, 'de', len(want), 'colunas', len(keep))
