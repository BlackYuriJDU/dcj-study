"""P0: fase dos alelos do haplótipo STX6 em 1000G fase 3 EUR (genótipos faseados do Ensembl REST).
Uso: python p0_fase_haplotipos_stx6.py DIR_COM_JSON
DIR deve ter eur.json (info/variation/populations/.../EUR) e g_<rs>.json (variation/human/<rs>?genotypes=1)."""
import json, collections, sys, os
d = sys.argv[1]
eur = json.load(open(os.path.join(d, 'eur.json')))
ind = set(i['name'].split(':')[-1] for i in eur[0]['individuals'])
rsl = ['rs11586493', 'rs3747957', 'rs1044595', 'rs1411478', 'rs10753232']
G = {}
for rs in rsl:
    x = json.load(open(os.path.join(d, f'g_{rs}.json')))
    G[rs] = {g['sample'].split(':')[-1]: g['genotype'] for g in x['genotypes'] if g['sample'].startswith('1000GENOMES')}
ref = 'rs11586493'
S = [s for s in ind if all(s in G[r] for r in rsl)]
print('amostras EUR com genótipo nos 5 SNPs:', len(S))
hap = collections.Counter()
for s in S:
    for k in (0, 1):
        hap[tuple(G[r][s].split('|')[k] for r in rsl)] += 1
n = sum(hap.values())
print('haplótipos (ordem', rsl, '):')
for h, c in hap.most_common(8):
    print(' ', h, c, round(c / n, 4))
for rs in rsl[1:]:
    c = collections.Counter()
    for s in S:
        a = G[ref][s].split('|'); b = G[rs][s].split('|')
        c[(a[0], b[0])] += 1; c[(a[1], b[1])] += 1
    print(ref, 'x', rs, dict(c))
