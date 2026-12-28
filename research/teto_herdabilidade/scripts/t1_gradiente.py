"""T1 (emenda 1): os efeitos do GWAS acompanham diferenças de frequência entre subpopulações europeias?
Uso: python -I t1_gradiente.py hm3.npz painel resultados/t1.json"""
import json, pathlib, sys
import numpy as np
from scipy.stats import norm
sys.path.insert(0, str(pathlib.Path(__file__).parent))
import estima as E
d = E.carrega(sys.argv[1]); diag = json.loads(str(d['diag'])); d |= {k: diag[k] for k in ('M_eur', 'M_ukb')}
G = np.load(sys.argv[2] + '.npy', mmap_mode='r'); m = np.load(sys.argv[2] + '_meta.npz'); j = m['j']
f = {}
for p in np.unique(m['pop']):
    g = np.asarray(G[:, m['pop'] == p], np.int16); ok = g >= 0
    f[p] = np.where(ok, g, 0).sum(1) / (2 * ok.sum(1))
a1, a2, ea, oa = m['a1'], m['a2'], d['ea'][j], d['oa'][j]
comp = {'A': 'T', 'T': 'A', 'C': 'G', 'G': 'C'}
nao_pal = np.array([comp[x] != y for x, y in zip(ea, oa)])
s = np.where((a1 == ea) & (a2 == oa), 1, np.where((a1 == oa) & (a2 == ea), -1, 0))
usa = nao_pal & (s != 0) & (d['maf'][j] >= .01) & E.fora(d, 'PRNP')[j]
print('SNPs', usa.sum(), 'alelos sem par', int((s == 0).sum()))
z = (d['z'][j] * s)[usa]                                      # z por cópia de A1
fm = np.mean([f[p] for p in f], 0)[usa]; dp = np.sqrt(2 * fm * (1 - fm))
F = {p: f[p][usa] for p in f}
norte = (F['GBR'] + F['CEU']) / 2
eixos = {'sul - norte': (F['TSI'] + F['IBS']) / 2 - norte, 'FIN - norte': F['FIN'] - norte, 'TSI - IBS': F['TSI'] - F['IBS']}
ordem = np.lexsort((d['bp'][j][usa], d['chr'][j][usa])); bl = np.array_split(ordem, 200)
res = {'n_snps': int(usa.sum()), 'eixos': {}}
def corr(x, y):
    s = np.array([[np.dot(x[b], y[b]), np.dot(x[b], x[b]), np.dot(y[b], y[b])] for b in bl]); t = s.sum(0)
    r = t[0] / np.sqrt(t[1] * t[2]); q = t - s; rd = q[:, 0] / np.sqrt(q[:, 1] * q[:, 2]); n = len(rd)
    return float(r), float(np.sqrt((n - 1) / n * ((rd - rd.mean()) ** 2).sum()))
l = d['l_eur'][j][usa]; x2 = d['chi2'][j][usa]; q = x2 <= 80
for k, v in eixos.items():
    x = v / dp; r, ep = corr(x, z)
    # chi2 médio por quintil de |d|, na mesma escala, e chi2 ~ 1 + l + d^2
    A = np.c_[np.ones(q.sum()), l[q], x[q] ** 2]; w = 1 / np.maximum(l[q], 1)
    b = np.linalg.solve((A * w[:, None]).T @ A, (A * w[:, None]).T @ x2[q])
    qq = np.quantile(np.abs(x), np.linspace(0, 1, 6)); cl = np.clip(np.searchsorted(qq, np.abs(x), 'right') - 1, 0, 4)
    res['eixos'][k] = dict(r=r, ep=ep, z=r / ep, p=float(2 * norm.sf(abs(r / ep))), chi2_quintis=[float(x2[(cl == i) & q].mean()) for i in range(5)],
                           inclinacao_d2=float(b[2]), chi2_explicado_d2=float(b[2] * (x[q] ** 2).mean()), intercepto_com_d2=float(b[0]))
    print(k, {a: (np.round(c, 4) if not isinstance(c, list) else np.round(c, 3)) for a, c in res['eixos'][k].items()})
json.dump(res, open(sys.argv[3], 'w'), indent=1, ensure_ascii=False)
