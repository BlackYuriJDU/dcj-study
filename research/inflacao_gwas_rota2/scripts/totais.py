"""Somas dos pesos das arquiteturas simuladas sobre todos os SNPs causais candidatos.
Uso: python -I totais.py <pasta dos c*.npz> <pasta plink> <painel.txt> <pasta magenpy>
l^-1,5 é estimado no cromossomo 22 (razão para a soma de 1/l) e extrapolado: o h2 desse cenário é aproximado."""
import glob, json, sys, pathlib
import numpy as np
sys.path.insert(0, str(pathlib.Path(__file__).parent))
import painel_ld as P
bl, plink, amostras, mag = sys.argv[1:5]
f = sorted(glob.glob(f'{bl}/c*.npz')); assert len(f) == 22, len(f)
T = sum(np.load(x)['tam'].sum(0) for x in f)
bim, bed, pop, n = P.genotipos(plink, 22, amostras); bp = bim.bp.to_numpy(); s1 = s15 = 0
for ini, fim in json.load(open(f'{mag}/chr_22/.zattrs'))['Estimator properties']['LD blocks']:
    t = np.flatnonzero((bp >= ini) & (bp < fim)); X, gl = P.padroniza(P.TAB[bed[t]].reshape(len(t), -1)[:, :n].T, pop)
    l = np.maximum(np.concatenate([P.cov2(X[:, x:x + 4000], X, gl, np.ones(len(t[x:x + 4000]))).sum(1) for x in range(0, len(t), 4000)]), 1); s1 += (1 / l).sum(); s15 += (l ** -1.5).sum()
json.dump(dict(u=float(T[:12].sum()), l1=float(T[12]), l15=float(T[12] * s15 / s1), l10=float(T[[0, 1, 6, 7]].sum()), classes=T.tolist()), open(f'{bl}/totais.json', 'w'), indent=1)
print(open(f'{bl}/totais.json').read())
