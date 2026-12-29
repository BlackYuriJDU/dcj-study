"""O que a genética prevê para os contrastes de `pares.py`: soma, sobre os ~10 milhões de SNPs do 1000G, de cov(contraste, x_k)^2 (sem viés de amostra).
Só painéis de LD, nenhum GWAS. Uso: python -I pares_previsto.py <magenpy> <plink> <painel.txt> <snps.npz> <totais.json> saida.json <cromossomos...>"""
import json, sys, pathlib
import numpy as np, pandas as pd
sys.path.insert(0, str(pathlib.Path(__file__).parent))
import painel_ld as P, pares as Q
from tabela_snps import texto


def um(a):
    mag, plink, amostras, snps, c = a; rng = np.random.default_rng([6, c]); r = f'{mag}/chr_{c}'; bp = P.zarr1(r + '/metadata/bp').astype(int); a1, a2 = texto(r + '/metadata/a1'), texto(r + '/metadata/a2'); maf = P.zarr1(r + '/metadata/maf')
    G = np.load(snps); perm = set(G['bp'][G['chr'] == c].tolist()); dat, ptr = P.zarr1(r + '/matrix/data'), P.zarr1(r + '/matrix/indptr'); bim, bed, pop, n = P.genotipos(plink, c, amostras); bb = bim.bp.to_numpy()
    s = pd.Series(np.arange(len(bb)), bb); k = s[~s.index.duplicated(keep=False)].reindex(bp).to_numpy(); ok = np.isfinite(k); k = np.where(ok, k, 0).astype(int); b1, b2 = bim.a1.to_numpy(str)[k], bim.a2.to_numpy(str)[k]
    sg = np.where((b1 == a1) & (b2 == a2), 1, np.where((b1 == a2) & (b2 == a1), -1, 0)) * ok; ok = (sg != 0) & np.isin(bp, list(perm)) & (maf >= .01); num, den = np.zeros((6, 13)), np.zeros(6)
    for ini, fim in json.load(open(r + '/.zattrs'))['Estimator properties']['LD blocks']:
        u = np.flatnonzero(ok & (bp >= ini) & (bp < fim)); t = np.flatnonzero((bb >= ini) & (bb < fim))
        if len(u) < 20:
            continue
        I, J, V, C = [], [], [], []
        for i in u[rng.random(len(u)) < .25]:
            v = dat[ptr[i]:ptr[i + 1]] / 127; q = i + 1 + np.arange(len(v)); m = ok[q] & (bp[q] < fim); v, q = v[m], q[m]; f = np.digitize(v ** 2, Q.R2) - 1; I.append(i); J.append(i); V.append(0.); C.append(0)
            for b in range(2, 6):
                w = np.flatnonzero(f == b)
                if len(w):
                    j = w[rng.integers(len(w))]; I.append(i); J.append(q[j]); V.append(v[j]); C.append(b)
        I, J, V, C = map(np.array, (I, J, V, C)); g = P.TAB[bed[t]].reshape(len(t), -1)[:, :n].T; X, gl = P.padroniza(g, pop); f = np.where(g < 0, 0, g).mean(0) / 2; mf = np.minimum(f, 1 - f)
        la = np.concatenate([P.cov2(X[:, x:x + 4000], X, gl, np.ones(len(t[x:x + 4000]))).sum(1) for x in range(0, len(t), 4000)]); cl = np.digitize(la, P.FAIXAS_LD[1:-1]) + 6 * np.digitize(mf, P.FAIXAS_MAF[1:-1])
        lo = np.searchsorted(t, k[I]), np.searchsorted(t, k[J]); Y = X[:, lo[0]] * sg[I] - V * X[:, lo[1]] * sg[J]; vr = (Y ** 2).sum(0) / gl; c2 = P.cov2(Y, X, gl, vr); z = 1 / (1 - V ** 2)
        S = np.c_[np.stack([c2[:, cl == b].sum(1) for b in range(12)], 1), c2 @ (1 / np.maximum(la, 1))] * z[:, None]
        for b in range(6):
            num[b] += S[C == b].sum(0); den[b] += (vr * z)[C == b].sum()
    return num, den


if __name__ == '__main__':
    from concurrent.futures import ProcessPoolExecutor
    mag, plink, am, snps, tot, saida = sys.argv[1:7]; cs = list(map(int, sys.argv[7:])); T = np.array(json.load(open(tot))['classes']); N = 17679
    with ProcessPoolExecutor(2) as ex:
        r = list(ex.map(um, [(mag, plink, am, snps, c) for c in cs]))
    S = sum(x[0] for x in r)[[0, 2, 3, 4, 5]] / sum(x[1] for x in r)[[0, 2, 3, 4, 5], None]
    o = {'cromossomos': cs, 'S': S.tolist(), 'uniforme': (N * S[:, :12].sum(1) / T[:12].sum()).tolist(), '1/l': (N * S[:, 12] / T[12]).tolist(), 'classes': (N * S[:, :12] / T[:12]).tolist()}; json.dump(o, open(saida, 'w'), indent=1)
    for k in ('uniforme', '1/l'):
        x = np.array(o[k]); print(k, 'por h2', np.round(x, 4), 'relativo ao SNP sozinho', np.round(x / x[0], 3))
    x = np.array(o['classes']); print(np.round(x / x[0], 2).T)
