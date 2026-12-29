"""Intercepto do LDSC com o modelo baselineLD v2.2 (97 anotações; inclui LLD, idade do alelo, recombinação e MAF): método publicado que deixa
a h2 por SNP depender do LD (Gazal 2017). Uso: python -I sldsc.py <pasta baselineLD> <pasta eur_w_ld_chr> saida.json nome=gwas.npz ..."""
import json, sys, pathlib
import numpy as np, pandas as pd
sys.path.insert(0, str(pathlib.Path(__file__).parent))
import p1


def main(bl, w, saida, *gw):
    A = pd.concat([pd.read_csv(f'{bl}/baselineLD.{c}.l2.ldscore.gz', sep='\t', dtype={'SNP': str}).astype({'CHR': int}) for c in range(1, 23)])
    W = pd.concat([pd.read_csv(f'{w}/{c}.l2.ldscore.gz', sep='\t', usecols=['SNP', 'L2']) for c in range(1, 23)]).drop_duplicates('SNP').rename(columns={'L2': 'W'})
    A = A.merge(W, on='SNP').sort_values(['CHR', 'BP']); res = {}; X0 = A.drop(columns=['CHR', 'SNP', 'BP', 'W']); ch = A.CHR.to_numpy(np.int64) * 10 ** 9 + A.BP.to_numpy(np.int64)
    for g in gw:
        nome, f = g.split('='); d = np.load(f); s = pd.Series(d['z'] ** 2, d['chr'].astype(np.int64) * 10 ** 9 + d['bp'].astype(np.int64)); s = s[~s.index.duplicated(keep=False)]
        x2 = s.reindex(ch).to_numpy(); k = np.isfinite(x2) & (x2 < 30)
        for a, b, c in p1.FORA:
            k &= ~((A.CHR.to_numpy() == a) & (A.BP.to_numpy() >= b) & (A.BP.to_numpy() <= c))
        y, l, lw = x2[k], A.baseL2.to_numpy()[k], np.maximum(A.W.to_numpy()[k], 1); bid = np.arange(k.sum()) * 200 // k.sum(); r = {}
        for mod, X in (('uma componente', X0[['baseL2']].to_numpy(float)[k]), ('baselineLD', X0.to_numpy(float)[k])):
            esc = X.std(0); X = np.c_[X[:, esc > 0] / esc[esc > 0], np.ones(len(X))]; h = (y.mean() - 1) / l.mean(); ww = 1 / (lw * (1 + max(h, 0) * np.maximum(l, 1)) ** 2)
            XX = np.stack([(X[bid == b] * ww[bid == b, None]).T @ X[bid == b] for b in range(200)]); XY = np.stack([(X[bid == b] * ww[bid == b, None]).T @ y[bid == b] for b in range(200)])
            f_ = lambda a, b: np.linalg.lstsq(a, b, rcond=1e-12)[0][-1]
            t = f_(XX.sum(0), XY.sum(0)); de = np.array([f_(XX.sum(0) - a, XY.sum(0) - b) for a, b in zip(XX, XY)]); r[mod] = dict(intercepto=float(t), ep=float(np.sqrt(199 / 200 * ((de - de.mean()) ** 2).sum())))
        res[nome] = r | dict(n=int(k.sum()), chi2=float(y.mean())); print(nome, res[nome], flush=True)
    json.dump(res, open(saida, 'w'), indent=1, ensure_ascii=False)


if __name__ == '__main__':
    main(*sys.argv[1:])
