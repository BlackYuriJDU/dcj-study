"""Uma linha por SNP do HapMap3+ com tudo o que P2, P3 e P4 usam. Alelo de referência: a1 do painel UK Biobank.
Uso: python -I tabela_snps.py <pasta magenpy> <pasta plink> <painel.txt> <snps.npz> <manifesto OmniExpress .csv> saida.npz"""
import sys, pathlib, json
import numpy as np, pandas as pd, numcodecs
sys.path.insert(0, str(pathlib.Path(__file__).parent))
import painel_ld as P


def texto(p):
    m = json.load(open(p + '/.zarray')); fs = [numcodecs.get_codec(f) for f in m['filters'] or []]; v = []
    for i in range(-(-m['shape'][0] // m['chunks'][0])):
        b = numcodecs.Blosc().decode(open(f'{p}/{i}', 'rb').read())
        for f in fs[::-1]:
            b = f.decode(b)
        v.append(b if isinstance(b, np.ndarray) else np.frombuffer(b, m['dtype']))
    return np.concatenate(v)[:m['shape'][0]].astype(str)


def main(mag, plink, amostras, snps, omni, saida):
    G = np.load(snps); G = {k: G[k] for k in G.files}
    o = pd.read_csv(omni, skiprows=7, usecols=['Chr', 'MapInfo'], dtype=str, low_memory=False).dropna()
    o = set(zip(o.Chr, o.MapInfo)); T = []
    for c in range(1, 23):
        r = f'{mag}/chr_{c}/metadata'; u = pd.DataFrame(dict(bp=P.zarr1(r + '/bp').astype(int), fu=P.zarr1(r + '/maf').astype(float), l=P.zarr1(r + '/ldscore').astype(float),
                                                             a1=texto(r + '/a1'), a2=texto(r + '/a2')))
        q = G['chr'] == c; g = pd.DataFrame({k: G[k][q] for k in ('bp', 'f', 'beta', 'ep')} | {'e': G['a1'][q], 'o': G['a2'][q]})
        t = u.merge(g, on='bp').drop_duplicates('bp', keep=False)
        s = np.where((t.e == t.a1) & (t.o == t.a2), 1, np.where((t.e == t.a2) & (t.o == t.a1), -1, 0)); t = t[s != 0]; s = s[s != 0]
        t['f'] = np.where(s > 0, t.f, 1 - t.f); t['beta'] *= s
        bim, bed, pop, n = P.genotipos(plink, c, amostras); bim['k'] = np.arange(len(bim)); t = t.merge(bim.drop_duplicates('bp', keep=False)[['bp', 'k', 'a1', 'a2']], on='bp', suffixes=('', 'k'))
        s = np.where((t.a1k == t.a1) & (t.a2k == t.a2), 1, np.where((t.a1k == t.a2) & (t.a2k == t.a1), -1, 0)); t = t[s != 0].reset_index(drop=True); s = s[s != 0]
        gt = P.TAB[bed[t.k.to_numpy()]].reshape(len(t), -1)[:, :n]
        for p in np.unique(pop):
            x = gt[:, pop == p]; f = np.where(x < 0, 0, x).sum(1) / (2 * (x >= 0).sum(1)); t[p] = np.where(s > 0, f, 1 - f)
        t['chr'] = c; t['omni'] = [(str(c), str(b)) in o for b in t.bp]
        t['pal'] = (t.a1 + t.a2).isin(['AT', 'TA', 'CG', 'GC']); T.append(t.drop(columns=['e', 'o', 'k', 'a1k', 'a2k']))
    t = pd.concat(T)
    if np.corrcoef(t.fu, t.CEU)[0, 1] < np.corrcoef(np.minimum(t.fu, 1 - t.fu), np.minimum(t.CEU, 1 - t.CEU))[0, 1] - .05:      # o painel guarda a MAF: põe no alelo a1
        t['fu'] = np.where(t.CEU + t.GBR > 1, 1 - t.fu, t.fu)
    np.savez_compressed(saida, **{k: t[k].to_numpy(str) if t[k].dtype.kind not in 'fib' else t[k].to_numpy() for k in t.columns})
    print(len(t), 'omni', t.omni.mean(), 'pal', t.pal.mean(), 'corr', np.corrcoef(t.fu, t.CEU)[0, 1], np.corrcoef(t.f, t.fu)[0, 1])


if __name__ == '__main__':
    main(*sys.argv[1:])
