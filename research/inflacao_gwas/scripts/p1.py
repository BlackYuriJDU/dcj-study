"""P1: aplica as direções aos GWAS e guarda, por bloco e faixa, as somas que bastam para refazer tudo sem os GWAS.
Uso: python -I p1.py <pasta dos c*.npz> <snps.npz do painel> saida.npz nome=gwas.npz ...
gwas.npz: chr, bp, a1 (efeito), a2, z. SNP ausente no GWAS: o bloco inteiro sai se faltarem mais de 2%; senão z vem da esperança condicional + ruído."""
import sys, pathlib
import numpy as np, pandas as pd
sys.path.insert(0, str(pathlib.Path(__file__).parent))
import modelo as M
FORA = [(20, 3680251, 5680251), (1, 179961245, 181961245), (22, 29950360, 31950360), (6, 25_000_000, 35_000_000)]


def alinha(G, p):
    """z do GWAS no alelo a1 da lista G, NaN onde falta."""
    d = np.load(p); ch = lambda c, b: c.astype(np.int64) * 10 ** 9 + b.astype(np.int64)
    s = pd.Series(np.arange(len(d['bp'])), ch(d['chr'], d['bp'])); s = s[~s.index.duplicated(keep=False)]
    k = s.reindex(ch(G['chr'], G['bp'])).to_numpy(); no = np.isfinite(k); k = np.where(no, k, 0).astype(int)
    a, b = d['a1'][k], d['a2'][k]; sg = np.where((a == G['a1']) & (b == G['a2']), 1., np.where((a == G['a2']) & (b == G['a1']), -1., np.nan))
    return np.where(no, sg * d['z'][k], np.nan)


def cromossomo(arg):
    bl, c, G, Z = arg; rng = np.random.default_rng([29122026, c]); nb = 8; num, den, SS, bid, npos, falt = [], [], [], [], [], []
    d = np.load(f'{bl}/c{c}.npz'); d = {k: d[k] for k in ('U', 'bloco', 'idx', 'sinal', 'lam', 'C', 'S')}; pu = 0
    for ib in np.unique(d['bloco']):
        m = d['bloco'] == ib; g = m.sum(); U = d['U'][pu:pu + g * g].reshape(g, g).astype(np.float64); pu += g * g; i = d['idx'][m]; bp = G['bp'][i]
        z = Z[i] * d['sinal'][m][:, None]; lam = d['lam'][m]; b = M.faixa(lam); ok = b >= 0
        if any(c == x and bp.max() >= y and bp.min() <= w for x, y, w in FORA):
            continue
        f = np.isnan(z)
        for q in range(z.shape[1]):
            k = f[:, q]
            if not k.any():
                continue
            if k.mean() > .02:
                z[:, q] = np.nan; continue
            R = (U * np.maximum(lam, 0)) @ U.T; o = ~k               # autovalor negativo é só arredondamento do painel; sem o corte a inversa explode
            H = np.linalg.solve(R[np.ix_(o, o)] + .1 * np.eye(o.sum()), R[np.ix_(o, k)]); cv = R[np.ix_(k, k)] - H.T @ R[np.ix_(o, k)]
            ev, W = np.linalg.eigh(cv); z[k, q] = H.T @ z[o, q] + W @ (np.sqrt(np.maximum(ev, 0)) * rng.standard_normal(k.sum()))
        w = U[:, ok].T @ z; il = 1 / lam[ok]
        num.append(np.stack([np.bincount(b[ok], w[:, q] ** 2 * il, nb) for q in range(w.shape[1])])); den.append(np.bincount(b[ok], d['C'][m][ok] * il, nb))
        SS.append(np.stack([np.bincount(b[ok], d['S'][m][ok, x] * il, nb) for x in range(d['S'].shape[1])], 1)); bid.append(ib); npos.append(np.bincount(b[ok], minlength=nb)); falt.append(f.mean(0))
    return num, den, SS, bid, npos, falt


def main(bl, snps, saida, *gw):
    from concurrent.futures import ProcessPoolExecutor
    G = np.load(snps); G = {k: G[k] for k in ('chr', 'bp', 'a1', 'a2')}; nomes = [g.split('=')[0] for g in gw]
    Z = np.stack([alinha(G, g.split('=')[1]) for g in gw], 1); G = {'bp': G['bp']}
    with ProcessPoolExecutor(4) as ex:
        r = list(ex.map(cromossomo, [(bl, c, G, Z) for c in range(1, 23)]))
    num, den, SS, bid, npos, falt = ([x for y in r for x in y[j]] for j in range(6))
    np.savez_compressed(saida, num=np.array(num), den=np.array(den), S=np.array(SS), bloco=bid, n=np.array(npos), nomes=nomes, falta=np.array(falt))
    N, D = np.array(num), np.array(den); print('blocos', len(num), 'direções', np.sum(npos, 0)); print('faltam', np.mean(falt, 0))
    for q, nm in enumerate(nomes):
        k = np.isfinite(N[:, q, 0]); F, V = M.momentos(N[k, q], D[k]); print(f'{nm:10s} blocos {k.sum()} F', np.round(F, 3), 'ep', np.round(np.sqrt(np.diag(V)), 3))


if __name__ == '__main__':
    main(*sys.argv[1:])
