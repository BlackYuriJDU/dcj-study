"""P2 com arquitetura livre: chi2_j = a + soma_c tau_c * S_jc * info_j + g * (info_j - média), sem impor sinal a tau.
S_jc = sinal esperado no SNP j vindo dos SNPs causais da classe c (inclusive não tipados). Genética, qualquer que seja: g = 0.
Também responde: se a variância fosse exatamente 1/l, que inclinação em `info` apareceria só porque SNP mal imputado tem LD mais baixo?

Uso: python -I p2_livre.py <pasta s*.npz> <snps.npz> saida.json nome=gwas.npz ..."""
import json, sys, pathlib
import numpy as np
sys.path.insert(0, str(pathlib.Path(__file__).parent))
import p1, secundarios as T, modelo as M


def main(sim, snps, saida, *gw):
    G = np.load(snps); G = {k: G[k] for k in G.files}; s = [np.load(f'{sim}/s{c}.npz') for c in range(1, 23)]
    i = np.concatenate([x['idx'] for x in s]); S = np.concatenate([x['Sj'] for x in s]).astype(float); o = np.argsort(i); i, S = i[o], S[o]
    f = G['f'][i]; info = 1 / (2 * f * (1 - f) * G['ep'][i] ** 2) / (T.N * T.P * (1 - T.P)); ch, bp = G['chr'][i], G['bp'][i]; fora = np.zeros(len(i), bool)
    for c, a, b in T.FORA:
        fora |= (ch == c) & (bp >= a) & (bp <= b)
    n = len(i); bl = np.minimum(np.arange(n) * 200 // n, 199); l = np.maximum(S[:, :12].sum(1), 1); w = 1 / l; GG = {k: G[k][i] for k in ('chr', 'bp', 'a1', 'a2')}; res = {}
    est = T.estratos(l, np.minimum(f, 1 - f)); p = S[:, 12] * info; k = ~fora
    res['previsto_1/l_por_unidade_de_excesso'] = T.inclinacao(p[k] / p[k].mean(), info[k], est[k], w[k], bl[k])
    for g in gw:
        nome, arq = g.split('='); x2 = p1.alinha(GG, arq) ** 2; k = np.isfinite(x2) & (x2 < 30) & ~fora
        X = np.c_[S[k, :12] * info[k, None], info[k] - info[k].mean(), np.ones(k.sum())]; X /= (e := np.abs(X).max(0)); W, y, b = w[k], x2[k], bl[k]
        XX = np.stack([(X[b == q] * W[b == q, None]).T @ X[b == q] for q in range(200)]); XY = np.stack([(X[b == q] * W[b == q, None]).T @ y[b == q] for q in range(200)])
        t = np.linalg.solve(XX.sum(0), XY.sum(0)) / e; de = np.array([np.linalg.solve(XX.sum(0) - a, XY.sum(0) - c) for a, c in zip(XX, XY)]) / e; ep = np.sqrt(199 / 200 * ((de - de.mean(0)) ** 2).sum(0))
        res[nome] = dict(g=float(t[12]), ep=float(ep[12]), z=float(t[12] / ep[12]), intercepto=float(t[13]), ep_intercepto=float(ep[13]), n=int(k.sum()), estratos=T.inclinacao(y, info[k], est[k], W, b), chi2=float(y.mean()))
        print(nome, res[nome], flush=True)
    print(res['previsto_1/l_por_unidade_de_excesso']); json.dump(res, open(saida, 'w'), indent=1, ensure_ascii=False)


if __name__ == '__main__':
    main(*sys.argv[1:])
