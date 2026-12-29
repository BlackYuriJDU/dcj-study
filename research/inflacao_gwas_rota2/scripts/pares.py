"""Segunda rota, sem autovetores: contrastes entre pares de SNPs. e = z_i - r z_k, com r do UK Biobank e a variância nula de e medida
no 1000G (1 - 2 r r_1000G + r^2). Genética some quando r^2 cresce (o contraste quase não carrega SNP causal); inflação do ruído não some.
Uso: python -I pares.py <magenpy> <plink> <painel.txt> <snps.npz> saida.npz <todos|omni|maf40> <tabela.npz> nome=gwas.npz ... """
import sys, pathlib
import numpy as np
sys.path.insert(0, str(pathlib.Path(__file__).parent))
import painel_ld as P, p1
from tabela_snps import texto
import json, pandas as pd
R2 = [0, .02, .2, .4, .6, .8, .95]                                        # classe 0: SNP sozinho (r = 0)


def main(mag, plink, amostras, snps, saida, modo, tab, *gw):
    G = np.load(snps); G = {k: G[k] for k in ('chr', 'bp', 'a1', 'a2', 'maf')}; Z = np.stack([p1.alinha(G, g.split('=')[1]) for g in gw], 1)
    t = np.load(tab); om = t['chr'][t['omni']].astype(np.int64) * 10 ** 9 + t['bp'][t['omni']]; num, den, bid, cont = [], [], [], []
    for c in range(1, 23):
        rng = np.random.default_rng([5, c]); r = f'{mag}/chr_{c}'; bp = P.zarr1(r + '/metadata/bp').astype(int); a1, a2 = texto(r + '/metadata/a1'), texto(r + '/metadata/a2')
        dat, ptr = P.zarr1(r + '/matrix/data'), P.zarr1(r + '/matrix/indptr'); bim, bed, pop, n = P.genotipos(plink, c, amostras)
        def casa(b_, x1, x2):
            s = pd.Series(np.arange(len(b_)), b_); k = s[~s.index.duplicated(keep=False)].reindex(bp).to_numpy(); ok = np.isfinite(k); k = np.where(ok, k, 0).astype(int)
            return k, np.where((x1[k] == a1) & (x2[k] == a2), 1, np.where((x1[k] == a2) & (x2[k] == a1), -1, 0)) * ok
        q = np.flatnonzero(G['chr'] == c); kg, sg = casa(G['bp'][q], G['a1'][q], G['a2'][q]); kb, sb = casa(bim.bp.to_numpy(), bim.a1.to_numpy(str), bim.a2.to_numpy(str)); kg = q[kg]
        ok = (sg != 0) & (sb != 0) & (G['maf'][kg] >= .01) & np.isfinite(Z[kg]).all(1)
        for x, a, b in p1.FORA:
            ok &= ~((x == c) & (bp >= a) & (bp <= b))
        if modo == 'maf40':                                              # sem SNP de alelo menor ambíguo
            ok &= G['maf'][kg] < .4
        if modo == 'omni':
            ok &= np.isin(c * 10 ** 9 + bp, om)
        X, gl = P.padroniza(P.TAB[bed[kb]].reshape(len(bp), -1)[:, :n].T, pop); X = (X * sb).T; z = Z[kg] * sg[:, None]; ii, kk, rr, cl = [], [], [], []
        for i in np.flatnonzero(ok):
            v = dat[ptr[i]:ptr[i + 1]]; k = i + 1 + np.arange(len(v)); m = ok[k]; v, k = v[m] / 127, k[m]; f = np.digitize(v ** 2, R2) - 1; ii.append(i); kk.append(i); rr.append(0.); cl.append(0)
            for b in range(2, 6):
                w = np.flatnonzero(f == b)
                if len(w):
                    j = w[rng.integers(len(w))]; ii.append(i); kk.append(k[j]); rr.append(v[j]); cl.append(b)
        ii, kk, rr, cl = map(np.array, (ii, kk, rr, cl)); rt = (X[ii] * X[kk]).sum(1) / gl; nulo = np.where(cl == 0, 1, 1 - 2 * rr * rt + rr ** 2); e2 = (z[ii] - rr[:, None] * z[kk]) ** 2; u = 1 / (1 - rr ** 2)
        b = c * 100 + np.arange(len(ii)) * 10 // len(ii)
        for x in np.unique(b):
            m = b == x; num.append([np.bincount(cl[m], e2[m, y] * u[m], 6) for y in range(e2.shape[1])]); den.append(np.bincount(cl[m], nulo[m] * u[m], 6)); bid.append(x); cont.append(np.bincount(cl[m], minlength=6))
        print(c, flush=True, end=' ')
    num, den = np.array(num), np.array(den); np.savez_compressed(saida, num=num, den=den, bloco=bid, n=np.array(cont), nomes=[g.split('=')[0] for g in gw])
    import modelo as M
    for y, g in enumerate(gw):
        k = [0, 2, 3, 4, 5]; F, V = M.momentos(num[:, y][:, k], den[:, k]); print('\n' + modo, g.split('=')[0], 'r2 0|.2-.4|.4-.6|.6-.8|.8-.95', np.round(F, 3), np.round(np.sqrt(np.diag(V)), 3), np.array(cont).sum(0)[k])


if __name__ == '__main__':
    main(*sys.argv[1:])
