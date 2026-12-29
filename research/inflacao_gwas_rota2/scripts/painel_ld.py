"""Prepara, por bloco de LD, o que o teste das direções precisa e que NÃO depende de GWAS nenhum.

Para cada bloco LDetect do painel UK Biobank EUR (n = 362.446, HapMap3+, Zenodo 14614207):
  u, lam : autovetores e autovalores de R_UKB, só com os SNPs do bloco que passam no filtro
  C(u)   : variância de u'x em 489 europeus do 1000 Genomas (centrados por população), amostra independente de R_UKB;
           é o valor esperado de (u'z)^2 sob a hipótese nula, SEM o viés de escolher u e medir u na mesma matriz
  S(u,b) : soma, sobre os SNPs k da classe b (todos os ~10 milhões do 1000G, tipados ou não), de cov(u'x, x_k)^2, sem viés de amostra

Uso: python -I painel_ld.py <pasta EUR do magenpy> <pasta 1000G_EUR_Phase3_plink> <painel.txt> <snps.npz> <saida> <cromossomos...>
snps.npz: chr, bp, a1, a2 dos SNPs permitidos (o que existe no GWAS). Cada cromossomo grava <saida>/c<chr>.npz
"""
import json, sys
import numpy as np, pandas as pd
from numcodecs import Blosc

FAIXAS_LD = np.array([0, 5, 10, 20, 40, 80, 1e9])     # LD score do SNP causal, 1000G
FAIXAS_MAF = np.array([0, .05, .5001])
TAB = np.array([[2, -1, 1, 0][(b >> (2 * k)) & 3] for b in range(256) for k in range(4)], np.int8).reshape(256, 4)


def zarr1(p):
    m = json.load(open(p + '/.zarray')); n, c = m['shape'][0], m['chunks'][0]; out = []
    from numcodecs import get_codec
    filtros = [get_codec(f) for f in (m['filters'] or [])][::-1]
    for i in range(-(-n // c)):
        b = Blosc().decode(open(f'{p}/{i}', 'rb').read())
        for f in filtros:
            b = f.decode(b)
        out.append(b if isinstance(b, np.ndarray) else np.frombuffer(b, m['dtype']))
    return np.concatenate(out)[:n]


def genotipos(pasta, c, amostras):
    bim = pd.read_csv(f'{pasta}/1000G.EUR.QC.{c}.bim', sep=r'\s+', header=None, names=['chr', 'snp', 'cm', 'bp', 'a1', 'a2'])
    fam = pd.read_csv(f'{pasta}/1000G.EUR.QC.{c}.fam', sep=r'\s+', header=None)[1]
    n = len(fam); bed = np.memmap(f'{pasta}/1000G.EUR.QC.{c}.bed', np.uint8, 'r', offset=3, shape=(len(bim), (n + 3) // 4))
    pop = pd.read_csv(amostras, sep=r'\s+').set_index('sample')['pop'].reindex(fam).to_numpy(str)
    return bim, bed, pop, n


def padroniza(g, pop):
    """n_pessoas x SNPs, centrado por população, variância 1 com n - n_pop graus de liberdade."""
    x = g.astype(np.float32); x[g < 0] = np.nan; fal = np.isnan(x)
    for p in np.unique(pop):
        i = pop == p; x[i] -= np.nanmean(x[i], 0)
    x[fal] = 0
    gl = len(pop) - len(np.unique(pop)); dp = np.sqrt((x ** 2).sum(0) / gl)
    return np.where(dp > 0, x / np.where(dp > 0, dp, 1), 0), gl


def cov2(Y, X, gl, var):
    """cov(Y_u, X_k)^2 sem viés de amostra; var = variância de Y_u; var de X_k = 1."""
    r2 = (Y.T @ X / gl) ** 2
    return (gl * r2 - var[:, None]) / (gl + 1)


def main(mag, plink, amostras, snps, saida, *cs):
    G0 = np.load(snps)
    for c in map(int, cs):
        r = f'{mag}/chr_{c}'; meta = {k: zarr1(f'{r}/metadata/{k}') for k in ('bp', 'maf')}
        import numcodecs
        for k in ('a1', 'a2', 'snps'):
            m = json.load(open(f'{r}/metadata/{k}/.zarray')); fs = [numcodecs.get_codec(f) for f in m['filters'] or []]; v = []
            for i in range(-(-m['shape'][0] // m['chunks'][0])):
                b = Blosc().decode(open(f'{r}/metadata/{k}/{i}', 'rb').read())
                for f in fs[::-1]:
                    b = f.decode(b)
                v.append(b if isinstance(b, np.ndarray) else np.frombuffer(b, m['dtype']))
            meta[k] = np.concatenate(v)[:m['shape'][0]].astype(str)
        dat, ptr = zarr1(f'{r}/matrix/data'), zarr1(f'{r}/matrix/indptr')
        at = json.load(open(f'{r}/.zattrs')); lim = at['Estimator properties']['LD blocks']
        bim, bed, pop, n = genotipos(plink, c, amostras)
        bp = meta['bp'].astype(int)
        i1 = pd.Series(np.arange(len(bim)), bim.bp).groupby(level=0).first() if bim.bp.duplicated().any() else pd.Series(np.arange(len(bim)), bim.bp)
        k1 = i1.reindex(bp).to_numpy()
        no = np.isfinite(k1); k1i = np.where(no, k1, 0).astype(int)
        b1, b2 = bim.a1.to_numpy(str)[k1i], bim.a2.to_numpy(str)[k1i]
        s1 = np.where((b1 == meta['a1']) & (b2 == meta['a2']), 1, np.where((b1 == meta['a2']) & (b2 == meta['a1']), -1, 0)) * no
        q = G0['chr'] == c; ig = pd.Series(np.flatnonzero(q), G0['bp'][q])
        kg = ig[~ig.index.duplicated()].reindex(bp).to_numpy(); ng = np.isfinite(kg); kgi = np.where(ng, kg, 0).astype(int)
        ga, gb = G0['a1'][kgi], G0['a2'][kgi]
        sg = np.where((ga == meta['a1']) & (gb == meta['a2']), 1, np.where((ga == meta['a2']) & (gb == meta['a1']), -1, 0)) * ng
        ok = (s1 != 0) & (sg != 0) & (G0['maf'][kgi] >= .01)
        out = dict(bloco=[], lam=[], C=[], S=[], idx=[], sinal=[], U=[], lj=[], tam=[], q2=[])
        for ib, (ini, fim) in enumerate(lim):
            j = np.flatnonzero((bp >= ini) & (bp < fim)); u = j[ok[j]]
            if len(u) < 20:
                continue
            a = j[0]; m = len(j); R = np.zeros((m, m), np.float32)
            for t in range(m):                                          # triângulo superior, linha a linha, sem a diagonal
                v = dat[ptr[a + t]:ptr[a + t + 1]]; v = v[:m - t - 1]; R[t, t + 1:t + 1 + len(v)] = v / 127
            R = (R + R.T)[np.ix_(u - a, u - a)]; np.fill_diagonal(R, 1)
            lam, U = np.linalg.eigh(R.astype(np.float64)); U = U.astype(np.float32)
            Xt, gl = padroniza((TAB[bed[k1i[u]]].reshape(len(u), -1)[:, :n]).T, pop); Xt = Xt * s1[u]
            todos = np.flatnonzero((bim.bp.to_numpy() >= ini) & (bim.bp.to_numpy() < fim))
            gt = TAB[bed[todos]].reshape(len(todos), -1)[:, :n].T
            Xa, _ = padroniza(gt, pop); f = np.where(gt < 0, 0, gt).mean(0) / 2; maf = np.minimum(f, 1 - f)
            Y = Xt @ U; C = (Y ** 2).sum(0) / gl
            la = np.zeros(len(todos))
            for x in range(0, len(todos), 4000):
                la[x:x + 4000] = cov2(Xa[:, x:x + 4000], Xa, gl, np.ones(len(todos[x:x + 4000]))).sum(1)
            cl = (np.digitize(la, FAIXAS_LD[1:-1])) + (len(FAIXAS_LD) - 1) * np.digitize(maf, FAIXAS_MAF[1:-1])
            c2 = cov2(Y, Xa, gl, C); nb = (len(FAIXAS_LD) - 1) * (len(FAIXAS_MAF) - 1)
            S = np.stack([c2[:, cl == b].sum(1) for b in range(nb)], 1)
            # classe extra: variância por SNP exatamente proporcional a 1/l (a arquitetura que a emenda 2 do relatório anterior não excluiu)
            S = np.c_[S, c2 @ (1 / np.maximum(la, 1))]
            tam = np.r_[[(cl == b).sum() for b in range(nb)], (1 / np.maximum(la, 1)).sum()]
            out['bloco'].append(np.full(len(u), c * 1000 + ib)); out['lam'].append(lam); out['C'].append(C); out['S'].append(S); out['tam'].append(tam)
            out['idx'].append(kgi[u]); out['sinal'].append(sg[u]); out['U'].append(U.ravel().astype(np.float16)); out['lj'].append((R ** 2).sum(1))
        np.savez(f'{saida}/c{c}.npz', **{k: np.concatenate(v) if k != 'tam' else np.array(v) for k, v in out.items() if v})
        print(c, len(lim), len(np.concatenate(out['lam'])), flush=True)


if __name__ == '__main__':
    main(*sys.argv[1:])
