"""Validação do P1: z simulados com genótipos reais (489 europeus, todos os SNPs do 1000G como candidatos a causal).

w = u'z sai de w = Y'(sqrt(N) X b)/gl + ruído, com Y = X_tipados u: média e covariância exatas de um GWAS com N pessoas tiradas dessa população.
Aqui a população É o painel, então o desenho usado no ajuste é o do próprio painel (sem a correção de amostra); ver `ajusta_simulacao.py`.

Uso: python -I simula_direcoes.py <pasta plink> <painel.txt> <snps.npz> <pasta magenpy> <pasta dos c*.npz> <saida> <réplicas> <cromossomos...>
"""
import json, sys, pathlib
import numpy as np
sys.path.insert(0, str(pathlib.Path(__file__).parent))
import painel_ld as P, modelo as M

N = M.N_SCJD
# nome: (função peso(l, maf), h2 total, a, t = artefato por SNP, em variância de z)
CEN = {
    'nada': (None, 0, 1, 0), 'uniforme 0,26': ('u', .26, 1, 0), '1/l 0,374': ('l1', .374, 1, 0), 'l^-1,5 0,6': ('l15', .6, 1, 0),
    'so l<10, no teto': ('l10', 2.68, 1, 0), 'so confundimento': (None, 0, 1.062, 0), 'confundimento + uniforme 0,04': ('u', .041, 1.062, 0),
    'artefato por SNP': (None, 0, 1, .062), 'metade 1/l, metade confundimento': ('l1', .187, 1.031, 0)}


def peso(q, l, maf):
    l = np.maximum(l, 1)
    return {'u': np.ones_like(l), 'l1': 1 / l, 'l15': l ** -1.5, 'l10': (l < 10) * 1.}[q]


def main(plink, amostras, snps, mag, bl, saida, R, *cs):
    R = int(R); G0 = np.load(snps); tot = json.load(open(f'{bl}/totais.json'))
    for c in map(int, cs):
        d = np.load(f'{bl}/c{c}.npz'); bim, bed, pop, n = P.genotipos(plink, c, amostras); bp = bim.bp.to_numpy()
        lim = json.load(open(f'{mag}/chr_{c}/.zattrs'))['Estimator properties']['LD blocks']; rng = np.random.default_rng([20261229, c])
        i1 = dict(zip(bp[::-1], range(len(bp) - 1, -1, -1)))                # primeira ocorrência, como em painel_ld
        nums, dens, ids, SJ, IX = [], [], [], [], []; pu = 0
        for ib in np.unique(d['bloco']):
            m = d['bloco'] == ib; g = m.sum(); U = d['U'][pu:pu + g * g].reshape(g, g).astype(np.float32); pu += g * g
            ini, fim = lim[ib - c * 1000]; lam = d['lam'][m]; b = M.faixa(lam); ok = b >= 0
            k = np.array([i1[x] for x in G0['bp'][d['idx'][m]]]); ga = G0['a1'][d['idx'][m]]
            Xt, gl = P.padroniza(P.TAB[bed[k]].reshape(g, -1)[:, :n].T, pop)
            Xt *= np.where(bim.a1.to_numpy(str)[k] == ga, 1, -1) * d['sinal'][m]          # alelo do painel UKB
            t = np.flatnonzero((bp >= ini) & (bp < fim)); gt = P.TAB[bed[t]].reshape(len(t), -1)[:, :n].T
            Xa, _ = P.padroniza(gt, pop); f = np.where(gt < 0, 0, gt).mean(0) / 2; maf = np.minimum(f, 1 - f)
            la = np.concatenate([P.cov2(Xa[:, x:x + 4000], Xa, gl, np.ones(len(t[x:x + 4000]))).sum(1) for x in range(0, len(t), 4000)])
            # sinal esperado por SNP (não por direção) em cada classe de SNP causal, para o P2 com arquitetura livre
            cl = np.digitize(la, P.FAIXAS_LD[1:-1]) + (len(P.FAIXAS_LD) - 1) * np.digitize(maf, P.FAIXAS_MAF[1:-1]); cj = P.cov2(Xt, Xa, gl, np.ones(g))
            SJ.append(np.c_[np.stack([cj[:, cl == x].sum(1) for x in range(12)], 1), cj @ (1 / np.maximum(la, 1))].astype(np.float32)); IX.append(d['idx'][m])
            Y = Xt @ U[:, ok]; il = 1 / np.sqrt(lam[ok]).astype(np.float32); den = np.bincount(b[ok], (Y ** 2).sum(0) / gl * il ** 2, 8); linha = []
            for nome, (q, h2, a, tt) in CEN.items():
                w = np.float32(np.sqrt(a / gl)) * (Y.T @ rng.standard_normal((n, R), np.float32))
                if q:
                    s = np.sqrt(N * h2 * peso(q, la, maf) / tot[q]).astype(np.float32)
                    w += Y.T @ (Xa @ (rng.standard_normal((len(t), R), np.float32) * s[:, None])) / gl
                if tt:
                    w += np.float32(np.sqrt(tt)) * (U[:, ok].T @ rng.standard_normal((g, R), np.float32))
                w = (w * il[:, None]) ** 2; linha.append(np.stack([w[b[ok] == x].sum(0) for x in range(8)]))
            nums.append(np.stack(linha)); dens.append(den); ids.append(ib)
        np.savez(f'{saida}/s{c}.npz', num=np.array(nums, np.float32), den=np.array(dens), bloco=ids, Sj=np.concatenate(SJ), idx=np.concatenate(IX)); print(c, len(ids), flush=True)


if __name__ == '__main__':
    main(*sys.argv[1:])
