"""P2 (qualidade), P3 (de que lado está o desvio) e P4 (tipado x imputado) do PLANO.

Uso: python -I secundarios.py tabela.npz <pasta de c*.npz só para as faixas fora | -> resultados/secundarios.json [gwas.npz]
"""
import json, sys
import numpy as np
from scipy.stats import norm

N1, N0 = 4110, 13569; N = N1 + N0; P = N1 / N
FORA = [(20, 3680251, 5680251), (1, 179961245, 181961245), (22, 29950360, 31950360), (6, 25_000_000, 35_000_000)]


def jack(num, den):
    """Razão de somas por bloco: valor e ep por jackknife."""
    T, D = num.sum(0), den.sum(0); d = (T - num) / (D - den); B = len(num)
    return T / D, np.sqrt((B - 1) / B * ((d - d.mean(0)) ** 2).sum(0))


def inclinacao(y, x, est, w, bl, B=200):
    """Inclinação ponderada de y em x com um intercepto por estrato, ep por jackknife de blocos contíguos."""
    W = np.bincount(est, w); xm, ym = np.bincount(est, w * x) / W, np.bincount(est, w * y) / W
    xc, yc = x - xm[est], y - ym[est]
    b, ep = jack(np.bincount(bl, w * xc * yc, B), np.bincount(bl, w * xc * xc, B))
    return dict(b=float(b), ep=float(ep), z=float(b / ep))


def estratos(*vs):
    e = np.zeros(len(vs[0]), int)
    for v, k in vs_k(vs):
        q = np.quantile(v, np.linspace(0, 1, k + 1)[1:-1]); e = e * k + np.digitize(v, q)
    return e


def vs_k(vs):
    return [(v, 10) for v in vs]


def main(tab, saida):
    d = np.load(tab); d = {k: d[k] for k in d.files}; m = np.ones(len(d['bp']), bool)
    for c, a, b in FORA:
        m &= ~((d['chr'] == c) & (d['bp'] >= a) & (d['bp'] <= b))
    m &= (np.minimum(d['f'], 1 - d['f']) >= .01); d = {k: v[m] for k, v in d.items()}
    n = len(d['bp']); bl = np.minimum(np.arange(n) * 200 // n, 199); z = d['beta'] / d['ep']; x2 = z ** 2; res = dict(n_snps=n, chi2_medio=float(x2.mean()))
    pops = ['CEU', 'FIN', 'GBR', 'IBS', 'TSI']
    # orienta a frequência depositada (é a do alelo menor) pela população de referência
    e = d['fu']; f = np.where(np.abs(d['f'] - e) <= np.abs(1 - d['f'] - e), d['f'], 1 - d['f'])
    pq = 2 * f * (1 - f); info = 1 / (pq * d['ep'] ** 2) / (N * P * (1 - P)); maf = np.minimum(f, 1 - f); w = 1 / np.maximum(d['l'], 1)
    # ---- P2
    est = estratos(d['l'], maf); q = np.quantile(info, np.linspace(0, 1, 11)); cl = np.clip(np.digitize(info, q[1:-1]), 0, 9)
    p2 = dict(decis=[dict(info=float(info[cl == i].mean()), chi2=float(x2[cl == i].mean()), l=float(d['l'][cl == i].mean()), maf=float(maf[cl == i].mean())) for i in range(10)])
    ok = x2 < 30
    p2['inclinacao'] = inclinacao(x2[ok], info[ok], est[ok], w[ok], bl[ok]); p2['previsto_genetica'] = float((x2[ok].mean() - 1) / info[ok].mean())
    ref = np.stack([d[p] for p in pops]).mean(0); fst = np.stack([(d[p] - ref) ** 2 for p in pops]).mean(0) / (ref * (1 - ref) + 1e-9)
    for nome, mm in (('so_omni', d['omni']), ('so_imputado', ~d['omni']), ('fst_baixo', fst < np.median(fst)), ('info>0,95', info > .95)):
        k = ok & mm; p2['inclinacao_' + nome] = inclinacao(x2[k], info[k], est[k], w[k], bl[k])
    p2['chi2_contra_fst'] = inclinacao(x2[ok], np.log10(fst[ok] + 1e-5), est[ok], w[ok], bl[ok]); res['P2'] = p2
    # ---- P3: delta = f1 - f0 = beta * f(1-f); r = f - população (o que a referência não explica)
    s = np.sqrt(f * (1 - f)); claro = np.abs(e - .5) > .1
    A = np.c_[e, np.stack([d[p] for p in pops], 1), np.ones(n)]; r = np.empty(n)
    for c in range(1, 23):                                                             # ajuste fora do cromossomo
        i = d['chr'] == c; t = claro & ~i; W = 1 / s[t]
        r[i] = f[i] - A[i] @ np.linalg.lstsq(A[t] * W[:, None], f[t] * W, rcond=None)[0]
    dl, r = d['beta'] * s, r / s; v0 = 1 / (2 * N1) + 1 / (2 * N0)                    # delta/s, variância nula de delta/s
    k = claro & (np.abs(r) < 6 * r[claro].std()) & (x2 < 30); V = float((dl[k] ** 2 * w[k]).sum() / w[k].sum() - v0 / info[k].mean())
    est_, ep = jack(np.bincount(bl[k], (w * dl * r)[k], 200), np.bincount(bl[k], w[k], 200))
    res['P3'] = dict(n=int(k.sum()), cov=float(est_), ep=float(ep), z=float(est_ / ep), excesso_V=V, previsto_se_casos=P * V, previsto_se_controles=-(1 - P) * V,
                     dp_r=float(r[k].std()), corr_f_ref=float(np.corrcoef(f[k], e[k])[0, 1]))
    res['P3']['parte_dos_controles'] = float((P * V - est_) / V); res['P3']['parte_ep'] = float(ep / V)
    # ---- P4
    res['P4'] = {}
    for nome, mm in (('omni', d['omni']), ('imputado', ~d['omni'])):
        x, ep = jack(np.bincount(bl[ok & mm], x2[ok & mm], 200), np.bincount(bl[ok & mm], minlength=200)); res['P4'][nome] = dict(chi2=float(x), ep=float(ep), info=float(info[ok & mm].mean()), l=float(d['l'][ok & mm].mean()))
    res['P4']['omni_menos_imputado'] = inclinacao(x2[ok], d['omni'][ok].astype(float), est[ok], w[ok], bl[ok])
    json.dump(res, open(saida, 'w'), indent=1, ensure_ascii=False); print(json.dumps(res, indent=0, ensure_ascii=False))


if __name__ == '__main__':
    main(*sys.argv[1:])
