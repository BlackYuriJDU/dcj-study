"""Tentativas de derrubar o P3 (de que lado está o desvio): outras referências, subconjuntos, cromossomos e controle negativo
(o beta de OUTRO GWAS contra o mesmo desvio de frequência da sCJD tem de dar zero).
Uso: python -I ataca_p3.py tabela.npz resultados/ataques_p3.json [nome=gwas.npz ...]"""
import json, sys, pathlib
import numpy as np, pandas as pd
sys.path.insert(0, str(pathlib.Path(__file__).parent))
import secundarios as S

d = np.load(sys.argv[1]); d = {k: d[k] for k in d.files}; m = np.minimum(d['f'], 1 - d['f']) >= .01
for c, a, b in S.FORA:
    m &= ~((d['chr'] == c) & (d['bp'] >= a) & (d['bp'] <= b))
d = {k: v[m] for k, v in d.items()}; n = len(d['bp']); bl = np.minimum(np.arange(n) * 200 // n, 199); x2 = (d['beta'] / d['ep']) ** 2; e = d['fu']
f = np.where(np.abs(d['f'] - e) <= np.abs(1 - d['f'] - e), d['f'], 1 - d['f']); s = np.sqrt(f * (1 - f)); info = 1 / (2 * f * (1 - f) * d['ep'] ** 2) / (S.N * S.P * (1 - S.P)); w = 1 / np.maximum(d['l'], 1)
CC = {'als': (20806, 59804)}; v0 = 1 / (2 * S.N1) + 1 / (2 * S.N0); claro = np.abs(e - .5) > .1; maf = np.minimum(f, 1 - f)


def desvio(cols):
    A = np.stack([d[c] for c in cols] + [np.ones(n)], 1); r = np.empty(n)
    for c in range(1, 23):
        i = d['chr'] == c; t = claro & ~i; W = 1 / s[t]; r[i] = f[i] - A[i] @ np.linalg.lstsq(A[t] * W[:, None], f[t] * W, rcond=None)[0]
    return r / s


def conta(r, k, dl=None, lim=30, peso=None):
    q = w if peso is None else peso; k = k & claro & (np.abs(r) < 6 * r[claro].std()) & (x2 < lim); y = d['beta'] * s if dl is None else dl; k = k & np.isfinite(y)
    c, ep = S.jack(np.bincount(bl[k], (q * y * r)[k], 200), np.bincount(bl[k], q[k], 200)); o = dict(n=int(k.sum()), cov=float(c), ep=float(ep), z=float(c / ep))
    if dl is None:
        V = float((y[k] ** 2 * q[k]).sum() / q[k].sum() - v0 / info[k].mean()); o.update(excesso_V=V, parte_dos_controles=float((S.P * V - c) / V), parte_ep=float(ep / V))
    return o


T = np.ones(n, bool); P = ['CEU', 'FIN', 'GBR', 'IBS', 'TSI']; r = desvio(['fu'] + P); fst = np.stack([(d[p] - d['CEU']) ** 2 for p in P]).mean(0) / s ** 2; res = {}
at = np.isin(np.char.add(d['a1'].astype(str), d['a2'].astype(str)), ['AT', 'TA', 'CG', 'GC']) if 'a1' in d else None
for nome, a in {'principal': (r, T), 'referência só UK Biobank': (desvio(['fu']), T), 'referência só 1000 Genomas': (desvio(P), T), 'sem Finlândia': (desvio(['fu', 'CEU', 'GBR', 'IBS', 'TSI']), T), 'só OmniExpress': (r, d['omni']), 'só imputados': (r, ~d['omni']),
                'informação > 0,95': (r, info > .95), 'informação > 0,97': (r, info > .97), 'pouca diferença entre populações': (r, fst < np.median(fst)), 'MAF < 0,15': (r, maf < .15), 'MAF >= 0,15': (r, maf >= .15), 'LD < 10': (r, d['l'] < 10), 'LD >= 10': (r, d['l'] >= 10)}.items():
    res[nome] = conta(*a)
k = claro & (np.abs(r) < 6 * r[claro].std()) & (x2 < 30); y = d['beta'] * s; g = lambda v: np.bincount(bl[k], v[k], 200)
np.savez_compressed(pathlib.Path(sys.argv[2]).parent.parent / 'dados/p3_blocos.npz', wyr=g(w * y * r), wyy=g(w * y * y), w=g(w), n=g(np.ones(n)), info=g(info))      # bastam para refazer o P3 principal
res['chi2 < 10'] = conta(r, T, lim=10); res['sem peso de LD'] = conta(r, T, peso=np.ones(n))
cr = {c: conta(r, d['chr'] != c)['parte_dos_controles'] for c in range(1, 23)}; res['sem_um_cromossomo'] = [min(cr.values()), max(cr.values())]
res['cromossomos_negativos'] = int(sum(conta(r, d['chr'] == c)['cov'] < 0 for c in range(1, 23)))
ch = d['chr'].astype(np.int64) * 10 ** 9 + d['bp'].astype(np.int64); res['controle_negativo'] = {}
for g in sys.argv[3:]:
    nome, arq = g.split('='); G = np.load(arq); i = pd.Series(np.arange(len(G['bp'])), G['chr'].astype(np.int64) * 10 ** 9 + G['bp'].astype(np.int64)); i = i[~i.index.duplicated(keep=False)].reindex(ch).to_numpy(); ok = np.isfinite(i); i = np.where(ok, i, 0).astype(int)
    sg = np.where((G['a1'][i] == d['a1']) & (G['a2'][i] == d['a2']), 1., np.where((G['a1'][i] == d['a2']) & (G['a2'][i] == d['a1']), -1., np.nan)); z = np.where(ok, G['z'][i], np.nan) * sg
    z = np.where(np.abs(z) < 30 ** .5, z, np.nan); res['controle_negativo'][nome] = conta(r, T, dl=z * np.sqrt(v0))          # mesma escala da sCJD
    z0 = d['beta'] / d['ep']; k = np.isfinite(z) & (np.abs(z) < 5) & (np.abs(z0) < 5); c, ep = S.jack(np.bincount(bl[k], (w * z * z0)[k], 200), np.bincount(bl[k], w[k], 200)); o = res['controle_negativo'][nome]; o.update(corr_z=float(c), corr_ep=float(ep))
    if nome in CC:                                                                    # se o desvio viesse só de controles compartilhados: quantos seriam e que correlação de z dariam
        a1, a0 = CC[nome]; vg = 1 / (2 * a1) + 1 / (2 * a0); comp = -o['cov'] * 2 * S.N * a0 * np.sqrt(vg / v0); o.update(controles_compartilhados_implicados=float(comp), corr_prevista=float(comp * np.sqrt(S.N1 * a1 / (S.N0 * a0) / (S.N * (a1 + a0)))))
json.dump(res, open(sys.argv[2], 'w'), indent=1, ensure_ascii=False)
for k, v in res.items():
    print(k, {a: float(f'{b:.3g}') for a, b in v.items()} if isinstance(v, dict) and 'cov' in v else v)
