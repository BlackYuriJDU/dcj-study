"""Simula o teste com a verdade conhecida: N = 17.679, LD e composição da amostra (1000G reponderado), todas as variantes causais.

z = sqrt(N h2) R_sc b + sqrt(1+c) R^(1/2) e, projetado nos mesmos autovetores. Como z é linear nos dois termos, basta
guardar por faixa as somas de sinal², ruído² e do produto cruzado; qualquer par (h2, c) sai delas.

Uso: python -I simula.py <pasta de trabalho> replicas <saida somas.npz>
     python -I simula.py <pasta de trabalho> replicas <saida.npz> comum; depois --avalia-comum dados/base.npz <saida.npz> resultados/simulacao_comum.json
     python -I simula.py --avalia dados/base.npz somas.npz resultados/simulacao.json [replicas]
"""
import os
for _k in ('OPENBLAS_NUM_THREADS', 'OMP_NUM_THREADS'):
    os.environ.setdefault(_k, '1')
import json, pathlib, sys
from multiprocessing import Pool
import numpy as np
sys.path.insert(0, str(pathlib.Path(__file__).parent))
import ajuste as A, testa as Te

K = len(Te.FAIXAS); TAB = np.array([[2, -1, 1, 0][(b >> (2 * k)) & 3] for b in range(256) for k in range(4)], np.int8).reshape(256, 4)
# arquitetura -> expoente g da variância por variante, l^-g; 'maf5': só MAF < 5%; 'hm3': causais = SNPs do HapMap3; 'raras': um haplótipo só
ARQ = ['g0', 'g0.5', 'g1', 'g1.5', 'g2', 'maf5', 'hm3', 'raras']
# (arquitetura, h2 observada, c). h2 dá excesso médio de z² perto de 0,075, o observado; hm3 com 0,374 é o cenário T6 de teto_herdabilidade
CENARIOS = {'nulo': (None, 0, 0), 'LD qualquer (g=0)': ('g0', .258, 0), 'g=0,5': ('g0.5', .377, 0), 'LD baixo (g=1)': ('g1', .642, 0),
            'LD baixo, HapMap3 (T6)': ('hm3', .374, 0), 'LD baixo (g=1,5)': ('g1.5', 1.269, 0), 'LD baixo (g=2)': ('g2', 2.197, 0),
            'MAF 1–5%, LD baixo': ('maf5', 1.298, 0), 'raras': ('raras', 3.176, 0), 'deriva 0,062': (None, 0, .062),
            'deriva 0,062 + h² 0,04': ('g0', .04, .062), 'deriva 0,062 + h² 0,10': ('g0', .10, .062), 'meia deriva + LD baixo': ('g1', .321, .031)}


def _cromossomo(a):
    D, c, R, base = a; pop = np.load(f'{D}/pop.npy').astype(str); rng = np.random.default_rng([20261229, 7, c])
    gr = {'NW': np.isin(pop, ['GBR', 'CEU']), 'FIN': pop == 'FIN', 'TSI': pop == 'TSI', 'IBS': pop == 'IBS'}
    om = np.zeros(503)
    for g, p in zip(gr, Te.MISTURA):
        om[gr[g]] = p / gr[g].sum()

    def cen(G):
        G = G.astype(np.float32)
        for g in gr.values():
            G[:, g] -= G[:, g].mean(1, keepdims=True)
        return G * np.sqrt(om).astype(np.float32) / np.sqrt((G ** 2 * om).sum(1, keepdims=True)).clip(1e-6)
    bim = np.loadtxt(f'{D}/kg/euro_only_qc/chr{c}.bim', usecols=3, dtype=np.int64)
    bed = np.memmap(f'{D}/kg/euro_only_qc/chr{c}.bed', np.uint8, 'r', offset=3).reshape(-1, 126)
    Bl = dict(enumerate(np.load(f'{D}/bl/{c}.npy', allow_pickle=True))); out = []
    for b in np.load(f'{D}/base/{base}_{c}.npy', allow_pickle=True):
        x = Bl[b['b']]; ok = np.isin(x['snp'], b['snp']); G = cen(x['G'][ok]); Y = b['V'].T @ G / np.sqrt(b['w'])[:, None].astype(np.float32)
        j = np.flatnonzero((bim >= b['bp0']) & (bim <= b['bp1'])); g0 = TAB[bed[j]].reshape(len(j), -1)[:, :503]
        f = g0.mean(1) / 2; f = np.minimum(f, 1 - f); X = cen(g0); l = np.zeros(len(j))
        for q in range(0, len(j), 2000):
            r2 = (X[q:q + 2000] @ X.T) ** 2; l[q:q + 2000] = (r2 - (1 - r2) / 400).sum(1)
        l = np.maximum(l, 1); r2 = (G @ G.T) ** 2; lh = np.maximum((r2 - (1 - r2) / 400).sum(1), 1); S = []; v = []
        for a_ in ARQ:
            if a_ == 'raras':
                w = np.full(503, len(j) / 503); S.append(rng.standard_normal((503, R), np.float32) * np.sqrt(len(j) / 503)); v.append(len(j)); continue
            if a_ == 'hm3':
                w, U = 1 / lh, G
            else:
                w, U = (l ** -1. * (f < .05) if a_ == 'maf5' else l ** -float(a_[1:])), X
            S.append(U.T @ (rng.standard_normal((len(w), R), np.float32) * np.sqrt(w)[:, None].astype(np.float32))); v.append(w.sum())
        s = np.stack([Y @ q for q in S]); e = Y @ rng.standard_normal((503, R), np.float32); k = np.digitize(b['w'], Te.FAIXAS) - 1
        so = lambda q: np.stack([np.bincount(k, weights=q[:, r], minlength=K) for r in range(R)], 1)
        out.append((c, b['b'], v, np.stack([so(q ** 2) for q in s]), so(e ** 2), np.stack([so(q * e) for q in s])))
    return out


def simula(D, R, saida, base='todos'):
    with Pool(4) as p:
        o = [x for c in p.map(_cromossomo, [(D, c, R, base) for c in range(1, 23)], chunksize=1) for x in c]
    v = np.array([x[2] for x in o]).sum(0)[:, None, None]
    np.savez_compressed(saida, id=np.array([x[:2] for x in o]), s2=np.stack([x[3] / v for x in o]).astype(np.float32),
                        e2=np.stack([x[4] for x in o]).astype(np.float32), se=np.stack([x[5] / np.sqrt(v) for x in o]).astype(np.float32))


def u_de(Z, nome, r, N=17679):
    a, h, c = CENARIOS[nome]; u = (1 + c) * Z['e2'][:, :, r]
    if a:
        i = ARQ.index(a); u = u + N * h * Z['s2'][:, i, :, r] + 2 * np.sqrt(N * h * (1 + c)) * Z['se'][:, i, :, r]
    return u


def _uma(a):
    nome, r, kw = a; S = {'todos_u': u_de(Z_, nome, r), 'todos_max': np.zeros(len(Z_['id']))}
    s, mcl, _ = Te.dados(B_, S, **kw); t = Te.testa(s, 17679, mcl, jack=False); return [t[k] for k in ('h2min', 'c', 'c_so_c', 'ganho_genetica', 'chi2_livre', 'theta')]


def avalia(base, somas, saida, R):
    global B_, Z_
    B_, Z_ = dict(np.load(base)), dict(np.load(somas)); assert (Z_['id'] == B_['todos_id'][:, :2]).all(); res = {}
    kws = {'': {}, ' | composição errada (85% NW)': dict(mistura=Te.nw(.85)), ' | composição errada (55% NW)': dict(mistura=Te.nw(.55)), ' | só λ ≥ 0,1': dict(lmin=.1)}
    with Pool(4) as p:
        for suf, kw in kws.items():
            for nome in CENARIOS if not suf else ('LD baixo (g=1)', 'LD baixo, HapMap3 (T6)', 'deriva 0,062'):
                v = np.array(p.map(_uma, [(nome, r, kw) for r in range(R)])); a, h, c = CENARIOS[nome]
                res[nome + suf] = dict(h2=h, c=c, replicas=R, rejeita=int((v[:, 0] > 1).sum()), acima_do_observado=int((v[:, 0] >= 4.365).sum()), impossivel=int((v[:, 0] > 2.68).sum()), h2min=np.round(np.minimum(v[:, 0], 99), 3).tolist(),
                                       c_so_c=np.round(v[:, 2], 4).tolist(), ganho=np.round(v[:, 3], 2).tolist(), chi2_livre=np.round(v[:, 4], 2).tolist())
                print(f"{nome + suf:45s} h2 {h:.3f} c {c:.3f} | rejeita {res[nome + suf]['rejeita']}/{R} impossível {res[nome + suf]['impossivel']} | h2min mediana {np.median(v[:, 0]):.2f} máx {v[:, 0].max():.2f} | ganho≥6 {(v[:, 3] >= 6).mean():.2f} | chi2 p95 {np.quantile(v[:, 4], .95):.1f}", flush=True)
                json.dump(res, open(saida, 'w'), indent=0, ensure_ascii=False)


def avalia_comum(base, somas, saida):
    """poder da sensibilidade 'só base comum' (MAF ≥ 20%), que o plano exigiu sem medir"""
    B, Z = dict(np.load(base)), dict(np.load(somas)); assert (Z['id'] == B['comum_id'][:, :2]).all(); R = Z['e2'].shape[2]; res = {}
    for nome in ('LD baixo (g=1)', 'deriva 0,062'):
        v = []
        for r in range(R):
            s, mcl, _ = Te.dados(B, {'comum_u': u_de(Z, nome, r), 'comum_max': np.zeros(len(Z['id']))}, bases=('comum',)); v.append(A.h2_minimo(s, 17679, mcl))
        res[nome] = dict(replicas=R, rejeita=int(np.sum(np.array(v) > 1)), h2min=np.round(v, 3).tolist()); print(nome, res[nome]['rejeita'], R, np.median(v), max(v))
    json.dump(res, open(saida, 'w'), indent=0, ensure_ascii=False)


def medias(base, somas, pasta):
    """perfil médio (u² ÷ desajuste) da genética em LD baixo e cinco réplicas de três cenários, para a figura e para os testes"""
    B, Z = dict(np.load(base)), dict(np.load(somas)); R = Z['e2'].shape[2]; M = []
    for r in range(R):
        s, _, _ = Te.dados(B, {'todos_u': u_de(Z, 'LD baixo (g=1)', r), 'todos_max': np.zeros(len(Z['id']))}); tot = A.pesos(s)[0]; M.append(tot[0] / tot[1])
    np.savez_compressed(f'{pasta}/simulacao_medias.npz', ld_baixo=np.mean(M, 0))
    np.savez_compressed(f'{pasta}/simulacao_amostra.npz', **{k: np.stack([u_de(Z, n, r) for r in range(5)]).astype(np.float16) for k, n in (('g1', 'LD baixo (g=1)'), ('t6', 'LD baixo, HapMap3 (T6)'), ('deriva', 'deriva 0,062'))})


if __name__ == '__main__':
    if sys.argv[1] == '--avalia-comum':
        avalia_comum(*sys.argv[2:5])
    elif sys.argv[1] == '--avalia':
        medias(sys.argv[2], sys.argv[3], pathlib.Path(sys.argv[2]).parent)
        avalia(sys.argv[2], sys.argv[3], sys.argv[4], int(sys.argv[5]) if len(sys.argv) > 5 else np.load(sys.argv[3])['e2'].shape[2])
    else:
        simula(sys.argv[1], int(sys.argv[2]), *sys.argv[3:5])
