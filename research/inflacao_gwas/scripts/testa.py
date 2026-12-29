"""Aplica as regras do PLANO às somas gravadas por projeta.py e escreve o veredito. Não precisa do GWAS.

Uso: python -I testa.py dados/base.npz dados/somas_scjd.npz 17679 resultados/teste.json
"""
import json, pathlib, sys
import numpy as np
sys.path.insert(0, str(pathlib.Path(__file__).parent))
import ajuste as A

FAIXAS = np.array([.02, .05, .1, .2, .35, .6, 1, 2, 4, 8, 16])
MISTURA = (.72, .03, .16, .09)                                       # NW, FIN, TSI, IBS, das frequências do arquivo
REG = {'MHC': (6, 25e6, 35e6), 'inv8': (8, 7e6, 13e6), 'PRNP': (20, 3680251, 5680251),
       'STX6': (1, 179961245, 181961245), 'GAL3ST1': (22, 29950360, 31950360)}
H_TETO, H_MAX = 1.0, 2.68


def nw(p):
    """composição com p de noroeste e o resto na proporção estimada"""
    r = np.array(MISTURA[1:]); return (p, *(r / r.sum() * (1 - p)))


def dados(B, S, bases=('todos',), mistura=MISTURA, fora=tuple(REG), lmin=.02, G=100, mxmax=None, metade=None, theta=None, cols=None):
    ids = [{tuple(x) for x in B[q + '_id'][:, :2]} for q in bases]; com = set.intersection(*ids); L = []; f = FAIXAS >= lmin
    for q in bases:
        i = np.array([tuple(x) in com for x in B[q + '_id'][:, :2]]); d = B[q + '_id'][i]
        m = B[q + '_m'][i].astype(float); m = m[:, :, :4] @ np.array(mistura) if cols is None else m[:, :, cols]
        L.append((B[q + '_n'][i][:, f].astype(float), S[q + '_u'][i][:, f].astype(float), m[:, f], B[q + '_T'][i][:, f].astype(float)))
        M = B[q + '_M'][i].astype(float); mx = S[q + '_max'][i]
    ok = np.ones(len(d), bool)
    for r in fora:
        c, a, b = REG[r]; ok &= ~((d[:, 0] == c) & (d[:, 3] >= a) & (d[:, 2] <= b))
    if mxmax:
        ok &= mx < mxmax
    if metade is not None:
        ok &= (np.arange(len(d)) * 20 // len(d)) % 2 == metade         # vigésimos alternados do genoma
    return A.resumo(*A.dados(L, ok), G=G), M[ok].sum(0), int(ok.sum())


def testa(S, N, mcl, theta=None, jack=True):
    th = np.arange(0, 1.61, .05) if theta is None else np.array([theta]); tot, C, W = A.pesos(S)
    liv, c0, h0 = (A.ajusta(tot, W, N, mcl, H, c=c, thetas=th) for H, c in ((H_TETO, None), (H_TETO, 0.), (0., None)))
    r = dict(c=liv[2], h2_livre=float(liv[3].sum()), theta=float(liv[1]), chi2_livre=liv[0], chi2_genetica=c0[0], chi2_so_c=h0[0], c_so_c=h0[2],
             ganho_genetica=h0[0] - liv[0], h2min=A.h2_minimo(S, N, mcl, thetas=th),
             c_min_teto_absoluto=A.ajusta(tot, W, N, mcl, H_MAX, thetas=th)[2], faixas=len(tot[0]))
    if jack:
        (_, _), (ec, eh) = A.jack_c(S, N, mcl, H_TETO, thetas=th); r |= dict(ep_c=float(ec))
        (_, _), (ec, eh) = A.jack_c(S, N, mcl, 0., thetas=th); r |= dict(ep_c_so_c=float(ec))
    r['veredito'] = veredito(r)
    return {k: (float(v) if isinstance(v, (float, np.floating)) else v) for k, v in r.items()}


def veredito(r):
    if r['h2min'] > H_TETO:
        return 'técnico' if r['ganho_genetica'] < 6 else 'ambos'
    if r['h2min'] <= .5 and r['c'] + 1.96 * r.get('ep_c', np.inf) < .031:
        return 'genético'
    return 'indeterminado'


SENS = {'noroeste 85%': dict(mistura=nw(.85)), 'noroeste 55%': dict(mistura=nw(.55)), 'só autovalor ≥ 0,1': dict(lmin=.1), 'theta = 1': dict(_theta=1.),
        'todos + comum': dict(bases=('todos', 'comum')), 'só base comum': dict(bases=('comum',)), 'SNPs em 4 arrays': dict(bases=('tipado',)),
        '50 grupos': dict(G=50), '200 grupos': dict(G=200), 'metade A': dict(metade=0), 'metade B': dict(metade=1)}


def perfil(S):
    """média de u² por faixa, erro-padrão e desajuste previsto"""
    tot, C, _ = A.pesos(S, 0.); return dict(u2=tot[0].tolist(), ep=np.sqrt(np.diag(C)).tolist(), m=tot[1].tolist(), n=S[0].sum(0).astype(int).tolist())


if __name__ == '__main__':
    B, S = (dict(np.load(p)) for p in sys.argv[1:3]); N = float(sys.argv[3])
    s, mcl, nb = dados(B, S); r = dict(N=N, blocos=nb, principal=testa(s, N, mcl), perfil=perfil(s), sensibilidade={})
    print('principal', r['principal'])
    for k, a in SENS.items():
        a = dict(a); th = a.pop('_theta', None); s, mcl, _ = dados(B, S, **a); r['sensibilidade'][k] = testa(s, N, mcl, theta=th, jack=False); q = r['sensibilidade'][k]
        print(f"{k:20s} h2min {q['h2min']:.2f} c {q['c']:.4f} ganho {q['ganho_genetica']:.1f} theta {q['theta']:.2f} {q['veredito']}", flush=True)
    json.dump(r, open(sys.argv[4], 'w'), indent=1, ensure_ascii=False)
