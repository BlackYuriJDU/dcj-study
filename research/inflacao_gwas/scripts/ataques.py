"""Ataques POSTERIORES ao resultado (emenda 2): erro sistemático no desajuste, Lewy como nulo empírico, ruído por SNP e controles reais.

Uso: python -I ataques.py dados resultados/ataques.json
"""
import json, pathlib, sys
import numpy as np
sys.path.insert(0, str(pathlib.Path(__file__).parent))
import ajuste as A, testa as T

LEWY = (.624, .032, .281, .062)                                       # composição de Lewy, das frequências do arquivo dela
CONTROLES = {'canhotismo (UKB)': ('1707_2', 360913, 'NW'), 'nascimento, norte (UKB)': ('129_irnt', 338701, 'NW'), 'nascimento, leste (UKB)': ('130_irnt', 338701, 'NW'),
             'Crohn': ('crohn', 40266, 'mistura'), 'ELA': ('als', 80610, 'mistura'), 'Lewy': ('lbd', 6618, 'lewy')}


def h2min_nulo_empirico(tot, W, N, mcl, folga=3.84):
    f = lambda H, c: A.ajusta(tot, W, N, mcl, H, c=c)[0]; ref = f(20., None); lo, hi = 0., 20.
    if f(20., 0.) - ref > folga:
        return float('inf')
    for _ in range(12):
        m = (lo + hi) / 2; lo, hi = (lo, m) if f(m, 0.) - ref <= folga else (m, hi)
    return hi


def main(D, saida):
    B, S = dict(np.load(f'{D}/base.npz')), dict(np.load(f'{D}/somas_scjd.npz')); L = dict(np.load(f'{D}/somas_lbd.npz')); r = {}
    s, mcl, _ = T.dados(B, S); N = 17679
    # 1. erro independente a mais em cada faixa do desajuste (o do plano é 0,3%)
    r['erro_no_desajuste'] = {}
    for p in (.003, .005, .01, .015, .02):
        tot, C, W = A.pesos(s, p); a, b = A.ajusta(tot, W, N, mcl, 1.), A.ajusta(tot, W, N, mcl, 1., c=0.)
        r['erro_no_desajuste'][str(p)] = dict(h2min=float(A.h2_minimo(s, N, mcl, piso=p)), dchi2_H1=float(b[0] - a[0]))
    # 2. o perfil observado em Lewy no lugar do desajuste calculado
    l, _, _ = T.dados(B, L); tl, Cl, _ = A.pesos(l, 0.); ts, Cs, _ = A.pesos(s); tot = (ts[0], tl[0], ts[2]); W = np.linalg.cholesky(np.linalg.inv(Cs + Cl)).T
    a, b, h0 = A.ajusta(tot, W, N, mcl, 1.), A.ajusta(tot, W, N, mcl, 1., c=0.), A.ajusta(tot, W, N, mcl, 0.)
    r['lewy_como_nulo'] = dict(h2min=float(h2min_nulo_empirico(tot, W, N, mcl)), dchi2_H1=float(b[0] - a[0]), c_so_c=float(h0[2]))
    # 3. sem ajuste nenhum: u² dividido pelo desajuste calculado
    pl = T.perfil(T.dados(B, L, fora=('MHC', 'inv8'), mistura=LEWY)[0]); ps = T.perfil(s)
    r['razao_sem_ajuste'] = {k: dict(razao=(np.array(p['u2']) / p['m']).tolist(), ep=(np.array(p['ep']) / p['m']).tolist()) for k, p in (('scjd', ps), ('lewy', pl))}
    # 4. ruído próprio de cada SNP: u² = (1+c)·m + s·média(1/λ), só com c e s
    tot, C, W = A.pesos(s); ok = np.ones(len(B['todos_id']), bool); iw = B['todos_iw'].sum(0) / B['todos_n'].astype(float).sum(0); X = np.c_[tot[1], iw]; V = np.linalg.inv((W @ X).T @ (W @ X)); q = V @ (W @ X).T @ (W @ tot[0])
    r['ruido_por_SNP'] = dict(c=float(q[0] - 1), ep_c=float(V[0, 0] ** .5), s=float(q[1]), ep_s=float(V[1, 1] ** .5))
    # variantes raras dão perfil plano: h2 mínimo se as direções medidas captassem toda a variância delas
    c0 = A.ajusta(tot, W, N, mcl, 0.)[2]; r['raras'] = dict(direcoes=int(s[0].sum()), h2_captacao_total=float(c0 * s[2].sum() / N))
    # uma faixa de autovalor a menos de cada vez
    r['sem_uma_faixa'] = {str(f): float(A.h2_minimo(tuple(np.delete(a, k, 1) for a in s), N, mcl)) for k, f in enumerate(T.FAIXAS)}
    # 5. controles reais, mesmas regras
    r['controles'] = {}
    for k, (f, n, m) in CONTROLES.items():
        x = dict(np.load(f'{D}/somas_{f}.npz')); a = dict(fora=('MHC', 'inv8'), mxmax=30.)
        a |= dict(cols=4) if m == 'NW' else dict(mistura=LEWY) if m == 'lewy' else {}
        z, mc, nb = T.dados(B, x, **a); q = T.testa(z, n, mc); r['controles'][k] = q | dict(N=n, blocos=nb, perfil=T.perfil(z)); print(k, nb, {i: (round(j, 4) if isinstance(j, float) else j) for i, j in q.items()}, flush=True)
    for k in [k for k in r if k != 'controles']:
        print(k, r[k])
    json.dump(r, open(saida, 'w'), indent=1, ensure_ascii=False)


if __name__ == '__main__':
    main(*sys.argv[1:3])
