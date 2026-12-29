"""Validação do P1 (emenda 2): F sorteado da média prevista, sem piso de amostra, com a covariância nula da simulação com genótipos. SIMULAÇÃO.
Uso: python -I valida_p1.py dados/p1_blocos.npz dados/totais.json dados/cov_nula.json resultados/validacao_p1.json [réplicas]"""
import json, sys, pathlib
import numpy as np
from concurrent.futures import ProcessPoolExecutor
sys.path.insert(0, str(pathlib.Path(__file__).parent))
import modelo as M, analisa as A


def um(a):
    F, V, L, teto = a; r = M.perfil(F, V, L, np.ones(12), teto); return [r['a'], *r['ic']]


if __name__ == '__main__':
    d = np.load(sys.argv[1]); d = {k: d[k] for k in d.files}; tot = json.load(open(sys.argv[2])); V = np.array(json.load(open(sys.argv[3]))); n = int(sys.argv[5]) if len(sys.argv) > 5 else 500
    L, U1, U = A.desenho(d, tot, np.ones(len(d['bloco']), bool), M.N_SCJD); e = A.EXC; ref = 3; u = np.ones(8)      # escala: excesso de 0,062 na faixa 1,2-2
    esc = lambda x, v=e: 1 + x * v / x[ref]; h = lambda x, v=e: float(v / x[ref])
    cen = {'nada': (u, 1, 0), 'uniforme, h2 0,26': (1 + .26 * U[:, 0], 1, .26), '1/l': (esc(U1[:, 0]), 1, h(U1[:, 0])), 'MAF<5%, l 10-20': (esc(L[:, 2]), 1, h(L[:, 2])), 'MAF>5%, l 10-20': (esc(L[:, 8]), 1, h(L[:, 8])), 'MAF>5%, l 5-10': (esc(L[:, 7]), 1, h(L[:, 7])),
           'confundimento 1,062': (1.062 * u, 1.062, 0), 'confundimento + uniforme 0,04': (1.062 + .041 * U[:, 0], 1.062, .041), 'metade 1/l, metade confundimento': (1.031 + U1[:, 0] * e / 2 / U1[ref, 0], 1.031, h(U1[:, 0], e / 2))}
    C = np.linalg.cholesky(V); rng = np.random.default_rng(20261229); res = {}
    with ProcessPoolExecutor(4) as ex:
        for teto in (M.H2_MAX, M.H2_MAX / 2, .26 / .373):
            for k, (m, a, h2) in cen.items():
                r = np.array(list(ex.map(um, [(m + C @ rng.standard_normal(8), V, L, teto) for _ in range(n)], chunksize=25))); lo, hi = r[:, 1], r[:, 2]
                res[f'{k} | teto {teto:.2f}'] = x = dict(a=a, h2obs_necessaria=h2, a_medio=float(r[:, 0].mean()), exclui_1=float(np.mean((lo > 1) | (hi < 1))), exclui_1_acima=float(np.mean(lo > 1)), inferior_acima_031=float(np.mean(lo > 1.031)), superior_abaixo_031=float(np.mean(hi < 1.031)), ic_medio=[float(lo.mean()), float(hi.mean())])
                print(f'teto {teto:.2f} {k:34s} h2 {h2:.2f}', {a: np.round(b, 3) for a, b in x.items() if a not in ('a', 'h2obs_necessaria')}, flush=True)
    json.dump(res, open(sys.argv[4], 'w'), indent=1, ensure_ascii=False)
