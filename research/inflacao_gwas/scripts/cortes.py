"""Emenda 3: de onde vem a força do teste. Corta em conjunto as faixas de autovalor baixo, na sCJD e em cinco réplicas simuladas.

Uso: python -I cortes.py dados resultados/cortes.json
"""
import json, pathlib, sys
import numpy as np
sys.path.insert(0, str(pathlib.Path(__file__).parent))
import ajuste as A, testa as T

CORTES = (.02, .05, .1, .2, .35)


def h2min(B, S, lmin):
    s, mcl, _ = T.dados(B, S, lmin=lmin); return float(A.h2_minimo(s, 17679, mcl))


if __name__ == '__main__':
    D, saida = sys.argv[1:3]; B, S, Z = (dict(np.load(f'{D}/{n}.npz')) for n in ('base', 'somas_scjd', 'simulacao_amostra')); r = {}
    for l in CORTES:
        s, mcl, _ = T.dados(B, S, lmin=l); q = T.testa(s, 17679, mcl, jack=False); m = s[2].sum(0) / s[0].sum(0)
        r[str(l)] = dict(h2min=q['h2min'], ganho=q['ganho_genetica'], veredito=q['veredito'], desajuste_max=float(np.abs(m - 1).max()),
                         **{k: [h2min(B, {'todos_u': Z[k][i].astype(float), 'todos_max': S['todos_max']}, l) for i in range(5)] for k in ('deriva', 'g1')})
        print(l, r[str(l)], flush=True)
    json.dump(r, open(saida, 'w'), indent=1, ensure_ascii=False)
