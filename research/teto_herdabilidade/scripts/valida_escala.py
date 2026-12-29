"""Casos sorteados pelo modelo de limiar com K = 1/7.000: as conversões de escala recuperam o RR verdadeiro do topo?
Uso: python -I valida_escala.py resultados/valida_escala.json"""
import json, pathlib, sys
import numpy as np
from scipy.stats import norm
sys.path.insert(0, str(pathlib.Path(__file__).parent))
import teto as T
K, NCA, NCO, M = 1/7000, 4110, 13569, 4000
N = NCA + NCO; P = NCA / N; UM = np.array([1.0]); res = []
rng = np.random.default_rng(7)
for h2l in (.02, .05, .10):
    est = []
    for _ in range(12):
        b = rng.standard_normal(M); b *= np.sqrt(h2l / (b @ b))
        l = np.r_[norm.isf(rng.random(NCA) * K), norm.isf(K + rng.random(NCO) * (1 - K))]   # suscetibilidade de casos e controles
        g = h2l * l + np.sqrt(h2l * (1 - h2l)) * rng.standard_normal(N)                      # valor genético dado l
        e = rng.standard_normal((N, M), np.float32)
        X = e + np.outer((g - e @ b.astype(np.float32)) / h2l, b).astype(np.float32)          # genótipos padronizados dado g
        y = (np.r_[np.ones(NCA), np.zeros(NCO)] - P) / np.sqrt(P * (1 - P))
        X -= X.mean(0); X /= X.std(0); x2 = (X.T @ y.astype(np.float32)) ** 2 / N
        est.append((x2.mean() - 1) * M / N)
    h = float(np.mean(est)); real = T.topo_liab(h2l, K, .01)
    res.append(dict(h2l=h2l, h2obs=h, h2l_convertido=T.liab(h, P, K), s2=h / (P * (1 - P)), rr1_verdadeiro=real, rr1_lognormal=T.topo(h / (P * (1 - P)), UM, UM, .01)))
    print({k: round(v, 4) for k, v in res[-1].items()})
json.dump(dict(K=K, replicas=12, resultados=res), open(sys.argv[1], 'w'), indent=1)
