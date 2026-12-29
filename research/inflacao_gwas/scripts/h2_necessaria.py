"""Que h2 cada arquitetura precisa ter para gerar, sem confundimento, o intercepto 1,062 do LDSC, com SNPs causais entre os ~10 milhões do 1000G.
Uso: python -I h2_necessaria.py <pasta dos s*.npz de simula_direcoes> dados/totais.json resultados/h2_necessaria.json"""
import json, sys, pathlib
import numpy as np
from scipy.stats import norm, multivariate_normal as mvn
sys.path.insert(0, str(pathlib.Path(__file__).parent))
import modelo as M

K, P, EXC = 1 / 7000, 4110 / 17679, .062


def fator(k=K):
    """h2 de suscetibilidade por unidade de h2 observada."""
    return (k * (1 - k)) ** 2 / (norm.pdf(norm.isf(k)) ** 2 * P * (1 - P))


def rr_irmao(h2, k=K):
    t = norm.isf(k); r = h2 / 2
    return float(mvn.cdf([-t, -t], cov=[[1, r], [r, 1]], abseps=1e-13, releps=1e-6) / k ** 2)


if __name__ == '__main__':
    Sj = np.concatenate([np.load(f'{sys.argv[1]}/s{c}.npz')['Sj'] for c in range(1, 23)]).astype(float); T = np.array(json.load(open(sys.argv[2]))['classes'])
    l = Sj[:, :12].sum(1); w = 1 / np.maximum(l, 1); X = np.c_[l, np.ones(len(l))]; Y = M.N_SCJD * Sj / T; b = np.linalg.solve((X * w[:, None]).T @ X, (X * w[:, None]).T @ Y); f = fator()
    r = {'fator': f, 'rr_irmao': {str(h): rr_irmao(h) for h in (.1, .26, .5, 1.)}, 'arquiteturas': {}}
    for n, i in zip(M.CLASSES + ['1/l'], b[1]):
        h = EXC / i if i > 0 else None; r['arquiteturas'][n] = dict(intercepto_por_h2=float(i), h2_obs=h, h2_susc=None if h is None else h * f, rr_irmao=rr_irmao(h * f) if h and h * f < 1 else None); print(n, r['arquiteturas'][n])
    json.dump(r, open(sys.argv[3], 'w'), indent=1, ensure_ascii=False)
