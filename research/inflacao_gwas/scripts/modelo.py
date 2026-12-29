"""Momentos por faixa de autovalor e ajuste com arquitetura livre (P1 do PLANO).

F_b = soma (u'z)^2/lam / soma C/lam  =  a + N * soma_c tau_c * S_bc   (+ t * T_b, artefato por SNP, só em sensibilidade)
"""
import numpy as np
from scipy.optimize import nnls

FAIXAS = np.array([.3, .5, .8, 1.2, 2, 4, 8, 16, 1e9])
N_SCJD = 4110 + 13569
H2_MAX = 2.68                       # h2 observada que equivale a 1 na escala de suscetibilidade (K = 1/7.000, P = 0,2325)
CLASSES = ['MAF<5% l<5', 'MAF<5% l5-10', 'MAF<5% l10-20', 'MAF<5% l20-40', 'MAF<5% l40-80', 'MAF<5% l>80',
           'MAF>5% l<5', 'MAF>5% l5-10', 'MAF>5% l10-20', 'MAF>5% l20-40', 'MAF>5% l40-80', 'MAF>5% l>80']


def faixa(lam):
    return np.digitize(lam, FAIXAS) - 1             # -1 = abaixo de 0,3 (fora)


def momentos(num, den, fora=None):
    """num, den: blocos x faixas. Devolve F e a covariância por jackknife de blocos."""
    B = len(num); T, D = num.sum(0), den.sum(0)
    d = (T - num) / (D - den); d = d - d.mean(0)
    return T / D, (B - 1) / B * d.T @ d


def ajusta(F, V, X, custo, teto=H2_MAX, a=None, extra=None):
    """Mínimos quadrados generalizados com coeficientes >= 0. X: faixas x classes, em unidades de h2 (N/M já aplicado).
    custo: 1 por classe que conta para o teto de h2. a=None estima a (livre, positivo). Devolve Q, a, h2 por classe, extra."""
    L = np.linalg.inv(np.linalg.cholesky(V)); k = X.shape[1]
    cols = [X] + ([np.ones((len(F), 1))] if a is None else []) + ([extra[:, None]] if extra is not None else [])
    A = np.concatenate(cols, 1); y = F - (0 if a is None else a); c = np.r_[custo, np.zeros(A.shape[1] - k)]
    W, wy = L @ A, L @ y
    b, r = nnls(W, wy)
    if c @ b > teto * (1 + 1e-9):                    # a solução com o teto ativo fica na fronteira
        p = 1e4 * np.abs(W).max()
        b, _ = nnls(np.r_[W, p * c[None]], np.r_[wy, p * teto])
        r = np.linalg.norm(W @ b - wy)
    return r ** 2, (b[k] if a is None else a), b[:k], (b[-1] if extra is not None else 0.)


def perfil(F, V, X, custo, teto=H2_MAX, corte=3.841, extra=None, larg=.3):
    """IC de a por perfil de Q."""
    q0, a0, h, t = ajusta(F, V, X, custo, teto, extra=extra)
    f = lambda a: ajusta(F, V, X, custo, teto, a=a, extra=extra)[0] - q0 - corte
    lim = []
    for s in (-1, 1):
        x, y = a0, a0 + s * larg
        if f(y) < 0:
            lim.append(y); continue
        for _ in range(26):
            m = (x + y) / 2
            x, y = (m, y) if f(m) < 0 else (x, m)
        lim.append((x + y) / 2)
    return dict(a=a0, ic=lim, Q=q0, h2=float(custo @ h), h2_classes=h, t=t, Q_a1=ajusta(F, V, X, custo, teto, a=1., extra=extra)[0])


def desenho(S, C, lam, bloco, tam, N=N_SCJD):
    """Agrega S por faixa. S vem em soma de cov^2 por SNP causal; X devolve o F-1 previsto por unidade de h2 na classe."""
    b = faixa(lam); ok = b >= 0; nb = len(FAIXAS) - 1
    den = np.bincount(b[ok], C[ok] / lam[ok], nb)
    X = np.stack([np.bincount(b[ok], S[ok, c] / lam[ok], nb) / den for c in range(S.shape[1])], 1)
    return N * X / tam.sum(0)[None]
