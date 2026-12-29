"""Regressão de LD score (Bulik-Sullivan 2015), escrita a partir das fórmulas e do passo a passo do pacote oficial.

E[chi2_j] = a + N * h2 * l_j / M. Mínimos quadrados ponderados em duas iterações, pesos
1/(l_w * 2 * (a + N h2 l/M)^2), jackknife em blocos contíguos. Com intercepto livre, dois passos:
o intercepto sai dos SNPs com chi2 < 30 e a inclinação sai de todos, com ele fixo.

As estatísticas suficientes por bloco (`blocos`) bastam para refazer h2, erro-padrão e intercepto
sem o GWAS; são elas que ficam versionadas.
"""
import numpy as np


def _pesos(l, lw, n_m, h2, a):
    h2 = min(max(h2, 0.0), 1.0)
    return 1.0 / (np.maximum(lw, 1.0) * 2.0 * (a + h2 * n_m * np.maximum(l, 1.0)) ** 2)


def _somas(X, y, w, cortes):
    """Por bloco: X'WX e X'Wy. Colunas de X: l (e 1, se o intercepto é livre)."""
    i = cortes[:-1]
    p = X.shape[1]
    xx = np.empty((len(i), p, p)); xy = np.empty((len(i), p))
    for a in range(p):
        xy[:, a] = np.add.reduceat(w * X[:, a] * y, i)
        for b in range(p):
            xx[:, a, b] = np.add.reduceat(w * X[:, a] * X[:, b], i)
    return xx, xy


def _jack(xx, xy):
    est = np.linalg.solve(xx.sum(0), xy.sum(0))
    dele = np.stack([np.linalg.solve(xx.sum(0) - a, xy.sum(0) - b) for a, b in zip(xx, xy)])
    return est, dele


def _ep(est, dele):
    n = len(dele)
    pseudo = n * est - (n - 1) * dele
    return np.sqrt(pseudo.var(0, ddof=1) / n)


def _ajusta(X, y, l, lw, n_m, w, cortes, a_fixo=None):
    for _ in range(2):
        b = np.linalg.solve((X * w[:, None]).T @ X, (X * w[:, None]).T @ y)
        w = _pesos(l, lw, n_m, b[0] / n_m, b[1] if a_fixo is None else a_fixo)
    return _somas(X, y, w, cortes)


def cortes_iguais(n, nb):
    return np.floor(np.linspace(0, n, nb + 1)).astype(int)


def blocos(chi2, l, lw, N, M, intercepto=None, nb=200, dois_passos=30.0):
    """Estatísticas suficientes por bloco. `intercepto=None` = livre, em dois passos."""
    chi2, l, lw = (np.asarray(v, float) for v in (chi2, l, lw))
    n_m = N / M
    a0 = 1.0 if intercepto is None else intercepto
    l1 = np.maximum(l, 1.0)
    w0 = _pesos(l, lw, n_m, M * (chi2.mean() - a0) / (l.mean() * N), a0)
    if intercepto is not None:
        c = cortes_iguais(len(l), nb)
        xx, xy = _ajusta(l[:, None], chi2 - intercepto, l, lw, n_m, w0, c, intercepto)
        return dict(N=N, M=M, intercepto=intercepto, xx2=xx[:, 0, 0], xy2=xy[:, 0])
    ii = chi2 < dois_passos
    c1 = cortes_iguais(ii.sum(), nb)
    xx1, xy1 = _ajusta(np.c_[l[ii], np.ones(ii.sum())], chi2[ii], l[ii], lw[ii], n_m, w0[ii], c1)
    a = np.linalg.solve(xx1.sum(0), xy1.sum(0))[1]
    c2 = np.r_[0, np.flatnonzero(ii)[c1[1:-1]], len(l)]
    xx2, xy2 = _ajusta(l[:, None], chi2 - a, l, lw, n_m, w0, c2, a)
    # quanto a inclinação do passo 2 muda quando o intercepto do passo 1 muda
    cc = (w0 * l).sum() / (w0 * l * l).sum()
    return dict(N=N, M=M, intercepto=None, xx1=xx1, xy1=xy1, xx2=xx2[:, 0, 0], xy2=xy2[:, 0], c=cc)


def h2_dos_blocos(b):
    """h2 observada, erro-padrão, intercepto e erro-padrão a partir de `blocos`."""
    k = b['M'] / b['N']
    xx2, xy2 = np.asarray(b['xx2']), np.asarray(b['xy2'])
    s = xy2.sum() / xx2.sum()
    d = (xy2.sum() - xy2) / (xx2.sum() - xx2)
    if b['intercepto'] is not None:
        return dict(h2=s * k, ep=float(_ep(s, d)) * k, a=b['intercepto'], ep_a=None)
    e1, d1 = _jack(np.asarray(b['xx1']), np.asarray(b['xy1']))
    d = d - b['c'] * (d1[:, 1] - e1[1])
    return dict(h2=s * k, ep=float(_ep(s, d)) * k, a=float(e1[1]), ep_a=float(_ep(e1, d1)[1]))


def ldsc(*args, **kw):
    return h2_dos_blocos(blocos(*args, **kw))
