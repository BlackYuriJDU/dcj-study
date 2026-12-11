"""Pós-hoc (pedido na revisão crítica): (1) calibração empírica do teste Poisson-binomial em estudos com 3 credible sets;
(2) intercepto aleatório de estudo b ~ N(0, tau²) somado ao preditor linear do logit (efeitos fixos tomados do ajuste),
tau por máxima verossimilhança marginal com Gauss-Hermite; P(X ≥ 2) da sCJD integrando b comum aos 3 credible sets.
Uso: python sens_estudo.py UNIVERSO.parquet SAIDA.txt"""
import sys, numpy as np, pandas as pd, statsmodels.formula.api as smf
from scipy.special import expit, logit
from scipy.optimize import minimize_scalar
d = pd.read_parquet(sys.argv[1]); out = sys.argv[2]
S = 'GCST90001389'; u = d[d.studyId != S].copy(); s = d[d.studyId == S]
m = smf.logit('Y1 ~ cr(maf, df=3, constraints="center") + mlp + lnvar + lN + C(metodo) + qtl', data=u).fit(disp=0, maxiter=200)
u['eta'] = logit(np.clip(m.predict(u).values, 1e-12, 1 - 1e-12)); s_eta = logit(m.predict(s).values)
def pb(ps, k):
    v = np.array([1.])
    for p in ps: v = np.convolve(v, [1 - p, p])
    return v[k:].sum()
L = []
r = pd.DataFrame([(g.Y1.sum(), pb(expit(g.eta.values), int(g.Y1.sum())) if g.Y1.sum() > 0 else 1.0, g.metodo.iloc[0])
                  for _, g in u.groupby('studyId') if len(g) == 3], columns=['x', 'P', 'met'])
p0 = pb(expit(s_eta), 2)
L.append(f'Calibração: estudos com 3 credible sets = {len(r)}; fração com P ≤ {p0:.4f} (P da sCJD sob independência) = {(r.P <= p0).mean():.4f}; '
         f'só SuSiE-inf: {(r[r.met == "SuSiE-inf"].P <= p0).mean():.4f} (n={int((r.met == "SuSiE-inf").sum())}); fração com ≥ 2 positivos = {(r.x >= 2).mean():.4f}')
x, w = np.polynomial.hermite_e.hermegauss(40); w = w / w.sum()
grp = [(g.eta.values, g.Y1.values) for _, g in u.groupby('studyId')]
def nll(tau):
    ll = 0.
    for eta, y in grp:
        P = expit(eta[:, None] + tau * x[None, :])
        ll += np.log((np.prod(np.where(y[:, None] == 1, P, 1 - P), axis=0) * w).sum() + 1e-300)
    return -ll
res = minimize_scalar(nll, bounds=(0.0, 4.0), method='bounded'); tau = res.x
Pm = sum(wi * pb(expit(s_eta + tau * xi), 2) for xi, wi in zip(x, w))
L.append(f'Intercepto aleatório de estudo: tau = {tau:.3f} (-LL {res.fun:.1f} contra {nll(0.0):.1f} com tau = 0); sCJD P(X ≥ 2) = {Pm:.4f} (independente: {p0:.4f})')
open(out, 'w').write('\n'.join(L) + '\n'); print('\n'.join(L))
