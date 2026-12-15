"""Estatística mínima do PR 1, só com numpy e a biblioteca padrão.

Motivo (desvio declarado no RELATORIO.md): scipy e statsmodels não estão
instalados nesta VM e a criação do .venv foi bloqueada; nenhum pacote foi
instalado. As funções são conferidas em tests/test_censo_GSE124571.py contra
valores de referência tabelados (quantis da t, MDE do plano).
"""
import itertools
import math

import numpy as np


# ---------- distribuição t ----------
def _betacf(a, b, x, itmax=500, eps=1e-15):
    """Fração contínua da beta incompleta (Lentz modificado)."""
    tiny = 1e-300
    qab, qap, qam = a + b, a + 1.0, a - 1.0
    c, d = 1.0, 1.0 - qab * x / qap
    d = tiny if abs(d) < tiny else d
    d = 1.0 / d
    h = d
    for m in range(1, itmax + 1):
        m2 = 2 * m
        aa = m * (b - m) * x / ((qam + m2) * (a + m2))
        d = 1.0 + aa * d
        d = tiny if abs(d) < tiny else d
        c = 1.0 + aa / c
        c = tiny if abs(c) < tiny else c
        d = 1.0 / d
        h *= d * c
        aa = -(a + m) * (qab + m) * x / ((a + m2) * (qap + m2))
        d = 1.0 + aa * d
        d = tiny if abs(d) < tiny else d
        c = 1.0 + aa / c
        c = tiny if abs(c) < tiny else c
        d = 1.0 / d
        de = d * c
        h *= de
        if abs(de - 1.0) < eps:
            return h
    raise RuntimeError("betacf não convergiu")


def betainc(a, b, x):
    """Beta incompleta regularizada I_x(a, b)."""
    if x <= 0.0:
        return 0.0
    if x >= 1.0:
        return 1.0
    lbt = math.lgamma(a + b) - math.lgamma(a) - math.lgamma(b) + a * math.log(x) + b * math.log1p(-x)
    if x < (a + 1.0) / (a + b + 2.0):
        return math.exp(lbt) * _betacf(a, b, x) / a
    return 1.0 - math.exp(lbt) * _betacf(b, a, 1.0 - x) / b


def t_sf(t, df):
    """P(T > t) para T ~ t(df)."""
    x = df / (df + t * t)
    tail = 0.5 * betainc(df / 2.0, 0.5, x)
    return tail if t >= 0 else 1.0 - tail


def t_p_bilateral(t, df):
    return min(1.0, 2.0 * t_sf(abs(t), df))


def t_ppf(q, df):
    """Quantil da t por bisseção (q em (0, 1))."""
    lo, hi = -1e3, 1e3
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if 1.0 - t_sf(mid, df) < q:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def norm_sf(z):
    return 0.5 * math.erfc(z / math.sqrt(2.0))


# ---------- testes ----------
def welch(x, y, alpha=0.05):
    """Welch bilateral para média(x) - média(y)."""
    x, y = np.asarray(x, float), np.asarray(y, float)
    n1, n2 = len(x), len(y)
    v1, v2 = x.var(ddof=1), y.var(ddof=1)
    diff = float(x.mean() - y.mean())
    se = math.sqrt(v1 / n1 + v2 / n2)
    df = (v1 / n1 + v2 / n2) ** 2 / ((v1 / n1) ** 2 / (n1 - 1) + (v2 / n2) ** 2 / (n2 - 1))
    t = diff / se
    tc = t_ppf(1.0 - alpha / 2.0, df)
    return {
        "diff": diff, "se": se, "df": df, "t": t, "p": t_p_bilateral(t, df),
        "ic_inf": diff - tc * se, "ic_sup": diff + tc * se,
    }


def sd_combinado(x, y):
    x, y = np.asarray(x, float), np.asarray(y, float)
    n1, n2 = len(x), len(y)
    return math.sqrt(((n1 - 1) * x.var(ddof=1) + (n2 - 1) * y.var(ddof=1)) / (n1 + n2 - 2))


def tost_welch(x, y, delta):
    """TOST (Welch) para |média(x) - média(y)| < delta. Retorna p = max dos dois unilaterais."""
    w = welch(x, y)
    p_inf = t_sf((w["diff"] + delta) / w["se"], w["df"])          # H0: diff <= -delta
    p_sup = 1.0 - t_sf((w["diff"] - delta) / w["se"], w["df"])    # H0: diff >= +delta
    return max(p_inf, p_sup)


def bh(pvals):
    """Benjamini-Hochberg (q-valores), mesma convenção de statsmodels fdr_bh."""
    p = np.asarray(pvals, float)
    n = len(p)
    ordem = np.argsort(p)
    q = p[ordem] * n / np.arange(1, n + 1)
    q = np.minimum.accumulate(q[::-1])[::-1]
    out = np.empty(n)
    out[ordem] = np.minimum(q, 1.0)
    return out


def permutacao_exata(x, y):
    """p bilateral exato da diferença de médias sobre todos os C(n, n1) rearranjos."""
    z = np.concatenate([np.asarray(x, float), np.asarray(y, float)])
    n, n1 = len(z), len(x)
    total = z.sum()
    obs = abs(np.mean(x) - np.mean(y))
    idx = np.array(list(itertools.combinations(range(n), n1)))
    s1 = z[idx].sum(axis=1)
    d = np.abs(s1 / n1 - (total - s1) / (n - n1))
    return float(np.mean(d >= obs - 1e-12)), len(idx)


# ---------- poder / MDE (t de duas amostras, variância combinada, como TTestIndPower) ----------
def poder_t_ind(d, n1, n2, alpha=0.05, npts=200001):
    """Poder bilateral via t não central: integra sobre V ~ qui-quadrado(df)."""
    df = n1 + n2 - 2
    delta = d * math.sqrt(n1 * n2 / (n1 + n2))
    c = t_ppf(1.0 - alpha / 2.0, df)
    vmax = df + 60.0 * math.sqrt(2.0 * df) + 60.0
    v = np.linspace(1e-9, vmax, npts)
    logpdf = (df / 2.0 - 1.0) * np.log(v) - v / 2.0 - (df / 2.0) * math.log(2.0) - math.lgamma(df / 2.0)
    pdf = np.exp(logpdf)
    s = np.sqrt(v / df)
    erfc = np.frompyfunc(math.erfc, 1, 1)
    sup = 0.5 * erfc((c * s - delta) / math.sqrt(2.0)).astype(float)       # P(Z > c s - delta)
    inf = 0.5 * erfc((c * s + delta) / math.sqrt(2.0)).astype(float)       # P(Z < -c s - delta)
    integ = pdf * (sup + inf)
    return float(np.sum((integ[1:] + integ[:-1]) * np.diff(v)) / 2.0)


def mde_t_ind(n1, n2, alpha=0.05, poder=0.80):
    lo, hi = 0.01, 5.0
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        if poder_t_ind(mid, n1, n2, alpha, npts=40001) < poder:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)
