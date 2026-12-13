# -*- coding: utf-8 -*-
"""
susie_rss.py — SuSiE-RSS e coloc.susie em Python puro (só biblioteca padrão).

Implementação de referência, para o projeto, de três peças do ecossistema R:

1. `susie_rss` (susieR 0.14.2, Zou et al. 2022; Wang et al. 2020): fine-mapping
   com várias variantes causais a partir de z-scores e de uma matriz de LD,
   pelo algoritmo IBSS sobre estatísticas suficientes (`susie_suff_stat`).
   Segue o caminho que o `coloc::runsusie` usa: n informado, variância
   residual FIXA em 1, variância do prior de cada efeito estimada por
   máxima verossimilhança (Brent em log V, intervalo [−30, 15]).
2. `coloc_susie` (coloc 5.2.3, Wallace 2021): para cada par de sinais (um
   conjunto credível de cada traço), aplica a combinação de `coloc.abf`
   (pipeline/lib/coloc_abf.py:combinar) aos log-fatores de Bayes por variante
   do efeito SuSiE correspondente (`lbf_variable`). Priors padrão do
   coloc.susie: p1 = p2 = 10⁻⁴ e **p12 = 5·10⁻⁶** (o coloc.abf usa 10⁻⁵).
3. Diagnóstico de discordância z × LD (`estimar_s_rss`, `kriging_rss`,
   susieR): λ (`s`) estimado por máxima verossimilhança sob o nulo e o z de
   cada variante comparado com o valor esperado a partir das outras.

Nada aqui é uma equação nova: é a tradução das funções R, conferida contra o
R real (pipeline/scripts/coloc_susie_R.R; tests/test_susie_rss.py). Pontos
em que a tradução se afasta do R, todos declarados:
- pureza de conjuntos com mais de 100 variantes: o susieR sorteia 100 (sem
  semente); aqui usa todas (determinístico);
- pesos da mistura no `kriging_rss`: o R usa mixsqp; aqui EM até convergir
  (mesmo problema convexo; os logLR diferem na 3ª–4ª casa);
- autovetores: Householder + QL (algoritmo do JAMA/EISPACK tred2/tql2) em vez
  do LAPACK; só entram no diagnóstico, nunca no SuSiE.

Convenções: z e R têm de estar no MESMO alelo (o ALT da entrada harmonizada).
"""
import math
import operator

__all__ = [
    "ld_de_dosagens", "susie_rss", "run_susie", "coloc_susie",
    "fmin_brent", "autodecomposicao", "estimar_s_rss", "kriging_rss",
    "EPS_PESO", "P12_COLOC_SUSIE",
]

EPS_PESO = math.sqrt(2.220446049250313e-16)   # sqrt(.Machine$double.eps)
P12_COLOC_SUSIE = 5e-6                        # padrão de coloc.bf_bf
_LOG2PI = math.log(2.0 * math.pi)


# ------------------------------------------------------------------ álgebra
def _dot(a, b):
    return sum(map(operator.mul, a, b))


def _matvec(M, v):
    return [sum(map(operator.mul, linha, v)) for linha in M]


def ld_de_dosagens(dosagens):
    """Matriz de correlação de Pearson entre variantes (linhas = variantes,
    colunas = indivíduos), como `cor()` do R. Variante monomórfica ou
    linhas de tamanhos diferentes: erro."""
    tamanhos = {len(d) for d in dosagens}
    if len(tamanhos) != 1 or 0 in tamanhos:
        raise ValueError("todas as variantes precisam de dosagens para os "
                         f"mesmos indivíduos (tamanhos: {sorted(tamanhos)})")
    pad = []
    for i, d in enumerate(dosagens):
        n = len(d)
        m = sum(d) / n
        c = [x - m for x in d]
        ss = math.sqrt(_dot(c, c))
        if ss == 0:
            raise ValueError(f"variante {i} monomórfica no painel de referência")
        pad.append([x / ss for x in c])
    p = len(pad)
    R = [[0.0] * p for _ in range(p)]
    for i in range(p):
        R[i][i] = 1.0
        a = pad[i]
        for j in range(i + 1, p):
            r = _dot(a, pad[j])
            R[i][j] = R[j][i] = r
    return R


# ----------------------------------------------------- Brent (R: optimize())
def fmin_brent(f, a, b, tol=1.4901161193847656e-08):
    """Mínimo de f em [a, b] — tradução de Brent_fmin (R, src/library/stats/
    src/optimize.c), o mesmo usado por optim(method = "Brent")."""
    c = (3.0 - math.sqrt(5.0)) * 0.5
    eps = math.sqrt(2.220446049250313e-16)
    v = a + c * (b - a)
    w = x = v
    d = e = 0.0
    fx = f(x)
    fv = fw = fx
    tol3 = tol / 3.0
    while True:
        xm = (a + b) * 0.5
        tol1 = eps * abs(x) + tol3
        t2 = tol1 * 2.0
        if abs(x - xm) <= t2 - (b - a) * 0.5:
            break
        p = q = r = 0.0
        if abs(e) > tol1:
            r = (x - w) * (fx - fv)
            q = (x - v) * (fx - fw)
            p = (x - v) * q - (x - w) * r
            q = (q - r) * 2.0
            if q > 0.0:
                p = -p
            else:
                q = -q
            r = e
            e = d
        if abs(p) >= abs(q * 0.5 * r) or p <= q * (a - x) or p >= q * (b - x):
            e = (b - x) if x < xm else (a - x)
            d = c * e
        else:
            d = p / q
            u = x + d
            if u - a < t2 or b - u < t2:
                d = tol1 if x < xm else -tol1
        if abs(d) >= tol1:
            u = x + d
        elif d > 0.0:
            u = x + tol1
        else:
            u = x - tol1
        fu = f(u)
        if fu <= fx:
            if u < x:
                b = x
            else:
                a = x
            v, w, x = w, x, u
            fv, fw, fx = fw, fx, fu
        else:
            if u < x:
                a = u
            else:
                b = u
            if fu <= fw or w == x:
                v, fv = w, fw
                w, fw = u, fu
            elif fu <= fv or v == x or v == w:
                v, fv = u, fu
    return x


# -------------------------------------------------- regressão de um efeito
def _lbf(V, bhat, shat2):
    if V == 0:
        return [0.0] * len(bhat)
    out = []
    for b, s2 in zip(bhat, shat2):
        t = V + s2
        out.append(-0.5 * math.log(t / s2) - 0.5 * b * b / t + 0.5 * b * b / s2)
    return out


def _loglik(V, bhat, shat2, lpeso):
    lpo = [l + w for l, w in zip(_lbf(V, bhat, shat2), lpeso)]
    m = max(lpo)
    return m + math.log(sum(math.exp(x - m) for x in lpo))


def _otimizar_V(bhat, shat2, lpeso, V_init):
    """optimize_prior_variance(optimize_V = "optim") do susieR."""
    def neg(lV):
        return -_loglik(math.exp(lV), bhat, shat2, lpeso)
    lV = fmin_brent(neg, -30.0, 15.0)
    neg_init = (-_loglik(0.0, bhat, shat2, lpeso) if V_init == 0
                else neg(math.log(V_init)))
    V = V_init if neg(lV) > neg_init else math.exp(lV)
    if _loglik(0.0, bhat, shat2, lpeso) >= _loglik(V, bhat, shat2, lpeso):
        V = 0.0
    return V


def _ser(XtR, d, V, sigma2, lpeso, estimar_V=True):
    bhat = [x / dj for x, dj in zip(XtR, d)]
    shat2 = [sigma2 / dj for dj in d]
    if estimar_V:
        V = _otimizar_V(bhat, shat2, lpeso, V)
    lbf = _lbf(V, bhat, shat2)
    lpo = [l + w for l, w in zip(lbf, lpeso)]
    m = max(lpo)
    ws = [math.exp(x - m) for x in lpo]
    sw = sum(ws)
    alpha = [x / sw for x in ws]
    if V == 0:
        post_var = [0.0] * len(d)
    else:
        post_var = [1.0 / (1.0 / V + dj / sigma2) for dj in d]
    mu = [pv * x / sigma2 for pv, x in zip(post_var, XtR)]
    mu2 = [pv + m_ * m_ for pv, m_ in zip(post_var, mu)]
    return {"alpha": alpha, "mu": mu, "mu2": mu2, "lbf": lbf, "V": V,
            "lbf_model": m + math.log(sw)}


# ----------------------------------------------------------------- SuSiE-RSS
def susie_rss(z, R, n, L=10, max_iter=100, tol=1e-3, coverage=0.95,
              min_abs_corr=0.5, prior_tol=1e-9, scaled_prior_variance=0.2,
              check_prior=True):
    """susieR::susie_rss(z, R, n) com os padrões que o coloc usa.

    Devolve dict: alpha, mu, mu2, V, lbf, lbf_variable (L × p), KL, elbo,
    niter, converged, sets {cs, purity, cs_index, coverage}, pip.
    """
    p = len(z)
    if len(R) != p or any(len(r) != p for r in R):
        raise ValueError("dimensão de R não confere com z")
    if not n > 1:
        raise ValueError("n deve ser > 1")
    z = [0.0 if (x is None or math.isnan(x)) else x for x in z]
    if any(math.isinf(x) for x in z):
        raise ValueError("z infinito: estatística inválida na entrada")
    # ajuste de z por n (susie_rss)
    zadj = [math.sqrt((n - 1.0) / (x * x + n - 2.0)) * x for x in z]
    XtX = [[(n - 1.0) * x for x in linha] for linha in R]
    Xty = [math.sqrt(n - 1.0) * x for x in zadj]
    yty = n - 1.0
    # simetria (susie_suff_stat)
    for i in range(p):
        for j in range(i + 1, p):
            if XtX[i][j] != XtX[j][i]:
                m = (XtX[i][j] + XtX[j][i]) / 2.0
                XtX[i][j] = XtX[j][i] = m
    # standardize = TRUE
    csd = [math.sqrt(XtX[i][i] / (n - 1.0)) or 1.0 for i in range(p)]
    XtX = [[XtX[i][j] / csd[i] / csd[j] for j in range(p)] for i in range(p)]
    Xty = [x / c for x, c in zip(Xty, csd)]
    d = [XtX[i][i] for i in range(p)]

    L = min(L, p)
    sigma2 = yty / (n - 1.0)
    V = [scaled_prior_variance * sigma2] * L
    alpha = [[1.0 / p] * p for _ in range(L)]
    mu = [[0.0] * p for _ in range(L)]
    mu2 = [[0.0] * p for _ in range(L)]
    lbf = [float("nan")] * L
    lbf_var = [[float("nan")] * p for _ in range(L)]
    KL = [float("nan")] * L
    lpeso = [math.log(1.0 / p + EPS_PESO)] * p
    XtXr = [0.0] * p

    bhat0 = [x / dj for x, dj in zip(Xty, d)]
    zm = max(abs(b / math.sqrt(sigma2 / dj)) for b, dj in zip(bhat0, d))

    elbo = [-math.inf]
    convergiu = False
    it = 0
    for it in range(1, max_iter + 1):
        for l in range(L):
            b_ant = [a * m for a, m in zip(alpha[l], mu[l])]
            XtXr_sem = [r - q for r, q in zip(XtXr, _matvec(XtX, b_ant))]
            XtR = [y - r for y, r in zip(Xty, XtXr_sem)]
            res = _ser(XtR, d, V[l], sigma2, lpeso)
            alpha[l], mu[l], mu2[l] = res["alpha"], res["mu"], res["mu2"]
            V[l], lbf[l], lbf_var[l] = res["V"], res["lbf_model"], res["lbf"]
            Eb = [a * m for a, m in zip(res["alpha"], res["mu"])]
            Eb2 = [a * m for a, m in zip(res["alpha"], res["mu2"])]
            e_ll = -0.5 / sigma2 * (-2.0 * _dot(Eb, XtR) + _dot(d, Eb2))
            KL[l] = -res["lbf_model"] + e_ll
            XtXr = [r + q for r, q in zip(XtXr_sem, _matvec(XtX, Eb))]
        if check_prior and any(v > 100.0 * zm * zm for v in V):
            raise ValueError(
                "variância do prior estimada grande demais: provável "
                "discordância entre os z e a matriz de LD")
        # ELBO
        B = [[a * m for a, m in zip(alpha[l], mu[l])] for l in range(L)]
        betabar = [sum(B[l][j] for l in range(L)) for j in range(p)]
        XB2 = sum(_dot(_matvec(XtX, B[l]), B[l]) for l in range(L))
        postb2 = sum(d[j] * sum(alpha[l][j] * mu2[l][j] for l in range(L))
                     for j in range(p))
        ER2 = (yty - 2.0 * _dot(betabar, Xty)
               + _dot(betabar, _matvec(XtX, betabar)) - XB2 + postb2)
        obj = (-n / 2.0 * math.log(2.0 * math.pi * sigma2)
               - ER2 / (2.0 * sigma2) - sum(KL))
        if not math.isfinite(obj):
            raise ValueError(f"objetivo não finito: {obj!r}")
        elbo.append(obj)
        if elbo[-1] - elbo[-2] < tol:
            convergiu = True
            break

    fit = {"alpha": alpha, "mu": mu, "mu2": mu2, "V": V, "lbf": lbf,
           "lbf_variable": lbf_var, "KL": KL, "elbo": elbo[1:], "niter": it,
           "converged": convergiu, "sigma2": sigma2, "n": n, "p": p}
    # correlação para a pureza: cov2cor(XtX) quando a diagonal não é 0/1
    if any(x not in (0.0, 1.0) for x in d):
        sd = [math.sqrt(x) for x in d]
        Xcorr = [[XtX[i][j] / sd[i] / sd[j] for j in range(p)] for i in range(p)]
    else:
        Xcorr = XtX
    fit["sets"] = _conjuntos(alpha, V, Xcorr, coverage, min_abs_corr)
    fit["pip"] = _pip(alpha, V, prior_tol)
    return fit


def run_susie(z, R, n, maxit=100, **kw):
    """coloc::runsusie: repete com max_iter × 100 enquanto não convergir."""
    if not maxit > 0:
        raise ValueError(f"maxit deve ser positivo: {maxit!r}")
    while True:
        fit = susie_rss(z, R, n, max_iter=maxit, **kw)
        if fit["converged"]:
            return fit
        maxit *= 100


def _conjuntos(alpha, V, Xcorr, coverage, min_abs_corr):
    """susie_get_cs (dedup = TRUE, squared = FALSE)."""
    L = len(alpha)
    cs, claimed = [], []
    for l in range(L):
        x = alpha[l]
        ordem = sorted(range(len(x)), key=lambda j: -x[j])   # estável, como order()
        # n_in_CS_x = sum(cumsum(sort) < coverage) + 1
        k = sum(1 for c in _cumsum([x[j] for j in ordem]) if c < coverage) + 1
        idx = sorted(ordem[:k])
        cs.append(idx)
        claimed.append(sum(x[j] for j in idx))
    incluir, vistos = [], []
    for l in range(L):
        ok = V[l] > 1e-9 and len(cs[l]) > 0 and cs[l] not in vistos
        vistos.append(cs[l])
        incluir.append(ok)
    if not any(incluir):
        return {"cs": [], "purity": [], "cs_index": [], "coverage": []}
    cand = [(l, cs[l], claimed[l]) for l in range(L) if incluir[l]]
    puros = []
    for l, c, cob in cand:
        if len(c) == 1:
            pur = (1.0, 1.0, 1.0)
        else:
            vals = sorted(abs(Xcorr[c[a]][c[b]])
                          for a in range(len(c)) for b in range(a + 1, len(c)))
            k = len(vals)
            med = vals[k // 2] if k % 2 else 0.5 * (vals[k // 2 - 1] + vals[k // 2])
            pur = (vals[0], sum(vals) / k, med)
        if pur[0] >= min_abs_corr:
            puros.append((l, c, cob, pur))
    puros.sort(key=lambda t: -t[3][0])                       # estável
    return {"cs": [t[1] for t in puros], "purity": [t[3] for t in puros],
            "cs_index": [t[0] for t in puros],               # base 0
            "coverage": [t[2] for t in puros]}


def _cumsum(xs):
    s, out = 0.0, []
    for x in xs:
        s += x
        out.append(s)
    return out


def _pip(alpha, V, prior_tol):
    linhas = [alpha[l] for l in range(len(alpha)) if V[l] > prior_tol]
    p = len(alpha[0])
    if not linhas:
        return [0.0] * p
    out = []
    for j in range(p):
        prod = 1.0
        for a in linhas:
            prod *= 1.0 - a[j]
        out.append(1.0 - prod)
    return out


# ---------------------------------------------------------------- coloc.susie
def coloc_susie(fit1, fit2, p1=1e-4, p2=1e-4, p12=P12_COLOC_SUSIE):
    """coloc::coloc.susie sobre dois ajustes SuSiE com as MESMAS variantes na
    mesma ordem. Devolve [] quando algum traço não tem conjunto credível
    (o R devolve nsnps = NA). Uma linha por par (idx1, idx2) de efeitos, na
    ordem de expand.grid (idx1 varia mais rápido), com H0..H4, hit1, hit2
    (índices base 0 do maior lbf) e snp_pp_h4.
    """
    import coloc_abf as C
    if fit1["p"] != fit2["p"]:
        raise ValueError("os dois ajustes precisam das mesmas variantes")
    i1, i2 = fit1["sets"]["cs_index"], fit2["sets"]["cs_index"]
    if not i1 or not i2:
        return []
    out = []
    for j in i2:
        for i in i1:
            b1 = fit1["lbf_variable"][i]
            b2 = fit2["lbf_variable"][j]
            pp = C.combinar(b1, b2, p1, p2, p12)
            out.append({"idx1": i, "idx2": j, "pp": pp,
                        "hit1": max(range(len(b1)), key=lambda k: b1[k]),
                        "hit2": max(range(len(b2)), key=lambda k: b2[k]),
                        "snp_pp_h4": C.snp_pp_h4(b1, b2)})
    return out


# ---------------------------------------------- autodecomposição simétrica
def autodecomposicao(A):
    """(autovalores crescentes, autovetores em colunas) de A simétrica.
    Householder (tred2) + QL implícito (tql2), como no JAMA."""
    n = len(A)
    V = [list(r) for r in A]
    d = [0.0] * n
    e = [0.0] * n
    # --- tred2
    for j in range(n):
        d[j] = V[n - 1][j]
    for i in range(n - 1, 0, -1):
        scale = sum(abs(d[k]) for k in range(i))
        h = 0.0
        if scale == 0.0:
            e[i] = d[i - 1]
            for j in range(i):
                d[j] = V[i - 1][j]
                V[i][j] = 0.0
                V[j][i] = 0.0
        else:
            for k in range(i):
                d[k] /= scale
                h += d[k] * d[k]
            f = d[i - 1]
            g = math.sqrt(h)
            if f > 0:
                g = -g
            e[i] = scale * g
            h = h - f * g
            d[i - 1] = f - g
            for j in range(i):
                e[j] = 0.0
            for j in range(i):
                f = d[j]
                V[j][i] = f
                g = e[j] + V[j][j] * f
                for k in range(j + 1, i):
                    g += V[k][j] * d[k]
                    e[k] += V[k][j] * f
                e[j] = g
            f = 0.0
            for j in range(i):
                e[j] /= h
                f += e[j] * d[j]
            hh = f / (h + h)
            for j in range(i):
                e[j] -= hh * d[j]
            for j in range(i):
                f = d[j]
                g = e[j]
                for k in range(j, i):
                    V[k][j] -= (f * e[k] + g * d[k])
                d[j] = V[i - 1][j]
                V[i][j] = 0.0
        d[i] = h
    for i in range(n - 1):
        V[n - 1][i] = V[i][i]
        V[i][i] = 1.0
        h = d[i + 1]
        if h != 0.0:
            for k in range(i + 1):
                d[k] = V[k][i + 1] / h
            for j in range(i + 1):
                g = 0.0
                for k in range(i + 1):
                    g += V[k][i + 1] * V[k][j]
                for k in range(i + 1):
                    V[k][j] -= g * d[k]
        for k in range(i + 1):
            V[k][i + 1] = 0.0
    for j in range(n):
        d[j] = V[n - 1][j]
        V[n - 1][j] = 0.0
    V[n - 1][n - 1] = 1.0
    e[0] = 0.0
    # --- tql2
    for i in range(1, n):
        e[i - 1] = e[i]
    e[n - 1] = 0.0
    f = 0.0
    tst1 = 0.0
    eps = 2.0 ** -52
    for l in range(n):
        tst1 = max(tst1, abs(d[l]) + abs(e[l]))
        m = l
        while m < n:
            if abs(e[m]) <= eps * tst1:
                break
            m += 1
        if m > l:
            while True:
                g = d[l]
                p = (d[l + 1] - g) / (2.0 * e[l])
                r = math.hypot(p, 1.0)
                if p < 0:
                    r = -r
                d[l] = e[l] / (p + r)
                d[l + 1] = e[l] * (p + r)
                dl1 = d[l + 1]
                h = g - d[l]
                for i in range(l + 2, n):
                    d[i] -= h
                f += h
                p = d[m]
                c = 1.0
                c2 = c
                c3 = c
                el1 = e[l + 1]
                s = 0.0
                s2 = 0.0
                for i in range(m - 1, l - 1, -1):
                    c3 = c2
                    c2 = c
                    s2 = s
                    g = c * e[i]
                    h = c * p
                    r = math.hypot(p, e[i])
                    e[i + 1] = s * r
                    s = e[i] / r
                    c = p / r
                    p = c * d[i] - s * g
                    d[i + 1] = h + s * (c * g + s * d[i])
                    Vi = [row[i] for row in V]
                    Vi1 = [row[i + 1] for row in V]
                    for k in range(n):
                        h = Vi1[k]
                        V[k][i + 1] = s * Vi[k] + c * h
                        V[k][i] = c * Vi[k] - s * h
                p = -s * s2 * c3 * el1 * e[l] / dl1
                e[l] = s * p
                d[l] = c * p
                if not abs(e[l]) > eps * tst1:
                    break
        d[l] = d[l] + f
        e[l] = 0.0
    # ordenar crescente
    ordem = sorted(range(n), key=lambda k: d[k])
    vals = [d[k] for k in ordem]
    vecs = [[V[r][k] for k in ordem] for r in range(n)]
    return vals, vecs


# ------------------------------------------------- diagnóstico z × LD (susieR)
def _pesos_mistura(E, max_iter=50000, tol=1e-10):
    """MLE dos pesos de uma mistura com componentes fixos (o problema que o
    mixsqp resolve no kriging_rss), por EM; para quando o ganho de
    log-verossimilhança fica abaixo de `tol`."""
    K, p = len(E[0]), len(E)
    w = [1.0 / K] * K
    ll_ant = -math.inf
    for _ in range(max_iter):
        nw = [0.0] * K
        ll = 0.0
        for r in E:
            m = _dot(r, w)
            ll += math.log(m)
            for k in range(K):
                nw[k] += r[k] / m
        w = [w[k] * nw[k] / p for k in range(K)]
        if ll - ll_ant < tol:
            break
        ll_ant = ll
    return w


def _ajustar_z(z, n):
    return [math.sqrt((n - 1.0) / (x * x + n - 2.0)) * x for x in z]


def estimar_s_rss(z, autos, n, r_tol=1e-8):
    """estimate_s_rss(method = "null-mle"): λ que mede a discordância entre z
    e o LD (0 = consistente). `autos` = autodecomposicao(R)."""
    vals, vecs = autos
    dd = [0.0 if v < r_tol else v for v in vals]
    za = _ajustar_z(z, n)
    p = len(za)
    ztv = [sum(za[r] * vecs[r][k] for r in range(p)) for k in range(p)]

    def nll(s):
        tot = 0.0
        for t, dk in zip(ztv, dd):
            den = (1.0 - s) * dk + s
            tot += 0.5 * math.log(den) + 0.5 * t * t / den
        return tot
    return fmin_brent(nll, 0.0, 1.0)


def kriging_rss(z, autos, n, s, r_tol=1e-8, max_em=50000, tol_em=1e-10):
    """kriging_rss do susieR: para cada variante, z esperado a partir das
    outras (condmean), variância condicional, z padronizado da diferença e
    logLR de troca de alelo (logLR > 2 e |z| > 2 marcam suspeitas)."""
    vals, vecs = autos
    p = len(z)
    if s > 1:
        s = 0.8
    dd = [0.0 if v < r_tol else v for v in vals]
    dinv = []
    for dk in dd:
        den = (1.0 - s) * dk + s
        dinv.append(0.0 if den == 0 else 1.0 / den)
    za = _ajustar_z(z, n)
    # precisão = V diag(dinv) V'
    W = [[vecs[r][k] * dinv[k] for k in range(p)] for r in range(p)]
    P = [[_dot(W[i], vecs[j]) for j in range(p)] for i in range(p)]
    condmean, condvar = [], []
    for i in range(p):
        acc = _dot(P[i], za) - P[i][i] * za[i]
        condmean.append(-acc / P[i][i])
        condvar.append(1.0 / P[i][i])
    zsd = [(a - m) / math.sqrt(v) for a, m, v in zip(za, condmean, condvar)]
    a_min = 0.8
    mx = max(x * x for x in zsd)
    a_max = 2.0 if mx < 1 else 2.0 * math.sqrt(mx)
    npoint = math.ceil(math.log2(a_max / a_min) / math.log2(1.05))
    grade = [1.05 ** k * a_max for k in range(-npoint, 1)]

    def matriz(sinal):
        M = []
        for a, m, v in zip(za, condmean, condvar):
            sd0 = math.sqrt(v)
            x = a + sinal * m
            M.append([-0.5 * _LOG2PI - math.log(sd0 * g) - 0.5 * (x / (sd0 * g)) ** 2
                      for g in grade])
        return M
    L0 = matriz(-1.0)
    lf0 = [max(r) for r in L0]
    E0 = [[math.exp(x - f) for x in r] for r, f in zip(L0, lf0)]
    w = _pesos_mistura(E0, max_em, tol_em)
    l0 = [math.log(_dot(r, [x + 1e-15 for x in w])) + f for r, f in zip(E0, lf0)]
    L1 = matriz(1.0)
    lf1 = [max(r) for r in L1]
    l1 = [math.log(sum(math.exp(x - f) * (wk + 1e-15) for x, wk in zip(r, w))) + f
          for r, f in zip(L1, lf1)]
    return {"z": za, "condmean": condmean, "condvar": condvar,
            "z_std_diff": zsd, "logLR": [b - a for a, b in zip(l0, l1)],
            "pesos": w, "grade": grade}
