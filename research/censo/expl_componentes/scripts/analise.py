#!/usr/bin/env python3
"""Censo, Trilho B, exploração 1 — de onde vem o sinal dos componentes up e down.

Uso: .venv/bin/python -I research/censo/expl_componentes/scripts/analise.py
Regras: ../PLANO.md (commit 4cfeb1a, antes de qualquer cálculo). Só arquivos versionados.
As funções de mapeamento, expressão, z, escore, Welch e MQO são as dos scripts dos PRs 2
e 3b, importadas sem alteração (sha256 fixado). Tudo aqui é `hipotese`.
"""
import hashlib
import importlib.util
import json
import sys
from pathlib import Path

import numpy as np
from scipy import optimize, stats

BASE = Path(__file__).resolve().parents[1]
CENSO = BASE.parent
RES = BASE / "resultados"
PLANO = BASE / "PLANO.md"
SCRIPT_B = CENSO / "GSE214373" / "scripts" / "analise.py"
SCRIPT_S = CENSO / "GSE214374" / "scripts" / "analise.py"
RES_B = CENSO / "GSE214373" / "resultados" / "resultados.json"
RES_S = CENSO / "GSE214374" / "resultados" / "resultados.json"
CONTAGENS_B = CENSO / "GSE214373" / "dados" / "GSE214373_raw_counts.csv.gz"
PSEUDOBULK_S = CENSO / "GSE214374" / "dados" / "GSE214374_pseudobulk_contagens.tsv.gz"

SHA = {
    PLANO: "5d0fb1c85f21bbabe621baff24b51954d7e3c0774cc66d34a7d721d08c6c6c8c",
    SCRIPT_B: "0f463af03047a001d93f89a2d8862f40cae32db4ce1fdb034c48ec5f877dcbd7",
    SCRIPT_S: "9679f3b8ecf37526b19cf68f6aa26085b31189bc89e5de234f970d9a49fd0f5e",
    # Emenda B: as duas matrizes de contagem (os scripts dos PRs 2 e 3b não as conferem)
    CONTAGENS_B: "b9ad74df2099d27701fdb3cfdc9f6615fa6010c0c48805901fe3d8cae04a1b76",
    PSEUDOBULK_S: "b9818457a10ca83c73012e43435849a9ce599520ce40537f92aad299d355abb2",
}

DOADOR_Q1 = "53846"        # plano, Q1(b)
DOADOR_Q4 = "56093"        # plano, Q4
TOL = 1e-9
MARCADORES = {             # plano: cinco genes canônicos por tipo, fixados antes de qualquer cálculo
    "neuronio": ["SNAP25", "SYT1", "RBFOX3", "SLC17A7", "GAD1"],
    "astrocito": ["GFAP", "AQP4", "SLC1A2", "ALDH1L1", "GJA1"],
    "microglia": ["P2RY12", "CX3CR1", "CSF1R", "C1QA", "AIF1"],
    "oligodendrocito": ["MBP", "PLP1", "MOG", "MOBP", "MAG"],
}
MIN_MARCADORES = 3


def sha256(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def _carrega(nome, caminho):
    spec = importlib.util.spec_from_file_location(nome, caminho)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def confere_hashes():
    for p, esperado in SHA.items():
        if sha256(p) != esperado:
            sys.exit(f"sha256 não confere: {p}")


class Parada(SystemExit):
    """Condição de parada do plano."""


# ---------------- conjuntos ----------------
def conjunto_b(pr2):
    """Bulk GSE214373: contagens, ordem dos doadores e grupo, como no analisa() do PR 2."""
    amostras = pr2.le_metadados()
    ids, cab, cont = pr2.le_matriz(pr2.CONTAGENS)
    amostras.sort(key=lambda a: (a["condition"] != "sCJD", a["coluna"]))
    ordem = [cab.index(a["coluna"]) for a in amostras]
    doadores = [a["coluna"] for a in amostras]
    grupo = np.array([a["condition"] == "sCJD" for a in amostras])
    return {"nome": "B", "ids": ids, "cont": cont, "ordem": ordem, "doadores": doadores, "grupo": grupo}


def conjunto_s(pr3b):
    """Pseudobulk GSE214374, só post-mortem, como no analisa() do PR 3b."""
    man = pr3b.le_manifesto()
    ids, _, doadores, cont = pr3b.le_pseudobulk()
    pm = [d for d in doadores if man[d]["post_mortem"]]
    pm.sort(key=lambda d: (not man[d]["sCJD"], d))
    col = {d: i for i, d in enumerate(doadores)}
    grupo = np.array([man[d]["sCJD"] for d in pm])
    return {"nome": "S", "ids": ids, "cont": cont, "ordem": [col[d] for d in pm], "doadores": pm,
            "grupo": grupo}


def componentes(pr2, c, gi, assin):
    """up, down e escore por doador, pela mesma rota dos PRs 2 e 3b."""
    info = {r["gene"]: r for r in assin}
    genes = [r["gene"] for r in assin]
    mapa = pr2.mapeia(genes, c["ids"], gi)
    pres = [g for g in genes if mapa[g]["status"] == "presente"]
    expr, _ = pr2.expressao(c["cont"], mapa, pres, c["ordem"])
    var0 = expr.std(axis=1, ddof=1) == 0
    usados = [g for g, v in zip(pres, var0) if not v]
    z = pr2.zscore(expr[~var0])
    up = np.array([info[g]["direcao"] == "up" for g in usados])
    down = ~up
    return {"up": z[up].mean(axis=0), "down": z[down].mean(axis=0), "escore": pr2.escore(z, up, down)}


def confere_reproducao(c, comp, res):
    """Parada do plano: os componentes e escores têm de bater com os resultados.json."""
    for k, d in enumerate(c["doadores"]):
        g = res["componentes_por_doador"][d]
        e = res["escores"][d] if isinstance(res["escores"], dict) else None
        ok = abs(comp["up"][k] - g["media_z_up"]) < TOL and abs(comp["down"][k] - g["media_z_down"]) < TOL
        if e is not None:
            ok = ok and abs(comp["escore"][k] - e) < TOL
        if not ok:
            raise Parada(f"conjunto {c['nome']}: componentes de {d} não reproduzem o resultados.json")


def proxies(pr2, c, gi, genes_assinatura):
    """Proxy por tipo celular = média dos z de log2(CPM+1) dos marcadores restantes."""
    out, registro = {}, {}
    for tipo, marc in MARCADORES.items():
        mapa = pr2.mapeia(marc, c["ids"], gi)
        fora = {g: "na_assinatura" for g in marc if g in genes_assinatura}
        fora.update({g: "ausente" for g in marc if g not in fora and mapa[g]["status"] == "ausente"})
        resta = [g for g in marc if g not in fora]
        if resta:
            expr, _ = pr2.expressao(c["cont"], mapa, resta, c["ordem"])
            var0 = expr.std(axis=1, ddof=1) == 0
            fora.update({g: "variancia_zero" for g, v in zip(resta, var0) if v})
            resta = [g for g, v in zip(resta, var0) if not v]
            expr = expr[~var0]
        registro[tipo] = {"usados": resta, "fora": fora,
                          "calculado": len(resta) >= MIN_MARCADORES}
        if len(resta) >= MIN_MARCADORES:
            out[tipo] = pr2.zscore(expr).mean(axis=0)
    return out, registro


# ---------------- perguntas ----------------
def welch_dict(pr2, x, grupo):
    w = pr2.welch(x[grupo], x[~grupo])
    return {k: w[k] for k in ("diff", "ic_inf", "ic_sup", "p")}


def q1(pr2, c, comp):
    g = c["grupo"]
    out = {}
    for k in ("escore", "up", "down"):
        x = comp[k]
        todos = welch_dict(pr2, x, g)
        loo = {}
        for i, d in enumerate(c["doadores"]):
            m = np.ones(len(x), bool)
            m[i] = False
            loo[d] = welch_dict(pr2, x[m], g[m])
        sem = loo.get(DOADOR_Q1)
        out[k] = {"todos": todos, "sem_" + DOADOR_Q1: sem,
                  "loo_ic_sup_min": min(v["ic_sup"] for v in loo.values()),
                  "loo_ic_sup_max": max(v["ic_sup"] for v in loo.values()),
                  "loo_diff_min": min(v["diff"] for v in loo.values()),
                  "loo_diff_max": max(v["diff"] for v in loo.values()),
                  "loo_ic_inf_min": min(v["ic_inf"] for v in loo.values()),
                  "loo_ic_inf_max": max(v["ic_inf"] for v in loo.values()),
                  "loo": loo}
    # Emenda C: MDE (poder 80%, α 0,05 bilateral) em d de Cohen, com o n real de doadores
    n1, n0 = int(g.sum()), int((~g).sum())
    out["mde_dp"] = {"todos": pr2.mde(n1, n0),
                     "sem_um_scjd": pr2.mde(n1 - 1, n0), "sem_um_controle": pr2.mde(n1, n0 - 1)}
    return out


def mqo_grupo(y, grupo, covs):
    """Emenda A: as mesmas fórmulas de `ols_grupo` do PR 2 (coeficiente, IC 95%, p), sem o MDE.

    `ols_grupo` sempre calcula o MDE do coeficiente, e esse cálculo falha (brentq recebe NaN
    em 6 DP) nos desenhos 5 × 9 e 10 × 10 sem covariável. O MDE não é saída do plano.
    """
    X = np.column_stack([np.ones(len(y)), grupo] + covs)
    beta, *_ = np.linalg.lstsq(X, y, rcond=None)
    res = y - X @ beta
    gl = len(y) - X.shape[1]
    s2 = res @ res / gl
    se = float(np.sqrt((s2 * np.linalg.inv(X.T @ X))[1, 1]))
    tc = stats.t.ppf(0.975, gl)
    t = beta[1] / se
    return {"coef": float(beta[1]), "ic_inf": float(beta[1] - tc * se),
            "ic_sup": float(beta[1] + tc * se), "p": float(2 * stats.t.sf(abs(t), gl)), "gl": gl}


def mde_coef(X, col=1, alpha=0.05, poder=0.80):
    """Emenda C: MDE do coeficiente `col` do MQO, em DP residual (poder 80%, α bilateral).

    Mesma fórmula de `mde_coef_ols` do PR 2 (t não central, gl = n − p,
    ncp = δ / sqrt([(X'X)⁻¹]_cc)). O limite superior da busca começa em 1 DP e dobra até
    o poder passar de 80%, em vez do limite fixo de 6 DP, em que o `nct` devolve NaN.
    Depende só do desenho, não da resposta.
    """
    gl = X.shape[0] - X.shape[1]
    c = float(np.linalg.inv(X.T @ X)[col, col])
    tc = stats.t.ppf(1 - alpha / 2, gl)

    def falta(d):
        ncp = d / np.sqrt(c)
        return stats.nct.sf(tc, gl, ncp) + stats.nct.cdf(-tc, gl, ncp) - poder

    sup = 1.0
    while falta(sup) < 0:
        sup *= 2
    return float(optimize.brentq(falta, 1e-6, sup))


def ajuste(y, grupo, cov):
    """Coeficiente de grupo antes e depois do ajuste por uma covariável padronizada."""
    covp = (cov - cov.mean()) / cov.std(ddof=1)
    a = mqo_grupo(y, grupo.astype(float), [])
    d = mqo_grupo(y, grupo.astype(float), [covp])
    razao = d["coef"] / a["coef"]
    um = np.ones(len(y))
    g = grupo.astype(float)
    a["mde_dp_residual"] = mde_coef(np.column_stack([um, g]))            # emenda C
    d["mde_dp_residual"] = mde_coef(np.column_stack([um, g, covp]))
    return {"antes": a, "depois": d, "razao_depois_antes": razao,
            "nao_se_separa": bool(razao <= 0.5)}     # regra de leitura do plano


def ic_mde_corr(r, n, spearman_=False, alpha=0.05, poder=0.80):
    """Emenda D: IC 95% por Fisher z e MDE (|r| detectável, poder 80%, α bilateral).

    EP = sqrt(1/(n − 3)) para Pearson e sqrt(1,06/(n − 3)) para Spearman (Fieller,
    Hartley e Pearson, 1957). O MDE usa o mesmo EP: tanh((z_{1−α/2} + z_poder) × EP).
    """
    ep = np.sqrt((1.06 if spearman_ else 1.0) / (n - 3))
    zc = stats.norm.ppf(1 - alpha / 2)
    z = np.arctanh(r)
    return {"ic_inf": float(np.tanh(z - zc * ep)), "ic_sup": float(np.tanh(z + zc * ep)),
            "mde_r": float(np.tanh((zc + stats.norm.ppf(poder)) * ep))}


def spearman(x, y):
    r = stats.spearmanr(x, y)
    out = {"rho": float(r.statistic), "p_descritivo": float(r.pvalue), "n": len(x)}
    out.update(ic_mde_corr(out["rho"], len(x), spearman_=True))      # emenda D
    return out


def q2(pr2, c, comp):
    cx = (c["cont"][:, c["ordem"]] > 0).sum(axis=0).astype(float)
    return {"complexidade_por_doador": dict(zip(c["doadores"], map(int, cx))),
            "spearman_down_complexidade": spearman(comp["down"], cx),
            "mqo_down": ajuste(comp["down"], c["grupo"], cx)}


def q3(pr2, c, comp, prox, registro):
    if not prox:
        return {"avaliavel": False, "marcadores": registro}
    out = {"avaliavel": True, "marcadores": registro,
           "spearman_down_proxy": {t: spearman(comp["down"], v) for t, v in prox.items()},
           "proxy_por_doador": {t: dict(zip(c["doadores"], map(float, v))) for t, v in prox.items()}}
    out["mqo_down_neuronio"] = (ajuste(comp["down"], c["grupo"], prox["neuronio"])
                                if "neuronio" in prox else None)
    return out


def _corrs(a, b):
    pe = float(np.corrcoef(a, b)[0, 1])
    sp = float(stats.spearmanr(a, b).statistic)
    n = len(a)
    return {"pearson": pe, "spearman": sp,
            "pearson_ic_mde": ic_mde_corr(pe, n), "spearman_ic_mde": ic_mde_corr(sp, n, True)}  # emenda D


def q4(cb, compb, cs, comps):
    comum = [d for d in cs["doadores"] if d in cb["doadores"]]
    ib = [cb["doadores"].index(d) for d in comum]
    is_ = [cs["doadores"].index(d) for d in comum]
    out = {"n": len(comum), "doadores": comum}
    for k in ("up", "down", "escore"):
        a, b = compb[k][ib], comps[k][is_]
        m = np.array([d != DOADOR_Q4 for d in comum])
        out[k] = {"todos": _corrs(a, b), "sem_" + DOADOR_Q4: _corrs(a[m], b[m]),
                  "bulk": dict(zip(comum, map(float, a))), "snrna": dict(zip(comum, map(float, b)))}
    # Emenda C (extensão não pré-especificada, depois dos resultados): mudança do Pearson
    # bulk × núcleos ao retirar cada doador, nos dois componentes
    for k in ("up", "down"):
        a, b = compb[k][ib], comps[k][is_]
        base = float(np.corrcoef(a, b)[0, 1])
        delta = {}
        for i, d in enumerate(comum):
            m = np.arange(len(comum)) != i
            delta[d] = float(np.corrcoef(a[m], b[m])[0, 1]) - base
        out[k]["retira_um_delta_pearson"] = delta
    return out


def analisa():
    confere_hashes()
    pr3b = _carrega("censo_expl1_pr3b", SCRIPT_S)        # confere os próprios sha256 ao importar
    pr2 = pr3b.pr2
    gi = pr2.le_gene_info()
    assin = pr2.le_assinatura()
    genes_assin = {r["gene"] for r in assin}
    res_b = json.loads(RES_B.read_text(encoding="utf-8"))
    res_s = json.loads(RES_S.read_text(encoding="utf-8"))

    out = {"plano_sha256": sha256(PLANO), "script_pr3b_sha256": sha256(SCRIPT_S)}
    cjs, comps = {}, {}
    for c, res in ((conjunto_b(pr2), res_b), (conjunto_s(pr3b), res_s)):
        comp = componentes(pr2, c, gi, assin)
        confere_reproducao(c, comp, res)
        prox, reg = proxies(pr2, c, gi, genes_assin)
        out[c["nome"]] = {"n_sCJD": int(c["grupo"].sum()), "n_controle": int((~c["grupo"]).sum()),
                          "doadores": c["doadores"],
                          "q1": q1(pr2, c, comp), "q2": q2(pr2, c, comp),
                          "q3": q3(pr2, c, comp, prox, reg)}
        cjs[c["nome"]], comps[c["nome"]] = c, comp
    out["q4"] = q4(cjs["B"], comps["B"], cjs["S"], comps["S"])
    return out


def main():
    RES.mkdir(exist_ok=True)
    out = analisa()
    (RES / "resultados.json").write_text(json.dumps(out, indent=1, ensure_ascii=False) + "\n",
                                         encoding="utf-8")
    print("ok")


if __name__ == "__main__":
    main()
