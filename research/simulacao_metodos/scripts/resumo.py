"""Aplica os critérios do PLANO.md às tabelas de resultados/ e grava resultados/resumo.json.

Só lê TSV; não simula. Escrito antes de qualquer resultado da fase 1 ser visto."""
import json
import math
from collections import defaultdict

import numpy as np

import sim_comum as K
import s2_abf
import s2_prior
from s2_susie import CELULAS, CONFIG

FAIXA = [f[0] for f in K.FAIXAS]
TODOS = (1e-5, 5e-6, 1e-6)
SUF = {1e-5: "1e5", 5e-6: "5e6", 1e-6: "1e6"}


def incompletas(feito, esperado):
    """Células com número de regiões diferente do plano: [chave, feitas, esperadas]. Critério nelas não é julgado."""
    return [[*map(str, k), feito.get(k, 0), n] for k, n in esperado.items() if feito.get(k, 0) != n]


def r4(x):
    return round(float(x), 4)


def taxa(x, n):
    lo, hi = K.ic(int(x), int(n))
    return {"x": int(x), "n": int(n), "taxa": r4(x / n), "ic": [r4(lo), r4(hi)]}


def pareada(a, b):
    """Diferença de proporções pareadas a − b, com IC 95% de Wald para dados pareados."""
    a, b = np.asarray(a, bool), np.asarray(b, bool)
    n, so_a, so_b = len(a), int((a & ~b).sum()), int((b & ~a).sum())
    d = (so_a - so_b) / n
    ep = math.sqrt(so_a + so_b - (so_a - so_b) ** 2 / n) / n
    return {"dif": r4(d), "ic": [r4(d - 1.96 * ep), r4(d + 1.96 * ep)], "so_susie": so_a, "so_abf": so_b,
            "relevante": bool(abs(d) >= 0.05 and abs(d) > 1.96 * ep)}


def criterio1(celulas):
    """celulas: [{faixa, ..., taxa90}]. Vale para r² 0, 0,2 e 0,5; as outras faixas só são descritas."""
    dentro = [c for c in celulas if c["faixa"] in ("0", "0.2", "0.5")]
    falhas = [c for c in dentro if c["p90"]["ic"][1] > 0.05]
    por = {}
    for f in FAIXA:
        g = [c for c in celulas if c["faixa"] == f]
        por[f] = {"celulas": len(g), "acima_de_5": sum(c["p90"]["ic"][1] > 0.05 for c in g),
                  "p90_min": min(c["p90"]["taxa"] for c in g), "p90_max": max(c["p90"]["taxa"] for c in g),
                  "p80_max": max(c["p80"]["taxa"] for c in g),
                  "pior": max(g, key=lambda c: c["p90"]["x"] / c["p90"]["n"])}
    return {"celulas": len(dentro), "falhas": len(falhas), "calibrado": not falhas,
            "lista_falhas": sorted(falhas, key=lambda c: -c["p90"]["taxa"]), "por_faixa": por}


def grade():
    out = {"H0": [], "H1_H2": {}, "criterio1": {}, "poder": {}, "criterio2": {}}
    t = K.ler_tsv(K.RESULTADOS / "s2_abf_grade.tsv")
    out["incompletas"] = incompletas({(*(int(r[c]) for c in s2_abf.CHAVE), float(r["p12"])): int(r["n"]) for r in t},
                                     {(*c, p): 2000 for c in s2_abf.celulas() for p in TODOS})
    for p12 in TODOS:
        g = [r for r in t if float(r["p12"]) == p12]

        def cel(r):
            return {"faixa": FAIXA[int(r["faixa"])] if r["hip"] == "3" else None, "l1": float(r["lambda1"]),
                    "l2": float(r["lambda2"]), "n2": int(r["n2"]), "p80":
                    taxa(int(r["x80"]), int(r["n"])), "p90": taxa(int(r["x90"]), int(r["n"])),
                    "media_h4": r4(r["media_h4"]), "media_h3": r4(r["media_h3"])}
        s = SUF[p12]
        out["criterio1"][s] = criterio1([cel(r) for r in g if r["hip"] == "3"])
        out["poder"][s] = pod = [cel(r) for r in g if r["hip"] == "4"]
        out["criterio2"][s] = {"celulas": len(pod), "adequadas": sum(c["p80"]["ic"][0] >= 0.8 for c in pod),
                               "lista": [[c["l1"], c["l2"], c["n2"]] for c in pod if c["p80"]["ic"][0] >= 0.8]}
        out["H1_H2"][s] = {h: {"p80_max": max(int(r["x80"]) / int(r["n"]) for r in g if r["hip"] == h)}
                           for h in ("1", "2")}
        out["H0"] += [{"p12": s, **cel(r)} for r in g if r["hip"] == "0"]
        if out["incompletas"]:
            out["criterio1"][s]["calibrado"] = None
    out["curva_mistura"] = {s: curva_mistura_abf(t, p) for p, s in SUF.items()}
    return out


def _curva(n4, s4, n3, s3):
    """Faixas de PP.H4 com H3 e H4 no mesmo peso total: (média prevista, fração H4)."""
    n4, s4, n3, s3 = (np.asarray(x, float) for x in (n4, s4, n3, s3))
    w4, w3 = 1 / n4.sum(), 1 / n3.sum()
    tot = w4 * n4 + w3 * n3
    return [{"faixa": k, "previsto": r4((w4 * s4[k] + w3 * s3[k]) / tot[k]), "observado": r4(w4 * n4[k] / tot[k]),
             "n_h3": int(n3[k]), "n_h4": int(n4[k])} for k in range(10) if tot[k] > 0]


def curva_mistura_abf(t, p12):
    ac = {h: [np.zeros(10), np.zeros(10)] for h in "34"}
    for r in t:
        if float(r["p12"]) == p12 and r["hip"] in ac:
            ac[r["hip"]][0] += np.array([float(x) for x in r["bins_n"].split(",")])
            ac[r["hip"]][1] += np.array([float(x) for x in r["bins_soma"].split(",")])
    return _curva(*ac["4"], *ac["3"])


def prior():
    """Critério 3: curva sob o prior. metodo = p12 usado no cálculo; verdade = p12 que gera a mistura."""
    n, s, tot, soma = (defaultdict(lambda: np.zeros(10)), defaultdict(lambda: np.zeros(10)), defaultdict(int),
                       defaultdict(lambda: np.zeros(5)))
    for r in K.ler_tsv(K.RESULTADOS / "s2_prior.tsv"):
        k = int(r["n2"]), float(r["p12"]), int(r["hip"])
        n[k] += np.array([float(x) for x in r["bins_n"].split(",")])
        s[k] += np.array([float(x) for x in r["bins_soma"].split(",")])
        soma[k] += np.array([float(x) for x in r["soma_pp"].split(",")])
        tot[k] += int(r["n"])
    falta = incompletas(tot, {(n2, p, h): s2_prior.REGIOES[h] for n2 in K.N2 for p in TODOS for h in range(5)})
    if falta:
        return {"incompletas": falta}
    out = {}
    for n2 in K.N2:
        for met in TODOS:
            for ver in TODOS:
                pi = K.pi_priori(388, ver)
                w = [pi[h] / tot[n2, met, h] for h in range(5)]
                A, vA = w[4] * n[n2, met, 4], w[4] ** 2 * n[n2, met, 4]
                B = sum(w[h] * n[n2, met, h] for h in range(4))
                vB = sum(w[h] ** 2 * n[n2, met, h] for h in range(4))
                prev = sum(w[h] * s[n2, met, h] for h in range(5))
                bins = []
                for b in range(10):
                    T = A[b] + B[b]
                    if T == 0:
                        continue
                    ep = math.sqrt(B[b] ** 2 * vA[b] + A[b] ** 2 * vB[b]) / T ** 2
                    d = A[b] / T - prev[b] / T
                    bins.append({"faixa": b, "previsto": r4(prev[b] / T), "observado": r4(A[b] / T),
                                 "meia_ic": r4(1.96 * ep), "dif": d, "precisa": bool(1.96 * ep <= 0.05),
                                 "n": int(sum(n[n2, met, h][b] for h in range(5)))})
                prec = [b for b in bins if b["precisa"]]
                out[f"{n2}|metodo={SUF[met]}|verdade={SUF[ver]}"] = {
                    "bins": bins, "precisas": len(prec), "inconclusivas": len(bins) - len(prec),
                    "maior_dif": r4(max(abs(b["dif"]) for b in prec)) if prec else None,
                    "calibrado": bool(prec) and all(abs(b["dif"]) <= 0.05 for b in prec),
                    "media_pp": [r4(sum(w[h] * soma[n2, met, h][k] for h in range(5))) for k in range(5)],
                    "pi": [r4(x) for x in pi]}
                for b in bins:                 # arredonda só depois de aplicar o critério
                    b["dif"] = r4(b["dif"])
    return out


def susie():
    cel = defaultdict(list)
    for r in K.ler_tsv(K.RESULTADOS / "s2_susie.tsv"):
        cel[int(r["hip"]), int(r["faixa"]), int(r["cfg"])].append(r)
    falta = incompletas({k: len(v) for k, v in cel.items()}, dict.fromkeys(CELULAS, 650))
    linhas, erros = [], 0
    for (h, f, g), rs in cel.items():
        l1, l2, k = CONFIG[g]
        n = len(rs)
        erros += sum(bool(r["erro"]) for r in rs)
        d = {"hip": h, "faixa": FAIXA[f] if h == 3 else None, "cfg": g, "l1": l1 if h else 0.0, "l2": l2 if h else 0.0,
             "n2": K.N2[k], "n": n,
             "cs1": taxa(sum(int(r["n_cs1"] or 0) >= 1 for r in rs), n),
             "cs2": taxa(sum(int(r["n_cs2"] or 0) >= 1 for r in rs), n),
             "dois_cs1": taxa(sum(int(r["n_cs1"] or 0) >= 2 for r in rs), n),
             "dois_cs2": taxa(sum(int(r["n_cs2"] or 0) >= 2 for r in rs), n),
             "ambos_cs": taxa(sum(int(r["n_cs1"] or 0) >= 1 and int(r["n_cs2"] or 0) >= 1 for r in rs), n)}
        for q in "12":
            com = [r for r in rs if int(r["n_cs" + q] or 0) >= 1]
            d["cobre" + q] = taxa(sum(int(r["causal_cs" + q]) for r in com), len(com)) if com and h else None
        for s in SUF.values():
            su = np.array([float(r[f"susie_h4_{s}"] or 0) for r in rs])
            ab = np.array([float(r[f"abf_h4_{s}"]) for r in rs])
            d[s] = {"susie": {"p80": taxa((su > .8).sum(), n), "p90": taxa((su > .9).sum(), n)},
                    "abf": {"p80": taxa((ab > .8).sum(), n), "p90": taxa((ab > .9).sum(), n)},
                    "pareada_80": pareada(su > .8, ab > .8)}
        linhas.append(d)

    def crit(met, s):
        r = criterio1([{"faixa": c["faixa"], "l1": c["l1"], "l2": c["l2"], "n2": c["n2"], **c[s][met]}
                       for c in linhas if c["hip"] == 3])
        return {**r, "calibrado": None} if falta else r
    curva = {}
    for met, s in (("susie", "5e6"), ("abf", "5e6")):
        ac = {3: [np.zeros(10), np.zeros(10)], 4: [np.zeros(10), np.zeros(10)]}
        for (h, _, _), rs in cel.items():
            if h in ac:
                x = np.array([float(r[f"{met}_h4_{s}"]) for r in rs if r["susie_h4_" + s] != ""])
                b = np.clip((x * 10).astype(int), 0, 9)
                ac[h][0] += np.bincount(b, minlength=10)
                ac[h][1] += np.bincount(b, x, 10)
        curva[met] = _curva(*ac[4], *ac[3])
    return {"incompletas": falta, "celulas": linhas, "erros": erros, "criterio1": {f"{m}_{s}": crit(m, s) for m in ("susie", "abf")
                                                            for s in SUF.values()},
            "relevantes": {s: [[c["hip"], c["faixa"], c["cfg"]] for c in linhas if c[s]["pareada_80"]["relevante"]]
                           for s in SUF.values()}, "curva_mistura_com_cs": curva}


def conferencias():
    a = {tuple(r[c] for c in ("hip", "faixa", "cfg", "rep")): r for r in K.ler_tsv(K.RESULTADOS / "s2_susie.tsv")}
    puro = K.ler_tsv(K.RESULTADOS / "s2_susie_lib_pura.tsv")
    dmax, cs = 0.0, 0
    for r in puro:
        m = a[tuple(r[c] for c in ("hip", "faixa", "cfg", "rep"))]
        for c in r:
            if c.startswith("susie_h") and (r[c] or m[c]):
                dmax = max(dmax, abs(float(r[c]) - float(m[c])))
        cs += int(r["cs_iguais"])              # comparados variante a variante em s2_susie.repeticao_lib
    o = K.ler_tsv(K.RESULTADOS / "oraculo_r.tsv")
    return {"lib_pura": {"n": len(puro), "delta_max": dmax, "mesmos_cs": cs},
            "oraculo_r": {"n": len(o), "conferem": sum(int(r["confere"]) for r in o),
                          "delta_abf_max": max(float(r["delta_abf"]) for r in o),
                          "delta_susie_max": max((float(r["delta_susie"]) for r in o if r["delta_susie"] != "nan"),
                                                 default=None),
                          "divergem": [r for r in o if r["confere"] != "1"]}}


def desvio_susie():
    out = []
    g = defaultdict(list)
    for r in K.ler_tsv(K.RESULTADOS / "s1_desvio_susie.tsv"):
        g[r["hip"], r["cfg"]].append(r)
    for (h, c), rs in g.items():
        a = np.array([float(r["h4_certo"] or 0) for r in rs])
        b = np.array([float(r["h4_e"] or 0) for r in rs])
        out.append({"hip": int(h), "cfg": int(c), "n": len(rs), "fora_001": taxa((abs(a - b) > .01).sum(), len(rs)),
                    "delta_mediana": r4(np.median(b - a)), "delta_abs_max": r4(abs(b - a).max()),
                    "certo_80": taxa((a > .8).sum(), len(rs)), "mut_80": taxa((b > .8).sum(), len(rs)),
                    "causal_descartada": sum(int(r["causal_descartada"]) for r in rs)})
    return out


if __name__ == "__main__":
    res = {"rotulo": "simulação de métodos", "abf_grade": grade(), "abf_prior": prior(), "susie": susie(),
           "conferencias": conferencias(), "desvio_susie_e": desvio_susie()}
    (K.RESULTADOS / "resumo.json").write_text(json.dumps(res, indent=1, ensure_ascii=False) + "\n", encoding="utf-8")
    print("resumo.json gravado")
