"""Aplica os critérios de S3 e S4 (PLANO.md e ADENDOS.md) às tabelas e grava resultados/resumo_fase2.json.

Só lê TSV; não simula. Escrito antes de qualquer resultado da fase 2 ser visto."""
import json
from collections import defaultdict

import numpy as np

import sim_comum as K
import s3_painel as P
import s4_n as Q
from resumo import incompletas, pareada, r4, taxa


def _h4(rs, col):
    return np.array([float(r[col] or 0) for r in rs])      # sem conjunto credível ou falha: não colocaliza


def _pareada(a, b):
    d = pareada(a, b)
    return {"dif": d["dif"], "ic": d["ic"], "so_aqui": d["so_susie"], "so_na_referencia": d["so_abf"],
            "relevante": d["relevante"]}


def _traco(rs, q):
    n = len(rs)
    com = [r for r in rs if int(r[f"n_cs{q}"]) >= 1]
    tam = [int(x) for r in com for x in r[f"tamanhos{q}"].split(",")]
    dois, falha = (sum(int(r[f"n_cs{q}"]) >= 2 for r in rs), sum(bool(r[f"falha{q}"]) for r in rs))
    d = {"falha": falha, "com_conjunto": taxa(len(com), n), "dois": taxa(dois, n), "dois_ou_falha": taxa(dois + falha, n),
         "cobre_regiao": taxa(sum(int(r[f"causal_cs{q}"]) for r in com), len(com)),
         "cobre_conjunto": taxa(sum(int(r[f"cs_com_causal{q}"]) for r in com), len(tam)),
         "tamanho_mediana": float(np.median(tam)), "tamanho_p90": float(np.percentile(tam, 90)),
         "max_conjuntos": max(int(r[f"n_cs{q}"]) for r in rs), "s_mediana": r4(np.median([float(r[f"s{q}"]) for r in rs]))}
    # limites sem arredondar
    d["cobertura_ok"] = all(K.ic(d[c]["x"], d[c]["n"])[0] >= 0.90 for c in ("cobre_regiao", "cobre_conjunto"))
    d["falso_ok"] = K.ic(dois + falha, n)[1] <= 0.05
    s2 = [float(r[f"s{q}"]) for r in rs if int(r[f"n_cs{q}"]) >= 2]
    s1 = [float(r[f"s{q}"]) for r in rs if int(r[f"n_cs{q}"]) < 2]
    if min(len(s1), len(s2)) >= 10:
        maior = sum((x > y) + 0.5 * (x == y) for x in s2 for y in s1) / (len(s1) * len(s2))
        d["diagnostico"] = {"s_com_falso": r4(np.median(s2)), "s_sem": r4(np.median(s1)), "prob_maior": r4(maior)}
    return d


def s3():
    g = defaultdict(list)
    for r in K.ler_tsv(K.RESULTADOS / "s3_painel.tsv"):
        g[int(r["hip"]), int(r["faixa"]), int(r["cfg"]), int(r["painel"])].append(r)
    falta = incompletas({k: len(v) for k, v in g.items()}, {(*c, p): 650 for c in P.CELULAS for p in P.PAINEIS})
    cel = []
    for (h, f, c, p), rs in g.items():
        ref = g[h, f, c, 0]
        assert [r["rep"] for r in rs] == [r["rep"] for r in ref]
        su, su0, ab = _h4(rs, "susie_h4"), _h4(ref, "susie_h4"), _h4(rs, "abf_h4")
        n = len(rs)
        d = {"hip": h, "cfg": c, "l1": P.LAMS[c][0], "l2": P.LAMS[c][1], "painel": p, "n": n,
             "tracos": {q: _traco(rs, q) for q in "12"},
             "susie": {"p80": taxa((su > .8).sum(), n), "p90": taxa((su > .9).sum(), n)},
             "abf": {"p80": taxa((ab > .8).sum(), n), "p90": taxa((ab > .9).sum(), n)},
             "contra_verdadeira": {"p80": _pareada(su > .8, su0 > .8), "muda_classe": taxa(((su > .8) != (su0 > .8)).sum(), n),
                                   "delta_abs_mediana": r4(np.median(abs(su - su0))),
                                   "delta_abs_p95": r4(np.percentile(abs(su - su0), 95))}}
        for q in "12":
            a, b = ([int(r[f"n_cs{q}"]) >= 2 or bool(r[f"falha{q}"]) for r in x] for x in (rs, ref))
            d["tracos"][q]["falso_contra_verdadeira"] = _pareada(a, b)
        cel.append(d)
    crit = {}
    for p in P.PAINEIS:
        t = [(c, q, x) for c in cel if c["painel"] == p for q, x in c["tracos"].items()]
        fc = [[c["hip"], c["cfg"], q] for c, q, x in t if not x["cobertura_ok"]]
        ff = [[c["hip"], c["cfg"], q] for c, q, x in t if not x["falso_ok"]]
        crit[p] = {"julgadas": len(t), "falham_cobertura": fc, "falham_falso_sinal": ff,
                   "adequada": None if falta else not fc and not ff}
    return {"incompletas": falta, "criterio": crit, "celulas": cel}


def s4():
    g = defaultdict(list)
    for r in K.ler_tsv(K.RESULTADOS / "s4_n.tsv"):
        g[int(r["hip"]), int(r["faixa"]), int(r["cfg"])].append(r)
    falta = incompletas({k: len(v) for k, v in g.items()}, dict.fromkeys(Q.CELULAS, 650))
    out = []
    for (h, _, c), rs in g.items():
        n = len(rs)
        for met, variantes in (("susie", Q.SUSIE), ("abf", Q.ABF)):
            certo = _h4(rs, f"{met}_certo_h4")
            for v in variantes:
                if v == "certo":
                    continue
                x = _h4(rs, f"{met}_{v}_h4")
                m = taxa(((x > .8) != (certo > .8)).sum(), n)
                out.append({"hip": h, "cfg": c, "l1": Q.LAMS[c][0], "l2": Q.LAMS[c][1], "metodo": met, "n_errado": v,
                            "extra": c == 2, "certo_80": taxa((certo > .8).sum(), n), "errado_80": taxa((x > .8).sum(), n),
                            "muda": m, "sobe": int(((x > .8) & (certo <= .8)).sum()),
                            "cai": int(((x <= .8) & (certo > .8)).sum()), "relevante": m["x"] / n > 0.05,
                            "ic_contem_5": K.ic(m["x"], n)[0] <= 0.05 <= K.ic(m["x"], n)[1],
                            "delta_mediana": r4(np.median(x - certo)), "delta_abs_p95": r4(np.percentile(abs(x - certo), 95)),
                            "delta_abs_max": float(abs(x - certo).max())})
    controle = [x for x in out if x["n_errado"] == "gwas_ef_05"]
    return {"incompletas": falta, "falhas": sum(bool(r["falha"]) for rs in g.values() for r in rs),
            "controle_delta_max": max(x["delta_abs_max"] for x in controle),
            "celulas": [x for x in out if x["n_errado"] != "gwas_ef_05"]}


def conferencias():
    puro, o = K.ler_tsv(K.RESULTADOS / "s3_lib_pura.tsv"), K.ler_tsv(K.RESULTADOS / "oraculo_r_fase2.tsv")
    return {"lib_pura": {"n": len(puro), "mesmos_cs": sum(int(r["cs_iguais"]) for r in puro),
                         "delta_max": max(abs(float(r["susie_h4"] or 0) - float(r["susie_h4_atalho"] or 0)) for r in puro)},
            "oraculo_r": {k: {"n": len(x), "conferem": sum(int(r["confere"]) for r in x),
                              "delta_max": max((float(r["delta"]) for r in x if r["delta"] != "nan"), default=None),
                              "divergem": [r for r in x if r["confere"] != "1"]}
                          for k, x in (("s3", [r for r in o if r["caso"].startswith("s3")]),
                                       ("s4", [r for r in o if r["caso"].startswith("s4") and r["metodo"] == "susie"]),
                                       ("s4_abf", [r for r in o if r["metodo"] != "susie"]))}}


if __name__ == "__main__":
    res = {"rotulo": "simulação de métodos", "s3": s3(), "s4": s4(), "conferencias": conferencias()}
    (K.RESULTADOS / "resumo_fase2.json").write_text(json.dumps(res, indent=1, ensure_ascii=False) + "\n", encoding="utf-8")
    print("resumo_fase2.json gravado")
