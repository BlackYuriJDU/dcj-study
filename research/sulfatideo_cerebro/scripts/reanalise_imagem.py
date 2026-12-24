#!/usr/bin/env python3
"""Refaz, só com os arquivos versionados em `dados/`, os efeitos na líder (H8a), as colocalizações com a imagem (H8b, H8c)
e com os eQTL (H9) e a análise condicional de UGT8. Ver EMENDAS.md, emenda 5.

Uso (na raiz): .venv/bin/python -I research/sulfatideo_cerebro/scripts/reanalise_imagem.py   (segundos)
Grava resultados/reanalise_imagem.json.
"""
import csv
import gzip
import json
import sys
from pathlib import Path

import numpy as np

AQUI = Path(__file__).resolve().parent
sys.path.insert(0, str(AQUI.parents[1] / "sulfatideo_gal3st1" / "scripts"))
from coloc_locus import coloc, labf  # noqa: E402
from prepara_pares import casa  # noqa: E402

DADOS = AQUI.parent / "dados"
TRACOS = ("GCST90004385", "GCST90004329", "GCST90004330", "GCST90004345", "GCST90004063", "GCST90004230")
# locus: (rsID e posição GRCh37 da líder, traço cujo alelo que aumenta orienta os sinais)
LIDER = {"gal3st1": ("rs2267161", "30953295", "total"), "ugt8": ("rs1460784", "115463103", "total"),
         "fads": ("rs174577", "61604814", "total"), "prnp": ("rs2093390", None, "scjd")}
CELULAS = ("Oligodendrocytes", "OPCs_COPs")


def tabela(arq):
    abre = gzip.open if str(arq).endswith(".gz") else open
    with abre(arq, "rt", encoding="utf-8") as f:
        return list(csv.DictReader((x for x in f if not x.startswith("#")), delimiter="\t"))


def pares(locus):
    return tabela(DADOS / f"pares_imagem_{locus}.tsv.gz")


def z(r, t):
    return float(r[f"beta_{t}"]) / float(r[f"se_{t}"])


def ambigua(r):
    """Palindrômica com frequência perto de 0,5: o plano (seção 5) manda descartar."""
    return {r["ea"], r["oa"]} in ({"A", "T"}, {"C", "G"}) and 0.42 <= float(r["maf_scjd"]) <= 0.58


def pp(L, a, b, descarta=True):
    M = [r for r in L if r.get(f"beta_{a}") and r.get(f"beta_{b}") and not (descarta and ambigua(r))]
    la, lb = (labf(*(np.array([float(r[f"{q}_{t}"]) for r in M]) for q in ("beta", "se"))) for t in (a, b))
    p, q = coloc(la, lb, p12=1e-5), coloc(la, lb, p12=1e-6)
    return {"n_pares": len(M), **{f"PP.H{k}": round(float(p[k]), 4) for k in range(5)}, "PP.H4_p12_1e-6": round(float(q[4]), 4)}


def lideres(P):
    saida = {}
    for n, (rs, pos, ref) in LIDER.items():
        r = next(x for x in P[n] if (x["pos37"] == pos if pos else x["rsid"] == rs))
        s = 1 if float(r[f"beta_{ref}"]) > 0 else -1
        saida[n] = {"rsid": rs, "pos37": int(r["pos37"]), "alelo": r["ea"] if s > 0 else r["oa"],
                    "z": {t: round(s * z(r, t), 2) for t in ("total", "scjd", *TRACOS)}}
    return saida


def eqtl(P):
    saida = {}
    for n in ("gal3st1", "ugt8"):
        for c in CELULAS:
            por_pos = {}
            for y in tabela(DADOS / f"bryois_{c}_{n}.tsv"):
                por_pos.setdefault(y["base_pair_location"], []).append(y)
            L = []
            for r in P[n]:
                for y in por_pos.get(r["pos37"], []):
                    s = casa(r["ea"], r["oa"], y["effect_allele"], y["other_allele"])
                    if s:
                        L.append({**r, "beta_eqtl": s * float(y["beta"]), "se_eqtl": y["standard_error"]})
                        break
            topo = {"gal3st1": "30950360", "ugt8": LIDER["ugt8"][1]}[n]   # líder do risco; em UGT8, do sulfatídeo
            k = next((x for x in L if x["pos37"] == topo), None)
            saida[f"{n}:{c}"] = {"risco": pp(L, "scjd", "eqtl"), "sulfatideo": pp(L, "total", "eqtl"),
                                 "z_eqtl_na_lider": round(z(k, "eqtl"), 2), "maior_z_eqtl": round(max(abs(z(x, "eqtl")) for x in L), 2)}
    return saida


def condicional(P, locus="ugt8"):
    """z de cada variante depois de condicionar na líder do sulfatídeo, com o r de 503 europeus do 1000 Genomas."""
    ld = {r["pos_b37"]: r for r in tabela(DADOS / f"ld_1000g_eur_{locus}.tsv.gz")}

    def dose(r):
        d = ld[r["pos37"]]
        v = np.array([int(c) for c in d["dosagens"]], float)
        return v if r["ea"] == d["alt"] else 2 - v
    L = [r for r in P[locus] if r["pos37"] in ld and {r["ea"], r["oa"]} == {ld[r["pos37"]][q] for q in ("ref", "alt")}]
    L = [r for r in L if dose(r).std() > 0 and not ambigua(r)]
    lider = next(r for r in L if r["pos37"] == LIDER[locus][1])
    g = dose(lider)
    R = {r["pos37"]: float(np.corrcoef(g, dose(r))[0, 1]) for r in L}
    saida = {"n_variantes": len(L)}   # GCST90004329 é o traço que a análise original condicionou
    for t in ("total", *TRACOS):
        zl, c = z(lider, t), {}
        for r in L:
            q = R[r["pos37"]]
            if q * q <= 0.99 and r[f"beta_{t}"]:   # acima disso é a própria líder, como em condicional.py
                c[r["pos37"]] = (z(r, t) - q * zl) / (1 - q * q) ** 0.5
        topo = max(c, key=lambda p: abs(c[p]))
        bruto = max((r for r in L if r[f"beta_{t}"]), key=lambda r: abs(z(r, t)))
        saida[t] = {"maior_z_condicional": round(abs(c[topo]), 2), "pos37": int(topo), "maior_z_bruto": round(abs(z(bruto, t)), 2),
                    "pos37_bruto": int(bruto["pos37"]), "r_do_topo_bruto_com_lider": round(abs(R[bruto["pos37"]]), 2)}
        if bruto["pos37"] in c:
            saida[t]["z_condicional_do_topo_bruto"] = round(abs(c[bruto["pos37"]]), 2)
    return saida


def tudo():
    P = {n: pares(n) for n in LIDER}
    return {"lideres": lideres(P),
            "coloc": {f"{n}:{g}": {"sulfatideo": pp(P[n], "total", g), "risco": pp(P[n], "scjd", g)} for n in LIDER for g in TRACOS},
            "coloc_com_ambiguas": {f"{n}:{g}": {"sulfatideo": pp(P[n], "total", g, False), "risco": pp(P[n], "scjd", g, False)}
                                   for n in LIDER for g in TRACOS},
            "eqtl": eqtl(P), "condicional_ugt8": condicional(P)}


if __name__ == "__main__":
    r = tudo()
    (AQUI.parent / "resultados" / "reanalise_imagem.json").write_text(json.dumps(r, indent=1, ensure_ascii=False) + "\n", encoding="utf-8")
    print(json.dumps(r["lideres"], ensure_ascii=False), json.dumps(r["eqtl"]), json.dumps(r["condicional_ugt8"]), sep="\n")
