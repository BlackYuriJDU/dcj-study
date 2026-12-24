#!/usr/bin/env python3
"""H8a: efeito dos tracos de imagem na variante lider de cada locus, orientado ao alelo que
aumenta o sulfatideo circulante (ou, em PRNP, ao alelo de risco da sCJD).

Uso: python3 -I lider.py <exp_janela.tsv> <scjd_janela.tsv> <rsid_lider> <orienta_por>
                         <saida.json> <img1.tsv> [img2.tsv ...]
orienta_por: "exposicao" ou "risco".
"""
import csv, json, sys
import numpy as np

COMP = str.maketrans("ACGT", "TGCA")


def le(a):
    return list(csv.DictReader(open(a, newline=""), delimiter="\t"))


def orienta(ea_ref, oa_ref, ea, oa, b):
    """beta no alelo ea_ref, ou None se os alelos nao casam."""
    if (ea, oa) == (ea_ref, oa_ref):
        return b
    if (ea, oa) == (oa_ref, ea_ref):
        return -b
    pal = {ea_ref, oa_ref} in ({"A", "T"}, {"C", "G"})
    if pal:
        return None
    fe, fo = ea.translate(COMP), oa.translate(COMP)
    if (fe, fo) == (ea_ref, oa_ref):
        return b
    if (fe, fo) == (oa_ref, ea_ref):
        return -b
    return None


def main(fexp, fscjd, lider, por, saida, *imgs):
    E = {d["rsid"]: d for d in le(fexp)}
    S = {d["rsid"]: d for d in le(fscjd)}
    if lider not in E or lider not in S:
        print(json.dumps({"erro": "lider ausente", "no_exp": lider in E, "no_scjd": lider in S})); return
    e, s = E[lider], S[lider]
    if por == "exposicao":
        bexp = float(e["beta_scjd"])
        ea_ref, oa_ref = (e["ea"], e["oa"]) if bexp > 0 else (e["oa"], e["ea"])
    else:
        brisk = float(s["beta_scjd"])
        ea_ref, oa_ref = (s["ea"], s["oa"]) if brisk > 0 else (s["oa"], s["ea"])
    b_exp = orienta(ea_ref, oa_ref, e["ea"], e["oa"], float(e["beta_scjd"]))
    b_sc = orienta(ea_ref, oa_ref, s["ea"], s["oa"], float(s["beta_scjd"]))
    res = {"lider": lider, "pos37": int(s["pos37"]), "orientado_por": por,
           "alelo_de_referencia": ea_ref, "outro_alelo": oa_ref,
           "sulfatideo": {"beta": round(b_exp, 4), "se": float(e["se_scjd"]),
                          "z": round(b_exp / float(e["se_scjd"]), 2), "p": e["p_scjd"]},
           "risco_scjd": {"beta": round(b_sc, 4), "se": float(s["se_scjd"]),
                          "z": round(b_sc / float(s["se_scjd"]), 2), "p": s["p_scjd"]},
           "imagem": {}}
    for a in imgs:
        g = a.split("_")[-1].replace(".tsv", "")
        I = {d["rsid"]: d for d in le(a)}
        d = I.get(lider)
        if d is None:
            res["imagem"][g] = {"erro": "ausente"}
            continue
        b = orienta(ea_ref, oa_ref, d["effect_allele"], d["other_allele"], float(d["beta"]))
        if b is None:
            res["imagem"][g] = {"erro": "alelos nao casam", "ea": d["effect_allele"], "oa": d["other_allele"]}
            continue
        se = float(d["standard_error"])
        res["imagem"][g] = {"beta": round(b, 5), "se": se, "z": round(b / se, 2), "p": d["p_value"]}
    __import__("pathlib").Path(saida).write_text(json.dumps(res, indent=1, ensure_ascii=False) + "\n")
    print(json.dumps(res, ensure_ascii=False), flush=True)


if __name__ == "__main__":
    main(*sys.argv[1:])
