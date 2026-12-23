#!/usr/bin/env python3
"""Randomizacao mendeliana do sulfatideo total do plasma (exposicao) sobre o risco de sCJD
(desfecho), conforme a hipotese H6 do PRE_REGISTRO.md.

Poda por desequilibrio de ligacao com o painel europeu do 1000 Genomas (r2 < 0,01 em janela
de 1 Mb, mantendo a variante de menor p na exposicao), alelos orientados pelo alelo de efeito
da exposicao, e tres estimadores: razao de Wald por variante, ponderacao pela variancia
inversa (IVW) e regressao MR-Egger.

Uso: python3 -I mr.py <mr_pares.tsv> <dir_ref> <saida.json> [--excluir chr:ini-fim ...]
"""
import csv, json, sys
import numpy as np

COMP = str.maketrans("ACGT", "TGCA")


def orienta(ea_e, oa_e, ea_o, oa_o, beta_o):
    """Devolve o beta do desfecho no alelo de efeito da exposicao, ou None se incompativel."""
    if (ea_e, oa_e) == (ea_o, oa_o):
        return beta_o
    if (ea_e, oa_e) == (oa_o, ea_o):
        return -beta_o
    f_ea, f_oa = ea_o.translate(COMP), oa_o.translate(COMP)
    if (ea_e, oa_e) == (f_ea, f_oa):
        return beta_o
    if (ea_e, oa_e) == (f_oa, f_ea):
        return -beta_o
    return None


def poda(reg, refdir, r2=0.01, jan=1_000_000):
    """Poda por LD dentro de cada cromossomo; reg e lista de dicionarios com chr, pos37, p_exp."""
    mantidos = []
    for ch in sorted({d["chr"] for d in reg}, key=int):
        v = sorted((d for d in reg if d["chr"] == ch), key=lambda d: float(d["p_exp"]))
        try:
            z = np.load(f"{refdir}/chr{ch}.npz", allow_pickle=True)
        except FileNotFoundError:
            mantidos += v
            continue
        pos_ref = z["pos"]
        idx = {p: i for i, p in enumerate(pos_ref)}
        geno = z["geno"]
        esc = []
        for d in v:
            p = int(d["pos37"])
            conflito = False
            for e in esc:
                if abs(p - int(e["pos37"])) > jan:
                    continue
                i, j = idx.get(p), idx.get(int(e["pos37"]))
                if i is None or j is None:
                    conflito = True  # sem LD medida na janela: descarta por precaucao
                    break
                a = geno[i].astype(np.float64)
                b = geno[j].astype(np.float64)
                m = (a >= 0) & (b >= 0)
                if m.sum() < 50 or a[m].std() == 0 or b[m].std() == 0:
                    conflito = True
                    break
                r = np.corrcoef(a[m], b[m])[0, 1]
                if r * r > r2:
                    conflito = True
                    break
            if not conflito:
                esc.append(d)
        mantidos += esc
    return mantidos


def ivw(bx, by, sy):
    w = 1.0 / sy**2
    b = float(np.sum(w * bx * by) / np.sum(w * bx * bx))
    se = float(np.sqrt(1.0 / np.sum(w * bx * bx)))
    return b, se


def egger(bx, by, sy):
    s = np.sign(bx)
    bx, by = bx * s, by * s
    w = 1.0 / sy**2
    X = np.column_stack([np.ones_like(bx), bx])
    W = np.diag(w)
    cov = np.linalg.inv(X.T @ W @ X)
    coef = cov @ (X.T @ W @ by)
    res = by - X @ coef
    gl = max(len(bx) - 2, 1)
    s2 = float((w * res**2).sum() / gl)
    ep = np.sqrt(np.diag(cov) * max(s2, 1.0))
    return float(coef[1]), float(ep[1]), float(coef[0]), float(ep[0])


def mediana_ponderada(bx, by, sy):
    r = by / bx
    sr = np.abs(sy / bx)
    w = 1.0 / sr**2
    o = np.argsort(r)
    r, w = r[o], w[o]
    c = np.cumsum(w) - 0.5 * w
    c /= w.sum()
    k = int(np.searchsorted(c, 0.5))
    if k == 0:
        return float(r[0])
    k = min(k, len(r) - 1)
    return float(r[k - 1] + (r[k] - r[k - 1]) * (0.5 - c[k - 1]) / (c[k] - c[k - 1]))


def main(pares, refdir, saida, *args):
    exc = []
    it = iter(args)
    for a in it:
        if a == "--excluir":
            for b in it:
                ch, faixa = b.split(":")
                i, f = faixa.split("-")
                exc.append((ch, int(i), int(f)))
    reg = []
    with open(pares) as f:
        for d in csv.DictReader(f, delimiter="\t"):
            if any(d["chr"] == c and i <= int(d["pos37"]) <= j for c, i, j in exc):
                continue
            bo = orienta(d["ea_exp"], d["oa_exp"], d["ea_out"], d["oa_out"], float(d["beta_out"]))
            if bo is None:
                continue
            d["beta_out_orient"] = bo
            reg.append(d)
    pod = poda(reg, refdir)
    bx = np.array([float(d["beta_exp"]) for d in pod])
    sx = np.array([float(d["se_exp"]) for d in pod])
    by = np.array([d["beta_out_orient"] for d in pod])
    sy = np.array([float(d["se_out"]) for d in pod])
    res = {"n_pares_lidos": len(reg), "n_instrumentos": len(pod), "excluidos": [f"{c}:{i}-{j}" for c, i, j in exc]}
    res["instrumentos"] = [
        {"chr": d["chr"], "pos37": int(d["pos37"]), "ea": d["ea_exp"], "oa": d["oa_exp"],
         "beta_exp": float(d["beta_exp"]), "p_exp": float(d["p_exp"]),
         "beta_out": round(d["beta_out_orient"], 4), "se_out": float(d["se_out"]), "p_out": float(d["p_out"]),
         "wald": round(d["beta_out_orient"] / float(d["beta_exp"]), 4),
         "wald_se": round(abs(float(d["se_out"]) / float(d["beta_exp"])), 4),
         "F": round((float(d["beta_exp"]) / float(d["se_exp"])) ** 2, 1)} for d in pod]
    if len(pod) >= 2:
        b, se = ivw(bx, by, sy)
        res["IVW"] = {"beta": round(b, 4), "se": round(se, 4), "z": round(b / se, 2),
                      "OR_por_DP": round(float(np.exp(b)), 3)}
        res["mediana_ponderada"] = round(mediana_ponderada(bx, by, sy), 4)
    if len(pod) >= 3:
        b, se, i0, si0 = egger(bx, by, sy)
        res["MR_Egger"] = {"beta": round(b, 4), "se": round(se, 4),
                           "intercepto": round(i0, 4), "intercepto_se": round(si0, 4),
                           "intercepto_z": round(i0 / si0, 2) if si0 else None}
    Path = __import__("pathlib").Path
    Path(saida).write_text(json.dumps(res, indent=1) + "\n")
    print(json.dumps({k: v for k, v in res.items() if k != "instrumentos"}), flush=True)


if __name__ == "__main__":
    main(*sys.argv[1:])
